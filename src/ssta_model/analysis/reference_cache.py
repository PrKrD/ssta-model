"""Private, whole-stage transactions for V04-L/J2. Never read v1 as a cache."""

import hashlib
import json
import platform
import sys
from importlib.metadata import version
from pathlib import Path
from tempfile import mkdtemp
from types import CodeType, FunctionType

from ssta_model.analysis.reference_cases import require
from ssta_model.data.prepare import checksum

SCHEMA = "ssta.reference-stage/2"
BASE = Path("runs/scientific_analysis_v2")
# Numerical, geometry, IO and selection helpers used by these two analyses.
COMMON = (
    "analysis/reference_cache",
    "analysis/reference_cases",
    "analysis/variability",
    "analysis/unreconstructed_response",
    "analysis/historical_transport",
    "analysis/era5_comparison",
    "analysis/modern_circulation",
    "effective_surface_exchange",
    "temperature_variability_budget",
    "expanded_annual_forcing",
    "subsurface_anomaly_diagnosis",
    "argo_observations",
    "boundary_consistency",
    "atmospheric_forcing_characterization",
    "data/prepare",
    "long_historical_reference",
)
STATISTICS = ("analysis/expanded_annual_response", "statistical_evaluation")
BUDGET = (
    "analysis/forcing_representation_diagnostics",
    "analysis/subsurface_anomaly",
    "analysis/quadratic_temperature",
    "analysis/f72_response",
    "analysis/prescribed_subsurface_response",
    "analysis/zero_diffusion_response",
    "prescribed_subsurface_experiment",
    "fixed_layer_baseline",
)


def digest(value):
    return hashlib.sha256(
        json.dumps(
            value, allow_nan=False, sort_keys=True, separators=(",", ":")
        ).encode()
    ).hexdigest()


def source_digest(name):
    """Reject a changed-on-disk implementation in a long-lived Python process."""
    path = Path(__file__).resolve().parents[1] / (name + ".py")
    module = sys.modules.get("ssta_model." + name.replace("/", "."))
    if module:
        require(
            Path(module.__file__).resolve() == path,
            f"Unexpected executing source: {name}",
        )
        code = compile(path.read_bytes(), str(path), "exec", dont_inherit=True)
        for item in code.co_consts:
            if isinstance(item, CodeType):
                fn = getattr(module, item.co_name, None)
                if isinstance(fn, FunctionType) and fn.__module__ == module.__name__:
                    require(
                        fn.__code__ == item,
                        f"Reload changed implementation: {name}.{item.co_name}",
                    )
    return checksum(path)


def identity(experiment, stage, files, options, cases):
    sources = list(COMMON)
    if stage in ("observations", "damping"):
        sources.extend(STATISTICS)
    if stage in ("primary", "damping"):
        sources.extend(BUDGET)
    if stage == "damping":
        sources.extend(("analysis/damping_response", "damping_sensitivity"))
    else:
        sources.append("analysis/long_reference")
    return dict(
        schema=SCHEMA,
        experiment=experiment,
        stage=stage,
        definition=dict(files=files, options=options, cases=cases),
        implementation={s: source_digest(s) for s in sources},
        runtime={
            "python": platform.python_version(),
            **{k: version(k) for k in ("numpy", "scipy", "xarray", "netCDF4")},
        },
    )


def read_json(path):
    try:
        data = json.loads(path.read_bytes())
    except (OSError, ValueError) as exc:
        raise ValueError(f"Unreadable cache record {path}") from exc
    require(isinstance(data, dict) and data, f"Malformed cache record {path}")
    return data


def write_json(path, value):
    # The entire staging directory is private until a single atomic rename.
    with path.open("x") as f:
        json.dump(value, f, sort_keys=True, allow_nan=False)


def derived_json(path, key, compute):
    """Individual records are never independently reusable checkpoints."""
    result = compute()
    require(isinstance(result, dict) and result, f"Invalid result for {path}")
    write_json(
        path,
        dict(
            schema=SCHEMA, key=key, complete=True, result=result, sha256=digest(result)
        ),
    )


def valid_result(name, result):
    if not isinstance(result, dict):
        return False
    if name.endswith("_gaps.json"):
        groups = result
        metric = "remaining_signed_variance_gap_K2"
    elif name.startswith("spectra/"):
        groups = result if "_cross_" in name else result.get("results", {})
        metric = "frequency_cycles_per_year"
    else:
        groups = result.get("regions")
        metric = "area_mean_local_variance_K2"
    if not isinstance(groups, dict) or not isinstance(groups.get("Global"), dict):
        return False
    value = groups["Global"].get(metric)
    if metric == "frequency_cycles_per_year":
        return isinstance(value, list) and len(value) > 0
    return type(value) in (float, int)


def products(folder, expected, signature):
    found = {str(p.relative_to(folder)) for p in folder.rglob("*") if p.is_file()}
    found.discard("complete.json")
    require(
        found == expected,
        f"Incorrect product membership in {folder}: {found ^ expected}",
    )
    hashes = {}
    for name in sorted(expected):
        path = folder / name
        require(
            not path.is_symlink() and path.stat().st_size > 0, f"Invalid product {name}"
        )
        hashes[name] = checksum(path)
        if name.startswith(("windows/", "long_windows/", "spectra/")):
            data = read_json(path)
            result = data.get("result")
            require(
                data.get("schema") == SCHEMA
                and data.get("complete") is True
                and data.get("key") == signature + "/" + name
                and valid_result(name, result)
                and digest(result) == data.get("sha256"),
                f"Invalid derived result {name}",
            )
    return hashes


def stage_cache(folder, dependencies, expected, build=None):
    """A marker alone never suffices; bind the exact inventory to stage inputs."""
    require(
        dependencies.get("schema") == SCHEMA and expected,
        "Unsupported cache definition",
    )
    signature = digest(dependencies)
    marker = folder / "complete.json"
    if folder.exists() or folder.is_symlink():
        require(
            folder.is_dir() and not folder.is_symlink() and not marker.is_symlink(),
            f"Invalid cache directory {folder}",
        )
        record = read_json(marker)
        require(
            record.get("complete") is True and record.get("schema") == SCHEMA,
            f"Incomplete or legacy stage: {folder}",
        )
        require(
            isinstance(record.get("dependencies"), dict),
            f"Malformed dependencies in {folder}",
        )
        for key, value in dependencies.items():
            previous = record["dependencies"].get(key)
            if previous != value:
                details = ""
                if isinstance(previous, dict) and isinstance(value, dict):
                    changed = sorted(
                        k
                        for k in previous.keys() | value.keys()
                        if previous.get(k) != value.get(k)
                    )
                    details = ": " + ", ".join(changed)
                raise ValueError(f"Stale {key} dependency in {folder}{details}")
        require(
            record.get("signature") == signature
            and digest(record["dependencies"]) == signature,
            f"Wrong identity in {folder}",
        )
        require(
            record.get("products") == products(folder, expected, signature),
            f"Product checksum mismatch in {folder}",
        )
        require(
            record.get("integrity")
            == digest({k: v for k, v in record.items() if k != "integrity"}),
            f"Marker integrity mismatch in {folder}",
        )
        return record
    if build is None:
        raise FileNotFoundError(f"Missing completed v2 stage {folder}")
    folder.parent.mkdir(parents=True, exist_ok=True)
    work = Path(mkdtemp(prefix="." + folder.name + "-", dir=folder.parent))
    build(work, signature)
    record = dict(
        schema=SCHEMA,
        complete=True,
        dependencies=dependencies,
        signature=signature,
        products=products(work, expected, signature),
    )
    record["integrity"] = digest(record)
    write_json(work / "complete.json", record)
    if folder.exists():
        raise FileExistsError(folder)
    work.rename(folder)
    return record
