"""Protected notes-aligned five-year workflow using the existing combined solver."""

import json
import shutil
import subprocess
import sys
import tomllib
from importlib.metadata import version
from pathlib import Path
from time import perf_counter

import numpy as np
import xarray as xr

from ssta_model.core.advection_acceleration import load_kernel
from ssta_model.core.preview import advance_month, diffusion_stepper
from ssta_model.data.ekman_mean_gradient import load_heating, prepare_heating
from ssta_model.data.prepare import checksum
from ssta_model.data.preview_cache import load_cached, prepare_cache
from ssta_model.data.preview_history import (
    BASELINE_MONTHS,
    load_history,
    prepare_history,
)
from ssta_model.interactive_preview import parameters, run_preview, verify_result
from ssta_model.physics.masked_advection import MaskedMUSCL
from ssta_model.physics.paired_exchange import paired_exchange
from ssta_model.pinned_experiments import pinned_entries, verify_pinned

PREFLIGHT = "runs/baseline_sst_preflight"
DESTINATION = "runs/pinned_experiments/baseline_sst"
CONFIG = "configs/baseline_sst.toml"


def configuration(root):
    config = tomllib.loads((Path(root) / CONFIG).read_text())
    p = config["parameters"]
    expected = dict(
        gamma_w_m2_k=16.072239642825945,
        kappa_m2_s=1000.0,
        atmospheric_forcing=True,
        ekman_mean_gradient=True,
        advection=True,
        ekman_forcing="mean",
        obduction=True,
        obduction_scheme="paired",
        max_coupling_days=3.0,
    )
    if (
        p != expected
        or config["simulation"]["states"] != 61
        or config["simulation"]["integrations"] != 60
        or config["simulation"]["initial_month"] != "1979-01"
        or config["simulation"]["first_integrated_month"] != "1979-02"
        or config["simulation"]["last_integrated_month"] != "1984-01"
        or config["simulation"]["initial_timestamp"] != "1979-02-01T00:00:00Z"
        or config["simulation"]["final_timestamp"] != "1984-02-01T00:00:00Z"
    ):
        raise ValueError(
            "Baseline definition differs from the approved Task 3 configuration"
        )
    return config, parameters(
        p["gamma_w_m2_k"],
        p["kappa_m2_s"],
        p["advection"],
        p["obduction"],
        p["ekman_forcing"],
        p["ekman_mean_gradient"],
        p["atmospheric_forcing"],
        p["obduction_scheme"],
        p["max_coupling_days"],
    )


def existing_evidence(root):
    """Read-only integrity inventory; no existing pinned or two-year result is edited."""
    root = Path(root)
    records = {}
    for name, entry in pinned_entries(root).items():
        if name == "baseline_sst" or not entry["path"].parent.exists():
            continue
        verify_pinned(entry["path"])
        for path in entry["path"].parent.rglob("*"):
            if path.is_file():
                records[str(path.relative_to(root))] = checksum(path)
    for directory in ["combined_preview_validation", "ekman_mean_gradient_validation"]:
        for case in (root / "runs" / directory).glob("*/model"):
            folder = case.parent
            if not verify_result(folder, legacy=True):
                raise ValueError("Existing two-year evidence failed integrity")
            for path in folder.rglob("*"):
                if path.is_file():
                    records[str(path.relative_to(root))] = checksum(path)
    return records


def preflight(root):
    root = Path(root)
    target = root / PREFLIGHT
    if target.exists():
        raise FileExistsError(
            "Existing baseline preflight preserved; use its verified history"
        )
    config, settings = configuration(root)
    before = existing_evidence(root)
    cache, static, _ = prepare_cache(root)
    history = prepare_history(root, target / "preparation", cache, static)
    heat_folder, heat = prepare_heating(root, cache, static["identity"])
    kernel, engine = load_kernel(root / "runs/advection_kernel_cache")
    report = {
        "configuration_sha256": checksum(root / CONFIG),
        "static_identity": static["identity"],
        "history_identity": history["identity"],
        "heating_identity": heat["identity"],
        "calendar": {
            "states": 61,
            "integrations": 60,
            "first_integration": "1979-02",
            "last_integration": "1984-01",
            "start": "1979-02-01",
            "end": "1984-02-01",
        },
        "engine": engine,
        "hemispheres": {},
    }
    for h in ["north", "south"]:
        data, g, _ = load_cached(cache, h)
        pcs = history[h + "_pcs"]
        np.testing.assert_array_equal(pcs[:24], data["pcs"])
        heating = load_heating(heat_folder, h, heat)
        data["ekman_mean_gradient_support_fraction"] = heating["support_fraction"]
        grid = MaskedMUSCL(
            data["area"] * data["H"],
            data["core"],
            data["east"],
            data["south"],
            kernel=kernel,
            connectivity=data["connectivity"],
        )
        exchange = paired_exchange(grid, data["area"], data["H"])
        plain = diffusion_stepper(g, data, settings["gamma_w_m2_k"], 1000.0)
        coupled = diffusion_stepper(
            g,
            data,
            settings["gamma_w_m2_k"],
            1000.0,
            np.where(exchange["supported"], exchange["lambda"], 0.0),
        )
        previous_control = data["initial"].copy()
        current = data["initial"].copy()
        budgets = []
        for i in [1, 2]:
            f = np.einsum("k,kij->ij", pcs[i], data["beta"])
            q = np.einsum("k,kij->ij", pcs[i], heating["coefficient"])
            control, _ = advance_month(
                data,
                plain,
                None,
                previous_control,
                f,
                BASELINE_MONTHS[i],
                settings["gamma_w_m2_k"],
                max_days=3,
                ekman_mean_gradient=q,
            )
            current, b = advance_month(
                data,
                coupled,
                grid,
                current,
                f,
                BASELINE_MONTHS[i],
                settings["gamma_w_m2_k"],
                previous_control,
                control,
                max_days=3,
                ekman_mean_gradient=q,
                paired_exchange=exchange,
            )
            previous_control = control
            budgets.append(b)
        assert np.isfinite(current[data["active"]]).all()
        # Independent full-calendar PC contractions: historical forcing varies even
        # though the advecting mean faces and paired exchange remain fixed.
        f_first = np.einsum("k,kij->ij", pcs[1], data["beta"])
        f_last = np.einsum("k,kij->ij", pcs[-1], data["beta"])
        q_first = np.einsum("k,kij->ij", pcs[1], heating["coefficient"])
        q_last = np.einsum("k,kij->ij", pcs[-1], heating["coefficient"])
        assert not np.array_equal(f_first, f_last, equal_nan=True)
        assert not np.array_equal(q_first, q_last, equal_nan=True)
        report["hemispheres"][h] = {
            "budgets": budgets,
            "original_PC_calendar_verified": True,
            "atmospheric_PC_forcing_varies": True,
            "Ekman_PC_heating_varies": True,
            "mean_face_sha256": {"east": checksum(cache / f"{h}.npz")},
            "masked_advection": grid.operator_identity(),
            "paired_supported_area_m2": float(
                data["area"][exchange["supported"]].sum()
            ),
        }
    (target / "existing_evidence.json").write_text(json.dumps(before, indent=2))
    (target / "preflight.json").write_text(
        json.dumps(report, indent=2, allow_nan=False)
    )
    return report


def verify_baseline(directory):
    directory = Path(directory)
    verify_pinned(directory / "display")
    for prefix in ["display", "display/control"]:
        m = json.loads((directory / prefix / "manifest.json").read_text())
        if (
            m["months"] != BASELINE_MONTHS.astype(str).tolist()
            or len(m["frames"]) != 61
            or m["timestamps"]
            != [str(month + 1) + "-01T00:00:00Z" for month in BASELINE_MONTHS]
            or any(
                f["file"] != f"frames/{i:04d}.bin" for i, f in enumerate(m["frames"])
            )
        ):
            raise ValueError(
                "Baseline calendar is not 61 states ending February 1, 1984"
            )
    for h in ["north", "south"]:
        with xr.open_dataset(directory / f"model/{h}.nc") as source:
            if source.sst_anomaly.dtype != np.dtype("f8") or source.sizes["time"] != 61:
                raise ValueError(
                    "Baseline requires full-precision scientific monthly states"
                )
            values = source.sst_anomaly.values
            active = source.active.values == 1
            if (
                not np.isfinite(values[:, active]).all()
                or np.isfinite(values[:, ~active]).any()
            ):
                raise ValueError("Baseline changed active support or has nonfinite SST")
            p = json.loads(source.attrs["parameters_json"])
            if p["ekman_forcing"] != "mean" or not all(
                p[k]
                for k in [
                    "advection",
                    "obduction",
                    "atmospheric_forcing",
                    "ekman_mean_gradient",
                ]
            ):
                raise ValueError("Baseline process configuration differs")
            if (
                p["gamma_w_m2_k"] != 16.072239642825945
                or p["kappa_m2_s"] != 1000
                or p["max_coupling_days"] != 3
                or p["obduction_scheme"] != "paired"
            ):
                raise ValueError("Baseline fixed numerical parameters differ")
            support = source.paired_supported.values == 1
            if not np.array_equal(support, source.core.values == 1):
                raise ValueError(
                    "Paired support differs from the existing advection core"
                )
            maps = source.paired_lambda.values[1:]
            if (
                not np.isfinite(maps[:, support]).all()
                or np.isfinite(maps[:, ~support]).any()
            ):
                raise ValueError(
                    "Paired exchange support changed or contains missing values"
                )
            if not np.array_equal(
                maps, np.broadcast_to(maps[0], maps.shape), equal_nan=True
            ):
                raise ValueError("Mean-circulation baseline exchange changed with time")
    return True


def run(root):
    root = Path(root)
    folder = root / DESTINATION
    started = perf_counter()
    if folder.exists():
        raise FileExistsError(
            "Protected baseline already exists; refusing all overwrites"
        )
    config, settings = configuration(root)
    report = json.loads((root / PREFLIGHT / "preflight.json").read_text())
    if report["configuration_sha256"] != checksum(root / CONFIG):
        raise ValueError("Preflight configuration changed")
    cache, static, _ = prepare_cache(root)
    if static["identity"] != report["static_identity"]:
        raise ValueError("Fixed inputs changed after preflight")
    folder.mkdir(parents=True, exist_ok=False)
    shutil.copytree(root / PREFLIGHT / "preparation", folder / "preparation")
    history = load_history(folder / "preparation")
    shutil.copyfile(root / CONFIG, folder / "configuration.toml")
    shutil.copyfile(root / PREFLIGHT / "preflight.json", folder / "preflight.json")
    summary = run_preview(
        root, folder, settings, history=history, scientific_float64=True
    )
    from ssta_model.analysis.baseline_sst import diagnose

    diagnostics = diagnose(root, folder, cache, history)
    (folder / "diagnostics.json").write_text(
        json.dumps(diagnostics, indent=2, allow_nan=False)
    )
    shutil.copyfile(folder / "integrity.json", folder / "simulation_integrity.json")
    sources = {
        str(p.relative_to(root)): checksum(p)
        for p in (root / "src/ssta_model").rglob("*")
        if p.suffix in [".py", ".c"]
    }
    provenance = {
        "git_revision_at_execution": subprocess.check_output(
            ["git", "rev-parse", "HEAD"], cwd=root, text=True
        ).strip(),
        "working_changes": bool(
            subprocess.check_output(
                ["git", "status", "--porcelain"], cwd=root, text=True
            )
        ),
        "code_sha256": sources,
        "configuration": config,
        "input_sha256": static["sources"],
        "software": {
            name: version(name) for name in ["numpy", "scipy", "xarray", "netCDF4"]
        },
        "python": sys.version,
        "elapsed_workflow_seconds": perf_counter() - started,
        "integration_seconds": summary["total_seconds"],
        "interpretation": "Notes-aligned; same mean coarse face-divergence net exchange, not exact native mean subduction; provisional ERA5 surface proxy for fixed-layer temperature",
    }
    (folder / "provenance.json").write_text(json.dumps(provenance, indent=2))
    before = json.loads((root / PREFLIGHT / "existing_evidence.json").read_text())
    if any(checksum(root / name) != sha for name, sha in before.items()):
        raise ValueError("Existing scientific evidence changed")
    (folder / "preservation.json").write_text(
        json.dumps({"existing_files_verified_unchanged": len(before)}, indent=2)
    )
    seal_baseline(root, folder)
    verify_baseline(folder)
    print(
        json.dumps(
            {
                "identity": summary["identity"],
                "elapsed_seconds": provenance["elapsed_workflow_seconds"],
                "diagnostics": diagnostics["summary"],
            },
            indent=2,
        ),
        flush=True,
    )
    return folder


def seal_baseline(root, folder):
    """Seal complete provenance, including the unchanged external stress fits.

    Verify existing publication before adding missing provenance; never mask
    altered scientific files by blindly recomputing their checksums.
    """
    root, folder = Path(root), Path(folder)
    record = json.loads((folder / "integrity.json").read_text())
    if "files" in record:
        if not verify_result(folder):
            raise ValueError("Unpublished baseline simulation integrity failed")
    else:
        verify_pinned(folder / "display")
    summary = json.loads((folder / "summary.json").read_text())
    heat_identity = summary["parameters"]["ekman_mean_gradient_identity"]
    source = (
        root
        / "runs/application_cache/ekman_mean_gradient"
        / heat_identity
        / "manifest.json"
    )
    destination = folder / "preparation/ekman_heating_manifest.json"
    if not destination.exists():
        shutil.copyfile(source, destination)
    elif checksum(source) != checksum(destination):
        raise ValueError("Pinned heating provenance differs from the original inputs")
    heating = json.loads(destination.read_text())
    provenance = json.loads((folder / "provenance.json").read_text())
    provenance["forcing_input_sha256"] = heating["sources"]
    provenance["publication_code_sha256"] = checksum(Path(__file__))
    (folder / "provenance.json").write_text(json.dumps(provenance, indent=2))
    records = {
        str(p.relative_to(folder)): checksum(p)
        for p in folder.rglob("*")
        if p.is_file() and p != folder / "integrity.json"
    }
    temporary = folder / ".integrity.tmp"
    temporary.write_text(json.dumps(records, indent=2))
    temporary.replace(folder / "integrity.json")
