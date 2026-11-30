"""Publish the three completed S02 packages on existing wet-footprint geometry."""

import json
import shutil
from pathlib import Path

import numpy as np
import xarray as xr

from ssta_model.data.prepare import checksum
from ssta_model.historical_transport import (
    ANALYSIS,
    inventory,
    load_context,
    verify_records,
)
from ssta_model.pinned_experiments import verify_pinned


def bracket(extent):
    if not np.isfinite(extent) or extent <= 0:
        raise ValueError("Invalid fixed display extent")
    return [-float(extent), -float(extent), float(extent), float(extent)]


def publish(root):
    root = Path(root)
    context = load_context(root)
    template = json.loads((context["baseline"] / "display/manifest.json").read_text())
    count = len(template["grid"]["cells"])
    times = np.array(template["timestamps"], dtype="datetime64[ms]")
    midpoint = times[0] + (times[-1] - times[0]) / 2
    index = int(np.argmin(abs(times - midpoint)))
    original = np.fromfile(
        context["baseline"] / "display" / template["frames"][index]["file"], dtype="<f4"
    )[:count]
    finite = original[np.isfinite(original)]
    lo, hi = np.percentile(finite, [2, 98])
    anomaly_extent = max(abs(lo), abs(hi))
    if hi - lo <= 32 * np.finfo(float).eps * max(1, abs(lo), abs(hi)):
        anomaly_extent = max(1, float(abs(finite).max()))
    area = np.load(context["cache"] / "display_area.npy")
    supported = sum(
        item["weights"] @ item["data"]["core"].ravel().astype(float)
        for item in context["hemispheres"].values()
    )
    complete = (area > 0) & (supported >= area * (1 - 1e-12))
    with xr.open_dataset(root / ANALYSIS / "comparison.nc") as ds:
        model = ds.temperature.values
        era = ds.ERA5.values
    difference_extent = max(
        float(np.nanpercentile(abs(value), 99))
        for value in [model[1:] - model[0], model - era[None]]
    )
    tendency_extent = {"advection": 0.0, "obduction": 0.0}
    packages = []
    for k, v in enumerate(["a", "b", "c"], start=1):
        folder = root / f"runs/pinned_experiments/s02_{v}"
        if (folder / "integrity.json").exists() or (folder / "display").exists():
            raise FileExistsError(
                "S02 publication already exists; verify instead of overwriting"
            )
        p = json.loads((folder / "configuration.json").read_text())
        display = folder / "display"
        (display / "frames").mkdir(parents=True, exist_ok=False)
        frames = []
        for i in range(61):
            path = display / f"frames/{i:04d}.bin"
            np.stack([model[k, i], era[i]]).astype("<f4").tofile(path)
            frames.append(dict(file=f"frames/{i:04d}.bin", sha256=checksum(path)))
        shutil.copyfile(
            context["baseline"] / "display/depth.bin", display / "depth.bin"
        )
        coverage = np.full_like(area, np.nan)
        np.divide(supported, area, out=coverage, where=area > 0)
        coverage.astype("<f4").tofile(display / "coverage.bin")
        tendency = {name: np.zeros((61, count)) for name in tendency_extent}
        for h, item in context["hemispheres"].items():
            with xr.open_dataset(folder / f"model/{h}_transport.nc") as ds:
                values = ds.tendency.values
            for j, name in enumerate(tendency):
                for i in range(1, 61):
                    field = np.zeros(item["grid"].shape)
                    field.ravel()[item["grid"].active] = values[i, j]
                    tendency[name][i] += item["weights"] @ field.ravel()
        for name, values in tendency.items():
            destination = display / f"tendencies/{name}"
            destination.mkdir(parents=True)
            np.divide(values, supported[None], out=values, where=supported[None] > 0)
            values *= 86400
            values[:, ~complete] = np.nan
            values[0] = np.nan
            tendency_extent[name] = max(
                tendency_extent[name], float(np.nanpercentile(abs(values[1:]), 99))
            )
            for i in range(61):
                values[i].astype("<f4").tofile(destination / f"{i:04d}.bin")
        m = {
            **template,
            "name": p["name"],
            "frames": frames,
            "parameters": p,
            "description": "Retrospective S02 fixed-layer temperature anomaly. ERA5 monthly surface temperature is both an input and the comparison target; not independent forecast skill. Prescribed tendencies held constant for each real-calendar month.",
            "configuration_identity": json.loads(
                (folder / "provenance.json").read_text()
            )["identity"],
            "role": "s02_historical_transport",
            "source_sha256": None,
        }
        packages.append((folder, m))
    fixed = dict(
        anomaly=bracket(anomaly_extent),
        difference=bracket(difference_extent),
        **{name: bracket(value) for name, value in tendency_extent.items()},
    )
    for folder, m in packages:
        m["historicalTransport"] = {"format": "s02-layers-v1", "populations": fixed}
        (folder / "display/manifest.json").write_text(
            json.dumps(m, separators=(",", ":"), allow_nan=False)
        )
        # Preserve the exact resolved definition and bounded numerical evidence.
        shutil.copyfile(
            root / "configs/s02_historical_transport.toml",
            folder / "configuration.toml",
        )
        shutil.copyfile(root / ANALYSIS / "preflight.json", folder / "preflight.json")
        records = {
            str(p.relative_to(folder)): checksum(p)
            for p in folder.rglob("*")
            if p.is_file()
        }
        (folder / "integrity.json").write_text(json.dumps(records, indent=2))
        verify_pinned(folder / "display")
    before = json.loads((root / ANALYSIS / "preservation_before.json").read_text())
    verify_records(root, before)
    inventory(root)
    provenance = dict(
        schema="s02-analysis-v1",
        baseline_integrity_sha256=checksum(context["baseline"] / "integrity.json"),
        s01_provenance_sha256=context["s01_provenance_sha256"],
        existing_protected_files_unchanged=len(before),
        package_integrity_sha256={
            folder.name: checksum(folder / "integrity.json") for folder, _ in packages
        },
        fixed_display_populations=fixed,
        code_sha256={
            str(f.relative_to(root)): checksum(f)
            for f in (root / "src/ssta_model").rglob("*.py")
        },
        products={
            p.name: checksum(p) for p in (root / ANALYSIS).iterdir() if p.is_file()
        },
    )
    (root / ANALYSIS / "provenance.json").write_text(
        json.dumps(provenance, indent=2, allow_nan=False)
    )
    print("Verified publication of all three S02 packages", flush=True)


def verify(root):
    """Verify published products and original preservation records, without writes."""
    from ssta_model.analysis.transport_tendencies import DESTINATION as S01
    from ssta_model.baseline_sst import verify_baseline
    from ssta_model.data.preview_history import BASELINE_MONTHS
    from ssta_model.historical_transport import settings

    root = Path(root)
    baseline = root / "runs/pinned_experiments/baseline_sst"
    verify_baseline(baseline)
    analysis = json.loads((root / ANALYSIS / "provenance.json").read_text())
    s01 = json.loads((root / S01 / "provenance.json").read_text())
    if checksum(root / S01 / "provenance.json") != analysis["s01_provenance_sha256"]:
        raise ValueError("S01 provenance differs from S02 source")
    verify_records(root / S01, s01["products"])
    verify_records(root, s01["sources"])
    verify_records(root, s01["code_sha256"])
    verify_records(root / ANALYSIS, analysis["products"])
    verify_records(
        root, json.loads((root / ANALYSIS / "preservation_before.json").read_text())
    )
    for v in "abc":
        folder = root / f"runs/pinned_experiments/s02_{v}"
        verify_pinned(folder / "display")
        if (
            checksum(folder / "integrity.json")
            != analysis["package_integrity_sha256"][folder.name]
        ):
            raise ValueError("S02 package seal differs from publication")
        manifest = json.loads((folder / "display/manifest.json").read_text())
        parameters = json.loads((folder / "configuration.json").read_text())
        if parameters != settings(root, v) or manifest["parameters"] != parameters:
            raise ValueError("S02 resolved configuration metadata differs")
        if (
            manifest["months"] != BASELINE_MONTHS.astype(str).tolist()
            or manifest["historicalTransport"]["populations"]
            != analysis["fixed_display_populations"]
        ):
            raise ValueError("S02 display dates/scales differ")
        for h in ["north", "south"]:
            with (
                xr.open_dataset(folder / f"model/{h}.nc") as ds,
                xr.open_dataset(baseline / f"model/{h}.nc") as original,
            ):
                use = ds.active.values == 1
                if json.loads(ds.attrs["parameters_json"]) != parameters:
                    raise ValueError("S02 state/configuration metadata differs")
                if (
                    ds.sst_anomaly.dtype != np.dtype("f8")
                    or ds.sizes["time"] != 61
                    or not np.isfinite(ds.sst_anomaly.values[:, use]).all()
                ):
                    raise ValueError("S02 scientific state precision/support differs")
                np.testing.assert_array_equal(
                    ds.sst_anomaly.values[0], original.sst_anomaly.values[0]
                )
                np.testing.assert_array_equal(ds.time, original.time)
            for process in ["advection", "obduction"]:
                initial = np.fromfile(
                    folder / f"display/tendencies/{process}/0000.bin", dtype="<f4"
                )
                if np.isfinite(initial).any():
                    raise ValueError("Initialization has applied tendency")
    return {
        "experiments": 3,
        "states_each": 61,
        "original_protected_files_unchanged": analysis[
            "existing_protected_files_unchanged"
        ],
    }
