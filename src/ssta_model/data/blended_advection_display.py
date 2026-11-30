"""S03 static audit and S04 monthly displays on the unchanged viewer geometry."""

import json
import shutil
from pathlib import Path

import numpy as np
import xarray as xr

from ssta_model.analysis.historical_transport_audit import DESTINATION as S03
from ssta_model.blended_advection import DESTINATION, gate, settings
from ssta_model.data.historical_transport_display import bracket
from ssta_model.data.prepare import checksum
from ssta_model.historical_transport import load_context, verify_records
from ssta_model.pinned_experiments import verify_pinned


def seal(folder):
    if (folder / "integrity.json").exists():
        raise FileExistsError("Protected publication already sealed")
    records = {
        str(p.relative_to(folder)): checksum(p)
        for p in folder.rglob("*")
        if p.is_file()
    }
    (folder / "integrity.json").write_text(json.dumps(records, indent=2))
    verify_pinned(folder / "display")


def publish(root):
    root = Path(root)
    audit = gate(root)
    context = load_context(root)
    template = json.loads((context["baseline"] / "display/manifest.json").read_text())
    fixed = json.loads(
        (
            root / "runs/scientific_analysis/s02_historical_transport/provenance.json"
        ).read_text()
    )["fixed_display_populations"]
    denominator = np.load(context["cache"] / "display_area.npy")
    supported = sum(
        item["weights"] @ item["data"]["core"].ravel().astype(float)
        for item in context["hemispheres"].values()
    )
    complete = (denominator > 0) & (supported >= denominator * (1 - 1e-12))
    with xr.open_dataset(root / DESTINATION / "comparison.nc") as ds:
        model = {
            name: ds.temperature.sel(experiment=name).values
            for name in ["baseline", "a", "b", "c", "s02_a"]
        }
        era = ds.ERA5.values
    for v in "abc":
        folder = root / f"runs/pinned_experiments/s04_{v}"
        if (folder / "display").exists():
            raise FileExistsError("S04 display already published")
        display = folder / "display"
        (display / "frames").mkdir(parents=True)
        (display / "precision").mkdir()
        p = json.loads((folder / "configuration.json").read_text())
        if p != settings(root, v):
            raise ValueError("S04 resolved configuration differs")
        frames = []
        for i in range(61):
            path = display / f"frames/{i:04d}.bin"
            np.stack([model[v][i], era[i]]).astype("<f4").tofile(path)
            frames.append({"file": f"frames/{i:04d}.bin", "sha256": checksum(path)})
            # Float64 display-footprint values permit unrounded picking for all
            # anomaly/difference layers; v4 buffers remain fully compatible.
            np.stack([model[v][i], era[i], model["baseline"][i]]).astype("<f8").tofile(
                display / f"precision/{i:04d}.bin"
            )
        shutil.copyfile(
            context["baseline"] / "display/depth.bin", display / "depth.bin"
        )
        definitions = [
            "advection",
            "prognostic_advection",
            "historical_advection",
            "obduction",
        ]
        projected = {name: np.zeros((61, len(denominator))) for name in definitions}
        for h, item in context["hemispheres"].items():
            with xr.open_dataset(folder / f"model/{h}_transport.nc") as ds:
                tendency = ds.tendency.values
            np.testing.assert_array_equal(
                tendency[1:, 0], tendency[1:, 1] + tendency[1:, 2]
            )
            for j, name in enumerate(definitions):
                for i in range(1, 61):
                    field = np.zeros(item["grid"].shape)
                    field.ravel()[item["grid"].active] = tendency[i, j]
                    projected[name][i] += item["weights"] @ field.ravel()
        for name, value in projected.items():
            np.divide(value, supported[None], out=value, where=supported[None] > 0)
            value *= 86400
            value[:, ~complete] = np.nan
            value[0] = np.nan
            target = display / f"tendencies/{name}"
            target.mkdir(parents=True)
            for i in range(61):
                value[i].astype("<f4").tofile(target / f"{i:04d}.bin")
        manifest = {
            **template,
            "name": p["name"],
            "parameters": p,
            "frames": frames,
            "role": "s04_blended_advection",
            "description": "Empirical retrospective advection blend; full prognostic obduction, damping and diffusion. Float64 wet-footprint anomaly values retained for picking; monthly historical source is exactly alpha times original S01. No independent predictive validation.",
            "historicalTransport": {
                "format": "s04-layers-v1",
                "populations": fixed,
                "precision": "float64-triplet",
            },
            "configuration_identity": json.loads(
                (folder / "provenance.json").read_text()
            )["identity"],
        }
        (display / "manifest.json").write_text(
            json.dumps(manifest, separators=(",", ":"), allow_nan=False)
        )
        shutil.copyfile(
            root / "configs/s04_blended_advection.toml", folder / "configuration.toml"
        )
        shutil.copyfile(
            root / DESTINATION / "preflight.json", folder / "preflight.json"
        )
        seal(folder)
    # The same small static loader can display audit summaries without a timeline.
    folder = root / "runs/pinned_experiments/s03_audit"
    display = folder / "display"
    if folder.exists():
        raise FileExistsError("Protected S03 display already exists")
    display.mkdir(parents=True)
    definitions = []
    for key, source, name, units, positive in [
        (
            "historical_mean",
            "mean",
            "Historical advection temporal mean",
            "K/day",
            False,
        ),
        ("historical_rms", "rms", "Historical advection temporal RMS", "K/day", True),
        (
            "cumulative_source",
            "cumulative_signed",
            "Cumulative prescribed advection contribution",
            "K",
            False,
        ),
        (
            "open_boundary",
            "open_inflow",
            "Artificial open-inflow mean contribution",
            "K/day",
            False,
        ),
        (
            "interior",
            "interior",
            "Reconstruction-safe interior supported-area fraction",
            "fraction",
            True,
        ),
    ]:
        numerator = np.zeros_like(denominator)
        for h, item in context["hemispheres"].items():
            with xr.open_dataset(root / S03 / f"{h}_audit.nc") as ds:
                value = ds[source].values
            if value.ndim == 2:
                value = value.mean(axis=0)
            if units == "K/day":
                value = value * 86400
            field = np.zeros(item["grid"].shape)
            field.ravel()[item["grid"].active] = value
            numerator += item["weights"] @ field.ravel()
        value = np.full_like(denominator, np.nan)
        np.divide(numerator, supported, out=value, where=supported > 0)
        if units == "fraction":
            value = np.clip(value, 0, 1)
        value.astype("<f4").tofile(display / f"{key}.bin")
        extent = max(float(np.nanpercentile(abs(value), 99)), 1e-12)
        population = (
            [0.0, 1.0]
            if units == "fraction"
            else [0.0, extent]
            if positive
            else bracket(extent)
        )
        definitions.append(
            dict(
                id=key,
                name=name,
                units=units,
                colorScale="sequential" if positive else "diverging",
                description="Static February 1979–January 1984 audit summary; no monthly playback. Area mean of local statistics over available supported wet overlap; partial tiles retained, inspect transport support coverage. Cumulative source is before balancing processes, not the realised temperature change.",
                file=f"{key}.bin",
                population=population,
            )
        )
    coverage = np.full_like(denominator, np.nan)
    np.divide(supported, denominator, out=coverage, where=denominator > 0)
    np.clip(coverage, 0, 1).astype("<f4").tofile(display / "transport_coverage.bin")
    definitions.append(
        dict(
            id="transport_coverage",
            name="Audit transport support coverage",
            units="fraction",
            colorScale="sequential",
            description="Supported-transport wet area divided by full active wet area in each unchanged viewer tile. Partial overlap is explicit, never equivalent to zero transport.",
            file="transport_coverage.bin",
            population=[0.0, 1.0],
        )
    )
    with xr.open_dataset(
        root / "runs/scientific_analysis/s02_historical_transport/comparison.nc"
    ) as ds:
        for v in ["a", "c"]:
            value = abs(ds.temperature.sel(experiment=v).values[1:]).max(axis=0)
            key = "maximum_" + v
            value.astype("<f4").tofile(display / f"{key}.bin")
            definitions.append(
                dict(
                    id=key,
                    name=f"Maximum absolute S02-{v.upper()} viewer anomaly",
                    units="K",
                    colorScale="sequential",
                    description="Static maximum over 60 full-precision wet-footprint model aggregates; not the maximum unaggregated computational-cell temperature. No monthly playback.",
                    file=f"{key}.bin",
                    population=[0.0, float(np.nanpercentile(value, 99))],
                )
            )
    manifest = {
        "format": "sst-static-f32-v1",
        "grid": template["grid"],
        "fields": definitions,
        "description": "S03 five-year transport audit; static summary fields",
        "timeLabel": "Static five-year summary · February 1979–January 1984 · no monthly playback",
    }
    (display / "manifest.json").write_text(
        json.dumps(manifest, separators=(",", ":"), allow_nan=False)
    )
    (folder / "provenance.json").write_text(
        json.dumps(
            {
                "source_audit_sha256": checksum(root / S03 / "provenance.json"),
                "source_s02_analysis_sha256": checksum(
                    root
                    / "runs/scientific_analysis/s02_historical_transport/provenance.json"
                ),
            },
            indent=2,
        )
    )
    seal(folder)
    verify_records(root, audit["protected_before"])
    report = {
        "schema": "s04-v1",
        "s03_gate_sha256": checksum(root / S03 / "provenance.json"),
        "protected_files_unchanged": len(audit["protected_before"]),
        "package_seals": {
            f"s04_{v}": checksum(
                root / f"runs/pinned_experiments/s04_{v}/integrity.json"
            )
            for v in "abc"
        },
        "s03_display_seal": checksum(folder / "integrity.json"),
        "code_sha256": {
            str(p.relative_to(root)): checksum(p)
            for p in (root / "src/ssta_model").rglob("*.py")
        },
        "products": {
            p.name: checksum(p) for p in (root / DESTINATION).iterdir() if p.is_file()
        },
    }
    (root / DESTINATION / "provenance.json").write_text(
        json.dumps(report, indent=2, allow_nan=False)
    )
    print(
        "Published and verified S03 static audit and all three S04 monthly packages",
        flush=True,
    )


def verify(root):
    root = Path(root)
    audit = gate(root)
    report = json.loads((root / DESTINATION / "provenance.json").read_text())
    verify_records(root / DESTINATION, report["products"])
    for v in "abc":
        folder = root / f"runs/pinned_experiments/s04_{v}"
        verify_pinned(folder / "display")
        if checksum(folder / "integrity.json") != report["package_seals"][folder.name]:
            raise ValueError("S04 seal differs")
        p = json.loads((folder / "configuration.json").read_text())
        m = json.loads((folder / "display/manifest.json").read_text())
        if p != settings(root, v) or m["parameters"] != p or len(m["frames"]) != 61:
            raise ValueError("S04 definition differs")
        for h in ["north", "south"]:
            with (
                xr.open_dataset(folder / f"model/{h}.nc") as state,
                xr.open_dataset(
                    root / f"runs/pinned_experiments/baseline_sst/model/{h}.nc"
                ) as baseline,
            ):
                if (
                    state.sst_anomaly.dtype != np.dtype("f8")
                    or state.sizes["time"] != 61
                    or json.loads(state.attrs["parameters_json"]) != p
                ):
                    raise ValueError(
                        "S04 scientific precision, calendar or metadata differs"
                    )
                for key in [
                    "time",
                    "month",
                    "latitude",
                    "longitude",
                    "H",
                    "area",
                    "active",
                    "core",
                ]:
                    np.testing.assert_array_equal(state[key], baseline[key])
                np.testing.assert_array_equal(
                    state.sst_anomaly.values[0], baseline.sst_anomaly.values[0]
                )
                active = state.active.values == 1
                if (
                    not np.isfinite(state.sst_anomaly.values[:, active]).all()
                    or np.isfinite(state.sst_anomaly.values[:, ~active]).any()
                ):
                    raise ValueError("S04 active/missing state support differs")
            with xr.open_dataset(folder / f"model/{h}_transport.nc") as ds:
                t = ds.tendency.values
                if np.isfinite(t[0]).any() or not np.isfinite(t[1:]).all():
                    raise ValueError("S04 tendency support/calendar differs")
                np.testing.assert_array_equal(t[1:, 0], t[1:, 1] + t[1:, 2])
    folder = root / "runs/pinned_experiments/s03_audit"
    verify_pinned(folder / "display")
    if checksum(folder / "integrity.json") != report["s03_display_seal"]:
        raise ValueError("S03 display seal differs")
    verify_records(root, audit["protected_before"])
    return {
        "s03_gate": "passed",
        "s04_experiments": 3,
        "states_each": 61,
        "original_protected_files_unchanged": len(audit["protected_before"]),
    }
