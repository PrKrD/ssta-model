"""Protected eight-layer publication of accepted V02-R scientific products."""

import shutil
from time import perf_counter

import numpy as np
import xarray as xr

from ssta_model.analysis.blended_advection import percentile
from ssta_model.boundary_consistency import code_records, write_json
from ssta_model.data.prepare import checksum
from ssta_model.data.preview_history import BASELINE_MONTHS
from ssta_model.historical_transport import load_context
from ssta_model.pinned_experiments import verify_pinned
from ssta_model.recovered_baseline import CONFIG, DESTINATION, PACKAGE, production_path
from ssta_model.targeted_convergence import read

IDS = [
    "model",
    "atmospheric_heating",
    "ekman_heating",
    "surface_damping",
    "horizontal_advection",
    "vertical_exchange",
    "horizontal_diffusion",
    "net_tendency",
]
NAMES = [
    "Temperature anomaly",
    "Atmospheric heating",
    "Anomalous Ekman heating",
    "Surface damping",
    "Horizontal advection",
    "Vertical exchange",
    "Horizontal diffusion",
    "Net temperature tendency",
]


def aggregate(fields, items, area):
    result = np.zeros(len(area))
    for h, item in items.items():
        result += (
            item["weights"] @ np.where(item["data"]["active"], fields[h], 0.0).ravel()
        )
    output = np.full(len(area), np.nan)
    np.divide(result, area, out=output, where=area > 0)
    return output


def publish(root):
    started = perf_counter()
    out = root / DESTINATION
    package = root / PACKAGE
    verified = read(out / "scientific_verification.json")
    assert verified["eligible_for_publication"]
    assert (
        read(out / "integration_complete.json")["complete"]
        and read(out / "confirmation_result.json")["passed"]
    )
    if package.exists():
        raise FileExistsError("V02-R publication already exists; preserve it")
    ctx = load_context(root)
    items = ctx["hemispheres"]
    cached_area = np.load(ctx["cache"] / "display_area.npy")
    expected = sum(np.asarray(x["weights"].sum(axis=1)).ravel() for x in items.values())
    np.testing.assert_allclose(expected, cached_area, rtol=1e-12, atol=1e-3)
    area = sum(
        x["weights"] @ x["data"]["active"].astype(float).ravel() for x in items.values()
    )
    assert np.all(area <= cached_area * (1 + 1e-12) + 1e-3)
    template = read(ctx["baseline"] / "display/manifest.json")
    assert len(area) == len(template["grid"]["cells"])
    package.mkdir(parents=True)
    display = package / "display"
    (display / "frames").mkdir(parents=True)
    shutil.copyfile(root / CONFIG, package / "configuration.toml")
    shutil.copyfile(ctx["baseline"] / "display/depth.bin", display / "depth.bin")
    model = {}
    for h in items:
        with xr.open_dataset(out / f"model_{h}_monthly.nc") as d:
            model[h] = d.temperature_anomaly.values.copy()
    pool = {k: [] for k in IDS}
    frames = []
    for i in range(61):
        fields = [aggregate({h: v[i] for h, v in model.items()}, items, area)]
        for key in IDS[1:]:
            if i == 0:
                fields.append(np.full(len(area), np.nan))
            else:
                values = {}
                for h in items:
                    with xr.open_dataset(
                        production_path(root, "model", h, BASELINE_MONTHS[i])
                        / "tendencies.nc"
                    ) as d:
                        values[h] = d[key].values.copy()
                fields.append(aggregate(values, items, area))
        f = display / f"frames/{i:04d}.bin"
        np.asarray(fields, dtype="<f8").tofile(f)
        frames.append({"file": f"frames/{i:04d}.bin", "sha256": checksum(f)})
        if i > 0:
            for key, value in zip(IDS, fields):
                pool[key].append(value)
    populations = {}
    scales = {}
    for key in IDS:
        values = np.asarray(pool[key])
        valid = np.isfinite(values) & (area[None] > 0)
        weight = np.broadcast_to(area, values.shape)
        limit = float(percentile(abs(values[valid]), weight[valid], [99.5])[0])
        assert limit > 0
        populations[key] = [-limit, -limit, limit, limit]
        scales[key] = {
            "fixed_symmetric_limit": limit,
            "units": "K" if key == "model" else "K/day",
            "selection": "Area-weighted99.5percentile of absolute display wet-footprint values over60completed intervals; initialization excluded",
            "area_time_percent_outside": float(
                100
                * np.sum(weight[valid & (abs(values) > limit)])
                / np.sum(weight[valid])
            ),
            "finite_value_percent_outside": float(
                100 * np.mean(abs(values[valid]) > limit)
            ),
            "per_frame_finite_percent_outside": [None]
            + [float(100 * np.mean(abs(v[np.isfinite(v)]) > limit)) for v in values],
        }
    covered = sum(
        x["weights"] @ x["data"]["core"].astype(float).ravel() for x in items.values()
    )
    coverage = np.full(len(area), np.nan)
    np.divide(covered, area, out=coverage, where=area > 0)
    assert np.nanmin(coverage) >= -1e-12 and np.nanmax(coverage) <= 1 + 1e-12
    coverage.astype("<f4").tofile(display / "coverage.bin")
    days = verified["maximum_days"]
    manifest = {
        **template,
        "format": "fixed-layer-eight-f64-v1",
        "name": "📌 V02 — Fixed-Layer Temperature Baseline",
        "role": "v02r_fixed_layer_baseline",
        "parameters": {
            **template["parameters"],
            "implicit_method": "crank_nicolson",
            "splitting": "ABA",
            "max_coupling_days": days,
            "cg_rtol": 1e-14,
            "circulation_source": "cnes_cls22_supplied",
            "circulation_support": "e3_complete_known_faces",
            "initialization": "zero",
        },
        "frames": frames,
        "frameLabels": ["Zero initialization ·1February1979"]
        + [
            f"Completed endpoint · {template['timestamps'][i][:10]} · integrated {template['months'][i]}"
            for i in range(1, 61)
        ],
        "description": "V02-R fixed-layer temperature anomaly Theta prime over fixed geographically varying late-winter H, not strictly SST. Exact zero initialization; supplied CNES/E3, original forcing and physical coefficients. Temperature is a completed endpoint; tendencies are actual integrated cellwise increments / preceding real month. No depth-averaged observational validation. Original stopped V02 gate remains failed.",
        "populations": {
            **template["populations"],
            "sst": populations["model"],
            "difference": populations["model"],
        },
        "fixedLayer": {
            "format": "v02r-eight-f64-v1",
            "couplingDays": days,
            "layers": [
                {"id": k, "name": n, "units": "K" if i == 0 else "K/day"}
                for i, (k, n) in enumerate(zip(IDS, NAMES))
            ],
            "populations": populations,
            "coverageFile": "coverage.bin",
        },
        "display_scales": scales,
        "configuration_identity": checksum(root / CONFIG),
    }
    write_json(display / "manifest.json", manifest)
    write_json(
        package / "publication.json",
        {
            "scientific_verification_sha256": checksum(
                out / "scientific_verification.json"
            ),
            "configuration_sha256": checksum(root / CONFIG),
            "code_sha256": code_records(root),
            "scientific_directory": DESTINATION,
            "original_V02_failed_gate_unchanged": True,
            "display_precision": "8float64channels, little-endian, layers in manifest order; picking uses unrounded values",
            "display_geometry": "Unchanged original wet-footprint overlap / active area; source values not clipped",
            "initial_tendencies": "Unavailable; NaN in stored channels1..7 atframe0",
            "native_scientific_data": "Full float64 computational monthly states and actual interval means retained independently of display aggregation",
        },
    )
    write_json(
        package / "integrity.json",
        {
            str(p.relative_to(package)): checksum(p)
            for p in package.rglob("*")
            if p.is_file()
        },
    )
    verify_pinned(display)
    catalog = root / "configs/pinned_experiments.toml"
    before = read(out / "preservation_before.json")["configs/pinned_experiments.toml"]
    assert checksum(catalog) == before
    shutil.copyfile(catalog, out / "catalogue_before.toml")
    with catalog.open("a") as f:
        f.write(
            '\n[experiments.v02_fixed_layer_baseline]\nname = "📌 V02 — Fixed-Layer Temperature Baseline"\ndirectory = "runs/pinned_experiments/v02r_fixed_layer_baseline/display"\nkind = "sst"\nregenerate = "Preserve accepted V02-R; use experiments/run_v02r_fixed_layer_baseline.py verify"\n'
        )
    write_json(
        out / "publication_summary.json",
        {
            "package": PACKAGE,
            "seconds": perf_counter() - started,
            "display_scales": scales,
            "manifest_sha256": checksum(display / "manifest.json"),
            "integrity_sha256": checksum(package / "integrity.json"),
        },
    )
    return {
        "package": PACKAGE,
        "publication_seconds": perf_counter() - started,
        "frames": 61,
        "layers": 8,
    }
