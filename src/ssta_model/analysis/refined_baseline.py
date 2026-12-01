"""Focused N03 assessment reusing S02 masks, estimators and N02 diagnostics."""

import json
from pathlib import Path

import numpy as np
import xarray as xr

from ssta_model.analysis.baseline_sst import persistence
from ssta_model.analysis.blended_advection import percentile
from ssta_model.analysis.higher_order_coupling import roughness
from ssta_model.analysis.historical_transport import (
    REGION_NAMES,
    metrics,
    region_cells,
    samples,
)
from ssta_model.analysis.numerical_convergence import ENERGIES, scopes
from ssta_model.analysis.transport_tendencies import weighted, write_csv
from ssta_model.boundary_consistency import (
    difference_statistics,
    gradient_magnitude,
    write_json,
)
from ssta_model.data.prepare import checksum
from ssta_model.data.preview_history import BASELINE_MONTHS
from ssta_model.historical_transport import load_context
from ssta_model.refined_baseline import DESTINATION, PACKAGE, verify


def analyse(root):
    root = Path(root)
    out = root / DESTINATION
    package = root / PACKAGE
    if (out / "comparison.nc").exists():
        raise FileExistsError("N03 analysis already exists; preserve evidence")
    numerical = verify(root)
    context = load_context(root)
    manifest = json.loads((context["baseline"] / "display/manifest.json").read_text())
    cells = manifest["grid"]["cells"]
    lat = np.array([(c["north"] + c["south"]) / 2 for c in cells])
    lon = np.array([(c["east"] + c["west"]) / 2 for c in cells])
    with xr.open_dataset(context["baseline"] / "comparison.nc") as ds:
        original = ds.model.values
        era = ds.ERA5.values
        area = ds.display_area.values
    refined = np.zeros_like(original)
    native = []
    monthly = []
    textures = []
    budgets = []
    controls = []
    original_budgets = json.loads((context["baseline"] / "summary.json").read_text())[
        "diagnostics"
    ]
    for h, item in context["hemispheres"].items():
        data = item["data"]
        active = data["active"]
        a = data["area"]
        with xr.open_dataset(package / f"model/model_{h}.nc") as ds:
            new = ds.sst_anomaly.values
        old = item["baseline"].sst_anomaly.values
        with xr.open_dataset(package / f"model/control_{h}.nc") as ds:
            control = ds.sst_anomaly.values
        controls.append(
            {
                "hemisphere": h,
                **difference_statistics(
                    control[1:] - item["baseline"].control_boundary.values[1:],
                    np.broadcast_to(a, control[1:].shape),
                    np.broadcast_to(active, control[1:].shape),
                ),
            }
        )
        refined += np.stack(
            [item["weights"] @ np.where(active, v, 0).ravel() for v in new]
        )
        difference = new - old
        for scope, mask in scopes(root, item, h, 1).items():
            if not mask.any():
                continue
            use = np.broadcast_to(mask, difference[1:].shape)
            weights = np.broadcast_to(a, difference[1:].shape)
            stats = difference_statistics(difference[1:], weights, use)
            d = difference[1:][use]
            w = weights[use]
            maximum = np.where(use, abs(difference[1:]), -np.inf)
            t, y, x = np.unravel_index(maximum.argmax(), maximum.shape)
            native.append(
                {
                    "hemisphere": h,
                    "scope": scope,
                    **stats,
                    "mean_absolute_K": float(np.average(abs(d), weights=w)),
                    "signed_mean_K": float(np.average(d, weights=w)),
                    "maximum_month": str(BASELINE_MONTHS[t + 1]),
                    "maximum_timestamp": str(
                        (BASELINE_MONTHS[t + 1] + 1).astype("datetime64[D]")
                    ),
                    "maximum_latitude": float(data["latitude"][y]),
                    "maximum_longitude": float(data["longitude"][x]),
                    "signed_at_maximum_K": float(difference[t + 1, y, x]),
                }
            )
            for i in range(1, 61):
                monthly.append(
                    {
                        "hemisphere": h,
                        "scope": scope,
                        "month": str(BASELINE_MONTHS[i]),
                        **difference_statistics(difference[i], a, mask),
                        "mean_absolute_K": float(
                            np.average(abs(difference[i][mask]), weights=a[mask])
                        ),
                        "signed_mean_K": float(
                            np.average(difference[i][mask], weights=a[mask])
                        ),
                    }
                )
        # Monthly original/refined comparisons retain the same masks and independent gradients.
        for label, states in [("original", old), ("n03", new)]:
            for i in range(1, 61):
                r, m = roughness(states[i], item)
                grad = gradient_magnitude(states[i], data)
                use = np.isfinite(grad) & active
                p = percentile(states[i][active], a[active], [1, 2, 50, 98, 99])
                textures.append(
                    {
                        "experiment": label,
                        "hemisphere": h,
                        "month": str(BASELINE_MONTHS[i]),
                        "neighbour_contrast_rms_K": r,
                        "neighbour_contrast_maximum_K": m,
                        "gradient_rms_K_100km": float(
                            np.sqrt(np.average(grad[use] ** 2, weights=a[use])) * 1e5
                        ),
                        "minimum_K": float(states[i][active].min()),
                        "maximum_K": float(states[i][active].max()),
                        **{f"p{q}_K": float(v) for q, v in zip([1, 2, 50, 98, 99], p)},
                    }
                )
        for phase in ["model", "control"]:
            records = json.loads((package / f"{phase}_{h}_budgets.json").read_text())
            for i, b in enumerate(records):
                for key in ENERGIES:
                    old_record = original_budgets[h][phase][i]
                    budgets.append(
                        {
                            "hemisphere": h,
                            "phase": phase,
                            "month": b["month"],
                            "process": key,
                            "n03_J": b[key],
                            "original_J": old_record[key],
                            "difference_J": b[key] - old_record[key],
                        }
                    )
    np.divide(refined, area[None], out=refined, where=area[None] > 0)
    refined[:, area == 0] = np.nan
    rows = []
    series = {}
    spatial = {}
    direct = []
    for season in ["all", "winter"]:
        sample = samples(BASELINE_MONTHS[1:], lat, season)
        for name in REGION_NAMES:
            domain = region_cells(lat, lon, name)
            use = sample & domain[None]
            for label, m in [("original", original), ("n03", refined)]:
                values, mean, std, ostd, means = metrics(
                    m[1:], era[1:], original[1:], area, use
                )
                rows.append(
                    {"experiment": label, "region": name, "season": season, **values}
                )
                if name == "Global":
                    spatial[label, season] = std
                if season == "all":
                    series.setdefault(name, {})[label] = {
                        "mean_K": means.tolist(),
                        "persistence": persistence(means),
                    }
            if name == "Global":
                spatial["ERA5", season] = ostd
            valid = (
                use
                & np.isfinite(refined[1:])
                & np.isfinite(original[1:])
                & np.isfinite(era[1:])
                & (area > 0)[None]
            )
            d = refined[1:] - original[1:]
            w = np.broadcast_to(area, d.shape)
            direct.append(
                {
                    "region": name,
                    "season": season,
                    **difference_statistics(d, w, valid),
                    "mean_absolute_K": weighted(abs(d), w * valid),
                    "signed_mean_K": weighted(d, w * valid),
                }
            )
            if season == "all":
                observed = np.array(
                    [
                        weighted(
                            v,
                            area
                            * domain
                            * np.isfinite(o)
                            * np.isfinite(n)
                            * np.isfinite(v),
                        )
                        for v, o, n in zip(era[1:], original[1:], refined[1:])
                    ]
                )
                series[name]["ERA5"] = {
                    "mean_K": observed.tolist(),
                    "persistence": persistence(observed),
                }
    ds = xr.Dataset(
        {
            "original": (("time", "tile"), original),
            "n03": (("time", "tile"), refined),
            "ERA5": (("time", "tile"), era),
            "area": ("tile", area),
            "latitude": ("tile", lat),
            "longitude": ("tile", lon),
        },
        coords={
            "time": (BASELINE_MONTHS + 1).astype("datetime64[ns]"),
            "month": ("time", BASELINE_MONTHS.astype(str)),
        },
        attrs={
            "geometry": "Unchanged baseline/S02 complete wet-footprint common finite support",
            "statistics": "Initialization excluded; population variance ddof=0; equal month weight times physical area; winter DJF north/JJA south; interval-end model vs monthly surface ERA5, retrospective not independent skill",
        },
    )
    for key in ["original", "n03", "ERA5"]:
        ds[key].attrs["units"] = "K"
    for key, value in spatial.items():
        ds[f"{key[0]}_{key[1]}_temporal_std"] = ("tile", value)
        ds[f"{key[0]}_{key[1]}_temporal_std"].attrs["units"] = "K"
    ds["trajectory_rms_difference"] = (
        "tile",
        np.sqrt(np.mean((refined[1:] - original[1:]) ** 2, axis=0)),
    )
    ds.trajectory_rms_difference.attrs["units"] = "K"
    ds.to_netcdf(
        out / "comparison.nc",
        encoding={k: {"zlib": True, "complevel": 4} for k in ds.data_vars},
    )
    for filename, data in [
        ("era5_metrics.csv", rows),
        ("trajectory_differences.csv", direct),
        ("native_trajectory_differences.csv", native),
        ("monthly_native_differences.csv", monthly),
        ("texture_and_extremes.csv", textures),
        ("process_budgets.csv", budgets),
        ("control_differences.csv", controls),
    ]:
        write_csv(out / filename, data)
    write_json(out / "regional_series.json", series)
    # Descriptive texture ratios flag changes for interpretation; they do not assert universal CN stability.
    ratios = []
    for h in ["north", "south"]:
        for key in [
            "neighbour_contrast_rms_K",
            "neighbour_contrast_maximum_K",
            "gradient_rms_K_100km",
        ]:
            old = np.array(
                [
                    v[key]
                    for v in textures
                    if v["experiment"] == "original" and v["hemisphere"] == h
                ]
            )
            new = np.array(
                [
                    v[key]
                    for v in textures
                    if v["experiment"] == "n03" and v["hemisphere"] == h
                ]
            )
            ratios.append(
                {
                    "hemisphere": h,
                    "diagnostic": key,
                    "maximum_same_month_ratio": float((new / old).max()),
                }
            )
    write_json(
        out / "summary.json",
        {
            "numerical": numerical,
            "global_metrics": [r for r in rows if r["region"] == "Global"],
            "global_trajectory_difference": [
                r for r in direct if r["region"] == "Global"
            ],
            "native_maximum": max(native, key=lambda v: v["maximum_K"]),
            "texture_ratios": ratios,
            "control_differences": controls,
            "initialization_excluded": True,
        },
    )
    from ssta_model.analysis.refined_baseline_figures import figures

    figures(out, ds, rows, series, monthly, textures, package)
    comparison_descriptives(out)
    write_json(
        out / "analysis_integrity.json",
        {
            p.name: checksum(p)
            for p in out.iterdir()
            if p.is_file()
            and p.suffix != ".log"
            and p.name
            not in [
                "integration.log",
                "definition.json",
                "preservation_before.json",
                "catalogue_before.toml",
            ]
        },
    )
    print(json.dumps(json.loads((out / "summary.json").read_text()), indent=2))


def comparison_descriptives(out):
    """All three fields on identical wet-footprint support, without integration."""
    from ssta_model.physics.ekman_mean_gradient import spherical_gradient

    target = out / "comparison_descriptives.csv"
    if target.exists():
        raise FileExistsError("Existing comparison descriptives preserved")
    rows = []
    with xr.open_dataset(out / "comparison.nc") as ds:
        area = ds.area.values
        lat = ds.latitude.values
        lon = ds.longitude.values
        fields = {k: ds[k].values[1:] for k in ["original", "n03", "ERA5"]}
        common = (
            np.logical_and.reduce([np.isfinite(v) for v in fields.values()])
            & (area > 0)[None]
        )
        geometry = {}
        for h, domain in [("north", lat > 0), ("south", lat < 0)]:
            la = np.unique(lat[domain])
            lo = np.unique(lon[domain])
            y = np.searchsorted(la, lat[domain])
            x = np.searchsorted(lo, lon[domain])
            geometry[h] = (domain, la, lo, y, x)
        for i, month in enumerate(BASELINE_MONTHS[1:]):
            gradients = {}
            for label, value in fields.items():
                gradient = np.full(len(area), np.nan)
                for domain, la, lo, y, x in geometry.values():
                    raster = np.full((len(la), len(lo)), np.nan)
                    wet = np.zeros(raster.shape, bool)
                    raster[y, x] = value[i, domain]
                    wet[y, x] = common[i, domain]
                    gx, gy = spherical_gradient(raster, la, lo, wet)
                    gradient[domain] = np.hypot(gx, gy)[y, x]
                gradients[label] = gradient
            gradient_common = np.logical_and.reduce(
                [np.isfinite(v) for v in gradients.values()]
            )
            for region in REGION_NAMES:
                use = common[i] & region_cells(lat, lon, region)
                guse = gradient_common & use
                for label, value in fields.items():
                    p = percentile(value[i, use], area[use], [1, 2, 50, 98, 99])
                    rows.append(
                        {
                            "experiment": label,
                            "region": region,
                            "month": str(month),
                            "minimum_K": float(value[i, use].min()),
                            "maximum_K": float(value[i, use].max()),
                            **{
                                f"p{q}_K": float(v)
                                for q, v in zip([1, 2, 50, 98, 99], p)
                            },
                            "gradient_rms_K_100km": float(
                                np.sqrt(
                                    np.average(
                                        gradients[label][guse] ** 2, weights=area[guse]
                                    )
                                )
                                * 1e5
                            ),
                            "common_gradient_area_m2": float(area[guse].sum()),
                        }
                    )
    write_csv(target, rows)
    write_json(
        out / "comparison_descriptives_integrity.json",
        {
            "products": {target.name: checksum(target)},
            "definition": "All three fields; original S02 wet-footprint area/common finite support. Actual existing 0.5-degree tile centres rasterized without interpolation; original strict spherical-gradient stencil, common finite stencil across all three fields; initialization excluded. Monthly area-weighted empirical quantiles.",
        },
    )
