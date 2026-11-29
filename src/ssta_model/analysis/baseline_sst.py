"""Compact retrospective five-year diagnostics, without tuning or assimilation."""

import json

import numpy as np
import xarray as xr

from ssta_model.analysis.era5_comparison import REGIONS, region_mask
from ssta_model.data.preview_cache import load_cached


def monthly_statistics(values, area, active):
    selected = np.asarray(values)[:, active]
    weights = np.asarray(area)[active]
    if not np.isfinite(selected).all():
        raise ValueError("Missing active model states")
    mean = np.average(selected, axis=1, weights=weights)
    variance = np.average((selected - mean[:, None]) ** 2, axis=1, weights=weights)
    return {
        "area_m2": float(weights.sum()),
        "mean_K": mean.tolist(),
        "spatial_variance_K2": variance.tolist(),
        "minimum_K": selected.min(1).tolist(),
        "maximum_K": selected.max(1).tolist(),
    }


def persistence(series, maximum_lag=12):
    """Raw monthly regional/global mean Pearson lag correlations; no detrending.

    Five years is too short for precise persistence or interdecadal inference.
    AR(1) e-folding is reported only when 0<r1<1, as a descriptive approximation.
    """
    series = np.asarray(series, float)
    correlation = []
    for lag in range(1, min(maximum_lag, len(series) - 2) + 1):
        a, b = series[:-lag], series[lag:]
        valid = np.isfinite(a) & np.isfinite(b)
        correlation.append(
            float(np.corrcoef(a[valid], b[valid])[0, 1])
            if valid.sum() > 2 and np.std(a[valid]) > 0 and np.std(b[valid]) > 0
            else None
        )
    r = correlation[0] if correlation else None
    return {
        "lags_months": list(range(1, len(correlation) + 1)),
        "correlation": correlation,
        "AR1_efolding_months": float(-1 / np.log(r))
        if r is not None and 0 < r < 1
        else None,
        "definition": "Raw integrated-month regional/global mean series, initialization excluded; pairwise Pearson, no detrending or seasonal adjustment; short-sample descriptive diagnostic",
    }


def retrospective(model, observed, area, valid):
    model, observed, weights, valid = np.broadcast_arrays(model, observed, area, valid)
    use = valid & np.isfinite(model) & np.isfinite(observed) & (weights > 0)
    if not use.any():
        raise ValueError("No common retrospective support")
    a, b, w = model[use], observed[use], weights[use]
    ma, mb = np.average(a, weights=w), np.average(b, weights=w)
    va, vb = np.average((a - ma) ** 2, weights=w), np.average((b - mb) ** 2, weights=w)
    return {
        "rms_error_K": float(np.sqrt(np.average((a - b) ** 2, weights=w))),
        "bias_K": float(np.average(a - b, weights=w)),
        "model_variance_K2": float(va),
        "ERA5_variance_K2": float(vb),
        "weighted_correlation": float(
            np.average((a - ma) * (b - mb), weights=w) / np.sqrt(va * vb)
        )
        if va > 0 and vb > 0
        else None,
        "paired_cell_months": int(use.sum()),
        "area_time_weight_m2_months": float(w.sum()),
    }


def diagnose(root, folder, cache, history):
    denominator = np.load(cache / "display_area.npy")
    model = np.zeros_like(history["era5"])
    report = {
        "months": history["months"].astype(str).tolist(),
        "definition": "Fixed-layer temperature anomaly proxy; unchanged initial January 1979 ERA5 SST. Not exact surface SST.",
        "regions": {},
        "hemispheres": {},
        "persistence": {},
        "retrospective": {},
    }
    names = [
        "North Atlantic",
        "North Pacific",
        "South Atlantic",
        "Southern Indian Ocean",
    ]
    monthly = []
    for h in ["north", "south"]:
        data, _, weights = load_cached(cache, h)
        with xr.open_dataset(folder / f"model/{h}.nc") as source:
            values = source.sst_anomaly.values
            if values.dtype != np.dtype("f8"):
                raise ValueError("Scientific baseline storage lost float64")
            active = source.active.values == 1
            area = source.area.values
            info = monthly_statistics(values, area, active)
            report["hemispheres"][h] = info
            monthly.append(info)
            model += np.stack(
                [weights @ np.where(active, v, 0.0).ravel() for v in values]
            )
            for name in names:
                bounds = REGIONS[name]
                if bounds[0] != h:
                    continue
                mask = active & region_mask(source, bounds)
                stats = monthly_statistics(values, area, mask)
                report["regions"][name] = {
                    "bounds_hemisphere_south_north_west_east": list(bounds),
                    **stats,
                }
                report["persistence"][name] = persistence(stats["mean_K"][1:])
    np.divide(model, denominator[None], out=model, where=denominator[None] > 0)
    model[:, denominator == 0] = np.nan
    areas = np.array([v["area_m2"] for v in monthly])
    means = np.array([v["mean_K"] for v in monthly])
    mean = np.average(means, axis=0, weights=areas)
    variance = np.average(
        np.array([v["spatial_variance_K2"] for v in monthly])
        + (means - mean[None]) ** 2,
        axis=0,
        weights=areas,
    )
    report["global"] = {
        "area_m2": float(areas.sum()),
        "mean_K": mean.tolist(),
        "spatial_variance_K2": variance.tolist(),
        "minimum_K": np.min([v["minimum_K"] for v in monthly], axis=0).tolist(),
        "maximum_K": np.max([v["maximum_K"] for v in monthly], axis=0).tolist(),
    }
    report["persistence"]["Global"] = persistence(mean[1:])
    m = json.loads((folder / "display/manifest.json").read_text())
    lat = np.array([(c["south"] + c["north"]) / 2 for c in m["grid"]["cells"]])
    number = history["months"].astype(int) % 12 + 1
    winter = ((lat[None] > 0) & np.isin(number[:, None], [12, 1, 2])) | (
        (lat[None] < 0) & np.isin(number[:, None], [6, 7, 8])
    )
    for name, domain in [
        ("Global", np.ones(len(lat), bool)),
        ("North", lat > 0),
        ("South", lat < 0),
    ]:
        report["retrospective"][name] = {
            "all_integrated_months": retrospective(
                model[1:], history["era5"][1:], denominator, domain
            ),
            "winter_only": retrospective(
                model[1:], history["era5"][1:], denominator, winter[1:] & domain
            ),
        }
    summary = json.loads((folder / "summary.json").read_text())
    ledgers = summary["diagnostics"]
    report["heat_budgets"] = ledgers
    records = [r for h in ledgers.values() for r in h["model"]]
    max_residual = max(r["whole_step_relative_budget"] for r in records)
    if max_residual > 1e-8:
        raise ValueError("Baseline monthly budget tolerance failed")
    volume_relative = max(
        abs(r["paired_open_volume_residual_m3"])
        / max(r["paired_up_volume_m3"] + r["paired_down_volume_m3"], 1.0)
        for r in records
    )
    report["summary"] = {
        "states": len(history["months"]),
        "integrations_per_hemisphere": len(ledgers["north"]["model"]),
        "maximum_relative_monthly_heat_budget_residual": max_residual,
        "maximum_relative_volume_residual": volume_relative,
        "maximum_relative_advection_budget_residual": max(
            r["advection_relative_budget_residual"] for r in records
        ),
        "final_mean_K": float(mean[-1]),
        "final_spatial_variance_K2": float(variance[-1]),
        "minimum_K": min(report["global"]["minimum_K"]),
        "maximum_K": max(report["global"]["maximum_K"]),
        "comparison": report["retrospective"]["Global"],
    }
    report["retrospective_interpretation"] = (
        "Initialization excluded; model interval-end fixed-layer proxy versus ERA5 surface monthly means on complete common display wet footprints. DJF northern/JJA southern winters; historical in-sample regression and climatology, not independent forecast skill."
    )
    xr.Dataset(
        {
            "model": (("time", "tile"), model),
            "ERA5": (("time", "tile"), history["era5"]),
            "observation_area_fraction": (
                ("time", "tile"),
                history["observation_fraction"],
            ),
            "display_area": (("tile",), denominator),
        },
        coords={
            "time": (history["months"] + 1).astype("datetime64[ns]"),
            "tile": np.arange(len(lat)),
        },
        attrs={
            "interpretation": report["retrospective_interpretation"],
            "geometry": "display/manifest.json; unchanged viewer tiles",
        },
    ).to_netcdf(
        folder / "comparison.nc",
        encoding={
            k: {"zlib": True, "complevel": 4}
            for k in ["model", "ERA5", "observation_area_fraction", "display_area"]
        },
    )
    return report
