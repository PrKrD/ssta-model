"""In-sample, spatially chunked validation of imported stress anomaly fits."""

import json
from pathlib import Path
from time import perf_counter

import numpy as np
import xarray as xr

from ssta_model.data.model_inputs import spherical_cell_areas
from ssta_model.data.prepare import checksum
from ssta_model.data.wind_stress import EXTERNAL, validate_fit
from ssta_model.paths import resolve_path


def pattern_correlation(a, b, weights):
    x, y = a - np.average(a, weights=weights), b - np.average(b, weights=weights)
    denominator = np.sqrt(np.sum(weights * x * x) * np.sum(weights * y * y))
    return float(np.sum(weights * x * y) / denominator) if denominator > 0 else None


def validate_observations(root, raw_path):
    root, raw_path = Path(root), Path(raw_path)
    destination = root / "runs/time_varying_ekman_validation"
    destination.mkdir(parents=True, exist_ok=True)
    output = destination / "stress_validation.json"
    if output.exists():
        raise FileExistsError(
            "Existing validation evidence preserved; do not repeat full-data passes"
        )
    started = perf_counter()
    source_hash = checksum(raw_path)
    with xr.open_dataset(resolve_path(root, "data/processed/era5_ocean_mask.nc")) as d:
        area = spherical_cell_areas(d).values
    result = {
        "source": str(raw_path),
        "source_sha256": source_hash,
        "qualification": "In-sample 574-month reconstruction, original calendar-month climatologies, slope-only original PCs; not predictive skill",
        "hemispheres": {},
    }
    accum = {}
    fits = {}
    pcs = {}
    maps = {}
    from contextlib import ExitStack

    with ExitStack() as stack:
        raw = stack.enter_context(xr.open_dataset(raw_path))
        labels = raw.valid_time.values.astype("datetime64[M]")
        month = (labels.astype(int) % 12 + 1).astype(int)
        if (
            len(labels) != 574
            or labels[0] != np.datetime64("1979-01")
            or labels[-1] != np.datetime64("2026-10")
        ):
            raise ValueError("Stress dates differ from original regression sample")
        for h in ["north", "south"]:
            pc = stack.enter_context(
                xr.open_dataset(resolve_path(root, f"data/processed/{h}_pcs.nc"))
            )
            np.testing.assert_array_equal(
                pc.time.values.astype("datetime64[M]"), labels
            )
            pcs[h] = pc.standardized_pc.values
            result["hemispheres"][h] = {}
            for c in ["eastward", "northward"]:
                fits[h, c] = stack.enter_context(
                    xr.open_dataset(resolve_path(root, EXTERNAL) / f"{h}_{c}.nc")
                )
                validate_fit(fits[h, c], h, c, raw.latitude, raw.longitude)
        for component, variable, param in [
            ("eastward", "avg_iews", 235041),
            ("northward", "avg_inss", 235042),
        ]:
            field = raw[variable]
            if (
                field.attrs.get("GRIB_paramId") != param
                or field.attrs.get("units") != "N m**-2"
                or field.attrs.get("GRIB_stepType") != "avgad"
            ):
                raise ValueError("Raw stress rate identity/units differ")
            for h in ["north", "south"]:
                accum[h] = {
                    "weight": 0.0,
                    "sse": 0.0,
                    "target_ss": 0.0,
                    "prediction_ss": 0.0,
                    "residual_variance": 0.0,
                    "target_mean": 0.0,
                    "prediction_mean": 0.0,
                    "intercept_max": 0.0,
                    "mean_564_rms_sum": 0.0,
                    "mean_574_rms_sum": 0.0,
                    "max_saved_rmse_error": 0.0,
                    "max_saved_r2_error": 0.0,
                    "pattern": {
                        n: np.zeros(574) for n in ["w", "sx", "sy", "sxx", "syy", "sxy"]
                    },
                    "regions": {
                        n: {
                            "w": 0.0,
                            "sse": np.zeros(574),
                            "target_ss": np.zeros(574),
                            "sx": np.zeros(574),
                            "sy": np.zeros(574),
                        }
                        for n in [
                            "all",
                            "Atlantic_sector",
                            "Indian_sector",
                            "Pacific_sector",
                        ]
                    },
                    "seasons": {
                        n: {"sse": 0.0, "obs_var_sum": 0.0, "pred_var_sum": 0.0, "n": 0}
                        for n in ["DJF", "MAM", "JJA", "SON"]
                    },
                }
                maps[h] = {
                    n: np.full((721, 1440), np.nan, dtype="f4")
                    for n in ["r2", "temporal_correlation"]
                }
            for y in range(0, 721, 121):
                ys = slice(y, min(721, y + 121))
                latitude = raw.latitude.values[ys]
                for x in range(0, 1440, 240):
                    xs = slice(x, min(1440, x + 240))
                    longitude = raw.longitude.values[xs]
                    observed = field.isel(latitude=ys, longitude=xs).values.astype("f8")
                    for h in ["north", "south"]:
                        selection = latitude >= 20 if h == "north" else latitude <= -20
                        if not selection.any():
                            continue
                        indices = np.flatnonzero(selection)
                        global_indices = np.arange(y, min(721, y + 121))[selection]
                        fit = fits[h, component].isel(
                            latitude=global_indices, longitude=xs
                        )
                        beta = fit.coefficient.values
                        clim = fit.monthly_climatology.values
                        valid = np.isfinite(beta).all(0) & (fit.ocean_mask.values == 1)
                        if not valid.any():
                            continue
                        target = observed[:, indices, :].copy() - clim[month - 1]
                        if not np.isfinite(target[:, valid]).all():
                            raise ValueError(
                                "Raw stress missing on declared complete regression support"
                            )
                        pred = (pcs[h] @ beta[:, valid]).reshape(574, -1)
                        obs = target[:, valid]
                        w = area[global_indices, xs][valid]
                        residual = pred - obs
                        total_weight = w.sum()
                        a = accum[h]
                        obsvar = np.var(obs, axis=0)
                        predvar = np.var(pred, axis=0)
                        resvar = np.var(residual, axis=0)
                        sse = np.mean(residual * residual, axis=0)
                        a["weight"] += float(total_weight)
                        a["sse"] += float(np.sum(w * sse))
                        a["target_ss"] += float(np.sum(w * obsvar))
                        a["prediction_ss"] += float(np.sum(w * predvar))
                        a["residual_variance"] += float(np.sum(w * resvar))
                        a["target_mean"] += float(np.sum(w * obs.mean(0)))
                        a["prediction_mean"] += float(np.sum(w * pred.mean(0)))
                        a["intercept_max"] = max(
                            a["intercept_max"],
                            float(np.max(abs(fit.intercept.values[valid]))),
                        )
                        a["mean_564_rms_sum"] += float(
                            np.sum(w * (pcs[h][:564].mean(0) @ beta[:, valid]) ** 2)
                        )
                        a["mean_574_rms_sum"] += float(
                            np.sum(w * (pcs[h].mean(0) @ beta[:, valid]) ** 2)
                        )
                        rmse = np.sqrt(sse)
                        r2 = 1 - sse / obsvar
                        a["max_saved_rmse_error"] = max(
                            a["max_saved_rmse_error"],
                            float(np.max(abs(rmse - fit.rmse.values[valid]))),
                        )
                        a["max_saved_r2_error"] = max(
                            a["max_saved_r2_error"],
                            float(np.nanmax(abs(r2 - fit.r_squared.values[valid]))),
                        )
                        covariance = np.mean(
                            (obs - obs.mean(0)) * (pred - pred.mean(0)), axis=0
                        )
                        corr = covariance / np.sqrt(obsvar * predvar)
                        for n, values in [("r2", r2), ("temporal_correlation", corr)]:
                            tile = maps[h][n][global_indices, xs].copy()
                            tile[valid] = values
                            maps[h][n][global_indices, xs] = tile
                        a["pattern"]["w"] += total_weight
                        for n, values in [
                            ("sx", obs),
                            ("sy", pred),
                            ("sxx", obs * obs),
                            ("syy", pred * pred),
                            ("sxy", obs * pred),
                        ]:
                            a["pattern"][n] += values @ w
                        for n, sector in [
                            ("all", np.ones(valid.shape, bool)),
                            (
                                "Atlantic_sector",
                                np.broadcast_to(
                                    (longitude >= 280) | (longitude < 20), valid.shape
                                ),
                            ),
                            (
                                "Indian_sector",
                                np.broadcast_to(
                                    (longitude >= 20) & (longitude < 120), valid.shape
                                ),
                            ),
                            (
                                "Pacific_sector",
                                np.broadcast_to(
                                    (longitude >= 120) & (longitude < 280), valid.shape
                                ),
                            ),
                        ]:
                            use = sector[valid]
                            r = a["regions"][n]
                            r["w"] += float(w[use].sum())
                            r["sse"] += (residual[:, use] ** 2) @ w[use]
                            r["target_ss"] += (obs[:, use] ** 2) @ w[use]
                            r["sx"] += obs[:, use] @ w[use]
                            r["sy"] += pred[:, use] @ w[use]
                        for season, months in [
                            ("DJF", [12, 1, 2]),
                            ("MAM", [3, 4, 5]),
                            ("JJA", [6, 7, 8]),
                            ("SON", [9, 10, 11]),
                        ]:
                            select = np.isin(month, months)
                            r = a["seasons"][season]
                            r["sse"] += float(np.sum((residual[select] ** 2) @ w))
                            r["obs_var_sum"] += (
                                float(np.sum(np.var(obs[select], axis=0) * w))
                                * select.sum()
                            )
                            r["pred_var_sum"] += (
                                float(np.sum(np.var(pred[select], axis=0) * w))
                                * select.sum()
                            )
                            r["n"] = int(select.sum())
                print(component, "latitude chunk", y, flush=True)
            for h in ["north", "south"]:
                a = accum[h]
                p = a["pattern"]
                cov = p["sxy"] - p["sx"] * p["sy"] / p["w"]
                den = np.sqrt(
                    (p["sxx"] - p["sx"] ** 2 / p["w"])
                    * (p["syy"] - p["sy"] ** 2 / p["w"])
                )
                pattern = np.divide(cov, den, out=np.full(574, np.nan), where=den > 0)
                temporal = maps[h]["temporal_correlation"]
                valid = np.isfinite(temporal)
                r = {
                    "area_m2": a["weight"],
                    "rmse_N_m2": float(np.sqrt(a["sse"] / a["weight"])),
                    "explained_variance": 1 - a["residual_variance"] / a["target_ss"],
                    "amplitude_ratio": float(
                        np.sqrt(a["prediction_ss"] / a["target_ss"])
                    ),
                    "residual_variance_N2_m4": a["residual_variance"] / a["weight"],
                    "observed_variance_N2_m4": a["target_ss"] / a["weight"],
                    "observed_sample_mean_N_m2": a["target_mean"] / a["weight"],
                    "reconstructed_sample_mean_N_m2": a["prediction_mean"]
                    / a["weight"],
                    "pattern_correlation_mean": float(np.nanmean(pattern)),
                    "temporal_correlation_area_mean": float(
                        np.average(temporal[valid], weights=area[valid])
                    ),
                    "intercept_max_abs_N_m2": a["intercept_max"],
                    "mean_anomaly_564_rms_N_m2": float(
                        np.sqrt(a["mean_564_rms_sum"] / a["weight"])
                    ),
                    "mean_anomaly_574_rms_N_m2": float(
                        np.sqrt(a["mean_574_rms_sum"] / a["weight"])
                    ),
                    "saved_fit_rmse_max_error": a["max_saved_rmse_error"],
                    "saved_fit_r2_max_error": a["max_saved_r2_error"],
                    "regions": {},
                    "seasons": {},
                }
                for name, region in a["regions"].items():
                    xx = region["sx"] / region["w"]
                    yy = region["sy"] / region["w"]
                    r["regions"][name] = {
                        "rmse_N_m2": float(np.sqrt(region["sse"].mean() / region["w"])),
                        "regional_mean_temporal_correlation": float(
                            np.corrcoef(xx, yy)[0, 1]
                        ),
                    }
                for name, v in a["seasons"].items():
                    r["seasons"][name] = {
                        "rmse_N_m2": float(np.sqrt(v["sse"] / v["n"] / a["weight"])),
                        "r_squared": 1 - v["sse"] / v["obs_var_sum"],
                        "amplitude_ratio": float(
                            np.sqrt(v["pred_var_sum"] / v["obs_var_sum"])
                        ),
                    }
                result["hemispheres"][h][component] = r
                if (
                    r["saved_fit_rmse_max_error"] > 1e-10
                    or r["saved_fit_r2_max_error"] > 1e-9
                ):
                    raise ValueError(
                        "Independent observations do not reproduce saved joint-fit diagnostics"
                    )
            plot_skill(
                destination, component, maps, raw.latitude.values, raw.longitude.values
            )
    if checksum(raw_path) != source_hash:
        raise RuntimeError("Raw ERA5 source changed")
    result["seconds"] = perf_counter() - started
    output.write_text(json.dumps(result, indent=2, allow_nan=False))
    return result


def plot_skill(destination, component, maps, latitude, longitude):
    import matplotlib

    matplotlib.use("Agg")
    import matplotlib.pyplot as plt

    lon = (longitude + 180) % 360 - 180
    order = np.argsort(lon)
    fig, axes = plt.subplots(2, 1, figsize=(11, 6), layout="constrained")
    for ax, h in zip(axes, ["north", "south"]):
        field = maps[h]["r2"]
        im = ax.pcolormesh(
            lon[order],
            latitude,
            field[:, order],
            vmin=0,
            vmax=1,
            cmap="viridis",
            shading="auto",
            rasterized=True,
        )
        ax.set(
            xlabel="Longitude °E",
            ylabel="Latitude °N",
            title=f"{h} PCs · {component} stress · in-sample explained variance",
        )
        ax.set_ylim((20, 90) if h == "north" else (-90, -20))
    fig.colorbar(
        im, ax=axes, label="R² (zero-centred anomaly reconstruction, 574 months)"
    )
    fig.savefig(destination / f"{component}_stress_skill.png", dpi=140)
    plt.close(fig)
