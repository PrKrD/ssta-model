"""S04 five-weight comparison using the S02 estimators and common geometry."""

import csv
import json
from pathlib import Path

import numpy as np
import xarray as xr

from ssta_model.analysis.historical_transport import (
    REGION_NAMES,
    metrics,
    region_cells,
    samples,
)
from ssta_model.analysis.transport_tendencies import snapshot, weighted, write_csv
from ssta_model.blended_advection import DESTINATION, gate
from ssta_model.data.preview_history import BASELINE_MONTHS
from ssta_model.historical_transport import load_context, verify_records
from ssta_model.physics.ekman_mean_gradient import spherical_gradient

ALPHAS = [0.0, 0.1, 0.25, 0.5, 1.0]
LABELS = ["baseline", "a", "b", "c", "s02_a"]


def percentile(values, weights, quantiles):
    use = np.isfinite(values) & np.isfinite(weights) & (weights > 0)
    a, w = values[use], weights[use]
    if not len(a):
        return np.full(len(quantiles), np.nan)
    order = np.argsort(a)
    a, w = a[order], w[order]
    return np.interp(np.asarray(quantiles) / 100, (np.cumsum(w) - 0.5 * w) / w.sum(), a)


def analyse(root):
    root = Path(root)
    output = root / DESTINATION
    report = gate(root)
    if (output / "comparison.nc").exists():
        raise FileExistsError("Existing S04 analysis preserved")
    context = load_context(root)
    with xr.open_dataset(
        root / "runs/scientific_analysis/s02_historical_transport/comparison.nc"
    ) as ds:
        base_view = ds.temperature.sel(experiment="baseline").values
        end_view = ds.temperature.sel(experiment="a").values
        era = ds.ERA5.values
        lat = ds.latitude.values
        lon = ds.longitude.values
        area = ds.area.values
    model = {"baseline": base_view, "s02_a": end_view}
    states = {}
    gradient = {}
    core_temps = {}
    local = []
    original_locations = list(
        csv.DictReader(
            (
                root
                / "runs/scientific_analysis/s03_historical_transport_audit/locations.csv"
            ).open()
        )
    )
    for h, item in context["hemispheres"].items():
        data, grid = item["data"], item["grid"]
        idx = grid.active
        states["baseline", h] = item["baseline"].sst_anomaly.values
        with xr.open_dataset(
            root / f"runs/pinned_experiments/s02_a/model/{h}.nc"
        ) as ds:
            states["s02_a", h] = ds.sst_anomaly.values
        for label in LABELS:
            if label in "abc" and len(label) == 1:
                with xr.open_dataset(
                    root / f"runs/pinned_experiments/s04_{label}/model/{h}.nc"
                ) as ds:
                    states[label, h] = ds.sst_anomaly.values
            field = states[label, h]
            core_temps[label, h] = field.reshape(61, -1)[:, idx]
            ordinary = abs(data["latitude"]) != 90
            grad = np.full_like(field, np.nan)
            for i, f in enumerate(field):
                gx, gy = spherical_gradient(
                    f[ordinary],
                    data["latitude"][ordinary],
                    data["longitude"],
                    data["active"][ordinary],
                )
                grad[i, ordinary] = np.hypot(gx, gy)
            gradient[label, h] = grad
            for loc in [r for r in original_locations if r["hemisphere"] == h]:
                native = int(loc["native_index"])
                for i, month in enumerate(BASELINE_MONTHS):
                    local.append(
                        dict(
                            id=loc["id"],
                            alpha=ALPHAS[LABELS.index(label)],
                            month=str(month),
                            temperature_K=float(field[i].ravel()[native]),
                        )
                    )
            if label not in ["a", "b", "c"]:
                continue
            alpha = ALPHAS[LABELS.index(label)]
            tendency = np.full((61, 4, len(idx)), np.nan)
            for i in range(1, 61):
                control = item["baseline"].control_boundary.values[i].ravel()
                boundary = 0.5 * (
                    control[grid.native_left[grid.open]]
                    + control[grid.native_right[grid.open]]
                )
                instantaneous, _ = snapshot(
                    grid, field[i], boundary, item["original"].paired_lambda.values
                )
                tendency[i, 1] = (1 - alpha) * instantaneous[0]
                tendency[i, 2] = (
                    alpha * item["original"].historical_tendency.values[i - 1, 0]
                )
                tendency[i, 0] = tendency[i, 1] + tendency[i, 2]
                tendency[i, 3] = instantaneous[1]
            ds = xr.Dataset(
                {
                    "tendency": (("time", "process", "cell"), tendency),
                    "native_index": ("cell", idx),
                    "interior": ("cell", item["original"].interior.values.astype("i1")),
                    "area": ("cell", data["area"].ravel()[idx]),
                    "gradient_magnitude": (("time", "latitude", "longitude"), grad),
                },
                coords={
                    "time": (BASELINE_MONTHS + 1).astype("datetime64[ns]"),
                    "process": [
                        "advection",
                        "prognostic_advection",
                        "historical_advection",
                        "obduction",
                    ],
                    "cell": np.arange(len(idx)),
                    "latitude": data["latitude"],
                    "longitude": data["longitude"],
                },
                attrs={
                    "alpha": alpha,
                    "snapshot_convention": "Prognostic RHS at saved states and original matched-control endpoint; historical source is actual monthly-constant alpha*A_o; initial tendencies unavailable",
                    "paired_interpretation": "Physical volume graph unchanged; no full single-tracer combined temperature identity claimed",
                },
            )
            ds.tendency.attrs["units"] = "K s-1"
            ds.gradient_magnitude.attrs["units"] = "K m-1"
            ds.to_netcdf(
                root / f"runs/pinned_experiments/s04_{label}/model/{h}_transport.nc",
                encoding={
                    k: {"zlib": True, "complevel": 4}
                    for k in ["tendency", "gradient_magnitude"]
                },
            )
    for label in ["a", "b", "c"]:
        value = np.zeros_like(era)
        for h, item in context["hemispheres"].items():
            value += np.stack(
                [
                    item["weights"] @ np.where(item["data"]["active"], f, 0).ravel()
                    for f in states[label, h]
                ]
            )
        np.divide(value, area[None], out=value, where=area[None] > 0)
        value[:, area == 0] = np.nan
        model[label] = value
    rows, monthly, lag, extremes, gradrows = [], [], [], [], []
    spatial = {}
    extreme_locations = []
    from ssta_model.analysis.baseline_sst import persistence

    for scope in ["full_active_viewer", "supported_interior"]:
        if scope == "full_active_viewer":
            fields = model
            observed = era
            w = area
            latitude = lat
            longitude = lon
        else:
            masks = {
                h: item["original"].interior.values.astype(bool)
                for h, item in context["hemispheres"].items()
            }
            fields = {
                label: np.concatenate(
                    [core_temps[label, h][:, masks[h]] for h in context["hemispheres"]],
                    axis=1,
                )
                for label in LABELS
            }
            observed = np.concatenate(
                [
                    np.r_[
                        np.full((1, int(masks[h].sum())), np.nan),
                        item["original"].historical_temperature.values[:, masks[h]],
                    ]
                    for h, item in context["hemispheres"].items()
                ],
                axis=1,
            )
            w = np.concatenate(
                [
                    item["data"]["area"].ravel()[item["grid"].active[masks[h]]]
                    for h, item in context["hemispheres"].items()
                ]
            )
            latitude = np.concatenate(
                [
                    np.broadcast_to(
                        item["data"]["latitude"][:, None], item["grid"].shape
                    ).ravel()[item["grid"].active[masks[h]]]
                    for h, item in context["hemispheres"].items()
                ]
            )
            longitude = np.concatenate(
                [
                    np.broadcast_to(
                        item["data"]["longitude"][None], item["grid"].shape
                    ).ravel()[item["grid"].active[masks[h]]]
                    for h, item in context["hemispheres"].items()
                ]
            )
        for label, alpha in zip(LABELS, ALPHAS):
            f = fields[label]
            reference = (1 - alpha) * fields["baseline"] + alpha * fields["s02_a"]
            for season in ["all", "winter"]:
                sample = samples(BASELINE_MONTHS[1:], latitude, season)
                for region in REGION_NAMES:
                    mask = region_cells(latitude, longitude, region)
                    stat, mean, std, std_obs, series = metrics(
                        f[1:, mask],
                        observed[1:, mask],
                        fields["baseline"][1:, mask],
                        w[mask],
                        sample[:, mask],
                    )
                    stat["deviation_from_linear_interpolation_rms_K"] = np.sqrt(
                        weighted(
                            (f[1:, mask] - reference[1:, mask]) ** 2,
                            np.broadcast_to(w[mask], (60, int(mask.sum())))
                            * sample[:, mask],
                        )
                    )
                    if season == "winter" and region == "Global":
                        stat["regional_mean_series_variance_K2"] = np.nan
                    rows.append(
                        dict(
                            alpha=alpha,
                            experiment=label,
                            scope=scope,
                            season=season,
                            region=region,
                            **stat,
                        )
                    )
                    if scope == "full_active_viewer" and region == "Global":
                        spatial[label, season] = (mean, std, std_obs)
                    if season == "all":
                        lag.append(
                            dict(
                                alpha=alpha,
                                scope=scope,
                                region=region,
                                **persistence(series),
                            )
                        )
                        obs_series = np.array(
                            [weighted(v, w[mask]) for v in observed[1:, mask]]
                        )
                        for i in range(60):
                            monthly.append(
                                dict(
                                    alpha=alpha,
                                    scope=scope,
                                    region=region,
                                    month=str(BASELINE_MONTHS[i + 1]),
                                    temperature_K=float(series[i]),
                                    ERA5_K=float(obs_series[i]),
                                )
                            )
    for label, alpha in zip(LABELS, ALPHAS):
        for season in ["all", "winter"]:
            # Native computational extrema and area-time percentiles preserve the
            # actual saved amplitudes rather than smoothing them onto viewer tiles.
            values = []
            weights = []
            gvalues = []
            locations = []
            for h, item in context["hemispheres"].items():
                data = item["data"]
                active = data["active"]
                indices = np.flatnonzero(active)
                yy, xx = np.unravel_index(indices, active.shape)
                la = data["latitude"][yy]
                lo = data["longitude"][xx]
                sample = samples(BASELINE_MONTHS[1:], la, season)
                v = states[label, h][1:].reshape(60, -1)[:, indices]
                g = gradient[label, h][1:].reshape(60, -1)[:, indices]
                w = data["area"].ravel()[indices]
                values.append(v)
                weights.append(np.broadcast_to(w, v.shape) * sample)
                gvalues.append(g)
                for kind, sign in [("maximum", 1), ("minimum", -1)]:
                    score = np.where(sample, sign * v, -np.inf)
                    t, c = np.unravel_index(np.argmax(score), score.shape)
                    native = int(indices[c])
                    packed = np.flatnonzero(item["grid"].active == native)
                    locations.append(
                        dict(
                            alpha=alpha,
                            season=season,
                            hemisphere=h,
                            kind=kind,
                            value_K=float(v[t, c]),
                            month=str(BASELINE_MONTHS[t + 1]),
                            latitude=float(la[c]),
                            longitude=float((lo[c] + 180) % 360 - 180),
                            native_index=native,
                            transport_supported=bool(len(packed)),
                            interior=bool(item["original"].interior.values[packed[0]])
                            if len(packed)
                            else False,
                            boundary_adjacent=bool(
                                item["exchange"]["boundary_adjacent"].ravel()[native]
                            ),
                        )
                    )
                for scope, mask in [
                    ("full_active_computational", np.ones(len(indices), bool)),
                    (
                        "supported_interior",
                        np.isin(
                            indices,
                            item["grid"].active[
                                item["original"].interior.values.astype(bool)
                            ],
                        ),
                    ),
                    (
                        "boundary_influenced",
                        np.isin(
                            indices,
                            item["grid"].active[
                                ~item["original"].interior.values.astype(bool)
                            ],
                        ),
                    ),
                ]:
                    for region in REGION_NAMES:
                        use = mask & region_cells(la, lo, region)
                        wg = np.broadcast_to(w, g.shape) * sample * use
                        if wg.sum() == 0:
                            continue
                        gradrows.append(
                            dict(
                                alpha=alpha,
                                hemisphere=h,
                                scope=scope,
                                season=season,
                                region=region,
                                area_time_m2_months=float(wg.sum()),
                                gradient_rms_K_m=float(np.sqrt(weighted(g * g, wg))),
                                maximum_abs_K=float(
                                    np.max(
                                        abs(v[np.broadcast_to(use, v.shape) & sample])
                                    )
                                ),
                                exceedance_3K=weighted((abs(v) > 3).astype(float), wg),
                                exceedance_5K=weighted((abs(v) > 5).astype(float), wg),
                                exceedance_10K=weighted(
                                    (abs(v) > 10).astype(float), wg
                                ),
                                rms_deviation_linear_K=float(
                                    np.sqrt(
                                        weighted(
                                            (
                                                v
                                                - (
                                                    (1 - alpha)
                                                    * states["baseline", h][1:].reshape(
                                                        60, -1
                                                    )[:, indices]
                                                    + alpha
                                                    * states["s02_a", h][1:].reshape(
                                                        60, -1
                                                    )[:, indices]
                                                )
                                            )
                                            ** 2,
                                            wg,
                                        )
                                    )
                                ),
                            )
                        )
            a = np.concatenate(values, axis=1)
            w = np.concatenate(weights, axis=1)
            g = np.concatenate(gvalues, axis=1)
            quantile = percentile(a.ravel(), w.ravel(), [1, 5, 50, 95, 99])
            global_max = max(
                (r for r in locations if r["kind"] == "maximum"),
                key=lambda r: r["value_K"],
            )
            global_min = min(
                (r for r in locations if r["kind"] == "minimum"),
                key=lambda r: r["value_K"],
            )
            extremes.append(
                dict(
                    alpha=alpha,
                    season=season,
                    maximum_K=global_max["value_K"],
                    minimum_K=global_min["value_K"],
                    maximum_abs_K=max(
                        abs(global_max["value_K"]), abs(global_min["value_K"])
                    ),
                    p01_K=quantile[0],
                    p05_K=quantile[1],
                    p50_K=quantile[2],
                    p95_K=quantile[3],
                    p99_K=quantile[4],
                    absolute_p99_K=percentile(abs(a).ravel(), w.ravel(), [99])[0],
                    exceedance_3K=weighted((abs(a) > 3).astype(float), w),
                    exceedance_5K=weighted((abs(a) > 5).astype(float), w),
                    exceedance_10K=weighted((abs(a) > 10).astype(float), w),
                    gradient_rms_K_m=float(np.sqrt(weighted(g * g, w))),
                )
            )
            extreme_locations.extend(locations)
    for name, table in [
        ("statistics", rows),
        ("regional_monthly", monthly),
        ("extremes", extremes),
        ("extreme_locations", extreme_locations),
        ("gradient_boundary_statistics", gradrows),
        ("s03_location_series", local),
    ]:
        write_csv(output / f"{name}.csv", table)
    (output / "lag_correlations.json").write_text(
        json.dumps(lag, indent=2, allow_nan=False)
    )
    ds = xr.Dataset(
        {
            "temperature": (
                ("experiment", "time", "cell"),
                np.stack([model[label] for label in LABELS]),
            ),
            "ERA5": (("time", "cell"), era),
            "area": ("cell", area),
        },
        coords={
            "experiment": LABELS,
            "alpha": ("experiment", ALPHAS),
            "time": (BASELINE_MONTHS + 1).astype("datetime64[ns]"),
            "cell": np.arange(len(lat)),
            "latitude": ("cell", lat),
            "longitude": ("cell", lon),
        },
        attrs={
            "interpretation": "Same full-precision viewer wet-footprint geometry and reference as S02; integrated-month statistics exclude initialization"
        },
    )
    ds.temperature.attrs["units"] = "K"
    ds.ERA5.attrs["units"] = "K"
    ds.to_netcdf(
        output / "comparison.nc",
        encoding={name: {"zlib": True, "complevel": 4} for name in ds.data_vars},
    )
    spatial_fields(root)
    from ssta_model.analysis.blended_advection_figures import figures

    figures(
        rows,
        extremes,
        gradrows,
        spatial,
        model,
        era,
        lat,
        lon,
        monthly,
        local,
        original_locations,
        root,
        output,
    )
    verify_records(root, report["protected_before"])
    return context


def spatial_fields(root):
    """Full-precision map fields derived only from completed comparison states."""
    output = Path(root) / DESTINATION
    path = output / "spatial_statistics.nc"
    if path.exists():
        raise FileExistsError("Existing S04 spatial diagnostics preserved")
    with xr.open_dataset(output / "comparison.nc") as ds:
        ds.load()
    temperature = ds.temperature.values
    observed = ds.ERA5.values
    latitude = ds.latitude.values
    area = ds.area.values
    names = [
        "mean_anomaly",
        "temporal_std",
        "ERA5_temporal_std",
        "variability_ratio",
        "rms_nonlinear_response",
    ]
    fields = {name: np.full((5, 2, len(area)), np.nan) for name in names}
    for i, alpha in enumerate(ALPHAS):
        for j, season in enumerate(["all", "winter"]):
            sample = samples(BASELINE_MONTHS[1:], latitude, season)
            _, mean, std, obs, _ = metrics(
                temperature[i, 1:], observed[1:], temperature[0, 1:], area, sample
            )
            fields["mean_anomaly"][i, j] = mean
            fields["temporal_std"][i, j] = std
            fields["ERA5_temporal_std"][i, j] = obs
            np.divide(std, obs, out=fields["variability_ratio"][i, j], where=obs > 1e-8)
            difference = (
                temperature[i, 1:]
                - (1 - alpha) * temperature[0, 1:]
                - alpha * temperature[-1, 1:]
            )
            valid = sample & np.isfinite(difference)
            count = valid.sum(axis=0)
            np.divide(
                np.where(valid, difference**2, 0).sum(axis=0),
                count,
                out=fields["rms_nonlinear_response"][i, j],
                where=count > 0,
            )
            fields["rms_nonlinear_response"][i, j] = np.sqrt(
                fields["rms_nonlinear_response"][i, j]
            )
    result = xr.Dataset(
        {
            name: (("experiment", "season", "cell"), value)
            for name, value in fields.items()
        },
        coords={
            "experiment": LABELS,
            "alpha": ("experiment", ALPHAS),
            "season": ["all", "winter"],
            "cell": ds.cell.values,
            "latitude": ds.latitude,
            "longitude": ds.longitude,
        },
        attrs={
            "initialization": "Excluded",
            "geometry": "Identical common wet footprints to S02",
            "ratio_std_floor_K": 1e-8,
        },
    )
    for name in fields:
        result[name].attrs["units"] = "1" if name == "variability_ratio" else "K"
    result.to_netcdf(
        path,
        encoding={name: {"zlib": True, "complevel": 4} for name in result.data_vars},
    )
