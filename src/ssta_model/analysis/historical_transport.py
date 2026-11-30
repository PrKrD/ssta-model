"""S02 comparisons, saved-state process interpretation, figures and viewer exports."""

import json
from pathlib import Path

import numpy as np
import xarray as xr

from ssta_model.analysis.baseline_sst import persistence, retrospective
from ssta_model.analysis.era5_comparison import REGIONS
from ssta_model.analysis.transport_tendencies import snapshot, weighted, write_csv
from ssta_model.data.preview_history import BASELINE_MONTHS
from ssta_model.historical_transport import ANALYSIS, load_context
from ssta_model.physics.ekman_mean_gradient import spherical_gradient

REGION_NAMES = [
    "Global",
    "North",
    "South",
    "North Atlantic",
    "North Pacific",
    "South Atlantic",
    "Southern Indian Ocean",
]


def region_cells(lat, lon, name):
    if name == "Global":
        return np.ones(len(lat), bool)
    if name in ["North", "South"]:
        return lat > 0 if name == "North" else lat < 0
    _, south, north, west, east = REGIONS[name]
    lon = (lon + 180) % 360 - 180
    return (
        (lat >= south)
        & (lat <= north)
        & (
            (lon >= west) & (lon < east)
            if west < east
            else (lon >= west) | (lon < east)
        )
    )


def samples(months, lat, season):
    number = months.astype("datetime64[M]").astype(int) % 12 + 1
    return (
        np.ones((len(months), len(lat)), bool)
        if season == "all"
        else ((lat[None] > 0) & np.isin(number[:, None], [12, 1, 2]))
        | ((lat[None] < 0) & np.isin(number[:, None], [6, 7, 8]))
    )


def metrics(m, o, base, area, sample):
    valid = sample & np.isfinite(m) & np.isfinite(o) & np.isfinite(base)
    r = retrospective(m, o, area, valid)
    w = np.broadcast_to(area, m.shape) * valid
    r["model_mean_anomaly_K"] = weighted(m, w)
    r["ERA5_mean_anomaly_K"] = weighted(o, w)
    r["difference_from_baseline_rms_K"] = np.sqrt(weighted((m - base) ** 2, w))
    count = valid.sum(axis=0)

    def temporal(value):
        mean = np.full(m.shape[1], np.nan)
        np.divide(
            np.where(valid, value, 0).sum(axis=0), count, out=mean, where=count > 0
        )
        var = np.full_like(mean, np.nan)
        np.divide(
            np.where(valid, (value - mean) ** 2, 0).sum(axis=0),
            count,
            out=var,
            where=count >= 2,
        )
        return mean, var

    mean, variance = temporal(m)
    _, observed_variance = temporal(o)
    for name, value in [("model", variance), ("ERA5", observed_variance)]:
        r[f"area_mean_local_temporal_variance_{name}_K2"] = weighted(value, area)
        r[f"area_mean_local_temporal_std_{name}_K"] = weighted(np.sqrt(value), area)
    denominator = weighted(observed_variance, area)
    r["temporal_std_rms_amplitude_ratio"] = (
        np.sqrt(weighted(variance, area) / denominator) if denominator > 0 else np.nan
    )
    monthly = np.array([weighted(a, wj) for a, wj in zip(m, w)])
    spatial = np.array(
        [weighted((a - mu) ** 2, wj) for a, mu, wj in zip(m, monthly, w)]
    )
    finite = np.isfinite(monthly)
    r["regional_mean_series_variance_K2"] = (
        float(np.var(monthly[finite])) if finite.any() else np.nan
    )
    r["mean_monthly_spatial_variance_K2"] = float(np.nanmean(spatial))
    r["valid_area_time_fraction"] = float(
        w.sum() / np.sum(np.broadcast_to(area, m.shape) * sample)
    )
    return r, mean, np.sqrt(variance), np.sqrt(observed_variance), monthly


def analyse(root):
    root = Path(root)
    output = root / ANALYSIS
    if (output / "comparison.nc").exists():
        raise FileExistsError("Completed S02 analysis preserved")
    context = load_context(root)
    manifest = json.loads((context["baseline"] / "display/manifest.json").read_text())
    cells = manifest["grid"]["cells"]
    lat = np.array([(c["south"] + c["north"]) / 2 for c in cells])
    lon = np.array([(c["west"] + c["east"]) / 2 for c in cells])
    area = np.load(context["cache"] / "display_area.npy")
    era = context["history"]["era5"]
    with xr.open_dataset(context["baseline"] / "comparison.nc") as ds:
        base_view = ds.model.values
    models = {"baseline": base_view}
    scientific = {}
    for variant in ["a", "b", "c"]:
        folder = root / f"runs/pinned_experiments/s02_{variant}"
        p = json.loads((folder / "configuration.json").read_text())
        fields = np.zeros_like(era)
        for h, item in context["hemispheres"].items():
            data, grid = item["data"], item["grid"]
            with xr.open_dataset(folder / f"model/{h}.nc") as ds:
                states = ds.sst_anomaly.values
            fields += np.stack(
                [
                    item["weights"] @ np.where(data["active"], s, 0).ravel()
                    for s in states
                ]
            )
            rate = item["original"].paired_lambda.values
            tendencies = np.full((61, 2, len(grid.active)), np.nan)
            for i in range(1, 61):
                control = item["baseline"].control_boundary.values[i].ravel()
                boundary = 0.5 * (
                    control[grid.native_left[grid.open]]
                    + control[grid.native_right[grid.open]]
                )
                calculated, _ = snapshot(grid, states[i], boundary, rate)
                for j, name in enumerate(["advection", "obduction"]):
                    tendencies[i, j] = (
                        item["original"].historical_tendency.values[i - 1, j]
                        if p[name + "_source"] == "historical"
                        else calculated[j]
                    )
            temperature = states.reshape(61, -1)[:, grid.active]
            signed = temperature[:, None] * tendencies
            active = rate > 0
            reinforce = np.full_like(temperature, np.nan)
            reinforce[1:, active] = (signed[1:, 1][:, active] > 0).astype(float)
            gradient = np.full_like(states, np.nan)
            ordinary = abs(data["latitude"]) != 90
            for i, state in enumerate(states):
                gx, gy = spherical_gradient(
                    state[ordinary],
                    data["latitude"][ordinary],
                    data["longitude"],
                    data["active"][ordinary],
                )
                gradient[i, ordinary] = np.hypot(gx, gy)
            ds = xr.Dataset(
                {
                    "tendency": (("time", "process", "cell"), tendencies),
                    "signed_second_moment_tendency": (
                        ("time", "process", "cell"),
                        signed,
                    ),
                    "obduction_reinforces": (("time", "cell"), reinforce),
                    "gradient_magnitude": (
                        ("time", "cell"),
                        gradient.reshape(61, -1)[:, grid.active],
                    ),
                    "native_index": ("cell", grid.active),
                    "interior": ("cell", item["original"].interior.values.astype("i1")),
                    "area": ("cell", data["area"].ravel()[grid.active]),
                },
                coords={
                    "time": (BASELINE_MONTHS + 1).astype("datetime64[ns]"),
                    "process": ["advection", "obduction"],
                    "cell": np.arange(len(grid.active)),
                },
                attrs={
                    "snapshot_convention": "Prognostic tendencies at saved interval ends with original matched-control endpoint boundary. Historical tendencies are actual monthly-constant sources; January unavailable.",
                    "parameters_json": json.dumps(p),
                },
            )
            ds.tendency.attrs["units"] = "K s-1"
            ds.signed_second_moment_tendency.attrs["units"] = "K2 s-1"
            ds.gradient_magnitude.attrs["units"] = "K m-1"
            ds.to_netcdf(
                folder / f"model/{h}_transport.nc",
                encoding={
                    k: {"zlib": True, "complevel": 4}
                    for k in [
                        "tendency",
                        "signed_second_moment_tendency",
                        "obduction_reinforces",
                        "gradient_magnitude",
                    ]
                },
            )
            scientific[variant, h] = (states, tendencies, reinforce, gradient)
        np.divide(fields, area[None], out=fields, where=area[None] > 0)
        fields[:, area == 0] = np.nan
        models[variant] = fields
    rows, monthly, lag, reinforcement, process_rows, strata = [], [], [], [], [], []
    spatial = {}
    for scope in ["full_active_viewer", "supported_interior"]:
        if scope == "full_active_viewer":
            mfields = models
            obs = era
            baseline = base_view
            w = area
            latitude = lat
            longitude = lon
        else:
            mfields = {}
            for variant in ["baseline", "a", "b", "c"]:
                parts = []
                for h, item in context["hemispheres"].items():
                    mask = item["original"].interior.values.astype(bool)
                    state = (
                        item["baseline"].sst_anomaly.values
                        if variant == "baseline"
                        else scientific[variant, h][0]
                    )
                    parts.append(state.reshape(61, -1)[:, item["grid"].active[mask]])
                mfields[variant] = np.concatenate(parts, axis=1)
            obs = np.concatenate(
                [
                    np.r_[
                        np.full(
                            (1, int(item["original"].interior.values.sum())), np.nan
                        ),
                        item["original"].historical_temperature.values[
                            :, item["original"].interior.values.astype(bool)
                        ],
                    ]
                    for item in context["hemispheres"].values()
                ],
                axis=1,
            )
            baseline = mfields["baseline"]
            w = np.concatenate(
                [
                    item["data"]["area"].ravel()[
                        item["grid"].active[
                            item["original"].interior.values.astype(bool)
                        ]
                    ]
                    for item in context["hemispheres"].values()
                ]
            )
            latitude = np.concatenate(
                [
                    np.broadcast_to(
                        item["data"]["latitude"][:, None], item["grid"].shape
                    ).ravel()[
                        item["grid"].active[
                            item["original"].interior.values.astype(bool)
                        ]
                    ]
                    for item in context["hemispheres"].values()
                ]
            )
            longitude = np.concatenate(
                [
                    np.broadcast_to(
                        item["data"]["longitude"][None], item["grid"].shape
                    ).ravel()[
                        item["grid"].active[
                            item["original"].interior.values.astype(bool)
                        ]
                    ]
                    for item in context["hemispheres"].values()
                ]
            )
        for variant, m in mfields.items():
            for season in ["all", "winter"]:
                sample = samples(BASELINE_MONTHS[1:], latitude, season)
                for region in REGION_NAMES:
                    mask = region_cells(latitude, longitude, region)
                    stats, mean, std, std_obs, series = metrics(
                        m[1:, mask],
                        obs[1:, mask],
                        baseline[1:, mask],
                        w[mask],
                        sample[:, mask],
                    )
                    if region == "Global" and season == "winter":
                        stats["regional_mean_series_variance_K2"] = np.nan
                    rows.append(
                        dict(
                            experiment=variant,
                            scope=scope,
                            season=season,
                            region=region,
                            **stats,
                        )
                    )
                    if scope == "full_active_viewer" and region == "Global":
                        spatial[variant, season] = (mean, std, std_obs)
                    if season == "all":
                        if scope == "full_active_viewer":
                            lag.append(
                                dict(
                                    experiment=variant,
                                    scope=scope,
                                    region=region,
                                    **persistence(series),
                                )
                            )
                        observed_series = np.array(
                            [weighted(a, w[mask]) for a in obs[1:, mask]]
                        )
                        for i in range(60):
                            monthly.append(
                                dict(
                                    experiment=variant,
                                    scope=scope,
                                    region=region,
                                    month=str(BASELINE_MONTHS[i + 1]),
                                    model_K=series[i],
                                    ERA5_K=observed_series[i],
                                )
                            )
    for variant in ["a", "b", "c"]:
        for h, item in context["hemispheres"].items():
            state, tend, reinforce, grad = scientific[variant, h]
            original = item["original"]
            grid = item["grid"]
            idx = grid.active
            latc = np.broadcast_to(
                item["data"]["latitude"][:, None], grid.shape
            ).ravel()[idx]
            lonc = np.broadcast_to(item["data"]["longitude"][None], grid.shape).ravel()[
                idx
            ]
            w = item["data"]["area"].ravel()[idx]
            theta = state.reshape(61, -1)[1:, idx]
            for season in ["all", "winter"]:
                sample = samples(BASELINE_MONTHS[1:], latc, season)
                for region in REGION_NAMES:
                    regionmask = region_cells(latc, lonc, region)
                    for scope, mask in [
                        ("supported", regionmask),
                        (
                            "interior",
                            regionmask & original.interior.values.astype(bool),
                        ),
                        (
                            "boundary_influenced",
                            regionmask & ~original.interior.values.astype(bool),
                        ),
                    ]:
                        if not mask.any():
                            continue
                        weights = np.broadcast_to(w, theta.shape) * sample * mask
                        reinforcement.append(
                            dict(
                                experiment=variant,
                                hemisphere=h,
                                season=season,
                                region=region,
                                scope=scope,
                                reinforcing_fraction=weighted(reinforce[1:], weights),
                                active_obduction_area_time_m2_months=float(
                                    (
                                        weights * (original.paired_lambda.values > 0)
                                    ).sum()
                                ),
                            )
                        )
                        for j, name in enumerate(
                            ["advection", "obduction", "combined"]
                        ):
                            value = tend[1:, j] if j < 2 else tend[1:].sum(axis=1)
                            process_rows.append(
                                dict(
                                    experiment=variant,
                                    hemisphere=h,
                                    season=season,
                                    region=region,
                                    scope=scope,
                                    process=name,
                                    signed_second_moment_tendency_K2_s=weighted(
                                        theta * value, weights
                                    ),
                                    rms_tendency_K_s=np.sqrt(
                                        weighted(value**2, weights)
                                    ),
                                )
                            )
            # Physical strata use existing S01 covariates and fixed data quantiles.
            from ssta_model.analysis.transport_tendencies import DESTINATION as S01

            with xr.open_dataset(root / S01 / f"{h}_diagnostics.nc") as s01:
                speed = s01.speed.values
                front = s01.all_advection_historical_rms.values
            obs = item["original"].historical_temperature.values
            base = item["baseline"].sst_anomaly.values.reshape(61, -1)[1:, idx]
            for name, mask in [
                ("supported", np.ones(len(idx), bool)),
                ("interior", original.interior.values.astype(bool)),
                ("boundary_influenced", ~original.interior.values.astype(bool)),
                ("fastest_speed_quartile", speed >= np.quantile(speed, 0.75)),
                (
                    "strongest_historical_advection_quartile",
                    front >= np.quantile(front, 0.75),
                ),
            ]:
                stat, *_ = metrics(
                    theta[:, mask],
                    obs[:, mask],
                    base[:, mask],
                    w[mask],
                    np.ones((60, int(mask.sum())), bool),
                )
                strata.append(
                    dict(
                        experiment=variant,
                        hemisphere=h,
                        stratum=name,
                        **stat,
                        gradient_rms_K_m=np.sqrt(
                            weighted(
                                grad.reshape(61, -1)[1:, idx][:, mask] ** 2,
                                np.broadcast_to(w[mask], (60, int(mask.sum()))),
                            )
                        ),
                    )
                )
    for name, table in [
        ("statistics", rows),
        ("regional_monthly", monthly),
        ("obduction_reinforcement", reinforcement),
        ("transport_second_moment", process_rows),
        ("physical_strata", strata),
    ]:
        write_csv(output / f"{name}.csv", table)
    (output / "lag_correlations.json").write_text(
        json.dumps(lag, indent=2, allow_nan=False)
    )
    nonlinear = models["c"] - models["a"] - models["b"] + models["baseline"]
    nonlinear_stats = []
    for region in REGION_NAMES:
        for season in ["all", "winter"]:
            sample = samples(BASELINE_MONTHS[1:], lat, season) & region_cells(
                lat, lon, region
            )
            nonlinear_stats.append(
                dict(
                    region=region,
                    season=season,
                    nonadditive_response_rms_K=np.sqrt(
                        weighted(
                            nonlinear[1:] ** 2,
                            np.broadcast_to(area, nonlinear[1:].shape) * sample,
                        )
                    ),
                )
            )
    write_csv(output / "nonadditive_response.csv", nonlinear_stats)
    ds = xr.Dataset(
        {
            "temperature": (
                ("experiment", "time", "cell"),
                np.stack(list(models.values())),
            ),
            "ERA5": (("time", "cell"), era),
            "nonadditive_response": (("time", "cell"), nonlinear),
            "area": ("cell", area),
        },
        coords={
            "experiment": list(models),
            "time": (BASELINE_MONTHS + 1).astype("datetime64[ns]"),
            "cell": np.arange(len(lat)),
            "latitude": ("cell", lat),
            "longitude": ("cell", lon),
        },
        attrs={
            "support": "Original viewer wet-footprint overlap, all active model processes; full-precision science",
            "temporal_mismatch": "Interval-end fixed-layer model versus ERA5 monthly mean surface SST",
        },
    )
    for key in ["temperature", "ERA5", "nonadditive_response"]:
        ds[key].attrs["units"] = "K"
    ds.to_netcdf(
        output / "comparison.nc",
        encoding={k: {"zlib": True, "complevel": 4} for k in ds.data_vars},
    )
    save_spatial_fields(root)
    from ssta_model.analysis.historical_transport_figures import figures

    figures(models, era, lat, lon, spatial, rows, monthly, reinforcement, root, output)
    return context, models, scientific


def save_spatial_fields(root):
    """Save full-precision local statistics from already completed comparison states."""
    output = Path(root) / ANALYSIS
    path = output / "spatial_statistics.nc"
    if path.exists():
        raise FileExistsError("Existing spatial diagnostics preserved")
    with xr.open_dataset(output / "comparison.nc") as source:
        source.load()
    model, observed = source.temperature.values, source.ERA5.values
    area, latitude = source.area.values, source.latitude.values
    names = [
        "mean_anomaly",
        "temporal_std",
        "ERA5_temporal_std",
        "variability_ratio",
        "mean_difference_baseline",
        "rms_difference_baseline",
        "rmse_ERA5",
    ]
    fields = {name: np.full((4, 2, len(area)), np.nan) for name in names}
    count = np.zeros((4, 2, len(area)), dtype="i2")
    for i in range(4):
        for j, season in enumerate(["all", "winter"]):
            sample = samples(BASELINE_MONTHS[1:], latitude, season)
            valid = (
                sample
                & np.isfinite(model[i, 1:])
                & np.isfinite(observed[1:])
                & np.isfinite(model[0, 1:])
            )
            n = valid.sum(axis=0)
            count[i, j] = n
            _, mean, std, obs_std, _ = metrics(
                model[i, 1:], observed[1:], model[0, 1:], area, sample
            )
            fields["mean_anomaly"][i, j] = mean
            fields["temporal_std"][i, j] = std
            fields["ERA5_temporal_std"][i, j] = obs_std
            np.divide(
                std,
                obs_std,
                out=fields["variability_ratio"][i, j],
                where=(obs_std > 1e-8) & (n >= 3),
            )
            for name, value, power in [
                ("mean_difference_baseline", model[i, 1:] - model[0, 1:], 1),
                ("rms_difference_baseline", model[i, 1:] - model[0, 1:], 2),
                ("rmse_ERA5", model[i, 1:] - observed[1:], 2),
            ]:
                result = np.full(len(area), np.nan)
                np.divide(
                    np.where(valid, value**power, 0).sum(axis=0),
                    n,
                    out=result,
                    where=n > 0,
                )
                fields[name][i, j] = np.sqrt(result) if power == 2 else result
    ds = xr.Dataset(
        {
            **{
                name: (("experiment", "season", "cell"), value)
                for name, value in fields.items()
            },
            "sample_count": (("experiment", "season", "cell"), count),
        },
        coords={
            "experiment": source.experiment.values,
            "season": ["all", "winter"],
            "cell": source.cell.values,
            "latitude": source.latitude,
            "longitude": source.longitude,
        },
        attrs={
            "initialization": "Excluded",
            "ratio_reporting_floor_K": 1e-8,
            "geometry": "Unchanged viewer wet footprints; original full-precision model/ERA5 fields",
        },
    )
    for name in fields:
        ds[name].attrs["units"] = "1" if name == "variability_ratio" else "K"
    ds.to_netcdf(
        path, encoding={name: {"zlib": True, "complevel": 4} for name in ds.data_vars}
    )
