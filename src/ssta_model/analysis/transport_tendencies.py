"""S01: instantaneous paired transport on saved model and ERA5-proxy states.

No integration, input preparation, fitting or modification of protected products.
"""

import csv
import json
import platform
import subprocess
from importlib.metadata import version
from pathlib import Path

import numpy as np
import xarray as xr

from ssta_model.analysis.era5_comparison import REGIONS, region_mask
from ssta_model.analysis.paint_drop_audit import periodic_grid_distance
from ssta_model.baseline_sst import verify_baseline
from ssta_model.data.prepare import checksum
from ssta_model.data.preview import aggregate, block_layout
from ssta_model.data.preview_history import BASELINE_MONTHS
from ssta_model.paths import cache_root, resolve_path
from ssta_model.physics.ekman_mean_gradient import spherical_gradient
from ssta_model.physics.masked_advection import MaskedMUSCL
from ssta_model.physics.paired_exchange import paired_exchange, temperature_forms

PROCESSES = ("advection", "obduction", "combined")
# Numerical reporting floors, not fitted physical parameters. Record in output.
RMS_FLOOR = 1e-14  # K/s (~8.64e-10 K/day)
STD_FLOOR = 1e-14  # K/s
DESTINATION = "runs/scientific_analysis/s01_transport_tendencies"


def aligned_indices(model, observation):
    """Require the entire original calendar, then exclude initialized January."""
    labels = model.month.values.astype("datetime64[M]")
    if not np.array_equal(labels, BASELINE_MONTHS):
        raise ValueError("Baseline labels differ from January 1979–January 1984")
    if not np.array_equal(
        model.time.values, (BASELINE_MONTHS + 1).astype("datetime64[ns]")
    ):
        raise ValueError("Model states must be interval ends")
    times = observation.time.values.astype("datetime64[M]")
    if len(np.unique(times)) != len(times) or np.any(times[1:] <= times[:-1]):
        raise ValueError("ERA5 calendar must be unique and sorted")
    indices = np.searchsorted(times, labels)
    if np.any(indices >= len(times)) or not np.array_equal(times[indices], labels):
        raise ValueError("Missing or shifted ERA5 months")
    return np.arange(1, 61), indices[1:]


def face_validity(grid, finite, boundary_finite):
    """Conservative stencil support, including donor slope and prescribed opens."""
    donor = grid.donor
    valid = finite[donor].copy()
    for axis, enabled, first, second in [
        (0, grid.slope_x, grid.slope_neighbours[0], grid.slope_neighbours[1]),
        (1, grid.slope_y, grid.slope_neighbours[2], grid.slope_neighbours[3]),
    ]:
        use = (grid.axis == axis) & enabled[donor]
        valid[use] &= finite[first[donor[use]]] & finite[second[donor[use]]]
    valid[grid.open] = np.where(
        grid.outward >= 0, finite[grid.open_cell], boundary_finite
    )
    return valid


def independent_interior(grid):
    """Exclude open cells and recipients of reconstructions using those cells.

    Conservative exclusion even if an MC limiter happens to suppress the slope.
    This isolates direct instantaneous reconstruction dependence, not accumulated
    boundary influence already present in saved model states.
    """
    finite = np.ones(len(grid.active), bool)
    finite[grid.open_cell] = False
    face_ok = face_validity(grid, finite, np.zeros(len(grid.outward), bool))
    interior = finite.copy()
    interior[grid.left[grid.has_left & ~face_ok]] = False
    interior[grid.right[grid.has_right & ~face_ok]] = False
    return interior


def snapshot(grid, field, boundary, rate):
    """Evaluate existing MUSCL and paired closure once, with no time stepping.

    Temporary zeros allow evaluation around missing inputs only; all affected
    recipients are masked using the exact donor reconstruction dependencies.
    """
    t = np.asarray(field).ravel()[grid.active]
    finite, gfinite = np.isfinite(t), np.isfinite(boundary)
    safe, g = np.where(finite, t, 0.0), np.where(gfinite, boundary, 0.0)
    face_ok = face_validity(grid, finite, gfinite)
    valid = finite.copy()
    valid[grid.left[grid.has_left & ~face_ok]] = False
    valid[grid.right[grid.has_right & ~face_ok]] = False
    q = grid.reconstructed_faces(safe, (g,))
    advection, ledger = grid.rhs(safe, (g,))
    obduction = -rate * safe
    combined = advection + obduction
    gradient, conservative = temperature_forms(grid, safe, q)
    # Cellwise independent flux-form identity, plus external global ledger.
    scale = max(float(np.max(np.abs(gradient))), float(np.max(abs(conservative))), 1.0)
    residual = max(
        float(np.max(abs(combined * grid.volume - conservative))) / scale,
        float(np.max(abs(gradient - conservative))) / scale,
    )
    global_expected = -ledger["external_outward_K_m3_s"] - np.sum(
        np.maximum(-grid.divergence, 0) * safe
    )
    global_scale = max(
        float(np.sum(abs(combined * grid.volume))),
        abs(ledger["external_outward_K_m3_s"]),
        1.0,
    )
    global_residual = (
        abs(np.sum(combined * grid.volume) - global_expected) / global_scale
    )
    if max(residual, global_residual) > 1e-12:
        raise ValueError("Instantaneous paired heat-content identity failed")
    fields = np.stack([advection, obduction, combined])
    fields[:, ~valid] = np.nan
    return fields, max(residual, global_residual)


def statistics(model, historical, sample):
    """Temporal cell statistics with common finite pairs and explicit flags."""
    valid = np.isfinite(model) & np.isfinite(historical) & sample
    count = valid.sum(axis=0)

    def mean(value):
        result = np.full(model.shape[1], np.nan)
        np.divide(
            np.where(valid, value, 0).sum(axis=0), count, out=result, where=count > 0
        )
        return result

    mm, mh = mean(model), mean(historical)
    rm, rh = np.sqrt(mean(model**2)), np.sqrt(mean(historical**2))
    sm, sh = np.sqrt(mean((model - mm) ** 2)), np.sqrt(mean((historical - mh) ** 2))
    ratio_ok = (count >= 2) & (rm > RMS_FLOOR)
    corr_ok = (count >= 3) & (sm > STD_FLOOR) & (sh > STD_FLOOR)
    ratio, corr = np.full_like(rm, np.nan), np.full_like(rm, np.nan)
    np.divide(rh, rm, out=ratio, where=ratio_ok)
    np.divide(mean((model - mm) * (historical - mh)), sm * sh, out=corr, where=corr_ok)
    return dict(
        model_mean=mm,
        historical_mean=mh,
        model_rms=rm,
        historical_rms=rh,
        difference_rms=np.sqrt(mean((historical - model) ** 2)),
        rms_ratio=ratio,
        correlation=np.clip(corr, -1, 1),
        count=count,
        ratio_valid=ratio_ok,
        correlation_valid=corr_ok,
    )


def weighted(value, weights):
    valid = np.isfinite(value) & np.isfinite(weights) & (weights > 0)
    return (
        float(np.sum(value[valid] * weights[valid]) / weights[valid].sum())
        if valid.any()
        else np.nan
    )


def pooled_metrics(m, o, weights, sample):
    valid = np.isfinite(m) & np.isfinite(o) & sample
    w = np.broadcast_to(weights, m.shape) * valid
    mm, mo = weighted(m, w), weighted(o, w)
    rm, ro = np.sqrt(weighted(m * m, w)), np.sqrt(weighted(o * o, w))
    vm, vo = weighted((m - mm) ** 2, w), weighted((o - mo) ** 2, w)
    return {
        "model_signed_mean_K_s": mm,
        "historical_signed_mean_K_s": mo,
        "model_rms_K_s": rm,
        "historical_rms_K_s": ro,
        "difference_rms_K_s": np.sqrt(weighted((o - m) ** 2, w)),
        "rms_ratio": ro / rm if rm > RMS_FLOOR else np.nan,
        "correlation": weighted((m - mm) * (o - mo), w) / np.sqrt(vm * vo)
        if min(vm, vo) > STD_FLOOR**2
        else np.nan,
    }


def write_csv(path, rows):
    with path.open("w", newline="") as stream:
        writer = csv.DictWriter(stream, fieldnames=list(rows[0]))
        writer.writeheader()
        writer.writerows(rows)


def checked_source(root, manifest, key, records):
    path = resolve_path(root, key)
    digest = checksum(path)  # Missing input raises; no preparation fallback.
    if digest != manifest["sources"][key]:
        raise ValueError(f"Scientific input differs from baseline: {key}")
    records[key] = digest
    return path


def compute_hemisphere(root, baseline, cache, manifest, h, provenance):
    """Read original fields, verify native-to-coarse mapping, evaluate 60 pairs."""
    with np.load(cache / f"{h}.npz") as archive:
        data = {k: archive[k] for k in archive.files}
    with xr.open_dataset(baseline / f"model/{h}.nc") as ds:
        model = ds.load()
    for key in ["latitude", "longitude", "area", "H", "active", "core"]:
        np.testing.assert_array_equal(model[key].values, data[key])
    # This diagnostic reproduces the pinned S01 baseline, not a new experiment.
    grid = MaskedMUSCL.legacy(
        data["area"] * data["H"], data["core"], data["east"], data["south"]
    )
    exchange = paired_exchange(grid, data["area"], data["H"])
    for key in ["lambda", "divergence_m3_s", "up_m3_s", "down_m3_s", "S_u"]:
        for i in range(1, 61):
            np.testing.assert_array_equal(
                model[f"paired_{key}"].values[i], exchange[key]
            )
    np.testing.assert_array_equal(model.paired_supported.values, exchange["supported"])
    for i in range(1, 61):
        np.testing.assert_array_equal(
            model.paired_boundary_adjacent.values[i], exchange["boundary_adjacent"]
        )
    rate = exchange["lambda"].ravel()[grid.active]
    era_path = checked_source(
        root, manifest, f"data/processed/{h}_era5_ssta.nc", provenance
    )
    circulation_path = checked_source(
        root, manifest, "data/processed/mean_circulation_era5_1979_2025.nc", provenance
    )
    with xr.open_dataset(era_path) as era:
        with xr.open_dataset(circulation_path) as ds:
            native = ds.sel(latitude=era.latitude).load()
        np.testing.assert_array_equal(era.latitude, native.latitude)
        np.testing.assert_array_equal(era.longitude, native.longitude)
        mapping, lat, lon, _ = block_layout(
            era.latitude.values, era.longitude.values, 2
        )
        np.testing.assert_array_equal(mapping, data["native_mapping"])
        np.testing.assert_array_equal(lat, model.latitude)
        np.testing.assert_array_equal(lon, model.longitude)
        active = native.model_active.values == 1
        area, depth = native.model_cell_area.values, native.H.values
        weights = np.where(active, area * depth, 0)
        volume = np.bincount(
            mapping.ravel(), weights=weights.ravel(), minlength=data["area"].size
        ).reshape(grid.shape)
        np.testing.assert_allclose(
            volume,
            np.where(data["active"], data["area"] * data["H"], 0),
            rtol=2e-15,
            atol=0,
        )
        mi, oi = aligned_indices(model, era)
        count, n = len(mi), len(grid.active)
        m = np.empty((count, 3, n))
        o = np.empty_like(m)
        theta = np.empty((count, 2, n))
        gradients = np.full_like(theta, np.nan)
        residuals = []
        for j, (im, io) in enumerate(zip(mi, oi)):
            original = era.sst_anomaly.isel(time=int(io)).values
            finite = np.isfinite(original)
            # Every active native wet child must be finite; no partial renormalization.
            observed = aggregate(
                original, weights, mapping, grid.shape, active & finite
            )
            missing = (
                np.bincount(mapping[active & ~finite], minlength=volume.size).reshape(
                    grid.shape
                )
                > 0
            )
            observed[missing] = np.nan
            simulated = model.sst_anomaly.values[im]
            control = model.control_boundary.values[im].ravel()
            boundary = 0.5 * (
                control[grid.native_left[grid.open]]
                + control[grid.native_right[grid.open]]
            )
            for k, (field, target) in enumerate([(simulated, m), (observed, o)]):
                target[j], residual = snapshot(grid, field, boundary, rate)
                residuals.append(residual)
                theta[j, k] = field.ravel()[grid.active]
                # Exploratory physical covariate only: not the advection operator.
                ordinary = abs(lat) != 90
                gx, gy = spherical_gradient(
                    field[ordinary], lat[ordinary], lon, data["active"][ordinary]
                )
                magnitude = np.full(grid.shape, np.nan)
                magnitude[ordinary] = np.hypot(gx, gy)
                gradients[j, k] = magnitude.ravel()[grid.active]
    # Volume-weighted circulation vectors; speed computed after aggregation.
    velocities = []
    for name in ["u", "v"]:
        component = native[f"{name}_geo"].values + native[f"{name}_Ek"].values
        velocities.append(
            aggregate(
                component, weights, mapping, grid.shape, active & np.isfinite(component)
            ).ravel()[grid.active]
        )
    use = grid.active
    yy, xx = np.unravel_index(use, grid.shape)
    boundary_mask = exchange["boundary_adjacent"]
    result = xr.Dataset(
        {
            "model_tendency": (("time", "process", "cell"), m),
            "historical_tendency": (("time", "process", "cell"), o),
            "difference": (("time", "process", "cell"), o - m),
            "model_variance_tendency": (
                ("time", "process", "cell"),
                theta[:, 0, None] * m,
            ),
            "historical_variance_tendency": (
                ("time", "process", "cell"),
                theta[:, 0, None] * o,
            ),
            "model_temperature": (("time", "cell"), theta[:, 0]),
            "historical_temperature": (("time", "cell"), theta[:, 1]),
            "model_gradient_magnitude": (("time", "cell"), gradients[:, 0]),
            "historical_gradient_magnitude": (("time", "cell"), gradients[:, 1]),
            "area": ("cell", data["area"].ravel()[use]),
            "H": ("cell", data["H"].ravel()[use]),
            "speed": ("cell", np.hypot(*velocities)),
            "paired_lambda": ("cell", rate),
            "boundary_adjacent": ("cell", boundary_mask.ravel()[use]),
            "interior": ("cell", independent_interior(grid)),
            "boundary_distance_cells": (
                "cell",
                periodic_grid_distance(boundary_mask).ravel()[use],
            ),
            "native_index": ("cell", use),
            "supported": (("grid_y", "grid_x"), exchange["supported"]),
            "grid_active": (("grid_y", "grid_x"), data["active"]),
            "grid_area": (("grid_y", "grid_x"), data["area"]),
            "reinforces_model_obduction": (
                ("time", "cell"),
                np.where(
                    (rate[None] > 0) & np.isfinite(theta).all(axis=1),
                    (theta[:, 0] * o[:, 1] > 0).astype(float),
                    np.nan,
                ),
            ),
        },
        coords={
            "time": model.time.values[1:],
            "month": ("time", model.month.values[1:]),
            "process": list(PROCESSES),
            "cell": np.arange(n),
            "latitude": ("cell", lat[yy]),
            "longitude": ("cell", lon[xx]),
            "grid_latitude": ("grid_y", lat),
            "grid_longitude": ("grid_x", lon),
        },
        attrs={
            "hemisphere": h,
            "interpretation": "Instantaneous interval-end model vs monthly-mean ERA5 surface proxy; no integration; zero subsurface anomaly",
            "mapping": "Original computational blocks, volume-weighted native active wet children; complete observations required. Not viewer geometry.",
            "boundary": "Same saved float64 matched-control face average at interval end for BOTH tracers; original inflow/outflow rule",
            "packing": "cell indexes supported computational cells via native_index; all omitted grid cells are missing transport, never zero",
            "interior_definition": "Excludes open cells and recipients whose donor slope stencil touches open cells; accumulated model boundary effects remain possible",
            "maximum_relative_paired_identity_residual": max(residuals),
            "rms_reporting_floor_K_s": RMS_FLOOR,
            "std_reporting_floor_K_s": STD_FLOOR,
        },
    )
    for key in result.data_vars:
        if "variance_tendency" in key:
            result[key].attrs["units"] = "K2 s-1"
        elif "tendency" in key or key == "difference":
            result[key].attrs["units"] = "K s-1"
        elif "temperature" in key:
            result[key].attrs["units"] = "K"
        elif "gradient_magnitude" in key:
            result[key].attrs["units"] = "K m-1"
    for key, units in [
        ("area", "m2"),
        ("grid_area", "m2"),
        ("H", "m"),
        ("speed", "m s-1"),
        ("paired_lambda", "s-1"),
        ("boundary_distance_cells", "1"),
    ]:
        result[key].attrs["units"] = units
    return result


def season_sample(ds, season):
    number = ds.month.values.astype("datetime64[M]").astype(int) % 12 + 1
    winter = [12, 1, 2] if ds.attrs["hemisphere"] == "north" else [6, 7, 8]
    return np.ones(len(number), bool) if season == "all" else np.isin(number, winter)


def add_spatial_statistics(ds):
    for season in ["all", "winter"]:
        sample = season_sample(ds, season)[:, None]
        for p, process in enumerate(PROCESSES):
            stats = statistics(
                ds.model_tendency.values[:, p],
                ds.historical_tendency.values[:, p],
                sample,
            )
            for name, value in stats.items():
                key = f"{season}_{process}_{name}"
                ds[key] = ("cell", value)
                ds[key].attrs["units"] = (
                    "K s-1" if name.endswith(("mean", "rms")) else "1"
                )
    return ds


def regional_tables(datasets):
    """Pooled area-time, area means of local statistics, and regional time series."""
    rows, monthly, reinforcement = [], [], []
    names = [
        "Global",
        "North",
        "South",
        "North Atlantic",
        "North Pacific",
        "South Atlantic",
        "Southern Indian Ocean",
    ]
    for region in names:
        for scope in ["supported", "interior", "boundary_influenced"]:
            selections = []
            reference_area = 0.0
            for ds in datasets:
                h = ds.attrs["hemisphere"]
                if (
                    (region == "North" and h != "north")
                    or (region == "South" and h != "south")
                    or (region in REGIONS and REGIONS[region][0] != h)
                ):
                    continue
                mask = np.ones(ds.sizes["cell"], bool)
                domain = np.ones(ds.grid_active.shape, bool)
                if region in REGIONS:
                    grid = xr.Dataset(
                        coords={
                            "latitude": ds.grid_latitude.values,
                            "longitude": ds.grid_longitude.values,
                        }
                    )
                    domain &= region_mask(grid, REGIONS[region])
                    mask &= domain.ravel()[ds.native_index.values]
                reference_area += float(
                    ds.grid_area.values[domain & ds.grid_active.values].sum()
                )
                if scope != "supported":
                    mask &= (
                        ds.interior.values
                        if scope == "interior"
                        else ~ds.interior.values
                    )
                selections.append((ds, mask))
            for season in ["all", "winter"]:
                weights = np.concatenate(
                    [ds.area.values[mask] for ds, mask in selections]
                )
                # Align hemisphere winters by their own 15 samples for pooled stats;
                # no claim of a simultaneous global winter monthly time series.
                samples = [
                    (ds, mask, season_sample(ds, season)) for ds, mask in selections
                ]
                for p, process in enumerate(PROCESSES):
                    m = np.concatenate(
                        [
                            ds.model_tendency.values[t, p][:, mask]
                            for ds, mask, t in samples
                        ],
                        axis=1,
                    )
                    o = np.concatenate(
                        [
                            ds.historical_tendency.values[t, p][:, mask]
                            for ds, mask, t in samples
                        ],
                        axis=1,
                    )
                    sample = np.ones(m.shape, bool)
                    stats = statistics(m, o, sample)
                    row = dict(
                        region=region,
                        scope=scope,
                        season=season,
                        process=process,
                        active_reference_area_m2=reference_area,
                        selected_supported_area_m2=float(weights.sum()),
                        selected_area_fraction=weights.sum() / reference_area,
                        valid_area_time_fraction=np.sum(
                            np.isfinite(m) & np.isfinite(o), axis=0
                        )
                        @ weights
                        / (len(m) * weights.sum()),
                    )
                    row.update(
                        {
                            "pooled_" + k: v
                            for k, v in pooled_metrics(m, o, weights, sample).items()
                        }
                    )
                    for key in [
                        "model_mean",
                        "historical_mean",
                        "model_rms",
                        "historical_rms",
                        "difference_rms",
                        "rms_ratio",
                        "correlation",
                    ]:
                        row["area_mean_local_" + key] = weighted(stats[key], weights)
                    row["ratio_valid_area_fraction"] = weighted(
                        stats["ratio_valid"].astype(float), weights
                    )
                    row["correlation_valid_area_fraction"] = weighted(
                        stats["correlation_valid"].astype(float), weights
                    )
                    # Equal-time regional means; each uses common finite cell pairs.
                    means = np.array(
                        [
                            [
                                weighted(
                                    a,
                                    np.where(
                                        np.isfinite(a) & np.isfinite(b), weights, 0
                                    ),
                                ),
                                weighted(
                                    b,
                                    np.where(
                                        np.isfinite(a) & np.isfinite(b), weights, 0
                                    ),
                                ),
                            ]
                            for a, b in zip(m, o)
                        ]
                    )
                    # For global hemisphere winter, these are paired winter-sample
                    # indices, not synchronous calendar monthly means: omit series stats.
                    if season == "winter" and region == "Global":
                        series = {
                            k: np.nan
                            for k in pooled_metrics(
                                means[:, :1],
                                means[:, 1:],
                                np.ones(1),
                                np.ones((len(means), 1), bool),
                            )
                        }
                    else:
                        series = pooled_metrics(
                            means[:, :1],
                            means[:, 1:],
                            np.ones(1),
                            np.ones((len(means), 1), bool),
                        )
                    row.update(
                        {"spatial_mean_series_" + k: v for k, v in series.items()}
                    )
                    for k, tracer in enumerate(["model", "historical"]):
                        var = np.concatenate(
                            [
                                ds[f"{tracer}_variance_tendency"].values[t, p][:, mask]
                                for ds, mask, t in samples
                            ],
                            axis=1,
                        )
                        row[f"{tracer}_signed_variance_tendency_K2_s"] = weighted(
                            var,
                            np.broadcast_to(weights, var.shape)
                            * (np.isfinite(m) & np.isfinite(o)),
                        )
                    rows.append(row)
                    if season == "all":
                        for j in range(60):
                            monthly.append(
                                dict(
                                    region=region,
                                    scope=scope,
                                    process=process,
                                    month=str(BASELINE_MONTHS[j + 1]),
                                    model_K_s=means[j, 0],
                                    historical_K_s=means[j, 1],
                                    difference_K_s=means[j, 1] - means[j, 0],
                                    valid_area_fraction=weighted(
                                        (np.isfinite(m[j]) & np.isfinite(o[j])).astype(
                                            float
                                        ),
                                        weights,
                                    ),
                                )
                            )
                active_weights = np.concatenate(
                    [
                        np.broadcast_to(ds.area.values[mask], (t.sum(), mask.sum()))
                        * (ds.paired_lambda.values[mask] > 0)
                        for ds, mask, t in samples
                    ],
                    axis=1,
                )
                reinforce = np.concatenate(
                    [
                        ds.reinforces_model_obduction.values[t][:, mask]
                        for ds, mask, t in samples
                    ],
                    axis=1,
                )
                reinforcement.append(
                    dict(
                        region=region,
                        scope=scope,
                        season=season,
                        active_obduction_area_time_m2_months=float(
                            active_weights.sum()
                        ),
                        valid_fraction=weighted(
                            np.isfinite(reinforce).astype(float), active_weights
                        ),
                        reinforcing_fraction=weighted(reinforce, active_weights),
                    )
                )
    return rows, monthly, reinforcement


def physical_relationships(datasets):
    """Area-weighted quantile-bin associations; descriptive, not causal."""
    rows = []
    for ds in datasets:
        for season in ["all", "winter"]:
            t = season_sample(ds, season)
            covariates = {
                k: ds[k].values
                for k in ["H", "speed", "paired_lambda", "boundary_distance_cells"]
            }
            for kind in ["model", "historical"]:
                g = ds[f"{kind}_gradient_magnitude"].values[t]
                finite = np.isfinite(g)
                rms = np.full(g.shape[1], np.nan)
                np.divide(
                    np.where(finite, g * g, 0).sum(axis=0),
                    finite.sum(axis=0),
                    out=rms,
                    where=finite.sum(axis=0) > 0,
                )
                covariates[kind + "_gradient_rms"] = np.sqrt(rms)
            for scope in ["supported", "interior", "boundary_influenced"]:
                mask = (
                    np.ones(ds.sizes["cell"], bool)
                    if scope == "supported"
                    else ds.interior.values
                    if scope == "interior"
                    else ~ds.interior.values
                )
                for process in PROCESSES:
                    y = ds[f"{season}_{process}_difference_rms"].values
                    for name, x in covariates.items():
                        w = np.where(
                            mask & np.isfinite(x) & np.isfinite(y), ds.area.values, 0
                        )
                        if not np.any(w > 0):
                            continue
                        order = np.argsort(x[w > 0])
                        vx, vw = x[w > 0][order], w[w > 0][order]
                        edges = np.unique(
                            np.r_[
                                vx[0],
                                np.interp(
                                    np.linspace(0, vw.sum(), 7), np.cumsum(vw), vx
                                ),
                                vx[-1],
                            ]
                        )
                        if len(edges) == 1:
                            edges = np.r_[edges, np.nextafter(edges[-1], np.inf)]
                        mx, my = weighted(x, w), weighted(y, w)
                        denom = np.sqrt(
                            weighted((x - mx) ** 2, w) * weighted((y - my) ** 2, w)
                        )
                        corr = (
                            weighted((x - mx) * (y - my), w) / denom
                            if denom > 0
                            else np.nan
                        )
                        for b, (lo, hi) in enumerate(zip(edges[:-1], edges[1:])):
                            wb = np.where(
                                (x >= lo)
                                & ((x <= hi) if b == len(edges) - 2 else (x < hi)),
                                w,
                                0,
                            )
                            rows.append(
                                dict(
                                    hemisphere=ds.attrs["hemisphere"],
                                    season=season,
                                    scope=scope,
                                    process=process,
                                    covariate=name,
                                    bin=b,
                                    lower=float(lo),
                                    upper=float(hi),
                                    area_m2=float(wb.sum()),
                                    covariate_mean=weighted(x, wb),
                                    difference_rms_K_s=weighted(y, wb),
                                    weighted_spatial_correlation=corr,
                                )
                            )
    return rows


def run(root, output=None):
    root = Path(root)
    output = (Path(output) if output else root / DESTINATION).resolve()
    analysis_root = (root / "runs/scientific_analysis").resolve()
    if not output.is_relative_to(analysis_root) or output == analysis_root:
        raise ValueError(
            "Output must be a new directory under runs/scientific_analysis"
        )
    baseline = root / "runs/pinned_experiments/baseline_sst"
    verify_baseline(baseline)
    integrity_before = checksum(baseline / "integrity.json")
    manifest = json.loads((baseline / "preparation/manifest.json").read_text())
    cache = cache_root(root) / "preview" / manifest["static_identity"]
    cached = json.loads((cache / "manifest.json").read_text())
    for name, digest in cached["products"].items():
        if checksum(cache / name) != digest:
            raise ValueError("Original preview cache integrity failed; restore inputs")
    if output.exists():
        raise FileExistsError(
            "Analysis output exists; choose a new ignored output directory"
        )
    records = {}
    datasets = []
    for h in ["north", "south"]:
        print(f"Evaluating {h} snapshots", flush=True)
        datasets.append(
            add_spatial_statistics(
                compute_hemisphere(root, baseline, cache, manifest, h, records)
            )
        )
    rows, monthly, reinforcing = regional_tables(datasets)
    relationships = physical_relationships(datasets)
    output.mkdir(parents=True, exist_ok=False)
    for ds in datasets:
        # NetCDF4 has no native boolean variable type.
        ds = ds.assign(
            {
                k: v.astype("i1") if v.dtype == bool else v
                for k, v in ds.data_vars.items()
            }
        )
        ds.to_netcdf(
            output / f"{ds.attrs['hemisphere']}_diagnostics.nc",
            encoding={k: {"zlib": True, "complevel": 4} for k in ds.data_vars},
        )
    for name, table in [
        ("regional_statistics", rows),
        ("regional_monthly", monthly),
        ("obduction_reinforcement", reinforcing),
        ("physical_relationships", relationships),
    ]:
        write_csv(output / f"{name}.csv", table)
    from ssta_model.analysis.transport_tendency_figures import figures

    figures(datasets, monthly, relationships, output)
    verify_baseline(baseline)
    if checksum(baseline / "integrity.json") != integrity_before:
        raise ValueError("Baseline integrity seal changed")
    report = dict(
        schema="s01-v1",
        analysis_parent_revision=subprocess.check_output(
            ["git", "rev-parse", "HEAD"], cwd=root, text=True
        ).strip(),
        software={
            "python": platform.python_version(),
            **{
                name: version(name)
                for name in ["numpy", "xarray", "scipy", "matplotlib", "netCDF4"]
            },
        },
        baseline_integrity_sha256=integrity_before,
        baseline_verified_before_and_after=True,
        sources=records,
        cache_identity=manifest["static_identity"],
        months=BASELINE_MONTHS[1:].astype(str).tolist(),
        rms_floor_K_s=RMS_FLOOR,
        std_floor_K_s=STD_FLOOR,
        maximum_relative_paired_identity_residual=max(
            ds.attrs["maximum_relative_paired_identity_residual"] for ds in datasets
        ),
        code_sha256={
            str(p.relative_to(root)): checksum(p)
            for p in [
                Path(__file__).resolve(),
                root / "src/ssta_model/physics/masked_advection.py",
                root / "src/ssta_model/analysis/transport_tendency_figures.py",
            ]
        },
        products={p.name: checksum(p) for p in output.iterdir() if p.is_file()},
    )
    (output / "provenance.json").write_text(
        json.dumps(report, indent=2, allow_nan=False) + "\n"
    )
    print(f"Completed S01: {output}", flush=True)
    return rows
