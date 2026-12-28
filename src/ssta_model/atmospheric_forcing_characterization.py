"""V03-A: offline characterization of existing prescribed atmospheric heating."""

import csv
import importlib.metadata
import json
import os
import resource
import shutil
import subprocess
import tomllib
from contextlib import ExitStack
from pathlib import Path
from time import perf_counter

import numpy as np
import xarray as xr
from scipy.sparse import load_npz

from ssta_model.analysis import variability as variability
from ssta_model.analysis.circulation import ekman_pumping
from ssta_model.analysis.forcing_characterization import (
    apply,
    block_operator,
    combined_moments,
    moments,
    seasonal_prediction,
    shared_polar_tendency,
)
from ssta_model.analysis.historical_transport import REGION_NAMES
from ssta_model.analysis.modern_circulation import domains
from ssta_model.argo_observations import plain, write_dataset
from ssta_model.boundary_consistency import write_json
from ssta_model.data.prepare import checksum
from ssta_model.data.preview import aggregate
from ssta_model.historical_transport import verify_records
from ssta_model.physics.ekman_mean_gradient import transport_heating
from ssta_model.recovered_baseline import production_path
from ssta_model.statistical_evaluation import verify as verify_o02

CONFIG = "configs/v03a_atmospheric_forcing_characterization.toml"
DESTINATION = "runs/scientific_analysis/v03a_atmospheric_forcing_characterization/verified_analysis"
SOURCES = [
    CONFIG,
    "src/ssta_model/atmospheric_forcing_characterization.py",
    "src/ssta_model/analysis/forcing_characterization.py",
    "experiments/characterize_v03a_forcing.py",
    "tests/test_forcing_characterization.py",
]
SCALE = 86400 / (1025 * 3990)


def read(path):
    return json.loads(Path(path).read_text())


def save(path, value):
    write_json(path, plain(value))


def reduce_metrics(acc, key, stats, area, scale, series=None):
    row = acc.setdefault(key, {"area_m2": 0.0, "cells": 0, "flux": {}, "tendency": {}})
    row["area_m2"] += float(area.sum())
    row["cells"] += len(area)
    for quantity, values in stats.items():
        power = (
            1 if quantity.endswith("_mean") else 0 if quantity == "correlation" else 2
        )
        good = np.isfinite(values)
        for label, factor in [("flux", 1), ("tendency", scale**power)]:
            totals = row[label].setdefault(quantity, [0.0, 0.0])
            totals[0] += float(
                np.sum(
                    area[good] * (values * factor)[good]
                    if np.ndim(factor)
                    else area[good] * values[good] * factor
                )
            )
            totals[1] += float(area[good].sum())
    if series is not None:
        row.setdefault("series_weighted_sum", np.zeros(series.shape[0]))
        row["series_weighted_sum"] += series @ area


def finalize_reductions(acc):
    results = {}
    for key, row in acc.items():
        for label in ["flux", "tendency"]:
            row[label] = {
                k: v[0] / v[1] if v[1] else None for k, v in row[label].items()
            }
            r = row[label]
            if "target_variance" in r:
                r["retained_variance_ratio"] = (
                    r["reconstructed_variance"] / r["target_variance"]
                )
        if "series_weighted_sum" in row:
            series = row.pop("series_weighted_sum") / row["area_m2"]
            row["regional_acf"] = variability.acf(series)[0][:, 0]
            row["regional_pair_counts"] = variability.acf(series)[1][:, 0]
        if key[2].endswith("_stress"):
            row["stress"] = row.pop("flux")
            row.pop("tendency")
            row["units"] = (
                "Means N/m2; variances/covariances N2/m4; correlation dimensionless"
            )
        else:
            row["units"] = (
                "flux means W/m2 and variances/covariances W2/m4; tendency means K/day and variances/covariances K2/day2; correlations dimensionless"
            )
        results[" / ".join(key)] = row
    return results


def _historical_root():
    raise RuntimeError(
        "Historical V03-A requires retired layout; no current preparation"
    )


def process(root):
    started = perf_counter()
    out = root / DESTINATION
    if out.exists():
        raise FileExistsError("Preserve existing V03-A evidence; use verify")
    config = tomllib.loads((root / CONFIG).read_text())
    inputs = config["inputs"]
    other = _historical_root()
    available = os.statvfs(root).f_bavail * os.statvfs(root).f_frsize
    assert (
        available > config["analysis"]["maximum_incremental_output_estimate_bytes"] * 3
    )
    preservation = verify_o02(root)
    out.mkdir(parents=True)
    before = read(
        root
        / "runs/scientific_analysis/o02_statistical_evaluation/preservation_before.json"
    )
    before.update(
        read(
            root / "runs/scientific_analysis/o02_statistical_evaluation/integrity.json"
        )
    )
    for p in (root / "runs/scientific_analysis/o02_statistical_evaluation").rglob("*"):
        if p.is_file() and p.name != ".DS_Store":
            before[str(p.relative_to(root))] = checksum(p)
    save(out / "preservation_before.json", before)
    save(
        out / "preflight.json",
        {
            "available_filesystem_bytes": available,
            "estimated_incremental_output_upper_bound_bytes": config["analysis"][
                "maximum_incremental_output_estimate_bytes"
            ],
            "planned_memory": "spatial tiles plus four 574x22052 tendency arrays, approximately1.5GB peak; no full native cube",
            "original_scientific_verification": preservation,
            "no_dynamical_integration": True,
        },
    )
    for name in SOURCES:
        p = out / "execution_sources" / name
        p.parent.mkdir(parents=True, exist_ok=True)
        shutil.copyfile(root / name, p)
    save(
        out / "execution_sources/manifest.json",
        {p: checksum(root / p) for p in SOURCES},
    )
    original_inputs = {}
    input_stat = {}

    def fingerprint(path):
        path = Path(path)
        if str(path) not in original_inputs:
            original_inputs[str(path)] = checksum(path)
            s = path.stat()
            input_stat[str(path)] = {"bytes": s.st_size, "mtime_ns": s.st_mtime_ns}
        return path

    o02 = root / "runs/scientific_analysis/o02_statistical_evaluation"
    with xr.open_dataset(o02 / "common_grid_model.nc") as d:
        cells = d.cell.values
        obsarea = d.active_overlap_area.values
    weight = load_npz(
        root
        / "runs/scientific_analysis/o01_argo_fixed_layer_observations/model_volume_weights.npz"
    )[cells].tocsr()
    weight = weight.multiply(1 / np.asarray(weight.sum(axis=1))).tocsr()
    common = {
        name: use.ravel()[cells]
        for name, use in domains(np.arange(-64.5, 80), np.arange(-179.5, 180)).items()
    }
    obs = {
        name: np.zeros((574, len(cells)))
        for name in ["turbulent_target", "turbulent_pc", "ekman_target", "ekman_pc"]
    }
    acc = {}
    alternatives = {}
    runtime = []
    native_checks = []
    all_maps = []
    with ExitStack() as stack:
        raw = stack.enter_context(
            xr.open_dataset(fingerprint(other / inputs["era5"]), cache=False)
        )
        months = raw.valid_time.values.astype("datetime64[M]")
        variability.calendar_window(months, "1979-01", 574)
        midx = variability.calendar_window(months, "1979-02", 60)
        contexts = {"model_1979_1984": midx, "training_1979_2026": np.arange(574)}
        for h, hemisphere, offset in [
            ("north", "northern_hemisphere", 0),
            ("south", "southern_hemisphere", 101520),
        ]:
            annual = {
                k: stack.enter_context(
                    xr.open_dataset(
                        fingerprint(
                            other
                            / inputs["regression"]
                            / hemisphere
                            / "joint"
                            / f"{k}.nc"
                        ),
                        cache=False,
                    )
                )
                for k in ["turbulent", "eastward_stress", "northward_stress"]
            }
            seasonal = stack.enter_context(
                xr.open_dataset(
                    fingerprint(
                        other
                        / inputs["seasonal"]
                        / "seasonal_regressions"
                        / h
                        / "turbulent_coefficients.nc"
                    ),
                    cache=False,
                )
            )
            with xr.open_dataset(fingerprint(root / f"data/processed/{h}_pcs.nc")) as d:
                pcs = d.standardized_pc.values
                np.testing.assert_array_equal(
                    d.time.values.astype("datetime64[M]"), months
                )
            with xr.open_dataset(
                fingerprint(
                    other / inputs["regression"] / "reports" / f"{h}_pc_diagnostics.nc"
                )
            ) as d:
                np.testing.assert_array_equal(pcs, d.standardized_pc.values)
            with np.load(fingerprint(root / inputs["preview_cache"] / f"{h}.npz")) as d:
                mapping = d["native_mapping"]
                coarse_beta = d["beta"]
                np.testing.assert_array_equal(d["pcs"], pcs[:24])
            native = stack.enter_context(
                xr.open_dataset(
                    fingerprint(
                        root
                        / f"data/processed/cnes_cls22_candidate/supplied_{h}_native.nc"
                    )
                )
            )
            geo = stack.enter_context(
                xr.open_dataset(
                    fingerprint(root / inputs["model"] / f"{h}_geometry_initial.nc")
                )
            )
            ek = stack.enter_context(
                xr.open_dataset(
                    fingerprint(root / inputs["ekman_cache"] / f"{h}_native.nc")
                )
            )
            with np.load(fingerprint(root / inputs["ekman_cache"] / f"{h}.npz")) as d:
                ek_beta = d["coefficient"]
                fraction = d["support_fraction"]
            processed = stack.enter_context(
                xr.open_dataset(fingerprint(root / f"data/processed/{h}_regression.nc"))
            )
            area = native.area.values
            active = native.active.values.astype(bool)
            shape = geo.area.shape
            coarsearea = geo.area.values.ravel()
            depth = geo.H.values.ravel()
            ca = geo.active.values.astype(bool).ravel()
            lat = native.latitude.values
            lon = native.longitude.values
            np.testing.assert_array_equal(
                raw.latitude.sel(latitude=native.latitude), native.latitude
            )
            np.testing.assert_array_equal(raw.longitude, native.longitude)
            np.testing.assert_array_equal(
                geo.active.values, coarsearea.reshape(shape) > 0
            )
            # Exact fixed-gradient transform, using the unchanged transport/heating kernels.
            wet = np.isfinite(ek.background_temperature.values)
            ones = np.ones(active.shape)
            zeros = np.zeros_like(ones)
            tx = transport_heating(
                *ekman_pumping(ones, zeros, lat, lon, ocean=wet)[:2],
                ek.gradient_east.values,
                ek.gradient_north.values,
            )
            ty = transport_heating(
                *ekman_pumping(zeros, ones, lat, lon, ocean=wet)[:2],
                ek.gradient_east.values,
                ek.gradient_north.values,
            )
            supported = active & np.isfinite(tx) & np.isfinite(ty)
            speed = (
                np.hypot(native.M_total_x.values, native.M_total_y.values)
                / native.H.values
            )
            speed_coarse = aggregate(
                np.nan_to_num(speed), area * native.H.values, mapping, shape, active
            ).ravel()
            known = (
                aggregate(
                    np.isfinite(speed).astype(float),
                    area * native.H.values,
                    mapping,
                    shape,
                    active,
                ).ravel()
                >= 1 - 1e-12
            )
            speed_coarse[~known] = np.nan
            with xr.open_dataset(
                fingerprint(
                    root / f"data/processed/cnes_cls22_candidate/E3_{h}_coarse.nc"
                )
            ) as e:
                rate = np.where(e.supported.values, e["lambda"].values, 0).ravel()
            domain = {
                name: use.ravel()
                for name, use in domains(
                    geo.latitude.values, geo.longitude.values
                ).items()
            }
            domain.update(
                {
                    "H_lt50": depth < 50,
                    "H_50_150": (depth >= 50) & (depth < 150),
                    "H_ge150": depth >= 150,
                    "speed_ge02": speed_coarse >= 0.2,
                    "speed_lt005": speed_coarse < 0.05,
                    "rapid_obduction_lt30day": rate > 1 / (30 * 86400),
                }
            )
            maps = {
                f"{context}_{component}_{metric}": np.full(np.prod(shape), np.nan)
                for context in contexts
                for component in ["turbulent", "ekman", "combined"]
                for metric in [
                    "target_variance",
                    "reconstructed_variance",
                    "residual_variance",
                    "reconstruction_residual_covariance",
                    "correlation",
                ]
            }
            max_beta_error = max_ek_error = max_processed_error = 0.0
            max_intercept = 0.0
            # Select exact model coarse footprints; native chunks contain complete children.
            for y0 in range(0, shape[0], 60):
                coarse_rows = np.arange(y0, min(y0 + 60, shape[0]))
                native_rows = np.flatnonzero(
                    np.isin(mapping[:, 0] // shape[1], coarse_rows)
                )
                ys = slice(native_rows[0], native_rows[-1] + 1)
                for x0 in range(0, 1440, 240):
                    xs = slice(x0, x0 + 240)
                    aa = active[ys, xs]
                    ar = area[ys, xs]
                    mp = mapping[ys, xs]
                    ids = np.unique(mp[aa])
                    if not len(ids):
                        continue
                    op = block_operator(mp, ar, aa, ids)
                    sc = SCALE / depth[ids]
                    local_area = coarsearea[ids]
                    select = {
                        "latitude": native.latitude.isel(latitude=ys),
                        "longitude": native.longitude.isel(longitude=xs),
                    }

                    def field(name):
                        return raw[name].sel(**select).values

                    def source(name, var):
                        return annual[name][var].sel(**select).values

                    climate = source("turbulent", "monthly_climatology")
                    q_native = field("avg_slhtf").astype(float) + field("avg_ishf")
                    q_native -= climate[months.astype(int) % 12]
                    q = apply(op, q_native, aa)
                    beta = source("turbulent", "coefficient")
                    native_beta = processed.coefficient.isel(
                        latitude=ys, longitude=xs
                    ).values
                    max_processed_error = max(
                        max_processed_error, float(np.nanmax(abs(beta - native_beta)))
                    )
                    np.testing.assert_allclose(
                        beta, native_beta, atol=1e-12, rtol=1e-13, equal_nan=True
                    )
                    b = apply(op, beta, aa)
                    max_beta_error = max(
                        max_beta_error,
                        float(np.nanmax(abs(b - coarse_beta.reshape(12, -1)[:, ids]))),
                    )
                    p = pcs @ b
                    intercept = source("turbulent", "intercept")
                    max_intercept = max(
                        max_intercept, float(np.nanmax(abs(intercept[aa])))
                    )
                    # Independent native full-fit variance check on one active point per tile.
                    iy, ix = np.argwhere(aa)[0]
                    series = q_native[:, iy, ix]
                    pred = pcs @ beta[:, iy, ix] + intercept[iy, ix]
                    for variable, actual in [
                        ("target_variance", np.var(series, ddof=1)),
                        ("reconstruction_variance", np.var(pred, ddof=1)),
                        ("residual_sample_variance", np.var(series - pred, ddof=1)),
                    ]:
                        saved = source("turbulent", variable)[iy, ix]
                        np.testing.assert_allclose(actual, saved, rtol=2e-9, atol=2e-8)
                    native_checks.append(
                        {
                            "hemisphere": h,
                            "latitude": float(lat[ys][iy]),
                            "longitude": float(lon[xs][ix]),
                            "full_fit_sample_variances_verified": True,
                        }
                    )
                    del q_native
                    stress = {}
                    pcstress = {}
                    for component, var in [
                        ("eastward_stress", "avg_iews"),
                        ("northward_stress", "avg_inss"),
                    ]:
                        s = (
                            field(var).astype(float)
                            - source(component, "monthly_climatology")[
                                months.astype(int) % 12
                            ]
                        )
                        stress[component] = s
                        pcstress[component] = pcs @ source(
                            component, "coefficient"
                        ).reshape(12, -1)
                        for context, ii in contexts.items():
                            m = moments(
                                apply(op, s, aa)[ii],
                                apply(op, pcstress[component].reshape(s.shape), aa)[ii],
                            )
                            for region, use in domain.items():
                                use = use[ids]
                                if use.any():
                                    reduce_metrics(
                                        acc,
                                        (context, region, component),
                                        {k: v[use] for k, v in m.items()},
                                        local_area[use],
                                        np.ones(use.sum()),
                                    )
                    ek_original = (
                        stress["eastward_stress"] * tx[ys, xs]
                        + stress["northward_stress"] * ty[ys, xs]
                    )
                    ek_recon = (
                        pcstress["eastward_stress"].reshape(ek_original.shape)
                        * tx[ys, xs]
                        + pcstress["northward_stress"].reshape(ek_original.shape)
                        * ty[ys, xs]
                    )
                    # Omitted unsupported native heating contributes zero, with full active area denominator.
                    eq = apply(
                        op, np.where(supported[ys, xs][None], ek_original, 0), aa
                    )
                    ep = apply(op, np.where(supported[ys, xs][None], ek_recon, 0), aa)
                    eb = apply(
                        op,
                        np.where(
                            supported[ys, xs][None],
                            ek.coefficient.isel(latitude=ys, longitude=xs).values,
                            0,
                        ),
                        aa,
                    )
                    saved_eb = ek_beta.reshape(12, -1)[:, ids]
                    max_ek_error = max(
                        max_ek_error,
                        float(np.nanmax(abs(eb - np.nan_to_num(saved_eb)))),
                    )
                    np.testing.assert_allclose(
                        ep, pcs @ np.nan_to_num(saved_eb), atol=5e-11, rtol=1e-12
                    )
                    del stress, pcstress, ek_original, ek_recon
                    for context, ii in contexts.items():
                        for component, a, c in [
                            ("turbulent", q, p),
                            ("ekman", eq, ep),
                            ("combined", q + eq, p + ep),
                        ]:
                            metric = moments(a[ii], c[ii])
                            for quantity in [
                                "target_variance",
                                "reconstructed_variance",
                                "residual_variance",
                                "reconstruction_residual_covariance",
                                "correlation",
                            ]:
                                maps[f"{context}_{component}_{quantity}"][ids] = metric[
                                    quantity
                                ]
                            for season, sub in [
                                ("all", np.arange(len(ii))),
                                *[
                                    (
                                        s,
                                        np.flatnonzero(
                                            np.isin(months[ii].astype(int) % 12, ms)
                                        ),
                                    )
                                    for s, ms in [
                                        ("DJF", [11, 0, 1]),
                                        ("MAM", [2, 3, 4]),
                                        ("JJA", [5, 6, 7]),
                                        ("SON", [8, 9, 10]),
                                    ]
                                ],
                            ]:
                                m = (
                                    metric
                                    if season == "all"
                                    else moments(a[ii[sub]], c[ii[sub]])
                                )
                                for region, use in domain.items():
                                    use = use[ids]
                                    if use.any():
                                        reduce_metrics(
                                            acc,
                                            (context, region, component, season),
                                            {k: v[use] for k, v in m.items()},
                                            local_area[use],
                                            sc[use],
                                            a[ii[sub]][:, use],
                                        )
                        for label, a, c in [("target", q, eq), ("pc", p, ep)]:
                            cov = combined_moments(a[ii], c[ii])
                            for region, use in domain.items():
                                use = use[ids]
                                if use.any():
                                    reduce_metrics(
                                        acc,
                                        (
                                            context,
                                            region,
                                            f"turbulent_ekman_covariance_{label}",
                                        ),
                                        {"mechanism_covariance": cov[use]},
                                        local_area[use],
                                        sc[use],
                                    )
                    # Same full-record target and masks for annual nested versus true nested seasonal fits.
                    for k in [1, 3, 6, 12]:
                        cb = seasonal[f"coefficient_{k}"].sel(**select).values
                        inter = seasonal[f"intercept_{k}"].sel(**select).values
                        cb = apply(op, cb.reshape(4 * k, *aa.shape), aa).reshape(
                            4, k, -1
                        )
                        inter = apply(op, inter, aa)
                        for label, alt in [
                            ("annual", pcs[:, :k] @ b[:k]),
                            ("seasonal", seasonal_prediction(pcs, cb, inter, months)),
                        ]:
                            for context, ii in contexts.items():
                                m = moments(q[ii], alt[ii])
                                for region in REGION_NAMES:
                                    use = domain[region][ids]
                                    if use.any():
                                        reduce_metrics(
                                            alternatives,
                                            (context, region, label, str(k)),
                                            {n: v[use] for n, v in m.items()},
                                            local_area[use],
                                            sc[use],
                                        )
                    sub = weight[:, ids + offset].tocsr()
                    rows = np.unique(sub.nonzero()[0])
                    local = sub[rows]
                    for name, x in [
                        ("turbulent_target", q),
                        ("turbulent_pc", p),
                        ("ekman_target", eq),
                        ("ekman_pc", ep),
                    ]:
                        obs[name][:, rows] += (local @ (x * sc).T).T
                    print(h, "coarse rows", y0, "longitude", x0, "complete", flush=True)
            np.testing.assert_allclose(max_beta_error, 0, atol=2e-12)
            runtime.append(
                {
                    "hemisphere": h,
                    "coefficient_vs_original_upstream_max_error": max_processed_error,
                    "coarse_beta_max_error_W_m2_per_PC": max_beta_error,
                    "coarse_ekman_beta_max_error_W_m2_per_PC": max_ek_error,
                    "native_intercept_max_abs_W_m2": max_intercept,
                    "PC_sample_variance": np.var(pcs, axis=0, ddof=1),
                    "PC_full_record_mean": pcs.mean(axis=0),
                    "Ekman_active_area_support_fraction": float(
                        np.average(
                            np.nan_to_num(fraction).ravel()[ca], weights=coarsearea[ca]
                        )
                    ),
                }
            )
            # Compare three applied month-integrated source fields against source/H, without a new integration.
            for start in ["1979-02", "1980-02", "1984-01"]:
                ti = variability.calendar_window(months, start, 1)[0]
                folder = production_path(root, "model", h, np.datetime64(start, "M"))
                with xr.open_dataset(fingerprint(folder / "tendencies.nc")) as t:
                    for var, beta in [
                        ("atmospheric_heating", coarse_beta),
                        ("ekman_heating", ek_beta),
                    ]:
                        reconstructed = (
                            (pcs[ti] @ np.nan_to_num(beta.reshape(12, -1)))
                            * SCALE
                            / depth
                        )
                        pointwise = reconstructed.copy()
                        reconstructed = shared_polar_tendency(
                            reconstructed.reshape(shape),
                            geo.area.values,
                            geo.H.values,
                            geo.latitude.values,
                        ).ravel()
                        actual = t[var].values.ravel()
                        error = float(abs(actual[ca] - reconstructed[ca]).max())
                        np.testing.assert_allclose(
                            actual[ca], reconstructed[ca], atol=2e-12, rtol=2e-11
                        )
                        runtime.append(
                            {
                                "hemisphere": h,
                                "month": start,
                                "saved_applied_variable": var,
                                "shared_polar_source_projection_applied": True,
                                "maximum_pointwise_before_projection_difference_K_day": float(
                                    abs(actual[ca] - pointwise[ca]).max()
                                ),
                                "maximum_absolute_difference_K_day": error,
                            }
                        )
            dataset = xr.Dataset(
                {
                    k: (("latitude", "longitude"), v.reshape(shape))
                    for k, v in maps.items()
                },
                coords={
                    "latitude": geo.latitude.values,
                    "longitude": geo.longitude.values,
                },
                attrs={
                    "variance_units": "W2 m-4",
                    "covariance_units": "W2 m-4",
                    "correlation_units": "1",
                    "normalization": "population; fixed runtime coarse footprints; residual=raw target minus reconstruction",
                },
            )
            dataset["H_m"] = (("latitude", "longitude"), depth.reshape(shape))
            dataset["active_area_m2"] = (
                ("latitude", "longitude"),
                coarsearea.reshape(shape),
            )
            write_dataset(dataset, out / f"{h}_forcing_maps.nc")
            all_maps.append(out / f"{h}_forcing_maps.nc")
    save(out / "runtime_reconstruction_checks.json", runtime)
    save(out / "native_saved_fit_checks.json", native_checks)
    save(out / "variance_covariance_summaries.json", finalize_reductions(acc))
    save(out / "nested_regression_alternatives.json", finalize_reductions(alternatives))
    complexity(out, obs, months, midx, obsarea, common, root)
    saved_alternatives(out, other, inputs)
    review_saved_alternative_structure(root)
    save(
        out / "input_provenance.json",
        {
            "source_sha256": original_inputs,
            "original_input_stat": input_stat,
            "base_commit": subprocess.check_output(
                ["git", "rev-parse", "HEAD"], cwd=root, text=True
            ).strip(),
            "source_fingerprints": {p: checksum(root / p) for p in SOURCES},
            "versions": {
                p: importlib.metadata.version(p) for p in ["numpy", "scipy", "xarray"]
            },
            "historical_generator_fingerprints": read(
                root
                / "runs/maintenance/m01_storage_audit/source_fingerprint_discrepancy_diagnosis.json"
            ),
            "configuration": config,
        },
    )
    for p, s in input_stat.items():
        st = Path(p).stat()
        assert st.st_size == s["bytes"] and st.st_mtime_ns == s["mtime_ns"]
    figures(out)
    save(
        out / "runtime_storage.json",
        {
            "analysis_seconds_including_preservation": perf_counter() - started,
            "incremental_output_bytes_before_finalization": sum(
                p.stat().st_size for p in out.rglob("*") if p.is_file()
            ),
            "no_full_monthly_reconstruction_written": True,
            "peak_process_rss_bytes_macos": resource.getrusage(
                resource.RUSAGE_SELF
            ).ru_maxrss,
            "pointwise_tendency_qualification": "Q/(rho cp H); shared polar cap reduction is additionally applied in actual runtime checks. O01 common footprints exclude exact poles.",
        },
    )
    return {"completed_analysis": True, "directory": str(out)}


def complexity(out, fields, months, midx, area, regions, root):
    """Compact O02-style covariance, persistence and fixed-pair diagnostics."""
    spectra = {}
    persistence = {}
    coherence = {}
    maps = {}
    ratio_correlations = {}
    o02 = root / "runs/scientific_analysis/o02_statistical_evaluation"
    with xr.open_dataset(o02 / "common_grid_model.nc") as d:
        coords = {k: d[k].values for k in ["cell", "latitude", "longitude"]}
    for component in ["turbulent", "ekman", "combined"]:
        target = (
            fields["turbulent_target"] + fields["ekman_target"]
            if component == "combined"
            else fields[component + "_target"]
        )
        pc = (
            fields["turbulent_pc"] + fields["ekman_pc"]
            if component == "combined"
            else fields[component + "_pc"]
        )
        for sample, ids in [
            ("model_1979_1984", midx),
            ("training_1979_2026", np.arange(574)),
        ]:
            for name, values in [
                ("target", target),
                ("pc", pc),
                ("residual", target - pc),
            ]:
                x = values[ids]
                for region in [
                    "Global",
                    "North Atlantic",
                    "North Pacific",
                    "South Atlantic",
                    "Southern Indian Ocean",
                ]:
                    use = regions[region]
                    a = area[use]
                    y = x[:, use]
                    if component == "turbulent" or (
                        sample == "model_1979_1984" and region == "Global"
                    ):
                        # Full-context spectra are limited to the combined extratropics.
                        if sample == "model_1979_1984" or region == "Global":
                            e = variability.eof(y, a)
                            spectra[" / ".join([sample, component, name, region])] = {
                                k: e[k]
                                for k in [
                                    "eigenvalues",
                                    "fractions",
                                    "rank",
                                    "rank_tolerance_K2",
                                    "variance_closure_error_K2",
                                    "reconstruction_relative_error",
                                ]
                            }
                    regional = y @ (a / a.sum())
                    persistence[" / ".join([sample, component, name, region])] = {
                        "regional_acf": variability.acf(regional)[0][:, 0],
                        "pair_counts": variability.acf(regional)[1][:, 0],
                    }
                if sample == "model_1979_1984":
                    local = variability.acf(x)[0]
                    persistence[" / ".join([sample, component, name, "Global"])][
                        "area_mean_local_acf"
                    ] = [
                        float(
                            np.average(v[np.isfinite(v)], weights=area[np.isfinite(v)])
                        )
                        if np.isfinite(v).any()
                        else None
                        for v in local
                    ]
                    maps[f"{component}_{name}_local_variance_K2_day2"] = (
                        "cell",
                        np.var(x, axis=0),
                    )
                    maps[f"{component}_{name}_local_acf"] = (
                        ("lag", "cell"),
                        local[[0, 2, 5]],
                    )
                    for basin in REGION_NAMES[3:]:
                        with np.load(o02 / f"pairs_{basin.replace(' ', '_')}.npz") as p:
                            coherence[" / ".join([component, name, basin])] = (
                                variability.coherence(
                                    x,
                                    area,
                                    p["pairs"],
                                    p["distance_km"],
                                    p["direction"],
                                    p["bin_edges_km"],
                                )
                            )
        if component == "turbulent":
            ratio = np.var(pc[midx], axis=0) / np.var(target[midx], axis=0)
            with xr.open_dataset(o02 / "statistical_maps.nc") as o:
                for window in ["Argo_A", "Argo_B"]:
                    for region in REGION_NAMES:
                        use = regions[region]
                        ratio_correlations[f"{window} / {region}"] = (
                            variability.pattern_correlation(
                                ratio[use],
                                o[f"primary_{window}_variance_ratio"].values[use],
                                area[use],
                            )
                        )
    ds = xr.Dataset(
        maps,
        coords={
            "cell": coords["cell"],
            "latitude": ("cell", coords["latitude"]),
            "longitude": ("cell", coords["longitude"]),
            "lag": [1, 3, 6],
        },
        attrs={
            "variance_units": "K2 day-2",
            "operator": "Original O01 volume means of prescribed coarse tendencies; common22,052 footprints; not surface heat flux averaged directly",
            "seasonal_preprocessing": "original574-month calendar anomalies, then local window mean removal",
        },
    )
    write_dataset(ds, out / "common_footprint_tendency_diagnostics.nc")
    save(out / "EOF_spectra.json", spectra)
    save(out / "persistence.json", persistence)
    save(out / "spatial_coherence.json", coherence)
    save(
        out / "O02_geographic_associations.json",
        {
            "weighted_pattern_correlations_of_variance_retention_ratios": ratio_correlations,
            "interpretation": "Different historical samples, units and dynamical filtering; association only, no causal attribution or equal-variance-ratio assumption",
        },
    )


def saved_alternatives(out, other, inputs):
    results = {}
    for name in [
        "mslp_surface_regression_sensitivity",
        "mslp_radiation",
        "sst_feedback",
    ]:
        folder = other / "backend/diagnostics" / name
        metadata = read(folder / "reports/metadata.json")
        with (folder / "reports/regional_metrics.csv").open() as f:
            rows = list(csv.DictReader(f))
        chosen = [
            r
            for r in rows
            if r.get("region") == "global_ocean"
            and r.get("mask_policy") == "primary"
            and r.get("evaluation") in ["monthly_full", "monthly_complete"]
            and r.get("retained_modes") == "12"
        ]
        selected = []
        for r in chosen:
            if (
                name == "mslp_surface_regression_sensitivity"
                and r["variable"] != "turbulent"
            ):
                continue
            selected.append(r)
        results[name] = {
            "source": str(folder),
            "source_metadata_sha256": checksum(folder / "reports/metadata.json"),
            "metrics_csv_sha256": checksum(folder / "reports/regional_metrics.csv"),
            "selection": "global_ocean,primary,12PC,full/matched monthly; each hemisphere is an alternative global reconstruction, not additive",
            "rows": selected,
            "recorded_runtime": {k: v for k, v in metadata.items() if "elapsed" in k},
            "mask_and_feedback_qualification": metadata.get(
                "warning", metadata.get("feedback_caveat", metadata.get("scope"))
            ),
        }
        for filename in [
            "turbulent_radiative_covariance.csv",
            "variance_budgets.csv",
            "feedback_summary.csv",
        ]:
            p = folder / "reports" / filename
            if p.exists():
                with p.open() as f:
                    rows = list(csv.DictReader(f))
                selected = [
                    r
                    for r in rows
                    if r.get("region") == "global_ocean"
                    and r.get("mask_policy", "primary") == "primary"
                    and r.get("evaluation", "monthly_full")
                    in ["monthly_full", "monthly_complete"]
                ]
                results[name][filename] = {
                    "source_sha256": checksum(p),
                    "rows": selected[:40],
                    "qualification": "Existing saved diagnostic; source masks and sample normalization retained, not reinterpreted as V02-R-support performance.",
                }
    save(out / "existing_radiation_feedback_context.json", results)


def figures(out):
    import matplotlib

    matplotlib.use("Agg")
    import matplotlib.pyplot as plt

    maps = {
        h: xr.load_dataset(out / f"{h}_forcing_maps.nc") for h in ["north", "south"]
    }
    summary = read(out / "variance_covariance_summaries.json")
    alts = read(out / "nested_regression_alternatives.json")
    spectra = read(out / "EOF_spectra.json")
    pers = read(out / "persistence.json")
    coh = read(out / "spatial_coherence.json")
    plt.rcParams.update({"font.size": 8})

    def done(fig, n, title):
        fig.suptitle(title)
        fig.tight_layout(rect=(0, 0, 1, 0.96))
        for ext in ["png", "pdf"]:
            fig.savefig(out / f"figure_{n}.{ext}", dpi=150)
        plt.close(fig)

    fig, axes = plt.subplots(2, 3, figsize=(14, 8))
    vmax = max(
        float(maps[h]["model_1979_1984_turbulent_target_variance"].quantile(0.98))
        for h in maps
    )
    for row, h in enumerate(maps):
        d = maps[h]
        for col, (name, label) in enumerate(
            [
                ("target_variance", "ERA5 target"),
                ("reconstructed_variance", "12PC reconstruction"),
                ("residual_variance", "Residual"),
            ]
        ):
            a = d[f"model_1979_1984_turbulent_{name}"]
            m = axes[row, col].pcolormesh(
                d.longitude,
                d.latitude,
                a,
                vmin=0,
                vmax=vmax,
                cmap="magma",
                rasterized=True,
            )
            axes[row, col].set_title(h + " " + label + " variance W²/m⁴")
            plt.colorbar(m, ax=axes[row, col])
    done(
        fig,
        1,
        "Turbulent atmospheric variability: February1979–January1984; shared variance scale",
    )
    fig, axes = plt.subplots(2, 2, figsize=(12, 8))
    missing_limit = max(
        float(
            (
                maps[h]["model_1979_1984_turbulent_residual_variance"]
                * (SCALE / maps[h].H_m) ** 2
            ).quantile(0.99)
        )
        for h in maps
    )
    for ax, h in zip(axes[0], maps):
        d = maps[h]
        q = d["model_1979_1984_turbulent_residual_variance"] * (SCALE / d.H_m) ** 2
        m = ax.pcolormesh(
            d.longitude,
            d.latitude,
            q,
            vmin=0,
            vmax=missing_limit,
            cmap="magma",
            rasterized=True,
        )
        ax.set_title(h + " missing turbulent tendency variance K²/day²")
        plt.colorbar(m, ax=ax)
    for ax, regions in zip(
        axes[1],
        [
            REGION_NAMES,
            ["H_lt50", "H_50_150", "H_ge150", "speed_ge02", "rapid_obduction_lt30day"],
        ],
    ):
        x = np.arange(len(regions))
        for context, label in [
            ("model_1979_1984", "1979–84"),
            ("training_1979_2026", "1979–2026"),
        ]:
            ax.plot(
                x,
                [
                    summary[f"{context} / {r} / turbulent / all"]["tendency"][
                        "retained_variance_ratio"
                    ]
                    for r in regions
                ],
                "o-",
                label=label,
            )
        ax.set_xticks(x, regions, rotation=35, ha="right")
        ax.set_ylabel("Reconstructed / original tendency variance")
        ax.legend()
    done(
        fig,
        2,
        "Missing turbulent variability and fixed-H tendency relevance; static associations, no causality",
    )
    fig, axes = plt.subplots(2, 3, figsize=(14, 8))
    for name, color in [
        ("target", "#e07b39"),
        ("pc", "#2f4b7c"),
        ("residual", "#278c77"),
    ]:
        row = spectra[f"model_1979_1984 / turbulent / {name} / Global"]
        axes[0, 0].plot(
            np.arange(1, 11),
            100 * np.array(row["fractions"][:10]),
            "o-",
            label=name,
            color=color,
        )
        axes[0, 1].plot(
            range(1, 13),
            pers[f"model_1979_1984 / turbulent / {name} / Global"][
                "area_mean_local_acf"
            ],
            "o-",
            label=name,
            color=color,
        )
        axes[0, 2].plot(
            range(1, 13),
            pers[f"model_1979_1984 / turbulent / {name} / Global"]["regional_acf"],
            "o-",
            label=name,
            color=color,
        )
        for ax, basin in zip(axes[1], REGION_NAMES[3:6]):
            rows = coh[f"turbulent / {name} / {basin}"]["all"]
            ax.plot(
                [(r["low_km"] + r["high_km"]) / 2 for r in rows],
                [r["correlation"] for r in rows],
                "o-",
                label=name,
                color=color,
            )
            ax.set(
                title=basin,
                xlabel="Pair separation km",
                ylabel="Area-product spatial correlation",
            )
    axes[0, 0].set(xlabel="EOF", ylabel="Explained variance %")
    axes[0, 1].set(xlabel="Monthly lag", ylabel="Mean local correlation")
    axes[0, 2].set(xlabel="Monthly lag", ylabel="Regional-mean correlation")
    for ax in axes.ravel():
        ax.legend()
    done(
        fig,
        3,
        "Prescribed turbulent tendencies on O01 common footprints; same O02 spatial pair sample",
    )
    fig, axes = plt.subplots(2, 2, figsize=(12, 8))
    for ax, context in zip(axes[0], ["model_1979_1984", "training_1979_2026"]):
        for name in ["annual", "seasonal"]:
            ax.plot(
                [1, 3, 6, 12],
                [
                    alts[f"{context} / Global / {name} / {k}"]["tendency"][
                        "retained_variance_ratio"
                    ]
                    for k in [1, 3, 6, 12]
                ],
                "o-",
                label=name,
            )
        ax.set(
            title=context,
            xlabel="Actual nested PC count",
            ylabel="Retained tendency variance",
        )
        ax.legend()
    for i, label in enumerate(["target", "pc"]):
        for context in ["model_1979_1984", "training_1979_2026"]:
            cov = summary[f"{context} / Global / turbulent_ekman_covariance_{label}"][
                "tendency"
            ]["mechanism_covariance"]
            axes[1, 0].bar(f"{label}\n{context[0:5]}", 2 * cov)
    axes[1, 0].set_ylabel("2 Cov(turbulent, Ekman), K²/day²")
    saved = read(out / "existing_radiation_feedback_context.json")["mslp_radiation"][
        "rows"
    ]
    rows = [
        r
        for r in saved
        if r["hemisphere"] == "north"
        and r["model"] == "year_round"
        and r["evaluation"] == "monthly_full"
    ]
    axes[1, 1].bar(
        [r["variable"] for r in rows], [float(r["sd_ratio"]) ** 2 for r in rows]
    )
    axes[1, 1].set(
        title="Saved NH-PC global-ocean radiation context",
        ylabel="Retained variance ratio; native source mask",
    )
    axes[1, 1].tick_params(axis="x", rotation=25)
    done(
        fig,
        4,
        "Existing nested fits, cross-mechanism covariance and distinct radiation context",
    )


def verify(root):
    out = root / DESTINATION
    verify_records(root, read(out / "preservation_before.json"))
    if not (out / "integrity.json").exists():
        raise FileNotFoundError("V03-A not finalized")
    verify_records(root, read(out / "integrity.json"))
    for name, sha in read(out / "input_provenance.json")["source_sha256"].items():
        assert checksum(Path(name)) == sha
    verify_records(
        out / "execution_sources", read(out / "execution_sources/manifest.json")
    )
    verify_records(out / "final_sources", read(out / "final_sources/manifest.json"))
    for name, sha in read(out / "existing_alternative_structure_and_persistence.json")[
        "source_sha256"
    ].items():
        assert checksum(Path(name)) == sha
    for item in read(out / "existing_radiation_feedback_context.json").values():
        folder = Path(item["source"])
        assert (
            checksum(folder / "reports/metadata.json") == item["source_metadata_sha256"]
        )
        assert (
            checksum(folder / "reports/regional_metrics.csv")
            == item["metrics_csv_sha256"]
        )
        for name, record in item.items():
            if name.endswith(".csv"):
                assert checksum(folder / "reports" / name) == record["source_sha256"]
    return {
        "verified": True,
        "original_files_checked": len(read(out / "preservation_before.json")),
        "sealed_records": len(read(out / "integrity.json")),
        "globetest_read_only": True,
    }


def finalize(root):
    out = root / DESTINATION
    verify_records(root, read(out / "preservation_before.json"))
    save(
        out / "acceptance.json",
        {
            "methodology_accepted": True,
            "no_model_integration": True,
            "no_forcing_change": True,
            "no_independent_predictive_skill_claim": True,
            "original_scientific_evidence_preserved": True,
        },
    )
    final_sources = SOURCES + ["docs/v03a_atmospheric_forcing_characterization.md"]
    for name in final_sources:
        target = out / "final_sources" / name
        target.parent.mkdir(parents=True, exist_ok=True)
        shutil.copyfile(root / name, target)
    save(
        out / "final_sources/manifest.json",
        {p: checksum(root / p) for p in final_sources},
    )
    original = read(out / "execution_sources/manifest.json")
    save(
        out / "finalization.json",
        {
            "execution_to_final_source_changes": {
                p: {"execution": h, "final": checksum(root / p)}
                for p, h in original.items()
                if checksum(root / p) != h
            },
            "reason": "Supplementary review of existing alternative CSVs and final provenance/verification added after the successful forcing characterization; original execution archives retained.",
            "original_execution_evidence_rewritten": False,
            "successful_pass_runtime_seconds": read(out / "runtime_storage.json")[
                "analysis_seconds_including_preservation"
            ],
            "earlier_attempt_runtime_qualification": "One unprojected polar comparison failed; one partial pass stopped to cover the inactive Antarctic cap. Their source/preflight/log evidence is retained; their complete process durations were not instrumented. File-timestamp intervals bound only their post-preflight work, not total cost.",
            "incremental_root_apparent_bytes_before_seal": sum(
                p.stat().st_size for p in out.parent.rglob("*") if p.is_file()
            ),
        },
    )
    files = [
        p for p in out.parent.rglob("*") if p.is_file() and p.name != ".DS_Store"
    ] + [root / p for p in final_sources]
    save(
        out / "integrity.json",
        {str(p.relative_to(root)): checksum(p) for p in sorted(files)},
    )
    return verify(root)


def review_saved_alternative_structure(root):
    """Reuse compact upstream regional series/pattern diagnostics, without refits."""
    out = root / DESTINATION
    config = tomllib.loads((root / CONFIG).read_text())
    other = _historical_root()
    source = other / config["inputs"]["seasonal"]
    series_path = source / "reports/regional_timeseries.csv"
    groups = {}
    with series_path.open() as stream:
        for row in csv.DictReader(stream):
            if (
                row["variable"] == "turbulent"
                and row["evaluation"] == "monthly_full"
                and row["region"] == "global_ocean"
                and row["mask_policy"] == "primary"
            ):
                groups.setdefault(
                    (row["hemisphere"], row["model"], row["retained_modes"]), []
                ).append(row)
    result = {}
    for key, rows in groups.items():
        rows = sorted(rows, key=lambda r: r["date"])
        dates = np.array([r["date"] for r in rows], dtype="datetime64[M]")
        variability.calendar_window(dates, "1979-01", 574)
        q = np.array([float(r["observed"]) for r in rows])[:, None]
        p = np.array([float(r["reconstructed"]) for r in rows])[:, None]
        for period, ids in [
            ("model_1979_1984", variability.calendar_window(dates, "1979-02", 60)),
            ("training_1979_2026", np.arange(574)),
        ]:
            m = moments(q[ids], p[ids])
            result[" / ".join([period, *key])] = {
                "population_variance_and_covariance_W2_m4": {
                    k: float(v[0]) for k, v in m.items()
                },
                "acf": {
                    name: variability.acf(x[ids])[0][:, 0]
                    for name, x in [
                        ("target", q),
                        ("reconstruction", p),
                        ("residual", q - p),
                    ]
                },
                "pair_counts": variability.acf(q[ids])[1][:, 0],
                "interpretation": "Regional mean of saved native global-ocean support; hemisphere identifies predictor basis, not a disjoint ocean. Not mean local persistence or actual V02-R support.",
            }
    pattern_path = source / "seasonal_regressions/pattern_diagnostics.csv"
    with pattern_path.open() as stream:
        patterns = [
            r
            for r in csv.DictReader(stream)
            if r["variable"] == "turbulent"
            and r["region"] == "global_ocean"
            and r["mask_policy"] == "primary"
            and r["pattern"] == "year_round"
            and r["comparison_pattern"] != "year_round"
        ]
    intercepts = {}
    for h in ["north", "south"]:
        path = source / f"seasonal_regressions/{h}/turbulent_coefficients.nc"
        with (
            xr.open_dataset(path) as d,
            xr.open_dataset(
                root / f"data/processed/cnes_cls22_candidate/supplied_{h}_native.nc"
            ) as g,
        ):
            values = d.intercept_12.sel(latitude=g.latitude).values
            intercepts[h] = float(
                np.nanmax(abs(values[:, g.active.values.astype(bool)]))
            )
    save(
        out / "existing_alternative_structure_and_persistence.json",
        {
            "source_sha256": {str(p): checksum(p) for p in [series_path, pattern_path]},
            "regional_series_comparisons": result,
            "selected_original_coefficient_pattern_statistics": patterns,
            "seasonal_12PC_max_abs_intercept_W_m2_on_native_model_active": intercepts,
            "qualification": "Saved upstream diagnostics and actual nested seasonal coefficients; no new regression. Regional series use original native global-ocean masks; compare alternatives within that support, not directly to model-support local variances.",
        },
    )
    return {
        "saved_regional_series_groups": len(groups),
        "pattern_comparison_rows": len(patterns),
    }
