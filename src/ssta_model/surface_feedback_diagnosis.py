"""V03-G bounded offline forcing/feedback diagnosis; no ocean runner."""

import ast
import resource
import shutil
import subprocess
import tomllib
from contextlib import ExitStack
from pathlib import Path
from time import perf_counter

import numpy as np
import xarray as xr
from scipy.sparse import coo_matrix, load_npz

from ssta_model.analysis import variability as stat
from ssta_model.analysis.circulation import ekman_pumping
from ssta_model.analysis.expanded_forcing import InterceptFreeDesign, anomalies, seasons
from ssta_model.analysis.forcing_characterization import apply, block_operator
from ssta_model.analysis.historical_transport import REGION_NAMES, region_cells
from ssta_model.analysis.modern_circulation import quantiles
from ssta_model.analysis.surface_feedback import exchange_comparisons, relationship
from ssta_model.argo_observations import write_dataset
from ssta_model.atmospheric_forcing_characterization import read, save
from ssta_model.data.model_inputs import (
    constant_damping_statistics,
    extratropics,
    selected_damping,
)
from ssta_model.data.prepare import checksum
from ssta_model.expanded_annual_forcing import config as annual_config
from ssta_model.expanded_seasonal_forcing import SCALE, snapshot, summarize
from ssta_model.physics.ekman_mean_gradient import transport_heating
from ssta_model.radiative_forcing import component_covariance, record_metrics

CONFIG = "configs/v03g_surface_feedback.toml"
DESTINATION = "runs/scientific_analysis/v03g_surface_feedback"
REPORT = "docs/v03g_surface_feedback.md"
SOURCES = [
    CONFIG,
    "src/ssta_model/surface_feedback_diagnosis.py",
    "src/ssta_model/analysis/surface_feedback.py",
    "tests/test_surface_feedback.py",
    "experiments/diagnose_v03g_surface_feedback.py",
]
PREVIOUS = "runs/scientific_analysis/v03f_radiative_forcing"


def config(root):
    return tomllib.loads((root / CONFIG).read_text())


def groups(lat, lon, depth):
    yy, xx = np.meshgrid(lat, lon, indexing="ij")
    return {n: region_cells(yy.ravel(), xx.ravel(), n) for n in REGION_NAMES} | {
        "H_lt50": depth < 50,
        "H_50_150": (depth >= 50) & (depth < 150),
        "H_ge150": depth >= 150,
    }


def prepare(root, prior_log):
    out = root / DESTINATION
    if out.exists():
        raise FileExistsError("Preserve existing V03-G evidence")
    assert ast.literal_eval(prior_log.read_text())["verified"]
    cfg = config(root)
    other = Path(cfg["inputs"]["globetest"])
    paths = [other / cfg["inputs"][n] for n in ["sst", "surface", "feedback"]]
    paths += [
        other / "backend/app" / f"{n}.py"
        for n in ["sst_feedback", "sst_feedback_experiment", "mslp_surface_regression"]
    ]
    paths += [
        other / "backend/diagnostics/sst_feedback/reports" / n
        for n in [
            "metadata.json",
            "sst_feedback_report.md",
            "feedback_summary.csv",
            "mask_coverage.csv",
            "numerical_checks.json",
        ]
    ]
    with xr.open_dataset(paths[0]) as d:
        months = d.valid_time.values.astype("datetime64[M]")
        np.testing.assert_array_equal(
            months, np.datetime64("1979-01", "M") + np.arange(574)
        )
        assert d.sst.attrs["units"] == "K" and d.sst.attrs["GRIB_paramId"] == 34
    with xr.open_dataset(other / cfg["inputs"]["surface"]) as d:
        np.testing.assert_array_equal(
            d.valid_time.values.astype("datetime64[M]"), months
        )
        for name, parameter in [("avg_slhtf", 235034), ("avg_ishf", 235033)]:
            assert d[name].attrs["GRIB_paramId"] == parameter
            assert d[name].attrs["units"] == "W m**-2"
    before = read(root / PREVIOUS / "preservation_before.json") | read(
        root / PREVIOUS / "integrity.json"
    )
    before.update(
        {
            str(p.relative_to(root)): checksum(p)
            for p in (root / PREVIOUS).rglob("*")
            if p.is_file() and p.name != ".DS_Store"
        }
    )
    assert shutil.disk_usage(root).free > cfg["output"]["maximum_incremental_bytes"] * 2
    out.mkdir()
    save(out / "preservation_before.json", before)
    save(out / "external_inputs.json", {str(p): checksum(p) for p in paths})
    save(
        out / "preflight.json",
        {
            "configuration": cfg,
            "prior_verification": ast.literal_eval(prior_log.read_text()),
            "base_commit": subprocess.check_output(
                ["git", "rev-parse", "HEAD"], cwd=root, text=True
            ).strip(),
            "runtime_estimate_seconds": [300, 900],
            "peak_memory_estimate_bytes": 3000000000,
            "output_budget_bytes": cfg["output"]["maximum_incremental_bytes"],
            "free_bytes": shutil.disk_usage(root).free,
            "definitions": "Fixed prescribed gamma, intercept-free annual24, training-only target climates; observed held-out SST in exchange reconstruction is diagnostic conditioning. Observational comparison reanomalises SST and qualified layer against identical2004–2018 calendar reference with symmetric native overlap support. No integration or feedback estimation.",
            "sibling_head": subprocess.check_output(
                ["git", "rev-parse", "HEAD"], cwd=other, text=True
            ).strip(),
            "sibling_status": subprocess.check_output(
                ["git", "status", "--short"], cwd=other, text=True
            ),
            "sibling_ignore_sha256": checksum(other / ".gitignore"),
        },
    )
    snapshot(root, out / "execution_sources", SOURCES)
    return {"prepared": True, "preserved_records": len(before)}


def audit_feedback(root):
    cfg = config(root)
    other = Path(cfg["inputs"]["globetest"])
    out = root / DESTINATION
    expected = read(root / "data/processed/manifest.json")["surface_damping"]
    p = other / cfg["inputs"]["feedback"]
    assert checksum(p) == expected["estimation"]["source_sha256"]
    with (
        xr.open_dataset(p) as d,
        xr.open_dataset(root / "data/processed/era5_ocean_mask.nc") as mask,
    ):
        field = selected_damping(d)
        estimate = constant_damping_statistics(
            {h: extratropics(field, h) for h in ["north", "south"]}, mask
        )
        np.testing.assert_allclose(
            estimate["global"]["area_weighted_mean"],
            cfg["physics"]["gamma"],
            rtol=0,
            atol=0,
        )
        # This checks the retained estimator, without estimating new feedback maps.
        error = 0.0
        for case in d.case.values:
            for lag in d.lag.values:
                num = d.numerator.sel(case=case, lag=lag, target=0).values
                den = d.denominator.sel(case=case, lag=lag).values
                actual = d.gamma.sel(case=case, lag=lag, target=0).values
                calc = np.divide(
                    -num, den, out=np.full_like(num, np.nan), where=abs(den) > 1e-14
                )
                np.testing.assert_array_equal(np.isfinite(actual), np.isfinite(calc))
                good = np.isfinite(actual)
                error = max(error, float(abs(actual[good] - calc[good]).max()))
        assert error < 1e-10
    save(
        out / "feedback_audit.json",
        {
            "exact_original_damping_source_sha256": checksum(p),
            "original_supplied_name": "SST damping.nc",
            "actual_source_path": str(p),
            "calibration": estimate,
            "maximum_saved_estimator_ratio_error": error,
            "no_feedback_estimation_rerun": True,
            "assumption": "Q=F-gamma*SST; lag estimate=gamma-Cov(SST_lead,F)/Cov(SST_lead,SST); SST-leading forcing covariance must be negligible. Reliability does not establish this assumption.",
        },
    )
    return estimate


def forcing(root):
    started = perf_counter()
    cfg = config(root)
    acfg = annual_config(root)
    out = root / DESTINATION
    if (out / "coefficients").exists():
        raise FileExistsError("Preserve partial/completed forcing work")
    (out / "coefficients").mkdir()
    gamma = cfg["physics"]["gamma"]
    other = Path(cfg["inputs"]["globetest"])
    with xr.open_dataset(
        root
        / "runs/scientific_analysis/o02_statistical_evaluation/common_grid_model.nc"
    ) as d:
        cells, obsarea, obslat, obslon, obsdepth = [
            d[n].values
            for n in ["cell", "active_overlap_area", "latitude", "longitude", "H_m"]
        ]
    weight = load_npz(
        root
        / "runs/scientific_analysis/o01_argo_fixed_layer_observations/model_volume_weights.npz"
    )[cells].tocsr()
    weight = weight.multiply(1 / np.asarray(weight.sum(axis=1))).tocsr()
    common = np.zeros((2, 3, 60, len(cells)))
    acc, checks, conditions, covacc = {}, {}, {}, {}
    for h, offset in [("north", 0), ("south", 101520)]:
        with ExitStack() as stack:

            def opened(p):
                return stack.enter_context(xr.open_dataset(p, cache=False))

            basis = opened(root / acfg["inputs"][f"{h}_basis"])
            months = basis.time.values.astype("datetime64[M]")
            pc = basis.standardized_pc.values
            fp = (
                "verified_offline/north_fold_predictors.nc"
                if h == "north"
                else "verified_analysis/south_fold_predictors.nc"
            )
            folds = opened(
                root / "runs/scientific_analysis/v03b_expanded_seasonal_forcing" / fp
            )
            np.testing.assert_array_equal(
                folds.time.values.astype("datetime64[M]"), months
            )
            labels = folds.test_fold.values
            trials = [("full", pc, np.arange(574), np.arange(574))] + [
                (
                    str(i),
                    folds.projected_pc.values[i],
                    np.flatnonzero(labels != i),
                    np.flatnonzero(labels == i),
                )
                for i in range(5)
            ]
            assert [len(t[3]) for t in trials[1:]] == [120, 120, 120, 108, 106]
            designs = {
                n: InterceptFreeDesign(x, months, train, 24, False)
                for n, x, train, test in trials
            }
            conditions[h] = {n: d.diagnostics for n, d in designs.items()}
            raw = opened(other / cfg["inputs"]["surface"])
            sst = opened(other / cfg["inputs"]["sst"])
            for d in [raw, sst]:
                np.testing.assert_array_equal(
                    d.valid_time.values.astype("datetime64[M]"), months
                )
            native = opened(
                root / f"data/processed/cnes_cls22_candidate/supplied_{h}_native.nc"
            )
            geo = opened(
                root / acfg["inputs"]["reference"] / f"{h}_geometry_initial.nc"
            )
            ek = opened(root / acfg["inputs"]["ekman_cache"] / f"{h}_native.nc")
            old = opened(
                root / cfg["inputs"]["reference"] / "coefficients" / f"{h}_runtime.nc"
            )
            with np.load(root / acfg["inputs"]["preview_cache"] / f"{h}.npz") as c:
                mapping = c["native_mapping"]
            active, area = native.active.values.astype(bool), native.area.values
            shape = geo.area.shape
            ca = geo.area.values.ravel()
            depth = geo.H.values.ravel()
            masks = groups(geo.latitude.values, geo.longitude.values, depth)
            one = np.ones(active.shape)
            zero = np.zeros_like(one)
            wet = np.isfinite(ek.background_temperature.values)

            def heat(a, b):
                return transport_heating(
                    *ekman_pumping(
                        a, b, native.latitude.values, native.longitude.values, ocean=wet
                    )[:2],
                    ek.gradient_east.values,
                    ek.gradient_north.values,
                )

            tx, ty = heat(one, zero), heat(zero, one)
            support = active & np.isfinite(tx) & np.isfinite(ty)
            coefficients = {
                n: np.full((24, np.prod(shape)), np.nan)
                for n in ["sst_projection", "adjusted_turbulent"]
            }
            errors = {
                "adjusted_identity": 0.0,
                "raw_preserved": 0.0,
                "native_aggregation_commutation": 0.0,
            }
            for y0 in range(0, shape[0], cfg["analysis"]["coarse_latitude_chunk"]):
                rows = np.flatnonzero(
                    np.isin(
                        mapping[:, 0] // shape[1], np.arange(y0, min(y0 + 24, shape[0]))
                    )
                )
                ys = slice(rows[0], rows[-1] + 1)
                for x0 in range(0, 1440, 240):
                    xs = slice(x0, x0 + 240)
                    aa = active[ys, xs]
                    ids = np.unique(mapping[ys, xs][aa])
                    if not len(ids):
                        continue
                    op = block_operator(mapping[ys, xs], area[ys, xs], aa, ids)
                    select = {
                        "latitude": native.latitude.isel(latitude=ys),
                        "longitude": native.longitude.isel(longitude=xs),
                    }
                    s = sst.sst.sel(**select).values.astype(float)
                    values = {
                        n: raw[var].sel(**select).values.astype(float)
                        for n, var in [
                            ("latent", "avg_slhtf"),
                            ("sensible", "avg_ishf"),
                            ("tx", "avg_iews"),
                            ("ty", "avg_inss"),
                        ]
                    }
                    values = {
                        "q": apply(op, values["latent"] + values["sensible"], aa),
                        "sst": apply(op, s, aa),
                        "ekman": apply(
                            op,
                            np.where(
                                support[ys, xs],
                                values["tx"] * tx[ys, xs] + values["ty"] * ty[ys, xs],
                                0,
                            ),
                            aa,
                        ),
                    }
                    for trial, x, train, test in trials:
                        target = {
                            n: anomalies(v, months, train)[0] for n, v in values.items()
                        }
                        beta = {n: designs[trial].fit(v) for n, v in target.items()}
                        direct = designs[trial].fit(target["q"] + gamma * target["sst"])
                        errors["adjusted_identity"] = max(
                            errors["adjusted_identity"],
                            float(abs(direct - beta["q"] - gamma * beta["sst"]).max()),
                        )
                        pred = {n: designs[trial].predict(v) for n, v in beta.items()}
                        cases = exchange_comparisons(
                            target["q"], target["sst"], pred["q"], pred["sst"], gamma
                        )
                        cases |= {
                            "raw_plus_ekman": (
                                target["q"] + target["ekman"],
                                pred["q"] + pred["ekman"],
                            ),
                            "adjusted_plus_ekman": (
                                target["q"] + gamma * target["sst"] + target["ekman"],
                                pred["q"] + gamma * pred["sst"] + pred["ekman"],
                            ),
                        }
                        for n, (q, p) in cases.items():
                            record_metrics(
                                acc,
                                trial,
                                n,
                                q[test],
                                p[test],
                                months[test],
                                ids,
                                ca,
                                depth,
                                masks,
                            )
                            if trial == "full":
                                record_metrics(
                                    acc,
                                    "V02R_months",
                                    n,
                                    q[1:61],
                                    p[1:61],
                                    months[1:61],
                                    ids,
                                    ca,
                                    depth,
                                    masks,
                                )
                        if trial == "full":
                            coefficients["sst_projection"][:, ids] = beta["sst"][0]
                            coefficients["adjusted_turbulent"][:, ids] = direct[0]
                            errors["raw_preserved"] = max(
                                errors["raw_preserved"],
                                float(
                                    abs(
                                        beta["q"][0]
                                        - old.turbulent.values.reshape(24, -1)[:, ids]
                                    ).max()
                                ),
                            )
                            nb = designs["full"].fit(
                                anomalies(s[:, aa], months, np.arange(574))[0]
                            )[0]
                            tile = np.zeros((24, *aa.shape))
                            tile[:, aa] = nb
                            errors["native_aggregation_commutation"] = max(
                                errors["native_aggregation_commutation"],
                                float(abs(apply(op, tile, aa) - beta["sst"][0]).max()),
                            )
                            w = weight[:, ids + offset]
                            for j, n in enumerate(["q", "sst", "ekman"]):
                                scale = gamma if n == "sst" else 1.0
                                common[0, j] += (
                                    w @ (target[n][1:61] * scale * SCALE / depth[ids]).T
                                ).T
                                common[1, j] += (
                                    w @ (pred[n][1:61] * scale * SCALE / depth[ids]).T
                                ).T
                            for kind, fields in [
                                ("target", target),
                                ("reconstructed", pred),
                            ]:
                                xx = np.stack(
                                    [
                                        fields["q"][1:61],
                                        gamma * fields["sst"][1:61],
                                        fields["ekman"][1:61],
                                    ]
                                )
                                for unit, factor in [
                                    ("flux", 1.0),
                                    ("tendency", SCALE / depth[ids]),
                                ]:
                                    for region, mask in masks.items():
                                        use = mask[ids]
                                        a = ca[ids][use]
                                        if not len(a):
                                            continue
                                        key = f"{kind} / {unit} / {region}"
                                        row = covacc.setdefault(
                                            key, {"area": 0.0, "sum": np.zeros((3, 3))}
                                        )
                                        row["area"] += float(a.sum())
                                        row["sum"] += (
                                            component_covariance(
                                                (xx * factor)[..., use], a
                                            )
                                            * a.sum()
                                        )
                print("V03-G forcing tile", h, y0, flush=True)
            assert max(errors.values()) < 1e-10, errors
            active_coarse = geo.active.values.astype(bool).ravel()
            np.testing.assert_array_equal(
                (np.zeros(24) @ coefficients["sst_projection"][:, active_coarse]), 0.0
            )
            write_dataset(
                xr.Dataset(
                    {
                        n: (("mode", "latitude", "longitude"), v.reshape(24, *shape))
                        for n, v in coefficients.items()
                    },
                    coords={
                        "mode": np.arange(1, 25),
                        "latitude": geo.latitude,
                        "longitude": geo.longitude,
                    },
                    attrs={
                        "sst_projection_units": "K per dimensionless PC",
                        "adjusted_turbulent_units": "W/m2 per dimensionless PC",
                        "raw_reference": str(
                            (
                                root
                                / cfg["inputs"]["reference"]
                                / "coefficients"
                                / f"{h}_runtime.nc"
                            ).relative_to(root)
                        ),
                        "gamma": gamma,
                        "target": "Q_prime+gamma*SST_prime; no intercept; full-record calendar climatology removed",
                    },
                ),
                out / "coefficients" / f"{h}.nc",
            )
            delta = gamma * coefficients["sst_projection"][:, active_coarse]
            checks[h] = errors | {
                "zero_PC_exactly_zero": True,
                "area_mean_slope_difference_L2_W_m2": float(
                    np.average(np.linalg.norm(delta, axis=0), weights=ca[active_coarse])
                ),
            }
    save(out / "forcing_metrics.json", summarize(acc))
    save(out / "coefficient_verification.json", checks)
    save(out / "predictor_conditioning.json", conditions)
    save(
        out / "signed_covariance.json",
        {
            "components": ["raw_turbulent", "gamma_times_SST", "unchanged_Ekman"],
            "units": {"flux": "W2/m4", "tendency": "K2/day2"},
            "matrices": {k: v["sum"] / v["area"] for k, v in covacc.items()},
        },
    )
    source_complexity(root, out, common, cells, obsarea, obslat, obslon, obsdepth)
    save(
        out / "forcing_complete.json",
        {
            "complete": True,
            "seconds": perf_counter() - started,
            "peak_RSS_bytes": resource.getrusage(resource.RUSAGE_SELF).ru_maxrss,
            "new_integrations": 0,
        },
    )
    return {"forcing_complete": True}


def source_complexity(root, out, common, cells, area, lat, lon, depth):
    masks = {n: region_cells(lat, lon, n) for n in REGION_NAMES} | {
        "H_lt50": depth < 50,
        "H_50_150": (depth >= 50) & (depth < 150),
        "H_ge150": depth >= 150,
    }
    result = {}
    series = {}
    for ki, kind in enumerate(["target", "reconstructed"]):
        q, s, e = common[ki]
        fields = {
            "raw": q,
            "adjustment": s,
            "adjusted": q + s,
            "ekman": e,
            "raw_plus_ekman": q + e,
            "adjusted_plus_ekman": q + s + e,
        }
        for name, x in fields.items():
            for region, use in masks.items():
                if not use.any():
                    continue
                y, a = x[:, use], area[use]
                w = a / a.sum()
                lag = stat.acf(y, maximum_lag=1)[0][0]
                finite = np.isfinite(lag)
                r = {
                    "local_variance_K2_day2": float(w @ np.var(y, axis=0)),
                    "mean_local_lag1": float(np.average(lag[finite], weights=a[finite]))
                    if finite.any()
                    else None,
                    "regional_variance_K2_day2": float(np.var(y @ w)),
                    "regional_lag1": float(stat.acf(y @ w, maximum_lag=1)[0][0, 0]),
                }
                if region in REGION_NAMES:
                    eigen = stat.eof(y, a)
                    r["EOF5_fraction"] = float(eigen["fractions"][:5].sum())
                if region in REGION_NAMES[3:]:
                    with np.load(
                        root
                        / "runs/scientific_analysis/o02_statistical_evaluation"
                        / f"pairs_{region.replace(' ', '_')}.npz"
                    ) as p:
                        r["coherence"] = stat.coherence(
                            x,
                            area,
                            p["pairs"],
                            p["distance_km"],
                            p["direction"],
                            p["bin_edges_km"],
                        )["all"]
                result[f"{kind} / {name} / {region}"] = r
                series[f"{kind}_{name}_{region.replace(' ', '_')}"] = ("month", y @ w)
    save(out / "forcing_complexity.json", result)
    write_dataset(
        xr.Dataset(
            series,
            coords={"month": np.datetime64("1979-02", "M") + np.arange(60)},
            attrs={"units": "K/day; prescribed sources, not ocean temperatures"},
        ),
        out / "regional_forcing_series.nc",
    )


def observation_operators(root, sst, cells):
    """Exact O01 native overlap area/volume, mapped to original ERA5 indices."""
    cfg = config(root)
    with xr.open_dataset(root / cfg["inputs"]["overlap"]) as d:
        argo, hemi, native, area, volume = [
            d[n].values
            for n in [
                "argo_cell",
                "hemisphere",
                "native_flat_index",
                "overlap_area",
                "overlap_volume",
            ]
        ]
    lookup = np.full(145 * 360, -1, int)
    lookup[cells] = np.arange(len(cells))
    keep = lookup[argo] >= 0
    argo, hemi, native, area, volume = [
        a[keep] for a in [argo, hemi, native, area, volume]
    ]
    column = np.empty(len(argo), int)
    for i, h in enumerate(["north", "south"]):
        with xr.open_dataset(
            root / f"data/processed/cnes_cls22_candidate/supplied_{h}_native.nc"
        ) as d:
            iy = np.rint((90 - d.latitude.values) * 4).astype(int)
            ix = np.rint(d.longitude.values * 4).astype(int)
            np.testing.assert_array_equal(sst.latitude.values[iy], d.latitude.values)
            np.testing.assert_array_equal(sst.longitude.values[ix], d.longitude.values)
            index = (iy[:, None] * 1440 + ix[None, :]).ravel()
            column[hemi == i] = index[native[hemi == i]]
    operators = []
    totals = []
    for w in [area, volume]:
        op = coo_matrix(
            (w, (lookup[argo], column)), shape=(len(cells), 721 * 1440)
        ).tocsr()
        total = np.asarray(op.sum(axis=1)).ravel()
        assert np.all(total > 0)
        op = op.multiply(1 / total[:, None]).tocsr()
        np.testing.assert_allclose(op @ np.ones(op.shape[1]), 1, atol=4e-15, rtol=0)
        operators.append(op)
        totals.append(total)
    return operators, totals


def summarize_relationship(local, area, masks):
    result = {}
    for region, use in masks.items():
        if not use.any():
            continue
        a = area[use]
        row = {"cells": int(use.sum()), "area_m2": float(a.sum())}
        for name, v in local.items():
            values = v[use]
            finite = np.isfinite(values)
            row[name] = (
                float(np.average(values[finite], weights=a[finite]))
                if finite.any()
                else None
            )
            if name in [
                "correlation",
                "variance_ratio",
                "slope_SST_on_layer",
                "descriptive_gamma_times_slope_W_m2_K",
            ]:
                row[name + "_p05_p50_p95"] = quantiles(values, a, [0.05, 0.5, 0.95])
        row["ratio_of_area_mean_variances"] = (
            row["sst_variance_K2"] / row["layer_variance_K2"]
        )
        row["gamma_times_SST_minus_layer_RMS_W_m2"] = float(
            np.sqrt(row["gamma_times_SST_minus_layer_variance_W2_m4"])
        )
        result[region] = row
    return result


def observations(root):
    started = perf_counter()
    cfg = config(root)
    out = root / DESTINATION
    gamma = cfg["physics"]["gamma"]
    if (out / "observation_relationship_maps.nc").exists():
        raise FileExistsError("Preserve existing observations")
    with xr.open_dataset(root / cfg["inputs"]["observations"]) as d:
        joint = d.joint_support.values == 1
        cells = np.flatnonzero(joint)
        months = d.time.values.astype("datetime64[M]")
        np.testing.assert_array_equal(
            months, np.datetime64("2004-01", "M") + np.arange(180)
        )
        layer = d.theta_candidate.values[:, joint]
        original_prime = d.theta_prime_candidate.values[:, joint]
        area = d.active_overlap_area.values[joint]
        depth = d.H_effective.values[joint]
        volume = d.effective_layer_volume.values[joint]
        yy, xx = np.meshgrid(d.latitude.values, d.longitude.values, indexing="ij")
        lat = yy.ravel()[cells]
        lon = xx.ravel()[cells]
    with xr.open_dataset(Path(cfg["inputs"]["globetest"]) / cfg["inputs"]["sst"]) as d:
        index = stat.calendar_window(
            d.valid_time.values.astype("datetime64[M]"), "2004-01", 180
        )
        op, totals = observation_operators(root, d, cells)
        np.testing.assert_allclose(totals[0], area, rtol=2e-13, atol=1e-5)
        np.testing.assert_allclose(totals[1], volume, rtol=2e-13, atol=1e-3)
        values = np.empty((2, 180, len(cells)))
        valid = np.ones(len(cells), bool)
        for start in range(0, 180, cfg["analysis"]["observation_time_chunk"]):
            ii = index[start : start + cfg["analysis"]["observation_time_chunk"]]
            x = (
                d.sst.isel(valid_time=ii).values.reshape(len(ii), -1).astype(float)
                - 273.15
            )
            finite = np.isfinite(x)
            for k, matrix in enumerate(op):
                cover = np.asarray(matrix @ finite.T).T
                valid &= np.all(cover > 1 - 1e-12, axis=0)
                values[k, start : start + len(ii)] = np.asarray(
                    matrix @ np.where(finite, x, 0).T
                ).T
            print("V03-G paired SST months", start + len(ii), flush=True)
    assert valid.any()
    support = {
        "original_O01T_cells": len(cells),
        "symmetric_cells": int(valid.sum()),
        "excluded_incomplete_SST_cells": int((~valid).sum()),
        "original_area_m2": float(area.sum()),
        "symmetric_area_m2": float(area[valid].sum()),
        "overlap_first": "2004-01",
        "overlap_last": "2018-12",
        "native_weights": "Original overlap_area and overlap_volume=A_native*H_native; not effective-H multiplication after surface averaging",
        "no_observational_interpolation": True,
        "no_O02_primary_mask_change": True,
    }
    cells, area, depth, lat, lon = [a[valid] for a in [cells, area, depth, lat, lon]]
    layer = layer[:, valid]
    original_prime = original_prime[:, valid]
    values = values[:, :, valid]
    theta, climate = anomalies(layer, months, np.arange(180))
    np.testing.assert_allclose(theta, original_prime, rtol=0, atol=3e-14)
    ssts = [anomalies(v, months, np.arange(180))[0] for v in values]
    masks = {n: region_cells(lat, lon, n) for n in REGION_NAMES} | {
        "H_lt50": depth < 50,
        "H_50_150": (depth >= 50) & (depth < 150),
        "H_ge150": depth >= 150,
    }
    summaries = {}
    maps = {}
    lags = {}
    series = {}
    season_label = seasons(months)
    for k, name in enumerate(["area_weighted_SST", "volume_matched_SST"]):
        s = ssts[k]
        for season in [
            "all",
            "DJF",
            "MAM",
            "JJA",
            "SON",
            "local_winter",
            "local_summer",
        ]:
            local = {}
            if season.startswith("local_"):
                for north in [True, False]:
                    use = (lat >= 0) == north
                    si = (
                        (0 if north else 2)
                        if season == "local_winter"
                        else (2 if north else 0)
                    )
                    r = relationship(
                        s[season_label == si][:, use],
                        theta[season_label == si][:, use],
                        gamma,
                    )
                    for n, v in r.items():
                        if n not in local:
                            local[n] = np.full(len(cells), np.nan)
                        local[n][use] = v
            else:
                ii = (
                    np.ones(180, bool)
                    if season == "all"
                    else season_label == ["DJF", "MAM", "JJA", "SON"].index(season)
                )
                local = relationship(s[ii], theta[ii], gamma)
            summaries[f"{name} / {season}"] = summarize_relationship(local, area, masks)
            for n, v in local.items():
                maps[f"{name}_{season}_{n}"] = ("cell", v)
        for lag in range(-3, 4):
            response = np.arange(max(lag, 0), min(180, 180 + lag))
            local = relationship(s[response - lag], theta[response], gamma)
            lags[f"{name} / {lag}"] = summarize_relationship(local, area, masks)
        for region, use in masks.items():
            if not use.any():
                continue
            a = area[use]
            w = a / a.sum()
            ss = s[:, use] @ w
            tt = theta[:, use] @ w
            series[f"{name}_{region.replace(' ', '_')}"] = ("month", ss)
            if k == 0:
                series[f"layer_{region.replace(' ', '_')}"] = ("month", tt)
            summaries[f"{name} / all"][region]["regional_mean_correlation"] = float(
                np.corrcoef(ss, tt)[0, 1]
            )
        local = relationship(s, theta, gamma)
        np.testing.assert_allclose(
            local["SST_minus_layer_variance_K2"],
            local["sst_variance_K2"]
            + local["layer_variance_K2"]
            - 2 * local["slope_SST_on_layer"] * local["layer_variance_K2"],
            atol=1e-13,
            rtol=2e-12,
        )
    support["area_vs_volume_SST_anomaly_RMS_K"] = float(
        np.sqrt(np.average(np.mean((ssts[0] - ssts[1]) ** 2, axis=0), weights=area))
    )
    write_dataset(
        xr.Dataset(
            maps,
            coords={
                "cell": cells,
                "latitude": ("cell", lat),
                "longitude": ("cell", lon),
                "H_m": ("cell", depth),
            },
            attrs={
                "SST": "ERA5 monthly SST; anomalies against own2004–2018 calendar means",
                "layer": "Original qualified O01-T theta_candidate; same calendar period",
                "slope": "Descriptive SST-on-layer, not causal feedback or gamma calibration",
                "gamma": gamma,
                "winter": "DJF north, JJA south; summer converse",
                "temperature_units": "K anomalies",
            },
        ),
        out / "observation_relationship_maps.nc",
    )
    write_dataset(
        xr.Dataset(
            series,
            coords={"month": months},
            attrs={
                "units": "K; original common-reference anomalies; no data interpolation"
            },
        ),
        out / "observation_regional_series.nc",
    )
    save(out / "observation_support.json", support)
    save(out / "observation_relationships.json", summaries)
    save(
        out / "observation_lag_relationships.json",
        {
            "positive_lag": "SST(t-lag) versus layer(t), no roll or gap bridging",
            "results": lags,
        },
    )
    save(
        out / "observations_complete.json",
        {
            "complete": True,
            "seconds": perf_counter() - started,
            "peak_RSS_bytes": resource.getrusage(resource.RUSAGE_SELF).ru_maxrss,
        },
    )
    return support
