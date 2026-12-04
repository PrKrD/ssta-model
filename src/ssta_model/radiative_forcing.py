"""Opt-in V03-F radiation: reused predictors, bounded offline gate, no defaults."""

import ast
import resource
import shutil
import subprocess
import tomllib
from contextlib import ExitStack
from pathlib import Path
from time import perf_counter

import netCDF4
import numpy as np
import xarray as xr
from scipy.sparse import load_npz

from ssta_model.analysis import variability as stat
from ssta_model.analysis.circulation import ekman_pumping
from ssta_model.analysis.expanded_forcing import InterceptFreeDesign, anomalies, seasons
from ssta_model.analysis.forcing_characterization import (
    apply,
    block_operator,
    shared_polar_tendency,
)
from ssta_model.analysis.modern_circulation import domains
from ssta_model.argo_observations import write_dataset
from ssta_model.atmospheric_forcing_characterization import read, save
from ssta_model.data.prepare import checksum
from ssta_model.expanded_annual_forcing import config as annual_config
from ssta_model.expanded_seasonal_forcing import (
    SCALE,
    accumulate,
    local_statistics,
    snapshot,
    summarize,
    upstream,
)
from ssta_model.forcing.historical import reconstruct_month
from ssta_model.physics.ekman_mean_gradient import transport_heating
from ssta_model.transport_boundary_diagnosis import DESTINATION as PREVIOUS

CONFIG = "configs/v03f_radiative_forcing.toml"
REPORT = "docs/v03f_radiative_forcing.md"
DESTINATION = "runs/scientific_analysis/v03f_radiative_forcing"
SOURCES = [
    CONFIG,
    "src/ssta_model/radiative_forcing.py",
    "experiments/run_v03f_radiation.py",
    "tests/test_radiative_forcing.py",
]
RADIATION = ["shortwave", "longwave", "radiation"]
COMPONENTS = ["turbulent", "shortwave", "longwave", "ekman"]
BASINS = ["North Atlantic", "North Pacific", "South Atlantic", "Southern Indian Ocean"]


def config(root):
    return tomllib.loads((root / CONFIG).read_text())


def component_covariance(values, area):
    """Signed population local covariance, followed by physical-area averaging."""
    x = np.asarray(values, float)
    x = x - x.mean(axis=1, keepdims=True)
    return np.einsum("itc,jtc,c->ij", x, x, area / area.sum()) / x.shape[1]


def integration_gate(metrics, counts, verified):
    """Predeclared conservative gate; all MSEs use the SAME inclusive target."""

    def mse(trial, name, region="Global"):
        return metrics[f"{trial} / {name} / tendency / {region} / all"][
            "mean_square_error"
        ]

    total = sum(counts)
    aggregate = {
        name: sum(n * mse(str(i), name) for i, n in enumerate(counts)) / total
        for name in ["combined", "radiation_omitted"]
    }
    fold_improvement = [
        1 - mse(str(i), "combined") / mse(str(i), "radiation_omitted") for i in range(5)
    ]
    regional_improvement = {
        r: 1
        - sum(n * mse(str(i), "combined", r) for i, n in enumerate(counts))
        / sum(n * mse(str(i), "radiation_omitted", r) for i, n in enumerate(counts))
        for r in BASINS
    }
    radiation_error = (
        sum(n * mse(str(i), "radiation") for i, n in enumerate(counts)) / total
    )
    zero = (
        sum(
            n
            * metrics[f"{i} / radiation / tendency / Global / all"][
                "zero_prediction_mean_square"
            ]
            for i, n in enumerate(counts)
        )
        / total
    )
    checks = {
        "compatible_and_verified_reconstruction": bool(verified),
        "positive_radiation_skill": radiation_error < zero,
        "aggregate_combined_MSE_improves": aggregate["combined"]
        < aggregate["radiation_omitted"],
        "every_block_nonworse": all(v >= 0 for v in fold_improvement),
        "every_principal_basin_nonworse": all(
            v >= 0 for v in regional_improvement.values()
        ),
    }
    return {
        "passed": all(checks.values()),
        "checks": checks,
        "aggregate_MSE_K2_day2": aggregate,
        "aggregate_combined_MSE_reduction_fraction": 1
        - aggregate["combined"] / aggregate["radiation_omitted"],
        "radiation_skill_vs_zero": 1 - radiation_error / zero,
        "fold_combined_MSE_reduction_fraction": fold_improvement,
        "regional_combined_MSE_reduction_fraction": regional_improvement,
        "integration_started": False,
    }


def prepare(root, prior_log):
    out = root / DESTINATION
    if out.exists():
        raise FileExistsError("Retain existing V03-F evidence")
    assert ast.literal_eval(prior_log.read_text())["verified"]
    cfg = config(root)
    other = Path(cfg["inputs"]["globetest"])
    _, reg = upstream(other)
    external = [
        other / cfg["inputs"]["radiation"],
        other / "backend/app/mslp_radiation.py",
        other / "backend/app/mslp_surface_regression.py",
        other / "backend/app/mslp_eof.py",
        other / "backend/diagnostics/mslp_radiation/reports/metadata.json",
        other / "backend/diagnostics/mslp_radiation/reports/radiation_report.md",
        other / "backend/diagnostics/sst_feedback/reports/sst_feedback_report.md",
    ]
    with xr.open_dataset(external[0]) as d:
        months = d.valid_time.values.astype("datetime64[M]")
        np.testing.assert_array_equal(
            months, np.datetime64("1979-01", "M") + np.arange(574)
        )
        fields = {
            name: {
                "variable": cfg["forcing"][name],
                "attributes": dict(d[cfg["forcing"][name]].attrs),
                "factor": reg.rate_factor(d[cfg["forcing"][name]], name, d.attrs),
            }
            for name in RADIATION[:2]
        }
        assert all(v["factor"] == 1 for v in fields.values())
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
    out.mkdir()
    save(out / "preservation_before.json", before)
    save(out / "external_inputs.json", {str(p): checksum(p) for p in external})
    save(
        out / "preflight.json",
        {
            "base_commit": subprocess.check_output(
                ["git", "rev-parse", "HEAD"], cwd=root, text=True
            ).strip(),
            "prior_verification": ast.literal_eval(prior_log.read_text()),
            "gate": cfg["gate"],
            "runtime_estimate_seconds": {
                "offline": [240, 900],
                "conditional_integration_and_bounded_checks": [1800, 3600],
            },
            "peak_memory_estimate_bytes": 3000000000,
            "offline_output_budget_bytes": cfg["output"]["offline_budget_bytes"],
            "conditional_total_output_budget_bytes": cfg["output"][
                "conditional_total_budget_bytes"
            ],
            "free_bytes": shutil.disk_usage(root).free,
            "source": {
                "path": str(external[0]),
                "first_month": str(months[0]),
                "last_month": str(months[-1]),
                "samples": len(months),
                "fields": fields,
                "sign": "downward positive; existing validated ERA5 mean rates, no accumulation conversion",
                "support": "Original V02-R native active cells, requiring complete finite samples; no new masking",
            },
            "sibling_head": subprocess.check_output(
                ["git", "rev-parse", "HEAD"], cwd=other, text=True
            ).strip(),
            "sibling_status": subprocess.check_output(
                ["git", "status", "--short"], cwd=other, text=True
            ),
            "sibling_ignore_sha256": checksum(other / ".gitignore"),
        },
    )
    assert (
        shutil.disk_usage(root).free
        > cfg["output"]["conditional_total_budget_bytes"] * 2
    )
    snapshot(root, out / "execution_sources", SOURCES)
    return {
        "prepared": True,
        "preserved_records": len(before),
        "coverage_compatible": True,
    }


def record_metrics(
    acc, trial, name, truth, prediction, months, ids, area, depth, groups
):
    samples = [("all", np.ones(len(truth), bool))] + [
        (s, seasons(months) == i) for i, s in enumerate(["DJF", "MAM", "JJA", "SON"])
    ]
    for season, use_time in samples:
        metrics = local_statistics(truth[use_time], prediction[use_time])
        for unit, factor in [("flux", 1.0), ("tendency", SCALE / depth[ids])]:
            for region, mask in groups.items():
                accumulate(
                    acc,
                    [trial, name, unit, region, season],
                    metrics,
                    area[ids],
                    mask[ids],
                    factor,
                )


def process(root):
    started = perf_counter()
    cfg, acfg = config(root), annual_config(root)
    out = root / DESTINATION
    if (out / "coefficients").exists():
        raise FileExistsError("Preserve partial or completed coefficient evidence")
    folder = out / "coefficients"
    folder.mkdir()
    _, reg = upstream(Path(cfg["inputs"]["globetest"]))
    with xr.open_dataset(
        root
        / "runs/scientific_analysis/o02_statistical_evaluation/common_grid_model.nc"
    ) as d:
        cells, obsarea, obslat, obslon, obsdepth = [
            d[k].values
            for k in ["cell", "active_overlap_area", "latitude", "longitude", "H_m"]
        ]
    weight = load_npz(
        root
        / "runs/scientific_analysis/o01_argo_fixed_layer_observations/model_volume_weights.npz"
    )[cells].tocsr()
    weight = weight.multiply(1 / np.asarray(weight.sum(axis=1))).tocsr()
    common = np.zeros((2, 4, 60, len(cells)))
    acc, conditions, checks, covacc = {}, {}, {}, {}
    counts = None
    for h, offset in [("north", 0), ("south", 101520)]:
        with ExitStack() as stack:

            def opened(path):
                return stack.enter_context(xr.open_dataset(path, cache=False))

            basis = opened(root / acfg["inputs"][f"{h}_basis"])
            months = basis.time.values.astype("datetime64[M]")
            pcs = basis.standardized_pc.values
            fold_path = root / (
                "runs/scientific_analysis/v03b_expanded_seasonal_forcing/verified_offline/north_fold_predictors.nc"
                if h == "north"
                else "runs/scientific_analysis/v03b_expanded_seasonal_forcing/verified_analysis/south_fold_predictors.nc"
            )
            fold = opened(fold_path)
            np.testing.assert_array_equal(
                fold.time.values.astype("datetime64[M]"), months
            )
            labels = fold.test_fold.values
            trials = [("full", pcs, np.arange(574), np.arange(574))] + [
                (
                    str(i),
                    fold.projected_pc.values[i],
                    np.flatnonzero(labels != i),
                    np.flatnonzero(labels == i),
                )
                for i in range(5)
            ]
            counts = [len(t[3]) for t in trials[1:]]
            assert counts == [120, 120, 120, 108, 106]
            designs = {
                n: InterceptFreeDesign(pc, months, train, 24, False)
                for n, pc, train, test in trials
            }
            conditions[h] = {n: d.diagnostics for n, d in designs.items()}
            raw = opened(Path(cfg["inputs"]["globetest"]) / cfg["inputs"]["surface"])
            rad = opened(Path(cfg["inputs"]["globetest"]) / cfg["inputs"]["radiation"])
            for d in [raw, rad]:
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
            with np.load(root / acfg["inputs"]["preview_cache"] / f"{h}.npz") as cache:
                mapping = cache["native_mapping"]
            active, area = native.active.values.astype(bool), native.area.values
            shape = geo.area.shape
            ca, depth = geo.area.values.ravel(), geo.H.values.ravel()
            groups = {
                k: v.ravel()
                for k, v in domains(geo.latitude.values, geo.longitude.values).items()
            }
            groups |= {
                "H_lt50": depth < 50,
                "H_50_150": (depth >= 50) & (depth < 150),
                "H_ge150": depth >= 150,
            }
            wet = np.isfinite(ek.background_temperature.values)
            one, zero = np.ones(active.shape), np.zeros(active.shape)

            def heating(x, y):
                return transport_heating(
                    *ekman_pumping(
                        x, y, native.latitude.values, native.longitude.values, ocean=wet
                    )[:2],
                    ek.gradient_east.values,
                    ek.gradient_north.values,
                )

            tx, ty = heating(one, zero), heating(zero, one)
            supported = active & np.isfinite(tx) & np.isfinite(ty)
            coarse = {n: np.full((24, np.prod(shape)), np.nan) for n in RADIATION}
            flatids = np.flatnonzero(active)
            npath = folder / f"{h}_native.nc"
            nc = stack.enter_context(netCDF4.Dataset(npath, "w"))
            nc.createDimension("mode", 24)
            nc.createDimension("cell", len(flatids))
            nc.createVariable("native_flat_index", "i4", ("cell",))[:] = flatids
            writers = {
                n: nc.createVariable(
                    n,
                    "f8",
                    ("mode", "cell"),
                    zlib=True,
                    complevel=4,
                    chunksizes=(1, min(8192, len(flatids))),
                )
                for n in RADIATION
            }
            for v in writers.values():
                v.units = "W m-2 per dimensionless PC"
            nc.setncatts(
                {
                    "basis_reference": acfg["inputs"][f"{h}_basis"],
                    "geometry_reference": f"data/processed/cnes_cls22_candidate/supplied_{h}_native.nc",
                    "intercept": "none fitted; direct uncentred annual QR",
                    "climatology": "1979-01 through2026-10 calendar-month means",
                }
            )
            errors = {
                "native_component_sum": 0.0,
                "aggregation_fit_commutation": 0.0,
                "unchanged_annual24_base": 0.0,
                "runtime_contraction": 0.0,
            }
            old = opened(
                root / cfg["inputs"]["reference"] / "coefficients" / f"{h}_runtime.nc"
            )
            for y0 in range(0, shape[0], cfg["forcing"]["coarse_latitude_chunk"]):
                rows = np.flatnonzero(
                    np.isin(
                        mapping[:, 0] // shape[1],
                        np.arange(
                            y0,
                            min(y0 + cfg["forcing"]["coarse_latitude_chunk"], shape[0]),
                        ),
                    )
                )
                ys = slice(rows[0], rows[-1] + 1)
                for x0 in range(0, 1440, cfg["forcing"]["native_longitude_chunk"]):
                    xs = slice(x0, x0 + cfg["forcing"]["native_longitude_chunk"])
                    aa = active[ys, xs]
                    ids = np.unique(mapping[ys, xs][aa])
                    if not len(ids):
                        continue
                    op = block_operator(mapping[ys, xs], area[ys, xs], aa, ids)
                    select = {
                        "latitude": native.latitude.isel(latitude=ys),
                        "longitude": native.longitude.isel(longitude=xs),
                    }
                    rv = {
                        n: rad[cfg["forcing"][n]].sel(**select).values.astype(float)
                        * reg.rate_factor(rad[cfg["forcing"][n]], n, rad.attrs)
                        for n in RADIATION[:2]
                    }
                    rv["radiation"] = rv["shortwave"] + rv["longwave"]
                    nb = {
                        n: designs["full"].fit(
                            anomalies(v[:, aa], months, np.arange(574))[0]
                        )[0]
                        for n, v in rv.items()
                    }
                    errors["native_component_sum"] = max(
                        errors["native_component_sum"],
                        float(
                            abs(
                                nb["radiation"] - nb["shortwave"] - nb["longwave"]
                            ).max()
                        ),
                    )
                    ni = (
                        np.arange(ys.start, ys.stop)[:, None] * 1440
                        + np.arange(xs.start, xs.stop)[None, :]
                    )[aa]
                    position = np.searchsorted(flatids, ni)
                    np.testing.assert_array_equal(flatids[position], ni)
                    for n, b in nb.items():
                        writers[n][:, position] = b
                        tile = np.zeros((24, *aa.shape))
                        tile[:, aa] = b
                        coarse[n][:, ids] = apply(op, tile, aa)
                    values = {n: apply(op, v, aa) for n, v in rv.items()}
                    source = {
                        n: raw[var].sel(**select).values.astype(float)
                        * reg.rate_factor(raw[var], n, raw.attrs)
                        for n, var in [
                            ("latent", "avg_slhtf"),
                            ("sensible", "avg_ishf"),
                            ("eastward_stress", "avg_iews"),
                            ("northward_stress", "avg_inss"),
                        ]
                    }
                    values["turbulent"] = apply(
                        op, source["latent"] + source["sensible"], aa
                    )
                    values["ekman"] = apply(
                        op,
                        np.where(
                            supported[ys, xs],
                            source["eastward_stress"] * tx[ys, xs]
                            + source["northward_stress"] * ty[ys, xs],
                            0.0,
                        ),
                        aa,
                    )
                    w = weight[:, ids + offset]
                    for trial, pc, train, test in trials:
                        target = {
                            n: anomalies(v, months, train)[0] for n, v in values.items()
                        }
                        beta = {n: designs[trial].fit(v) for n, v in target.items()}
                        pred = {n: designs[trial].predict(b) for n, b in beta.items()}
                        target["combined"] = (
                            target["turbulent"] + target["ekman"] + target["radiation"]
                        )
                        pred["combined"] = (
                            pred["turbulent"] + pred["ekman"] + pred["radiation"]
                        )
                        target["radiation_omitted"] = target["combined"]
                        pred["radiation_omitted"] = pred["turbulent"] + pred["ekman"]
                        if trial == "full":
                            for kind, fields in [
                                ("target", target),
                                ("reconstructed", pred),
                            ]:
                                x = np.stack([fields[n][1:61] for n in COMPONENTS])
                                for unit, factor in [
                                    ("flux", 1.0),
                                    ("tendency", SCALE / depth[ids]),
                                ]:
                                    for region, mask in groups.items():
                                        use = mask[ids]
                                        a = ca[ids][use]
                                        if not len(a):
                                            continue
                                        key = f"{kind} / {unit} / {region}"
                                        row = covacc.setdefault(
                                            key, {"area": 0.0, "sum": np.zeros((4, 4))}
                                        )
                                        row["area"] += float(a.sum())
                                        row["sum"] += (
                                            component_covariance(
                                                (x * factor)[..., use], a
                                            )
                                            * a.sum()
                                        )
                            for n in RADIATION:
                                errors["aggregation_fit_commutation"] = max(
                                    errors["aggregation_fit_commutation"],
                                    float(abs(beta[n][0] - coarse[n][:, ids]).max()),
                                )
                            for n in ["turbulent", "ekman"]:
                                errors["unchanged_annual24_base"] = max(
                                    errors["unchanged_annual24_base"],
                                    float(
                                        abs(
                                            beta[n][0]
                                            - old[n].values.reshape(24, -1)[:, ids]
                                        ).max()
                                    ),
                                )
                            for j, n in enumerate(COMPONENTS):
                                common[0, j] += (
                                    w @ (target[n][1:61] * (SCALE / depth[ids])).T
                                ).T
                                common[1, j] += (
                                    w @ (pred[n][1:61] * (SCALE / depth[ids])).T
                                ).T
                        for n in target:
                            record_metrics(
                                acc,
                                trial,
                                n,
                                target[n][test],
                                pred[n][test],
                                months[test],
                                ids,
                                ca,
                                depth,
                                groups,
                            )
                        if trial == "full":
                            for n in target:
                                record_metrics(
                                    acc,
                                    "V02R_months",
                                    n,
                                    target[n][1:61],
                                    pred[n][1:61],
                                    months[1:61],
                                    ids,
                                    ca,
                                    depth,
                                    groups,
                                )
                    print(h, "tile", y0, x0, "complete", flush=True)
            ds = xr.Dataset(
                {
                    n: (("mode", "latitude", "longitude"), b.reshape(24, *shape))
                    for n, b in coarse.items()
                },
                coords={
                    "mode": np.arange(1, 25),
                    "latitude": geo.latitude,
                    "longitude": geo.longitude,
                },
                attrs={
                    "units": "W m-2 per dimensionless PC",
                    "native_reference": str(npath.relative_to(root)),
                    "fixed_H_and_polar_reduction": "unchanged original integrator; not absorbed into heat coefficients",
                },
            )
            write_dataset(ds, folder / f"{h}_runtime.nc")
            coarse_active = geo.active.values.astype(bool)
            for n, b in coarse.items():
                field = reconstruct_month(np.zeros(24), b.reshape(24, *shape))
                np.testing.assert_array_equal(
                    field[coarse_active], np.zeros(coarse_active.sum())
                )
                for i in [1, 13, 60]:
                    f = reconstruct_month(pcs[i], b.reshape(24, *shape))
                    direct = (pcs[i] @ b).reshape(shape)
                    errors["runtime_contraction"] = max(
                        errors["runtime_contraction"],
                        float(abs(f - direct)[coarse_active].max()),
                    )
                    tendency = shared_polar_tendency(
                        f * SCALE / geo.H.values,
                        geo.area.values,
                        geo.H.values,
                        geo.latitude.values,
                    )
                    np.testing.assert_allclose(
                        np.nansum(tendency * geo.H.values * geo.area.values),
                        np.nansum(f * SCALE * geo.area.values),
                        rtol=2e-12,
                        atol=1e-5,
                    )
            assert max(errors.values()) < 1e-10, errors
            checks[h] = errors | {
                "zero_PC_exactly_zero": True,
                "shared_polar_heat_preserved": True,
            }
    metrics = summarize(acc)
    save(out / "regression_metrics.json", metrics)
    save(out / "predictor_conditioning.json", conditions)
    save(out / "reconstruction_verification.json", checks)
    save(
        out / "native_component_covariance.json",
        {
            "components": COMPONENTS,
            "sample": "February1979–January1984",
            "units": {"flux": "W2/m4", "tendency": "K2/day2"},
            "matrices": {k: v["sum"] / v["area"] for k, v in covacc.items()},
        },
    )
    common_statistics(root, out, common, obsarea, obslat, obslon, obsdepth)
    gate = integration_gate(metrics, counts, True)
    save(out / "offline_gate.json", gate)
    save(
        out / "offline_complete.json",
        {
            "complete": True,
            "seconds": perf_counter() - started,
            "peak_RSS_bytes": resource.getrusage(resource.RUSAGE_SELF).ru_maxrss,
            "apparent_bytes": sum(
                p.stat().st_size for p in out.rglob("*") if p.is_file()
            ),
            "integration_started": False,
        },
    )
    return gate


def common_statistics(root, out, common, area, lat, lon, depth):
    result, covariance = {}, {}
    groups = domains(np.arange(-64.5, 80), np.arange(-179.5, 180))
    with xr.open_dataset(
        root
        / "runs/scientific_analysis/o02_statistical_evaluation/common_grid_model.nc"
    ) as d:
        cells = d.cell.values
    region = {n: a.ravel()[cells] for n, a in groups.items()}
    region |= {
        "H_lt50": depth < 50,
        "H_50_150": (depth >= 50) & (depth < 150),
        "H_ge150": depth >= 150,
    }
    series = {}
    for ki, kind in enumerate(["target", "reconstructed"]):
        fields = {n: common[ki, j] for j, n in enumerate(COMPONENTS)}
        fields["radiation"] = fields["shortwave"] + fields["longwave"]
        fields["radiation_omitted"] = fields["turbulent"] + fields["ekman"]
        fields["combined"] = fields["radiation_omitted"] + fields["radiation"]
        for name, x in fields.items():
            for r, use in region.items():
                if not use.any():
                    result[f"{kind} / {name} / {r}"] = {"cells": 0}
                    continue
                y, a = x[:, use], area[use]
                w = a / a.sum()
                lag = stat.acf(y, maximum_lag=1)[0][0]
                finite = np.isfinite(lag)
                record = {
                    "area_mean_local_variance_K2_day2": float(w @ np.var(y, axis=0)),
                    "mean_local_lag1": float(
                        np.average(lag[finite], weights=a[finite])
                    ),
                    "regional_lag1": float(stat.acf(y @ w, maximum_lag=1)[0][0, 0]),
                    "regional_variance_K2_day2": float(np.var(y @ w)),
                }
                if r in ["Global", *BASINS]:
                    e = stat.eof(y, a)
                    record["EOF5_fraction"] = float(e["fractions"][:5].sum())
                    if r in BASINS:
                        with np.load(
                            root
                            / "runs/scientific_analysis/o02_statistical_evaluation"
                            / f"pairs_{r.replace(' ', '_')}.npz"
                        ) as p:
                            record["coherence"] = stat.coherence(
                                x,
                                area,
                                p["pairs"],
                                p["distance_km"],
                                p["direction"],
                                p["bin_edges_km"],
                            )["all"]
                result[f"{kind} / {name} / {r}"] = record
                series[f"{kind}_{name}_{r.replace(' ', '_')}"] = ("month", y @ w)
        centred = common[ki] - common[ki].mean(axis=1, keepdims=True)
        matrix = np.einsum("itc,jtc,c->ij", centred, centred, area / area.sum()) / 60
        np.testing.assert_allclose(
            matrix.sum(),
            np.average(np.var(fields["combined"], axis=0), weights=area),
            rtol=1e-12,
        )
        covariance[kind] = {
            "components": COMPONENTS,
            "matrix_K2_day2": matrix.tolist(),
            "combined_variance_is_sum_of_all_signed_entries": float(matrix.sum()),
        }
    save(out / "common_forcing_diagnostics.json", result)
    save(out / "signed_component_covariance.json", covariance)
    write_dataset(
        xr.Dataset(
            series,
            coords={"month": np.arange(60)},
            attrs={
                "units": "K/day; original February1979–January1984 monthly sources, not ocean temperatures"
            },
        ),
        out / "regional_forcing_series.nc",
    )
