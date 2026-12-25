"""Opt-in V03-B preparation; immutable evidence and an offline integration gate."""

import importlib
import importlib.metadata
import os
import resource
import shutil
import subprocess
import sys
import tomllib
from contextlib import ExitStack
from pathlib import Path
from time import perf_counter

import numpy as np
import xarray as xr
from scipy.signal import periodogram
from scipy.sparse import load_npz
from scipy.stats import kurtosis, skew

from ssta_model.analysis import variability
from ssta_model.analysis.circulation import ekman_pumping
from ssta_model.analysis.expanded_forcing import (
    InterceptFreeDesign,
    anomalies,
    fold_basis,
    seasons,
)
from ssta_model.analysis.forcing_characterization import apply, block_operator, moments
from ssta_model.analysis.modern_circulation import domains
from ssta_model.argo_observations import write_dataset
from ssta_model.atmospheric_forcing_characterization import read, save
from ssta_model.atmospheric_forcing_characterization import verify as verify_v03a
from ssta_model.data.original_sources import scientific_source
from ssta_model.data.prepare import checksum
from ssta_model.forcing import era5_source_kernels
from ssta_model.historical_transport import verify_records
from ssta_model.physics.ekman_mean_gradient import transport_heating

CONFIG = "configs/v03b_expanded_seasonal_forcing.toml"
DESTINATION = (
    "runs/scientific_analysis/v03b_expanded_seasonal_forcing/verified_analysis"
)
SOURCES = [
    CONFIG,
    "src/ssta_model/expanded_seasonal_forcing.py",
    "src/ssta_model/analysis/expanded_forcing.py",
    "tests/test_expanded_forcing.py",
    "experiments/prepare_v03b_forcing.py",
]
LABELS = ["12_annual", "12_seasonal", "24_annual", "24_seasonal"]
FIELDS = [
    "latent",
    "sensible",
    "turbulent",
    "eastward_stress",
    "northward_stress",
    "ekman",
    "combined",
]
SCALE = 86400 / (1025 * 3990)


def upstream(other):
    """Reuse original generators read-only; no sibling setup or configuration writes."""
    sys.path.insert(0, str(other / "backend"))
    return importlib.import_module("app.mslp_eof"), importlib.import_module(
        "app.mslp_surface_regression"
    )


def snapshot(root, out, names):
    if out.exists():
        raise FileExistsError(out)
    for name in names:
        target = out / name
        target.parent.mkdir(parents=True, exist_ok=True)
        shutil.copyfile(root / name, target)
    save(out / "manifest.json", {p: checksum(root / p) for p in names})


def prepare(root):
    """Verify inputs and estimate costs before reading scientific arrays."""
    out = root / DESTINATION
    if out.exists():
        raise FileExistsError(
            "Existing V03-B evidence is immutable; inspect it before any continuation"
        )
    cfg = tomllib.loads((root / CONFIG).read_text())
    other = Path(cfg["inputs"]["globetest"])
    result = verify_v03a(root)
    old = root / cfg["inputs"]["v03a"]
    records = read(old / "preservation_before.json")
    records.update(read(old / "integrity.json"))
    for p in old.parent.rglob("*"):
        if p.is_file() and p.name != ".DS_Store":
            records[str(p.relative_to(root))] = checksum(p)
    for p in out.parent.rglob("*"):
        if p.is_file() and p.name != ".DS_Store":
            records[str(p.relative_to(root))] = checksum(p)
    external = [other / cfg["inputs"][k] for k in ["pressure", "surface"]]
    external += list((other / cfg["inputs"]["original_eofs"]).rglob("*.nc"))
    external += [
        other / "backend/app" / f"{m}.py"
        for m in ["mslp_eof", "mslp_surface_regression"]
    ]
    sibling = {
        "head": subprocess.check_output(
            ["git", "rev-parse", "HEAD"], cwd=other, text=True
        ).strip(),
        "status": subprocess.check_output(
            ["git", "status", "--short"], cwd=other, text=True
        ),
        "ignore_sha256": checksum(other / ".gitignore"),
    }
    free = os.statvfs(root).f_bavail * os.statvfs(root).f_frsize
    assert (
        free
        > cfg["analysis"]["conditional_full_record_and_integration_budget_bytes"] * 2
    )
    out.mkdir(parents=True)
    save(out / "preservation_before.json", records)
    save(out / "input_provenance.json", {str(p): checksum(p) for p in external})
    save(
        out / "preflight.json",
        {
            "base_commit": subprocess.check_output(
                ["git", "rev-parse", "HEAD"], cwd=root, text=True
            ).strip(),
            "prior_verification": result,
            "sibling": sibling,
            "available_bytes": free,
            "offline_output_budget_bytes": cfg["analysis"][
                "offline_output_budget_bytes"
            ],
            "conditional_total_output_budget_bytes": cfg["analysis"][
                "conditional_full_record_and_integration_budget_bytes"
            ],
            "peak_memory_estimate_bytes": 3500000000,
            "runtime_estimate": "Offline 5–15 minutes; conditional main+control about 25 minutes plus bounded checkpoints, based on V02-R measured 1167 s loops and V03-A 182 s. Estimates, not measurements.",
            "storage_policy": "Stream spatial tiles; retain 24 full EOFs per hemisphere and compact diagnostics; no raw copies, monthly forcing cubes, spatial covariance or fold-grid products.",
            "gate_declared_before_processing": cfg["analysis"]["gate"],
            "versions": {
                k: importlib.metadata.version(k)
                for k in ["numpy", "scipy", "xarray", "h5netcdf"]
            },
        },
    )
    snapshot(root, out / "execution_sources", SOURCES)
    return cfg


def pressure_basis(root, cfg, out, eof_module, h):
    """Original two-pass spatially streamed Gram algorithm, extended to fold projection."""
    started = perf_counter()
    previous = (
        root
        / "runs/scientific_analysis/v03b_expanded_seasonal_forcing/verified_offline"
    )
    if (previous / f"{h}_eof_verification.json").exists():
        with xr.open_dataset(previous / f"{h}_24_eofs.nc") as ds:
            months, full = (
                ds.time.values.astype("datetime64[M]"),
                ds.standardized_pc.values,
            )
        with xr.open_dataset(previous / f"{h}_fold_predictors.nc") as ds:
            folds = ds.projected_pc.values
            tests = [np.flatnonzero(ds.test_fold.values == i) for i in range(5)]
        save(
            out / f"{h}_reused_pressure_basis.json",
            {
                "source": str(previous),
                "source_sha256": {
                    str(p.relative_to(root)): checksum(p)
                    for p in [
                        previous / f"{h}_{name}"
                        for name in [
                            "24_eofs.nc",
                            "fold_predictors.nc",
                            "eof_verification.json",
                        ]
                    ]
                },
                "reason": "Reuse completed verified EOF calculation from interrupted regional-reporting pass; no EOF recomputation.",
            },
        )
        print(h, "reusing completed EOF basis", flush=True)
        return months, full, folds, tests
    with xr.open_dataset(
        scientific_source(root, cfg["inputs"]["pressure"]), cache=False
    ) as raw:
        field = raw.msl.rename(valid_time="time").sel(
            time=slice("1979-01-01", "2026-10-31")
        )
        field = eof_module.select_domain(field, h).sortby("longitude")
        eof_module.validate_months(field.time)
        eof_module.validate_grid(field, 0.25)
        months = field.time.values.astype("datetime64[M]")
        assert len(months) == 574 and str(months[-1]) == "2026-10"
        weights = eof_module.latitude_weights(field.latitude.values)
        nt, ny, nx = (field.sizes[d] for d in ["time", "latitude", "longitude"])
        gram = np.zeros((nt, nt))
        slabs = [
            slice(i, min(i + cfg["analysis"]["pressure_latitude_chunk"], ny))
            for i in range(0, ny, cfg["analysis"]["pressure_latitude_chunk"])
        ]
        for section in slabs:
            block = eof_module.pressure_hpa(field.isel(latitude=section)).values
            a, _ = eof_module.monthly_anomalies(block, field.time.dt.month.values)
            x = (a * weights[section][None, :, None]).reshape(nt, -1)
            gram += x @ x.T
        full, eigen = fold_basis(gram, months, np.arange(nt))
        folds, fold_eigen = [], []
        years = field.time.dt.year.values
        edges = cfg["analysis"]["fold_year_edges"]
        tests = [
            np.flatnonzero((years >= lo) & (years < hi))
            for lo, hi in zip(edges[:-1], edges[1:])
        ]
        np.testing.assert_array_equal(np.sort(np.concatenate(tests)), np.arange(nt))
        for ids in tests:
            train = np.setdiff1d(np.arange(nt), ids)
            pc, e = fold_basis(gram, months, train)
            folds.append(pc)
            fold_eigen.append(e)
        patterns = np.empty((24, ny, nx))
        climate = np.empty((12, ny, nx))
        reconstruction_ss = target_ss = 0.0
        projection_error = 0.0
        for section in slabs:
            block = eof_module.pressure_hpa(field.isel(latitude=section)).values
            a, climate[:, section] = eof_module.monthly_anomalies(
                block, field.time.dt.month.values
            )
            flat = (a * weights[section][None, :, None]).reshape(nt, -1)
            v = (full.T @ flat / (nt - 1)) / np.sqrt(eigen[:, None])
            patterns[:, section] = v.reshape(24, -1, nx)
            reconstructed = full @ (v * np.sqrt(eigen[:, None]))
            reconstruction_ss += float(np.sum((flat - reconstructed) ** 2))
            target_ss += float(np.sum(flat**2))
            projection_error = max(
                projection_error, float(abs(full.T @ (flat - reconstructed)).max())
            )
        # Match the original deterministic largest-loading sign convention.
        signs = np.array([np.sign(p.flat[np.argmax(abs(p))]) or 1 for p in patterns])
        patterns *= signs[:, None, None]
        full *= signs
        orth = patterns.reshape(24, -1) @ patterns.reshape(24, -1).T
        np.testing.assert_allclose(orth, np.eye(24), atol=2e-10)
        total = float(np.trace(gram) / (nt - 1))
        np.testing.assert_allclose(
            reconstruction_ss / target_ss, 1 - eigen.sum() / total, atol=1e-11
        )
        hemisphere = "northern_hemisphere" if h == "north" else "southern_hemisphere"
        original_path = scientific_source(
            root, f"{cfg['inputs']['original_eofs']}/{hemisphere}/1979_2026/eof.nc"
        )
        with xr.open_dataset(original_path) as old:
            oldpc = old.standardized_pc.values
            cross = oldpc.T @ full[:, :12] / (nt - 1)
            singular = np.linalg.svd(cross, compute_uv=False)
            eigen_error = float(
                np.max(abs(eigen[:12] - old.eigenvalue.values) / old.eigenvalue.values)
            )
            np.testing.assert_allclose(singular, 1, atol=2e-9)
            np.testing.assert_allclose(abs(np.diag(cross)), 1, atol=2e-9)
            np.testing.assert_allclose(eigen[:12], old.eigenvalue.values, rtol=2e-9)
        ds = xr.Dataset(
            {
                "weighted_eof": (
                    ("mode", "latitude", "longitude"),
                    patterns,
                    {"units": "1"},
                ),
                "monthly_climatology": (
                    ("month", "latitude", "longitude"),
                    climate,
                    {"units": "hPa"},
                ),
                "standardized_pc": (("time", "mode"), full, {"units": "1", "ddof": 1}),
                "eigenvalue": ("mode", eigen, {"units": "hPa2"}),
                "explained_variance_fraction": ("mode", eigen / total),
            },
            coords={
                "time": field.time,
                "latitude": field.latitude,
                "longitude": field.longitude,
                "mode": np.arange(1, 25),
                "month": np.arange(1, 13),
            },
            attrs={
                "hemisphere": h,
                "weighting": "sqrt(cos(latitude)); exact poles zero",
                "total_weighted_variance_hpa2": total,
                "intercept": "not applicable; monthly climatology removed; no detrending",
            },
        )
        write_dataset(ds, out / f"{h}_24_eofs.nc")
        fold_id = np.empty(nt, int)
        for i, ids in enumerate(tests):
            fold_id[ids] = i
        write_dataset(
            xr.Dataset(
                {
                    "projected_pc": (("fold", "time", "mode"), np.array(folds)),
                    "eigenvalue": (("fold", "mode"), fold_eigen),
                    "test_fold": ("time", fold_id),
                },
                coords={
                    "time": field.time,
                    "mode": np.arange(1, 25),
                    "fold": np.arange(5),
                },
                attrs={
                    "preprocessing": "Each fold uses only its training monthly climate, weighted EOFs and sample-SD PC scaling; held-out predictors projected without recentering."
                },
            ),
            out / f"{h}_fold_predictors.nc",
        )
    record = {
        "seconds": perf_counter() - started,
        "weighted_variance_12_fraction": float(eigen[:12].sum() / total),
        "weighted_variance_24_fraction": float(eigen.sum() / total),
        "orthogonality_max_error": float(abs(orth - np.eye(24)).max()),
        "truncated_reconstruction_residual_fraction": reconstruction_ss / target_ss,
        "projection_orthogonality_max_absolute": projection_error,
        "original_first12_pc_correlation": cross,
        "original_first12_subspace_cosines": singular,
        "original_eigenvalue_max_relative_error": eigen_error,
    }
    save(out / f"{h}_eof_verification.json", record)
    print(h, "EOFs complete", record["seconds"], flush=True)
    return months, full, folds, tests


def local_statistics(target, prediction):
    m = moments(target, prediction)
    m["mean_square_error"] = np.mean((target - prediction) ** 2, axis=0)
    m["zero_prediction_mean_square"] = np.mean(target**2, axis=0)
    m["absolute_bias"] = abs(np.mean(target - prediction, axis=0))
    return m


def accumulate(acc, key, stats, area, use, factor):
    """Reuse local statistics across masks; applying Q/H commutes with centering."""
    if not np.any(use):
        return
    a = area[use]
    row = acc.setdefault(" / ".join(map(str, key)), {"area_m2": 0.0, "moments": {}})
    row["area_m2"] += float(a.sum())
    for name, v in stats.items():
        power = (
            0
            if name == "correlation"
            else 1
            if name.endswith("_mean") or name == "absolute_bias"
            else 2
        )
        scaled = v * factor**power
        values = scaled[use] if np.ndim(scaled) else np.full(len(a), scaled)
        good = np.isfinite(values)
        sums = row["moments"].setdefault(name, [0.0, 0.0])
        sums[0] += float(a[good] @ values[good])
        sums[1] += float(a[good].sum())


def summarize(acc):
    result = {}
    for key, row in acc.items():
        r = {k: x[0] / x[1] if x[1] else None for k, x in row["moments"].items()}
        r["area_m2"] = row["area_m2"]
        r["retained_variance_ratio"] = (
            r["reconstructed_variance"] / r["target_variance"]
        )
        r["skill_vs_zero"] = (
            1 - r["mean_square_error"] / r["zero_prediction_mean_square"]
        )
        result[key] = r
    return result


def process(root):
    started = perf_counter()
    cfg = prepare(root)
    out = root / DESTINATION
    eof_module = regression_module = era5_source_kernels
    acc, conditions, checks = {}, {}, {}
    with xr.open_dataset(
        root
        / "runs/scientific_analysis/o02_statistical_evaluation/common_grid_model.nc"
    ) as d:
        cells, obsarea = d.cell.values, d.active_overlap_area.values
        obscoords = {k: d[k].values for k in ["latitude", "longitude"]}
    weight = load_npz(
        root
        / "runs/scientific_analysis/o01_argo_fixed_layer_observations/model_volume_weights.npz"
    )[cells].tocsr()
    weight = weight.multiply(1 / np.asarray(weight.sum(axis=1))).tocsr()
    # Each fits and target is stored only on the original compact O01 footprints in RAM.
    common = np.zeros((3, 4, 2, 574, len(cells)))
    max_linearity = max_calendar_mean = max_season_mean = 0.0
    pc_all = []
    for h, offset in [("north", 0), ("south", 101520)]:
        months, full, folds, tests = pressure_basis(root, cfg, out, eof_module, h)
        pc_all.append(full)
        trials = [("full", full, np.arange(574), np.arange(574))] + [
            (str(i), pc, np.setdiff1d(np.arange(574), test), test)
            for i, (pc, test) in enumerate(zip(folds, tests))
        ]
        designs = {}
        for trial, pc, train, _ in trials:
            for label in LABELS:
                n, mode = label.split("_")
                d = InterceptFreeDesign(pc, months, train, int(n), mode == "seasonal")
                designs[trial, label] = d
                conditions[f"{h} / {trial} / {label}"] = d.diagnostics
        inputs = cfg["inputs"]
        with ExitStack() as stack:
            raw = stack.enter_context(
                xr.open_dataset(scientific_source(root, inputs["surface"]), cache=False)
            )
            np.testing.assert_array_equal(
                raw.valid_time.values.astype("datetime64[M]"), months
            )
            native = stack.enter_context(
                xr.open_dataset(
                    root / f"data/processed/cnes_cls22_candidate/supplied_{h}_native.nc"
                )
            )
            geo = stack.enter_context(
                xr.open_dataset(
                    root
                    / f"runs/scientific_analysis/v02r_fixed_layer_baseline/{h}_geometry_initial.nc"
                )
            )
            ek = stack.enter_context(
                xr.open_dataset(root / inputs["ekman_cache"] / f"{h}_native.nc")
            )
            with np.load(root / inputs["preview_cache"] / f"{h}.npz") as d:
                mapping = d["native_mapping"]
            active, area = native.active.values.astype(bool), native.area.values
            shape = geo.area.shape
            coarse_area, depth = geo.area.values.ravel(), geo.H.values.ravel()
            dom = {
                k: v.ravel()
                for k, v in domains(geo.latitude.values, geo.longitude.values).items()
            }
            dom.update(
                {
                    "H_lt50": depth < 50,
                    "H_50_150": (depth >= 50) & (depth < 150),
                    "H_ge150": depth >= 150,
                }
            )
            lat, lon = native.latitude.values, native.longitude.values
            wet = np.isfinite(ek.background_temperature.values)
            one, zero = np.ones(active.shape), np.zeros(active.shape)
            tx = transport_heating(
                *ekman_pumping(one, zero, lat, lon, ocean=wet)[:2],
                ek.gradient_east.values,
                ek.gradient_north.values,
            )
            ty = transport_heating(
                *ekman_pumping(zero, one, lat, lon, ocean=wet)[:2],
                ek.gradient_east.values,
                ek.gradient_north.values,
            )
            supported = active & np.isfinite(tx) & np.isfinite(ty)
            factors = {
                kind: regression_module.rate_factor(raw[var], kind, raw.attrs)
                for kind, var in [
                    ("latent", "avg_slhtf"),
                    ("sensible", "avg_ishf"),
                    ("eastward_stress", "avg_iews"),
                    ("northward_stress", "avg_inss"),
                ]
            }
            maps = np.full((4, 3, np.prod(shape)), np.nan)
            for y0 in range(0, shape[0], cfg["analysis"]["coarse_latitude_chunk"]):
                rows = np.flatnonzero(
                    np.isin(
                        mapping[:, 0] // shape[1],
                        np.arange(
                            y0,
                            min(
                                y0 + cfg["analysis"]["coarse_latitude_chunk"], shape[0]
                            ),
                        ),
                    )
                )
                ys = slice(rows[0], rows[-1] + 1)
                for x0 in range(0, 1440, cfg["analysis"]["native_longitude_chunk"]):
                    xs = slice(x0, x0 + cfg["analysis"]["native_longitude_chunk"])
                    aa, ar, mp = active[ys, xs], area[ys, xs], mapping[ys, xs]
                    ids = np.unique(mp[aa])
                    if not len(ids):
                        continue
                    op = block_operator(mp, ar, aa, ids)
                    select = {
                        "latitude": native.latitude.isel(latitude=ys),
                        "longitude": native.longitude.isel(longitude=xs),
                    }
                    native_values = {}
                    for kind, var in [
                        ("latent", "avg_slhtf"),
                        ("sensible", "avg_ishf"),
                        ("eastward_stress", "avg_iews"),
                        ("northward_stress", "avg_inss"),
                    ]:
                        native_values[kind] = (
                            raw[var].sel(**select).values.astype(float) * factors[kind]
                        )
                    values = {k: apply(op, v, aa) for k, v in native_values.items()}
                    values["turbulent"] = values["latent"] + values["sensible"]
                    ekv = np.where(
                        supported[ys, xs],
                        native_values["eastward_stress"] * tx[ys, xs]
                        + native_values["northward_stress"] * ty[ys, xs],
                        0.0,
                    )
                    values["ekman"] = apply(op, ekv, aa)
                    values["combined"] = values["turbulent"] + values["ekman"]
                    del native_values, ekv
                    w = weight[:, ids + offset]
                    scale = SCALE / depth[ids]
                    for trial, pc, train, test in trials:
                        target = {
                            k: anomalies(v, months, train)[0] for k, v in values.items()
                        }
                        if trial == "full":
                            for component, name in enumerate(["turbulent", "ekman"]):
                                common[0, 0, component] += (
                                    w @ (target[name] * scale).T
                                ).T
                            max_calendar_mean = max(
                                max_calendar_mean,
                                max(
                                    float(
                                        abs(
                                            target[k][
                                                months.astype(int) % 12 == m
                                            ].mean(0)
                                        ).max()
                                    )
                                    for k in FIELDS
                                    for m in range(12)
                                ),
                            )
                        for li, label in enumerate(LABELS):
                            d = designs[trial, label]
                            beta = {k: d.fit(v) for k, v in target.items()}
                            max_linearity = max(
                                max_linearity,
                                float(
                                    abs(
                                        beta["turbulent"]
                                        - beta["latent"]
                                        - beta["sensible"]
                                    ).max()
                                ),
                                float(
                                    abs(
                                        beta["combined"]
                                        - beta["turbulent"]
                                        - beta["ekman"]
                                    ).max()
                                ),
                            )
                            pred = {k: d.predict(v) for k, v in beta.items()}
                            for component, name in enumerate(["turbulent", "ekman"]):
                                if trial == "full":
                                    common[1, li, component] += (
                                        w @ (pred[name] * scale).T
                                    ).T
                                else:
                                    common[2, li, component, test] += (
                                        w @ (pred[name][test] * scale).T
                                    ).T
                            if trial == "full":
                                max_season_mean = max(
                                    max_season_mean,
                                    max(
                                        float(
                                            abs(
                                                pred["turbulent"][
                                                    seasons(months) == m
                                                ].mean(0)
                                            ).max()
                                        )
                                        for m in range(4)
                                    ),
                                )
                            for sample, ii in (
                                [("training", train), ("test", test)]
                                if trial != "full"
                                else [
                                    ("in_sample", test),
                                    ("V02R_months", np.arange(1, 61)),
                                ]
                            ):
                                for field in FIELDS:
                                    q, p = target[field][ii], pred[field][ii]
                                    stats = local_statistics(q, p)
                                    seasonal_stats = (
                                        {
                                            s: local_statistics(
                                                q[seasons(months[ii]) == s],
                                                p[seasons(months[ii]) == s],
                                            )
                                            for s in range(4)
                                        }
                                        if sample
                                        in ["test", "in_sample", "V02R_months"]
                                        else {}
                                    )
                                    for units, factor in (
                                        [("native", 1.0), ("K_day", scale)]
                                        if "stress" not in field
                                        else [("N_m2", 1.0)]
                                    ):
                                        for region, use in dom.items():
                                            accumulate(
                                                acc,
                                                (
                                                    trial,
                                                    label,
                                                    sample,
                                                    field,
                                                    units,
                                                    region,
                                                    "all",
                                                ),
                                                stats,
                                                coarse_area[ids],
                                                use[ids],
                                                factor,
                                            )
                                        for si, stat in seasonal_stats.items():
                                            accumulate(
                                                acc,
                                                (
                                                    trial,
                                                    label,
                                                    sample,
                                                    field,
                                                    units,
                                                    "Global",
                                                    ["DJF", "MAM", "JJA", "SON"][si],
                                                ),
                                                stat,
                                                coarse_area[ids],
                                                np.ones(len(ids), bool),
                                                factor,
                                            )
                                    if sample == "test" and field in [
                                        "turbulent",
                                        "ekman",
                                        "combined",
                                    ]:
                                        fi = ["turbulent", "ekman", "combined"].index(
                                            field
                                        )
                                        if np.isnan(maps[li, fi, ids]).all():
                                            maps[li, fi, ids] = 0.0
                                        maps[li, fi, ids] += (
                                            np.sum(
                                                (
                                                    (
                                                        target[field][ii]
                                                        - pred[field][ii]
                                                    )
                                                    * scale
                                                )
                                                ** 2,
                                                axis=0,
                                            )
                                            / 574
                                        )
                    print(h, "tile", y0, x0, "complete", flush=True)
            write_dataset(
                xr.Dataset(
                    {
                        "heldout_MSE_K2_day2": (
                            ("configuration", "component", "latitude", "longitude"),
                            maps.reshape(4, 3, *shape),
                        )
                    },
                    coords={
                        "configuration": LABELS,
                        "component": ["turbulent", "ekman", "combined"],
                        "latitude": geo.latitude,
                        "longitude": geo.longitude,
                    },
                ),
                out / f"{h}_heldout_error_maps.nc",
            )
    summary = summarize(acc)
    save(out / "regression_metrics.json", summary)
    save(out / "predictor_conditioning.json", conditions)
    checks.update(
        {
            "maximum_combined_component_slope_error": max_linearity,
            "maximum_full_record_calendar_anomaly_mean_native_units": max_calendar_mean,
            "maximum_full_record_predicted_turbulent_seasonal_mean_W_m2": max_season_mean,
            "intercept_fitted": False,
            "heldout_target_recentered": False,
            "aggregation_fit_commutation": "OLS is linear in target; same native active support, physical area aggregation, training climate and design. Ekman transform is linear in stress on unchanged fixed native gradient/support before area aggregation.",
            "pointwise_tendency": "Q/(rho cp H); O01 footprints exclude poles. Runtime source must additionally use unchanged shared cap thermal reduction.",
        }
    )
    save(out / "regression_verification.json", checks)
    save(
        out / "pc_characteristics.json",
        pc_diagnostics(np.concatenate(pc_all, axis=1), months),
    )
    common_diagnostics(root, out, common, months, cells, obsarea, obscoords)
    gate = integration_gate(summary, conditions)
    save(out / "offline_gate.json", gate)
    save(
        out / "runtime_storage.json",
        {
            "offline_seconds_including_preservation": perf_counter() - started,
            "peak_RSS_bytes": resource.getrusage(resource.RUSAGE_SELF).ru_maxrss,
            "apparent_output_bytes_at_end": sum(
                p.stat().st_size for p in out.rglob("*") if p.is_file()
            ),
            "integration_started": False,
        },
    )
    print(gate, flush=True)
    return gate


def pc_diagnostics(pc, months):
    x = pc - pc.mean(0)
    freq, power = periodogram(pc, fs=1, axis=0, detrend="constant", scaling="density")
    covariances = {}
    for grouping, labels in [
        ("month", months.astype(int) % 12),
        ("season", seasons(months)),
    ]:
        covariances[grouping] = {
            str(i): {
                "samples": int((labels == i).sum()),
                "mean": pc[labels == i].mean(0),
                "covariance": np.cov(pc[labels == i], rowvar=False),
            }
            for i in np.unique(labels)
        }
    lagged = {}
    for lag in range(25):
        a, b = (x, x) if lag == 0 else (x[:-lag], x[lag:])
        lagged[str(lag)] = np.corrcoef(a.T, b.T)[:48, 48:]
    return {
        "order": "North modes1–24, South modes1–24; dimensionless original sample-SD PCs",
        "mean": pc.mean(0),
        "sample_variance": pc.var(0, ddof=1),
        "quantiles_probabilities": [
            0.001,
            0.01,
            0.05,
            0.25,
            0.5,
            0.75,
            0.95,
            0.99,
            0.999,
        ],
        "quantiles": np.quantile(
            pc, [0.001, 0.01, 0.05, 0.25, 0.5, 0.75, 0.95, 0.99, 0.999], axis=0
        ),
        "skewness_bias_corrected": skew(pc, axis=0, bias=False),
        "excess_kurtosis_bias_corrected": kurtosis(pc, axis=0, bias=False),
        "calendar_covariances": covariances,
        "lagged_cross_correlation": lagged,
        "frequency_cycles_per_month": freq,
        "power_density_months": power,
        "interpretation": "Descriptive historical monthly diagnostics; coupled48-dimensional state. No independent Gaussian white-noise assumption or fitted stochastic generator.",
    }


def common_diagnostics(root, out, common, months, cells, area, coords):
    """Reuse O02 support, fixed spatial pairs, covariance EOFs and ACF estimators."""
    regions = {
        k: v.ravel()[cells]
        for k, v in domains(np.arange(-64.5, 80), np.arange(-179.5, 180)).items()
    }
    rows = {}
    for kind, ki in [("target", 0), ("in_sample", 1), ("heldout", 2)]:
        for li, label in enumerate(["target"] if ki == 0 else LABELS):
            for component in ["turbulent", "ekman", "combined"]:
                values = (
                    common[ki, li, 0] + common[ki, li, 1]
                    if component == "combined"
                    else common[ki, li, int(component == "ekman")]
                )
                for sample, ii in [
                    ("full_record", np.arange(574)),
                    ("V02R_months", np.arange(1, 61)),
                ]:
                    x = values[ii]
                    for region in [
                        "Global",
                        "North Atlantic",
                        "North Pacific",
                        "South Atlantic",
                        "Southern Indian Ocean",
                    ]:
                        use = regions[region]
                        a, y = area[use], x[:, use]
                        e = variability.eof(y, a)
                        local = variability.acf(y)[0]
                        record = {
                            "area_mean_local_variance_K2_day2": float(
                                a @ np.var(y, axis=0) / a.sum()
                            ),
                            "regional_mean_K_day": y @ (a / a.sum()),
                            "regional_acf": variability.acf(y @ (a / a.sum()))[0][:, 0],
                            "area_mean_local_acf": np.array(
                                [
                                    np.average(
                                        z[np.isfinite(z)], weights=a[np.isfinite(z)]
                                    )
                                    for z in local
                                ]
                            ),
                            "EOF_eigenvalues_K2_day2": e["eigenvalues"],
                            "EOF_fractions": e["fractions"],
                            "EOF_rank": e["rank"],
                        }
                        if region != "Global" and sample == "V02R_months":
                            with np.load(
                                root
                                / "runs/scientific_analysis/o02_statistical_evaluation"
                                / f"pairs_{region.replace(' ', '_')}.npz"
                            ) as p:
                                record["coherence"] = variability.coherence(
                                    x,
                                    area,
                                    p["pairs"],
                                    p["distance_km"],
                                    p["direction"],
                                    p["bin_edges_km"],
                                )
                        rows[
                            f"{kind} / {label} / {component} / {sample} / {region}"
                        ] = record
    # Explicit cross-source covariance, and stress-only/turbulence-only upgrade isolation.
    comparisons = {}
    for li, label in enumerate(LABELS):
        for ki, kind in [(1, "in_sample"), (2, "heldout")]:
            for sample, ii in [
                ("full_record", np.arange(574)),
                ("V02R_months", np.arange(1, 61)),
            ]:
                t, e = common[ki, li, 0][ii], common[ki, li, 1][ii]
                tc, ec = t - t.mean(0), e - e.mean(0)
                comparisons[f"{kind} / {label} / {sample}"] = {
                    "turbulent_ekman_covariance_K2_day2": float(
                        area @ np.mean(tc * ec, axis=0) / area.sum()
                    ),
                    "variance_turbulent_upgrade_only_K2_day2": float(
                        area @ np.var(t + common[ki, 0, 1][ii], axis=0) / area.sum()
                    ),
                    "variance_stress_upgrade_only_K2_day2": float(
                        area @ np.var(common[ki, 0, 0][ii] + e, axis=0) / area.sum()
                    ),
                }
    save(out / "forcing_complexity_persistence.json", rows)
    save(out / "mechanism_covariance_and_isolation.json", comparisons)
    # Retain compact local variances, never monthly forcing cubes.
    variance = np.var(common, axis=3)
    write_dataset(
        xr.Dataset(
            {
                "local_variance_K2_day2": (
                    ("evaluation", "configuration", "component", "cell"),
                    variance,
                )
            },
            coords={
                "evaluation": ["target", "in_sample", "heldout"],
                "configuration": LABELS,
                "component": ["turbulent", "ekman"],
                "cell": cells,
                "latitude": ("cell", coords["latitude"]),
                "longitude": ("cell", coords["longitude"]),
            },
            attrs={
                "unused_entries": "Target appears only in configuration12_annual; other target configuration entries are unused zero buffers."
            },
        ),
        out / "common_footprint_variance.nc",
    )


def integration_gate(metrics, conditions):
    result = {}
    for label in LABELS:
        test = [
            metrics[f"{fold} / {label} / test / turbulent / K_day / Global / all"]
            for fold in range(5)
        ]
        # Blocks differ in length; weight actual held-out sample counts.
        counts = np.array([120, 120, 120, 108, 106])
        mse = float(np.average([r["mean_square_error"] for r in test], weights=counts))
        zero = float(
            np.average([r["zero_prediction_mean_square"] for r in test], weights=counts)
        )
        result[label] = {
            "heldout_turbulent_tendency_MSE": mse,
            "heldout_skill_vs_zero": 1 - mse / zero,
            "fold_MSE": [r["mean_square_error"] for r in test],
            "fold_skill": [r["skill_vs_zero"] for r in test],
        }
    selected = result["24_seasonal"]
    passes = selected["heldout_skill_vs_zero"] > 0 and all(
        selected["heldout_turbulent_tendency_MSE"]
        <= result[k]["heldout_turbulent_tendency_MSE"]
        for k in ["12_annual", "12_seasonal"]
    )
    return {
        "proceed_to_full_record_products_and_dynamics": bool(passes),
        "configuration_comparison": result,
        "maximum_predictor_condition_number": max(
            d["condition_number"] for rows in conditions.values() for d in rows
        ),
        "reason": "Selected24-seasonal must improve held-out turbulent tendency MSE over both12-PC comparators; otherwise withhold production and integration pending scientific review. This is a conservative decision rule, not a statistical significance threshold.",
        "no_regularization": True,
    }


def finalize(root):
    out = root / DESTINATION
    assert not (out / "integrity.json").exists()
    verify_records(root, read(out / "preservation_before.json"))
    gate = read(out / "offline_gate.json")
    if gate["proceed_to_full_record_products_and_dynamics"]:
        raise RuntimeError(
            "Passing offline gate requires the separately completed conditional production stage before finalization"
        )
    save(
        out / "acceptance.json",
        {
            "offline_characterization_complete": True,
            "proposed_24_seasonal_production_accepted": False,
            "scientific_gate": gate,
            "dynamical_integration_started": False,
            "production_coefficients_published": False,
            "reason": "Held-out deterioration fails the predeclared gate; retain offline evidence and report before proceeding. No substitute model experiment or regularization was run.",
            "default_or_physical_policy_changed": False,
        },
    )
    sources = SOURCES + ["docs/v03b_expanded_seasonal_forcing.md"]
    snapshot(root, out / "final_sources", sources)
    save(
        out / "finalization.json",
        {
            "execution_source_changes": {
                p: {"execution": sha, "final": checksum(root / p)}
                for p, sha in read(out / "execution_sources/manifest.json").items()
                if checksum(root / p) != sha
            },
            "original_execution_evidence_preserved": True,
            "reason_for_final_source_changes": "Post-analysis explicit prescribed-PC interface, acceptance and read-only validation added; no processing, coefficient refit or scientific output regeneration. Unit test proves interface predictions identical to the original QR-design contraction.",
            "processing_command": "OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 .venv/bin/python -u experiments/prepare_v03b_forcing.py process",
            "incremental_base_apparent_bytes_before_seal": sum(
                p.stat().st_size for p in out.parent.rglob("*") if p.is_file()
            ),
        },
    )
    save(
        out / "integrity.json",
        {
            str(p.relative_to(root)): checksum(p)
            for p in sorted(out.rglob("*"))
            if p.is_file() and p.name != ".DS_Store"
        }
        | {p: checksum(root / p) for p in sources},
    )
    return verify(root)


def verify(root):
    out = root / DESTINATION
    verify_records(root, read(out / "preservation_before.json"))
    verify_records(root, read(out / "integrity.json"))
    for path, sha in read(out / "input_provenance.json").items():
        assert checksum(Path(path)) == sha, path
    for phase in ["execution_sources", "final_sources"]:
        verify_records(out / phase, read(out / phase / "manifest.json"))
    gate = read(out / "offline_gate.json")
    acceptance = read(out / "acceptance.json")
    assert not gate["proceed_to_full_record_products_and_dynamics"]
    assert not acceptance["dynamical_integration_started"]
    assert not acceptance["production_coefficients_published"]
    conditions = read(out / "predictor_conditioning.json")
    for key, rows in conditions.items():
        count = int(key.split(" / ")[-1].split("_")[0])
        assert all(row["rank"] == count for row in rows)
    actual = integration_gate(read(out / "regression_metrics.json"), conditions)
    assert actual == gate
    for h in ["north", "south"]:
        basis = (
            out
            if (out / f"{h}_24_eofs.nc").exists()
            else Path(read(out / f"{h}_reused_pressure_basis.json")["source"])
        )
        with xr.open_dataset(basis / f"{h}_24_eofs.nc") as ds:
            assert ds.sizes["mode"] == 24 and ds.sizes["time"] == 574
            np.testing.assert_array_equal(
                ds.time.values.astype("datetime64[M]"),
                np.arange("1979-01", "2026-11", dtype="datetime64[M]"),
            )
            np.testing.assert_allclose(
                ds.standardized_pc.values.var(0, ddof=1), 1, atol=2e-11
            )
            np.testing.assert_allclose(ds.standardized_pc.values.mean(0), 0, atol=2e-11)
    before = read(out / "preflight.json")["sibling"]
    other = Path(tomllib.loads((root / CONFIG).read_text())["inputs"]["globetest"])
    assert checksum(other / ".gitignore") == before["ignore_sha256"]
    assert (
        subprocess.check_output(["git", "status", "--short"], cwd=other, text=True)
        == before["status"]
    )
    assert (
        subprocess.check_output(
            ["git", "rev-parse", "HEAD"], cwd=other, text=True
        ).strip()
        == before["head"]
    )
    return {
        "verified": True,
        "preserved_records": len(read(out / "preservation_before.json")),
        "sealed_records": len(read(out / "integrity.json")),
        "sibling_unchanged": True,
    }
