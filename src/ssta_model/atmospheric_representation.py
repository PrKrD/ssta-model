"""V04-E: exact offline joint forcing bases; no ocean or stochastic runner."""

import ast
import resource
import shutil
import subprocess
import tomllib
from contextlib import ExitStack
from time import perf_counter

import numpy as np
import xarray as xr

from ssta_model.analysis.circulation import ekman_pumping
from ssta_model.analysis.forcing_characterization import apply, block_operator
from ssta_model.analysis.forcing_representation import (
    calendar_transform,
    channel_grams,
    eof_factors,
    gram_metrics,
    pressure_factors,
    temporal_map,
)
from ssta_model.analysis.unreconstructed_forcing import fixed_gradient_heating
from ssta_model.analysis.unreconstructed_response import common_geometry
from ssta_model.analysis.variability import calendar_window
from ssta_model.argo_observations import write_dataset
from ssta_model.atmospheric_forcing_characterization import read, save
from ssta_model.boundary_consistency import code_records
from ssta_model.data.prepare import checksum
from ssta_model.effective_surface_exchange import masks_for
from ssta_model.expanded_annual_forcing import config as annual_config
from ssta_model.expanded_seasonal_forcing import snapshot
from ssta_model.physics.ekman_mean_gradient import transport_heating
from ssta_model.prescribed_subsurface_experiment import provider as original_pressure
from ssta_model.unreconstructed_atmospheric_forcing import provider as original_target

CONFIG = "configs/v04e_atmospheric_representation.toml"
DESTINATION = "runs/scientific_analysis/v04e_atmospheric_representation"
REPORT = "docs/v04e_atmospheric_representation.md"
PRIOR = "runs/scientific_analysis/v04d_unreconstructed_atmospheric_forcing"
SOURCES = [
    CONFIG,
    "src/ssta_model/atmospheric_representation.py",
    "src/ssta_model/analysis/forcing_representation.py",
    "src/ssta_model/analysis/forcing_representation_diagnostics.py",
    "experiments/assess_v04e_atmospheric_representation.py",
    "tests/test_forcing_representation.py",
]
REPS = ["P", "PR12", "PR24", "PR48", "F24", "F36", "F48", "F72", "F48_flux"]
CHANNELS = ["turbulent", "Ekman", "combined"]


def config(root):
    return tomllib.loads((root / CONFIG).read_text())


def archive(root, phase):
    snapshot(
        root,
        root / DESTINATION / "execution_sources" / phase,
        list(code_records(root)) + SOURCES,
    )


def prepare(root, prior_log):
    out = root / DESTINATION
    if out.exists():
        raise FileExistsError("Preserve all V04-E attempts and evidence")
    verified = ast.literal_eval(prior_log.read_text())
    assert verified["verified"]
    before = read(root / PRIOR / "preservation_before.json") | read(
        root / PRIOR / "integrity.json"
    )
    before.update(
        {
            str(p.relative_to(root)): checksum(p)
            for p in (root / PRIOR).rglob("*")
            if p.is_file() and p.name != ".DS_Store"
        }
    )
    out.mkdir()
    other = root.parent / "globetest"
    cfg = config(root)
    save(out / "preservation_before.json", before)
    save(out / "external_inputs.json", read(root / PRIOR / "external_inputs.json"))
    save(
        out / "preflight.json",
        {
            "configuration": cfg,
            "decision_before_processing": cfg["decision"]["criteria"],
            "estimates": cfg["output"],
            "packed_target_bytes": 1188088160,
            "target_storage_policy": "Both hemispheres retained only transiently in process memory; never write a duplicate historical forcing cube. Retain selected basis after recorded analyst choice.",
            "prior_readonly_verification": verified,
            "free_bytes_before": shutil.disk_usage(root).free,
            "base_commit": subprocess.check_output(
                ["git", "rev-parse", "HEAD"], cwd=root, text=True
            ).strip(),
            "sibling_head": subprocess.check_output(
                ["git", "rev-parse", "HEAD"], cwd=other, text=True
            ).strip(),
            "sibling_status": subprocess.check_output(
                ["git", "status", "--short"], cwd=other, text=True
            ),
            "sibling_ignore_sha256": checksum(other / ".gitignore"),
            "prediction_qualification": "PR/F coefficients project observed held-out heating fields: spatial-basis capacity, not pressure prediction/forecast skill.",
            "source_qualification": "Raw turbulent exchange contains SST feedback; gamma unchanged. No accepted new atmospheric forcing definition or physics change.",
            "subsurface_overlap": "Unchanged V04-B prescribed computational source is retained only2008-02 through2013-01; covariance uses that exact60-month overlap, no new extraction or zero fill outside it.",
        },
    )
    archive(root, "preparation")
    return {"prepared": True, "preserved_records": len(before)}


def target_context(root, h, geom, op, common_lat, inputs):
    """Same native target pipeline as V03-A/B and V04-D, packed active cells."""
    started = perf_counter()
    off = 0 if h == "north" else 101520
    cfg = annual_config(root)
    out = root / DESTINATION
    ids = np.flatnonzero(geom["active"][off : off + 101520])
    ctx = {
        k: geom[key][off + ids]
        for k, key in [
            ("area", "area"),
            ("depth", "depth"),
            ("latitude", "lat"),
            ("longitude", "lon"),
            ("exchange", "exchange"),
        ]
    }
    ctx["ids"], ctx["offset"] = ids, off
    ctx["groups"] = masks_for(ctx["latitude"], ctx["longitude"], ctx["depth"])
    other = root.parent / "globetest"
    with ExitStack() as stack:

        def opened(path):
            digest = checksum(path)
            if str(path) in inputs:
                assert inputs[str(path)] == digest
            else:
                inputs[str(path)] = digest
            return stack.enter_context(xr.open_dataset(path, cache=False))

        raw = opened(other / cfg["inputs"]["surface"])
        months = raw.valid_time.values.astype("datetime64[M]")
        calendar_window(months, "1979-01", 574)
        ctx["months"] = months
        for var, units, pid in [
            ("avg_slhtf", "W m**-2", 235034),
            ("avg_ishf", "W m**-2", 235033),
            ("avg_iews", "N m**-2", 235041),
            ("avg_inss", "N m**-2", 235042),
        ]:
            assert (
                raw[var].attrs["units"] == units
                and raw[var].attrs["GRIB_paramId"] == pid
            )
        native = opened(
            root / f"data/processed/cnes_cls22_candidate/supplied_{h}_native.nc"
        )
        geo = opened(root / cfg["inputs"]["reference"] / f"{h}_geometry_initial.nc")
        ek = opened(root / cfg["inputs"]["ekman_cache"] / f"{h}_native.nc")
        hemi = "northern_hemisphere" if h == "north" else "southern_hemisphere"
        climate = {
            n: opened(
                other
                / "backend/diagnostics/mslp_surface_regression"
                / hemi
                / "joint"
                / f"{n}.nc"
            )
            for n in ["turbulent", "eastward_stress", "northward_stress"]
        }
        for d in climate.values():
            assert (
                d.attrs["first_month"] == "1979-01"
                and d.attrs["last_month"] == "2026-10"
                and d.attrs["n_samples"] == 574
            )
        mp = root / cfg["inputs"]["preview_cache"] / f"{h}.npz"
        inputs[str(mp)] = checksum(mp)
        with np.load(mp) as d:
            mapping = d["native_mapping"]
        active, area = native.active.values.astype(bool), native.area.values
        wet = np.isfinite(ek.background_temperature.values)
        lat, lon = native.latitude.values, native.longitude.values
        ones, zeros = np.ones(active.shape), np.zeros(active.shape)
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
        support = active & np.isfinite(tx) & np.isfinite(ty)
        lookup = np.full(101520, -1, int)
        lookup[ids] = np.arange(len(ids))
        y = np.full((2, 574, len(ids)), np.nan)
        native_heat = np.zeros((2, 574))
        shape = geo.area.shape
        for y0 in range(0, shape[0], 24):
            rows = np.flatnonzero(
                np.isin(
                    mapping[:, 0] // shape[1], np.arange(y0, min(y0 + 24, shape[0]))
                )
            )
            ys = slice(rows[0], rows[-1] + 1)
            for x0 in range(0, 1440, 240):
                xs = slice(x0, x0 + 240)
                aa = active[ys, xs]
                coarse = np.unique(mapping[ys, xs][aa])
                if not len(coarse):
                    continue
                operator = block_operator(mapping[ys, xs], area[ys, xs], aa, coarse)
                selection = {
                    "latitude": native.latitude.isel(latitude=ys),
                    "longitude": native.longitude.isel(longitude=xs),
                }
                values = {}
                for name, variables in [
                    ("turbulent", ["avg_slhtf", "avg_ishf"]),
                    ("eastward_stress", ["avg_iews"]),
                    ("northward_stress", ["avg_inss"]),
                ]:
                    values[name] = (
                        sum(
                            raw[v].sel(**selection).values.astype(float)
                            for v in variables
                        )
                        - climate[name]
                        .monthly_climatology.sel(**selection)
                        .values[months.astype(int) % 12]
                    )
                values["Ekman"] = fixed_gradient_heating(
                    values["eastward_stress"],
                    values["northward_stress"],
                    tx[ys, xs],
                    ty[ys, xs],
                    support[ys, xs],
                )
                for j, n in enumerate(["turbulent", "Ekman"]):
                    flux = apply(operator, values[n], aa)
                    y[j, :, lookup[coarse]] = (
                        flux * 86400 / (1025 * 3990 * ctx["depth"][lookup[coarse]])
                    ).T
                    native_heat[j] += np.sum(
                        np.where(aa, values[n] * area[ys, xs], 0), axis=(1, 2)
                    )
            print("V04-E source", h, y0, flush=True)
        assert np.isfinite(y).all()
        pole = abs(ctx["latitude"]) == 90
        ctx["pole"] = pole
        ctx["unprojected_pole"] = y[:, :, pole].copy()
        if pole.any():
            mass = ctx["area"][pole] * ctx["depth"][pole]
            cap = np.average(y[:, :, pole], weights=mass, axis=2)
            y[:, :, pole] = cap[:, :, None]
        coarse_heat = np.einsum(
            "ctj,j->ct", y, ctx["area"] * ctx["depth"] * (1025 * 3990 / 86400)
        )
        np.testing.assert_allclose(coarse_heat, native_heat, atol=1.0, rtol=3e-11)
        ctx["y"] = y
        ctx["response_depth"] = ctx["depth"].copy()
        ctx["response_exchange"] = ctx["exchange"].copy()
        if pole.any():
            ctx["response_depth"][pole] = np.average(
                ctx["depth"][pole], weights=ctx["area"][pole]
            )
            ctx["response_exchange"][pole] = np.average(
                ctx["exchange"][pole], weights=ctx["area"][pole] * ctx["depth"][pole]
            )
        foldfolder = "verified_offline" if h == "north" else "verified_analysis"
        fp = (
            root
            / f"runs/scientific_analysis/v03b_expanded_seasonal_forcing/{foldfolder}/{h}_fold_predictors.nc"
        )
        with opened(fp) as d:
            np.testing.assert_array_equal(d.time.values.astype("datetime64[M]"), months)
            ctx["fold_pc"], ctx["fold_id"] = d.projected_pc.values, d.test_fold.values
        with opened(root / cfg["inputs"][h + "_basis"]) as d:
            np.testing.assert_array_equal(d.time.values.astype("datetime64[M]"), months)
            ctx["full_pc"] = d.standardized_pc.values
    ii = calendar_window(months, "2008-02", 60)
    old_target = original_target(root, h)
    original = original_pressure(root, h)
    maximum = 0.0
    for c in range(2):
        expected = (
            np.stack([old_target(i)[c].ravel()[ids] for i in range(1, 61)])
            * 86400
            / (1025 * 3990 * ctx["depth"])
        )
        if pole.any():
            expected[:, pole] = np.average(
                expected[:, pole],
                weights=ctx["area"][pole] * ctx["depth"][pole],
                axis=1,
            )[:, None]
        maximum = max(maximum, float(abs(expected - y[c, ii]).max()))
        np.testing.assert_allclose(y[c, ii], expected, atol=3e-14, rtol=2e-12)
    beta = (
        np.array(
            [
                original.turbulent.reshape(24, -1)[:, ids],
                original.ekman.reshape(24, -1)[:, ids],
            ]
        )
        * 86400
        / (1025 * 3990 * ctx["depth"])
    )
    if pole.any():
        beta[:, :, pole] = np.average(
            beta[:, :, pole], weights=ctx["area"][pole] * ctx["depth"][pole], axis=2
        )[:, :, None]
    ctx["original_beta"] = beta
    rows = np.flatnonzero((common_lat > 0) == (h == "north"))
    assert op[rows, :off].nnz == 0 and op[rows, off + 101520 :].nnz == 0
    ctx["obsrows"] = rows
    ctx["common"] = np.stack(
        [(op[rows][:, off + ids] @ component.T).T for component in y]
    )
    probes = np.linspace(0, 573, 11, dtype=int)
    g = channel_grams(y, ctx["area"])
    independent = np.einsum(
        "cti,csi,i->ts", y[:, probes], y[:, probes], ctx["area"] / ctx["area"].sum()
    )
    np.testing.assert_allclose(
        (g[0] + g[1])[np.ix_(probes, probes)], independent, atol=1e-15, rtol=2e-12
    )
    save(
        out / f"{h}_source_verification.json",
        {
            "passed": True,
            "source_seconds": perf_counter() - started,
            "active_cells": len(ids),
            "full_record_months": months.astype(str),
            "V04D_target_max_error_K_day": maximum,
            "native_coarse_heat_max_relative_error": float(
                np.max(abs(coarse_heat - native_heat) / np.maximum(abs(native_heat), 1))
            ),
            "independent_Gram_probe_max_error": float(
                abs((g[0] + g[1])[np.ix_(probes, probes)] - independent).max()
            ),
            "shared_polar_representation": True,
            "source_cube_written": False,
        },
    )
    return ctx, g


def factors_for(ctx, trial, rep):
    f = ctx["fits"][trial]
    if rep == "P":
        return f["P"]
    if rep.startswith("PR"):
        rank = int(rep[2:])
        return np.concatenate([f["P"][0], f["PR"][0][:, :rank]], 1), np.concatenate(
            [f["P"][1], f["PR"][1][:rank]], 0
        )
    key = "flux" if rep.endswith("_flux") else "F"
    rank = int(rep[1:].split("_")[0])
    return f[key][0][:, :rank], f[key][1][:rank]


def fit_context(root, h, ctx, global_gram, accumulator):
    out = root / DESTINATION
    months = ctx["months"]
    n = len(months)
    allrows = np.arange(n)
    gnorm = global_gram[0] + global_gram[1]
    factor = 1025 * 3990 * ctx["depth"] / 86400
    aflux = ctx["area"] * factor**2
    gf = channel_grams(ctx["y"], aflux)
    gflux = (gf[0] + gf[1]) * aflux.sum() / ctx["area"].sum()
    grams, means, areas = {}, {}, {}
    for name, u in ctx["groups"].items():
        if not u.any():
            continue
        grams[name] = (
            global_gram
            if name == "Global"
            else channel_grams(ctx["y"][:, :, u], ctx["area"][u])
        )
        means[name] = np.einsum(
            "ctj,j->ct", ctx["y"][:, :, u], ctx["area"][u] / ctx["area"][u].sum()
        )
        areas[name] = float(ctx["area"][u].sum())
    fits, metadata, dates = {}, {}, {}
    pressure_error = np.zeros((3, ctx["y"].shape[2]))
    for trial in ["full", *map(str, range(5))]:
        test = (
            allrows if trial == "full" else np.flatnonzero(ctx["fold_id"] == int(trial))
        )
        train = (
            allrows if trial == "full" else np.flatnonzero(ctx["fold_id"] != int(trial))
        )
        pc = ctx["full_pc"] if trial == "full" else ctx["fold_pc"][int(trial)]
        climate = calendar_transform(months, train)
        p = pressure_factors(pc, climate, train)
        pm = temporal_map(p, allrows)
        lf, rf, mf = eof_factors(gnorm, climate, train, 72)
        lr, rr, mr = eof_factors(gnorm, climate - pm, train, 48)
        lq, rq, mq = eof_factors(gflux, climate, train, 48)
        fits[trial] = {
            "P": p,
            "PR": (lr, rr),
            "F": (lf, rf),
            "flux": (lq, rq),
            "climate": climate,
            "train": train,
            "test": test,
        }
        metadata[trial] = {
            "F": mf,
            "PR": mr,
            "F48_flux": mq,
            "pressure_training_rank": int(np.linalg.matrix_rank(pc[train])),
            "pressure_residual_training_cross_max_probe": float(
                abs(pc[train].T @ ((climate - pm)[train] @ ctx["y"][0, :, :16])).max()
            ),
            "interpretation": "PR/F coordinates project observed heating; capacity, not pressure forecast skill",
        }
        dates[trial] = {
            "training": months[train].astype(str),
            "heldout": months[test].astype(str),
            "climatology_samples": [
                int(np.sum(months[train].astype(int) % 12 == m)) for m in range(12)
            ],
        }
        if trial == "full":
            errors = []
            for channel in range(2):
                actual = p[1] @ ctx["y"][channel]
                np.testing.assert_allclose(
                    actual, ctx["original_beta"][channel], atol=2e-13, rtol=3e-11
                )
                errors.append(float(abs(actual - ctx["original_beta"][channel]).max()))
            metadata[trial][
                "unchanged_original_annual24_max_coefficient_error_K_day"
            ] = max(errors)
        else:
            err = []
            for channel in range(2):
                v = (climate[test] - pm[test]) @ ctx["y"][channel]
                if ctx["pole"].any():
                    v[:, ctx["pole"]] = (climate[test] - pm[test]) @ ctx[
                        "unprojected_pole"
                    ][channel]
                err.append(v)
            for k, x in enumerate([err[0], err[1], err[0] + err[1]]):
                pressure_error[k] += np.sum(x * x, 0) / 574
        np.savez_compressed(
            out / f"{h}_{trial}_temporal_factors.npz",
            **{
                name + "_" + side: array
                for name, pair in [
                    ("P", p),
                    ("PR", (lr, rr)),
                    ("F", (lf, rf)),
                    ("flux", (lq, rq)),
                ]
                for side, array in zip(["left", "right"], pair)
            },
        )
        for rep in REPS:
            pair = factors_for({"fits": fits}, trial, rep)
            prediction = temporal_map(pair, test)
            target = climate[test]
            centre = prediction - prediction.mean(0)
            pcmap = pm[test] - pm[test].mean(0)
            addition = centre - pcmap
            for group, g in grams.items():
                a = areas[group]
                for channel, (matrix, mean) in enumerate(
                    [
                        (g[0], means[group][0]),
                        (g[1], means[group][1]),
                        (g[0] + g[1] + g[2] + g[2].T, means[group].sum(0)),
                    ]
                ):
                    row = gram_metrics(matrix, target, prediction, mean)
                    row["pressure_addition_covariance"] = float(
                        np.sum((pcmap @ matrix) * addition) / len(test)
                    )
                    key = f"{trial} / {rep} / {CHANNELS[channel]} / {group}"
                    dest = accumulator.setdefault(key, {"area_m2": 0.0, "sums": {}})
                    dest["area_m2"] += a
                    for name, value in row.items():
                        if name != "variance_retention":
                            dest["sums"][name] = dest["sums"].get(name, 0.0) + a * value
                key = f"{trial} / {rep} / turbulent_Ekman_cross / {group}"
                dest = accumulator.setdefault(key, {"area_m2": 0.0, "sums": {}})
                dest["area_m2"] += a
                for kind, m in [
                    ("target", target - target.mean(0)),
                    ("reconstruction", centre),
                    ("residual", target - prediction - (target - prediction).mean(0)),
                ]:
                    dest["sums"][kind] = dest["sums"].get(kind, 0.0) + a * float(
                        np.sum((m @ g[2]) * m) / len(test)
                    )
        print("V04-E exact EOF fits", h, trial, flush=True)
    path = (
        root
        / "runs/scientific_analysis/v03b_expanded_seasonal_forcing/verified_analysis"
        / f"{h}_heldout_error_maps.nc"
    )
    with xr.open_dataset(path) as d:
        expected = d.heldout_MSE_K2_day2.sel(configuration="24_annual").values.reshape(
            3, -1
        )[:, ctx["ids"]]
    np.testing.assert_allclose(pressure_error, expected, atol=5e-18, rtol=5e-10)
    save(
        out / f"{h}_basis_and_pressure_verification.json",
        {
            "passed": True,
            "same_original_fold_pressure_MSE_maps": True,
            "max_original_fold_MSE_difference_K2_day2": float(
                abs(pressure_error - expected).max()
            ),
            "pole_crosscheck": "Original unprojected polar target retained only in RAM for exact original statistical-map comparison; primary EOFs use the unchanged physical shared-polar projection.",
            "fits": metadata,
            "dates": dates,
        },
    )
    ctx["fits"] = fits
    return ctx


def process(root, recover_initial_preparation=False):
    from ssta_model.analysis.forcing_representation_diagnostics import (
        coefficient_relationships,
        common_assessment,
        dynamics,
        spectral_assessment,
    )

    out = root / DESTINATION
    if recover_initial_preparation:
        assert (out / "processing_started.json").exists()
        assert not list(out.glob("*_source_verification.json"))
        assert not list(out.glob("*_temporal_factors.npz"))
        assert not (out / "forcing_inputs.json").exists()
        phase = "processing_initial_preparation_recovery"
    else:
        phase = "processing"
    if not recover_initial_preparation and (out / "processing_started.json").exists():
        raise FileExistsError(
            "Preserve previous processing and diagnose before recovery"
        )
    started = perf_counter()
    archive(root, phase)
    save(
        out
        / (
            "processing_initial_preparation_recovery_started.json"
            if recover_initial_preparation
            else "processing_started.json"
        ),
        {
            "started": True,
            "policy": "No ocean integration, no synthetic coefficients; fixed rank sets only",
        },
    )
    geom, cells, area, groups, _, op = common_geometry(root)
    with xr.open_dataset(
        root
        / "runs/scientific_analysis/o02_statistical_evaluation/common_grid_model.nc"
    ) as d:
        lat, lon, depth = d.latitude.values, d.longitude.values, d.H_m.values
    inputs, contexts, acc = {}, {}, {}
    for h in ["north", "south"]:
        ctx, g = target_context(root, h, geom, op, lat, inputs)
        contexts[h] = fit_context(root, h, ctx, g, acc)
    np.testing.assert_array_equal(
        contexts["north"]["months"], contexts["south"]["months"]
    )
    np.testing.assert_array_equal(
        contexts["north"]["fold_id"], contexts["south"]["fold_id"]
    )
    save(out / "forcing_inputs.json", inputs)
    native = {
        key: {
            "area_m2": v["area_m2"],
            **{k: x / v["area_m2"] for k, x in v["sums"].items()},
        }
        for key, v in acc.items()
    }
    for row in native.values():
        if "target_variance" in row:
            row["variance_retention"] = (
                row["reconstructed_variance"] / row["target_variance"]
            )
    save(out / "computational_grid_metrics.json", native)
    common_assessment(root, contexts, cells, area, groups, lat, lon, depth, op, geom)
    coefficient_relationships(root, contexts)
    spectral_assessment(root, contexts, geom)
    save(
        out / "ready_for_candidate_selection.json",
        {
            "ready": True,
            "allowed": REPS + ["none"],
            "criteria": config(root)["decision"]["criteria"],
            "seconds_before_selection": perf_counter() - started,
            "peak_rss_bytes": resource.getrusage(resource.RUSAGE_SELF).ru_maxrss,
            "forbidden": "Do not use Argo/model-response statistics to select rank or weights; no additional search.",
        },
    )
    print("READY_FOR_CANDIDATE_SELECTION", flush=True)
    choice = input("Select one previously assessed representation, or none: ").strip()
    if choice not in [*REPS, "none"]:
        raise ValueError("Only predeclared candidates allowed")
    save(
        out / "candidate_selection.json",
        {
            "choice": choice,
            "historical_basis_only": True,
            "no_ocean_integration": True,
            "no_synthetic_generation": True,
            "not_an_accepted_atmosphere_only_forcing_definition": True,
        },
    )
    if choice not in ["P", "none"]:
        for h, ctx in contexts.items():
            key = (
                "PR"
                if choice.startswith("PR")
                else "flux"
                if choice.endswith("_flux")
                else "F"
            )
            rank = int(choice[2:] if key == "PR" else choice[1:].split("_")[0])
            left, right = ctx["fits"]["full"][key]
            pattern = np.stack([right[:rank] @ y for y in ctx["y"]], axis=1)
            gram = np.einsum(
                "kci,lci,i->kl", pattern, pattern, ctx["area"] / ctx["area"].sum()
            )
            if key == "flux":
                scale = 1025 * 3990 * ctx["depth"] / 86400
                gram = np.einsum(
                    "kci,lci,i->kl",
                    pattern * scale,
                    pattern * scale,
                    ctx["area"] / ctx["area"].sum(),
                )
            np.testing.assert_allclose(gram, np.eye(rank), atol=4e-10, rtol=3e-10)
            flux = pattern * (1025 * 3990 * ctx["depth"] / 86400)
            write_dataset(
                xr.Dataset(
                    {
                        "flux_coefficient": (("mode", "component", "cell"), flux),
                        "historical_coordinate": (("time", "mode"), left[:, :rank]),
                    },
                    coords={
                        "mode": np.arange(1, rank + 1),
                        "component": ["turbulent", "Ekman"],
                        "cell": ctx["ids"] + ctx["offset"],
                        "time": ctx["months"].astype("datetime64[ns]"),
                    },
                    attrs={
                        "representation": choice,
                        "coordinate_units": "W m-2" if key == "flux" else "K day-1",
                        "coefficient_units": "W m-2 per coordinate unit",
                        "normalization": "Unit joint norm under original physical area; two channels equal physical-unit weighting; no cell standardization",
                        "geometry_reference": "Original V02-R geometry; no geometry duplicated",
                        "pressure_required": int(key == "PR"),
                        "pressure_reference": "Original annual24 maps/PCs unchanged, add only for PR",
                        "mean_pattern": "No explicit mean/intercept restored",
                        "conditioning": "Historical coordinates project observed heating; not pressure forecasts or synthetic time series",
                    },
                ),
                out / f"{h}_recommended_basis.nc",
            )
    del contexts
    dynamics(root)
    save(
        out / "analysis_complete.json",
        {
            "complete": True,
            "seconds_including_candidate_review": perf_counter() - started,
            "peak_rss_bytes": resource.getrusage(resource.RUSAGE_SELF).ru_maxrss,
            "new_integrations": 0,
            "synthetic_realizations": 0,
            "recommended_basis_materialized_for": choice,
            "scientific_bytes_before_publication": sum(
                p.stat().st_size for p in out.rglob("*") if p.is_file()
            ),
        },
    )
    return read(out / "analysis_complete.json")
