"""V03-B2: selected annual24 coefficients and one guarded ocean experiment."""

import os
import shutil
import tomllib
from contextlib import ExitStack
from pathlib import Path
from time import perf_counter

import netCDF4
import numpy as np
import xarray as xr

from ssta_model.analysis.circulation import ekman_pumping
from ssta_model.analysis.expanded_forcing import InterceptFreeDesign, anomalies
from ssta_model.analysis.forcing_characterization import (
    apply,
    block_operator,
    shared_polar_tendency,
)
from ssta_model.analysis.recovered_baseline import case_summary as diagnostics
from ssta_model.argo_observations import write_dataset
from ssta_model.atmospheric_forcing_characterization import read, save
from ssta_model.boundary_consistency import code_records
from ssta_model.data.original_sources import scientific_source
from ssta_model.data.prepare import checksum
from ssta_model.data.preview_history import BASELINE_MONTHS
from ssta_model.expanded_cnes_transport import runtime, settings
from ssta_model.expanded_seasonal_forcing import (
    accumulate,
    local_statistics,
    summarize,
)
from ssta_model.fixed_layer_baseline import MonthlyRunner, geometry_identity
from ssta_model.forcing.era5_source_kernels import rate_factor
from ssta_model.forcing.historical import reconstruct_month
from ssta_model.historical_transport import load_context, verify_records
from ssta_model.physics.ekman_mean_gradient import transport_heating
from ssta_model.recovered_baseline import get_state
from ssta_model.zero_initialized_policy import comparison

CONFIG = "configs/v03b2_expanded_annual_forcing.toml"
DESTINATION = "runs/scientific_analysis/v03b2_expanded_annual_forcing"
CHANGED = {
    "src/ssta_model/forcing/historical.py",
    "src/ssta_model/fixed_layer_baseline.py",
}
SOURCES = [
    CONFIG,
    "src/ssta_model/expanded_annual_forcing.py",
    "experiments/run_v03b2_annual_forcing.py",
    "tests/test_expanded_annual_forcing.py",
]
SCALE = 86400 / (1025 * 3990)
FIELDS = [
    "latent",
    "sensible",
    "turbulent",
    "eastward_stress",
    "northward_stress",
    "ekman",
]


def config(root):
    return tomllib.loads((root / CONFIG).read_text())


def archive(root, phase):
    out = root / DESTINATION / "execution_sources" / phase
    if out.exists():
        raise FileExistsError(out)
    records = code_records(root)
    for name in SOURCES:
        records[name] = checksum(root / name)
    for name in records:
        target = out / name
        target.parent.mkdir(parents=True, exist_ok=True)
        shutil.copyfile(root / name, target)
    save(out / "manifest.json", records)


def preserved(root):
    out = root / DESTINATION
    before = read(out / "preservation_before.json")
    verify_records(root, {p: sha for p, sha in before.items() if p not in CHANGED})
    original = read(out / "original_sources/manifest.json")
    verify_records(out / "original_sources", original)
    for p, sha in original.items():
        assert before[p] == sha
    return {
        "original_records": len(before),
        "declared_live_source_extensions": sorted(CHANGED),
        "original_source_bytes_archived": True,
    }


class AnnualForcing:
    """Fixed maps applied directly to external dimensionless PC vectors."""

    def __init__(self, pcs, turbulent, ekman, identity):
        self.pcs, self.turbulent, self.ekman = pcs, turbulent, ekman
        self.identity = identity

    def sources(self, pc):
        return reconstruct_month(pc, self.turbulent), reconstruct_month(pc, self.ekman)

    def __call__(self, index):
        if (
            not isinstance(index, (int, np.integer))
            or isinstance(index, (bool, np.bool_))
            or not 0 <= index < len(self.pcs)
        ):
            raise ValueError("Invalid Annual24 index")
        return self.sources(self.pcs[index])


def provider(root, h):
    cfg = config(root)
    path = root / DESTINATION / "coefficients" / f"{h}_runtime.nc"
    from ssta_model.data.annual24 import load_pair

    basis = root / cfg["inputs"][h + "_basis"]
    pc, turbulent, ekman = load_pair(
        root, h, cfg["inputs"][h + "_basis"], BASELINE_MONTHS
    )
    return AnnualForcing(
        pc,
        turbulent,
        ekman,
        {
            "representation": "annual24_intercept_free",
            "runtime_sha256": checksum(path),
            "basis_path": str(basis.relative_to(root)),
            "basis_sha256": checksum(basis),
            "zero_intercept": True,
            "no_PC_recentering": True,
        },
    )


def validate_tiles(mapping, width):
    """Annual24 uses two adjacent native longitudes per parent, seam at zero."""
    if type(width) is not int or width <= 0 or width % 2:
        raise ValueError("Longitude chunk must contain whole two-child parents")
    if mapping.ndim != 2 or not mapping.size:
        raise ValueError("Empty parent mapping")
    nx = mapping.shape[1]
    if (
        nx % 2
        or mapping.dtype.kind not in "iu"
        or not np.array_equal(mapping, mapping[:, :1] + np.arange(nx) // 2)
        or mapping[0, 0] != 0
        or not np.isin(np.diff(mapping[:, 0]), [0, nx // 2]).all()
    ):
        raise ValueError("Unexpected parent mapping or cyclic seam")


def materialize(root):
    started = perf_counter()
    cfg = config(root)
    out = root / DESTINATION
    folder = out / "coefficients"
    if folder.exists():
        raise FileExistsError("Preserve existing coefficient evidence")
    assert (
        read(root / cfg["inputs"]["v03b"] / "acceptance.json")[
            "proposed_24_seasonal_production_accepted"
        ]
        is False
    )
    if os.environ.get("SSTA_DATA_ROOT"):
        raise ValueError("Historical Annual24 preparation requires checkout-local data")
    width = cfg["forcing"]["native_longitude_chunk"]
    for h in ("north", "south"):
        with np.load(root / cfg["inputs"]["preview_cache"] / f"{h}.npz") as cache:
            mapping = cache["native_mapping"]
            validate_tiles(mapping, width)
            if mapping.shape != (281, 1440) or not np.array_equal(
                mapping[:, 0] // 720, (np.arange(281) + int(h == "north")) // 2
            ):
                raise ValueError("Wrong Annual24 native grid or polar row")
    surface = scientific_source(root, cfg["inputs"]["surface"])
    folder.mkdir()
    archive(root, "materialization")
    acc, checks, inputs = {}, {}, {}
    for h in ["north", "south"]:
        with ExitStack() as stack:

            def opened(path):
                path = Path(path)
                inputs[str(path)] = checksum(path)
                return stack.enter_context(xr.open_dataset(path, cache=False))

            raw = opened(surface)
            basis = opened(root / cfg["inputs"][f"{h}_basis"])
            months = basis.time.values.astype("datetime64[M]")
            pcs = basis.standardized_pc.values
            np.testing.assert_array_equal(
                raw.valid_time.values.astype("datetime64[M]"), months
            )
            assert pcs.shape == (574, 24)
            design = InterceptFreeDesign(pcs, months, np.arange(574), 24, False)
            native = opened(
                root / f"data/processed/cnes_cls22_candidate/supplied_{h}_native.nc"
            )
            geo = opened(root / cfg["inputs"]["reference"] / f"{h}_geometry_initial.nc")
            ek = opened(root / cfg["inputs"]["ekman_cache"] / f"{h}_native.nc")
            cache = root / cfg["inputs"]["preview_cache"] / f"{h}.npz"
            inputs[str(cache)] = checksum(cache)
            with np.load(cache) as d:
                mapping = d["native_mapping"]
            active, area = native.active.values.astype(bool), native.area.values
            flatids = np.flatnonzero(active)
            shape = geo.area.shape
            coarse_active = geo.active.values.astype(bool).ravel()
            coarse_area, depth = geo.area.values.ravel(), geo.H.values.ravel()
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
            support = active & np.isfinite(tx) & np.isfinite(ty)
            coarse = {
                k: np.full((24, np.prod(shape)), np.nan) for k in ["turbulent", "ekman"]
            }
            max_linearity = max_direct = 0.0
            npath = folder / f"{h}_native.nc"
            with netCDF4.Dataset(npath, "w") as nc:
                nc.createDimension("mode", 24)
                nc.createDimension("cell", len(flatids))
                nc.createVariable("mode", "i4", ("mode",))[:] = np.arange(1, 25)
                nc.createVariable("native_flat_index", "i4", ("cell",))[:] = flatids
                variables = {}
                for name in FIELDS:
                    v = nc.createVariable(
                        name,
                        "f8",
                        ("mode", "cell"),
                        zlib=True,
                        complevel=4,
                        chunksizes=(1, min(8192, len(flatids))),
                    )
                    v.units = (
                        "N m-2 per dimensionless PC"
                        if "stress" in name
                        else "W m-2 per dimensionless PC"
                    )
                    variables[name] = v
                nc.setncatts(
                    {
                        "representation": "annual24_intercept_free",
                        "native_geometry_reference": str(
                            (
                                root
                                / f"data/processed/cnes_cls22_candidate/supplied_{h}_native.nc"
                            ).relative_to(root)
                        ),
                        "basis_reference": cfg["inputs"][f"{h}_basis"],
                        "training": "1979-01 through2026-10;574months; training monthly climatology removed; raw turbulent proxy; no intercept fitted",
                        "ekman": "Derived from fitted stress with original fixed gradient/cutoff/support, zero outside native heating support; variable Ekman advection OFF",
                    }
                )
                for y0 in range(0, shape[0], cfg["forcing"]["coarse_latitude_chunk"]):
                    rows = np.flatnonzero(
                        np.isin(
                            mapping[:, 0] // shape[1],
                            np.arange(
                                y0,
                                min(
                                    y0 + cfg["forcing"]["coarse_latitude_chunk"],
                                    shape[0],
                                ),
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
                        values = {
                            name: raw[var].sel(**select).values.astype(float)
                            * rate_factor(raw[var], name, raw.attrs)
                            for name, var in [
                                ("latent", "avg_slhtf"),
                                ("sensible", "avg_ishf"),
                                ("eastward_stress", "avg_iews"),
                                ("northward_stress", "avg_inss"),
                            ]
                        }
                        values["turbulent"] = values["latent"] + values["sensible"]
                        beta = {
                            name: design.fit(
                                anomalies(v[:, aa], months, np.arange(574))[0]
                            )[0]
                            for name, v in values.items()
                        }
                        beta["ekman"] = np.where(
                            support[ys, xs][aa],
                            beta["eastward_stress"] * tx[ys, xs][aa]
                            + beta["northward_stress"] * ty[ys, xs][aa],
                            0.0,
                        )
                        max_linearity = max(
                            max_linearity,
                            float(
                                abs(
                                    beta["turbulent"]
                                    - beta["latent"]
                                    - beta["sensible"]
                                ).max()
                            ),
                        )
                        packed_ids = (
                            np.arange(ys.start, ys.stop)[:, None] * 1440
                            + np.arange(xs.start, xs.stop)[None, :]
                        )[aa]
                        position = np.searchsorted(flatids, packed_ids)
                        np.testing.assert_array_equal(flatids[position], packed_ids)
                        for name, b in beta.items():
                            variables[name][:, position] = b
                        values["ekman"] = np.where(
                            support[ys, xs],
                            values["eastward_stress"] * tx[ys, xs]
                            + values["northward_stress"] * ty[ys, xs],
                            0.0,
                        )
                        truth, prediction = {}, {}
                        for name in ["turbulent", "ekman"]:
                            tile_beta = np.zeros((24, *aa.shape))
                            tile_beta[:, aa] = beta[name]
                            coarse[name][:, ids] = apply(op, tile_beta, aa)
                            q = anomalies(
                                apply(op, values[name], aa), months, np.arange(574)
                            )[0]
                            independent = design.fit(q)[0]
                            max_direct = max(
                                max_direct,
                                float(abs(independent - coarse[name][:, ids]).max()),
                            )
                            truth[name], prediction[name] = (
                                q[1:61],
                                pcs[1:61] @ coarse[name][:, ids],
                            )
                        truth["combined"] = truth["turbulent"] + truth["ekman"]
                        prediction["combined"] = (
                            prediction["turbulent"] + prediction["ekman"]
                        )
                        for name in truth:
                            stats = local_statistics(truth[name], prediction[name])
                            for unit, scale in [
                                ("flux", 1.0),
                                ("tendency", SCALE / depth[ids]),
                            ]:
                                accumulate(
                                    acc,
                                    [name, unit],
                                    stats,
                                    coarse_area[ids],
                                    np.ones(len(ids), bool),
                                    scale,
                                )
                        print("materialize", h, y0, x0, flush=True)
            np.testing.assert_array_less(max_direct, 2e-10)
            ds = xr.Dataset(
                {
                    name: (
                        ("mode", "latitude", "longitude"),
                        b.reshape(24, *shape),
                        {"units": "W m-2 per dimensionless PC"},
                    )
                    for name, b in coarse.items()
                },
                coords={
                    "mode": np.arange(1, 25),
                    "latitude": geo.latitude,
                    "longitude": geo.longitude,
                },
                attrs={
                    "representation": "annual24_intercept_free",
                    "native_coefficients_reference": str(npath.relative_to(root)),
                    "aggregation": "Original native active-area means; fixed H and shared polar thermal reduction remain with the unchanged physical integrator",
                },
            )
            write_dataset(ds, folder / f"{h}_runtime.nc")
            p = provider(root, h)
            for field in p.sources(np.zeros(24)):
                assert np.array_equal(
                    field.ravel()[coarse_active], np.zeros(coarse_active.sum())
                )
            independent_error = max(
                float(
                    abs(
                        reconstruct_month(p.pcs[i], b.reshape(24, *shape))
                        - np.sum(
                            p.pcs[i, :, None, None] * b.reshape(24, *shape), axis=0
                        )
                    )[geo.active.values.astype(bool)].max()
                )
                for b in coarse.values()
                for i in [1, 13, 60]
            )
            checks[h] = {
                "native_active_cells": len(flatids),
                "maximum_latent_sensible_slope_identity_error": max_linearity,
                "maximum_direct_native_vs_computational_OLS_slope_error": max_direct,
                "maximum_independent_runtime_field_error_W_m2": independent_error,
                "zero_PC_sources_exactly_zero_on_active_support": True,
            }
    result = summarize(acc)
    expected = read(root / cfg["inputs"]["v03b"] / "regression_metrics.json")
    for name in ["turbulent", "ekman", "combined"]:
        for unit, original_unit in [("flux", "native"), ("tendency", "K_day")]:
            row = result[f"{name} / {unit}"]
            old = expected[
                f"full / 24_annual / V02R_months / {name} / {original_unit} / Global / all"
            ]
            for stat in [
                "target_variance",
                "reconstructed_variance",
                "residual_variance",
                "reconstruction_residual_covariance",
                "retained_variance_ratio",
            ]:
                np.testing.assert_allclose(row[stat], old[stat], rtol=2e-10, atol=2e-16)
    covariance = {}
    for unit in ["flux", "tendency"]:
        covariance[unit] = {
            quantity: (
                result[f"combined / {unit}"][quantity]
                - result[f"turbulent / {unit}"][quantity]
                - result[f"ekman / {unit}"][quantity]
            )
            / 2
            for quantity in ["target_variance", "reconstructed_variance"]
        }
    save(
        out / "forcing_characteristics.json",
        {
            "metrics": result,
            "turbulent_ekman_covariance": covariance,
            "runtime_checks": checks,
            "V03B_annual24_reproduced": True,
            "seconds": perf_counter() - started,
        },
    )
    save(out / "forcing_inputs.json", inputs)
    return checks


def setup(root):
    context = load_context(root)
    items = runtime(root, context, settings(root))
    original = read(root / config(root)["inputs"]["reference"] / "definition.json")
    for h, item in items.items():
        if geometry_identity(item) != original["geometry_identity"][h]:
            raise ValueError("Historical geometry identity mismatch")
    return context, items


def accepted_path(root, phase, h, month):
    out = root / DESTINATION
    relative = f"{phase}/{h}/{month}"
    plan = out / "case_recovery_plan.json"
    replacements = read(plan)["replacement_cases"] if plan.exists() else {}
    return out / replacements.get(relative, relative)


def production(root):
    started = perf_counter()
    if any(
        os.environ.get(k) != "1" for k in ["OPENBLAS_NUM_THREADS", "OMP_NUM_THREADS"]
    ):
        raise ValueError("Use the declared single-thread settings")
    out = root / DESTINATION
    resume = (out / "production_resume_plan.json").exists()
    if ((out / "model").exists() or (out / "control").exists()) and not resume:
        raise FileExistsError(
            "Existing production/partial attempt must be diagnosed; never restart silently"
        )
    assert read(out / "forcing_characteristics.json")["V03B_annual24_reproduced"]
    context, items = setup(root)
    if resume:
        verify_records(
            root, read(out / "production_resume_plan.json")["completed_file_sha256"]
        )
    if (out / "case_recovery_plan.json").exists():
        verify_records(
            root, read(out / "case_recovery_plan.json")["preserved_attempt_sha256"]
        )
    phase = "production"
    if resume:
        attempts = len(list((out / "execution_sources").glob("production_resume*")))
        phase = (
            "production_resume" if not attempts else f"production_resume_{attempts + 1}"
        )
    archive(root, phase)
    definition = {
        "configuration": config(root),
        "geometry_identity": {h: geometry_identity(i) for h, i in items.items()},
        "geometry_reference": config(root)["inputs"]["reference"],
        "masked_advection": {
            h: i["grid"].operator_identity() for h, i in items.items()
        },
        "forcing_inputs": read(out / "forcing_inputs.json"),
        "initialization": "Exactly zero model and new same-forcing control; independent continuous trajectory; no original boundary histories reused",
    }
    if (out / "definition.json").exists():
        assert read(out / "definition.json") == definition
    else:
        save(out / "definition.json", definition)
    forcing = {h: provider(root, h) for h in items}
    runners = {
        (phase, h): MonthlyRunner(
            root,
            context,
            item,
            h,
            control=phase == "control",
            days=0.5,
            configuration_path=CONFIG,
            forcing_provider=forcing[h],
        )
        for phase in ["model", "control"]
        for h, item in items.items()
    }
    states = {
        (phase, h): np.where(item["data"]["active"], 0.0, np.nan)
        for phase in ["model", "control"]
        for h, item in items.items()
    }
    checks = {}
    for index in range(1, 61):
        for h, item in items.items():
            previous = states["control", h]
            cp = accepted_path(root, "control", h, BASELINE_MONTHS[index])
            if cp.exists():
                item["grid"].require_compatible(read(cp / "execution.json"))
                diagnostics(cp)
                following = get_state(cp / "states.nc")
            else:
                following = runners["control", h].month(index, previous, None, None, cp)
            states["control", h] = following
            initial = states["model", h]
            mp = accepted_path(root, "model", h, BASELINE_MONTHS[index])
            if mp.exists():
                item["grid"].require_compatible(read(mp / "execution.json"))
                diagnostics(mp)
                states["model", h] = get_state(mp / "states.nc")
            else:
                states["model", h] = runners["model", h].month(
                    index,
                    initial,
                    previous,
                    following,
                    mp,
                    completed_states=index in [1, 13],
                )
            diagnostics(cp)
            diagnostics(mp)
            if index in [1, 13]:
                ref = out / "numerical_verification" / h / str(BASELINE_MONTHS[index])
                if ref.exists():
                    item["grid"].require_compatible(read(ref / "execution.json"))
                if not ref.exists():
                    MonthlyRunner(
                        root,
                        context,
                        item,
                        h,
                        days=0.25,
                        configuration_path=CONFIG,
                        forcing_provider=forcing[h],
                    ).month(
                        index, initial, previous, following, ref, completed_states=True
                    )
                diagnostics(ref)
                name = f"half_quarter_{h}_{index}"
                result = comparison(
                    root, item, h, mp, ref, name, destination=DESTINATION
                )
                checks[name] = {
                    "passed": result["all_passed"],
                    "failures": result["failures"],
                    "largest": {
                        k: max(r[k] for r in result["rows"])
                        for k in ["rms_K", "p99_K", "maximum_K"]
                    },
                }
                progress = {
                    "checks": checks,
                    "all_completed_checks_pass": all(
                        c["passed"] for c in checks.values()
                    ),
                    "quarter_day_states_never_spliced": True,
                    "same_fresh_half_day_control_endpoints": True,
                }
                progress_path = out / f"numerical_progress_{name}.json"
                if progress_path.exists():
                    assert read(progress_path) == progress
                else:
                    save(progress_path, progress)
                if not result["all_passed"]:
                    save(
                        out / "acceptance.json",
                        {
                            "accepted": False,
                            "reason": "Bounded half-day versus quarter-day accuracy gate failed; production stopped; no policy change or additional long integration authorized",
                        },
                    )
                    raise RuntimeError("V03-B2 numerical accuracy gate failed")
            if index in [1, 13, 60]:
                with xr.open_dataset(mp / "tendencies.nc") as d:
                    for field, name in zip(
                        forcing[h](index), ["atmospheric_heating", "ekman_heating"]
                    ):
                        expected = shared_polar_tendency(
                            field * SCALE / item["data"]["H"],
                            item["data"]["area"],
                            item["data"]["H"],
                            item["data"]["latitude"],
                        )
                        actual = d[name].values
                        use = item["data"]["active"]
                        np.testing.assert_allclose(
                            actual[use], expected[use], atol=2e-14, rtol=2e-12
                        )
            print("V03-B2", h, index, BASELINE_MONTHS[index], flush=True)
    save(
        out / "numerical_acceptance.json",
        {
            "checks": checks,
            "all_completed_checks_pass": len(checks) == 4
            and all(c["passed"] for c in checks.values()),
            "quarter_day_states_never_spliced": True,
            "same_fresh_half_day_control_endpoints": True,
        },
    )
    save(
        out / "production_runtime.json",
        {
            "seconds_including_setup_and_bounded_checks": perf_counter() - started,
            "intervals": 60,
            "states": 61,
            "complete": True,
        },
    )
    return checks
