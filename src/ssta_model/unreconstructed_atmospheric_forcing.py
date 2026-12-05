"""V04-D: original ERA5 targets through the existing explicit monthly interface."""

import ast
import os
import resource
import shutil
import subprocess
import tomllib
from contextlib import ExitStack
from time import perf_counter

import numpy as np
import xarray as xr

from ssta_model.analysis.circulation import OMEGA, ekman_pumping
from ssta_model.analysis.forcing_characterization import apply, block_operator
from ssta_model.analysis.recovered_baseline import case_summary
from ssta_model.analysis.unreconstructed_forcing import (
    MonthlyFields,
    fixed_gradient_heating,
)
from ssta_model.analysis.variability import calendar_window
from ssta_model.argo_observations import write_dataset
from ssta_model.atmospheric_forcing_characterization import read, save
from ssta_model.boundary_consistency import code_records
from ssta_model.data.prepare import checksum
from ssta_model.expanded_annual_forcing import config as annual_config
from ssta_model.expanded_annual_forcing import setup
from ssta_model.expanded_seasonal_forcing import snapshot
from ssta_model.fixed_layer_baseline import MonthlyRunner, geometry_identity
from ssta_model.physics.ekman_mean_gradient import transport_heating
from ssta_model.prescribed_subsurface_experiment import DESTINATION as B_REFERENCE
from ssta_model.prescribed_subsurface_experiment import MONTHS, SubsurfaceSource
from ssta_model.prescribed_subsurface_experiment import provider as annual_provider
from ssta_model.zero_initialized_policy import comparison

CONFIG = "configs/v04d_unreconstructed_atmospheric_forcing.toml"
DESTINATION = "runs/scientific_analysis/v04d_unreconstructed_atmospheric_forcing"
REPORT = "docs/v04d_unreconstructed_atmospheric_forcing.md"
PRIOR = "runs/scientific_analysis/v04c_statistical_subsurface_memory"
SOURCES = [
    CONFIG,
    "src/ssta_model/unreconstructed_atmospheric_forcing.py",
    "src/ssta_model/analysis/unreconstructed_forcing.py",
    "src/ssta_model/analysis/unreconstructed_response.py",
    "experiments/run_v04d_unreconstructed_forcing.py",
    "tests/test_unreconstructed_forcing.py",
]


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
        raise FileExistsError("Preserve all original/partial V04-D evidence")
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
    cfg = config(root)
    other = root.parent / "globetest"
    save(out / "preservation_before.json", before)
    save(out / "external_inputs.json", read(root / PRIOR / "external_inputs.json"))
    save(
        out / "preflight.json",
        {
            "configuration": cfg,
            "prior_readonly_verification": verified,
            "estimates": cfg["output"],
            "comparison_storage_bytes_V04B": 2274234286,
            "source_storage_estimate_bytes": 200000000,
            "expected_total_bytes": 2600000000,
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
            "stop_policy": "Stop on any original physical guard or material bounded-accuracy failure. No changed thresholds, additional sensitivities or automatic promotion.",
        },
    )
    assert shutil.disk_usage(root).free > 2 * cfg["output"]["maximum_incremental_bytes"]
    archive(root, "preparation")
    return {"prepared": True, "preserved_records": len(before)}


def provider(root, h):
    path = root / DESTINATION / f"{h}_monthly_forcing.nc"
    with xr.open_dataset(path) as d:
        months = d.time.values.astype("datetime64[M]")
        turbulent, ekman, active = (
            d.turbulent.values,
            d.ekman.values,
            d.active.values.astype(bool),
        )
    np.testing.assert_array_equal(months, MONTHS[1:])
    return MonthlyFields(
        months,
        turbulent,
        ekman,
        active,
        {
            "representation": "unreconstructed_original_ERA5_targets",
            "source_path": str(path.relative_to(root)),
            "source_sha256": checksum(path),
            "source_months": months.astype(str).tolist(),
            "reference": "1979-01 through2026-10 calendar means; no experiment recentering",
        },
    )


def materialize(root):
    out = root / DESTINATION
    if (out / "source_started.json").exists():
        raise FileExistsError("Preserve completed/partial source preparation")
    archive(root, "source_preparation")
    started = perf_counter()
    save(out / "source_started.json", {"started": True})
    cfg = annual_config(root)
    other = root.parent / "globetest"
    regression = other / "backend/diagnostics/mslp_surface_regression"
    records, checks = {}, {}
    with ExitStack() as stack:

        def opened(path):
            records[str(path)] = checksum(path)
            return stack.enter_context(xr.open_dataset(path, cache=False))

        raw = opened(other / cfg["inputs"]["surface"])
        months = raw.valid_time.values.astype("datetime64[M]")
        calendar_window(months, "1979-01", 574)
        ii = calendar_window(months, "2008-02", 60)
        for var, unit, param in [
            ("avg_slhtf", "W m**-2", 235034),
            ("avg_ishf", "W m**-2", 235033),
            ("avg_iews", "N m**-2", 235041),
            ("avg_inss", "N m**-2", 235042),
        ]:
            assert raw[var].attrs["units"] == unit
            assert raw[var].attrs["GRIB_paramId"] == param
        for h, hemi in [
            ("north", "northern_hemisphere"),
            ("south", "southern_hemisphere"),
        ]:
            native = opened(
                root / f"data/processed/cnes_cls22_candidate/supplied_{h}_native.nc"
            )
            geo = opened(root / cfg["inputs"]["reference"] / f"{h}_geometry_initial.nc")
            ek = opened(root / cfg["inputs"]["ekman_cache"] / f"{h}_native.nc")
            climates = {
                name: opened(regression / hemi / "joint" / f"{name}.nc")
                for name in ["turbulent", "eastward_stress", "northward_stress"]
            }
            for climate_product in climates.values():
                assert climate_product.attrs["first_month"] == "1979-01"
                assert climate_product.attrs["last_month"] == "2026-10"
                assert climate_product.attrs["n_samples"] == 574
            mapping_path = root / cfg["inputs"]["preview_cache"] / f"{h}.npz"
            records[str(mapping_path)] = checksum(mapping_path)
            with np.load(mapping_path) as d:
                mapping = d["native_mapping"]
            area, active = native.area.values, native.active.values.astype(bool)
            wet = np.isfinite(ek.background_temperature.values)
            lat, lon = native.latitude.values, native.longitude.values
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
            shape = geo.area.shape
            ca, coarse_area = (
                geo.active.values.astype(bool).ravel(),
                geo.area.values.ravel(),
            )
            fields = {
                n: np.full((60, np.prod(shape)), np.nan) for n in ["turbulent", "ekman"]
            }
            annual = annual_provider(root, h)
            beta_coarse = {n: np.full((24, np.prod(shape)), np.nan) for n in fields}
            # Recover native original annual24 slopes by reference, not a refit.
            native_beta = opened(
                root
                / f"runs/scientific_analysis/v03b2_expanded_annual_forcing/coefficients/{h}_native.nc"
            )
            native_ids = native_beta.native_flat_index.values
            climate_error = conservation = projection_error = 0.0
            native_integrals = {n: np.zeros(60) for n in fields}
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
                    ids = np.unique(mapping[ys, xs][aa])
                    if not len(ids):
                        continue
                    ar = area[ys, xs]
                    op = block_operator(mapping[ys, xs], ar, aa, ids)
                    selection = {
                        "latitude": native.latitude.isel(latitude=ys),
                        "longitude": native.longitude.isel(longitude=xs),
                    }
                    values = {}
                    for name, vars in [
                        ("turbulent", ["avg_slhtf", "avg_ishf"]),
                        ("eastward_stress", ["avg_iews"]),
                        ("northward_stress", ["avg_inss"]),
                    ]:
                        climate = (
                            climates[name].monthly_climatology.sel(**selection).values
                        )
                        target = sum(
                            raw[v]
                            .isel(valid_time=ii)
                            .sel(**selection)
                            .values.astype(float)
                            for v in vars
                        )
                        values[name] = target - climate[months[ii].astype(int) % 12]
                        # Independent full-record reference check at a retained point
                        # per tile; no full-record/native anomaly cube or refit.
                        j, k = np.argwhere(aa)[0]
                        original = sum(
                            raw[v]
                            .sel(
                                latitude=selection["latitude"].values[j],
                                longitude=selection["longitude"].values[k],
                            )
                            .values.astype(float)
                            for v in vars
                        )
                        measured = np.array([original[m::12].mean() for m in range(12)])
                        climate_error = max(
                            climate_error, float(abs(measured - climate[:, j, k]).max())
                        )
                        np.testing.assert_allclose(
                            measured, climate[:, j, k], atol=2e-11, rtol=3e-13
                        )
                    values["ekman"] = fixed_gradient_heating(
                        values["eastward_stress"],
                        values["northward_stress"],
                        tx[ys, xs],
                        ty[ys, xs],
                        support[ys, xs],
                    )
                    packed = (
                        np.arange(ys.start, ys.stop)[:, None] * 1440
                        + np.arange(xs.start, xs.stop)[None]
                    )[aa]
                    positions = np.searchsorted(native_ids, packed)
                    np.testing.assert_array_equal(native_ids[positions], packed)
                    for name in fields:
                        q = values[name]
                        fields[name][:, ids] = apply(op, q, aa)
                        native_integrals[name] += np.sum(
                            np.where(aa, q * ar, 0), axis=(1, 2)
                        )
                        b = np.zeros((24, *aa.shape))
                        b[:, aa] = native_beta[name].isel(cell=positions).values
                        beta_coarse[name][:, ids] = apply(op, b, aa)
                    # The first two Ekman outputs are pointwise linear in stress;
                    # validate against the original formula independently.
                    f = 2 * OMEGA * np.sin(np.deg2rad(lat[ys]))[:, None]
                    with np.errstate(invalid="ignore", divide="ignore"):
                        direct = -3990 * (
                            values["northward_stress"]
                            / f
                            * ek.gradient_east.values[ys, xs]
                            - values["eastward_stress"]
                            / f
                            * ek.gradient_north.values[ys, xs]
                        )
                    direct = np.where(support[ys, xs], direct, 0.0)
                    np.testing.assert_allclose(
                        values["ekman"][:, aa], direct[:, aa], atol=2e-11, rtol=2e-12
                    )
                print("V04-D sources", h, y0, flush=True)
            for name in fields:
                coarse_integral = np.nansum(fields[name] * coarse_area, axis=1)
                scale = np.maximum(np.abs(native_integrals[name]), 1.0)
                conservation = max(
                    conservation,
                    float(
                        np.max(abs(coarse_integral - native_integrals[name]) / scale)
                    ),
                )
                np.testing.assert_allclose(
                    coarse_integral, native_integrals[name], rtol=2e-11, atol=1.0
                )
                expected = getattr(annual, name).reshape(24, -1)
                projection_error = max(
                    projection_error,
                    float(np.max(abs(beta_coarse[name][:, ca] - expected[:, ca]))),
                )
                np.testing.assert_allclose(
                    beta_coarse[name][:, ca], expected[:, ca], atol=2e-10, rtol=2e-12
                )
            write_dataset(
                xr.Dataset(
                    {
                        n: (("time", "latitude", "longitude"), v.reshape(60, *shape))
                        for n, v in fields.items()
                    }
                    | {"active": (("latitude", "longitude"), ca.reshape(shape))},
                    coords={
                        "time": months[ii].astype("datetime64[ns]"),
                        "latitude": geo.latitude.values,
                        "longitude": geo.longitude.values,
                    },
                    attrs={
                        "units": "W m-2; downward-positive turbulent, positive-warming fixed-gradient Ekman",
                        "climatology": "Original saved574-month1979-01 through2026-10 calendar climatologies; no period recentering",
                        "representation": "Original statistical targets; no radiation, feedback correction or evolving-gradient heating",
                        "geometry_reference": str(
                            (
                                root
                                / cfg["inputs"]["reference"]
                                / f"{h}_geometry_initial.nc"
                            ).relative_to(root)
                        ),
                    },
                ),
                out / f"{h}_monthly_forcing.nc",
            )
            checks[h] = {
                "calendar_climate_point_max_difference": climate_error,
                "native_coarse_signed_heat_relative_error": conservation,
                "annual24_native_runtime_max_coefficient_error": projection_error,
                "native_heating_support_cells": int(support.sum()),
                "source_months": months[ii].astype(str),
                "finite_active": bool(
                    all(np.isfinite(v[:, ca]).all() for v in fields.values())
                ),
                "native_signed_heat_W": native_integrals,
            }
    save(out / "forcing_inputs.json", records)
    save(
        out / "source_verification.json",
        {
            "passed": True,
            "hemispheres": checks,
            "same_V03A_B_statistical_targets": True,
            "B1_source_reference": str(
                (root / B_REFERENCE / "model_grid_subsurface_source.nc").relative_to(
                    root
                )
            ),
            "B1_source_sha256": checksum(
                root / B_REFERENCE / "model_grid_subsurface_source.nc"
            ),
            "source_seconds": perf_counter() - started,
            "peak_rss_bytes": resource.getrusage(resource.RUSAGE_SELF).ru_maxrss,
        },
    )
    return read(out / "source_verification.json")


def production(root):
    assert all(
        os.environ.get(k) == "1" for k in ["OPENBLAS_NUM_THREADS", "OMP_NUM_THREADS"]
    )
    out = root / DESTINATION
    if (out / "production_started.json").exists():
        raise FileExistsError(
            "Preserve prior production; diagnose before explicit recovery"
        )
    assert read(out / "source_verification.json")["passed"]
    source_bytes = sum(p.stat().st_size for p in out.rglob("*") if p.is_file())
    assert source_bytes < 400000000
    archive(root, "production")
    started = perf_counter()
    context, items = setup(root)
    save(
        out / "production_started.json",
        {"started": True, "source_bytes_before_production": source_bytes},
    )
    save(
        out / "definition.json",
        {
            "configuration": config(root),
            "geometry_identity": {
                h: geometry_identity(item) for h, item in items.items()
            },
            "B1_source_sha256": checksum(
                root / B_REFERENCE / "model_grid_subsurface_source.nc"
            ),
            "control": "Fresh raw-ERA5 no-advection/no-obduction, shared physical-time boundary interpolation for D0/D1",
            "initialization": "All three exactly zero at2008-02-01; no earlier boundary history reused",
        },
    )
    states, runners, checks = {}, {}, {}
    providers = {h: provider(root, h) for h in items}
    for h, item in items.items():
        data = item["data"]
        zero = np.where(data["active"], 0.0, np.nan)
        write_dataset(
            xr.Dataset(
                {"temperature_anomaly": (("latitude", "longitude"), zero)},
                coords={"latitude": data["latitude"], "longitude": data["longitude"]},
                attrs={"time": "2008-02-01T00:00:00", "units": "K"},
            ),
            out / f"initial_{h}.nc",
        )
        for phase in ["control", "D0", "D1"]:
            runners[phase, h] = MonthlyRunner(
                root,
                context,
                item,
                h,
                control=phase == "control",
                days=0.5,
                configuration_path=CONFIG,
                forcing_provider=providers[h],
                months=MONTHS,
                prescribed_source_provider=None
                if phase == "control"
                else SubsurfaceSource(root, h, item, phase == "D1"),
            )
            states[phase, h] = zero.copy()
    timings = {p: 0.0 for p in ["control", "D0", "D1", "quarter_day_checks"]}
    for index in range(1, 61):
        for h, item in items.items():
            previous = states["control", h]
            folder = out / "control" / h / str(MONTHS[index])
            tic = perf_counter()
            following = runners["control", h].month(index, previous, None, None, folder)
            timings["control"] += perf_counter() - tic
            case_summary(folder)
            states["control", h] = following
            for phase in ["D0", "D1"]:
                initial = states[phase, h]
                folder = out / phase / h / str(MONTHS[index])
                tic = perf_counter()
                states[phase, h] = runners[phase, h].month(
                    index,
                    initial,
                    previous,
                    following,
                    folder,
                    completed_states=index in [1, 13],
                )
                timings[phase] += perf_counter() - tic
                case_summary(folder)
                if index in [1, 13]:
                    ref = (
                        out / "numerical_verification" / phase / h / str(MONTHS[index])
                    )
                    runner = MonthlyRunner(
                        root,
                        context,
                        item,
                        h,
                        days=0.25,
                        configuration_path=CONFIG,
                        forcing_provider=providers[h],
                        months=MONTHS,
                        prescribed_source_provider=SubsurfaceSource(
                            root, h, item, phase == "D1"
                        ),
                    )
                    tic = perf_counter()
                    runner.month(
                        index, initial, previous, following, ref, completed_states=True
                    )
                    timings["quarter_day_checks"] += perf_counter() - tic
                    case_summary(ref)
                    name = f"half_quarter_{phase}_{h}_{index}"
                    result = comparison(
                        root, item, h, folder, ref, name, destination=DESTINATION
                    )
                    checks[name] = {
                        "passed": result["all_passed"],
                        "failures": result["failures"],
                        "largest": {
                            k: max(v[k] for v in result["rows"])
                            for k in ["rms_K", "p99_K", "maximum_K"]
                        },
                    }
                    save(out / f"numerical_progress_{name}.json", checks[name])
                    if not result["all_passed"]:
                        save(
                            out / "acceptance.json",
                            {
                                "accepted": False,
                                "failed_gate": name,
                                "reason": "Original numerical thresholds failed; production stopped without changing physics or tolerance",
                            },
                        )
                        raise RuntimeError(f"V04-D numerical acceptance failed: {name}")
            print("V04-D completed", h, index, MONTHS[index], flush=True)
    save(
        out / "numerical_acceptance.json",
        {
            "all_passed": len(checks) == 8
            and all(v["passed"] for v in checks.values()),
            "checks": checks,
            "same_fresh_control": True,
            "reference_states_not_spliced": True,
        },
    )
    save(
        out / "monthly_state_index.json",
        {
            f"{phase}_{h}": [
                {
                    "time": "2008-02-01T00:00:00",
                    "path": str((out / f"initial_{h}.nc").relative_to(root)),
                }
            ]
            + [
                {
                    "time": str((month + 1).astype("datetime64[s]")),
                    "path": str(
                        (out / phase / h / str(month) / "states.nc").relative_to(root)
                    ),
                    "selection": "last completed endpoint",
                }
                for month in MONTHS[1:]
            ]
            for phase in ["control", "D0", "D1"]
            for h in items
        },
    )
    save(
        out / "production_runtime.json",
        {
            "complete": True,
            "seconds_including_setup_checks_output": perf_counter() - started,
            "timings_seconds": timings,
            "trajectories": ["control", "D0", "D1"],
            "monthly_intervals": 60,
            "states_each": 61,
        },
    )
    return read(out / "production_runtime.json")
