"""N03: one continuous opt-in N02-policy baseline and its same-policy control."""

import json
import os
import shutil
import subprocess
import tomllib
from pathlib import Path
from time import perf_counter

import numpy as np
import xarray as xr

from ssta_model.analysis.higher_order_coupling import roughness
from ssta_model.baseline_sst import configuration
from ssta_model.boundary_consistency import code_records, write_json
from ssta_model.core.higher_order_coupling import advance_month
from ssta_model.data.prepare import checksum
from ssta_model.data.preview_history import BASELINE_MONTHS
from ssta_model.higher_order_coupling import DESTINATION as N02
from ssta_model.higher_order_coupling import verify as verify_n02
from ssta_model.historical_transport import load_context, verify_records
from ssta_model.numerical_convergence import SolverSink, forcing, stepper
from ssta_model.pinned_experiments import verify_pinned

DESTINATION = "runs/scientific_analysis/n03_refined_baseline"
PACKAGE = "runs/pinned_experiments/n03_refined_baseline"
CONFIG = "configs/n03_refined_baseline.toml"


def settings(root):
    cfg = tomllib.loads((Path(root) / CONFIG).read_text())
    if (
        cfg["numerics"]
        != dict(
            implicit_method="crank_nicolson",
            splitting="ABA",
            maximum_coupling_days=3.0,
            cfl=0.25,
            cg_rtol=1e-14,
            maximum_cg_iterations=500,
            physical_maximum_W_m2=1e-6,
            physical_relative=1e-10,
            monthly_heat_relative=1e-8,
            stage_heat_relative=1e-10,
            threads=1,
        )
        or cfg["simulation"]["states"] != 61
        or cfg["simulation"]["integrations"] != 60
    ):
        raise ValueError("N03 approved numerical definition differs")
    return cfg


def prepare(root):
    root = Path(root)
    out = root / DESTINATION
    if out.exists() or (root / PACKAGE).exists():
        raise FileExistsError("N03 evidence exists; never overwrite or repeat it")
    verify_n02(root)
    cfg = settings(root)
    before = json.loads((root / N02 / "preservation_before.json").read_text())
    # Catalogue bytes intentionally gain N03 later; retain the exact earlier snapshot.
    catalogue_sha = before.pop("configs/pinned_experiments.toml")
    assert checksum(root / "configs/pinned_experiments.toml") == catalogue_sha
    before.update(
        {
            str(p.relative_to(root)): checksum(p)
            for p in (root / N02).rglob("*")
            if p.is_file()
        }
    )
    out.mkdir(parents=True, exist_ok=False)
    write_json(out / "preservation_before.json", before)
    shutil.copyfile(
        root / "configs/pinned_experiments.toml", out / "catalogue_before.toml"
    )
    write_json(
        out / "definition.json",
        {
            "configuration": cfg,
            "configuration_sha256": checksum(root / CONFIG),
            "physical_parameters": configuration(root)[1],
            "initial_main": subprocess.check_output(
                ["git", "rev-parse", "HEAD"], cwd=root, text=True
            ).strip(),
            "code_sha256": code_records(root),
            "N02_verified_before_execution": True,
            "original_catalogue_sha256": catalogue_sha,
            "monitoring": "Original N02 roughness and approximate high-mode projection; actual per-B-stage extrema/projection plus monthly roughness/gradients. Diagnose material ringing before publication; no clipping or method switch.",
        },
    )


def high_mode(s):
    """Same deterministic sparse power diagnostic as N02; not an exact eigenmode."""
    from scipy.sparse import diags

    g = s.geometry
    relaxation = g.area * s.gamma / s.rho_cp
    if s.additional_rate is not None:
        relaxation = relaxation + s.additional_mass_rate
    inv = 1 / np.sqrt(g.mass)
    operator = diags(inv) @ (g.matrix + diags(relaxation)) @ diags(inv)
    v = np.random.default_rng(0).normal(size=len(inv))
    v /= np.linalg.norm(v)
    for _ in range(40):
        v = operator @ v
        v /= np.linalg.norm(v)
    mode = inv * v
    return mode / abs(mode).max()


def integrate(root):
    root = Path(root)
    out = root / DESTINATION
    folder = root / PACKAGE
    definition = json.loads((out / "definition.json").read_text())
    if checksum(root / CONFIG) != definition["configuration_sha256"]:
        raise ValueError("N03 definition changed")
    if folder.exists():
        raise FileExistsError(
            "N03 run already started; diagnose existing evidence, never rerun"
        )
    if any(
        os.environ.get(k) != "1" for k in ["OPENBLAS_NUM_THREADS", "OMP_NUM_THREADS"]
    ):
        raise ValueError("Use the declared single-thread environment")
    context = load_context(root)
    p = configuration(root)[1]
    folder.mkdir(parents=True, exist_ok=False)
    (folder / "model").mkdir()
    shutil.copyfile(root / CONFIG, folder / "configuration.toml")
    write_json(
        folder / "execution.json",
        {
            "code_sha256": code_records(root),
            "definition_sha256": checksum(out / "definition.json"),
            "configuration_sha256": checksum(root / CONFIG),
            "engine": context["engine"],
            "threads": {
                k: os.environ[k] for k in ["OPENBLAS_NUM_THREADS", "OMP_NUM_THREADS"]
            },
        },
    )
    controls = {}
    timings = {}
    report = {}
    # Complete both controls before either main trajectory. Original control is read-only.
    for control in [True, False]:
        phase = "control" if control else "model"
        phase_started = perf_counter()
        for h, item in context["hemispheres"].items():
            label = f"{phase}_{h}"
            data = item["data"]
            sink = SolverSink(item, label)
            s = stepper(item, p, 1e-14, sink, control=control)
            s.method = "crank_nicolson"
            mode = high_mode(s)
            g = s.geometry
            mode_norm = float(np.sum(g.mass * mode**2))
            mode_records = []

            class Monitor:
                def __getattr__(self, name):
                    return getattr(s, name)

                def step(self, *args, **kwargs):
                    new, info = s.step(*args, **kwargs)
                    reduced = g.reduce(new, s.native_mass) / g.mass
                    mode_records.append(
                        {
                            "month": sink.month,
                            "implicit_stage": sink.month_step,
                            "high_mode_projection_K": float(
                                np.sum(g.mass * reduced * mode) / mode_norm
                            ),
                            "minimum_K": float(new[data["active"]].min()),
                            "maximum_K": float(new[data["active"]].max()),
                        }
                    )
                    return new, info

            state = data["initial"].copy()
            states = [state.copy()]
            budgets = []
            stages = []
            texture = []
            start = perf_counter()
            try:
                for i in range(1, 61):
                    sink.begin_month(BASELINE_MONTHS[i])
                    boundary = None if control else controls[h]
                    state, b = advance_month(
                        data,
                        Monitor(),
                        None if control else item["grid"],
                        state,
                        forcing(context, h, i),
                        BASELINE_MONTHS[i],
                        None if control else boundary[i - 1],
                        None if control else boundary[i],
                        scheme="c2",
                        max_days=3.0,
                        ekman=item["baseline"].ekman_mean_gradient_forcing.values[i],
                        stages=stages,
                    )
                    states.append(state.copy())
                    budgets.append(b)
                    r, m = roughness(state, item)
                    texture.append(
                        {
                            "month": str(BASELINE_MONTHS[i]),
                            "neighbour_contrast_rms_K": r,
                            "neighbour_contrast_maximum_K": m,
                            "minimum_K": float(state[data["active"]].min()),
                            "maximum_K": float(state[data["active"]].max()),
                        }
                    )
                    print(
                        f"{label}: {i}/60 {BASELINE_MONTHS[i]} heat={b['whole_step_relative_budget']:.3g}",
                        flush=True,
                    )
                elapsed_integration = perf_counter() - start
            except Exception as error:
                write_json(
                    folder / f"{label}_failure.json",
                    {"error": repr(error), "completed_months": len(budgets)},
                )
                raise
            finally:
                write_json(folder / f"{label}_solves.json", sink.records)
                write_json(folder / f"{label}_budgets.json", budgets)
                write_json(folder / f"{label}_stages.json", stages)
                write_json(folder / f"{label}_mode_monitor.json", mode_records)
                write_json(folder / f"{label}_texture.json", texture)
                array = np.array(states)
                ds = xr.Dataset(
                    {"sst_anomaly": (("time", "latitude", "longitude"), array)},
                    coords={
                        "time": (BASELINE_MONTHS[: len(array)] + 1).astype(
                            "datetime64[ns]"
                        ),
                        "month": ("time", BASELINE_MONTHS[: len(array)].astype(str)),
                        "latitude": data["latitude"],
                        "longitude": data["longitude"],
                    },
                    attrs={
                        "hemisphere": h,
                        "role": phase,
                        "implicit_method": "crank_nicolson",
                        "splitting": "ABA",
                        "max_coupling_days": 3.0,
                        "cg_rtol": 1e-14,
                    },
                )
                for k in ["H", "area", "active", "core"]:
                    ds[k] = (
                        ("latitude", "longitude"),
                        data[k].astype("i1") if k in ["active", "core"] else data[k],
                    )
                ds.sst_anomaly.attrs["units"] = "K"
                ds.H.attrs["units"] = "m"
                ds.area.attrs["units"] = "m2"
                ds.to_netcdf(
                    folder / "model" / f"{label}.nc",
                    encoding={k: {"zlib": True, "complevel": 4} for k in ds.data_vars},
                )
            report[label] = {
                "integration_seconds": elapsed_integration,
                "states": len(states),
            }
            if control:
                controls[h] = np.array(states)
        timings[phase] = perf_counter() - phase_started
    write_json(
        folder / "run_summary.json",
        {
            "phase_wall_seconds_including_output": timings,
            "hemispheres": report,
            "accepted": True,
            "continuous_months": 60,
        },
    )
    write_json(
        folder / "science_integrity.json",
        {
            str(p.relative_to(folder)): checksum(p)
            for p in folder.rglob("*")
            if p.is_file()
        },
    )
    print(json.dumps(timings), flush=True)


def verify(root):
    root = Path(root)
    out = root / DESTINATION
    folder = root / PACKAGE
    before = json.loads((out / "preservation_before.json").read_text())
    verify_records(root, before)
    verify_records(folder, json.loads((folder / "science_integrity.json").read_text()))
    context = load_context(root)
    max_heat = max_stage = max_phys = max_rel = max_cfl = source_error = 0.0
    count = 0
    for control in [True, False]:
        phase = "control" if control else "model"
        for h, item in context["hemispheres"].items():
            label = f"{phase}_{h}"
            data = item["data"]
            with xr.open_dataset(folder / "model" / f"{label}.nc") as ds:
                assert ds.sst_anomaly.dtype == np.dtype("f8") and ds.sizes["time"] == 61
                np.testing.assert_array_equal(
                    ds.time, (BASELINE_MONTHS + 1).astype("datetime64[ns]")
                )
                np.testing.assert_array_equal(ds.sst_anomaly[0], data["initial"])
                for k in ["H", "area", "active", "core", "latitude", "longitude"]:
                    np.testing.assert_array_equal(ds[k], data[k])
                assert np.isfinite(ds.sst_anomaly.values[:, data["active"]]).all()
                assert not np.isfinite(ds.sst_anomaly.values[:, ~data["active"]]).any()
            stages = json.loads((folder / f"{label}_stages.json").read_text())
            budgets = json.loads((folder / f"{label}_budgets.json").read_text())
            assert len(budgets) == 60
            events = json.loads((folder / f"{label}_solves.json").read_text())
            count += len(events)
            for e in events:
                assert not e["rejected"] and e["cg_status"] == 0
                max_phys = max(max_phys, e["physical_maximum_W_m2"])
                max_rel = max(max_rel, e["physical_norm_relative_residual"])
            for i, b in enumerate(budgets, 1):
                month = BASELINE_MONTHS[i]
                duration = float(
                    (
                        (month + 1).astype("datetime64[s]")
                        - month.astype("datetime64[s]")
                    )
                    / np.timedelta64(1, "s")
                )
                assert b["month"] == str(month)
                max_heat = max(max_heat, b["whole_step_relative_budget"])
                max_cfl = max(max_cfl, b["advection_max_absolute_face_CFL"])
                ss = [v for v in stages if v["month"] == str(month)]
                for kind in ["A", "B"]:
                    np.testing.assert_allclose(
                        sum(v["dt_seconds"] for v in ss if v["operator"] == kind),
                        0 if control and kind == "A" else duration,
                        rtol=1e-14,
                        atol=1e-8,
                    )
                max_stage = max(
                    max_stage, max(v["relative_budget_residual"] for v in ss)
                )
                for v in ss:
                    assert (
                        v["physical_offset_seconds"] >= 0
                        and v["physical_offset_seconds"] + v["dt_seconds"]
                        <= duration + 1e-7
                    )
                for key, field in [
                    ("atmospheric_forcing_J", forcing(context, h, i)),
                    (
                        "ekman_mean_gradient_J",
                        np.nan_to_num(
                            item["baseline"].ekman_mean_gradient_forcing.values[i],
                            nan=0,
                        ),
                    ),
                ]:
                    exact = duration * np.sum(
                        data["area"][data["active"]] * field[data["active"]]
                    )
                    norm = max(
                        duration
                        * np.sum(
                            abs(data["area"][data["active"]] * field[data["active"]])
                        ),
                        1.0,
                    )
                    source_error = max(source_error, abs(b[key] - exact) / norm)
    assert (
        max_heat <= 1e-8
        and max_stage <= 1e-10
        and max_phys <= 1e-6
        and max_rel <= 1e-10
        and max_cfl <= 0.25 + 1e-12
        and source_error <= 1e-12
    )
    if (folder / "integrity.json").exists():
        verify_pinned(folder / "display")
    if (out / "provenance.json").exists():
        verify_records(
            out, json.loads((out / "provenance.json").read_text())["products"]
        )
    return {
        "protected_original_files_unchanged": len(before),
        "states_per_trajectory": 61,
        "implicit_solves": count,
        "maximum_monthly_heat_relative": max_heat,
        "maximum_stage_heat_relative": max_stage,
        "maximum_physical_W_m2": max_phys,
        "maximum_physical_relative": max_rel,
        "maximum_CFL": max_cfl,
        "maximum_independent_source_energy_relative": source_error,
    }
