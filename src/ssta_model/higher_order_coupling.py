"""N02 controlled gate, screening and selectively refined offline experiments."""

import json
import os
import resource
import subprocess
import sys
import tomllib
from pathlib import Path
from time import perf_counter

import numpy as np
import xarray as xr

from ssta_model.baseline_sst import configuration
from ssta_model.boundary_consistency import code_records, write_json
from ssta_model.core.higher_order_coupling import SCHEMES, advance_month
from ssta_model.data.prepare import checksum
from ssta_model.data.preview_history import BASELINE_MONTHS
from ssta_model.historical_transport import load_context, verify_records
from ssta_model.numerical_convergence import (
    DESTINATION as N01,
)
from ssta_model.numerical_convergence import (
    SolverSink,
    forcing,
    stepper,
)
from ssta_model.numerical_convergence import (
    integrate_window as legacy_window,
)
from ssta_model.numerical_convergence import (
    verify as verify_n01,
)

DESTINATION = "runs/scientific_analysis/n02_higher_order_coupling"
CONFIG = "configs/n02_higher_order_coupling.toml"


def settings(root):
    return tomllib.loads((Path(root) / CONFIG).read_text())


def prepare(root):
    root = Path(root)
    output = root / DESTINATION
    if output.exists():
        raise FileExistsError("N02 evidence exists; no overwrite")
    print("Verifying N01 and original scientific evidence", flush=True)
    verify_n01(root)
    before = json.loads((root / N01 / "preservation_before.json").read_text())
    before.update(
        {
            str(p.relative_to(root)): checksum(p)
            for p in (root / N01).rglob("*")
            if p.is_file()
        }
    )
    before["configs/pinned_experiments.toml"] = checksum(
        root / "configs/pinned_experiments.toml"
    )
    context = load_context(root)
    p = configuration(root)[1]
    references = {}
    for h, item in context["hemispheres"].items():
        for first in [1, 3, 51]:
            for days in [3.0, 1.0, 0.5, 0.25]:
                path = root / N01 / f"trajectories/main_{h}_{first}_{days}.nc"
                with xr.open_dataset(path) as ds:
                    np.testing.assert_array_equal(
                        ds.sst_anomaly.values[0],
                        item["baseline"].sst_anomaly.values[first - 1],
                    )
                    np.testing.assert_array_equal(ds.latitude, item["data"]["latitude"])
                    np.testing.assert_array_equal(
                        ds.longitude, item["data"]["longitude"]
                    )
                    np.testing.assert_array_equal(
                        ds.time,
                        (BASELINE_MONTHS[first - 1 : first + 2] + 1).astype(
                            "datetime64[ns]"
                        ),
                    )
                    resolved = json.loads(ds.attrs["parameters_json"])
                    for key in [
                        "gamma_w_m2_k",
                        "kappa_m2_s",
                        "rho_kg_m3",
                        "cp_j_kg_k",
                        "ekman_forcing",
                        "cfl",
                        "advection",
                        "obduction",
                    ]:
                        if resolved[key] != p[key]:
                            raise ValueError("N01 physical reference differs")
                    if (
                        ds.sst_anomaly.dtype != np.dtype("f8")
                        or ds.attrs["cg_rtol"] != 1e-14
                    ):
                        raise ValueError("N01 reference precision/solver differs")
                references[str(path.relative_to(root))] = checksum(path)
    output.mkdir(parents=True, exist_ok=False)
    write_json(output / "preservation_before.json", before)
    write_json(
        output / "definition.json",
        {
            "configuration": settings(root),
            "configuration_sha256": checksum(root / CONFIG),
            "initial_main": "6305283661d034938461002d7b00e9eb11d1c540",
            "code_sha256": code_records(root),
            "physical_parameters": p,
            "N01_reference_compatibility": "Exact inputs, float64, calendars, warm starts and frozen original controls verified; no N01 reference regenerated",
            "reference_records": references,
            "reference_status": "Quarter-day BE/Lie is finite; first-window eighth-day assessment planned before accuracy claims",
        },
    )


def gate(root, *, final=False):
    root = Path(root)
    output = root / DESTINATION
    command = [
        sys.executable,
        "-m",
        "pytest",
        "tests/test_higher_order_coupling.py",
        "tests/test_solver_diagnostics.py",
        "tests/test_horizontal_diffusion.py",
        "-q",
    ]
    run = subprocess.run(command, cwd=root, text=True, capture_output=True, check=False)
    gate_name = "controlled_gate.json"
    if final:
        previous = sorted(output.glob("controlled_gate_final*.json"))
        gate_name = (
            "controlled_gate_final.json"
            if not previous
            else f"controlled_gate_final_{len(previous) + 1:02d}.json"
        )
    write_json(
        output / gate_name,
        {
            "command": command,
            "returncode": run.returncode,
            "passed": run.returncode == 0,
            "stdout": run.stdout,
            "stderr": run.stderr,
            "code_sha256": code_records(root),
            "test_sha256": checksum(root / "tests/test_higher_order_coupling.py"),
        },
    )
    print(run.stdout, flush=True)
    if run.returncode:
        raise RuntimeError("N02 controlled gate failed; no real trajectories permitted")


def require_gate(root):
    output = root / DESTINATION
    definition = json.loads((output / "definition.json").read_text())
    final_gates = sorted(output.glob("controlled_gate_final*.json"))
    gate_path = final_gates[-1] if final_gates else output / "controlled_gate.json"
    report = json.loads(gate_path.read_text())
    if not report["passed"] or definition["configuration_sha256"] != checksum(
        root / CONFIG
    ):
        raise ValueError("N02 numerical gate/definition invalid")
    for name in [
        "src/ssta_model/core/diffusion.py",
        "src/ssta_model/core/higher_order_coupling.py",
    ]:
        if report["code_sha256"][name] != checksum(root / name):
            raise ValueError("Controlled numerical kernel changed after gate")
    verify_records(root, json.loads((output / "preservation_before.json").read_text()))


def window(
    context,
    p,
    h,
    first,
    days,
    scheme,
    label,
    *,
    control=False,
    boundaries=None,
    diagnostics=True,
):
    item = context["hemispheres"][h]
    data = item["data"]
    sink = SolverSink(item, label) if diagnostics else None
    s = stepper(item, p, 1e-14, sink, control=control)
    s.method = SCHEMES[scheme][0]
    source = (
        item["baseline"].control_boundary if control else item["baseline"].sst_anomaly
    )
    state = source.values[first - 1].copy()
    states = [state.copy()]
    budgets = []
    stages = []
    adv = []
    started = perf_counter()
    try:
        for i in range(first, first + 2):
            if sink is not None:
                sink.begin_month(BASELINE_MONTHS[i])
            previous = (
                item["baseline"].control_boundary.values[i - 1]
                if boundaries is None
                else boundaries[i - first]
            )
            following = (
                item["baseline"].control_boundary.values[i]
                if boundaries is None
                else boundaries[i - first + 1]
            )
            state, b = advance_month(
                data,
                s,
                None if control else item["grid"],
                state,
                forcing(context, h, i),
                BASELINE_MONTHS[i],
                previous,
                following,
                scheme=scheme,
                max_days=days,
                ekman=item["baseline"].ekman_mean_gradient_forcing.values[i],
                stages=stages if diagnostics else None,
                advection_diagnostics=adv.append if diagnostics else None,
            )
            states.append(state.copy())
            budgets.append(b)
    except RuntimeError as error:
        return (
            None,
            budgets,
            stages,
            [] if sink is None else sink.records,
            {
                "accepted": False,
                "error": str(error),
                "label": label,
                "wall_seconds": perf_counter() - started,
            },
        )
    wall = perf_counter() - started
    solves = [] if sink is None else sink.records
    for record in solves:
        # N01's sink counts implicit solves; B-A-B has two per coupling interval.
        index = record.pop("coupling_step") - 1
        per = 2 if SCHEMES[scheme][1] == "BAB" else 1
        delta = record["dt_seconds"] * per
        record.update(
            implicit_stage_index=index + 1,
            coupling_index=index // per + 1,
            physical_offset_seconds=(index // per) * delta
            + (delta / 2 if per == 2 and index % 2 else 0),
        )
    performance = {
        "accepted": True,
        "label": label,
        "scheme": scheme,
        "days": days,
        "control": control,
        "diagnostics": diagnostics,
        "wall_seconds": wall,
        "implicit_seconds": sum(v["wall_seconds"] for v in solves),
        "matrix_setup_seconds": sum(v["matrix_setup_seconds"] for v in solves),
        "diagnostics_seconds": sum(v["diagnostics_seconds"] for v in solves),
        "advection_seconds": sum(v["wall_seconds"] for v in adv),
        "coupling_intervals": sum(v["coupling_pieces"] for v in budgets),
        "implicit_solves": sum(v["implicit_stages"] for v in budgets),
        "advection_substeps": sum(v["advection_substeps"] for v in budgets),
        "mean_cg_iterations": float(np.mean([v["iterations"] for v in solves]))
        if solves
        else None,
        "maximum_cg_iterations": max((v["iterations"] for v in solves), default=None),
        "failed_solves": 0,
        "retries": 0,
        "peak_process_RSS_bytes": resource.getrusage(resource.RUSAGE_SELF).ru_maxrss,
    }
    return np.array(states), budgets, stages, solves, performance


def save_window(root, context, p, h, first, days, scheme, folder, label, **kwargs):
    state, budgets, stages, solves, performance = window(
        context, p, h, first, days, scheme, label, **kwargs
    )
    write_json(folder / f"{label}_budgets.json", budgets)
    write_json(folder / f"{label}_stages.json", stages)
    write_json(folder / f"{label}_solves.json", solves)
    write_json(folder / f"{label}_performance.json", performance)
    if state is not None:
        data = context["hemispheres"][h]["data"]
        resolved = {
            **p,
            "mode": "n02_bounded",
            "scheme": scheme,
            "implicit_method": SCHEMES[scheme][0],
            "composition": SCHEMES[scheme][1],
            "start_month": str(BASELINE_MONTHS[first - 1]),
            "end_month": str(BASELINE_MONTHS[first + 1]),
            "max_coupling_days": days,
            "cg_rtol": 1e-14,
            "advection": not kwargs.get("control", False),
            "obduction": not kwargs.get("control", False),
            "boundary": "same-policy bounded control"
            if kwargs.get("boundaries") is not None
            else "frozen original float64 control, interpolated at actual physical RK stage times",
        }
        ds = xr.Dataset(
            {"sst_anomaly": (("time", "latitude", "longitude"), state)},
            coords={
                "time": (BASELINE_MONTHS[first - 1 : first + 2] + 1).astype(
                    "datetime64[ns]"
                ),
                "month": ("time", BASELINE_MONTHS[first - 1 : first + 2].astype(str)),
                "latitude": data["latitude"],
                "longitude": data["longitude"],
            },
            attrs={
                "parameters_json": json.dumps(resolved),
                "label": label,
                "first_index": first,
                "hemisphere": h,
                "interpretation": "Two-month warm start; not a continuous refined historical trajectory",
            },
        )
        ds.sst_anomaly.attrs["units"] = "K"
        ds.to_netcdf(
            folder / f"{label}.nc",
            encoding={"sst_anomaly": {"zlib": True, "complevel": 4}},
        )
    print(label, performance["accepted"], performance["wall_seconds"], flush=True)
    return state, performance


def screen(root):
    root = Path(root)
    require_gate(root)
    out = root / DESTINATION
    folder = out / "screen"
    folder.mkdir(exist_ok=False)
    write_json(
        folder / "execution.json",
        {
            "code_sha256": code_records(root),
            "configuration_sha256": checksum(root / CONFIG),
            "threads": {
                k: os.environ.get(k)
                for k in ["OPENBLAS_NUM_THREADS", "OMP_NUM_THREADS"]
            },
        },
    )
    context = load_context(root)
    p = configuration(root)[1]
    cfg = settings(root)
    for scheme in cfg["screen"]["schemes"]:
        for h in ["north", "south"]:
            for first in cfg["screen"]["first_indices"]:
                for days in cfg["screen"]["coupling_days"]:
                    save_window(
                        root,
                        context,
                        p,
                        h,
                        first,
                        days,
                        scheme,
                        folder,
                        f"{scheme}_{h}_{first}_{days}",
                    )
    write_json(
        folder / "provenance.json",
        {"products": {p.name: checksum(p) for p in folder.iterdir() if p.is_file()}},
    )


def reference(root):
    root = Path(root)
    require_gate(root)
    out = root / DESTINATION
    folder = out / "reference"
    folder.mkdir(exist_ok=False)
    context = load_context(root)
    p = configuration(root)[1]
    for h, item in context["hemispheres"].items():
        label = f"be_lie_{h}_1_0.125"
        state, budgets, solves, performance = legacy_window(
            context, p, h, 1, 0.125, 1e-14, label
        )
        write_json(folder / f"{label}_budgets.json", budgets)
        write_json(folder / f"{label}_solves.json", solves)
        write_json(folder / f"{label}_performance.json", performance)
        if state is not None:
            data = item["data"]
            ds = xr.Dataset(
                {"sst_anomaly": (("time", "latitude", "longitude"), state)},
                coords={
                    "time": (BASELINE_MONTHS[:3] + 1).astype("datetime64[ns]"),
                    "month": ("time", BASELINE_MONTHS[:3].astype(str)),
                    "latitude": data["latitude"],
                    "longitude": data["longitude"],
                },
                attrs={
                    "maximum_coupling_days": 0.125,
                    "cg_rtol": 1e-14,
                    "boundary": "frozen original control",
                },
            )
            ds.sst_anomaly.attrs["units"] = "K"
            ds.to_netcdf(
                folder / f"{label}.nc",
                encoding={"sst_anomaly": {"zlib": True, "complevel": 4}},
            )
        print(label, performance["accepted"], flush=True)
    write_json(
        folder / "provenance.json",
        {
            "code_sha256": code_records(root),
            "products": {p.name: checksum(p) for p in folder.iterdir() if p.is_file()},
        },
    )


def refine(root):
    root = Path(root)
    require_gate(root)
    out = root / DESTINATION
    choice = json.loads((out / "screen_assessment/selection.json").read_text())
    folder = out / "refinement"
    folder.mkdir(exist_ok=False)
    write_json(
        folder / "execution.json",
        {
            "selection_sha256": checksum(out / "screen_assessment/selection.json"),
            "code_sha256": code_records(root),
        },
    )
    context = load_context(root)
    p = configuration(root)[1]
    for scheme in choice["refined_schemes"]:
        for h in ["north", "south"]:
            for first in [1, 3, 51]:
                for days in [0.5, 0.25]:
                    save_window(
                        root,
                        context,
                        p,
                        h,
                        first,
                        days,
                        scheme,
                        folder,
                        f"{scheme}_{h}_{first}_{days}",
                    )
    write_json(
        folder / "provenance.json",
        {"products": {p.name: checksum(p) for p in folder.iterdir() if p.is_file()}},
    )


def controlled(root):
    """Retain analytical amplification and manufactured matrix-splitting results."""
    from scipy.linalg import expm

    from ssta_model.analysis.transport_tendencies import write_csv
    from ssta_model.core.higher_order_coupling import schedule

    root = Path(root)
    out = root / DESTINATION / "controlled"
    out.mkdir(exist_ok=False)
    rows = []
    for z in np.r_[np.linspace(0, 4, 81), np.geomspace(4.1, 1000, 80)]:
        rows.append(
            {
                "z": float(z),
                "exact": float(np.exp(-z)),
                "BE": float(1 / (1 + z)),
                "CN": float((1 - z / 2) / (1 + z / 2)),
                "CN_two_halves": float(((1 - z / 4) / (1 + z / 4)) ** 2),
            }
        )
    write_csv(out / "amplification.csv", rows)
    a = np.array([[-0.5, 0.5], [0.5, -0.5]])
    b = np.diag([-0.2, -1.0])
    q = np.array([0.1, 0.2])
    initial = np.array([1.0, -0.5])
    augmented = np.zeros((3, 3))
    augmented[:2, :2] = a + b
    augmented[:2, 2] = q
    exact = (expm(augmented) @ np.r_[initial, 1])[:2]
    results = []
    for scheme, (method, order) in SCHEMES.items():
        for n in [4, 8, 16, 32, 64, 128]:
            state = initial.copy()
            dt = 1 / n
            for k in range(n):
                for kind, delta, _ in schedule(order, dt, k * dt):
                    if kind == "B":
                        theta = 1.0 if method == "backward_euler" else 0.5
                        state = np.linalg.solve(
                            np.eye(2) - theta * delta * b,
                            (np.eye(2) + (1 - theta) * delta * b) @ state + delta * q,
                        )
                    else:
                        first = state + delta * (a @ state)
                        state = 0.5 * state + 0.5 * (first + delta * (a @ first))
            results.append(
                {
                    "scheme": scheme,
                    "intervals": n,
                    "dt": dt,
                    "rms_error": float(np.sqrt(np.mean((state - exact) ** 2))),
                    "maximum_error": float(abs(state - exact).max()),
                    "model": "Dimensionless manufactured affine linear transport/relaxation; independent augmented exponential reference; no ocean parameters",
                }
            )
    write_csv(out / "manufactured_orders.csv", results)
    write_json(
        out / "provenance.json",
        {
            "test_gate_sha256": checksum(root / DESTINATION / "controlled_gate.json"),
            "products": {p.name: checksum(p) for p in out.iterdir() if p.is_file()},
        },
    )


def stiffness(root):
    """Actual sparse operator bounds and isolated, unforced dissipative tests."""
    from ssta_model.analysis.higher_order_coupling import roughness
    from ssta_model.analysis.transport_tendencies import write_csv

    root = Path(root)
    require_gate(root)
    out = root / DESTINATION / "stiffness"
    out.mkdir(exist_ok=False)
    context = load_context(root)
    p = configuration(root)[1]
    rows = []
    bounds = {}
    failures = []
    for h, item in context["hemispheres"].items():
        base = stepper(item, p, 1e-14, None)
        g = base.geometry
        relax = g.area * base.gamma / base.rho_cp + base.additional_mass_rate
        inverse = 1 / np.sqrt(g.mass)

        def apply(v):
            t = inverse * v
            return inverse * (g.exchange(t) + relax * t)

        v = np.random.default_rng(0).normal(size=len(g.mass))
        v /= np.linalg.norm(v)
        for _ in range(40):
            v = apply(v)
            v /= np.linalg.norm(v)
        rayleigh = float(v @ apply(v))
        eigen_residual = float(np.linalg.norm(apply(v) - rayleigh * v) / rayleigh)
        upper = float(np.max((2 * g.matrix.diagonal() + relax) / g.mass))
        diagonal = (g.matrix.diagonal() + relax) / g.mass
        high = inverse * v
        high /= abs(high).max()
        baseline = (
            g.reduce(item["baseline"].sst_anomaly.values[0], base.native_mass) / g.mass
        )
        bounds[h] = {
            "power_iterations": 40,
            "spectral_Rayleigh_s_1": rayleigh,
            "spectral_relative_residual": eigen_residual,
            "conservative_spectral_upper_s_1": upper,
            "maximum_local_diagonal_rate_s_1": float(diagonal.max()),
            "maximum_local_relaxation_rate_s_1": float(np.max(relax / g.mass)),
            "CN_diagonal_z_exceeds_2_area_fraction_at_3_days": float(
                np.sum(g.area[diagonal * 3 * 86400 > 2]) / g.area.sum()
            ),
            "CN_diagonal_z_exceeds_2_area_fraction_at_1_day": float(
                np.sum(g.area[diagonal * 86400 > 2]) / g.area.sum()
            ),
            "interpretation": "Local diagonal is not an eigenvalue; Rayleigh quotient is an approximate sparse estimate with residual, upper bound is conservative",
        }
        for seed_name, initial in [
            ("baseline_initial", baseline),
            ("approximate_high_mode", high),
        ]:
            for method, halves in [
                ("backward_euler", 1),
                ("crank_nicolson", 1),
                ("crank_nicolson", 2),
            ]:
                for days in [3.0, 1.0]:
                    label = f"{h}_{seed_name}_{method}_{halves}_{days}"
                    sink = SolverSink(item, label)
                    sink.begin_month("isolated_unforced")
                    s = stepper(item, p, 1e-14, sink)
                    s.method = method
                    state = g.expand(initial)
                    initial_energy = float(np.sum(g.mass * initial**2))
                    previous_energy = initial_energy
                    for k in range(9):
                        reduced = g.reduce(state, s.native_mass) / g.mass
                        energy = float(np.sum(g.mass * reduced**2))
                        contrast, _ = roughness(state, item)
                        rows.append(
                            {
                                "hemisphere": h,
                                "seed": seed_name,
                                "method": method,
                                "implicit_stages_per_interval": halves,
                                "days": days,
                                "interval": k,
                                "energy_ratio": energy / initial_energy,
                                "initial_mode_projection": float(
                                    np.sum(g.mass * reduced * initial) / initial_energy
                                ),
                                "maximum_abs_K": float(abs(reduced).max()),
                                "neighbor_contrast_rms_K": contrast,
                                "energy_increased": energy
                                > previous_energy * (1 + 1e-12),
                            }
                        )
                        previous_energy = energy
                        if k == 8:
                            break
                        try:
                            for _ in range(halves):
                                state, _ = s.step(
                                    state, np.zeros(g.shape), days * 86400 / halves
                                )
                        except RuntimeError as error:
                            failures.append(
                                {"label": label, "interval": k, "error": str(error)}
                            )
                            break
                    write_json(out / f"{label}_solves.json", sink.records)
    write_csv(out / "unforced_modes.csv", rows)
    write_json(out / "operator_bounds.json", bounds)
    write_json(out / "failures.json", failures)
    write_json(
        out / "provenance.json",
        {
            "code_sha256": code_records(root),
            "products": {p.name: checksum(p) for p in out.iterdir() if p.is_file()},
        },
    )


def control(root):
    """One selected same-policy control and end-to-end bounded comparison."""
    root = Path(root)
    require_gate(root)
    out = root / DESTINATION
    selected = json.loads(
        (out / "refined_assessment/policy_selection.json").read_text()
    )["selected_control_policy"]
    scheme, days = selected["scheme"], selected["days"]
    folder = out / "control"
    folder.mkdir(exist_ok=False)
    write_json(
        folder / "definition.json",
        {
            "policy": selected,
            "code_sha256": code_records(root),
            "separation": "Principal main runs retain original control; these additional early-window runs change only numerical control policy",
        },
    )
    context = load_context(root)
    p = configuration(root)[1]
    for h in ["north", "south"]:
        state, perf = save_window(
            root,
            context,
            p,
            h,
            1,
            days,
            scheme,
            folder,
            f"control_{scheme}_{h}_1_{days}",
            control=True,
        )
        if state is not None:
            save_window(
                root,
                context,
                p,
                h,
                1,
                days,
                scheme,
                folder,
                f"end_to_end_{scheme}_{h}_1_{days}",
                boundaries=state,
            )
    write_json(
        folder / "provenance.json",
        {"products": {p.name: checksum(p) for p in folder.iterdir() if p.is_file()}},
    )


def benchmark(root):
    """Paired production-style timings; no scalar/stage diagnostic overhead."""
    from ssta_model.analysis.higher_order_coupling import read
    from ssta_model.core.preview import advance_month as legacy_month

    root = Path(root)
    require_gate(root)
    out = root / DESTINATION
    selected = json.loads(
        (out / "refined_assessment/policy_selection.json").read_text()
    )["selected_control_policy"]
    scheme, days = selected["scheme"], selected["days"]
    folder = out / "production_timing"
    folder.mkdir(exist_ok=False)
    context = load_context(root)
    p = configuration(root)[1]
    records = []
    for repeat in [1, 2]:
        for h, item in context["hemispheres"].items():
            s = stepper(item, p, 1e-14, None)
            state = item["baseline"].sst_anomaly.values[0].copy()
            states = [state.copy()]
            start = perf_counter()
            for i in [1, 2]:
                state, _ = legacy_month(
                    item["data"],
                    s,
                    item["grid"],
                    state,
                    forcing(context, h, i),
                    BASELINE_MONTHS[i],
                    p["gamma_w_m2_k"],
                    item["baseline"].control_boundary.values[i - 1],
                    item["baseline"].control_boundary.values[i],
                    max_days=0.5,
                    ekman_mean_gradient=item[
                        "baseline"
                    ].ekman_mean_gradient_forcing.values[i],
                    paired_exchange=item["exchange"],
                )
                states.append(state.copy())
            elapsed = perf_counter() - start
            expected = read(root / N01 / f"trajectories/main_{h}_1_0.5.nc")
            np.testing.assert_array_equal(np.array(states), expected)
            records.append(
                {
                    "repeat": repeat,
                    "hemisphere": h,
                    "scheme": "be_lie",
                    "days": 0.5,
                    "wall_seconds": elapsed,
                    "bitwise_matches_saved_instrumented": True,
                    "diagnostics": False,
                }
            )
            result, _, _, _, perf = window(
                context,
                p,
                h,
                1,
                days,
                scheme,
                f"production_{scheme}_{h}",
                diagnostics=False,
            )
            expected = read(out / "screen" / f"{scheme}_{h}_1_{days}.nc")
            np.testing.assert_array_equal(result, expected)
            records.append(
                {
                    "repeat": repeat,
                    "hemisphere": h,
                    "scheme": scheme,
                    "days": days,
                    "wall_seconds": perf["wall_seconds"],
                    "bitwise_matches_saved_instrumented": True,
                    "diagnostics": False,
                }
            )
    write_json(folder / "timings.json", records)
    write_json(
        folder / "provenance.json",
        {
            "code_sha256": code_records(root),
            "reused_state_evidence": "Every production-style result matched its existing instrumented state bit for bit; no duplicate state files needed",
            "products": {p.name: checksum(p) for p in folder.iterdir() if p.is_file()},
        },
    )


def higher_reference(root):
    """Two justified early-window CN eighth-day reference checks, not a new matrix."""
    root = Path(root)
    require_gate(root)
    out = root / DESTINATION
    folder = out / "higher_reference"
    folder.mkdir(exist_ok=False)
    write_json(
        folder / "definition.json",
        {
            "scheme": "c2",
            "days": 0.125,
            "first_index": 1,
            "hemispheres": ["north", "south"],
            "reason": "Measured CN order below two and CFL substep quantization leave finite quarter-day uncertainty. Check only the most demanding original N01 window; no threshold changes or automatic matrix expansion.",
            "code_sha256": code_records(root),
        },
    )
    context = load_context(root)
    p = configuration(root)[1]
    for h in ["north", "south"]:
        save_window(root, context, p, h, 1, 0.125, "c2", folder, f"c2_{h}_1_0.125")
    write_json(
        folder / "provenance.json",
        {"products": {p.name: checksum(p) for p in folder.iterdir() if p.is_file()}},
    )


def verify(root):
    """Read-only original preservation and actual CN stage/calendar/energy checks."""
    root = Path(root)
    out = root / DESTINATION
    before = json.loads((out / "preservation_before.json").read_text())
    verify_records(root, before)
    original_n01 = {k for k in before if k.startswith(N01 + "/")}
    if original_n01 != {
        str(p.relative_to(root)) for p in (root / N01).rglob("*") if p.is_file()
    }:
        raise ValueError("Original N01 inventory changed")
    verify_n01(root)
    definition = json.loads((out / "definition.json").read_text())
    if checksum(root / CONFIG) != definition["configuration_sha256"]:
        raise ValueError("N02 numerical definition changed")
    context = load_context(root)
    count = 0
    max_source_error = 0.0
    solves = 0
    for phase in [
        "screen",
        "reference",
        "refinement",
        "controlled",
        "stiffness",
        "screen_assessment",
        "refined_assessment",
        "control",
        "production_timing",
        "higher_reference",
        "diagnostics",
        "stage_monitor",
    ]:
        folder = out / phase
        manifest = folder / "provenance.json"
        if manifest.exists():
            verify_records(folder, json.loads(manifest.read_text())["products"])
        if phase not in [
            "screen",
            "reference",
            "refinement",
            "control",
            "higher_reference",
        ]:
            continue
        for path in folder.glob("*.nc"):
            with xr.open_dataset(path) as ds:
                h = ds.attrs.get(
                    "hemisphere", "north" if "north" in path.name else "south"
                )
                first = int(ds.attrs.get("first_index", 1))
                item = context["hemispheres"][h]
                data = item["data"]
                np.testing.assert_array_equal(
                    ds.time,
                    (BASELINE_MONTHS[first - 1 : first + 2] + 1).astype(
                        "datetime64[ns]"
                    ),
                )
                np.testing.assert_array_equal(ds.latitude, data["latitude"])
                np.testing.assert_array_equal(ds.longitude, data["longitude"])
                if (
                    ds.sst_anomaly.dtype != np.dtype("f8")
                    or ds.sst_anomaly.attrs.get("units") != "K"
                ):
                    raise ValueError("N02 scientific precision or units differ")
                state = ds.sst_anomaly.values
                active = data["active"]
                expected = (
                    item["baseline"].control_boundary.values[first - 1]
                    if path.stem.startswith("control_")
                    else item["baseline"].sst_anomaly.values[first - 1]
                )
                np.testing.assert_array_equal(state[0], expected)
                if (
                    not np.isfinite(state[:, active]).all()
                    or np.isfinite(state[:, ~active]).any()
                ):
                    raise ValueError("N02 state support differs")
            count += 1
            performance = json.loads(
                path.with_name(path.stem + "_performance.json").read_text()
            )
            if not performance["accepted"]:
                raise ValueError("Rejected N02 trajectory was stored as accepted")
            events = json.loads(path.with_name(path.stem + "_solves.json").read_text())
            solves += len(events)
            if any(
                e["rejected"]
                or e["cg_status"] != 0
                or e["physical_maximum_W_m2"] > 1e-6
                or e["physical_norm_relative_residual"] > 1e-10
                for e in events
            ):
                raise ValueError("N02 failed solver guard in accepted trajectory")
            budgets = json.loads(
                path.with_name(path.stem + "_budgets.json").read_text()
            )
            if len(budgets) != 2:
                raise ValueError("Incomplete bounded calendar")
            stage_path = path.with_name(path.stem + "_stages.json")
            stages = json.loads(stage_path.read_text()) if stage_path.exists() else None
            for i, b in enumerate(budgets, first):
                month = BASELINE_MONTHS[i]
                duration = float(
                    (
                        (month + 1).astype("datetime64[s]")
                        - month.astype("datetime64[s]")
                    )
                    / np.timedelta64(1, "s")
                )
                if (
                    b["month"] != str(month)
                    or b["whole_step_relative_budget"] > 1e-8
                    or b["advection_max_absolute_face_CFL"] > 0.25 + 1e-12
                ):
                    raise ValueError(
                        "N02 calendar or physical acceptance guard differs"
                    )
                np.testing.assert_allclose(
                    b["coupling_pieces"] * b["coupling_dt_seconds"],
                    duration,
                    rtol=1e-14,
                    atol=1e-8,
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
                    exact = duration * float(
                        np.sum(data["area"][active] * field[active])
                    )
                    normal = max(
                        duration
                        * float(np.sum(abs(data["area"][active] * field[active]))),
                        1,
                    )
                    error = abs(b[key] - exact) / normal
                    max_source_error = max(max_source_error, error)
                    if error > 1e-12:
                        raise ValueError(
                            "N02 source energy changed or was double-counted"
                        )
                if stages is not None:
                    stage_month = [s for s in stages if s["month"] == str(month)]
                    for kind in ["B", "A"]:
                        target = (
                            0
                            if kind == "A" and path.stem.startswith("control_")
                            else duration
                        )
                        np.testing.assert_allclose(
                            sum(
                                s["dt_seconds"]
                                for s in stage_month
                                if s["operator"] == kind
                            ),
                            target,
                            rtol=1e-14,
                            atol=1e-8,
                        )
                    for s in stage_month:
                        if (
                            s["physical_offset_seconds"] < 0
                            or s["physical_offset_seconds"] + s["dt_seconds"]
                            > duration + 1e-7
                        ):
                            raise ValueError(
                                "Split boundary clock crossed a forcing month"
                            )
                        if s["relative_budget_residual"] > 1e-10:
                            raise ValueError("N02 stage heat budget failed")
                    for key in [
                        "atmospheric_forcing_J",
                        "ekman_mean_gradient_J",
                        "air_sea_damping_J",
                        "horizontal_diffusion_J",
                        "obduction_damping_J",
                        "horizontal_advective_flux_J",
                        "advection_divergence_correction_J",
                    ]:
                        np.testing.assert_allclose(
                            sum(s.get(key, 0.0) for s in stage_month),
                            b[key],
                            rtol=1e-13,
                            atol=1e-6,
                        )
    monitor_summary = json.loads((out / "stage_monitor/summary.json").read_text())
    monitor_solves = 0
    for h in ["north", "south"]:
        if not monitor_summary[h]["bitwise_matches_screen_endpoints"]:
            raise ValueError("Stage monitor changed stored endpoints")
        events = json.loads((out / f"stage_monitor/{h}_solves.json").read_text())
        monitor_solves += len(events)
        if any(
            e["rejected"]
            or e["cg_status"] != 0
            or e["physical_maximum_W_m2"] > 1e-6
            or e["physical_norm_relative_residual"] > 1e-10
            for e in events
        ):
            raise ValueError("Stage monitor failed solver guard")
    final = out / "provenance.json"
    if final.exists():
        verify_records(out, json.loads(final.read_text())["products"])
    return {
        "protected_original_files_unchanged": len(before),
        "bounded_trajectories": count,
        "accepted_trajectory_implicit_solves": solves,
        "maximum_independent_forcing_energy_relative_error": max_source_error,
        "stage_monitor_implicit_solves": monitor_solves,
        "stage_monitor_endpoints_bitwise_unchanged": True,
        "catalogue_unchanged": True,
        "N01_and_stopped_S05_preserved": True,
    }


def monitor(root):
    """Bounded instrumentation repeats; no new numerical method or state archive."""
    from ssta_model.analysis.higher_order_coupling import read, roughness

    root = Path(root)
    require_gate(root)
    out = root / DESTINATION
    folder = out / "stage_monitor"
    folder.mkdir(exist_ok=False)
    write_json(
        folder / "definition.json",
        {
            "scheme": "c2",
            "days": 3.0,
            "first_index": 1,
            "reason": "Monthly outputs can miss stiff oscillation between saved endpoints. Instrument only two already-characterised early-window runs, require bitwise identical endpoints, save scalar stage summaries rather than full-grid substep fields.",
            "code_sha256": code_records(root),
        },
    )
    context = load_context(root)
    p = configuration(root)[1]
    summary = {}
    for h, item in context["hemispheres"].items():
        sink = SolverSink(item, f"stage_monitor_{h}")
        s = stepper(item, p, 1e-14, sink)
        s.method = "crank_nicolson"
        g = s.geometry
        relax = g.area * s.gamma / s.rho_cp + s.additional_mass_rate
        inv = 1 / np.sqrt(g.mass)

        def apply(v):
            return inv * (g.exchange(inv * v) + relax * (inv * v))

        v = np.random.default_rng(0).normal(size=len(g.mass))
        v /= np.linalg.norm(v)
        for _ in range(40):
            v = apply(v)
            v /= np.linalg.norm(v)
        mode = inv * v
        mode /= abs(mode).max()
        denominator = float(np.sum(g.mass * mode**2))
        samples = []
        month = None

        def sample(state, kind, dt):
            reduced = g.reduce(state, s.native_mass) / g.mass
            contrast, maximum = roughness(state, item)
            samples.append(
                {
                    "month": month,
                    "stage_index": len(samples),
                    "operator": kind,
                    "dt_seconds": float(dt),
                    "high_mode_projection_K": float(
                        np.sum(g.mass * reduced * mode) / denominator
                    ),
                    "volume_weighted_square_norm": float(np.sum(g.mass * reduced**2)),
                    "minimum_K": float(np.nanmin(state)),
                    "maximum_K": float(np.nanmax(state)),
                    "neighbor_contrast_rms_K": contrast,
                    "neighbor_contrast_max_K": maximum,
                }
            )

        class Proxy:
            def __init__(self, actual, kind):
                self.actual = actual
                self.kind = kind

            def __getattr__(self, name):
                return getattr(self.actual, name)

            def step(self, *args, **kwargs):
                result = self.actual.step(*args, **kwargs)
                sample(result[0], self.kind, args[2] if self.kind == "B" else args[1])
                return result

        state = item["baseline"].sst_anomaly.values[0].copy()
        states = [state.copy()]
        sample(state, "initial", 0)
        for i in [1, 2]:
            month = str(BASELINE_MONTHS[i])
            sink.begin_month(month)
            state, _ = advance_month(
                item["data"],
                Proxy(s, "B"),
                Proxy(item["grid"], "A"),
                state,
                forcing(context, h, i),
                BASELINE_MONTHS[i],
                item["baseline"].control_boundary.values[i - 1],
                item["baseline"].control_boundary.values[i],
                scheme="c2",
                max_days=3.0,
                ekman=item["baseline"].ekman_mean_gradient_forcing.values[i],
            )
            states.append(state.copy())
        expected = read(out / "screen" / f"c2_{h}_1_3.0.nc")
        np.testing.assert_array_equal(np.array(states), expected)
        write_json(folder / f"{h}_stages.json", samples)
        write_json(folder / f"{h}_solves.json", sink.records)
        summary[h] = {
            "bitwise_matches_screen_endpoints": True,
            "stage_samples": len(samples),
            "maximum_abs_high_mode_projection_K": max(
                abs(v["high_mode_projection_K"]) for v in samples
            ),
            "initial_high_mode_projection_K": samples[0]["high_mode_projection_K"],
            "cap_transport_core_cells": int(
                item["data"]["core"][abs(item["data"]["latitude"]) == 90].sum()
            ),
            "interpretation": "One approximate high-mode projection is a diagnostic, not a bound on every stiff mode. Main forced anomaly energy need not decrease.",
        }
    import matplotlib

    matplotlib.use("Agg")
    import matplotlib.pyplot as plt

    fig, axes = plt.subplots(1, 2, figsize=(12, 4.5), layout="constrained")
    for ax, h in zip(axes, ["north", "south"]):
        data = json.loads((folder / f"{h}_stages.json").read_text())
        for kind, marker in [("A", "o"), ("B", "s")]:
            chosen = [v for v in data if v["operator"] == kind]
            ax.plot(
                [v["stage_index"] for v in chosen],
                [v["high_mode_projection_K"] for v in chosen],
                marker=marker,
                markersize=3,
                label=kind,
            )
        ax.set(
            title=h + " · actual forced main run",
            xlabel="Chronological split-stage index",
            ylabel="Approximate stiff-mode coefficient (K)",
        )
        ax.legend()
        ax.grid(alpha=0.2)
    fig.suptitle("Stage monitoring · CN/ABA three days · identical monthly endpoints")
    for suffix in ["png", "pdf"]:
        fig.savefig(folder / f"real_stage_modes.{suffix}", bbox_inches="tight", dpi=220)
    plt.close(fig)
    write_json(folder / "summary.json", summary)
    write_json(
        folder / "provenance.json",
        {"products": {p.name: checksum(p) for p in folder.iterdir() if p.is_file()}},
    )
