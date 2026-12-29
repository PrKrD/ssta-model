"""Isolated kernel calls only. No output is ever fed into another interval."""

import sys
import tracemalloc
from pathlib import Path

import numpy as np

from ssta_model.analysis import dry_face as audit
from ssta_model.b_case import fingerprint, resolve
from ssta_model.core.advection_acceleration import load_kernel
from ssta_model.core.preview import MonthlyInflow, diffusion_stepper
from ssta_model.data.preview import projected_diffusion
from ssta_model.fixed_layer_baseline import CellProbe, StageMonitor
from ssta_model.physics.horizontal_diffusion import build_diffusion
from ssta_model.physics.masked_advection import MaskedMUSCL, WetFaces
from ssta_model.physics.paired_exchange import paired_exchange, verify_pair

from .common import PLAN, sample, save
from .inputs import retained, synthetic


def allocations(fn):
    tracemalloc.start()
    value = fn()
    current, peak = tracemalloc.get_traced_memory()
    tracemalloc.stop()
    del value
    return dict(current=current, peak=peak)


def series(tasks, n):
    records = {name: [] for name in tasks}
    for fn in tasks.values():
        fn()
    for i in range(n):
        for name in reversed(tasks) if i % 2 else tasks:
            _, row = sample(tasks[name])
            records[name].append(row)
    return records


def thermal(d, geometry, grid, t, q, exchange, settings, n):
    rate = np.where(d["core"], exchange["lambda"], 0.0)

    def make():
        s = diffusion_stepper(geometry, d, settings.gamma, settings.kappa, rate)
        s.rtol = settings.cg_rtol
        s.method = settings.method
        verify_pair(d, s, grid, exchange)
        return s

    def solve(s, seconds=43200):
        return s.step(t, q, seconds)

    s = make()
    result, info = solve(s)
    # Independent signed face balance, assembled by scatter, not L @ T.
    g = s.geometry
    old = g.reduce(t, s.native_mass) / g.mass
    new = g.reduce(result, s.native_mass) / g.mass
    mid = (old + new) / 2
    flux = g.conductance * (mid[g.left] - mid[g.right])
    loss = np.zeros_like(mid)
    np.add.at(loss, g.left, flux)
    np.add.at(loss, g.right, -flux)
    residual = (
        s.rho_cp * (g.mass * (new - old) / 43200 + loss + mid * s.additional_mass_rate)
        - g.reduce(q, s.native_area)
    ) / g.area + s.gamma * mid
    assert np.max(abs(residual)) <= s.budget_limit
    monitor = StageMonitor(dict(data=d), s)
    reports = []
    checked = make()
    checked.diagnostics = reports.append
    np.testing.assert_array_equal(solve(checked)[0], result)
    assert not reports[-1]["matrix_reused"]
    np.testing.assert_array_equal(solve(checked)[0], result)
    assert reports[-1]["matrix_reused"]

    def observe():
        monitor.sample(result, "B", 43200)

    tasks = dict(
        cached=lambda: solve(s),
        diagnosed=lambda: solve(checked),
        spmv=lambda: g.matrix @ mid,
        monitor=observe,
        operator=make,
        check=lambda: verify_pair(d, s, grid, exchange),
    )
    measurements = series(tasks, n)
    for name in ("fresh", "changed_dt"):
        measurements[name] = []
        for _ in range(n):
            new_solver = make()
            new_solver.diagnostics = reports.append
            dt = 43200
            if name == "changed_dt":
                solve(new_solver)
                dt = 21600
            (field, _), row = sample(lambda: solve(new_solver, dt))
            assert not reports[-1]["matrix_reused"]
            if dt == 43200:
                np.testing.assert_array_equal(field, result)
            measurements[name].append(row)
    return dict(
        samples=measurements,
        solves=reports,
        iterations=info["solver_iterations"],
        residual=np.max(abs(residual)),
        state=fingerprint(result),
        allocation={
            k: allocations(tasks[k]) for k in ("cached", "diagnosed", "monitor")
        },
    )


def transport(ops, t, before, after, seconds, n):
    g = ops["numpy"][0]
    v = t.ravel()[g.active]
    inflow = MonthlyInflow(g, before, after)

    def boundary(offset):
        f = offset / seconds
        return ((1 - f) * inflow.before + f * inflow.after,)

    b = boundary(0.0)
    dt = min(21600.0, 0.25 / g.absolute_rate.max()) if seconds != 86400 else 21600.0
    tasks = dict(
        gather=lambda: t.ravel()[g.active],
        boundary=lambda: boundary(dt),
        trace=lambda: g.reconstructed_faces(v, b),
        limits=lambda: np.max(g.absolute_rate),
    )

    def scatter():
        y = t.copy()
        y.flat[g.active] = v
        return y

    tasks["scatter"] = scatter
    outputs = {}
    for name, (plain, probe) in ops.items():
        assert (plain.kernel is not None) == (name == "c")
        q, rate, residual = audit.evaluate(plain, v, b)
        assert np.isfinite(rate).all()

        def step(grid=plain):
            return grid.step(t, dt, boundary, cfl=0.25)

        y, ledger = step()
        observed, other = step(probe)
        np.testing.assert_array_equal(observed, y)
        assert ledger == other and ledger["relative_budget_residual"] <= 1e-10
        assert (
            np.sum((y.ravel()[g.active] - v) * g.volume)
            == ledger["content_change_K_m3"]
        )
        outputs[name] = y
        tasks[name + "_rhs"] = lambda grid=plain: grid.rhs(v, b)
        tasks[name + "_step"] = step
        tasks[name + "_probe"] = lambda grid=probe: grid.step(t, dt, boundary, cfl=0.25)
    error = np.nanmax(abs(outputs["c"] - outputs["numpy"]))
    assert error <= 8 * np.finfo(float).eps * max(
        1.0, abs(v).max(), abs(b[0]).max(initial=0)
    )
    return dict(
        dt=dt,
        ledger=ledger,
        max_difference=error,
        face_hash=fingerprint(q),
        rhs_difference=ops["c"][0].backend_difference,
        rhs_balance=residual,
        states={k: fingerprint(x) for k, x in outputs.items()},
        samples=series(tasks, n),
        allocation={k: allocations(f) for k, f in tasks.items()},
    )


def run(out, args):
    out.mkdir()
    real = len(args) == 1
    n = PLAN["replicates"]
    (kernel, build), loading = sample(lambda: load_kernel(out / "build"))
    (d, wet, mapping, cases, files), inputs = sample(
        lambda: retained(args[0])
        if real
        else synthetic(int(args[0]), int(args[1]), args[2])
    )
    settings = resolve(Path("."), "B0", args[0] if real else "north", 0.5, "numpy")

    def connect():
        return WetFaces(wet, mapping)

    conn = connect()

    def grid(cls=MaskedMUSCL, k=None):
        return cls(
            d["area"] * d["H"],
            d["core"],
            d["east"],
            d["south"],
            connectivity=conn,
            kernel=k,
        )

    def geometry():
        if real:
            return projected_diffusion(d["native"], d, 1.0)
        return build_diffusion(
            d["latitude"], d["longitude"], d["area"], d["H"], d["active"], 1.0
        )

    g = grid()
    geom = geometry()
    exchange = paired_exchange(g, d["area"], d["H"])
    ops = {
        k: (grid(MaskedMUSCL, f), grid(CellProbe, f))
        for k, f in (("numpy", None), ("c", kernel))
    }
    setup = dict(
        connect=connect,
        grid=grid,
        geometry=geometry,
        exchange=lambda: paired_exchange(g, d["area"], d["H"]),
    )
    identity = {
        k: fingerprint(d[k])
        for k in (
            "H",
            "area",
            "active",
            "core",
            "latitude",
            "longitude",
            "east",
            "south",
        )
    }
    data = dict(
        shape=g.shape,
        active=d["active"].sum(),
        core=len(g.active),
        faces=len(g.flux),
        opens=len(g.outward),
        dof=len(geom.mass),
        nnz=geom.matrix.nnz,
        inputs=inputs,
        build=build,
        loading=loading,
        operator=g.operator_identity(),
        files=files,
        fields=identity,
        sparse_bytes=sum(
            a.nbytes
            for matrix in (geom.matrix, geom.line_matrix)
            for a in (matrix.data, matrix.indices, matrix.indptr)
        ),
        setup=series(setup, n),
        allocation={k: allocations(f) for k, f in setup.items()},
    )
    save(out / "setup.json", data)
    for label, (t, before, after, heat) in cases.items():
        seconds = (
            86400
            if not real
            else int(
                (
                    (np.datetime64(label) + 1).astype("datetime64[s]")
                    - np.datetime64(label).astype("datetime64[s]")
                )
                / np.timedelta64(1, "s")
            )
        )
        identity = dict(
            initial=fingerprint(t),
            before=fingerprint(before),
            after=fingerprint(after),
            heat=fingerprint(heat()),
        )
        save(
            out / (label + "-transport.json"),
            dict(identity=identity, **transport(ops, t, before, after, seconds, n)),
        )
        save(
            out / (label + "-thermal.json"),
            dict(
                identity=identity,
                forcing=series({"heat": heat}, n),
                **thermal(d, geom, g, t, heat(), exchange, settings, n),
            ),
        )


if __name__ == "__main__":
    run(Path(sys.argv[1]), sys.argv[2:])
