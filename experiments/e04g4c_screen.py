"""Strict arithmetic probes and alternating real-grid compiler microbenchmarks."""

import ctypes as ct
import math
from statistics import median
from time import perf_counter

import numpy as np
from e04g3_bench import admit, save
from e04g4a_profile import fields
from e04g4c import CACHE, FLAGS, SEPARATE, Candidate, D, environment, guard

from ssta_model.analysis.pareto import frontier


def arithmetic(k):
    lib = k.lib
    d = ct.c_double
    for func, n in [(lib.axpy, 3), (lib.fused_test, 3), (lib.limiter, 2)]:
        func.argtypes = [d] * n
        func.restype = d
    lib.finite_test.argtypes = [d]
    lib.sum_test.restype = d
    lib.sum_test.argtypes = [
        ct.c_long,
        np.ctypeslib.ndpointer(dtype="f8", ndim=1, flags="C_CONTIGUOUS"),
    ]
    triple = (1 + 2**-27, 1 - 2**-27, -1.0)
    terms = np.tile([1e16, 1.0, -1e16, 1.0], 1024)
    small = np.finfo(float).tiny
    return dict(
        fp=environment(k.strict),
        axpy=lib.axpy(*triple),
        fused=lib.fused_test(*triple),
        finite=[lib.finite_test(v) for v in (0.0, -0.0, np.inf, np.nan)],
        mc=[
            lib.limiter(a, b).hex()
            for a, b in [
                (0.0, -0.0),
                (-0.0, -0.0),
                (1.0, -1.0),
                (1.0, np.nextafter(1.0, 2.0)),
                (small, small),
                (small / 2, 1.0),
                (1e-200, 1e-200),
                (-1e-30, -2e-30),
                (1e100, 1e-50),
            ]
        ],
        sum=lib.sum_test(len(terms), terms),
        strict_sum=math.fsum(terms),
    )


def timings(funcs, count=10):
    samples = {name: [] for name in funcs}
    names = list(funcs)
    for f in funcs.values():
        f()
    for i in range(9):
        order = names[i:] + names[:i]
        for name in order[:: 1 if i % 2 == 0 else -1]:
            f = funcs[name]
            start = perf_counter()
            for _ in range(count):
                f()
            samples[name].append((perf_counter() - start) * 1e6 / count)
    return {
        k: [median(v), median(abs(x - median(v)) for x in v), min(v), max(v)]
        for k, v in samples.items()
    }


def screen(r):
    g = r.grid
    state, b = fields(r)
    t = state.ravel()[g.active]
    n, m = len(t), len(g.flux)
    base = g.kernel
    strict = guard(D / "matrix")
    kernels = {"ref": base}
    probes = {}
    for name in FLAGS:
        k = Candidate(D / "matrix", name, base, strict)
        k.install(g)
        kernels[name] = k
        probes[name] = arithmetic(k)
        k.check()
    rate = np.empty_like(t)
    args = (
        n,
        m,
        t,
        g.volume,
        g.flux,
        g.left,
        g.right,
        *g.slope_neighbours,
        g.slope_x,
        g.slope_y,
        g.axis,
        g.boundary_index,
        b,
        g._sx,
        g._sy,
        g._q,
        rate,
    )
    work = np.empty(5 * n)
    bins = work[: 2 * n]
    ledger = np.zeros(6 * n)
    incoming = np.maximum(-g.outward, 0) * b
    outgoing = np.maximum(g.outward, 0) * b
    acc = (
        t,
        g.divergence,
        g.flux,
        g.left,
        g.right,
        g._q,
        g.open_cell,
        incoming,
        outgoing,
        ledger,
        work,
    )
    funcs = {}
    combined = {}
    rows = {}
    for name, k in kernels.items():

        def call(k=k):
            k(*args, east_count=g.east_count, bins=bins)

        def pair(k=k, call=call):
            call()
            k.accumulate(*acc, binned=True)

        funcs[name] = call
        combined[name] = pair
        ledger.fill(0)
        pair()
        values = np.concatenate((g._sx, g._sy, g._q, rate, ledger))
        if not np.isfinite(values).all():
            raise ValueError("Nonfinite output")
        if name == "ref":
            original = values
            slope = values[: 2 * n]
            face = g._q.copy()
            rhs = rate.copy()
        delta = rate - rhs
        mask = ~g.open
        lft = t[g.left[mask]]
        right = t[g.right[mask]]
        excess = np.maximum(
            g._q[mask] - np.maximum(lft, right), np.minimum(lft, right) - g._q[mask]
        )
        # Fresh wide ledger independent of the candidate's scatter.
        flux = g.flux * g._q
        signed = np.bincount(
            g.right_cell, weights=flux[g.has_right], minlength=n
        ) - np.bincount(g.left_cell, weights=flux[g.has_left], minlength=n)
        if not np.array_equal(ledger[:n], signed):
            raise ValueError("Incorrect signed bins")
        closure = rate * g.volume - signed - t * g.divergence
        rows[name] = dict(
            workload="rhs",
            scope="ledger",
            status="exact" if values.tobytes() == original.tobytes() else "evaluable",
            volume=float(np.sqrt((g.volume @ delta**2) / (g.volume @ rhs**2))),
            max_K=float(max(abs(delta)) * 3600),
            face=float(max(abs(face - g._q))),
            excess=max(0.0, float(max(excess))),
            changed=int(np.count_nonzero((slope == 0) != (values[: 2 * n] == 0))),
            closure_K=float(max(abs(closure / g.volume)) * 3600),
        )
    times = timings(combined)
    rhs_times = timings(funcs)
    for name, k in kernels.items():
        if name != "ref":
            k.check()
        rows[name].update(
            runtime=times[name][0],
            us=times[name],
            rhs_us=rhs_times[name],
            ns_face=1000 * times[name][0] / m,
            ns_cell=1000 * times[name][0] / n,
            separate=name in SEPARATE,
        )
    return dict(
        n=n,
        m=m,
        rows=rows,
        probes=probes,
        front=frontier(rows, "rhs", "ledger", minimize=("runtime", "volume")),
    )


if __name__ == "__main__":
    a, rs, _ = admit(CACHE)
    result = {}
    for h in ("north", "south"):
        result[h] = screen(rs["L0", h])
        print(
            h,
            {k: round(v["runtime"]) for k, v in result[h]["rows"].items()},
            flush=True,
        )
    a.verify()
    save(D / "matrix.json", result)
