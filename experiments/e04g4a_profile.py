"""Replay authenticated E04f fields on real grids. Timings are separate probes."""

import json
import os
import time
import tracemalloc
from pathlib import Path

import numpy as np

from ssta_model import prospective as p
from ssta_model import representative as rep
from ssta_model.core import solver_diagnostics as diag
from ssta_model.monthly import supported_heating
from ssta_model.monthly_audit import endpoint

D = Path(os.environ.get("E04G4A_ROOT", "runs/e04g4a"))
REF = D.parent / "e04f/native-annual/output"


def read(file):
    return json.loads(file.read_bytes())


def admit(branch):
    d = D / branch
    a = p.admit(
        Path.cwd(),
        "native",
        qualification=branch != "base",
        cache=(d / "cache").resolve(),
        expected=read(d / "pin.json"),
    )
    return rep.real_runners(a, annual=True)[0]


def fields(r):
    h = r.h
    phase = "L_control" if r.control else "L0"
    state = endpoint(REF / phase / h / "2008-02/states.nc")
    c = endpoint(REF / "L_control" / h / "2008-02/states.nc")
    g = r.grid
    b = 0.5 * (c.flat[g.native_left[g.open]] + c.flat[g.native_right[g.open]])
    return state, b


def batch(fn, n):
    start = time.perf_counter()
    for _ in range(n):
        fn()
    return (time.perf_counter() - start) * 1e6 / n


def measure(funcs, n=20):
    observations = {k: [] for k in funcs}
    for f in funcs.values():
        f()
    for j in range(7):
        for key in list(funcs)[:: 1 if j % 2 == 0 else -1]:
            observations[key].append(batch(funcs[key], n))

    def peak(fn):
        tracemalloc.start()
        fn()
        value = tracemalloc.get_traced_memory()[1]
        tracemalloc.stop()
        return value

    return {
        k: dict(
            us=np.median(v),
            mad=np.median(abs(np.array(v) - np.median(v))),
            range=[min(v), max(v)],
            peak=peak(funcs[k]),
        )
        for k, v in observations.items()
    }


def main(branch, label=None):
    rs = admit(branch)
    result = {}
    for (phase, h), r in rs.items():
        g = r.grid
        s = r.s
        state, b = fields(r)
        atm, ek = r.forcing_provider(2 if phase != "fine" else 1)
        heat = (
            atm
            + supported_heating(
                ek, r.data["active"], r.data.get("ekman_mean_gradient_support_fraction")
            )[0]
        )
        records = []
        s.diagnostics = records.append
        real = diag.weighted_percentiles
        samples = []

        def capture(value, area, *args, **kwargs):
            samples.append((value.copy(), area.copy()))
            return real(value, area, *args, **kwargs)

        diag.weighted_percentiles = capture
        try:
            t0 = state if phase != "fine" else np.where(r.data["active"], 0.0, np.nan)
            for _ in range(5):
                t0, _ = s.step(t0, heat, 86400 * r.days)
        finally:
            diag.weighted_percentiles = real
        v, w = samples[0]

        def ties(v, w):
            order = np.argsort(v)
            x = v[order]
            y = w[order]
            return [
                int(np.sum(np.diff(x) == 0)),
                int(np.sum((np.diff(x) == 0) & (np.diff(y) != 0))),
            ]

        row = result[phase + "/" + h] = dict(
            ties=[ties(*pair) for pair in samples],
            thermal=measure(
                {
                    "report_sort": lambda: real(v, w),
                    "uint_sort": lambda: np.argsort(v.view("u8")),
                    "project": lambda: s.geometry.reduce(state, s.native_mass),
                    "expand": lambda: s.geometry.expand(v),
                    "faces": lambda: s.geometry.exchange(v),
                },
                5,
            ),
        )
        if phase == "L0":
            t = state.flat[g.active]
            n = len(t)
            m = len(g.flux)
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
                np.empty_like(t),
            )
            g.kernel(*args)
            q = g._q
            idx = np.flatnonzero(g.open)
            incoming = np.maximum(-g.outward, 0) * q[idx]
            outgoing = np.maximum(g.outward, 0) * q[idx]
            ledger = np.zeros(6 * n)
            work = np.empty(5 * n)
            account = (
                t,
                g.divergence,
                g.flux,
                g.left,
                g.right,
                q,
                g.open_cell,
                incoming,
                outgoing,
                ledger,
                work,
            )

            def step():
                g.step(state, 21600.0, lambda _: (b,))

            def sparse():
                return g.outward * q[idx]

            def pair():
                g.kernel(*args)
                g.kernel.accumulate(*account)

            def fused():
                g.kernel(*args, bins=work[: 2 * n], east_count=g.east_count)
                g.kernel.accumulate(*account, binned=True)

            row["pair"] = measure(
                {"ordinary": pair, **({"fused": fused} if branch != "base" else {})}
            )
            row.update(
                n=n,
                faces=m,
                open=len(idx),
                east=g.east_count,
                max_native=int(max(g.active)),
                segments=int(1 + np.sum(np.diff(g.active) != 1)),
                static=sum(
                    x.nbytes
                    for k, x in vars(g).items()
                    if isinstance(x, np.ndarray) and not k.startswith("_")
                )
                + sum(a.nbytes for a in g.slope_neighbours),
                probes=measure(
                    dict(
                        native=lambda: g.kernel(*args),
                        account=lambda: g.kernel.accumulate(*account),
                        boolean=lambda: g.outward * q[g.open],
                        sparse=sparse,
                        pack=lambda: state.flat[g.active],
                        rate=lambda: t + 3600.0 * args[-1],
                        copy=t.copy,
                        zero=lambda: np.zeros(6 * n),
                        clear=lambda: ledger.fill(0),
                        dispatch=lambda: np.ascontiguousarray(t, dtype="f8"),
                    )
                ),
                interval=measure({"step": step}, 2),
            )
        print(phase, h, row, flush=True)
    a = np.ones(4 * 1024**2)
    z = np.empty_like(a)
    result["copy_32MiB"] = measure({"copy": lambda: np.copyto(z, a)}, 5)
    with (D / ((label or branch) + "-probes.json")).open("x") as f:
        json.dump(result, f)


if __name__ == "__main__":
    import sys

    main(*sys.argv[1:])
