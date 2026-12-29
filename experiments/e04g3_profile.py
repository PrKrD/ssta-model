"""Separate instrumented replay; not included in throughput timings."""

import cProfile
import pstats
import tracemalloc
from time import perf_counter as clock

import numpy as np
from e04g3_bench import D, admit, sample, save
from e04g3_solver import fixed, lines
from scipy.sparse.linalg import cg


def probe(r, i):
    s = r.s
    g = s.geometry
    old, q, dt, A, b, x, M = sample(r, i)
    # Reproject the captured system for profiling, not for matched comparisons.
    T = g.expand(old)
    Q = g.expand(q * s.rho_cp / g.area)
    rows = []
    s.diagnostics = rows.append
    s.step(T, Q, dt)
    pr = cProfile.Profile()
    pr.enable()
    for _ in range(25):
        s.step(T, Q, dt)
    pr.disable()
    tracemalloc.start()
    s.step(T, Q, dt)
    peak = tracemalloc.get_traced_memory()[1]
    tracemalloc.stop()
    stats = pstats.Stats(pr)
    entries = sorted(
        [
            (t / 25, k[0].split("/")[-1] + ":" + k[2], n / 25, c / 25)
            for k, (_, n, t, c, _) in stats.stats.items()
        ],
        reverse=True,
    )

    def timeit(fn):
        t = clock()
        for _ in range(40):
            fn()
        return (clock() - t) / 40

    new = g.reduce(T, s.native_mass) / g.mass
    R = g.area * s.gamma / s.rho_cp
    if s.additional_rate is not None:
        R += s.additional_mass_rate

    def rhs():
        return (g.mass * old / dt - 0.5 * (g.exchange(old) + R * old) + q) / g.area

    def residual():
        avg = 0.5 * (old + new)
        return (
            s.rho_cp * (g.mass * (new - old) / dt + g.exchange(avg) - q) / g.area
            + s.gamma * avg
        )

    C = lines(M._CustomLinearOperator__matvec_impl.__self__, D / "lines.so")
    variations = []
    for scale in [0.0, 1e-12, 0.01, 1.0, -2.0]:
        bb = b * scale
        ref = cg(A, bb, x0=x * scale, M=M, rtol=1e-14)[0]
        for k in ("combined", "relative", "fixed3"):
            it = []
            if k == "fixed3":
                z = fixed(A, bb, x * scale, C, 3)
            else:
                z, status = cg(
                    A,
                    bb,
                    x0=x * scale,
                    M=C,
                    atol=1e-6 / s.rho_cp if k == "combined" else 0,
                    rtol=1e-14 if k == "combined" else 1e-7,
                    callback=lambda y: it.append(1),
                    maxiter=500,
                )
                assert status == 0
            variations.append(
                dict(
                    scale=scale,
                    method=k,
                    it=3 if k == "fixed3" else len(it),
                    maxK=max(abs((z - ref) / g.area)),
                    flux=max(abs(A @ z - bb)) * s.rho_cp,
                )
            )
    return dict(
        peak=peak,
        exclusive=entries[:25],
        total=stats.total_tt / 25,
        reduce=timeit(lambda: g.reduce(T, s.native_mass)),
        rhs=timeit(rhs),
        physical_base=timeit(residual),
        fresh_algebraic=timeit(lambda: np.linalg.norm(b - A @ x)),
        variations=variations,
    )


def modes():
    # Nondimensional two equal boxes. a=dt*damping/2, c=dt*exchange/2.
    # Choose a slow common mode and three representative coupling strengths.
    out = []
    for c in (0.001, 0.01, 0.07):
        for sign in (1, -1):
            a = 0.001
            exact = (1 - a - c * (1 - sign)) / (1 + a + c * (1 - sign))
            for k in (1, 2, 3):
                amplified = exact + (1 - exact) * (sign * c / (1 + a + c)) ** k
                out.append(
                    dict(
                        c=c,
                        a=a,
                        sign=sign,
                        k=k,
                        exact=exact,
                        approx=amplified,
                        relative_decay=np.log(amplified) / np.log(exact) - 1,
                        after732=amplified**732 - exact**732,
                    )
                )
    return out


if __name__ == "__main__":
    _, rs, _ = admit()
    save(
        D / "profile.json",
        dict(
            modes=modes(),
            systems={
                p + "/" + h: probe(r, 1 if p == "fine" else 2)
                for (p, h), r in rs.items()
            },
        ),
    )
