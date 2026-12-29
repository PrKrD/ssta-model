"""Matched first B RHSs, independent face residual, clean and traced solves."""

import json
from time import perf_counter as clock

import numpy as np
from e04g3_bench import D, admit, sample
from e04g3_solver import fixed, hybrid, lines
from scipy.sparse import diags
from scipy.sparse.linalg import LinearOperator, cg, splu

from ssta_model.analysis.pareto import frontier

norm = np.linalg.norm


def cost(fn, n=20):
    t = clock()
    for _ in range(n):
        fn()
    return (clock() - t) / n


def screen(r, i):
    s = r.s
    g = s.geometry
    old, q, dt, A, b, x, M = sample(r, i)
    F = M._CustomLinearOperator__matvec_impl.__self__
    t = clock()
    C = lines(F, D / "lines.so")
    setup = {"line": clock() - t}
    inv = 1 / A.diagonal()

    def jac(v):
        return inv * v

    ops = {
        "ref": M,
        "line": C,
        "jac": LinearOperator(A.shape, matvec=jac, dtype="f8"),
        "none": None,
    }
    for lat in [60, 65, 70, 75, 80]:
        t = clock()
        ops[str(lat)] = hybrid(r, A, lat)
        setup[str(lat)] = clock() - t
    # 2-D separator estimate 20*n*log2(n) entries; screen one at a time.
    n = len(b)
    estimated = 20 * n * np.log2(n) * 16
    if estimated >= 2**30:
        raise MemoryError
    t = clock()
    direct = splu(A.tocsc(), permc_spec="MMD_AT_PLUS_A", diag_pivot_thresh=0)
    setup["direct"] = clock() - t
    Dm = diags(1 / g.area)

    def build():
        return (Dm @ (0.5 * g.line_matrix + diags(g.mass / dt + 0.5 * R)) @ Dm).tocsc()

    R = g.area * s.gamma / s.rho_cp
    if s.additional_rate is not None:
        R += s.additional_mass_rate
    B = build()
    costs = dict(
        line_matrix=cost(build, 4),
        factor=cost(lambda: splu(B, permc_spec="NATURAL", diag_pivot_thresh=0), 3),
        matvec=cost(lambda: A @ x),
        apply=cost(lambda: M @ b),
        compiled=cost(lambda: C @ b),
        dot=cost(lambda: b @ b),
        axpy=cost(lambda: b + 0.1 * x),
        guess=cost(lambda: g.area * old),
        expand=cost(lambda: g.expand(old)),
        exchange=cost(lambda: g.exchange(old)),
        check=cost(s.check_operator, 2),
        dispatch=cost(lambda: None, 10000),
        callback=cost(lambda: count(x), 10000),
    )
    a = A.diagonal()
    off = abs(A).sum(axis=1).A1 - a
    row = g.matrix - g.line_matrix
    ratio = (
        np.abs(row.diagonal() - abs(row).sum(axis=1).A1) / (g.mass / dt + 0.5 * R) * 0.5
    )
    lat = abs(
        g.reduce(
            np.broadcast_to(r.data["latitude"][:, None], g.shape).copy(), s.native_area
        )
        / g.area
    )
    z = abs(g.line_matrix).sum(axis=1).A1 - g.matrix.diagonal()
    y = abs(row).sum(axis=1).A1
    props = dict(
        n=n,
        nnz=A.nnz,
        skew=abs(A - A.T).max(),
        non_dominant=int(np.sum(off >= a)),
        diagonal_ratio=a.max() / a.min(),
        condition_upper=(a + off).max() / np.min((g.mass / dt + 0.5 * R) / g.area**2),
        line_bound=ratio.max(),
        H=[min(g.mass / g.area), max(g.mass / g.area)],
        anisotropy={
            str(k): float(np.median(z[m] / y[m]))
            for k in (20, 40, 60, 70, 80)
            if (
                m := (lat >= k) & (lat < (k + 20 if k < 60 else k + 10)) & (y > 0)
            ).any()
        },
        direct_nnz=direct.nnz,
        line_nnz=F.nnz,
        estimated=estimated,
        matrix_bytes=A.data.nbytes + A.indices.nbytes + A.indptr.nbytes,
        csc_bytes=C.storage,
        rhs=norm(b),
    )
    ref = cg(A, b, x0=x, M=M, rtol=1e-14)[0]
    choices = (
        list(ops)
        + ["direct", "predict", "absolute"]
        + [f"cg{k}" for k in range(4, 15)]
        + [f"fix{k}" for k in range(1, 9)]
    )
    results = {}

    def run(name, trace=None):
        if name == "direct":
            return direct.solve(b), 0
        if name.startswith("fix"):
            v = x
            for _ in range(int(name[3:])):
                v = fixed(A, b, v, C, 1)
                if trace is not None:
                    trace(v)
            return v, 0
        guess = x + jac(b - A @ x) if name == "predict" else x
        return cg(
            A,
            b,
            x0=guess,
            M=ops.get(name, C),
            rtol=10.0 ** -int(name[2:]) if name.startswith("cg") else 1e-14,
            atol=1e-6 / s.rho_cp if name == "absolute" else 0,
            maxiter=500,
            callback=trace,
        )

    for name in choices:
        decay = []

        def record(v):
            decay.append(norm(b - A @ v) / norm(b))

        record(x)
        v, info = run(name, record)
        d = (v - ref) / g.area
        new = v / g.area
        avg = (new + old) * 0.5
        E = (
            s.rho_cp
            * (g.mass * (new - old) / dt + g.exchange(avg) - q + R * avg)
            / g.area
        )
        results[name] = dict(
            status="failed" if info or not np.isfinite(d).all() else "evaluable",
            workload="RHS",
            scope="solve",
            info=info,
            iterations=len(decay) - 1,
            decay=decay[:16] + (decay[-1:] if len(decay) > 16 else []),
            actual=norm(b - A @ v) / norm(b),
            physical=max(abs(E)),
            maxK=max(abs(d)),
            volume=np.sqrt(
                np.average(d * d, weights=g.mass)
                / np.average((ref / g.area) ** 2, weights=g.mass)
            ),
            times=[],
        )
    for j in range(5):
        for name in choices if j % 2 == 0 else choices[::-1]:
            rec = results[name]
            if rec["status"] == "failed":
                continue
            rec["times"].append(cost(lambda: run(name), 1))
    for rec in results.values():
        rec["runtime"] = np.median(rec["times"]) if rec["times"] else None
    return dict(
        properties=props,
        setup=setup,
        costs=costs,
        rows=results,
        front=frontier(results, "RHS", "solve", minimize=["volume", "runtime"]),
    )


def count(x):
    pass


if __name__ == "__main__":
    _, rs, _ = admit()
    out = {}
    for (p, h), r in rs.items():
        for i in [1] if p == "fine" else [1, 2]:
            key = f"{p}/{h}/{i}"
            out[key] = screen(r, i)
            print(key, out[key]["properties"], flush=True)
    with (D / "screen.json").open("x") as f:
        json.dump(out, f, allow_nan=False)
