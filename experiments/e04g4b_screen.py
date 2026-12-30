"""E04g-4b warm probes. Range, precision and independent residual checks."""

from time import perf_counter

import numpy as np
from e04g3_bench import admit, sample, save
from e04g4a_profile import fields, measure
from e04g4b import CACHE, VARIANTS, D, Kernel
from scipy.sparse import diags
from scipy.sparse.linalg import LinearOperator, cg, splu

from ssta_model.analysis.pareto import frontier


def extent(a):
    x = np.abs(a[np.isfinite(a) & (a != 0)])
    return [float(x.min()), float(x.max()), a.nbytes] if len(x) else [0, 0, a.nbytes]


def transport(r):
    g = r.grid
    state, b = fields(r)
    t = state.ravel()[g.active]
    n, m = len(t), len(g.flux)

    def div(f):
        return np.bincount(
            g.left_cell, weights=f[g.has_left], minlength=n
        ) - np.bincount(g.right_cell, weights=f[g.has_right], minlength=n)

    low = g.flux.astype("f4")
    delta = div(low) - g.divergence
    sel = g.divergence != 0
    data = dict(
        divergence=dict(
            absolute=max(abs(delta)),
            relative=np.percentile(
                abs(delta[sel] / g.divergence[sel]), [50, 95, 99, 100]
            ).tolist(),
            sign=int(sum(np.sign(div(low)) != np.sign(g.divergence))),
            donor=int(sum(np.sign(low) != np.sign(g.flux))),
        )
    )
    funcs = {}
    results = {}
    for kind in VARIANTS:
        k = Kernel(D, kind, g.kernel)
        dtype = np.float32 if kind == "packed" else np.float64
        sx, sy = [np.empty(n, k.slope) for _ in range(2)]
        q = np.empty(m, k.face)
        rate = np.empty(n, dtype)
        bins = np.empty(2 * n)
        args = (
            t.astype(dtype),
            g.volume.astype(dtype),
            g.flux.astype(dtype),
            g.left,
            g.right,
            *g.slope_neighbours,
            g.slope_x,
            g.slope_y,
            g.axis,
            g.boundary_index,
            b.astype(dtype),
            sx,
            sy,
            q,
            rate,
        )

        def call(k=k, args=args, bins=bins):
            k(n, m, *args, bins=bins, east_count=g.east_count)

        call()
        funcs[kind] = call
        if kind == "wide":
            ref = rate.copy()
            slopes = np.r_[sx, sy]
            data["ranges"] = {
                k: extent(x)
                for k, x in dict(
                    t=t,
                    volume=g.volume,
                    flux=g.flux,
                    divergence=g.divergence,
                    slopes=slopes,
                    face=q,
                    temperature_flux=q * g.flux,
                    rate=rate,
                    boundary=b,
                    area=r.data["area"],
                    H=r.data["H"],
                ).items()
            }
        ix = ~g.open
        left = t[g.left[ix]]
        z = t[g.right[ix]]
        overshoot = np.maximum(q[ix] - np.maximum(left, z), np.minimum(left, z) - q[ix])
        # Against original double geometry and actual candidate faces, not rate.
        residual = rate.astype(float) * g.volume + div(g.flux * q) - t * g.divergence
        error = rate - ref
        results[kind] = dict(
            workload="rhs",
            scope="bins",
            status="exact" if not error.any() else "evaluable",
            volume=float(np.sqrt((g.volume @ error**2) / (g.volume @ ref**2))),
            slope_switch=int(sum((slopes == 0) != (np.r_[sx, sy] == 0))),
            outside=int(sum(overshoot > 0)),
            excess=max(0, float(max(overshoot))),
            max_K=max(abs(error)) * 3600,
            signed_K=residual.sum() * 3600 / g.volume.sum(),
            gross_K=abs(residual).sum() * 3600 / g.volume.sum(),
            memory=sum(x.nbytes for x in (sx, sy, q, rate)),
        )
    data["cost"] = measure(funcs)
    for k, v in results.items():
        v["runtime"] = data["cost"][k]["us"]
    data["rows"] = results
    data["frontier"] = frontier(results, "rhs", "bins", minimize=("runtime", "volume"))
    f = t.astype("f4")
    data["convert"] = measure(
        dict(
            down=lambda: t.astype("f4"),
            up=lambda: f.astype("f8"),
            half=lambda: t.astype("f2").astype("f8"),
            roundtrip=lambda: t.astype("f4").astype("f8"),
            update32=lambda: f + np.float32(3600) * f,
            update64=lambda: t + 3600 * t,
        )
    )
    return data


def thermal(r, i):
    old, q, dt, A, b, x0, M = sample(r, i, directory=D)
    s = r.s
    g = s.geometry
    atm, ek = r.forcing_provider(i)
    data = dict(
        ranges={
            k: extent(v)
            for k, v in dict(
                matrix=A.data,
                rhs=b,
                state=old,
                source=q,
                area=g.area,
                mass=g.mass,
                conductance=g.conductance,
                atm=atm,
                ek=ek,
                scaled=x0,
            ).items()
        },
        nnz=A.nnz,
    )
    if s.additional_rate is not None:
        data["ranges"]["exchange"] = extent(s.additional_mass_rate)
    funcs = {}
    for name in ("direct", "single", "scaled", "line"):
        w = 1 / np.sqrt(A.diagonal()) if name == "scaled" else np.ones(len(b))
        B = diags(w) @ A @ diags(w) if name == "scaled" else A
        if name == "line":
            B = diags(0.5 / g.area) @ g.line_matrix @ diags(1 / g.area)
            B.setdiag(A.diagonal())
        typ = "f8" if name == "direct" else "f4"
        start = perf_counter()
        lu = splu(
            B.astype(typ).tocsc(),
            permc_spec="NATURAL" if name == "line" else "MMD_AT_PLUS_A",
            diag_pivot_thresh=0,
        )
        setup = perf_counter() - start

        def apply(v, lu=lu, typ=typ, w=w, name=name):
            y = lu.solve((v * w if name == "scaled" else v).astype(typ, copy=False))
            if y.dtype != np.dtype(typ):
                raise TypeError("Unexpected solve dtype")
            y = y.astype(float, copy=False)
            return y * w if name == "scaled" else y

        L, U = lu.L, lu.U
        info = data[name] = dict(
            setup=setup,
            nnz=L.nnz + U.nnz,
            bytes=sum(y.nbytes for a in (L, U) for y in (a.data, a.indices, a.indptr)),
            factor=extent(U.data),
            dtype=str(U.dtype),
        )
        if name == "line":
            H = LinearOperator(A.shape, matvec=apply, dtype="f8")

            def outer(H=H):
                y, status = cg(A, b, x0=x0, M=H, rtol=1e-14, atol=0, maxiter=500)
                if status:
                    raise RuntimeError("CG failed")
                return y

            funcs[name] = outer
            info["relative"] = float(
                np.linalg.norm(b - A @ outer()) / np.linalg.norm(b)
            )
            continue

        def solve(apply=apply):
            return apply(b)

        funcs[name] = solve
        y = solve()
        info["residuals"] = []
        for _ in range(4):
            residual = b - A @ y
            info["residuals"].append(
                [
                    float(np.linalg.norm(residual) / np.linalg.norm(b)),
                    float(max(abs(residual)) * s.rho_cp),
                ]
            )
            y += apply(residual)
        if name == "single":
            funcs["defect"] = lambda apply=apply: x0 + apply(b - A @ x0)

            def refine(apply=apply):
                v = apply(b)
                return v + apply(b - A @ v)

            funcs["refine"] = refine
            low = A.astype("f4")
            raw = solve().astype("f4")
            info["own_relative"] = float(
                np.linalg.norm(b.astype("f4") - low @ raw) / np.linalg.norm(b)
            )
    funcs["ref"] = lambda: cg(A, b, x0=x0, M=M, rtol=1e-14, atol=0, maxiter=500)[0]
    data["cost"] = measure(funcs, 3)
    return data


def weak():
    out = {}
    for label, sign in [("steady", 1), ("alternating", -1)]:
        exact = 1.0
        low = np.float32(1)
        high = np.float32(1)
        rem = np.float32(0)
        trace = []
        for i in range(10000):
            inc = sign**i * 2e-8
            exact += inc
            low = np.float32(float(low) + inc)
            new = float(high) + float(rem) + inc
            high = np.float32(new)
            rem = np.float32(new - float(high))
            if i % 100 == 99:
                trace.append([exact, float(low), float(high) + float(rem)])
        out[label] = trace
    return out


if __name__ == "__main__":
    a, rs, _ = admit(CACHE)
    result = {"weak": weak()}
    for h in ("north", "south"):
        result[h] = transport(rs["L0", h])
        print(h, result[h]["rows"], flush=True)
        for phase in ("L_control", "L0", "fine"):
            result[phase + "/" + h] = thermal(rs[phase, h], 1 if phase == "fine" else 2)
            print(phase, h, flush=True)
    a.verify()
    save(D / "screen.json", result)
