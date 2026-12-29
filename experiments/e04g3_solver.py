"""Optional float64 experiments on the existing scaled CN systems."""

import ctypes as ct
from time import perf_counter

import numpy as np
from scipy.sparse import diags
from scipy.sparse.linalg import LinearOperator, cg, splu


def hybrid(r, A, t):
    g = r.s.geometry
    lat = np.abs(
        g.reduce(
            np.broadcast_to(r.data["latitude"][:, None], g.shape).copy(),
            r.s.native_area,
        )
        / g.area
    )
    sub = np.flatnonzero(lat >= t)
    B = diags(0.5 / g.area) @ g.line_matrix @ diags(1 / g.area)
    B.setdiag(A.diagonal())
    inv = 1 / A.diagonal()
    if len(sub):
        F = splu(
            B.tocsr()[sub][:, sub].tocsc(), permc_spec="NATURAL", diag_pivot_thresh=0
        )

    def apply(v):
        z = v * inv
        if len(sub):
            z[sub] = F.solve(v[sub])
        return z

    H = LinearOperator(A.shape, matvec=apply, dtype="f8")
    H.storage = inv.nbytes + sub.nbytes + (F.nnz * 12 if len(sub) else 0)
    return H


def lines(factor, lib):
    n = factor.shape[0]
    rows = np.arange(n)
    if not (
        np.array_equal(factor.perm_r, rows) and np.array_equal(factor.perm_c, rows)
    ):
        raise ValueError("Expected unpermuted longitude blocks")
    L, U = factor.L, factor.U
    arrays = []
    for m in (L, U):
        m.sort_indices()
        m.check_format(full_check=True)
        if m.shape != (n, n) or np.any(np.diff(m.indptr) < 1):
            raise ValueError("Incomplete factor")
        for a, t in zip(
            (m.indptr, m.indices, m.data), (np.int32, np.int32, np.float64), strict=True
        ):
            if a.dtype != t or not a.flags.c_contiguous or not a.flags.aligned:
                raise ValueError("CSC ABI")
            arrays.append(a)
    if not (
        np.array_equal(L.indices[L.indptr[:-1]], rows)
        and np.all(L.diagonal() == 1)
        and np.array_equal(U.indices[U.indptr[1:] - 1], rows)
        and np.all(U.diagonal() > 0)
    ):
        raise ValueError("Invalid triangular factors")
    fn = ct.CDLL(str(lib)).lines
    fn.argtypes = [ct.c_int] + [ct.c_void_p] * 7
    fn.restype = None
    ptr = [a.ctypes.data_as(ct.c_void_p) for a in arrays]

    def apply(b):
        x = np.array(b, dtype=np.float64, order="C", copy=True)
        if x.size != n:
            raise ValueError("Wrong length")
        fn(n, *ptr, x.ctypes.data)
        return x

    op = LinearOperator((n, n), matvec=apply, dtype="f8")
    op.storage = sum(a.nbytes for a in arrays)
    return op


def fixed(A, b, x, M, k):
    for _ in range(k):
        x = x + M @ (b - A @ x)
    return x


class Trial:
    """One runner and one matrix only. Never serialized as a continuation."""

    def __init__(self, r, name, lib):
        self.r, self.name, self.lib = r, name, lib
        self.breaches = []
        self.matrix = None
        self.fixed = int(name[3:]) if name.startswith("fix") else None
        self.direct = name == "direct"
        self.rtol = (
            None
            if self.fixed or self.direct
            else float("1e-" + name[2:])
            if name.startswith("cg")
            else 1e-14
        )
        self.atol = None if self.fixed or self.direct else 0
        self.label = {
            "direct": "none (MMD_AT_PLUS_A sparse LU)",
            "cap": "latitude block 65N/70S + diagonal",
            "ref": "SuperLU longitude lines",
        }.get(name, "CSC longitude lines")
        if name not in ("cap", "ref", "line", "direct") and not (
            self.fixed
            and 1 <= self.fixed <= 10
            or name.startswith("cg")
            and 1e-14 <= self.rtol <= 1e-4
        ):
            raise ValueError("Unknown experiment")

    def prepare(self, A, F):
        if self.matrix is not None:
            raise ValueError("Changed experimental system")
        self.matrix = A
        if self.direct:
            self.op = splu(A.tocsc(), permc_spec="MMD_AT_PLUS_A", diag_pivot_thresh=0)
        elif self.name == "cap":
            self.op = hybrid(self.r, A, 65 if self.r.h == "north" else 70)
        elif self.name != "ref":
            self.op = lines(F, self.lib)
        else:
            self.op = None

    def solve(self, A, b, *, x0, M, rtol, atol, maxiter, callback):
        if A is not self.matrix or (rtol, atol, maxiter) != (1e-14, 0, 500):
            raise ValueError("Unexpected system")
        start = perf_counter()
        if self.direct:
            x, info = self.op.solve(b), 0
        elif self.fixed:
            x = fixed(A, b, x0, self.op, self.fixed)
            info = 0
        else:
            x, info = cg(
                A,
                b,
                x0=x0,
                M=M if self.op is None else self.op,
                rtol=self.rtol,
                atol=0,
                maxiter=maxiter,
                callback=callback,
            )
        self.elapsed = perf_counter() - start
        return x, info

    def describe(self, row):
        row.update(
            experimental=self.name,
            algorithm="direct LU"
            if self.direct
            else "line Richardson"
            if self.fixed
            else "CG",
            preconditioner=self.label,
            cg_rtol=self.rtol,
            cg_atol=self.atol,
            linear_seconds=self.elapsed,
            extra_bytes=self.op.nnz * 12
            if self.direct
            else getattr(self.op, "storage", 0),
            fixed_steps=self.fixed,
        )
        if self.fixed or self.direct:
            row.update(cg_status=None, iterations=self.fixed or 0)
        if not np.isfinite(row["true_algebraic_relative_residual"]):
            raise RuntimeError("Invalid residual")

    def bound(self, new, relative, maximum):
        if (
            not np.isfinite([relative, maximum]).all()
            or not np.all(abs(new) <= 10)
            or maximum > 100
        ):
            raise RuntimeError("Runaway solve")

    def stage(self, kind, state, ratio):
        if not np.all(abs(state) <= 10) or not 0 <= ratio <= (
            0.1 if kind == "B" else 1e-10
        ):
            raise RuntimeError("Runaway stage")

    def month(self, ratio):
        if not 0 <= ratio <= 0.1:
            raise RuntimeError("Runaway budget")

    def check(self, row, i):
        if (
            row["experimental"] != self.name
            or row["preconditioner"] != self.label
            or row["fixed_steps"] != self.fixed
            or row["cg_status"] != (None if self.fixed or self.direct else 0)
        ):
            raise ValueError("Wrong solver record")
        if row["rejected"]:
            self.breaches.append(("rejected", i))
