"""Opt-in E04g-4b trials. No accepted journal, no production solver changes."""

import sys
from pathlib import Path
from time import perf_counter

import numpy as np
from e04g3_bench import ROOT, digest, read, run, save
from e04g3_solver import Trial
from e04g4b_native import VARIANTS, Kernel, build, specialise
from scipy.sparse.linalg import splu

D = ROOT / "runs/e04g4b"
CACHE = ROOT / "runs/e04g4a/full"
POLICIES = {
    "ref": ("original", "ref"),
    "direct": ("original", "direct"),
    "store": ("store", "ref"),
    "mixed": ("mixed", "ref"),
    "face": ("face", "ref"),
    "ir": ("original", "ir"),
    "low": ("original", "low"),
    "defect": ("original", "defect"),
    "combined": ("mixed", "defect"),
    "rounded": ("mixed", "rounded"),
}


def compile_trials(folder):
    folder.mkdir(exist_ok=True, parents=True)
    records = {}
    for kind in VARIANTS:
        record = build(folder, kind)
        record["binary"] = digest(folder / (kind + ".so"))
        records[kind] = record
    save(folder / "build.json", records)


class Precision(Trial):
    def __init__(self, r, solver):
        self.policy = solver
        super().__init__(r, solver if solver in ("ref", "direct") else "direct", None)
        self.name = solver
        if solver not in ("ref", "direct"):
            self.label = "single SuperLU " + solver

    def prepare(self, A, F):
        if self.policy in ("ref", "direct"):
            return super().prepare(A, F)
        if self.matrix is not None:
            raise ValueError("Changed thermal matrix")
        self.matrix = A
        self.op = splu(
            A.astype("f4").tocsc(), permc_spec="MMD_AT_PLUS_A", diag_pivot_thresh=0
        )

    def solve(self, A, b, **kw):
        if self.policy in ("ref", "direct"):
            return super().solve(A, b, **kw)
        if self.matrix is not A or b.dtype != np.float64:
            raise ValueError("Unexpected system")
        start = perf_counter()

        def correction(rhs):
            y = self.op.solve(rhs.astype("f4"))
            if y.dtype != np.float32:
                raise TypeError("Unexpected factor precision")
            return y.astype("f8")

        if self.policy == "defect":
            x = kw["x0"]
            x = x + correction(b - A @ x)
        else:
            x = correction(b)
            if self.policy == "ir":
                x += correction(b - A @ x)
            if self.policy == "rounded":
                area = self.r.s.geometry.area
                x = (x / area).astype("f4").astype("f8") * area
        self.elapsed = perf_counter() - start
        return x, 0

    def describe(self, row):
        super().describe(row)
        if self.policy not in ("ref", "direct"):
            row.update(algorithm=self.label, extra_bytes=self.op.nnz * 8)


class Experiment:
    directory = D
    cache = CACHE

    def __init__(self, name):
        self.kind, self.solver = POLICIES[name]

    def identity(self):
        files = [
            Path(__file__).with_name(k + ".py")
            for k in ("e04g3_bench", "e04g3_solver", "e04g4b", "e04g4b_native")
        ]
        if self.kind != "original":
            lib = D / (self.kind + ".so")
            src = lib.with_suffix(".c")
            if (
                src.read_text() != specialise(self.kind)
                or digest(lib) != read(D / "build.json")[self.kind]["binary"]
            ):
                raise ValueError("Changed specialisation")
            files.extend([src, lib, D / "build.json"])
        return dict(
            precision=dict(transport=self.kind, thermal=self.solver),
            artifacts={p.name: digest(p) for p in files},
        )

    def trial(self, r):
        if not r.control and self.kind != "original":
            Kernel(D, self.kind, r.grid.kernel).install(r.grid)
        return Precision(r, self.solver)


if __name__ == "__main__":
    if sys.argv[1] == "build":
        compile_trials(D)
    else:
        _, name, tag, months, *prior = sys.argv
        run(name, tag, int(months), *prior, experiment=Experiment(name))
