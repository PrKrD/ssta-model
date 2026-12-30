"""Opt-in float64 factorial. Uses existing full reporting; not an accepted journal."""

import platform
import sys
from pathlib import Path
from time import perf_counter

import numpy as np
import scipy
from e04g3_bench import ROOT, digest, read, representative, run, save
from e04g3_solver import Trial
from e04g4b_native import Kernel
from e04g4c import ARM, CACHE, Candidate, guard
from e04g4c import D as PRIOR

D = ROOT / "runs/e04g4d"
MATRIX = PRIOR / "matrix"
POLICIES = {
    k: (transport, solver)
    for k, (transport, solver) in zip(
        "RABCDE",
        [(t, s) for s in ("ref", "direct") for t in ("ref", "stream", "cached")],
        strict=True,
    )
}


class StrictTransport(Candidate):
    """Same ABI and strict arithmetic as 4c. No relaxed-code scan in this path."""

    def __init__(self, name, base, strict):
        if not ARM or name not in ("stream", "cached"):
            raise ValueError("Unsupported strict SIMD policy")
        super().__init__(MATRIX, name, base, strict)

    def install(self, g):
        super().install(g)
        if self.name == "cached":
            self.inverse.flags.writeable = False
            g.volume.flags.writeable = False

    def __call__(self, n, faces, *args, bins, east_count):
        if self.name == "cached":
            if args[1] is not self.volume:
                raise ValueError("Changed reciprocal geometry")
            args = (args[0], self.inverse, *args[2:])
        Kernel.__call__(self, n, faces, *args, bins=bins, east_count=east_count)


class Failures(list):
    def append(self, item):
        raise ValueError(f"Original acceptance failed: {item}")


class Solver(Trial):
    def __init__(self, r, name):
        super().__init__(r, name, None)
        self.breaches = Failures()
        self.setup = 0.0

    def prepare(self, A, F):
        if A.dtype != np.float64:
            raise ValueError("Expected float64 operator")
        start = perf_counter()
        super().prepare(A, F)
        self.setup = perf_counter() - start
        for array in (A.data, A.indices, A.indptr):
            array.flags.writeable = False
        self.factor = self.op if self.direct else F

    def solve(self, A, b, **kw):
        if b.dtype != np.float64 or (self.direct and self.op is not self.factor):
            raise ValueError("Incompatible factor or right-hand side")
        x, info = super().solve(A, b, **kw)
        if x.dtype != np.float64:
            raise ValueError("Expected float64 solution")
        return x, info

    def describe(self, row):
        super().describe(row)
        if row["rejected"]:
            raise RuntimeError("Physical residual failed")

    def stage(self, kind, state, ratio):
        super().stage(kind, state, ratio)
        if ratio > 1e-10:
            raise RuntimeError("Stage budget failed")

    def month(self, ratio):
        if not 0 <= ratio <= 1e-8:
            raise RuntimeError("Monthly budget failed")

    def storage(self):
        def payload(m):
            return sum(x.nbytes for x in (m.indptr, m.indices, m.data))

        f = self.factor
        # Materialise exported triangular factors only AFTER the timed run.
        factor = payload(f.L) + payload(f.U) + f.perm_c.nbytes + f.perm_r.nbytes
        g = self.r.grid if not self.r.control else None
        work = (
            sum(getattr(g, k).nbytes for k in ("_sx", "_sy", "_q", "_work", "_ledger"))
            if g is not None
            else 0
        )
        return dict(
            matrix=payload(self.matrix),
            factor=factor,
            setup=self.setup,
            workspace=work,
            reciprocal=getattr(
                getattr(g, "kernel", None), "inverse", np.empty(0)
            ).nbytes,
        )


class Experiment:
    directory = D
    cache = CACHE

    def __init__(self, name):
        self.transport, self.solver = POLICIES[name]
        self.runners = {}

    def identity(self):
        files = [
            Path(__file__).with_name(k + ".py")
            for k in (
                "e04g3_bench",
                "e04g3_solver",
                "e04g4b_native",
                "e04g4c",
                "e04g4d",
            )
        ]
        if self.transport != "ref":
            if (
                not ARM
                or read(MATRIX / "build.json")
                != read(ROOT / "docs/engineering/e04g4c_results.json")["build"]
            ):
                raise ValueError("Unqualified SIMD build")
            self.strict = guard(MATRIX)
            files.extend([MATRIX / "build.json", MATRIX / self.transport / "wide.so"])
        return dict(
            precision=dict(
                transport=self.transport,
                thermal=self.solver,
                arithmetic="float64",
                machine=platform.machine(),
                python=platform.python_version(),
                scipy=scipy.__version__,
                numpy=np.__version__,
            ),
            artifacts={p.name: digest(p) for p in files},
        )

    def trial(self, r):
        if not r.control and self.transport != "ref":
            StrictTransport(self.transport, r.grid.kernel, self.strict).install(r.grid)
        s = Solver(r, self.solver)
        self.runners[len(self.runners)] = s
        return s


def execute(tag):
    prefix, name = tag
    if prefix not in "sryzw":
        raise ValueError("Unexpected clock")
    exp = Experiment(name)
    original = representative.verify
    audit = []

    def measure(*args, **kwargs):
        start = perf_counter()
        result = original(*args, **kwargs)
        audit.append(perf_counter() - start)
        return result

    representative.verify = measure
    try:
        run(
            name,
            tag,
            2 if prefix in "sr" else 12,
            "s" + name if prefix == "r" else None,
            experiment=exp,
        )
    finally:
        representative.verify = original
    costs = {}
    for s in exp.runners.values():
        if s.matrix is None:
            continue
        if not s.r.control and exp.transport != "ref":
            s.r.grid.kernel.check()
        costs[f"{s.r.h}/{s.r.control}/{s.r.days}"] = s.storage()
    for path in (D / tag).glob("output/fine/*/*/refinement.json"):
        if read(path)[0]["failures"]:
            raise ValueError("Failed February refinement")
    save(D / tag / "cost.json", dict(storage=costs, audit=audit))


if __name__ == "__main__":
    execute(sys.argv[1])
