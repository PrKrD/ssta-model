"""Strict Stream transport and one fixed-system SuperLU solve per runner."""

import ctypes
import platform
import subprocess
from pathlib import Path
from time import perf_counter

import numpy as np
import scipy
from scipy.sparse.linalg import splu

from ssta_model.core.advection_acceleration import _buffers
from ssta_model.file_identity import digest


def apple_simd():
    if platform.system() != "Darwin" or platform.machine() != "arm64":
        return False
    return (
        subprocess.check_output(["sysctl", "-n", "hw.optional.neon"], text=True).strip()
        == "1"
    )


class Stream:
    """Use the admitted native ABI; only transport and its accounting change."""

    def __init__(self, base, directory):
        source = Path(__file__).parents[1] / "physics/stream.c"
        self.path = directory / "stream.dylib"
        flags = [
            "-O3",
            "-fno-fast-math",
            "-ffp-contract=off",
            "-dynamiclib",
            "-fPIC",
            "-install_name",
            "stream.dylib",
        ]
        subprocess.run(["cc", *flags, str(source), "-o", str(self.path)], check=True)
        self.identity = dict(
            source=digest(source), binary=digest(self.path), flags=flags
        )
        self.lib = ctypes.CDLL(str(self.path))
        self.rhs = self.lib.muscl_rhs
        self.account = self.lib.muscl_account
        self.rhs.argtypes = base.library.muscl_rhs.argtypes
        self.account.argtypes = base.library.muscl_account.argtypes
        # The graph identity belongs to native admission; policy.stream binds this binary.
        self.implementation = base.implementation
        self.check()

    def check(self):
        if not self.lib.standard_fp() or digest(self.path) != self.identity["binary"]:
            raise RuntimeError("Changed Stream binary or floating-point mode")

    def __call__(self, n, faces, *args, bins, east_count):
        o = len(args[13])
        _buffers(
            (*args, bins),
            (n, n) + (faces,) * 3 + (n,) * 6 + (faces, faces, o, n, n, faces, n, 2 * n),
            5,
        )
        self.rhs.argtypes[2].from_param(bins)
        if not 0 <= east_count <= faces or self.rhs(
            n, faces, *args[:11], east_count, *args[12:], o, bins.ctypes.data
        ):
            raise ValueError("Invalid Stream graph")

    def accumulate(self, *args, binned):
        n, m, o = map(len, (args[0], args[2], args[6]))
        _buffers(args, (n, n) + (m,) * 4 + (o,) * 3 + (6 * n, 5 * n), 2)
        if not binned or self.account(n, m, o, *args, 1):
            raise ValueError("Invalid Stream ledger")


def select(request, base, directory):
    if request not in ("auto", "C", "D", "R"):
        raise ValueError("Choose auto, C, D or R")
    if base is None:
        raise RuntimeError("No admitted native kernel; build with a compatible cc")
    # Runtime package requirements plus the actual SuperLU import, not an OS guess.
    if not (
        (1, 26) <= tuple(map(int, np.__version__.split(".")[:2])) < (2, 0)
        and (1, 14) <= tuple(map(int, scipy.__version__.split(".")[:2])) < (2, 0)
    ):
        raise RuntimeError(
            "Install the supported NumPy and SciPy versions from pyproject.toml"
        )
    if request in ("auto", "D"):
        try:
            if apple_simd():
                return "D", Stream(base, directory)
        except (OSError, subprocess.SubprocessError) as error:
            if request == "D":
                raise RuntimeError(
                    "Cannot build/load strict Stream; check cc or request C"
                ) from error
        if request == "D":
            raise RuntimeError("D requires Apple Silicon with NEON; request C")
    return ("R" if request == "R" else "C"), base


def advance50(grid, t, duration, boundary, method, *, cfl):
    """E04g-5d schedule at the legacy monthly adapter boundary only."""
    if method != "muscl" or cfl != 0.25 or not np.isfinite(duration) or duration <= 0:
        raise ValueError("Unexpected transport request")
    rate = float(grid.absolute_rate.max())
    n = max(1, int(np.ceil(duration / (0.5 / rate)))) if rate else 1
    state, info = grid._advance_steps(t, duration, boundary, method, 0.0, n)
    if not 0 <= info["max_absolute_face_CFL"] <= 0.5 + 1e-12:
        raise RuntimeError("Transport CFL exceeded")
    return state, info


class Direct:
    """DiffusionStepper evaluation protocol. No relaxed acceptance thresholds."""

    experimental_cfl = 0.5
    rtol = atol = None
    matrix = None
    count = 0

    class _Limits:
        # The monthly audit records experimental breaches; ours are fatal.
        @staticmethod
        def append(item):
            raise RuntimeError(f"Verification limit exceeded: {item}")

    breaches = _Limits()

    def prepare(self, matrix, lines):
        if self.matrix is not None or matrix.dtype != np.float64:
            raise ValueError("Changed LU system")
        self.factor = splu(
            matrix.tocsc(), permc_spec="MMD_AT_PLUS_A", diag_pivot_thresh=0
        )
        self._prepared_factor = self.factor
        self.matrix = matrix
        for array in (matrix.data, matrix.indices, matrix.indptr):
            array.flags.writeable = False

    def solve(self, matrix, b, **kwargs):
        if (
            matrix is not self.matrix
            or self.factor is not self._prepared_factor
            or b.dtype != np.float64
        ):
            raise ValueError("Incompatible LU system")
        start = perf_counter()
        x = self.factor.solve(b)
        self.elapsed = perf_counter() - start
        self.count += 1
        return x, 0

    def describe(self, row):
        row.update(
            algorithm="direct LU",
            preconditioner="none (MMD_AT_PLUS_A sparse LU)",
            cg_rtol=None,
            cg_atol=None,
            cg_status=None,
            iterations=0,
            linear_seconds=self.elapsed,
        )
        self.check(row, self.count)

    def check(self, row, i):
        if (
            row["algorithm"] != "direct LU"
            or row["rejected"]
            or not np.isfinite(row["true_algebraic_relative_residual"])
        ):
            raise RuntimeError(f"Invalid LU solve {i}")

    def bound(self, new, relative, maximum):
        if not (
            0 <= relative <= 1e-10 and 0 <= maximum <= 1e-6 and np.all(abs(new) <= 10)
        ):
            raise RuntimeError("Invalid thermal solution")

    def stage(self, kind, state, ratio):
        if not 0 <= ratio <= 1e-10 or not np.all(abs(state) <= 10):
            raise RuntimeError("Invalid stage")

    def month(self, ratio):
        if not 0 <= ratio <= 1e-8:
            raise RuntimeError("Monthly closure failed")
