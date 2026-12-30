"""Private precision specialisations of the pinned E04g-4a transport loops."""

import ctypes as ct
import hashlib
import platform
import subprocess
from pathlib import Path
from time import perf_counter

import numpy as np

from ssta_model.core.advection_acceleration import _buffers

SOURCE = Path(__file__).resolve().parents[1] / "src/ssta_model/physics/muscl_kernel.c"
VARIANTS = ("wide", "store", "mixed", "face", "packed")


def specialise(kind):
    if (
        kind not in VARIANTS
        or hashlib.sha256(SOURCE.read_bytes()).hexdigest()
        != "79091e257bc089256746782c747061d71c466c99f97f1d0ee009ee448f5949a1"
    ):
        raise ValueError("Unknown precision or changed base kernel")
    code = SOURCE.read_text()
    if kind != "wide":
        code = code.replace("double *sx, double *sy", "float *sx, float *sy")
    if kind in ("mixed", "face", "packed"):
        code = (
            code.replace("double mc(double a, double b)", "float mc(float a, float b)")
            .replace("double magnitude", "float magnitude")
            .replace("fmin(", "fminf(")
            .replace("fabs(", "fabsf(", 3)
            .replace("copysign(", "copysignf(")
            .replace("2.0*", "2.0f*")
            .replace("0.5*fabsf", "0.5f*fabsf")
            .replace("a*b>0.0 ?", "a*b>0.0f ?")
            .replace("magnitude,a) : 0.0;", "magnitude,a) : 0.0f;")
        )
    if kind in ("face", "packed"):
        code = code.replace("double *q,", "float *q,")
    if kind == "packed":
        # Standalone only. Keep signed bins and their inputs separately assessable.
        rhs, account = code.split("int muscl_account")
        for key in ("t", "volume", "flux", "boundary", "rate"):
            rhs = rhs.replace("double *" + key + ",", "float *" + key + ",")
        rhs = (
            rhs.replace("double slope", "float slope")
            .replace("0.5 : -0.5", "0.5f : -0.5f")
            .replace("double outward", "float outward")
            .replace("double transport=flux", "double transport=(double)flux")
        )
        code = rhs + "int muscl_account" + account
    return code


def build(folder, kind):
    src = folder / (kind + ".c")
    lib = folder / (kind + ".so")
    flags = [
        "-O2",
        "-fno-fast-math",
        "-ffp-contract=off",
        "-dynamiclib" if platform.system() == "Darwin" else "-shared",
        "-fPIC",
    ]
    with src.open("x") as f:
        f.write(specialise(kind))
    if lib.exists():
        raise FileExistsError(lib)
    t = perf_counter()
    subprocess.run(["cc", *flags, str(src), "-o", str(lib)], check=True)
    return dict(
        seconds=perf_counter() - t,
        flags=flags,
        compiler=subprocess.check_output(["cc", "--version"], text=True),
    )


class Kernel:
    def __init__(self, folder, kind, base):
        self.kind = kind
        self.implementation = base.implementation
        self.lib = ct.CDLL(str((folder / (kind + ".so")).resolve()))

        def vector(dtype):
            return np.ctypeslib.ndpointer(
                dtype=dtype, ndim=1, flags="C_CONTIGUOUS,ALIGNED"
            )

        d, f, i, j, b = map(vector, ("f8", "f4", "i4", "i8", "?"))
        self.slope = np.float64 if kind == "wide" else np.float32
        self.face = np.float32 if kind in ("face", "packed") else np.float64
        a = f if kind == "packed" else d
        q = vector(self.face)
        z = ct.c_int64
        self.rhs = self.lib.muscl_rhs
        self.rhs.argtypes = (
            [z, z, a, a, a]
            + [i] * 6
            + [b, b, z, i, a, vector(self.slope), vector(self.slope), q, a, z, d]
        )
        self.account = self.lib.muscl_account
        self.account.argtypes = [z, z, z, d, d, d, i, i, q, j, d, d, d, d, ct.c_int]

    def __call__(self, n, faces, *args, bins, east_count):
        o = len(args[13])
        _buffers(
            (*args, bins),
            (n, n) + (faces,) * 3 + (n,) * 6 + (faces, faces, o, n, n, faces, n, 2 * n),
            5,
        )
        if not 0 <= east_count <= faces or self.rhs(
            n, faces, *args[:11], east_count, *args[12:], o, bins
        ):
            raise ValueError("Invalid experimental graph")

    def accumulate(self, *args, binned):
        n, m, o = map(len, (args[0], args[2], args[6]))
        _buffers(args, (n, n) + (m,) * 4 + (o,) * 3 + (6 * n, 5 * n), 2)
        if not binned or self.account(n, m, o, *args, 1):
            raise ValueError("Invalid experimental ledger")

    def install(self, g):
        if self.kind == "packed":
            raise ValueError("Standalone only")
        g._sx = np.empty(len(g.active), self.slope)
        g._sy = np.empty_like(g._sx)
        g._q = np.empty(len(g.flux), self.face)
        g.kernel = self
