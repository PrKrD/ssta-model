"""Explicit optional local C acceleration; numerical module does not compile files."""

import ctypes
import hashlib
import json
import platform
import shutil
import subprocess
from pathlib import Path
from time import perf_counter

import numpy as np


def _buffers(arrays, lengths, outputs):
    """Check extents and ownership before ctypes checks dtype and layout."""
    for j, (a, size) in enumerate(zip(arrays, lengths, strict=True)):
        if (
            not isinstance(a, np.ndarray)
            or a.shape != (size,)
            or np.ma.isMaskedArray(a)
        ):
            raise ValueError("Invalid native vector extent")
        if j >= len(arrays) - outputs and (
            not a.flags.writeable or any(np.may_share_memory(a, b) for b in arrays[:j])
        ):
            raise ValueError("Native outputs must be writable and disjoint")


def load_kernel(cache=Path("runs/advection_kernel_cache")):
    compiler = shutil.which("cc")
    if not compiler:
        raise RuntimeError(
            "Optional C kernel needs a C compiler; use the NumPy fallback"
        )
    source = Path(__file__).resolve().parents[1] / "physics/muscl_kernel.c"
    thermal = source.with_name("thermal_kernel.c")
    sources = source.read_bytes() + b"\0" + thermal.read_bytes()
    version = subprocess.check_output([compiler, "--version"], text=True)
    flags = [
        "-O2",
        "-fno-fast-math",
        "-ffp-contract=off",
        "-dynamiclib" if platform.system() == "Darwin" else "-shared",
        "-fPIC",
    ]
    identity = hashlib.sha256(
        sources
        + json.dumps([version, flags, platform.platform(), platform.machine()]).encode()
    ).hexdigest()
    cache = Path(cache) / "verified-v2"
    cache.mkdir(parents=True, exist_ok=True)
    target = cache / f"{identity}.dylib"
    receipt = target.with_suffix(".sha256")
    started = perf_counter()
    compiled = False
    if target.is_symlink() or receipt.is_symlink():
        raise ValueError("Unexpected compiled MUSCL cache link")
    if not target.exists() and not receipt.exists():
        # Reserve a fresh identity before compiling. Never repair partial products.
        with receipt.open("x") as f:
            subprocess.run(
                [compiler, *flags, str(source), str(thermal), "-o", str(target)],
                check=True,
                capture_output=True,
                text=True,
            )
            f.write(hashlib.sha256(target.read_bytes()).hexdigest())
        compiled = True
    if not target.is_file() or not receipt.is_file():
        raise ValueError("Incomplete compiled MUSCL cache")
    binary = hashlib.sha256(target.read_bytes()).hexdigest()
    if binary != receipt.read_text():
        raise ValueError("Compiled MUSCL checksum mismatch")
    library = ctypes.CDLL(str(target.resolve()))
    rhs = library.muscl_rhs
    f = np.ctypeslib.ndpointer(dtype=np.float64, ndim=1, flags="C_CONTIGUOUS,ALIGNED")
    i = np.ctypeslib.ndpointer(dtype=np.int64, ndim=1, flags="C_CONTIGUOUS,ALIGNED")
    b = np.ctypeslib.ndpointer(dtype=np.bool_, ndim=1, flags="C_CONTIGUOUS,ALIGNED")
    index = np.ctypeslib.ndpointer(dtype=np.int32, ndim=1, flags="C_CONTIGUOUS,ALIGNED")
    size = ctypes.c_int64
    rhs.argtypes = (
        [size, size]
        + [f] * 3
        + [index] * 6
        + [b, b, size, index]
        + [f] * 5
        + [size, ctypes.c_void_p]
    )
    rhs.restype = ctypes.c_int
    account = library.muscl_account
    account.argtypes = [
        size,
        size,
        size,
        f,
        f,
        f,
        index,
        index,
        f,
        i,
        f,
        f,
        f,
        f,
        ctypes.c_int,
    ]
    account.restype = ctypes.c_int

    def function(n, faces, *arrays, bins=None, east_count=None):
        openings = len(arrays[13])
        lengths = (
            (n, n) + (faces,) * 3 + (n,) * 6 + (faces, faces, openings, n, n, faces, n)
        )
        if east_count is None:
            east_count = int(np.searchsorted(arrays[11], 1))
        if not 0 <= east_count <= faces:
            raise ValueError("Invalid native face split")
        if bins is None:
            _buffers(arrays, lengths, 4)
        else:
            _buffers((*arrays, bins), (*lengths, 2 * n), 5)
            f.from_param(bins)
        status = rhs(
            n,
            faces,
            *arrays[:11],
            east_count,
            *arrays[12:],
            openings,
            None if bins is None else bins.ctypes.data,
        )
        if status:
            kind = {1: "slope neighbour", 2: "face cell", 3: "boundary"}[status]
            raise ValueError(f"Invalid native {kind} index")

    def accumulate(
        t,
        divergence,
        flux,
        left,
        right,
        q,
        cells,
        incoming,
        outgoing,
        sums,
        work,
        *,
        binned=False,
    ):
        n, faces, openings = len(t), len(flux), len(cells)
        arrays = (
            t,
            divergence,
            flux,
            left,
            right,
            q,
            cells,
            incoming,
            outgoing,
            sums,
            work,
        )
        lengths = (n, n) + (faces,) * 4 + (openings,) * 3 + (6 * n, 5 * n)
        _buffers(arrays, lengths, 2)
        status = account(n, faces, openings, *arrays, binned)
        if status:
            raise ValueError(
                "Invalid native accounting face"
                if status == 1
                else "Invalid native open cell"
            )

    faces_op = library.thermal_faces
    faces_op.argtypes = [size, size, i, i, f, f, f, f]
    reduce_op = library.thermal_reduce
    reduce_op.argtypes = [size, size, size, i, i, f, f, f]
    expand_op = library.thermal_expand
    expand_op.argtypes = [size, size, size, i, i, f, f]

    def exchange(g, state):
        n, count = len(g.mass), len(g.left)
        out = np.zeros(n)
        arrays = (g.left, g.right, g.conductance, state, out, np.zeros(n))
        _buffers(arrays, (count,) * 3 + (n,) * 3, 2)
        if faces_op(n, count, *arrays):
            raise ValueError("Invalid thermal face index")
        return out

    def reduce(g, field, weights):
        n, wet = len(g.mass), len(g.active)
        out = np.zeros(n)
        arrays = (g.active, g.mapping, field, weights, out)
        _buffers(arrays, (wet, wet, len(field), wet, n), 1)
        if reduce_op(n, len(field), wet, *arrays):
            raise ValueError("Invalid thermal projection index")
        return out

    def expand(g, state):
        n, wet = len(g.mass), len(g.active)
        out = np.full(g.shape, np.nan)
        arrays = (g.active, g.mapping, state, out.ravel())
        _buffers(arrays, (wet, wet, n, out.size), 1)
        if expand_op(n, out.size, wet, *arrays):
            raise ValueError("Invalid thermal expansion index")
        return out

    function.exchange = exchange
    function.reduce = reduce
    function.expand = expand
    function.accumulate = accumulate
    function.library = library
    function.implementation = dict(
        build=identity,
        source=hashlib.sha256(sources).hexdigest(),
        binary=binary,
        wrapper=hashlib.sha256(Path(__file__).read_bytes()).hexdigest(),
    )
    return function, {
        "implementation": function.implementation,
        "identity": identity,
        "compiled": compiled,
        "compile_load_seconds": perf_counter() - started,
        "compiler": version.splitlines()[0],
        "flags": flags,
    }
