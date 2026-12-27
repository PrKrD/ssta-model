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


def load_kernel(cache=Path("runs/advection_kernel_cache")):
    compiler = shutil.which("cc")
    if not compiler:
        raise RuntimeError(
            "Optional C kernel needs a C compiler; use the NumPy fallback"
        )
    source = Path(__file__).resolve().parents[1] / "physics/muscl_kernel.c"
    version = subprocess.check_output([compiler, "--version"], text=True)
    flags = [
        "-O2",
        "-fno-fast-math",
        "-ffp-contract=off",
        "-dynamiclib" if platform.system() == "Darwin" else "-shared",
        "-fPIC",
    ]
    identity = hashlib.sha256(
        source.read_bytes()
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
                [compiler, *flags, str(source), "-o", str(target)],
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
    function = library.muscl_rhs
    f = np.ctypeslib.ndpointer(dtype=np.float64, ndim=1, flags="C_CONTIGUOUS")
    i = np.ctypeslib.ndpointer(dtype=np.int64, ndim=1, flags="C_CONTIGUOUS")
    b = np.ctypeslib.ndpointer(dtype=np.bool_, ndim=1, flags="C_CONTIGUOUS")
    function.argtypes = [
        ctypes.c_int64,
        ctypes.c_int64,
        f,
        f,
        f,
        i,
        i,
        i,
        i,
        i,
        i,
        b,
        b,
        i,
        i,
        f,
        f,
        f,
        f,
        f,
    ]
    function.restype = None
    function.library = library
    function.implementation = dict(
        build=identity,
        source=hashlib.sha256(source.read_bytes()).hexdigest(),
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
