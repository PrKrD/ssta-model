"""Arithmetic experiments must never define the verification semantics."""

import importlib
import shutil
import subprocess
from pathlib import Path

import numpy as np
import pytest

from ssta_model.core.advection_acceleration import load_kernel
from tests.test_e04d import grid


@pytest.fixture(scope="module")
def compiler():
    with pytest.MonkeyPatch.context() as patch:
        patch.syspath_prepend(str(Path(__file__).resolve().parents[1] / "experiments"))
        yield importlib.import_module("e04g4c")


def test_isolation(compiler):
    for name in compiler.FLAGS:
        rhs, account = compiler.sources(name)
        assert ("if (bins)" not in rhs) == (name in compiler.SEPARATE)
        assert "muscl_rhs" not in account and "muscl_account" not in rhs
        assert ("e04g4c_simd.h" in rhs) == (name in compiler.SIMD)
    with pytest.raises(ValueError):
        compiler.sources("unknown")


@pytest.fixture(scope="module")
def build(compiler, tmp_path_factory):
    if not shutil.which("cc"):
        pytest.skip("Optional C compiler unavailable")
    path = tmp_path_factory.mktemp("arithmetic")
    if compiler.ARM:
        compiler.compile_all(path)
    else:
        lib = path / "guard.so"
        subprocess.run(
            [
                "cc",
                *compiler.STRICT,
                "-fPIC",
                "-shared",
                str(compiler.HERE / "e04g4c_guard.c"),
                "-lm",
                "-o",
                str(lib),
            ],
            check=True,
        )
        compiler.save(
            path / "build.json",
            dict(
                host=compiler.host(),
                guard=compiler.digest(lib),
                header=compiler.digest(compiler.HERE / "e04g4c_simd.h"),
            ),
        )
    return path, compiler.guard(path), load_kernel(path / "base")[0]


def test_strict_guard(compiler, build):
    _, guard, _ = build
    v = np.array([0.0, -0.0, np.nextafter(0.0, 1.0)])
    assert not guard.invalid(1, 3, 3, v, v, v, v, np.tile(v, 2))
    for bad in (np.nan, np.inf, -np.inf):
        bins = np.r_[v, 0.0, 0.0, bad]
        assert guard.invalid(1, 3, 3, v, v, v, v, bins)
        assert not guard.invalid(0, 3, 3, v, v, v, v, bins)
        assert guard.invalid(0, 3, 3, v, v, bins[3:], v, bins)
    assert compiler.environment(guard) == (0, np.finfo(float).tiny / 2)


def test_status_comparison(compiler, tmp_path):
    import xarray as xr

    compare = importlib.import_module("e04g4c_compare")
    ref = tmp_path / "ref.nc"
    path = tmp_path / "states.nc"
    d = xr.Dataset({"t": ("i", [0.0, -0.0, np.nan])}, attrs={"accepted": 1})
    d.to_netcdf(ref)
    d.to_netcdf(path)
    with pytest.raises(AssertionError):
        compare.exact_nc(ref, path)
    d.attrs.update(accepted=0, experimental=1, acceptance="not a production history")
    d.to_netcdf(path)
    assert compare.exact_nc(ref, path) == 3
    d.t.values[1] = 0.0
    d.to_netcdf(path)
    with pytest.raises(ValueError, match="bits"):
        compare.exact_nc(ref, path)


@pytest.mark.parametrize(
    "name", ["strict", "stream", "fast", "quick", "cached", "fused"]
)
def test_real_abi(compiler, build, name):
    if not compiler.ARM:
        pytest.skip("Apple Silicon compiler trial")
    path, guard, base = build
    k = compiler.Candidate(path, name, base, guard)
    g = grid(base)
    k.install(g)
    state = np.full(g.shape, 0.5)
    new, _ = g.step(state, 2.0, lambda _: (np.full(g.open_cell.shape, 0.5),))
    np.testing.assert_array_equal(new, state)
    field = np.random.default_rng(42).standard_normal(g.shape)

    def boundary(_):
        return (np.linspace(-0.9, 0.7, len(g.open_cell)),)

    for scale in (1.0, 1e-30):
        ref = grid(base)
        expected, _ = ref.step(field * scale, 2.0, boundary)
        actual, _ = g.step(field * scale, 2.0, boundary)
        if name in {"strict", "stream"}:
            assert actual.tobytes() == expected.tobytes()
            assert g._ledger.tobytes() == ref._ledger.tobytes()
        else:
            np.testing.assert_allclose(
                actual, expected, rtol=0, atol=3e-7 if name == "quick" else 1e-14
            )
    for bad in [np.inf, np.nan]:
        with pytest.raises(ValueError):
            g.rhs(np.full_like(g.volume, bad), boundary(0))
        with pytest.raises(ValueError):
            g.rhs(np.ones_like(g.volume), (np.full(g.open_cell.shape, bad),))
    k.check()
    probe = importlib.import_module("e04g4c_screen").arithmetic(k)
    assert probe["fused"] == -(2.0**-54)
    if name == "strict":
        assert probe["axpy"] == 0 and probe["sum"] == 1
