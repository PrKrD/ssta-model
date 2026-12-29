"""Independent thermal graph, projection, solve and native ABI checks."""

import ctypes
import shutil
from dataclasses import replace

import numpy as np
import pytest

from ssta_model.core import diffusion
from ssta_model.core.advection_acceleration import load_kernel
from ssta_model.core.solver_diagnostics import weighted_percentiles
from tests.test_horizontal_diffusion import setup


@pytest.fixture(scope="module")
def kernel(tmp_path_factory):
    if not shutil.which("cc"):
        pytest.skip("Optional C compiler unavailable")
    return load_kernel(tmp_path_factory.mktemp("thermal"))[0]


@pytest.mark.parametrize("polar", [True, False])
@pytest.mark.parametrize("sink", [True, False])
@pytest.mark.parametrize("dt", [21600, 43200])
def test_native_cn(kernel, polar, sink, dt):
    wet = np.ones((3, 4), bool)
    wet[1, 1:3] = False
    g, _, area, depth, _ = setup(
        lat=(90, 89.75, 89.5) if polar else (40, 35, 30),
        depth=20.0 + np.arange(12).reshape(3, 4) * 10,
        valid=wet,
    )
    other = replace(g, kernel=kernel)
    state = np.where(wet, np.sin(depth), np.nan)
    source = np.where(wet, depth - 60, np.nan)
    rate = np.where(wet, 1 / 86400, 0.0) if sink else None
    weights = (area * depth)[wet]
    ref = g.reduce(state, weights) / g.mass
    for v in (ref, np.zeros_like(ref), np.ones_like(ref), -ref):
        assert other.exchange(v).tobytes() == g.exchange(v).tobytes()
        assert other.expand(v).tobytes() == g.expand(v).tobytes()
    assert other.reduce(state, weights).tobytes() == g.reduce(state, weights).tobytes()
    assert not other.exchange(np.ones_like(ref)).any()
    assert ref @ other.exchange(ref) >= 0

    def advance(graph):
        records = []
        s = diffusion.DiffusionStepper(
            graph,
            depth,
            area,
            1025,
            3990,
            16.072239642825945,
            additional_rate=rate,
            diagnostics=records.append,
            rtol=1e-14,
            method="crank_nicolson",
        )
        y = state
        for _ in range(2):
            y, info = s.step(y, source, dt)
        assert [r["matrix_reused"] for r in records] == [False, True]
        return (
            y.tobytes(),
            info,
            [
                {k: v for k, v in r.items() if not k.endswith("_seconds")}
                for r in records
            ],
        )

    assert advance(other) == advance(g)


@pytest.mark.parametrize("field", ["mapping", "active", "left", "right"])
@pytest.mark.parametrize("bad", [-1, 999])
def test_bad_graph(kernel, field, bad):
    g = setup()[0]
    g.kernel = kernel
    getattr(g, field)[-1] = bad
    v = np.ones(len(g.mass))
    if field in ("left", "right"):
        with pytest.raises(ValueError, match="face"):
            g.exchange(v)
    else:
        with pytest.raises(ValueError, match="projection"):
            g.reduce(v.reshape(g.shape), v)
        with pytest.raises(ValueError, match="expansion"):
            g.expand(v)


def test_native_contract(kernel):
    g = replace(setup()[0], kernel=kernel)
    v = np.ones(len(g.mass))
    v.setflags(write=False)
    for operation in (g.exchange, g.expand):
        for bad in (
            v[::-1],
            v.astype("f4"),
            np.ndarray(v.shape, "f8", buffer=bytearray(v.nbytes + 1), offset=1),
        ):
            with pytest.raises(ctypes.ArgumentError):
                operation(bad)
        with pytest.raises(ValueError, match="extent"):
            operation(v[:-1])
        a = operation(v)
        assert a.flags.writeable and not np.shares_memory(a, operation(v))
    with pytest.raises(ValueError, match="extent"):
        g.reduce(v, v[:-1])


def test_false_success(kernel, monkeypatch):
    g, s, _, _, wet = setup()
    g.kernel = kernel
    monkeypatch.setattr(diffusion, "cg", lambda a, b, **kw: (kw["x0"], 0))
    with pytest.raises(RuntimeError, match="budget"):
        s.step(np.zeros(wet.shape), np.ones(wet.shape), 43200)


def test_area_midpoint_not_rank():
    v = np.array([9.0, 0.0, 1.0])
    w = np.array([1.0, 98.0, 1.0])
    expected = np.interp([0.95, 0.99], [0.49, 0.985, 0.995], [0.0, 1.0, 9.0])
    assert weighted_percentiles(v, w).tobytes() == expected.tobytes()
    assert not np.array_equal(expected, np.percentile(v, [95, 99]))
