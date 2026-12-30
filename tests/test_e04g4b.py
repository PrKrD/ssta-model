"""Precision probes are explicit experimental services, not accepted histories."""

import ctypes
import importlib
import shutil
from pathlib import Path

import numpy as np
import pytest
from scipy.sparse import csc_matrix

from ssta_model.core.advection_acceleration import load_kernel
from tests.test_e04d import grid


@pytest.fixture(scope="module")
def experiment():
    with pytest.MonkeyPatch.context() as patch:
        patch.syspath_prepend(str(Path(__file__).resolve().parents[1] / "experiments"))
        yield importlib.import_module("e04g4b")


@pytest.fixture(scope="module")
def kernels(experiment, tmp_path_factory):
    if not shutil.which("cc"):
        pytest.skip("Optional C compiler unavailable")
    path = tmp_path_factory.mktemp("precision")
    experiment.compile_trials(path)
    base = load_kernel(path / "base")[0]
    return {k: experiment.Kernel(path, k, base) for k in experiment.VARIANTS}


@pytest.mark.parametrize("kind", ["wide", "store", "mixed", "face"])
def test_precision_faces(kernels, kind):
    kernel = kernels[kind]
    g = grid(kernel)
    kernel.install(g)
    state = np.full(g.shape, 0.5)
    new, _ = g.step(state, 2.0, lambda _: (np.full(g.open_cell.shape, 0.5),))
    np.testing.assert_array_equal(new, state)
    assert g._q.dtype == (np.float32 if kind == "face" else np.float64)
    assert g._sx.dtype == (np.float64 if kind == "wide" else np.float32)
    assert g._ledger.dtype == np.float64
    field = np.random.default_rng(42).standard_normal(g.shape)

    def boundary(_):
        return (np.linspace(-0.9, 0.7, len(g.open_cell)),)

    expected, _ = grid(None).step(field, 2.0, boundary)
    actual, _ = g.step(field, 2.0, boundary)
    np.testing.assert_allclose(
        actual, expected, rtol=0, atol=1e-14 if kind == "wide" else 3e-7
    )
    if kind != "wide":
        assert not np.array_equal(actual, expected)
        g._sx = np.empty(len(g.active), dtype="f8")
        with pytest.raises(ctypes.ArgumentError):
            g.step(field, 2.0, boundary)


def test_no_implicit_packed_path(kernels):
    with pytest.raises(ValueError, match="Standalone"):
        kernels["packed"].install(grid(kernels["wide"]))


@pytest.mark.parametrize("policy", ["ir", "defect", "low", "direct"])
def test_original_system_residual(experiment, policy):
    A = csc_matrix([[3.1, -0.72], [-0.72, 1.3]])
    b = np.array([0.3491, -0.27])
    p = experiment.Precision(None, policy)
    p.prepare(A, None)
    x0 = np.linalg.solve(A.toarray(), b) + 1e-5
    x, status = p.solve(
        A, b, x0=x0, M=None, rtol=1e-14, atol=0, maxiter=500, callback=None
    )
    assert status == 0 and x.dtype == np.float64
    assert p.op.L.dtype == (np.float64 if policy == "direct" else np.float32)
    residual = np.linalg.norm(b - A @ x)
    if policy == "low":
        assert 1e-10 < residual < 1e-6
    elif policy == "defect":
        assert residual < 1e-10
    else:
        assert residual < 1e-13
    with pytest.raises(RuntimeError):
        p.bound(x, np.nan, 0)


def test_weak_update_feedback(experiment):
    probe = importlib.import_module("e04g4b_screen")
    a, b, c = probe.weak()["steady"][-1]
    assert b == 1 and a > 1 and abs(c - a) < 1e-11
    updates = importlib.import_module("e04g4b_updates")
    r = updates.losses(
        [(np.ones(3), 1 + np.array([1e-10, 1e-6, 0.0]))], np.array([75.0, 50.0, 20.0])
    )
    assert r["lost"] == 1 and r["nonzero"] == 2 and r["bands"] == [0, 0, 1]


def test_no_unknown_experiment(experiment):
    with pytest.raises(KeyError):
        experiment.Experiment("automatic")
    with pytest.raises(ValueError):
        experiment.specialise("automatic")
