"""Stand-alone solver evaluation must not change scientific acceptance."""

import importlib.util
import shutil
import subprocess
from pathlib import Path

import numpy as np
import pytest
from scipy.sparse import csc_matrix
from scipy.sparse.linalg import splu

from ssta_model.core.diffusion import DiffusionStepper
from tests.test_horizontal_diffusion import setup

EXP = Path(__file__).resolve().parents[1] / "experiments"
spec = importlib.util.spec_from_file_location("solver", EXP / "e04g3_solver.py")
solver = importlib.util.module_from_spec(spec)
spec.loader.exec_module(solver)


@pytest.fixture(scope="module")
def lib(tmp_path_factory):
    if not shutil.which("cc"):
        pytest.skip("Optional C compiler unavailable")
    path = tmp_path_factory.mktemp("lines") / "lines.so"
    subprocess.run(
        [
            "cc",
            "-O2",
            "-ffp-contract=off",
            "-fno-fast-math",
            "-shared",
            "-fPIC",
            str(EXP / "e04g3_lines.c"),
            "-o",
            str(path),
        ],
        check=True,
    )
    return path


@pytest.mark.parametrize("scale", [0.0, 1e-18, 1.0, -2.0])
def test_cyclic(lib, scale):
    n = 21
    eye = np.eye(n)
    A = csc_matrix(4 * eye - np.roll(eye, 1, 0) - np.roll(eye, -1, 0))
    factor = splu(A, permc_spec="NATURAL", diag_pivot_thresh=0)
    M = solver.lines(factor, lib)
    b = np.sin(np.arange(n)) * scale
    before = b.copy()
    np.testing.assert_allclose(M @ b, factor.solve(b), atol=1e-15 * abs(scale))
    np.testing.assert_array_equal(before, b)
    with pytest.raises(ValueError):
        solver.lines(splu(A), lib)


def system(records):
    wet = np.ones((3, 4), bool)
    wet[1, 2] = False
    g, _, area, depth, _ = setup(
        lat=(90, 89.75, 89.5), depth=20.0 + np.arange(12).reshape(3, 4) * 10, valid=wet
    )
    return (
        DiffusionStepper(
            g,
            depth,
            area,
            1025,
            3990,
            16.072239642825945,
            rtol=1e-14,
            method="crank_nicolson",
            diagnostics=records.append,
        ),
        np.where(wet, np.sin(depth), np.nan),
        np.where(wet, depth - 60, np.nan),
    )


@pytest.mark.parametrize("name", ["ref", "line", "fix1", "fix3", "cg7", "direct"])
def test_records(lib, name):
    rows = []
    s, x, q = system(rows)
    trial = solver.Trial(None, name, lib)
    for i in range(2):
        y, info = s.step(x, q, 43200, evaluation=trial)
        trial.check(rows[i], i)
        assert rows[i]["matrix_reused"] == bool(i)
        assert rows[i]["iterations"] == info["solver_iterations"]
        assert rows[i]["experimental"] == name
        assert rows[i]["conversion_roundoff_maximum_W_m2"] < 1e-6
        assert rows[i]["rejected"] == (
            rows[i]["physical_maximum_W_m2"] > 1e-6
            or rows[i]["physical_norm_relative_residual"] > 1e-10
        )
        if name == "fix1":
            assert rows[i]["rejected"] and rows[i]["cg_status"] is None
        if name in ("direct", "line", "ref"):
            other, _, _ = system([])
            np.testing.assert_allclose(
                y, other.step(x, q, 43200)[0], atol=1e-12, rtol=0
            )
    with pytest.raises(ValueError, match="Changed experimental system"):
        s.step(x, q, 21600, evaluation=trial)


@pytest.mark.parametrize("bad", [np.nan, np.inf, 101.0])
def test_termination(bad):
    trial = solver.Trial(None, "fix2", None)
    with pytest.raises(RuntimeError):
        trial.bound(np.array([bad]), 0.0, 0.0)
    with pytest.raises(RuntimeError):
        trial.bound(np.ones(1), 0.0, bad)
    with pytest.raises(RuntimeError):
        trial.stage("B", np.ones(1), bad)
    with pytest.raises(RuntimeError):
        trial.month(bad)
    with pytest.raises(RuntimeError):
        trial.stage("A", np.ones(1), 1e-9)
    with pytest.raises(ValueError):
        solver.Trial(None, "fix0", None)


def test_defaults_fail_closed(monkeypatch):
    from ssta_model.core import diffusion

    s, x, q = system([])
    monkeypatch.setattr(diffusion, "cg", lambda A, b, **kw: (kw["x0"], 0))
    with pytest.raises(RuntimeError, match="budget verification failed"):
        s.step(x, q, 43200)
