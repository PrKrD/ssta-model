"""Integrated float64 policy, reuse, fail-closed gates and projection clocks."""

import importlib
from pathlib import Path

import numpy as np
import pytest
from scipy.sparse import csr_matrix
from scipy.sparse.linalg import LinearOperator, splu


@pytest.fixture(scope="module")
def engine():
    with pytest.MonkeyPatch.context() as patch:
        patch.syspath_prepend(str(Path(__file__).resolve().parents[1] / "experiments"))
        yield importlib.import_module("e04g4d")


def test_float64_matrix(engine):
    assert set(engine.POLICIES.values()) == {
        (k, s) for k in ("ref", "stream", "cached") for s in ("ref", "direct")
    }
    with pytest.raises(KeyError):
        engine.Experiment("quick")
    with pytest.raises(ValueError):
        engine.StrictTransport("quick", None, None)


@pytest.mark.parametrize("name", ["ref", "direct"])
def test_operator_binding(engine, name):
    a = csr_matrix([[3.0, -0.3], [-0.3, 1.0]])
    line = splu(a.tocsc())
    s = engine.Solver(None, name)
    s.prepare(a, line)

    def solve(A, b):
        return s.solve(
            A,
            b,
            x0=np.zeros(2),
            M=LinearOperator(a.shape, matvec=line.solve),
            rtol=1e-14,
            atol=0,
            maxiter=500,
            callback=None,
        )

    for rhs in (np.array([0.5, -0.4]), np.array([1e-18, 2e-18])):
        x, code = solve(a, rhs)
        assert not code and x.dtype == np.float64
        np.testing.assert_allclose(a @ x, rhs, rtol=1e-14, atol=0)
    with pytest.raises(ValueError):
        solve(a.copy(), rhs)
    with pytest.raises(ValueError):
        solve(a, rhs.astype("f4"))
    with pytest.raises(ValueError):
        s.prepare(a, line)
    with pytest.raises(ValueError):
        a.data[0] = 0
    if name == "direct":
        s.op = line
        with pytest.raises(ValueError):
            solve(a, rhs)
        row = dict(true_algebraic_relative_residual=1e-16, rejected=False)
        s.op = s.factor
        s.describe(row)
        assert (
            row["algorithm"] == "direct LU"
            and row["cg_status"] is row["cg_rtol"] is None
        )


def test_no_exploratory_tolerance(engine):
    s = engine.Solver(None, "direct")
    with pytest.raises(ValueError):
        s.breaches.append(("physical", 1.0, 0.0))
    with pytest.raises(RuntimeError):
        s.stage("B", np.zeros(1), 1.01e-10)
    with pytest.raises(RuntimeError):
        s.month(1.01e-8)
    with pytest.raises(RuntimeError):
        s.month(np.nan)


def test_policy_mismatch_before_resume(engine, tmp_path, monkeypatch):
    bench = importlib.import_module("e04g3_bench")
    from ssta_model import headless

    monkeypatch.setattr(engine.Experiment, "directory", tmp_path)
    monkeypatch.setattr(bench, "admit", lambda _: (None, {}, None))
    monkeypatch.setattr(
        headless,
        "GuardedHistory",
        lambda *a, **kw: type("History", (), {"identity": {}}),
    )
    (tmp_path / "sR").mkdir()
    bench.save(
        tmp_path / "sR/trial.json",
        dict(
            policy="R",
            experimental=True,
            inputs={},
            **engine.Experiment("R").identity(),
        ),
    )
    with pytest.raises(ValueError, match="matched experiment"):
        bench.run("C", "rC", 2, "sR", experiment=engine.Experiment("C"))


def test_ordinary_projection(engine):
    c = importlib.import_module("e04g4d_compare")
    v = c.projections({"ordinary_integration": [0, 337.0], "integration": [0, 376.0]})
    assert v["10"]["decadal"] == pytest.approx(3652.425 + 10)
    assert v["4x250"]["annual"] == 4 * v["250"]["annual"]
    assert (
        c.effect({"H": {"time": [0, 20]}, "R": {"time": [0, 15]}}, "HR", "time")[
            "saved"
        ]
        == 0.25
    )
