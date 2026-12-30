"""Experimental numerical policies must not relax the scientific service."""

import importlib

import numpy as np
import pytest
from scipy.sparse import csr_matrix
from scipy.sparse.linalg import LinearOperator

from ssta_model.services import Service, Thermal, configure
from tests.portable_history import ROOT, runners


@pytest.fixture
def study(monkeypatch):
    monkeypatch.syspath_prepend(str(ROOT / "experiments"))
    return importlib.import_module("e04g6b")


@pytest.mark.parametrize(
    "bad", ["FC0-12", "FC2-18", "LU64-36", "Q6-24", "CG64-6", "FC1-48"]
)
def test_boundary(study, bad):
    with pytest.raises(ValueError):
        study.policy(bad)


@pytest.mark.parametrize(
    "value", [(np.nan, 1, 1), (0.101, 1, 0), (0, 101, 0), (0, 1, 1.01)]
)
def test_stop(study, value):
    with pytest.raises(RuntimeError):
        study.health(*value)


@pytest.mark.parametrize("k", [1, 2, 3])
def test_line_iteration(study, k):
    fixed = importlib.import_module("e04g3_solver").fixed
    A = csr_matrix([[3.0, -0.1], [-0.1, 2.0]])
    p = LinearOperator((2, 2), matvec=lambda x: x / A.diagonal())
    x = np.array([0.2, -0.4])
    b = np.array([1.0, 2.0])
    y = study.correction(x, b, A, p, k, A.diagonal())
    np.testing.assert_array_equal(y, fixed(A, b, x, p, k))
    assert np.linalg.norm(b - A @ y) < np.linalg.norm(b - A @ x)
    with pytest.raises(RuntimeError, match="Noncontracting"):
        study.correction(x, b, A, -p, 2, A.diagonal())


def test_experimental_only(study, monkeypatch):
    r = runners()["L_control", "north"]
    configure(r, Service.INTERACTIVE)
    ev = study.Candidate(r, "FC2", False)
    ev.experimental_cfl = 0.5

    def step(*args, **kwargs):
        return np.ones(2), dict(
            solver_relative_residual=1e-5,
            maximum_budget_residual_w_m2=0.01,
            solver_iterations=0,
        )

    monkeypatch.setattr(r.s, "step", step)
    ev.mean = ev.signed = ev.alg = ev.error = ev.residual_s = ev.elapsed = 0.0
    with pytest.raises(RuntimeError, match="physical limits"):
        Thermal(r, ev).step(None, None, 43200)
    study.Measured(r, ev).step(None, None, 43200)
    assert ev.rows[0][1] == 0.01
    ev.fixed = None
    with pytest.raises(RuntimeError, match="physical limits"):
        study.Measured(r, ev).step(None, None, 43200)


def test_interaction_not_sum_of_norms(study):
    split = importlib.import_module("e04g6b_compare").split
    a = np.array([1.0, 2.0])
    t = np.array([0.25, -0.25])
    timing, solver, daily, total, cross, dot = split(a, a + t, a - t, a, np.ones(2))
    assert timing == solver == daily == 0.25
    assert cross == total == 0
    assert total**2 == timing**2 + daily**2 + dot


@pytest.mark.parametrize("method", ["P1", "P2", "X1", "SX1"])
def test_increment_history(study, method):
    from types import SimpleNamespace

    A = csr_matrix([[1.0, -0.01], [-0.01, 1.0]])
    runner = SimpleNamespace(s=SimpleNamespace(rho_cp=1.0))
    ev = study.Candidate(runner, method, False)
    ev.matrix = A
    ev.op = csr_matrix(np.eye(2))
    ev.area = ev.weight = np.ones(2)
    ev.area_sum = 2.0
    previous = np.zeros(2)
    older = np.zeros(2)
    for i in range(3):
        old = np.array([2.0, -3.0]) + i
        rhs = np.array([1.0, 2.0])
        startup = method == "SX1" and i < 2
        pred = (
            0
            if startup
            else previous + (previous - older if method in ("X1", "SX1") else 0)
        )
        expected = study.correction(
            old + pred, rhs, A, ev.op, 3 if startup else ev.fixed, ev.weight
        )
        actual, status = ev.solve(A, rhs, x0=old, rtol=1e-14, atol=0, maxiter=500)
        assert not status
        np.testing.assert_allclose(actual, expected, rtol=1e-14)
        ev.rows.append(i)
        older, previous = previous, actual - old


def test_intervention_requires_same_clock_and_bracket(study, monkeypatch):
    compare = importlib.import_module("e04g6b_compare")
    control = dict(initial="start", state="own")
    key = "L_control/north/2010-02"
    ref = dict(initial="start", state="reference", dt=43200, solves=56)
    sources = {
        "base": {"records": {"L_control/north/2010-01": {"state": "start"}}},
        "uLU64-12": {"records": {key: ref}},
    }
    monkeypatch.setattr(compare, "result", sources.__getitem__)
    args = ("dSX1-12", "north", 25, 12, control)
    pair = ["start", "reference"]
    compare.check_donors(*args, pair)
    compare.check_donors("uSX1-12", *args[1:], ["start", "own"])
    for wrong in (["start", "own"], ["wrong", "reference"]):
        with pytest.raises(AssertionError):
            compare.check_donors(*args, wrong)
    for k, v in (("initial", "stale"), ("dt", 86400), ("solves", 55)):
        with monkeypatch.context() as mp:
            mp.setitem(ref, k, v)
            with pytest.raises(AssertionError):
                compare.check_donors(*args, pair)


def test_signed_heat_and_startup(study):
    defects = importlib.import_module("e04g6b_results").defects
    health = [[0, p, 2, s, 0] for p, s in [(1, 1), (2, -1), (4, -2), (3, 2)]]
    x = defects([{"health": health}] * 2, 10)
    assert x["peak_by_position"] == [1, 2, 4] and x["mature_peak"] == 3
    assert x["positive"] == 4 and x["count"] == 8
    assert x["signed_J_m2"] == 0 and x["absolute_J_m2"] == 160


def test_decomposition_keeps_both_scopes(study):
    reduce_scopes = importlib.import_module("e04g6b_summary").decomposition
    row = [1, 0, 1, 0, 1, -2]
    scopes = {
        k: {"SX1": {"mask": [row] * n}} for k, n in [("annual", 12), ("sustained", 60)]
    }
    output = reduce_scopes(scopes)
    assert output["annual"]["SX1"]["mask"] == [12, 1, 0, 1, 0, 1, 0, -2]
    assert output["sustained"]["SX1"]["mask"][0] == 60
