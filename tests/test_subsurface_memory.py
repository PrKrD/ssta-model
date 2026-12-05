"""Lag isolation, joint pooling, constrained optima and physical source tests."""

import numpy as np
import pytest
from scipy.optimize import minimize

from ssta_model.analysis.expanded_forcing import anomalies
from ssta_model.analysis.subsurface_memory import (
    eligible_history,
    history_values,
    pooled_fit,
    predict,
    triangle_least_squares,
    weighted_errors,
)


def test_fold_lags_are_contiguous_and_never_cross_withheld_boundaries():
    months = np.datetime64("2004-01", "M") + np.arange(180)
    test = (np.arange(180) >= 60) & (np.arange(180) < 120)
    train = ~test
    td, rd = eligible_history(months, train), eligible_history(months, test)
    assert len(td[0]) == 96 and len(rd[0]) == 48
    assert np.all(train[td[0]]) and np.all(train[td[1]]) and np.all(train[td[2]])
    assert np.all(test[rd[0]]) and np.all(test[rd[2]])
    values = np.arange(180.0)[:, None]
    h = history_values(values, rd)
    np.testing.assert_equal(h[0, 0], [71.0, 63.0])
    broken = months.copy()
    broken[90:] += 1
    assert len(eligible_history(broken, test)[0]) == 36


def test_training_anomalies_ignore_heldout_perturbations():
    months = np.datetime64("2004-01", "M") + np.arange(180)
    y = np.sin(np.arange(180))[:, None]
    train = np.arange(60, 180)
    a, c = anomalies(y, months, train)
    z = y.copy()
    z[:60] += 10000
    b, d = anomalies(z, months, train)
    np.testing.assert_array_equal(c, d)
    np.testing.assert_array_equal(a[train], b[train])


def test_joint_partial_regression_recovers_overlapping_pc_and_memory():
    rng = np.random.default_rng(40)
    n = 70
    cells = 6
    pc = {True: rng.normal(size=(n, 2)), False: rng.normal(size=(n, 2))}
    north = np.array([1, 0, 1, 0, 1, 0], bool)
    h = rng.normal(size=(n, cells, 2))
    bins = np.repeat(np.arange(3), 2)
    for j in range(cells):
        h[:, j, 0] += pc[bool(north[j])][:, 0] * 3
    coef = np.array([[0.3, 0.2], [0.5, 0.1], [0.2, 0.4]])
    beta = rng.normal(size=(2, cells))
    y = predict(pc, h, bins, north, coef, beta)
    fitted, b, diag = pooled_fit(
        y, h, np.arange(1, cells + 1.0), bins, pc=pc, north=north
    )
    np.testing.assert_allclose(fitted, coef, atol=1e-12)
    np.testing.assert_allclose(b, beta, atol=1e-12)
    assert len(diag) == 3
    # Independent full weighted design, with local PC nuisance coefficients.
    design = np.zeros((n * cells, 2 * cells + 6))
    row = 0
    for j in range(cells):
        design[row : row + n, 2 * j : 2 * j + 2] = pc[bool(north[j])]
        design[row : row + n, 2 * cells + 2 * bins[j] : 2 * cells + 2 * bins[j] + 2] = (
            h[:, j]
        )
        design[row : row + n] *= np.sqrt(j + 1)
        row += n
    target = np.concatenate([y[:, j] * np.sqrt(j + 1) for j in range(cells)])
    direct = np.linalg.lstsq(design, target, rcond=None)[0]
    np.testing.assert_allclose(direct[2 * cells :].reshape(3, 2), fitted, atol=1e-12)


@pytest.mark.parametrize("rhs", [[-2, 3], [2, 2], [0.1, 0.2], [2, -1]])
def test_triangle_fit_matches_independent_constrained_ls(rhs):
    g = np.array([[4.0, 1.5], [1.5, 2.0]])
    c = np.array(rhs, float)
    a = triangle_least_squares(g, c)
    result = minimize(
        lambda x: x @ g @ x - 2 * c @ x,
        [0.2, 0.2],
        jac=lambda x: 2 * g @ x - 2 * c,
        bounds=[(0, None), (0, None)],
        constraints={
            "type": "ineq",
            "fun": lambda x: 1 - x.sum(),
            "jac": lambda x: -np.ones(2),
        },
        method="SLSQP",
        options={"ftol": 1e-13},
    )
    assert result.success
    np.testing.assert_allclose(a, result.x, atol=1e-7)
    assert np.all(a >= 0) and a.sum() <= 1


def test_constraint_is_not_clipping_unconstrained_coefficients():
    g = np.array([[4.0, 1.5], [1.5, 2.0]])
    c = np.array([4.0, 3.0])
    a = triangle_least_squares(g, c)
    clipped = np.maximum(np.linalg.solve(g, c), 0)
    clipped /= max(clipped.sum(), 1)
    assert a @ g @ a - 2 * c @ a < clipped @ g @ clipped - 2 * c @ clipped - 1e-5


def test_zero_state_signs_and_constant_low_frequency_exchange():
    bins = np.array([0, 1, 2])
    north = np.array([1, 0, 1], bool)
    pc = {True: np.zeros((4, 2)), False: np.zeros((4, 2))}
    a = np.array([[0.4, 0.3], [0.2, 0.7], [0.0, 1.0]])
    beta = np.ones((2, 3))
    np.testing.assert_array_equal(
        predict(pc, np.zeros((4, 3, 2)), bins, north, a, beta), 0
    )
    for sign in [-1, 1]:
        b = predict(pc, np.full((4, 3, 2), float(sign)), bins, north, a, beta)
        np.testing.assert_allclose(b, sign * a.sum(1)[None] + np.zeros((4, 3)))
        assert np.all((b - sign) * sign <= 0)


def test_physical_weighting_missing_support_and_units():
    p = np.array([[1.0, 2.0], [1.0, 2.0]])
    y = np.zeros_like(p)
    row = weighted_errors(
        p,
        y,
        np.array([1.0, 3.0]),
        np.array([1.0, 2.0]) / 86400,
        np.array([3.0, 1.0]),
        np.array([2.0, 1.0]),
    )
    assert row["temperature_MSE_K2"] == 3.25
    assert row["tendency_MSE_K2_day2"] == 12.25
    assert row["volume_weighted_temperature_MSE_K2"] == 1.75
    with pytest.raises(ValueError):
        weighted_errors(
            p, np.full_like(p, np.nan), np.ones(2), np.ones(2), np.ones(2), np.ones(2)
        )


def test_joint_fit_is_unchanged_by_heldout_targets_and_histories():
    rng = np.random.default_rng(71)
    months = np.datetime64("2004-01", "M") + np.arange(180)
    test = (np.arange(180) >= 60) & (np.arange(180) < 120)
    train = np.flatnonzero(~test)
    design = eligible_history(months, ~test)
    rows = design[0]
    y, t = rng.normal(size=(2, 180, 6))
    pcs = {h: rng.normal(size=(len(rows), 2)) for h in [True, False]}
    coefficients = []
    for perturb in [False, True]:
        yy, tt = y.copy(), t.copy()
        if perturb:
            yy[test] += 1000
            tt[test] -= 1000
        ya, _ = anomalies(yy, months, train)
        ta, _ = anomalies(tt, months, train)
        coefficients.append(
            pooled_fit(
                ya[rows],
                history_values(ta, design),
                np.arange(1, 7.0),
                np.repeat(np.arange(3), 2),
                pc=pcs,
                north=np.tile([True, False], 3),
                constrained=True,
            )[:2]
        )
    for a, b in zip(*coefficients):
        np.testing.assert_array_equal(a, b)


def test_rank_deficient_histories_are_explicit_and_not_regularized():
    coef, _, diag = pooled_fit(
        np.ones((8, 3)), np.zeros((8, 3, 2)), np.ones(3), np.arange(3), constrained=True
    )
    np.testing.assert_array_equal(coef, 0)
    assert all(d["rank"] == 0 and d["condition"] is None for d in diag)
