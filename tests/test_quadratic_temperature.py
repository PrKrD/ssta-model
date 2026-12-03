import numpy as np
import pytest

from ssta_model.analysis.quadratic_temperature import (
    quadratic_allocation,
    relaxation_days,
)


def test_pure_heating_exact_endpoint_allocation():
    a, change, error = quadratic_allocation(
        np.zeros(2), np.array([2.0, -3.0]), np.array([[2.0, -3.0]]), np.zeros(2)
    )
    np.testing.assert_array_equal(a[0], [2.0, 4.5])
    np.testing.assert_array_equal(change, a.sum(0))
    np.testing.assert_array_equal(error, 0)


def test_linear_damping_quadratic_contraction():
    before = np.array([1.0, -2.0])
    after = 0.5 * before
    a, change, _ = quadratic_allocation(
        before, after, (after - before)[None], np.zeros(2)
    )
    assert np.all(a[0] < 0)
    np.testing.assert_allclose(change, -0.375 * before**2)


def test_closed_diffusion_conserves_heat_with_unequal_volumes():
    volume = np.array([1.0, 3.0])
    before = np.array([2.0, 0.0])
    delta = np.array([-0.3, 0.1])
    a, change, _ = quadratic_allocation(
        before, before + delta, delta[None], np.zeros(2)
    )
    np.testing.assert_allclose(volume @ delta, 0, atol=1e-15)
    assert volume @ change < 0
    np.testing.assert_allclose(volume @ a.sum(0), volume @ change)


def test_simultaneous_increments_close_without_cross_term_omission():
    before = np.array([0.7, -1.2])
    d = np.array([[0.3, 0.4], [-0.1, 0.2], [0.2, -0.3]])
    a, change, _ = quadratic_allocation(before, before + d.sum(0), d, np.zeros(2))
    np.testing.assert_allclose(a.sum(0), change, atol=1e-15)


def test_fixed_reference_changes_quadratic_allocation_not_increments():
    before = np.array([1.0, -2.0])
    d = np.array([[0.2, 0.6]])
    reference = np.array([0.3, -0.5])
    shifted, change, _ = quadratic_allocation(
        before, before + d[0], d, np.zeros(2), reference
    )
    explicit, other, _ = quadratic_allocation(
        before - reference, before + d[0] - reference, d, np.zeros(2)
    )
    np.testing.assert_allclose(shifted, explicit)
    np.testing.assert_allclose(change, other)


def test_nonzero_closure_residual_is_not_dropped():
    before = np.array([1.0])
    d = np.array([[0.5]])
    residual = np.array([0.3])
    a, change, _ = quadratic_allocation(before, np.array([1.8]), d, residual)
    assert a[-1, 0] != 0
    np.testing.assert_allclose(a.sum(0), change)
    with pytest.raises(AssertionError):
        quadratic_allocation(before, np.array([1.8]), d, np.zeros(1))


def test_observation_aggregation_precedes_quadratic_product():
    w = np.array([[0.25, 0.75]])
    before = np.array([1.0, -1.0])
    d = np.array([[0.5, 0.2]])
    residual = np.array([0.1, -0.1])
    after = before + d[0] + residual
    physical, _, _ = quadratic_allocation(before, after, d, residual)
    common, change, _ = quadratic_allocation(
        w @ before, w @ after, d @ w.T, w @ residual
    )
    np.testing.assert_allclose(common.sum(0), change)
    assert not np.allclose(common, physical @ w.T)


def test_absent_exchange_has_no_finite_timescale():
    rate, times = relaxation_days(np.array([50.0, 150.0]), np.array([0.0, 1 / 86400]))
    assert np.isnan(times["exchange"][0])
    assert times["exchange"][1] == 1
    assert times["combined"][0] == times["surface"][0]
    assert rate[0] > rate[1]
