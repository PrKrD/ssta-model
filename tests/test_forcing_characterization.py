"""Controlled forcing estimators without observational processing or integration."""

import numpy as np
import pytest

from ssta_model.analysis.forcing_characterization import (
    apply,
    block_operator,
    combined_moments,
    moments,
    seasonal_prediction,
)


def test_area_operator_nan_and_conservation():
    mapping = np.array([[0, 0, 1, 1]])
    area = np.array([[1.0, 3.0, 2.0, 0.0]])
    active = np.array([[True, True, True, False]])
    op = block_operator(mapping, area, active, np.array([0, 1]))
    x = np.array([[[2.0, 6.0, 8.0, np.nan]]])
    np.testing.assert_allclose(apply(op, x, active), [[5, 8]])
    np.testing.assert_allclose(
        apply(op, np.where(active, 7.0, np.nan)[None], active), 7
    )
    with pytest.raises(ValueError):
        apply(op, np.array([[[np.nan, 6, 8, 0]]]), active)


def test_covariance_identity_survives_nonorthogonal_subset():
    x = np.arange(60.0)[:, None]
    q = np.sin(x / 5) + x / 60
    p = 0.7 * q + 0.3 * np.cos(x / 7)
    r = moments(q[:19], p[:19])
    assert abs(r["reconstruction_residual_covariance"][0]) > 0.001
    np.testing.assert_allclose(r["variance_identity_error"], 0, atol=1e-14)


def test_mechanism_sum_is_not_sum_of_variances():
    x = np.arange(20.0)[:, None]
    c = combined_moments(x, -0.5 * x)
    assert c[0] < 0
    assert np.var(x - 0.5 * x) < np.var(x) + np.var(-0.5 * x)


def test_real_seasonal_nested_fits_and_intercept():
    months = np.arange("2001-01", "2002-01", dtype="datetime64[M]")
    pcs = np.ones((12, 3))
    beta = np.arange(1.0, 5.0)[:, None, None]
    intercept = np.ones((4, 1)) * 10
    result = seasonal_prediction(pcs, beta, intercept, months)[:, 0]
    np.testing.assert_array_equal(
        result, [11, 11, 12, 12, 12, 13, 13, 13, 14, 14, 14, 11]
    )


def test_tendency_variance_scaling():
    x = np.arange(20.0)[:, None]
    h = 100.0
    scale = 86400 / (1025 * 3990 * h)
    q = moments(x, 0.4 * x)
    t = moments(x * scale, 0.4 * x * scale)
    np.testing.assert_allclose(t["target_variance"], q["target_variance"] * scale**2)
    np.testing.assert_allclose(
        t["reconstruction_residual_covariance"],
        q["reconstruction_residual_covariance"] * scale**2,
    )


def test_shared_polar_source_preserves_physical_heat():
    from ssta_model.analysis.forcing_characterization import shared_polar_tendency

    x = np.array([[1.0, 2.0], [4.0, 7.0]])
    area = np.ones_like(x)
    depth = np.array([[100.0, 200.0], [50.0, 50.0]])
    result = shared_polar_tendency(x, area, depth, np.array([90.0, 89.5]))
    np.testing.assert_allclose(result[0], 5 / 3)
    np.testing.assert_allclose(result[1], x[1])
    assert np.sum(area * depth * result) == pytest.approx(np.sum(area * depth * x))


def test_inactive_antarctic_cap_is_unchanged():
    from ssta_model.analysis.forcing_characterization import shared_polar_tendency

    x = np.array([[1.0, 2.0], [np.nan, np.nan]])
    area = np.array([[1.0, 1.0], [0.0, 0.0]])
    depth = np.array([[100.0, 100.0], [np.nan, np.nan]])
    result = shared_polar_tendency(x, area, depth, np.array([-89.5, -90.0]))
    np.testing.assert_array_equal(result, x)
