"""Controlled identities for the offline saved-regression investigation."""

import numpy as np
import pytest

from ssta_model.analysis.eof_wind_stress import (
    mean_climatology,
    mean_prediction,
    statistics,
)


def test_linear_mean_equals_explicit_prediction_with_intercept_once():
    pcs = np.array([[2.0, 1.0], [4.0, -2.0], [3.0, 4.0]])
    beta = np.arange(12.0).reshape(2, 2, 3)
    intercept = np.ones((2, 3)) * 0.3
    expected = (np.einsum("tk,kij->tij", pcs, beta) + intercept).mean(axis=0)
    actual, contribution = mean_prediction(beta, intercept, pcs)
    np.testing.assert_allclose(actual, expected)
    np.testing.assert_allclose(actual - contribution, intercept)


def test_fitted_anomaly_mean_is_target_mean_even_for_uncentred_predictors():
    pcs = np.array([[2.0, 1.0], [4.0, -2.0], [3.0, 4.0]])
    beta = np.array([[0.1, 0.2], [0.3, 0.4]])
    target_mean = np.array([0.0, 0.0])
    intercept = target_mean - pcs.mean(axis=0) @ beta
    actual, contribution = mean_prediction(beta, intercept, pcs)
    np.testing.assert_allclose(actual, target_mean, atol=1e-16)
    assert np.max(abs(contribution)) > 0.1
    # Omitting the fitted intercept would produce an erroneous nonzero mean.
    assert np.max(abs(intercept)) > 0.1


def test_climatology_uses_sample_month_counts_not_uniform_cycle():
    climatology = np.arange(1.0, 13.0)[:, None]
    months = np.array([1, 1, 2])
    np.testing.assert_allclose(mean_climatology(climatology, months), [4 / 3])
    np.testing.assert_allclose(mean_climatology(climatology, np.arange(1, 13)), [6.5])
    climatology[11] = np.nan  # unrequested missing month must not contaminate mean
    np.testing.assert_allclose(mean_climatology(climatology, months), [4 / 3])


def test_missing_coefficients_and_climatology_stay_missing():
    beta = np.array([[1.0, np.nan]])
    result, _ = mean_prediction(beta, np.zeros(2), np.zeros((3, 1)))
    assert result[0] == 0 and np.isnan(result[1])
    climatology = np.ones((12, 2))
    climatology[0, 1] = np.nan
    assert np.isnan(mean_climatology(climatology, [1, 2])[1])


def test_validation_rejects_wrong_dimensions_and_months():
    with pytest.raises(ValueError):
        mean_prediction(np.ones((2, 3)), np.zeros(3), np.ones((4, 3)))
    with pytest.raises(ValueError):
        mean_prediction(np.ones((2, 3)), np.zeros(3), np.full((4, 2), np.inf))
    with pytest.raises(ValueError):
        mean_climatology(np.ones((12, 3)), [0, 13])


def test_common_mask_statistics_and_undefined_correlation():
    a = np.array([1.0, 2.0, np.nan, 999.0])
    b = np.array([0.0, 1.0, 5.0, 0.0])
    s = statistics(a, b, [True, True, True, False])
    assert s["common"] == 2 and s["rms"] == 1 and s["mean"] == 1
    assert s["correlation"] == pytest.approx(1)
    assert statistics(np.zeros(2), np.ones(2), np.ones(2))["correlation"] is None
