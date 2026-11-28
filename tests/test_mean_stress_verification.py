"""Controlled averaging and support checks; no scientific inputs needed."""

import numpy as np
import pytest

from ssta_model.analysis.mean_stress_verification import paired, temporal_mean


def test_equal_and_day_weighted_rates():
    a = np.array([[1.0, 2.0], [3.0, 6.0]], dtype="f4")
    np.testing.assert_array_equal(temporal_mean(a), [2.0, 4.0])
    np.testing.assert_allclose(temporal_mean(a, [31, 28]), (a[0] * 31 + a[1] * 28) / 59)
    assert temporal_mean(a).dtype == np.float64
    assert temporal_mean(a, dtype=np.float32).dtype == np.float32


def test_averaging_does_not_convert_rates_or_compute_stress_from_winds():
    a = np.full((192, 2), 0.125, dtype="f4")
    np.testing.assert_array_equal(temporal_mean(a), [0.125, 0.125])
    np.testing.assert_allclose(
        temporal_mean(a, np.ones(192) * 30), [0.125, 0.125], rtol=0, atol=1e-15
    )


def test_missing_or_nonfinite_months_are_not_zero_filled():
    a = np.array([[1.0, np.nan, np.inf], [3.0, 4.0, 5.0]])
    with np.errstate(invalid="ignore"):
        result = temporal_mean(a)
        weighted = temporal_mean(a, [1, 2])
    assert result[0] == 2 and np.isnan(result[1:]).all()
    assert np.isnan(weighted[1:]).all()


def test_invalid_weights_and_dimensions():
    for weights in [[0, 1], [np.nan, 1], [1], [-1, 1]]:
        with pytest.raises(ValueError):
            temporal_mean(np.ones((2, 3)), weights)
    with pytest.raises(ValueError):
        temporal_mean(np.ones(2))


def test_paired_masks_and_separate_ocean_statistics():
    a = np.array([1.0, 2.0, np.nan, 100.0])
    b = np.array([1.0, np.nan, 3.0, 0.0])
    s = paired(a, b, np.array([True, True, True, False]))
    assert s["a_only"] == s["b_only"] == 1
    assert s["global"]["common"] == 2 and s["global"]["max_absolute"] == 100
    assert s["ocean"]["common"] == 1 and s["ocean"]["rms"] == 0
