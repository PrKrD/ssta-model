"""Controlled support, thermodynamic ordering and exchange-unit checks."""

import numpy as np
import pytest

from ssta_model.analysis.subsurface_anomaly import (
    aggregate_supported,
    brackets,
    exchange_terms,
    extract_base,
    overlap_operator,
)
from ssta_model.data.argo_fixed_layer import climatology


def test_linear_profile_native_H_and_below():
    z = np.broadcast_to(np.array([2.5, 10, 20, 40])[:, None], (4, 5))
    h = np.array([5, 10, 15, 1, 41])
    b, d = extract_base(2 * z + 1, brackets(z, h))
    np.testing.assert_allclose(b[:3], [11, 21, 31])
    np.testing.assert_allclose(d[:3], [21, 41, 41])
    assert np.isnan(b[3:]).all() and np.isnan(d[3:]).all()


def test_no_missing_interval_bridge_and_exact_sample():
    z = np.array([[0, 0], [10, 10], [20, 20], [30, 30]])
    t = z.astype(float)
    t[1, 0] = np.nan
    b, d = extract_base(t, brackets(z, np.array([15, 20])))
    assert np.isnan(b[0]) and np.isnan(d[0])
    assert b[1] == 20 and d[1] == 30


def test_deepest_exact_sample_has_no_below_extrapolation():
    z = np.array([[0.0], [10.0]])
    b, d = extract_base(z, brackets(z, np.array([10.0])))
    assert b[0] == 10 and np.isnan(d[0])


def test_invalid_depth_geometry():
    with pytest.raises(ValueError):
        brackets(np.array([[10.0], [5.0]]), np.array([7.0]))


def test_transport_weighting_and_missing_support():
    rows = np.array([0, 0, 1])
    op = overlap_operator(rows, np.array([1.0, 3.0, 2.0]), 2)
    np.testing.assert_allclose(
        aggregate_supported(op, np.array([2.0, 4.0, 7.0]), np.array([4.0, 2.0])),
        [3.5, 7],
    )
    result = aggregate_supported(op, np.array([2.0, np.nan, 7.0]), np.array([4.0, 2.0]))
    assert np.isnan(result[0]) and result[1] == 7


def test_native_interpolation_before_aggregation():
    z = np.broadcast_to(np.array([0.0, 10.0, 20.0])[:, None], (3, 2))
    b, _ = extract_base(z**2, brackets(z, np.array([5.0, 15.0])))
    assert b.mean() == 150  # replacing H by its mean would give100


def test_calendar_anomalies_fifteen_years():
    months = np.datetime64("2004-01", "M") + np.arange(180)
    x = np.arange(180)[:, None].astype(float)
    c, n, a = climatology(x, months, np.ones(180, bool), 15)
    assert np.all(n == 15)
    for m in range(12):
        np.testing.assert_allclose(a[m::12].mean(0), 0, atol=1e-14)
    np.testing.assert_allclose(a + c[months.astype(int) % 12], x)


def test_zero_anomaly_recovery_signs_and_heat_units():
    rate = np.array([1e-6, 2e-6])
    volume = np.array([10.0, 20.0])
    result = exchange_terms(np.zeros(2), np.array([1.0, -1.0]), rate, volume=volume)
    np.testing.assert_array_equal(result["incoming"], 0)
    np.testing.assert_array_equal(result["nonzero"], result["zero"])
    assert result["zero"][0] < 0 < result["zero"][1]
    result = exchange_terms(
        np.array([2.0, -2.0]), np.array([1.0, -1.0]), rate, volume=volume
    )
    np.testing.assert_allclose(
        result["incoming_heat_W"], 1025 * 3990 * volume * result["incoming"] / 86400
    )
    assert result["nonzero"][0] > 0 > result["nonzero"][1]
    with pytest.raises(ValueError):
        exchange_terms(np.ones(2), np.ones(2), -rate)


def test_coarse_net_transport_allocation_and_energy_conservation():
    # One coarse cell, B=8m³/s across area4m², two native pieces.
    area = np.array([1.0, 3.0])
    B = 8 * area / area.sum()
    theta = np.array([2.0, -1.0])
    volume = 100.0
    b = np.sum(B * theta) / B.sum()
    terms = exchange_terms(b, 0.0, B.sum() / volume, volume=volume)
    assert B.sum() == 8
    np.testing.assert_allclose(
        terms["incoming_heat_W"], 1025 * 3990 * np.sum(B * theta)
    )
    np.testing.assert_allclose(terms["incoming"], 86400 * np.sum(B * theta) / volume)


def test_calendar_subtraction_commutes_with_fixed_complete_transport_weights():
    months = np.datetime64("2004-01", "M") + np.arange(180)
    theta = np.stack([np.arange(180), np.arange(180) ** 2], axis=1).astype(float)
    _, _, local = climatology(theta, months, np.ones(180, bool), 15)
    weights = np.array([0.25, 0.75])
    _, _, aggregated = climatology(
        (theta @ weights)[:, None], months, np.ones(180, bool), 15
    )
    np.testing.assert_allclose(local @ weights, aggregated[:, 0], atol=2e-12)
