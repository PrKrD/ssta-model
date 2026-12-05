"""Explicit source dates, original heat operator, conservative weights and contrasts."""

import numpy as np
import pytest

from ssta_model.analysis.circulation import OMEGA, ekman_pumping
from ssta_model.analysis.forcing_characterization import (
    apply,
    block_operator,
    shared_polar_tendency,
)
from ssta_model.analysis.unreconstructed_forcing import (
    MonthlyFields,
    contrasts,
    fixed_gradient_heating,
)
from ssta_model.physics.ekman_mean_gradient import transport_heating


def test_explicit_monthly_fields_keep_calendar_support_and_signed_values():
    months = np.datetime64("2008-02", "M") + np.arange(60)
    active = np.array([[True, False], [True, True]])
    t = np.broadcast_to(np.where(active, 2.0, np.nan), (60, 2, 2)).copy()
    t[1, 0, 0] = -3
    provider = MonthlyFields(months, t, -t, active, {"test": True})
    assert provider(2)[0][0, 0] == -3
    assert provider(2)[1][0, 0] == 3
    for bad in [0, 61, -1, 1.5]:
        with pytest.raises(ValueError):
            provider(bad)
    t[0, 0, 0] = np.nan
    with pytest.raises(ValueError):
        MonthlyFields(months, t, -t, active, {})
    months[20:] += 1
    with pytest.raises(ValueError):
        MonthlyFields(months, t, -t, active, {})


def test_original_ekman_stress_response_and_zero_anomalies():
    lat = np.array([-86.0, -66.0, -46.0, -26.0, -6.0])
    lon = np.arange(0, 360, 60.0)
    shape = (5, 6)
    wet = np.ones(shape, bool)
    wet[2, 2] = False
    one, zero = np.ones(shape), np.zeros(shape)
    gx, gy = np.full(shape, 1e-5), np.full(shape, -2e-5)
    ex = transport_heating(*ekman_pumping(one, zero, lat, lon, ocean=wet)[:2], gx, gy)
    ey = transport_heating(*ekman_pumping(zero, one, lat, lon, ocean=wet)[:2], gx, gy)
    support = np.isfinite(ex) & np.isfinite(ey)
    tx, ty = one * 0.07, one * -0.04
    result = fixed_gradient_heating(tx, ty, ex, ey, support)
    direct = transport_heating(*ekman_pumping(tx, ty, lat, lon, ocean=wet)[:2], gx, gy)
    np.testing.assert_allclose(result[support], direct[support], atol=1e-13)
    f = 2 * OMEGA * np.sin(np.deg2rad(lat))[:, None]
    expected = -3990 * (ty / f * gx - tx / f * gy)
    np.testing.assert_allclose(result[support], expected[support])
    np.testing.assert_array_equal(result[~support], 0)
    np.testing.assert_array_equal(
        fixed_gradient_heating(zero, zero, ex, ey, support), 0
    )
    np.testing.assert_allclose(
        fixed_gradient_heating(-tx, -ty, ex, ey, support), -result
    )


def test_native_heat_conservation_fixed_H_scaling_and_polar_projection():
    area = np.array([[1.0, 3.0], [2.0, 4.0]])
    active = np.ones((2, 2), bool)
    mapping = np.array([[0, 0], [1, 1]])
    op = block_operator(mapping, area, active, np.array([0, 1]))
    flux = np.array([[[2.0, -1.0], [5.0, -3.0]]])
    q = apply(op, flux, active)
    np.testing.assert_allclose(
        q @ np.array([4.0, 6.0]), np.sum(flux * area, axis=(1, 2))
    )
    h = np.array([[10.0, 20.0], [30.0, 40.0]])
    tendency = flux[0] * 86400 / (1025 * 3990 * h)
    projected = shared_polar_tendency(tendency, area, h, np.array([90.0, 89.5]))
    assert projected[0, 0] == projected[0, 1]
    np.testing.assert_allclose(
        np.sum(projected * area * h), np.sum(tendency * area * h)
    )


def test_factorial_interaction_is_signed_and_not_an_independence_assumption():
    x = contrasts(2.0, 5.0, 7.0, 13.0)
    assert x == {
        "atmosphere_without_subsurface": 5.0,
        "atmosphere_with_subsurface": 8.0,
        "subsurface_reconstructed": 3.0,
        "subsurface_unreconstructed": 6.0,
        "interaction": 3.0,
    }
