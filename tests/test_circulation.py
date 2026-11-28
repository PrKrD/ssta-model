"""Controlled cases for offline diagnostics, independent of scientific datasets."""

import numpy as np
import pytest

from ssta_model.analysis.circulation import (
    OMEGA,
    RADIUS,
    coastal_stencil,
    ekman_pumping,
    finite_volume_subduction,
    legacy_geostrophy,
    periodic_geostrophy,
    spherical_divergence,
    strict_periodic_interpolation,
    subduction,
    unique_longitude,
)


def grid():
    lat, lon = np.arange(25.0, 56.0), np.arange(-180.0, 180.0)
    return lat, lon, np.ones((len(lat), len(lon)))


def test_zero_and_constant_stress():
    lat, lon, a = grid()
    mx, my, w = ekman_pumping(a * 0, a * 0, lat, lon)
    assert np.all(mx == 0) and np.all(my == 0) and np.all(w == 0)
    _, _, w = ekman_pumping(a * 0.1, a * 0, lat, lon)
    phi = np.deg2rad(lat)
    # Constant eastward stress still has pumping from latitude-dependent f.
    expected = 0.1 / (1025 * 2 * OMEGA * RADIUS * np.sin(phi) ** 2 * np.cos(phi))
    np.testing.assert_allclose(w[1:-1, 0], expected[1:-1], rtol=0.003)
    assert (w > 0).all()


def test_cyclic_spherical_derivative():
    lat, lon, a = grid()
    east = a * np.sin(np.deg2rad(lon))[None]
    actual = spherical_divergence(east, a * 0, lat, lon)
    expected = np.cos(np.deg2rad(lon))[None] / (
        RADIUS * np.cos(np.deg2rad(lat))[:, None]
    )
    np.testing.assert_allclose(actual, expected, atol=1e-20, rtol=6e-5)
    with pytest.raises(ValueError, match="duplicate"):
        spherical_divergence(
            np.c_[east, east[:, 0]], np.c_[a, a[:, 0]], lat, np.r_[lon, 180]
        )


def test_constant_h_nondivergent_flow_and_conservation():
    lat, lon, a = grid()
    s, area, budget = finite_volume_subduction(
        a * 100, a * 0.2, a * 0, lat, lon, a == 1
    )
    np.testing.assert_equal(s[1:-1], 0)
    assert np.isnan(s[[0, -1]]).all()
    assert budget["closure_residual_m3_s"] == 0
    assert (area > 0).all()


def test_variable_h_known_slope_and_sign():
    lat, lon, a = grid()
    h = a * (100 + 10 * np.sin(np.deg2rad(lon)))
    s, _, budget = finite_volume_subduction(h, a * 0.2, a * 0, lat, lon, a == 1)
    expected = (
        -0.2
        * 10
        * np.cos(np.deg2rad(lon))[None]
        / (RADIUS * np.cos(np.deg2rad(lat))[:, None])
    )
    np.testing.assert_allclose(s[1:-1], expected[1:-1], rtol=6e-5, atol=1e-18)
    assert s[10, 180] < 0  # eastward flow into deeper H: upward contribution
    assert abs(budget["closure_residual_m3_s"]) < 1e-7
    total = subduction(s, a * 1e-7)
    np.testing.assert_allclose(total[1:-1], s[1:-1] - 1e-7)
    assert np.isnan(total[0]).all()


def test_missing_ocean_and_land_are_distinct():
    lat, lon, a = grid()
    u = a.copy()
    u[10, 10] = np.nan
    s, _, _ = finite_volume_subduction(a * 100, u, a * 0, lat, lon, a == 1)
    assert np.isnan(s[10, 9:12]).all() and np.isnan(s[9:12, 10]).all()
    ocean = a == 1
    ocean[10, 10] = False
    s, _, b = finite_volume_subduction(a * 100, u, a * 0, lat, lon, ocean)
    assert np.isfinite(s[10, 9]) and np.isnan(s[10, 10])
    assert abs(b["closure_residual_m3_s"]) < 1e-7
    assert not coastal_stencil(ocean)[10, 9]


def test_endpoint_and_interpolation_support():
    lat, lon, a = grid()
    ll, aa = unique_longitude(np.r_[lon, 180], np.c_[a, a[:, 0] * 9])
    np.testing.assert_array_equal(ll, lon)
    np.testing.assert_array_equal(aa, a)  # choose west; never silently average
    a[10, 10] = np.nan
    result = strict_periodic_interpolation(
        a, lat, lon, [lat[9], lat[9] + 0.5, 90], [lon[9], lon[9] + 0.5, 180]
    )
    assert result[0, 0] == 1 and result[0, 2] == 1
    assert np.isnan(result[1, 1]) and np.isnan(result[2]).all()


def test_legacy_geostrophy_controlled_height():
    lat, lon, a = grid()
    height = a * np.deg2rad(lat)[:, None]
    u, v = legacy_geostrophy(height, lat, lon)
    np.testing.assert_allclose(
        u, -9.81 / (RADIUS * 2 * OMEGA * np.sin(np.deg2rad(lat))[:, None]) * a
    )
    np.testing.assert_allclose(v, 0, atol=2e-16)


def test_periodic_geostrophy_seam_and_mask():
    lat, lon, a = grid()
    height = a * np.sin(np.deg2rad(lon))[None]
    u, v = periodic_geostrophy(height, lat, lon)
    expected = (
        9.81
        * np.cos(np.deg2rad(lon))[None]
        / (
            RADIUS
            * np.cos(np.deg2rad(lat))[:, None]
            * 2
            * OMEGA
            * np.sin(np.deg2rad(lat))[:, None]
        )
    )
    np.testing.assert_allclose(v, expected, rtol=6e-5, atol=1e-16)
    np.testing.assert_allclose(u, 0, atol=2e-16)
    height[10, 0] = np.nan
    _, missing = periodic_geostrophy(height, lat, lon)
    assert np.isnan(missing[10, -1]) and np.isnan(missing[10, 1])
    assert np.isnan(missing[10, 0])  # no velocity at an unavailable MDT centre


def test_finite_volume_nonzero_budget_with_cyclic_missing_patch():
    lat, lon, a = grid()
    h = a * (100 + 20 * np.cos(np.deg2rad(lon)))
    u = a * np.sin(np.deg2rad(lon))[None]
    v = a * np.cos(np.deg2rad(lat))[:, None]
    u[10:12, -1] = np.nan
    s, area, budget = finite_volume_subduction(h, u, v, lat, lon, a == 1)
    assert np.isnan(s[10, 0])  # missing stencil wraps across dateline
    assert abs(budget["area_integral_m3_s"]) > 1
    assert abs(budget["closure_residual_m3_s"]) < 1e-7
    assert np.isfinite(area).all()
