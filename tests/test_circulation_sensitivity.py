"""Independent controlled checks of read-only audit operations."""

import numpy as np
import pytest

from ssta_model.analysis.circulation_sensitivity import (
    YEAR,
    courant,
    damping_summary,
    interior,
    periodic_labels,
    point_decomposition,
    weighted_stats,
)


def test_area_weighting_and_inverse_cdf_quantiles():
    a = np.array([0.0, 10.0, np.nan])
    w = np.array([1.0, 3.0, 100.0])
    s = weighted_stats(a, w, np.ones(3, dtype=bool))
    assert s["cells"] == 2 and s["area_m2"] == 4
    assert s["mean"] == 7.5 and s["rms"] == pytest.approx(np.sqrt(75))
    assert s["quantiles"]["0.5"] == 10
    with pytest.raises(ValueError):
        weighted_stats(a, -w, np.ones(3, dtype=bool))


def test_periodic_ring_masks_and_components():
    mask = np.ones((7, 8), dtype=bool)
    mask[3, 0] = False
    eroded = interior(mask, 1)
    assert not eroded[3, -1] and not eroded[3, 1]
    assert not eroded[[0, -1]].any()
    assert np.array_equal(interior(mask, 2), interior(interior(mask, 1), 1))
    connected = np.zeros((5, 8), dtype=bool)
    connected[2, [0, -1]] = True
    labels = periodic_labels(connected)
    assert labels[2, 0] == labels[2, -1] and labels[2, 0] > 0


def test_spherical_decomposition_controlled_gradient_and_units():
    lat = np.arange(25.0, 31.0)
    lon = np.arange(-180.0, 180.0)
    a = np.ones((len(lat), len(lon)))
    h = a * (100 + 10 * np.sin(np.deg2rad(lon)))
    adv, div, full = point_decomposition(h, a * 0.2, a * 0, lat, lon)
    np.testing.assert_allclose(div, 0, atol=1e-17)
    np.testing.assert_allclose(adv, full, atol=1e-17)
    assert adv[2, 180] < 0  # eastward transport into deeper H
    assert np.nanmax(abs(adv)) < 1e-6  # m/s, not annualised input
    assert np.nanmax(abs(adv * YEAR)) > 1


def test_constant_H_with_meridional_spherical_divergence():
    lat = np.arange(25.0, 31.0)
    lon = np.arange(-180.0, 180.0)
    a = np.ones((len(lat), len(lon)))
    adv, div, full = point_decomposition(a * 100, a * 0, a * 0.1, lat, lon)
    np.testing.assert_allclose(adv, 0, atol=1e-17)
    np.testing.assert_allclose(full, div, atol=1e-17)
    assert (full > 0).all()  # constant northward speed converges toward smaller circles


def test_courant_spherical_scaling_and_missing_support():
    lat = np.array([0.0, 30.0, 60.0])
    lon = np.arange(0, 360, 90.0)
    u = np.ones((3, 4))
    v = np.zeros((3, 4))
    c = courant(u, v, lat, lon, 86400)
    assert c[2, 0] == pytest.approx(2 * c[0, 0])
    np.testing.assert_allclose(courant(u, v, lat, lon, 2 * 86400), 2 * c)
    u[1, 0] = np.nan
    assert np.isnan(courant(u, v, lat, lon, 86400)[1, 0])


def test_damping_area_fractions_distinguish_valid_and_positive_only():
    su = np.array([-1e-5, 1e-5, np.nan])
    h = np.ones(3) * 10
    area = np.array([3.0, 1.0, 100.0])
    s = damping_summary(su, h, area, np.ones(3, dtype=bool), 16.0)
    assert s["obduction_area_fraction"] == 0.75
    assert s["exceeds_surface_gamma_fraction"] == 0.75
    assert s["short_timescale_fractions"]["30"] == 0.75
    assert s["positive_timescale_days"]["cells"] == 1
    assert s["lambda_s-1"]["quantiles"]["0.5"] == pytest.approx(1e-6)


def test_regional_cuts_are_not_missing_velocity_or_physical_coasts():
    from ssta_model.analysis.circulation_sensitivity import geometry

    lat = np.arange(20.0, 27.0)
    available = np.ones((7, 8), dtype=bool)
    selected = np.zeros_like(available)
    selected[2:5, 2:6] = True
    g = geometry(
        selected, np.ones((7, 8)), available, available, lat, availability=available
    )
    assert g["boundary_owned_faces"]["regional_cut"] > 0
    assert g["boundary_owned_faces"]["missing_active_velocity"] == 0
    assert g["boundary_owned_faces"]["land"] == 0


def test_variable_field_discrete_product_rule_has_explicit_residual():
    lat = np.arange(25.0, 31.0)
    lon = np.arange(0.0, 360.0, 10.0)
    a = np.ones((len(lat), len(lon)))
    h = a * (100 + 10 * np.cos(np.deg2rad(lon)))
    u = a * np.sin(np.deg2rad(lon))
    v = a * 0
    adv, div, flux = point_decomposition(h, u, v, lat, lon)
    residual = flux - adv - div
    assert np.nanmax(abs(residual)) > 1e-9
    assert np.isfinite(residual).all()
