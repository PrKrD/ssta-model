"""V01-E controlled geometry, comparability, periodic distances and units."""

import numpy as np
import pytest

from ssta_model.analysis.circulation import (
    periodic_geostrophy,
    strict_periodic_interpolation,
)
from ssta_model.analysis.modern_circulation import (
    boundary_distance,
    complete_children,
    exchange_summary,
    quantiles,
    save_fields,
    vector_comparison,
)


def test_offset_source_remapping_wraps_and_requires_every_positive_corner():
    lat = np.array([-0.1875, -0.0625, 0.0625, 0.1875])
    lon = np.arange(-179.9375, 180, 0.125)
    f = np.broadcast_to(lat[:, None], (4, len(lon))).copy()
    target = strict_periodic_interpolation(
        f, lat, lon, np.array([0.0]), np.array([0.0, 360.0, -180.0, 180.0])
    )
    np.testing.assert_allclose(target, 0, atol=1e-16)
    f[1, np.argmin(abs(lon - 0.0625))] = np.nan
    assert np.isnan(strict_periodic_interpolation(f, lat, lon, [0.0], [0.0])).all()
    assert np.isnan(strict_periodic_interpolation(f, lat, lon, [0.25], [1.0])).all()


def test_source_geostrophy_spherical_sign_and_missing_derivative_stencil():
    lat = np.arange(30.0, 41.0)
    lon = np.arange(-180.0, 180.0)
    # Height linear in latitude radians has exactly known northward derivative.
    eta = np.broadcast_to(np.deg2rad(lat)[:, None], (len(lat), len(lon))).copy()
    u, v = periodic_geostrophy(eta, lat, lon)
    expected = -9.81 / (6371000 * 2 * 7.2921e-5 * np.sin(np.deg2rad(lat)))
    np.testing.assert_allclose(
        u, np.broadcast_to(expected[:, None], u.shape), rtol=1e-13
    )
    np.testing.assert_array_equal(v, 0)
    eta[5, 0] = np.nan
    u, v = periodic_geostrophy(eta, lat, lon)
    assert np.isnan(u[4:7, 0]).all()
    assert np.isnan(v[5, [0, 1, -1]]).all()


def test_boundary_distance_is_periodic_geodesic_not_longitude_difference():
    lat = np.array([0.0])
    lon = np.array([179.0, -179.0])
    actual = boundary_distance(
        lat, lon, np.ones((1, 2), bool), np.array([0.0]), np.array([180.0])
    )
    np.testing.assert_allclose(actual, 6371 * np.deg2rad(1), rtol=1e-13)
    assert np.isnan(boundary_distance(lat, lon, np.ones((1, 2), bool), [], [])).all()


def test_child_completeness_rejects_one_unknown_child_despite_known_outer_faces():
    source = {"active": np.ones((2, 4), bool), "area": np.ones((2, 4))}
    coarse = {
        "active": np.ones((1, 2), bool),
        "area": np.full((1, 2), 4.0),
        "mapping": np.array([[0, 0, 1, 1], [0, 0, 1, 1]]),
    }
    known = np.ones((2, 4), bool)
    known[0, 0] = False
    np.testing.assert_array_equal(
        complete_children(source, coarse, known), [[False, True]]
    )


def test_vector_statistics_use_common_support_and_area_weighting():
    u = np.array([[1.0, 3.0, 100.0]])
    v = np.zeros_like(u)
    old = np.array([[2.0, 1.0, np.nan]])
    result = vector_comparison(
        u, v, old, v, np.array([[3.0, 1.0, 1.0]]), np.ones(u.shape, bool)
    )
    assert result["cells"] == 2
    assert result["vector_rms_difference_m_s"] == pytest.approx(np.sqrt(7 / 4))
    assert result["mean_direction_difference_degrees"] == 0
    assert quantiles(
        np.array([1.0, 2.0, np.nan]), np.array([1.0, 3.0, 1.0]), [1.0]
    ) == [2.0]


def test_exchange_units_zero_rate_timescale_and_no_overwrite(tmp_path):
    a = np.array([[2.0, 2.0]])
    h = np.array([[5.0, 5.0]])
    d = np.array([[1.0, -1.0]])
    ex = {
        "divergence_m3_s": d,
        "up_m3_s": np.maximum(d, 0),
        "down_m3_s": np.maximum(-d, 0),
        "S_u": -d / a,
        "lambda": np.maximum(d, 0) / (a * h),
    }
    data = {
        "area": a,
        "H": h,
        "active": np.ones(a.shape, bool),
        "latitude": np.array([40.0]),
        "longitude": np.array([0.0, 180.0]),
    }
    result = exchange_summary(data, ex, data["active"])
    assert result["up_Sv"] == result["down_Sv"] == 1e-6
    assert result["upward_area_fraction"] == 0.5
    assert result["positive_obduction_timescale_days"]["cells"] == 1
    save_fields(tmp_path / "candidate.nc", data, ex)
    with pytest.raises(FileExistsError):
        save_fields(tmp_path / "candidate.nc", data, ex)
    save_fields(tmp_path / "candidate.nc", data, ex, verify_existing=True)
    changed = {**data, "H": h * 2}
    with pytest.raises(AssertionError):
        save_fields(tmp_path / "candidate.nc", changed, ex, verify_existing=True)


def test_transport_vector_statistics_label_depth_integrated_units():
    u = np.array([[1.0, 2.0]])
    z = np.zeros_like(u)
    result = vector_comparison(
        u, z, u, z, np.ones_like(u), np.ones_like(u, bool), units="m2_s"
    )
    assert result["vector_rms_difference_m2_s"] == 0
    assert "vector_rms_difference_m_s" not in result
