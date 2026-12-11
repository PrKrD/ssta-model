import numpy as np
import pytest

from ssta_model.analysis.circulation import OMEGA
from ssta_model.analysis.geostrophic_shear import (
    dynamic_height,
    integrate_product,
    relative_velocity,
)
from ssta_model.physics.ekman_mean_gradient import RADIUS


def test_uniform_hydrography_zero_and_reference_zero():
    p = np.array([2.5, 10.0, 50.0, 100.0])
    SA = np.full((4, 12), 35.0)
    CT = np.full_like(SA, 10.0)
    psi = dynamic_height(SA, CT, p, np.full(12, 4)).reshape(4, 3, 4)
    u, v = relative_velocity(psi, [39.0, 40.0, 41.0], [-135.0, -45.0, 45.0, 135.0])
    np.testing.assert_array_equal(psi[0], 0)
    np.testing.assert_allclose(u[:, 1], 0, atol=0)
    np.testing.assert_allclose(v, 0, atol=0)


def test_pressure_gradient_coriolis_signs_and_metric_units():
    lon = np.arange(0, 360, 90.0)
    for sign in [1, -1]:
        lat = np.array([39.0, 40.0, 41.0]) * sign
        psi = np.broadcast_to(np.deg2rad(lat)[None, :, None] * RADIUS, (2, 3, 4)).copy()
        psi[0] = 0
        u, v = relative_velocity(psi, lat, lon)
        f = 2 * OMEGA * np.sin(np.deg2rad(0.5 * (lat[:-1] + lat[1:])))
        expected = -0.5 * (1 / f[0] + 1 / f[1])
        np.testing.assert_allclose(u[1, 1], expected, rtol=2e-13)
        assert np.sign(u[1, 1, 0]) == -sign
        np.testing.assert_allclose(u[0, 1], 0)


def test_dynamic_height_pressure_units_independent_quadrature():
    import gsw

    p = np.array([2.5, 10.0, 50.0, 100.0])
    psi = dynamic_height(np.full((4, 1), 35.0), np.full((4, 1), 10.0), p, np.array([4]))
    dense = np.linspace(2.5, 100.0, 10001)
    expected = -np.trapz(gsw.specvol_anom_standard(35.0, 10.0, dense), dense) * 1.0e4
    np.testing.assert_allclose(psi[-1, 0], expected, rtol=2e-7, atol=1e-8)


def test_missing_profile_and_neighbour_stay_missing():
    p = np.array([2.5, 10.0, 50.0, 100.0])
    sa = np.full((4, 12), 35.0)
    ct = np.full_like(sa, 10.0)
    ct[1, 5] = np.nan
    psi = dynamic_height(sa, ct, p, np.full(12, 4))
    assert np.isnan(psi[:, 5]).all()
    grid = psi.reshape(4, 3, 4)
    u, v = relative_velocity(grid, [39.0, 40.0, 41.0], [-135.0, -45.0, 45.0, 135.0])
    assert np.isnan(u[:, 1, 1]).all()
    assert np.isnan(v[:, 1, 0]).all()


def test_partial_depth_product_and_top_no_extrapolation():
    z = np.array([2.0, 4.0, 8.0])
    h = np.array([3.0])
    a = np.array([1.0, 2.0, 4.0])
    b = np.array([2.0, 4.0, 8.0])
    # cap integral0..2=4; on2..3 product z²/2 integrates19/6.
    np.testing.assert_allclose(integrate_product(z, a, b, h), 4 + 19 / 6)
    with pytest.raises(ValueError):
        integrate_product(z, a, b, np.array([9.0]))


def test_wet_face_mask_does_not_invent_velocity():
    psi = np.zeros((2, 3, 4))
    north = np.ones((2, 4), bool)
    east = np.ones((3, 4), bool)
    north[0, 1] = False
    u, v = relative_velocity(
        psi, [39.0, 40.0, 41.0], [-135.0, -45.0, 45.0, 135.0], north, east
    )
    assert np.isnan(u[:, 1, 1]).all()
    assert np.isfinite(u[:, 1, 0]).all()


def test_shared_face_divergence_missing_support_and_spherical_sign():
    from ssta_model.analysis.geostrophic_shear import conservative_divergence

    lat = np.array([39.0, 40.0, 41.0])
    lon = np.arange(0.0, 360.0, 90.0)
    m = np.zeros((3, 4, 2))
    m[:, :, 0] = 2.0
    D, div, error = conservative_divergence(m, lat, lon, np.ones((3, 4)) * 1.0e10)
    np.testing.assert_allclose(D[1], 0, atol=0)
    assert np.isnan(D[0]).all() and error == 0
    m[1, 1] = np.nan
    D, _, _ = conservative_divergence(m, lat, lon, np.ones((3, 4)) * 1.0e10)
    assert np.isnan(D[1, 0])


def test_authoritative_area_not_nominal_area_controls_full_wet():
    from ssta_model.analysis.geostrophic_shear import complete_footprint

    actual = np.array([1.0e10 + 1.0e5, 0.9e10, 1.0e10])
    authoritative = np.array([1.0e10 + 1.0e5, 1.0e10, 1.0e10])
    np.testing.assert_array_equal(
        complete_footprint(actual, authoritative, [True, True, False]),
        [True, False, False],
    )
    assert not complete_footprint(actual[:1], np.array([1.0e10]), [True])[0]


def test_vertical_covariance_zero_constant_velocity_and_positive_same_profiles():
    from ssta_model.data.argo_fixed_layer import vertical_weights

    z = np.array([2.0, 4.0, 8.0])
    H = np.array([8.0])
    theta = np.array([1.0, 2.0, 4.0])
    w = vertical_weights(z[:, None], H)[:, 0]
    np.testing.assert_allclose(
        integrate_product(z, np.ones(3) * 3, theta, H), 3 * H * (w @ theta)
    )
    flux = integrate_product(z, theta, theta, H)
    average_product = H * (w @ theta) ** 2
    np.testing.assert_allclose(flux, 44.0)
    assert flux[0] > average_product[0]


def test_scoped_document_archive_guard(tmp_path, monkeypatch):
    from ssta_model import depth_dependent_circulation as module
    from ssta_model.data.prepare import checksum

    path = "PROJECT_STATE.md"
    archived = module.PRIOR + "/execution_sources/completion/" + path
    (tmp_path / archived).parent.mkdir(parents=True)
    (tmp_path / archived).write_text("sealed predecessor")
    (tmp_path / path).write_text("authorized H update")
    old = checksum(tmp_path / archived)
    current = checksum(tmp_path / path)
    versions = {
        path: {
            "current_sha256": current,
            "authorized_predecessors": [{"archive": archived, "sha256": old}],
        }
    }
    monkeypatch.setattr(module, "final_document_versions", lambda root: versions)
    module.verify_documents(tmp_path, {path: old}, versions)
    with pytest.raises(ValueError, match="Unknown document"):
        module.verify_documents(tmp_path, {path: "unknown"}, versions)
    (tmp_path / "scientific.nc").write_text("changed science")
    with pytest.raises(ValueError, match="Protected input"):
        module.verify_documents(tmp_path, {"scientific.nc": old}, versions)
    (tmp_path / archived).write_text("corrupted archive")
    with pytest.raises(AssertionError):
        module.verify_documents(tmp_path, {path: old}, versions)
