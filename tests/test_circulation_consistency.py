"""Controlled V01-F identities and graph feasibility, no real trajectories."""

import numpy as np
import xarray as xr

from ssta_model.analysis.circulation import periodic_geostrophy
from ssta_model.analysis.circulation_consistency import (
    AREA_RADIUS,
    DAY,
    TERMS,
    aggregate_terms,
    decomposition_statistics,
    divergence,
    exact_native,
    graph_audit,
    numerical_fields,
)
from ssta_model.analysis.circulation_consistency_supplement import footprint_average
from ssta_model.data.preview import block_layout
from ssta_model.physics.masked_advection import WetFaces, supported_geometry


def synthetic():
    lat = np.arange(42.0, 38.0, -0.25)
    lon = np.arange(1440) * 0.25
    phi = np.deg2rad(lat)[:, None]
    lam = np.deg2rad(lon)[None, :]
    eta = np.sin(lam) * np.cos(phi)
    u, v = periodic_geostrophy(eta, lat, lon)
    H = np.broadcast_to(100 + 10 * np.sin(lam), eta.shape).copy()
    area = np.broadcast_to(
        AREA_RADIUS**2
        * np.deg2rad(0.25)
        * (np.sin(phi + np.deg2rad(0.125)) - np.sin(phi - np.deg2rad(0.125))),
        eta.shape,
    ).copy()
    data = {
        "latitude": lat,
        "longitude": lon,
        "H": H,
        "area": area,
        "ocean": np.ones(eta.shape, bool),
        "active": np.ones(eta.shape, bool),
        "u_geo": u,
        "v_geo": v,
    }
    data.update(supported_geometry(lat, area, H, u, v, data["ocean"], data["active"]))
    data["supported"] = data["faces"]
    data["divergence_m3_s"] = np.where(
        data["faces"], divergence(data["east"], data["south"]), np.nan
    )
    return data


def test_exact_H_remainder_and_beta_on_smooth_spherical_geostrophy():
    data = synthetic()
    z = np.zeros(data["H"].shape)
    fields, checks = exact_native(data, z, z)
    use = data["supported"]
    np.testing.assert_allclose(
        sum(fields["D_" + t] for t in TERMS)[use],
        fields["D_total"][use],
        rtol=1e-10,
        atol=1e-7,
    )
    assert checks["maximum_independent_H_remainder_residual_m3_s"] < 1e-7
    safe = use.copy()
    safe[:3] = safe[-3:] = False

    def rms(f):
        return np.sqrt(np.mean(f[safe] ** 2))

    assert rms(fields["beta_residual"]) / rms(fields["beta_expectation"]) < 1e-4


def test_covariance_accounts_for_opposing_signed_terms():
    a = np.array([[1.0, -1.0]]) * 1e-5
    fields = {
        "S_velocity_H": a,
        "S_H_remainder": -a * 0.9,
        "S_Ekman": a * 0,
        "S_total": a * 0.1,
    }
    result = decomposition_statistics(fields, np.ones_like(a), np.ones_like(a, bool))
    np.testing.assert_allclose(result["total_second_moment"], 1e-12, rtol=1e-12)
    assert result["cross_second_moment_contribution"] < 0
    assert result["sum_component_second_moments"] > 100 * result["total_second_moment"]


def test_actual_graph_fallback_zero_state_and_equal_opposite_flux_accounting():
    shape = (5, 10)
    core = np.zeros(shape, bool)
    core[1:4, 2:8] = True
    east = np.ones(shape)
    east[:, 5] = 2
    data = {
        "core": core,
        "area": np.ones(shape),
        "H": np.full(shape, 100.0),
        "east": east,
        "south": np.zeros(shape),
    }
    data["connectivity"] = WetFaces(np.ones(shape, bool))
    grid, report = graph_audit(data)
    assert report["zero_and_matching_constant_exact"]
    assert report["no_x_slope_cells"] > 0 and report["no_y_slope_cells"] > 0
    assert report["constant_zero_subsurface_relaxes_as_expected"]
    lam = np.zeros(shape)
    lam[core] = 3 / (3 * DAY)
    data["lambda"] = lam
    result = numerical_fields(data, grid, np.zeros(shape))
    np.testing.assert_allclose(result["scalar_CN_amplification"][core], -0.2)


def test_signed_native_aggregation_precedes_positive_parts():
    data = synthetic()
    mapping, lat, lon, _ = block_layout(data["latitude"], data["longitude"], 2)
    shape = (len(lat), len(lon))
    coarse = {
        "latitude": lat,
        "longitude": lon,
        "active": np.ones(shape, bool),
        "area": np.ones(shape),
        "all_child_faces": np.zeros(shape, bool),
        "known_outer_faces": np.ones(shape, bool),
        "east": np.zeros(shape),
        "south": np.zeros(shape),
    }
    # Opposing native exchanges in every coarse block cancel exactly.
    d = np.where(np.indices(data["active"].shape)[1] % 2 == 0, 1.0, -1.0)
    coarse["all_child_faces"][1:-1] = True
    fields = {"D_velocity_H": d, "D_H_remainder": d * 0, "D_Ekman": d * 0, "D_total": d}
    result, residual = aggregate_terms(data, coarse, fields)
    use = coarse["all_child_faces"]
    assert residual == 0
    np.testing.assert_array_equal(result["coarse_net_up"][use], 0)
    assert np.all(result["native_gross_up"][use] > 0)
    np.testing.assert_array_equal(
        result["native_gross_up"][use], result["cancelled_up_down"][use]
    )


def test_footprint_average_uses_spherical_area_and_never_fills_a_missing_corner():
    lat = np.array([39.9375, 40.0625])
    lon = np.array([-0.0625, 0.0625])
    a = np.array([[[1.0, 3.0], [5.0, 7.0]]])
    raw = xr.Dataset(
        {
            "u": (("time", "latitude", "longitude"), a.copy()),
            "v": (("time", "latitude", "longitude"), a.copy()),
        },
        coords={"time": [0], "latitude": lat, "longitude": lon},
    )
    u, _ = footprint_average(raw, np.array([40.0]), np.array([0.0]))
    expected = np.average([2.0, 6.0], weights=np.cos(np.deg2rad(lat)))
    np.testing.assert_allclose(u, expected)
    raw["u"].values[0, 0, 0] = np.nan
    u, v = footprint_average(raw, np.array([40.0]), np.array([0.0]))
    assert np.isnan(u).all() and np.isfinite(v).all()
