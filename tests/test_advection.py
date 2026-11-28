"""Controlled finite-volume temperature-advection cases, independent of inputs."""

import numpy as np
import pytest

from ssta_model.analysis.advection_benchmarks import DAY, profile, ring
from ssta_model.physics.advection import (
    TransportGrid,
    face_boundary,
    spherical_transport,
)


def boundary(value, ny, nx):
    return tuple(np.full(n, value) for n in [ny, ny, nx, nx])


@pytest.mark.parametrize("method", ["explicit", "implicit", "muscl"])
def test_uniform_anomaly_in_divergent_variable_volume_flow(method):
    rng = np.random.default_rng(41)
    ny, nx = 8, 11
    g = TransportGrid(
        10 + rng.random((ny, nx)),
        rng.uniform(-0.2, 0.2, (ny, nx + 1)),
        rng.uniform(-0.2, 0.2, (ny + 1, nx)),
    )
    new, d = g.advance(
        np.ones((ny, nx)) * 2, 200, lambda t: boundary(2, ny, nx), method, cfl=0.2
    )
    np.testing.assert_allclose(new, 2, rtol=0, atol=3e-14)
    assert d["relative_budget_residual"] < 1e-12


@pytest.mark.parametrize("method", ["explicit", "implicit", "muscl"])
def test_zero_flow_exact_recovery(method):
    a = np.arange(24.0).reshape(4, 6)
    g = TransportGrid(np.ones_like(a), np.zeros((4, 7)), np.zeros((5, 6)))
    new, _ = g.advance(a, 100, lambda t: boundary(0, 4, 6), method, cfl=0.2)
    np.testing.assert_array_equal(new, a)


@pytest.mark.parametrize("method", ["explicit", "implicit", "muscl"])
def test_two_dimensional_sharp_front_boundedness_and_budget(method):
    ny, nx = 20, 28
    y, x = np.mgrid[:ny, :nx]
    volume = 100 + 5 * np.sin(x * 0.2) + 3 * np.cos(y * 0.3)
    fe = np.ones((ny, nx + 1)) * 0.4
    fs = np.ones((ny + 1, nx)) * 0.3
    g = TransportGrid(volume, fe, fs)
    initial = ((x > 5) & (x < 14) & (y > 4) & (y < 12)).astype(float)
    new, d = g.advance(
        initial,
        2000,
        lambda t: boundary(0, ny, nx),
        method,
        cfl=0.2,
        max_step=20 if method == "implicit" else None,
    )
    assert new.min() >= -1e-13 and new.max() <= 1 + 1e-13
    assert d["relative_budget_residual"] < 2e-12
    assert d["external_outward_K_m3"] > 0


def test_matrix_is_same_spatial_operator_and_nonsymmetric():
    rng = np.random.default_rng(12)
    ny, nx = 5, 7
    g = TransportGrid(
        np.ones((ny, nx)) * 100,
        rng.normal(size=(ny, nx + 1)),
        rng.normal(size=(ny + 1, nx)),
    )
    t = rng.normal(size=(ny, nx))
    b = boundary(0.3, ny, nx)
    rhs, _ = g.rhs(t, b)
    forcing, _ = g.rhs(np.zeros_like(t), b)
    np.testing.assert_allclose(
        rhs.ravel(), g.matrix @ t.ravel() + forcing.ravel(), atol=1e-16
    )
    assert (g.matrix - g.matrix.T).nnz > 0


def test_periodic_gaussian_and_temporal_convergence():
    initial = profile(64)
    g = ring(64)

    def b(t):
        return boundary(0, 1, 64)

    a, _ = g.advance(initial, 360 * DAY, b, "muscl", cfl=0.25)
    low, _ = ring(64).advance(initial, 360 * DAY, b, "explicit", cfl=0.8)
    refined_initial = profile(128)
    refined, _ = ring(128).advance(
        refined_initial, 360 * DAY, lambda t: boundary(0, 1, 128), "muscl", cfl=0.25
    )
    assert np.linalg.norm(a - initial) < np.linalg.norm(low - initial)
    assert np.sqrt(np.mean((refined - refined_initial) ** 2)) < 0.5 * np.sqrt(
        np.mean((a - initial) ** 2)
    )
    assert abs(a.sum() - initial.sum()) < 1e-11
    coarse, _ = ring(64).advance(initial, 360 * DAY, b, "implicit", max_step=30 * DAY)
    fine, _ = ring(64).advance(initial, 360 * DAY, b, "implicit", max_step=DAY)
    assert np.linalg.norm(fine - initial) < np.linalg.norm(coarse - initial)


def test_spherical_face_geometry_and_prescribed_boundary():
    lat = np.array([-50.0, -50.25, -50.5])
    lon = np.arange(170.0, 171.0, 0.25)
    h = np.ones((7, 8)) * 100
    u = np.ones_like(h) * 0.1
    v = np.zeros_like(h)
    area = np.ones((3, 4)) * 1e8
    g = spherical_transport(lat, lon, area, h, u, v)
    np.testing.assert_allclose(g.east, 10 * 6371000 * np.deg2rad(0.25))
    np.testing.assert_allclose(g.south, 0)
    assert np.all(g.volume == 1e10)
    b = face_boundary(np.ones_like(h) * 3, 3, 4)
    assert all(np.all(a == 3) for a in b)
    u[0, 0] = np.nan
    with pytest.raises(ValueError):
        spherical_transport(lat, lon, area, h, u, v)


def test_variable_h_linear_tracer_has_known_advective_slope():
    # Unit cell width/area; linear H, constant u: corrected MUSCL gives -u*dT/dx.
    x = np.arange(12.0)
    h = 100 + 0.1 * x
    fe = 0.2 * (100 + 0.1 * (np.arange(13.0) - 0.5))
    grid = TransportGrid(h[None], fe[None], np.zeros((2, 12)))
    tracer = (3 + 0.4 * x)[None]
    rate, _ = grid.rhs(tracer, boundary(0, 1, 12), order=2)
    np.testing.assert_allclose(rate[:, 2:-2], -0.08, atol=2e-15, rtol=0)
    assert np.all(grid.divergence > 0)


def test_open_time_dependent_inflow_constant_in_space():
    ny, nx = 3, 20
    g = TransportGrid(np.ones((ny, nx)), np.ones((ny, nx + 1)), np.zeros((ny + 1, nx)))
    new, d = g.advance(
        np.zeros((ny, nx)), 5, lambda t: boundary(t / 5, ny, nx), "muscl", cfl=0.2
    )
    assert new.min() >= 0 and new.max() <= 1
    assert new[:, 0].mean() > new[:, -1].mean()
    assert abs(d["relative_budget_residual"]) < 1e-12


@pytest.mark.parametrize("sign", [-1, 1])
def test_upwind_orientation(sign):
    n = 40
    g = TransportGrid(np.ones((1, n)), np.ones((1, n + 1)) * sign, np.zeros((2, n)))
    initial = np.zeros((1, n))
    initial[0, 15:20] = 1
    new, _ = g.advance(initial, 3, lambda t: boundary(0, 1, n), "muscl", cfl=0.25)
    old_centre = np.sum(np.arange(n) * initial[0]) / initial.sum()
    centre = np.sum(np.arange(n) * new[0]) / new.sum()
    assert centre - old_centre == pytest.approx(3 * sign, abs=0.01)


def test_subcycling_finishes_exact_interval_without_extrapolation():
    g = TransportGrid(np.ones((2, 4)), np.ones((2, 5)), np.zeros((3, 4)))
    calls = []

    def b(t):
        calls.append(t)
        return boundary(1, 2, 4)

    _, info = g.advance(np.ones((2, 4)), 7.3, b, "muscl", offset=2, cfl=0.2)
    assert min(calls) == 2 and max(calls) == pytest.approx(9.3)
    assert max(calls) <= 9.3 + 1e-13
    assert info["substeps"] * info["dt_seconds"] == pytest.approx(7.3)


def test_regional_zero_advection_recovers_existing_control():
    from ssta_model.analysis.advection_comparison import regional_steps

    ny, nx = 3, 5
    times = (
        np.arange(np.datetime64("1979-02"), np.datetime64("1981-02"))
        .astype("datetime64[s]")
        .astype(np.int64)
    )
    inputs = {
        "latitude": np.arange(-50, -50.75, -0.25),
        "longitude": np.arange(170, 171.25, 0.25),
        "H_halo": np.ones((ny + 4, nx + 4)) * 100,
        "u_halo": np.zeros((ny + 4, nx + 4)),
        "v_halo": np.zeros((ny + 4, nx + 4)),
        "area": np.ones((ny, nx)) * 4e8,
        "baseline_halo": np.ones((24, ny + 4, nx + 4)),
        "forcing": np.ones((23, ny, nx)) * 20,
        "time_seconds": times,
        "month": np.arange(np.datetime64("1979-01"), np.datetime64("1981-01")).astype(
            str
        ),
    }
    parameters = {
        "kappa_m2_s": 1000.0,
        "rho_kg_m3": 1025.0,
        "cp_j_kg_k": 3990.0,
        "gamma": 16.072239642825945,
    }
    control, _ = regional_steps(inputs, parameters, {"method": "control"})
    for method in ["explicit", "implicit", "muscl"]:
        result, _ = regional_steps(inputs, parameters, {"method": method})
        np.testing.assert_array_equal(result, control)
