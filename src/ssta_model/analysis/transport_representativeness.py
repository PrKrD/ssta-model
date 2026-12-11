"""Exact diagnostic error algebra, independent of models, files and integrations."""

import numpy as np


def covariance_matrix(values, days, area):
    x = np.asarray(values, float)
    if not np.isfinite(x).all():
        raise ValueError("Explicit finite common support required")
    w = np.asarray(days) / np.sum(days)
    a = np.asarray(area) / np.sum(area)
    mean = np.einsum("t,ktc->kc", w, x)
    centre = x - mean[:, None]
    return np.einsum("t,ktc,ltc,c->kl", w, centre, centre, a, optimize=True)


def omit_evaluated_transport(residual, advection, exchange):
    """Algebraic omissions, not physical alternative circulation trajectories."""
    return residual + advection, residual + advection + exchange


def decompose_error(native_snapshot, lifted_snapshot, actual_mean):
    temporal = native_snapshot - actual_mean
    spatial = lifted_snapshot - native_snapshot
    total = lifted_snapshot - actual_mean
    valid = np.isfinite(total) & np.isfinite(temporal) & np.isfinite(spatial)
    np.testing.assert_allclose(
        total[valid], (temporal + spatial)[valid], atol=1e-15, rtol=2e-12
    )
    return spatial, temporal, total


def trapezoid(values, days):
    x = np.asarray(values)
    if len(x) != len(days) + 1:
        raise ValueError("Actual interval endpoints required")
    if not np.all(np.asarray(days) > 0):
        raise ValueError("Positive real-calendar durations required")
    return 0.5 * (x[:-1] + x[1:])


def analytic_gradient_resolution():
    """One smooth unit-amplitude tracer; not a model/observational error bound."""
    from ssta_model.physics.ekman_mean_gradient import RADIUS, spherical_gradient

    records = {}
    for spacing in [1.0, 0.5]:
        lon = np.arange(0.0, 360.0, spacing)
        lat = np.array([45.0 - spacing, 45.0, 45.0 + spacing])
        tracer = np.broadcast_to(np.sin(np.deg2rad(lon)), (3, len(lon))).copy()
        east, north = spherical_gradient(tracer, lat, lon, np.ones_like(tracer, bool))
        truth = np.cos(np.deg2rad(lon)) / (RADIUS * np.cos(np.deg2rad(45.0)))
        error = np.linalg.norm(east[1] - truth) / np.linalg.norm(truth)
        expected = 1 - np.sin(np.deg2rad(spacing)) / np.deg2rad(spacing)
        np.testing.assert_allclose(error, expected, atol=2e-15, rtol=1e-9)
        np.testing.assert_allclose(north[1], 0, atol=0, rtol=0)
        records[str(spacing)] = {
            "longitude_spacing_degrees": spacing,
            "relative_east_gradient_L2_error": float(error),
            "analytic_error_factor": float(expected),
        }
    return records
