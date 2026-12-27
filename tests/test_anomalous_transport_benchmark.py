import numpy as np
import pytest

from ssta_model.anomalous_transport_benchmark import (
    common_level_gradient,
    native_paired,
)
from ssta_model.data.argo_fixed_layer import apply_vertical, vertical_weights
from ssta_model.physics.masked_advection import MaskedMUSCL


def grid():
    shape = (7, 8)
    core = np.zeros(shape, bool)
    core[1:6, 1:7] = True
    east = np.full(shape, 1000.0)
    south = np.arange(56).reshape(shape) * 100.0
    return MaskedMUSCL.idealized(np.full(shape, 1e8), core, east, south)


@pytest.mark.parametrize("order", [1, 2])
def test_constant_temperature_arbitrary_divergence_and_reference_invariance(order):
    g = grid()
    t = np.full(g.shape, 20.0)
    base = t.copy()
    uniform = native_paired(g, t, base, order)
    np.testing.assert_allclose(uniform[-1], 0, atol=1e-12)
    np.testing.assert_allclose(uniform[0] + uniform[1], 0, atol=1e-12)
    np.testing.assert_allclose(uniform[2], 0, atol=1e-12)
    y, x = np.indices(g.shape)
    t = t + 0.1 * y + 0.01 * x * x
    base = base - 2
    a = native_paired(g, t, base, order)
    b = native_paired(g, t + 273.15, base + 273.15, order)
    np.testing.assert_allclose(a[-1], b[-1], atol=1e-12, rtol=2e-12)
    np.testing.assert_allclose(a[2], b[2], atol=1e-12, rtol=2e-12)
    # Cross-check the explicit conservative evaluator against the established RHS.
    if order == 1:
        g.slope_x = np.zeros_like(g.slope_x)
        g.slope_y = np.zeros_like(g.slope_y)
    outside = np.where(g.has_left, g.native_right, g.native_left)[g.open]
    legacy, _ = g.rhs(t.ravel()[g.active], (t.ravel()[outside],))
    expected = legacy + np.maximum(g.divergence, 0) / g.volume * (
        base.ravel()[g.active] - t.ravel()[g.active]
    )
    np.testing.assert_allclose(a[-1], expected * 86400, atol=1e-12, rtol=2e-12)
    np.testing.assert_allclose(g.divergence.sum(), g.outward.sum(), atol=0)


def test_uniform_vertical_stratification_variable_H_common_depth_gradient_zero():
    z = np.array([2.5, 50.0, 100.0])
    H = np.array([30.0, 60.0, 90.0])
    theta = np.broadcast_to((20 - 0.02 * z)[:, None], (3, 3))
    grad = common_level_gradient(
        theta, theta, theta, theta, np.array([39.0, 40.0, 41.0])
    )
    weights = vertical_weights(np.broadcast_to(z[:, None], theta.shape), H)
    np.testing.assert_allclose(apply_vertical(grad[:, :, 0], weights), 0, atol=0)
    np.testing.assert_allclose(apply_vertical(grad[:, :, 1], weights), 0, atol=0)
    layer = apply_vertical(theta, weights)
    assert layer[0] != layer[-1]


def test_common_surface_gradient_units_and_sign():
    west = np.zeros((2, 1))
    east = np.ones((2, 1)) * 2
    south = np.zeros_like(west)
    north = np.ones_like(west) * 4
    g = common_level_gradient(west, east, south, north, np.array([40.0]))
    np.testing.assert_allclose(
        g[:, :, 0], 2 / (6371000 * np.cos(np.deg2rad(40)) * np.deg2rad(2))
    )
    assert (g > 0).all()


def test_unknown_boundary_not_zero_tracer():
    g = grid()
    field = np.ones(g.shape) * 20
    field[:, 0] = np.nan
    out = native_paired(g, field, np.ones(g.shape) * 20, 2)
    assert np.isnan(out).any()
    assert np.isfinite(out).any()


def test_native_exchange_direction_switch_uses_total_divergence():
    g = grid()
    core = np.zeros(g.shape, bool)
    core.ravel()[g.active] = True
    reverse = MaskedMUSCL.idealized(
        np.full(g.shape, 1e8),
        core,
        np.full(g.shape, -1000.0),
        -np.arange(56).reshape(g.shape) * 100.0,
    )
    assert (g.divergence > 0).all() and (reverse.divergence < 0).all()
    tracer = np.full(g.shape, 20.0)
    base = np.full(g.shape, 18.0)
    before = native_paired(g, tracer, base, 2)
    after = native_paired(reverse, tracer, base, 2)
    assert (before[2] < 0).all()
    np.testing.assert_allclose(after[2], 0, atol=0)
    assert not np.allclose(after[2] - before[2], 0)
