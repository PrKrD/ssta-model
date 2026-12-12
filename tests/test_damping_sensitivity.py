"""Analytical sign, H scaling and transfer limits for the prescribed bracket."""

import numpy as np
import pytest

from ssta_model.damping_sensitivity import relaxation_rate


def test_thermal_memory_and_sign():
    rate = relaxation_rate(np.array([50.0, 100.0]), 8.0)
    np.testing.assert_allclose(rate[0], 2 * rate[1])
    np.testing.assert_allclose(relaxation_rate(50, 24), 3 * rate[0])
    for initial in [-2.0, 0.0, 2.0]:
        final = initial * np.exp(-rate * 86400 * 30)
        assert np.all(abs(final) <= abs(initial))
        assert np.all(np.sign(final) == np.sign(initial))


def test_frequency_limits_and_invalid_inputs():
    rate = relaxation_rate(100, 8)
    assert 1 / abs(rate + 0j) == 1 / rate
    omega = rate * 1e6
    assert abs(abs(1 / (rate + 1j * omega)) * omega - 1) < 1e-10
    with pytest.raises(ValueError):
        relaxation_rate(0, 8)


@pytest.mark.parametrize("gamma", [8.0, 16.072239642825945, 24.0])
@pytest.mark.parametrize("initial", [-1.0, 0.0, 1.0])
def test_accepted_implicit_operator_scalar_and_signed_heat(gamma, initial):
    from ssta_model.core.diffusion import DiffusionStepper
    from tests.test_horizontal_diffusion import setup

    depth = np.array([[25.0, 50.0, 100.0, 200.0]] * 3)
    g, _, area, depth, active = setup(kappa=0, depth=depth)
    stepper = DiffusionStepper(
        g, depth, area, 1025, 3990, gamma, method="crank_nicolson", rtol=1e-14
    )
    dt = 43200.0
    old = np.full(active.shape, initial)
    new, _ = stepper.step(old, np.zeros_like(old), dt)
    z = relaxation_rate(depth, gamma) * dt
    expected = initial * (1 - z / 2) / (1 + z / 2)
    np.testing.assert_allclose(new[active], expected[active], atol=2e-13, rtol=2e-13)
    heat_change = (
        np.sum(area[active] * depth[active] * (new - old)[active]) * 1025 * 3990
    )
    heat_ledger = -dt * gamma * np.sum(area[active] * (old + new)[active] / 2)
    np.testing.assert_allclose(heat_change, heat_ledger, rtol=2e-10, atol=1e-8)
    if initial:
        assert np.sign(heat_change) == -np.sign(initial)
    else:
        np.testing.assert_array_equal(new, 0)
