import numpy as np
import pytest

from ssta_model.model_adequacy import local_window_factors


def test_local_window_covariance_integral():
    # Independently integrate the known OU covariance over a dense time grid.
    rate = 0.7
    duration = 3.0
    t = np.linspace(0, duration, 1001)
    covariance = np.exp(-rate * abs(t[:, None] - t[None, :])) - np.exp(
        -rate * (t[:, None] + t[None, :])
    )
    integral = np.trapz(np.trapz(covariance, t, axis=0), t) / duration**2
    diagonal = np.trapz(1 - np.exp(-2 * rate * t), t) / duration
    expected = local_window_factors(rate, duration)
    assert expected["zero_initialized_demeaned_fraction"] == pytest.approx(
        diagonal - integral, abs=2e-6
    )


def test_memory_limits_and_invalid_rate():
    slow = local_window_factors(1e-8, 1)
    fast = local_window_factors(10000, 1)
    assert 0 < slow["zero_initialized_demeaned_fraction"] < 1e-7
    assert fast["zero_initialized_demeaned_fraction"] > 0.999
    assert slow["initial_amplitude_fraction"] > 0.999
    with pytest.raises(ValueError):
        local_window_factors(0, 1)
