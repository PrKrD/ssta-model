import numpy as np

from ssta_model.analysis.forcing_characterization import shared_polar_tendency
from ssta_model.analysis.unreconstructed_forcing import MonthlyFields


def test_zero_net_source_has_zero_tendency_and_preserves_missing_support():
    area = np.ones((3, 4))
    H = np.ones((3, 4)) * 100
    latitude = np.array([90.0, 89.625, 89.125])
    result = shared_polar_tendency(
        np.zeros((3, 4)) * 86400 / (1025 * 3990 * H), area, H, latitude
    )
    np.testing.assert_array_equal(result, 0)


def test_complete_flux_combination_not_double_H_scaling():
    active = np.ones((2, 2), bool)
    months = np.arange(np.datetime64("2008-02"), np.datetime64("2013-02"))
    turbulent = np.ones((60, 2, 2)) * 20
    sw = np.ones_like(turbulent) * 10
    lw = np.ones_like(turbulent) * -5
    ek = np.ones_like(turbulent) * 3
    provider = MonthlyFields(months, turbulent + sw + lw, ek, active, {"replay": True})
    a, b = provider(1)
    np.testing.assert_allclose(a + b, 28)
    np.testing.assert_allclose(
        (a + b) * 86400 / (1025 * 3990 * 100), 28 * 86400 / (1025 * 3990 * 100)
    )
