import numpy as np
import pytest
from scipy.sparse import csr_matrix

from ssta_model.analysis.transport_boundary import (
    classify_faces,
    footprint_interfaces,
    linear_absolute_integral,
    pair_moments,
    pair_summary,
    reservoir_endpoints,
)


def test_zero_flux_adjacency_is_not_an_open_and_land_is_separate():
    active = np.ones((2, 4), bool)
    active[:, 3] = False
    core = np.zeros_like(active)
    core[:, 0] = True
    east = np.zeros(active.shape)
    east[0, 0] = 2.0
    south = np.zeros(active.shape)
    a, b, f, axis, code = classify_faces(active, core, active, east, south)
    assert (code == 4).sum() == 1
    assert (code == 3).sum() == 1
    assert np.all(f[code == 4] != 0)
    assert (code == 5).sum() == 4
    assert not np.any((a[code == 4] == 3) | (b[code == 4] == 3))


def test_unknown_flux_next_to_core_is_rejected_without_filling():
    a = np.ones((2, 3), bool)
    e = np.zeros(a.shape)
    e[0, 0] = np.nan
    with pytest.raises(ValueError):
        classify_faces(a, a, a, e, np.zeros(a.shape))


@pytest.mark.parametrize(
    "a,b", [(2.0, 4.0), (-2.0, -4.0), (-2.0, 3.0), (3.0, -2.0), (0.0, 2.0), (0.0, 0.0)]
)
def test_absolute_inflow_integral_matches_exact_RK_samples(a, b):
    duration = 12.0
    step = 1.0
    time = np.arange(13.0)
    explicit = np.trapz(abs(a + (b - a) * time / duration), time)
    actual = linear_absolute_integral(a, b, duration, rk_dt=step)
    np.testing.assert_allclose(actual, explicit, atol=1e-13)
    assert actual >= linear_absolute_integral(a, b, duration) - 1e-13


def test_fixed_mean_difference_and_fluctuation_contributions_are_distinct():
    value = np.array([[0.0, 2.0], [1.0, 4.0], [2.0, 6.0]])
    d, mean, var, square = pair_moments(value, np.array([[0, 1]]))
    np.testing.assert_allclose(square, mean**2 + var)
    s = pair_summary(d, np.ones(1), quantile=True)
    np.testing.assert_allclose(
        s["RMS_K"] ** 2,
        s["mean_spatial_contrast_square_K2"] + s["temporal_variance_of_difference_K2"],
    )


def test_prescribed_reservoir_is_not_the_unsupported_prognostic_temperature():
    control = np.array([[2.0, 8.0], [4.0, 10.0]])
    g = reservoir_endpoints(control, np.array([0]), np.array([1]))
    np.testing.assert_array_equal(g[:, 0], [5.0, 7.0])
    assert not np.array_equal(g[:, 0], control[:, 1])


def test_observation_interface_mapping_is_symmetric_and_retains_internal_case():
    op = csr_matrix([[1.0, 1.0, 0.0, 0.0], [0.0, 0.0, 1.0, 0.0], [0.0, 0.0, 0.0, 1.0]])
    pairs = np.array([[0, 1], [1, 2], [2, 3]])
    crossing, inside = footprint_interfaces(
        op, pairs, np.array([True, True, False]), np.array([[0, 1], [1, 2]])
    )
    np.testing.assert_array_equal(crossing, [True, False])
    np.testing.assert_array_equal(inside, [True, False, False])
    crossing2, inside2 = footprint_interfaces(
        op, pairs[:, ::-1], np.array([True, True, False]), np.array([[1, 0], [2, 1]])
    )
    np.testing.assert_array_equal(crossing2, crossing)
    np.testing.assert_array_equal(inside2, inside)
