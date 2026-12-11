import numpy as np

from ssta_model.coeval_surface_reference import (
    anomaly_components,
    monthly_reduce,
    sample_bilinear,
)


def test_finite_monthly_counts_not_zero_fill():
    a = np.array([[2.0, np.nan], [4.0, 6.0], [6.0, np.nan]])
    mean, count, strict = monthly_reduce(a, 3)
    np.testing.assert_array_equal(count, [3, 1])
    np.testing.assert_allclose(mean, [4, 6])
    assert np.isnan(strict[1]) and strict[0] == 4


def test_bilinear_linear_field_and_no_edge_extrapolation():
    y = np.array([30.0, 31.0, 32.0])
    x = np.array([-80.0, -79.0, -78.0])
    field = 2 * y[:, None] + x[None, :]
    result = sample_bilinear(
        field, y, x, np.array([30.5, 29.9]), np.array([-79.5, -79.0])
    )
    np.testing.assert_allclose(result[0], -18.5)
    assert np.isnan(result[1])
    field[1, 1] = np.nan
    assert np.isnan(
        sample_bilinear(field, y, x, np.array([30.5]), np.array([-79.5]))[0]
    )


def test_calendar_climatology_and_signed_covariance_cancellation():
    t = np.arange(180)
    seasonal = np.sin(2 * np.pi * t / 12)[:, None, None] * np.ones((1, 2, 2))
    interannual = (t // 12)[:, None, None] * np.ones((1, 2, 2)) * 0.01
    surface = seasonal + interannual
    shear = -0.5 * surface
    s, v, vs, vv, cov, total = anomaly_components(surface, shear, True)
    np.testing.assert_allclose(s.reshape(15, 12, 2, 2).mean(0), 0, atol=1e-15)
    assert (cov < 0).all()
    np.testing.assert_allclose(total, 0.25 * vs)
    _, _, full, _, _, _ = anomaly_components(surface, shear, False)
    assert (full > vs).all()
