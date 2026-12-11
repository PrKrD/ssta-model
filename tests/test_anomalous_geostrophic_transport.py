import numpy as np
import pytest

from ssta_model.analysis.observed_heat_budget import (
    align_monthly,
    intervals,
    longer_intervals,
    weighted_moments,
)
from ssta_model.anomalous_geostrophic_transport import (
    centre,
    covariance,
    gradient,
    paired,
    vector_heating,
)


def test_vector_units_and_east_north_sign():
    np.testing.assert_allclose(
        vector_heating(np.array([[0.1, 0.2]]), np.array([[1e-5, -2e-5]])), 0.2592
    )


@pytest.mark.parametrize("flow", [-3.0, 0.0, 3.0])
def test_constant_temperature_variable_volumes_and_exchange(flow):
    d = paired(
        np.array([[flow]]),
        np.array([[0, 1]]),
        np.array([20.0, 20.0]),
        np.array([20.0, 20.0]),
        np.array([2.0, 5.0]),
    )
    np.testing.assert_allclose(d["total"], 0, atol=0)
    np.testing.assert_allclose(d["D"].sum(), 0)
    np.testing.assert_allclose(
        (d["horizontal"] * np.array([2.0, 5.0]) / 86400).sum(), 0
    )


def test_nonuniform_tracer_and_positive_upward_relaxation():
    d = paired(
        np.array([[3.0]]),
        np.array([[0, 1]]),
        np.array([10.0, 12.0]),
        np.array([8.0, 9.0]),
        np.ones(2),
    )
    np.testing.assert_allclose(d["total"] / 86400, [[-6.0, -6.0]])
    np.testing.assert_allclose(
        d["total"], d["horizontal"] + d["divergence"] + d["exchange"]
    )


def test_exchange_anomaly_not_positive_part_of_divergence_anomaly():
    edge = np.array([[0, 1]])
    t = np.ones(2)
    vol = np.ones(2)
    a = paired(np.array([[3.0]]), edge, t, t, vol)
    b = paired(np.array([[2.0], [-1.0]]), edge, t, t, vol)
    assert b["up"][0, 0] - a["up"][0, 0] == -1
    assert max(b["D"][0, 0] - a["D"][0, 0], 0) == 0
    assert b["down"][1, 0] > 0


def test_unknown_temperature_not_zero_fill():
    d = paired(
        np.array([[1.0]]),
        np.array([[0, 1]]),
        np.array([np.nan, 2.0]),
        np.ones(2),
        np.ones(2),
    )
    assert np.isnan(d["total"]).all()


def test_variable_H_layer_gradient_not_common_depth_gradient():
    lat = np.array([39.0, 40.0, 41.0])
    h = np.broadcast_to(np.array([10.0, 12.0, 14.0])[:, None], (3, 360))
    layer = 20 - 0.1 * h / 2
    base = 20 - 0.1 * h
    correction = (
        gradient(layer, lat)
        - (base - layer)[..., None] * gradient(h, lat) / h[..., None]
    )
    np.testing.assert_allclose(correction[1], 0, atol=1e-18)
    assert abs(gradient(layer, lat)[1, :, 1]).min() > 0


def test_calendar_centring_and_signed_mean_separation():
    x = np.arange(180.0)[:, None] + np.sin(np.arange(180)[:, None])
    anomaly, climate = centre(x)
    np.testing.assert_allclose(anomaly.reshape(15, 12, 1).mean(0), 0, atol=2e-14)
    np.testing.assert_allclose(anomaly + climate[np.arange(180) % 12], x)


def test_actual_midpoint_alignment_and_three_month_integrals():
    months = np.arange(np.datetime64("2004-01"), np.datetime64("2004-06"))
    bounds = np.stack([months, (months + 1)], 1).astype("datetime64[ns]")
    time = bounds[:, 0] + (bounds[:, 1] - bounds[:, 0]) / 2
    days, w = intervals(time, bounds)
    x = np.arange(5.0)[:, None]
    y = align_monthly(x, w)
    assert days[0] == 30 and days[1] == 30
    long, dt, starts = longer_intervals(y, days)
    np.testing.assert_allclose(long[0] * dt[0], (y[:3] * days[:3, None]).sum(0))


def test_weighted_signed_covariance_variance_reassembly():
    x = np.array([[1.0, 2.0], [3.0, -1.0], [2.0, 4.0]])
    f = np.array([[0.5, -1.0], [1.0, 2.0], [-0.1, 1.0]])
    days = np.array([30.0, 29.0, 31.0])
    area = np.array([2.0, 3.0])

    def var(z):
        return weighted_moments(z, days, area)["area_mean_local_variance_K2_day2"]

    np.testing.assert_allclose(
        var(x - f), var(x) + var(f) - 2 * covariance(x, f, days, area)
    )
