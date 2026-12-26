import numpy as np

from ssta_model.analysis.vertical_exchange_adequacy import (
    anomaly,
    signed_divergence,
    thermal_stats,
)


def test_shared_face_return_flow_and_positive_part_of_mean_differ():
    edges = np.array([[0, 1]])
    d = signed_divergence(np.array([[2.0], [-2.0]]), edges, 2)
    np.testing.assert_array_equal(d, [[2, -2], [-2, 2]])
    np.testing.assert_array_equal(np.maximum(d.mean(0), 0), [0, 0])
    np.testing.assert_array_equal(np.maximum(d, 0).mean(0), [1, 1])


def test_thermal_product_anomaly_and_signed_covariance():
    theta = np.array([[-1.0], [1.0], [-1.0], [1.0]])
    rate = np.array([[1.0], [2.0], [1.0], [2.0]])
    baseline = -theta
    add = anomaly(rate * (2 - theta), np.zeros(4, int))
    assert not np.array_equal(add, rate * (-theta))
    r = thermal_stats(theta, baseline, np.ones(1), np.ones(1), np.ones(4))
    assert r["area"]["rms_K_day"] == 1
    assert r["area"]["layer_covariance_K2_day"] == -1
    assert r["upward_transport"]["damping_weighted_fraction"] == 1
