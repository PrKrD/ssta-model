"""Short risk transients must remain visible alongside pooled-time statistics."""

import numpy as np

from ssta_model.analysis.expanded_cnes_transport import comparison


def test_per_time_scope_exposes_a_transient_hidden_by_pooled_percentile():
    data = {
        "area": np.ones((1, 100)),
        "latitude": np.array([78.0]),
        "longitude": np.arange(100) * 0.5,
    }
    a = np.zeros((28, 1, 100))
    b = a.copy()
    a[0, 0, 50] = 0.0285
    mask = {"risk": np.ones((1, 100), bool)}
    criteria = {"rms_K": 0.005, "p99_K": 0.01, "maximum_K": 0.05}
    pooled = comparison(a, b, data, mask, np.arange(1, 29) * 86400, criteria)[0]
    first = comparison(a[:1], b[:1], data, mask, np.array([86400.0]), criteria)[0]
    assert pooled["passed"]
    assert not first["passed"] and first["p99_K"] > 0.01
    assert first["maximum_K"] == pooled["maximum_K"] == 0.0285
