"""N04 observers preserve numerical returns and policy gates retain all targets."""

from types import SimpleNamespace

import numpy as np
import pytest

from ssta_model.extended_coupling import StageMonitor


@pytest.mark.parametrize(
    "kind,args,expected",
    [
        ("A", (np.zeros(2), 43200.0), 43200.0),
        ("B", (np.zeros(2), np.zeros(2), 86400.0), 86400.0),
    ],
)
def test_stage_observer_returns_original_objects_without_state_mutation(
    kind, args, expected
):
    state = np.array([1.0, -2.0])
    info = {"exact": "ledger"}
    result = (state, info)
    seen = []
    monitor = StageMonitor.__new__(StageMonitor)
    monitor.sample = lambda actual, k, dt: seen.append((actual, k, dt))
    proxy = monitor.proxy(
        SimpleNamespace(step=lambda *a, **k: result, geometry="original"), kind
    )
    assert proxy.geometry == "original"
    assert proxy.step(*args) is result
    assert seen[0][0] is state and seen[0][1:] == (kind, expected)
    np.testing.assert_array_equal(state, [1.0, -2.0])


def test_acceptance_rejects_one_bad_endpoint_or_mask_and_nonfinite_values():
    from ssta_model.analysis.extended_coupling import acceptance

    criteria = {"rms_K": 0.005, "p99_K": 0.01, "maximum_K": 0.05}
    valid = {"rms_K": 0.001, "p99_K": 0.005, "maximum_K": 0.02}
    assert acceptance([valid], criteria)["passed"]
    for key in criteria:
        bad = {**valid, key: criteria[key] + 1e-9}
        assert not acceptance([valid, bad], criteria)["passed"]
        assert not acceptance([valid, {**valid, key: float("nan")}], criteria)["passed"]
    assert not acceptance([], criteria)["passed"]
