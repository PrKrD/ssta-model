import numpy as np

from ssta_model.analysis.effective_surface_exchange import (
    averaging_windows,
    closure_fields,
    local_groups,
    pooled_relationship,
)
from ssta_model.analysis.expanded_forcing import InterceptFreeDesign, anomalies


def test_training_only_climates_projections_and_pooled_a_are_isolated():
    rng = np.random.default_rng(16)
    months = np.datetime64("2004-01", "M") + np.arange(180)
    train = np.arange(60, 180)
    pc = rng.normal(size=(180, 4))
    s = rng.normal(size=(180, 3))
    t = rng.normal(size=(180, 3))
    area = np.array([1.0, 2.0, 4.0])

    def fit(s, t):
        sn, sc = anomalies(s, months, train)
        tn, tc = anomalies(t, months, train)
        d = InterceptFreeDesign(pc, months, train, 4, False)
        bs, bt = d.fit(sn), d.fit(tn)
        a, _ = pooled_relationship(sn - d.predict(bs), tn - d.predict(bt), area, train)
        group = local_groups(
            months, np.array([30.0, -30.0, 30.0]), np.array([20.0, 80.0, 180.0])
        )
        c, _ = pooled_relationship(
            sn - d.predict(bs), tn - d.predict(bt), area, train, group
        )
        return sc, tc, bs, bt, a, c

    expected = fit(s, t)
    changed_s = s.copy()
    changed_t = t.copy()
    changed_s[:60] += 100
    changed_t[:60] -= 200
    for a, b in zip(expected, fit(changed_s, changed_t)):
        np.testing.assert_array_equal(a, b)


def test_physical_area_weighted_through_origin_pooling_and_negative_a():
    t = np.array([[1.0, 2.0], [2.0, 3.0]])
    s = np.array([[2.0, -2.0], [4.0, -3.0]])
    area = np.array([1.0, 5.0])
    a, _ = pooled_relationship(s, t, area, np.arange(2))
    expected = -11 / 14
    np.testing.assert_allclose(a, [expected])
    assert a[0] < 0


def test_closure_algebra_signs_and_zero_atmospheric_response():
    t = np.array([[1.0, -1.0], [2.0, -2.0]])
    zero = np.zeros_like(t)
    group = np.array([[0, 1], [2, 3]])
    a = np.arange(1, 13) / 12
    temp, q = closure_fields(zero, t, zero, zero, zero, 16.0, 0.8, a, group)
    np.testing.assert_allclose(temp["B_constant"], 0.8 * t)
    assert np.all(q["B_constant"] * t < 0) and np.all(q["C_season_H"] * t < 0)
    _, q = closure_fields(zero, zero, zero, zero, zero, 16.0, 0.8, a, group)
    for value in q.values():
        np.testing.assert_array_equal(value, zero)


def test_calendar_windows_never_cross_blocks_and_hemispheres_are_explicit():
    months = np.datetime64("2004-01", "M") + np.arange(60)
    assert len(averaging_windows(months, "monthly")) == 60
    assert len(averaging_windows(months, "seasonal")) == 19
    assert len(averaging_windows(months, "annual")) == 5
    assert len(averaging_windows(months, "local_winter", True)) == 4
    assert len(averaging_windows(months, "local_winter", False)) == 5
    for window in averaging_windows(months, "seasonal"):
        assert len(window) == 3 and window.min() >= 0 and window.max() < 60
    g = local_groups(months[:1], np.array([30.0, -30.0]), np.array([20.0, 20.0]))
    np.testing.assert_array_equal(g, [[0, 6]])
