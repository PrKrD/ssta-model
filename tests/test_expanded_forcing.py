import numpy as np

from ssta_model.analysis.expanded_forcing import (
    InterceptFreeDesign,
    anomalies,
    fold_basis,
    prescribed_prediction,
    seasons,
)


def sample():
    rng = np.random.default_rng(303)
    months = np.arange("1979-01", "1999-01", dtype="datetime64[M]")
    return rng, months, np.arange(48, 240)


def test_fold_eof_training_invariant_to_heldout_pressure():
    rng, months, train = sample()
    x = rng.normal(size=(240, 50))
    pc, eigen = fold_basis(x @ x.T, months, train, 24)
    changed = x.copy()
    changed[:48] += rng.normal(size=(48, 50)) * 100
    p2, e2 = fold_basis(changed @ changed.T, months, train, 24)
    np.testing.assert_allclose(eigen, e2, atol=1e-11)
    np.testing.assert_allclose(
        abs(pc[train].T @ p2[train] / 191), np.eye(24), atol=1e-10
    )
    assert not np.allclose(abs(pc[:48]), abs(p2[:48]))


def test_fold_projection_matches_explicit_training_svd():
    rng, months, train = sample()
    raw = rng.normal(size=(240, 45)) + np.arange(240)[:, None] * 0.2
    x, _ = anomalies(raw, months, train)
    _, s, v = np.linalg.svd(x[train], full_matrices=False)
    expected = x @ v[:24].T / (s[:24] / np.sqrt(191))
    reference, _ = anomalies(raw, months, np.arange(240))
    actual, _ = fold_basis(reference @ reference.T, months, train)
    np.testing.assert_allclose(
        abs(actual.T @ expected / 240), abs(expected.T @ expected / 240), atol=1e-10
    )


def test_intercept_free_is_constrained_fit_not_discarded_intercept():
    rng, months, train = sample()
    x = rng.normal(size=(240, 24)) + 2
    y = rng.normal(size=(240, 3)) + 9
    for seasonal in [False, True]:
        d = InterceptFreeDesign(x, months, train, 24, seasonal)
        b = d.fit(y)
        for group, (ids, _, _) in enumerate(d.factors):
            np.testing.assert_allclose(
                b[group], np.linalg.lstsq(x[ids], y[ids], rcond=None)[0], atol=1e-12
            )
        assert abs(d.predict(b).mean()) > 1


def test_target_climate_and_seasonal_component_linearity():
    rng, months, train = sample()
    raw = rng.normal(size=(240, 3))
    x, climate = anomalies(raw, months, train)
    changed = raw.copy()
    changed[:48] += 123
    _, c2 = anomalies(changed, months, train)
    np.testing.assert_array_equal(climate, c2)
    pc = rng.normal(size=(240, 24))
    d = InterceptFreeDesign(pc, months, train, 24, True)
    np.testing.assert_allclose(d.fit(x + 2 * x), d.fit(x) + d.fit(2 * x), atol=1e-12)
    np.testing.assert_array_equal(
        seasons(months[:12]), [0, 0, 1, 1, 1, 2, 2, 2, 3, 3, 3, 0]
    )


def test_shared_regional_statistics_match_direct_scaled_calculation():
    from ssta_model.expanded_seasonal_forcing import (
        accumulate,
        local_statistics,
        summarize,
    )

    rng, _, _ = sample()
    q, p = rng.normal(size=(60, 9)), rng.normal(size=(60, 9))
    area, factor = rng.uniform(1, 5, 9), rng.uniform(0.001, 0.1, 9)
    use = np.arange(9) % 2 == 0
    acc = {}
    accumulate(acc, ["test"], local_statistics(q, p), area, use, factor)
    actual = summarize(acc)["test"]
    expected = local_statistics(q[:, use] * factor[use], p[:, use] * factor[use])
    for name, values in expected.items():
        np.testing.assert_allclose(
            actual[name], np.average(values, weights=area[use]), atol=1e-14
        )


def test_prescribed_pc_interface_keeps_nonzero_realization_means():
    rng, months, train = sample()
    pc = rng.normal(size=(240, 24)) + 2
    y = rng.normal(size=(240, 3)) + 9
    for seasonal in [False, True]:
        d = InterceptFreeDesign(pc, months, train, 24, seasonal)
        beta = d.fit(y)
        np.testing.assert_array_equal(
            prescribed_prediction(pc, months, beta), d.predict(beta)
        )
        other = np.ones_like(pc) * 3
        actual = prescribed_prediction(other, months, beta)
        assert abs(actual.mean()) > 1
