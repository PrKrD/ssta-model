"""Controlled statistical cases, independent of protected scientific products."""

import numpy as np
import pytest
from scipy.sparse import csr_matrix

from ssta_model.analysis import variability as v


def test_sparse_volume_aggregation():
    w = csr_matrix([[1.0, 3.0, 0.0], [4.0, 0.0, 0.0]])
    active = np.array([True, True, False])
    np.testing.assert_allclose(
        v.aggregate_model(w, np.array([[2.0, 6.0, np.nan]]), active), [[5, 2]]
    )
    np.testing.assert_allclose(
        v.aggregate_model(w, np.array([[7.0, 7.0, np.nan]]), active), 7
    )
    with pytest.raises(ValueError):
        v.aggregate_model(w, np.array([[np.nan, 1.0, 0.0]]), active)
    with pytest.raises(ValueError):
        v.aggregate_model(csr_matrix([[0.0, 0.0, 1.0]]), np.ones((1, 3)), active)


def test_calendar_and_endpoint_labels():
    endpoints = np.arange("1979-03", "1984-03", dtype="datetime64[M]")
    completed = endpoints - 1
    assert str(completed[0]) == "1979-02"
    np.testing.assert_array_equal(
        v.calendar_window(completed, "1980-02", 48), np.arange(12, 60)
    )
    with pytest.raises(ValueError):
        v.calendar_window(completed, "1980-02", 49)
    with pytest.raises(ValueError):
        v.calendar_window(completed[[0, 2]], "1979-02", 2)


def test_local_pooled_and_regional_variance_are_distinct():
    x = np.array([[-1.0, 11.0], [1.0, 9.0]] * 8)
    a = np.array([1.0, 3.0])
    r = v.amplitude(x, a)
    assert r["summary"]["area_mean_local_variance_K2"] == 1
    assert r["summary"]["pooled_raw_space_time_variance_K2"] == 19.75
    assert r["summary"]["regional_mean_temporal_variance_K2"] == 0.25
    assert v.variance_comparison(np.ones(2), np.array([2.0, 4.0]), a)[
        "variance_ratio_area_means"
    ] == pytest.approx(1 / 3.5)


def test_calendar_centring_preserves_spatial_mean_signal():
    months = np.arange("2008-02", "2013-02", dtype="datetime64[M]")
    x = np.arange(60.0)[:, None] + np.array([0.0, 100.0])
    c = v.centre(x)
    assert not np.allclose(c.mean(axis=1), 0)
    s = v.centre(x, months, True)
    for m in range(12):
        np.testing.assert_allclose(
            s[months.astype(int) % 12 == m].mean(axis=0), 0, atol=1e-14
        )


def sample():
    rng = np.random.default_rng(9)
    return rng.normal(size=(60, 25)), np.arange(1.0, 26.0)


def test_eof_normalization_reconstruction_and_projection():
    x, a = sample()
    e = v.eof(x, a)
    np.testing.assert_allclose(
        (e["unit_pattern"] * (a / a.sum())) @ e["unit_pattern"].T, np.eye(5), atol=1e-12
    )
    np.testing.assert_allclose(np.var(e["pc_sigma"], axis=0), 1)
    assert e["eigenvalues"].sum() == pytest.approx(
        np.average(np.var(x, axis=0), weights=a)
    )
    p = v.project(x, e, a)
    np.testing.assert_allclose(p["variance_K2"], e["eigenvalues"][:5], atol=1e-13)
    assert p["captured_fraction"]["5"] == pytest.approx(e["fractions"][:5].sum())
    assert e["reconstruction_relative_error"] < 1e-12


def test_eof_sign_order_and_subspaces():
    x, a = sample()
    e = v.eof(x, a)
    order = [2, 0, 4, 1, 3]
    b = {
        **e,
        "pattern_K": -e["pattern_K"][order],
        "unit_pattern": -e["unit_pattern"][order],
    }
    s = v.eof_similarity(e, b, a)
    for row in s["one_to_one_matching"]:
        assert row["correlation"] == pytest.approx(-1)
        assert row["display_sign"] == -1
    assert s["subspaces"]["5"]["mean_squared_cosine"] == pytest.approx(1)


def test_seasonal_eof_rank():
    x = np.random.default_rng(3).normal(size=(60, 80))
    months = np.arange("2008-02", "2013-02", dtype="datetime64[M]")
    assert v.eof(v.centre(x, months, True), np.ones(80))["rank"] <= 48


def test_acf_pairwise_counts_constant_and_missing():
    x = np.arange(20.0, dtype=float)
    x[4] = np.nan
    r, n = v.acf(x)
    good = np.isfinite(x[:-1]) & np.isfinite(x[1:])
    assert n[0, 0] == good.sum()
    assert r[0, 0] == pytest.approx(np.corrcoef(x[:-1][good], x[1:][good])[0, 1])
    assert np.isnan(v.acf(np.ones(20))[0]).all()


def test_shared_distributions_and_zero_ratios():
    x = np.array([[-2.0, 0.0], [0.0, 2.0]])
    d = v.distribution(x, np.ones(2))
    assert d["mean_K"] == 0
    assert d["fraction_abs_above"]["1"] == 0.5
    assert sum(d["histogram_probability_mass"]) == pytest.approx(1)
    r = v.variance_comparison(np.ones(2), np.array([0.0, 1.0]), np.ones(2))
    assert np.isnan(r["local_ratio"][0])
    assert r["zero_observed_variance_area_m2"] == 1


def test_reproducible_pairs_distances_and_coherence():
    lat = np.arange(30.5, 36, 1)
    lon = np.arange(-179.5, 180, 1)
    yy, xx = np.meshgrid(lat, lon, indexing="ij")
    use = xx < -169
    y, z = yy[use], xx[use]
    mask = np.ones(len(y), bool)
    p, dist, direction, bins = v.sampled_pairs(y, z, mask, use, lat, lon)
    p2 = v.sampled_pairs(y, z, mask, use, lat, lon)[0]
    np.testing.assert_array_equal(p, p2)
    assert len(p) > 0 and np.all(p[:, 0] < p[:, 1])
    assert np.all((dist > 0) & (dist <= 3200))
    adjacent = (y[p[:, 1]] - y[p[:, 0]] == 1) & (z[p[:, 1]] == z[p[:, 0]])
    assert adjacent.any()
    np.testing.assert_allclose(dist[adjacent], 6371.229 * np.pi / 180, rtol=1e-12)
    x = np.broadcast_to(np.arange(60.0)[:, None], (60, len(y)))
    c = v.coherence(x, np.ones(len(y)), p, dist, direction, bins)
    for row in c["all"]:
        if row["pair_count"]:
            assert row["correlation"] == pytest.approx(1)
