"""Analytical gates for A03; no historical writers or integrations."""

import numpy as np
import pytest

from ssta_model.analysis import spatial_temporal as s


def test_uniform_unequal_and_signed_contrasts():
    t = np.tile([-1.0, 1.0], 30)
    uniform = np.column_stack([t, t])
    opposite = np.column_stack([t, -t])
    w = s.weights([1, 3])
    np.testing.assert_allclose(s.moments(uniform, w)[0], [1, 1, 0])
    np.testing.assert_allclose(s.moments(opposite, w)[0], [1, 0.25, 0.75])
    np.testing.assert_allclose(s.moments(opposite, s.weights([1, 1]))[0], [1, 0, 1])
    for scale, skill, r in [(1, 1, 1), (-1, -3, -1), (0, 0, None)]:
        row = s.contrast(scale * opposite, opposite, w)
        assert row["skill"] == pytest.approx(skill)
        assert row["r"] == r
        assert row["error"] == pytest.approx(0.75 * (1 - scale) ** 2)
        assert row["error"] == pytest.approx(
            row["crmse"][0] ** 2 - row["crmse"][1] ** 2
        )
    assert s.contrast(opposite, uniform, w)["skill"] is None
    assert s.contrast(opposite, opposite, w)["shares"] == [None, None]


def test_nesting_preserves_area_and_blocks_land():
    a = np.array([1.0, 2.0, 3.0, 4.0])
    lon = np.arange(4) + 0.5
    lat = lon * 0 + 0.5
    edges = np.array([[0, 1], [1, 2]])
    fields = np.outer(np.sin(np.arange(60)), a)
    levels, ids = s.hierarchy({"Argo": fields, "B0": fields}, a, lat, lon, edges, 0)
    assert [z["count"] for z in levels.values()] == [4, 3, 2, 2, 1]
    assert ids[3, 2] != ids[3, 3]
    assert sum(v["removed"].get("B0", 0) for v in levels.values()) == pytest.approx(
        s.moments(fields, s.weights(a))[0][2]
    )


@pytest.mark.parametrize("n", [60, 132, 180])
def test_frequency_identity(n):
    t = np.arange(n)
    r = np.cos(2 * np.pi * t / 12)
    d = np.sin(2 * np.pi * t / 3)
    x = np.column_stack([r + d, r - d])
    w = s.weights([1, 1])
    result = s.power(x, w)
    np.testing.assert_allclose(result["variance"], [1, 0.5, 0.5], atol=1e-12)
    for k, target in [("1to7yr", [0.5, 0.5, 0]), ("subannual", [0.5, 0, 0.5])]:
        np.testing.assert_allclose(result["band"][k]["power"], target, atol=1e-12)
    if n == 60:
        assert result["band"]["longer_than7yr"] is None
    for mode in ["calendar", "harmonic"]:
        np.testing.assert_allclose(s.transform(r[:, None], mode), 0, atol=1e-12)
    for length in [59, 60]:
        z = (-1.0) ** np.arange(length)
        assert s.power(z[:, None], np.ones(1))["variance"][0] == pytest.approx(z.var())


def test_calendar_projection_white_noise():
    x = np.random.default_rng(3103).standard_normal((60, 5000))
    y = s.transform(x, "calendar")
    np.testing.assert_allclose(y.reshape(5, 12, -1).mean(0), 0, atol=1e-14)
    assert y.var() == pytest.approx(0.8, abs=0.01)
    assert (y[12:] * y[:-12]).mean() / y.var() == pytest.approx(-0.25, abs=0.012)


def test_missing_support():
    for a in [[], [1, 0], [1, np.nan]]:
        with pytest.raises(ValueError):
            s.weights(a)
    for x in [np.ones((13, 2)), np.full((12, 2), np.nan)]:
        with pytest.raises(ValueError):
            s.transform(x, "calendar")
