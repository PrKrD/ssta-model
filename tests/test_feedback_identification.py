"""Independent manufactured checks for A07, including box timing."""

import json
import os
from pathlib import Path

import numpy as np
import pytest
from scipy.integrate import quad

from ssta_model.analysis import feedback_identification as f
from ssta_model.analysis.atmosphere_skill import fit
from ssta_model.analysis.pressure_span import MONTH, scores


def test_direction_and_select():
    t = np.arange(180)
    s = np.outer(np.sin(0.18 * t), [1.0, 2.0, 0.01, 0.0, 1.0])
    q = -s * np.array([3, -2, 1, 1, 0])
    z = f.lagged(s, q, t, True)
    np.testing.assert_allclose(z[:3, 4, :2], [[3, -2]] * 3, atol=1e-12)
    assert np.isnan(z[0, 4, 3]) and z[1, 4, 4] == 0
    use = f.select(z, np.ones(5, bool))
    assert use.tolist() == [True, True, False, False, True]
    row = f.summary(z[0], np.array([2.0, 1, 1, 1, 1]), use)
    assert row["positive"] == pytest.approx(3)
    assert row["signed"] == pytest.approx(1)
    rng = np.random.default_rng(42)
    x = rng.normal(size=(180, 1))
    y = np.zeros_like(x)
    y[2:] = x[:-2]
    v = f.lagged(x, y, t, True)
    assert v[1, 2, 0] == pytest.approx(x[1:-2].var(ddof=1))
    for k, j in enumerate([1, 2, 3, 0, -1]):
        ix = np.arange(3, 180 - int(j < 0))
        assert v[k, 1, 0] == pytest.approx(np.cov(x[ix - j, 0], x[ix, 0])[0, 1])


def test_folds():
    rng = np.random.default_rng(5)
    x = rng.normal(size=(574, 7))
    tr, te = f.split(2)
    assert min(abs(tr[:, None] - te).ravel()) == 4
    for i in f.responses(tr):
        assert set(range(i - 3, i + 1)) <= set(tr)
    before = f.anomaly(x, tr, True)
    x[te] += 20
    np.testing.assert_array_equal(before[tr], f.anomaly(x, tr, True)[tr])
    for m in range(12):
        np.testing.assert_allclose(before[tr[tr % 12 == m]].mean(0), 0, atol=1e-13)
    np.testing.assert_allclose(tr @ before[tr], 0, atol=1e-10)
    p = scores(x @ x.T, MONTH, tr, 3)[0]
    x[te] *= -1
    y = scores(x @ x.T, MONTH, tr, 3)[0]
    np.testing.assert_allclose(abs(p[tr]), abs(y[tr]), atol=1e-10)


@pytest.mark.parametrize("tau", [0.1, 5, 10, 20, 100 * f.CP / (86400 * f.GAMMA)])
@pytest.mark.parametrize("k", [1, 2, 3])
def test_box(tau, k):
    d = 30.0
    a, b = 1 / tau, 86400 * f.GAMMA / (100 * f.CP)
    z = f.slab(100, tau, d, k)

    def average(fun):
        return quad(
            lambda x: (d - abs(x)) * fun(k * d + x) / d**2,
            -d,
            d,
            points=[0],
            epsabs=1e-13,
        )[0]

    def ss(t):
        if abs(a - b) < 1e-12:
            return (1 + a * t) * np.exp(-a * t)
        return (a * np.exp(-b * t) - b * np.exp(-a * t)) / (a - b)

    assert z["box"] == pytest.approx(
        f.GAMMA * (1 - average(lambda t: np.exp(-a * t)) / average(ss)),
        rel=1e-9,
        abs=1e-10,
    )
    if tau == 10:
        assert z["box"] == pytest.approx(
            [14.34252, 15.97723, 16.067][k - 1], abs=0.00001
        )
        assert z["dc"] == pytest.approx(1.464, abs=0.0005)
        assert z["ar_dc"] > z["dc"]
        assert z["r_box"] > z["r_instant"]
    if tau == 0.1:
        assert abs(z["box"] - f.GAMMA) < 0.001


def test_projection_and_proxy():
    t = np.arange(120)
    x = np.linalg.qr(np.column_stack([np.sin(t), np.cos(t)]))[0] * np.sqrt(119)
    s = x[:, :1]
    q = -2 * s + x[:, 1:]
    raw, ps = f.adjustment(x, q, s, t, 2.0)
    np.testing.assert_allclose(raw + 2 * ps, x @ fit(x, q + 2 * s, t), atol=1e-12)
    assert f.pair(s, s, np.ones(1))["rms"] == 0
    theta = s.copy()
    theta[t % 12 < 3] *= -1
    assert f.pair(s, theta, np.ones(1))["rms"] > 0
    np.testing.assert_allclose(
        f.exchange(q, raw, ps, s, 2, s)["restore_t"], 0, atol=1e-24
    )
    assert f.source(raw, 2 * ps, s, np.ones(1))["cross"] < 0
    # Fixed predictors: changing the state by one changes exchange by -gamma only.
    np.testing.assert_allclose(
        (raw + 2 * ps - 2 * (theta + 1)) - (raw + 2 * ps - 2 * theta), -2
    )


def test_volume_and_response():
    a, b = f.coarse(np.array([50, 250]), np.array([1.0, -1]), np.ones(2))
    assert a == pytest.approx(b)
    assert a == pytest.approx(10.71482643)
    c, e, m = f.transfer(150, 3)
    np.testing.assert_allclose(
        [abs(e / c) ** 2, abs(m / c) ** 2], [1.233633909, 0.616898276], rtol=1e-9
    )
    np.testing.assert_allclose(f.transfer(100, 0), 1 / f.GAMMA, atol=1e-14)


@pytest.mark.skipif(
    os.getenv("SSTA_A07_HISTORY") != "1", reason="retained native A07 estimates"
)
def test_original_feedback():
    root = Path("runs/a07")
    data = np.load(root / "native.npz")
    z, w = data["z"], data["w"]
    keep = f.select(z, data["ok"]) & (z[0, 4] > 0)
    assert keep.sum() == 303211
    assert np.average(z[0, 4, keep], weights=w[keep]) == pytest.approx(
        f.GAMMA, rel=1e-9
    )
    assert json.loads((root / "baseline.json").read_text())[
        "eligible"
    ] == pytest.approx(w.sum())
