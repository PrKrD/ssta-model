"""A05 analytic, leakage, physical and retained-product regression checks."""

import os
from pathlib import Path

import numpy as np
import pytest

from ssta_model.analysis import atmosphere_skill as s
from ssta_model.analysis import atmosphere_targets as source
from ssta_model.analysis import pressure_span as span
from ssta_model.analysis.forcing_characterization import apply, block_operator
from ssta_model.analysis.forcing_representation import calendar_transform
from ssta_model.analysis.unreconstructed_forcing import fixed_gradient_heating


def test_calendar_and_leakage():
    span.aligned(span.MONTH)
    with pytest.raises(ValueError):
        span.aligned(span.MONTH[::-1])
    t = span.MONTH[:84]
    train = np.arange(60)
    rng = np.random.default_rng(42)
    raw = rng.normal(size=(84, 9)) + np.arange(84)[:, None] % 12
    c = calendar_transform(t, train)
    np.testing.assert_allclose((c @ raw)[:60].reshape(5, 12, 9).mean(0), 0, atol=1e-14)
    ref = span.scores(raw @ raw.T, t, train, 6)[0]
    copy = raw.copy()
    copy[60:] += 20
    pc = span.scores(copy @ copy.T, t, train, 6)[0]
    np.testing.assert_allclose(ref[train], pc[train], atol=1e-11)
    assert not np.allclose(ref[60:], pc[60:])
    with pytest.raises(ValueError):
        span.scores(raw @ raw.T, t, train, 10)


def test_signal():
    lat = np.array([0, 60, 90])
    w = span.latitude_weights(lat)
    np.testing.assert_allclose(w**2, [1, 0.5, 0])
    x = np.random.default_rng(1).normal(size=(72, 5))
    t = span.MONTH[:72]
    i = np.arange(72)
    pc, e = span.scores(x @ x.T, t, i, 5)
    np.testing.assert_allclose(pc.std(0, ddof=1), 1)
    y = 3 * pc[:, 0] - 2 * pc[:, 2]
    for z in [pc, -pc]:
        b = s.fit(z, y, i)
        np.testing.assert_allclose(z @ b, y, atol=1e-12)
        rem = y - z[:, :2] @ b[:2]
        assert rem @ rem == pytest.approx(4 * 71)
    assert np.all(np.diff(e) < 0)
    with pytest.raises(ValueError):
        s.fit(pc, y * np.nan, i)


def test_mapping():
    a = np.array([[1.0, 2.0, 3.0]])
    mask = np.array([[True, False, True]])
    op = block_operator(np.zeros_like(a, int), a, mask, np.array([0]))
    y = apply(op, np.array([[[1.0, np.nan, 3.0]]]), mask)
    assert y.item() == pytest.approx(2.5)
    with pytest.raises(ValueError):
        apply(op, np.full((1, 1, 3), np.nan), mask)
    np.testing.assert_array_equal(
        fixed_gradient_heating(
            1, 2, np.array([1.0, np.nan]), -2, np.array([True, False])
        ),
        [-3, 0],
    )
    assert source.tendency(100, 50) == pytest.approx(2 * source.tendency(100, 100))
    with pytest.raises(ValueError):
        source.tendency(1, 0)


@pytest.mark.parametrize("n", [59, 60])
def test_periodic(n):
    h = np.array([25.0, 150.0])
    u = np.arange(n)[:, None]
    q = np.cos(2 * np.pi * u * 8 / n) + 2
    x = source.tendency(q, h)
    y = source.thermal(x, h)
    a = np.exp(-365.25 / 12 * source.GAMMA * source.SCALE / h)
    np.testing.assert_allclose(
        y, a * np.roll(y, 1, axis=0) + (1 - a) * q / source.GAMMA, atol=1e-14
    )
    np.testing.assert_allclose(y.mean(0), 2 / source.GAMMA)
    np.testing.assert_allclose(sum(s.spectrum(x).values()), x.var(0))
    assert s.spectrum(x)["fast"][0] == pytest.approx(x[:, 0].var())


def test_signed_and_partition():
    x = np.arange(40.0).reshape(10, 4)
    w = np.arange(1, 5.0)
    m = s.channel_stats([x, -x / 2], w)
    assert m["corr"] == pytest.approx(-1)
    assert m["total"] == pytest.approx(m["A"] / 4)
    r = s.skill(x, 2 * x, w)
    assert r["cov"] == pytest.approx(-2 * r["target"])
    labels = np.array([range(4), [0, 0, 1, 1], *[np.zeros(4, int)] * 3])
    z = dict(s.hierarchy(x, w, labels, True))
    assert z[1]["instant"] > 0 and abs(z[1]["departure"]) < 1e-12
    assert s.ratio(1, 1e-15) is None


@pytest.mark.skipif(
    os.getenv("SSTA_A05_HISTORY") != "1", reason="retained offline products"
)
def test_original():
    d = Path("runs/a05")
    for h in ("north", "south"):
        with np.load(d / "pressure" / (h + ".npz")) as z:
            pc = z["pc"][:, :24]
        provider = source.e.original_pressure(Path("."), h)
        np.testing.assert_array_equal(pc[source.OVER], provider.pcs[1:])
        with np.load(d / (h + "_pair") / (h + ".npz")) as src:
            assert src["beta_error"] < 1e-10
            rows = src["rows"]
            mapped = pc[source.OVER] @ (pc.T @ src["common"] / 573)
            reference = np.load(d.parent / "a04b/fixed" / (h + "_maps.npz"))["sources"]
            np.testing.assert_allclose(
                mapped.transpose(1, 0, 2), reference[:, :, rows], atol=3e-14, rtol=2e-12
            )
