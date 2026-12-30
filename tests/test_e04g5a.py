"""Controlled clocks, calendar alignment, monotonicity and rejection."""

import importlib
from pathlib import Path

import numpy as np
import pytest

from ssta_model.physics.masked_advection import MaskedMUSCL


@pytest.fixture(scope="module")
def screen():
    with pytest.MonkeyPatch.context() as patch:
        patch.syspath_prepend(str(Path(__file__).resolve().parents[1] / "experiments"))
        yield tuple(
            importlib.import_module("e04g5a" + suffix)
            for suffix in ("", "_limits", "_compare")
        )


@pytest.mark.parametrize(
    "month,days", [("2007-02", 28), ("2008-02", 29), ("2008-04", 30), ("2008-03", 31)]
)
def test_calendar(screen, month, days):
    driver, _, _ = screen
    for hours in driver.HOURS:
        x = driver.clock(np.datetime64(month), hours, 1 / 16000)
        assert x["n"] * x["dt"] == pytest.approx(days * 86400)
        assert x["dt"] <= hours * 3600
        assert x["steps"] == 2 * x["sub"] * x["n"]
        assert x["rhs"] == 2 * x["steps"]
        assert x["cfl"] <= 0.25
        assert (x["sub"] - 1) * 4000 < x["dt"] / 2
        y = driver.clock(np.datetime64(month), hours, 0)
        assert y["monitors"] == x["n"] and y["steps"] == 0


def test_matches(screen):
    _, _, compare = screen
    assert compare.matched(58, 39) == [(58, 39)]
    assert compare.matched(58, 116) == [(i, 2 * i) for i in range(1, 59)]
    assert compare.matched(58, 10) == [(29, 5), (58, 10)]


def test_stiff(screen):
    _, limits, _ = screen
    assert limits.amplification(2) == 0
    assert -1 < limits.amplification(100) < -0.95
    assert limits.amplification(0.001) == pytest.approx(np.exp(-0.001), abs=1e-10)


def test_separate_cfl(screen):
    _, limits, _ = screen
    w = np.ones((4, 8))
    g = MaskedMUSCL.idealized(w, w.astype(bool), w, np.zeros_like(w))
    t = np.arange(w.size, dtype=float)

    def boundary(seconds):
        return (np.array([]),)

    result, err = limits.transport(g, t, boundary, 4, 1.0)
    assert err < 1e-10 and t.min() <= result.min() <= result.max() <= t.max()
    with pytest.raises(ValueError):
        g.advance(t, 1.0, boundary, "muscl", cfl=0.5)
    native, _ = g.advance(t, 1.0, boundary, "muscl", cfl=0.25)
    np.testing.assert_array_equal(native, limits.transport(g, t, boundary, 8, 1.0)[0])
    with pytest.raises(ValueError, match="envelope"):
        limits.transport(g, t, boundary, 1, 100.0)


def test_invalid_tag(screen):
    with pytest.raises(ValueError):
        screen[0].run("a96")
