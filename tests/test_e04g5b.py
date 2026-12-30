"""The isolated CFL experiment cannot silently change production clocks."""

import importlib
from pathlib import Path

import numpy as np
import pytest

from ssta_model.physics.masked_advection import MaskedMUSCL


@pytest.fixture(scope="module")
def engine():
    with pytest.MonkeyPatch.context() as patch:
        patch.syspath_prepend(str(Path(__file__).resolve().parents[1] / "experiments"))
        yield tuple(
            importlib.import_module("e04g5b" + suffix)
            for suffix in ("", "_compare", "_controls")
        )


def graph():
    v = np.ones((4, 9))
    m = v.astype(bool)
    m[:, 0] = False
    return MaskedMUSCL.idealized(v, m, v, np.zeros_like(v))


@pytest.mark.parametrize("target", [0.125, 0.25, 0.3, 0.375, 0.5])
def test_isolated(engine, target):
    run, _, controls = engine
    g = graph()
    t = np.linspace(-1, 1, len(g.active))

    def boundary(s):
        return (np.full_like(g.outward, s - 0.5),)

    x, log = run.experimental_advance(g, target, t, 1.0, boundary, "muscl", cfl=0.25)
    n = int(np.ceil(2 / target))
    assert log["substeps"] == n and log["max_absolute_face_CFL"] == 2 / n
    assert log["exceeds_reference"] == (2 / n > 0.25)
    ref, b = controls.rk(g, t, lambda f: boundary(f)[0], n, 1.0)
    # Independent donor clocks use j/n versus j*(1/n).
    np.testing.assert_allclose(x, ref, rtol=0, atol=np.finfo(float).eps)
    assert b["closure"] < 1e-10
    with pytest.raises(ValueError):
        g.advance(t, 1.0, boundary, "muscl", cfl=0.5)
    if target <= 0.25:
        np.testing.assert_array_equal(
            x, g.advance(t, 1.0, boundary, "muscl", cfl=target)[0]
        )


def test_fail_closed(engine):
    run, _, _ = engine
    for target in [0, 0.501, 1.0, np.nan]:
        with pytest.raises(ValueError):
            run.experimental_advance(
                graph(), target, None, 1.0, None, "muscl", cfl=0.25
            )
    for tag in ("r12501", "y72500", "s12250/", "a12000"):
        with pytest.raises(ValueError):
            run.decode(tag)
    assert run.decode("n24375") == ("n", 24, 0.375)


def test_season(engine):
    _, compare, _ = engine
    assert compare.months("s12500") == ["2008-08", "2008-09"]
    assert compare.months("n12500") == ["2008-12", "2009-01"]
    assert compare.months("r12500") == ["2009-01"]
    assert len(compare.months("y24250")) == 12


def test_breakpoint(engine):
    run, _, _ = engine
    m = np.datetime64("2008-02")
    rate = 0.375 * 4 / 21600
    assert run.clock(m, 12, rate, 0.375)["sub"] == 4
    assert run.clock(m, 12, rate, 0.375 - 1e-10)["sub"] == 5
    assert (
        run.clock(m, 24, rate, 0.375)["steps"] == run.clock(m, 12, rate, 0.375)["steps"]
    )


def test_interaction(engine):
    _, compare, _ = engine
    r = np.array([1.0, -2.0])
    c = r + 1
    a = r - 1
    np.testing.assert_array_equal(compare.interaction(r, c, a, r), [0, 0])
    np.testing.assert_array_equal(
        compare.interaction(r, c, a, r + [0.25, 0]), [0.25, 0]
    )


def test_per_scope(engine, monkeypatch):
    _, compare, _ = engine
    limits = dict(rms_K=0.005, p99_K=0.01, maximum_K=0.05)
    monkeypatch.setattr(compare, "controls", lambda: {"history": {"criteria": limits}})
    assert not compare.limits(limits)
    assert compare.limits(dict(limits, p99_K=0.01131908)) == ["p99_K"]


def test_corrupt_schedule(engine, tmp_path):
    run, _, _ = engine
    (tmp_path / "advection.json").write_text(
        '[{"substeps":2,"max_absolute_face_CFL":0.45}]'
    )
    with pytest.raises(ValueError, match="Schedule mismatch"):
        run.check_schedule(tmp_path, dict(half=1, sub=3, cfl=0.3))
