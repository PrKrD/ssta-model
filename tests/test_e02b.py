"""Small correctness checks only: no data, compiler or timing targets."""

import numpy as np
import pytest

from experiments.e02b.common import Clock, stats
from experiments.e02b.helpers import polar
from experiments.e02b.inputs import synthetic
from experiments.e02b.summarize import exclusive, payload
from ssta_model.physics.masked_advection import MaskedMUSCL, WetFaces


def test_nested_clock():
    clock = Clock(iter([0, 2, 3, 5, 7, 10]).__next__)
    with clock.scope("other"):
        with clock.scope("cg"):
            with clock.scope("cg"):
                pass
    assert clock.calls["cg"] == 2
    assert clock.seconds == {"other": 5, "cg": 5}
    row = {"exclusive": clock.seconds, "profile": {"wall": 10}}
    assert exclusive(row)["numerics"] == 5
    row["profile"]["wall"] = 15
    with pytest.raises(AssertionError):
        exclusive(row)


def test_distributions_and_payload():
    assert stats([4, 1, 100]) == dict(n=3, low=1, high=100, median=4, mad=3)
    p = payload(3000, 4)
    assert round(p["pair_rich"] / 1e9, 3) == 409.342
    assert p["windows"] == p["pair"]
    assert payload(60, w=60)["windows"] == payload(60)["pair_rich"]


def test_scale_identity():
    d, a, _, cases, _ = synthetic(6, 12, "fast")
    g = MaskedMUSCL(
        d["area"] * d["H"], d["core"], d["east"], d["south"], connectivity=WetFaces(a)
    )
    assert len(g.active) == 40 and len(g.flux) == 44
    assert 21600 * g.absolute_rate.max() == pytest.approx(0.7)
    assert cases["synthetic"][0].dtype == np.float64


def test_cap_reference():
    for dx in (2, 1):
        p = polar(dx)
        assert p["ratio"] == pytest.approx(np.sinc(dx / 360))
        assert p["alternative_per_s"] > p["cap_per_s"] > 0
