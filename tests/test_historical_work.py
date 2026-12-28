"""Non-evolving checks on signs, partial support and analytical limits."""

import numpy as np
import pytest

from ssta_model.analysis import attenuation as a
from ssta_model.analysis import historical_work as w
from ssta_model.analysis.exposure_native import components
from ssta_model.analysis.exposure_structure import increments
from ssta_model.analysis.historical_exposure import classify


def test_open_and_paired():
    t = np.array([0.5, 1.0, -0.25])
    g = a.MaskedMUSCL.legacy(
        np.ones((1, 5)),
        np.array([[False, True, True, True, False]]),
        np.array([[2.0, 3.0, 1.0, 2.0, 0.0]]),
        np.zeros((1, 5)),
    )
    b = (np.array([1.5, 0.0]),)
    work, edges, div = w.transport(g, t, g.reconstructed_faces(t, b), g.rhs(t, b)[0])
    ref = a.bounded()
    assert work.sum() == ref["internal"]
    assert sum(z.sum() for z in edges.values()) == ref["boundary"]
    assert -abs(div).sum() / 2 == ref["vertical"]
    with pytest.raises(ValueError):
        w.transport(g, t, g.reconstructed_faces(t, b), np.ones_like(t))


def test_limiter_categories():
    x = np.array([0.0, 1.0, 1.0, 0.1, 1.0, 1.0])
    y = np.array([0.0, -1.0, 1.0, 1.0, 0.0, 0.2])
    flags = classify(x, y, np.arange(6) < 5, a.TransportGrid.monotonized_central(x, y))
    assert flags["limited"].tolist() == [False, False, False, True, True, False]
    for k, i in [("constant", 0), ("extremum", 1), ("flat_edge", 4), ("fallback", 5)]:
        assert np.flatnonzero(flags[k]).tolist() == [i]


def test_wet_partial_paths_and_rotation():
    edges = np.array([[0, 1], [1, 2], [3, 4]])
    x = np.arange(5.0)
    rows = increments(
        {"T": np.stack([-x, x])},
        np.zeros(5),
        x,
        np.array([1.0, 0.2, 1.0, 1.0, 1.0]),
        edges,
    )
    assert [r["pairs"] for r in rows] == [3, 1]
    assert rows[-1]["increment2"] == 4
    np.testing.assert_allclose(
        components(np.array([3.0]), np.array([4.0]), np.array([3.0]), np.array([4.0])),
        [[5], [0]],
    )
    with pytest.raises(ValueError):
        components(x, x, x, x)


def test_midpoint_work():
    s = a.diffusion((1, 16), 40000, 1, 1000)
    s.additional_mass_rate = np.zeros(16)
    x = np.cos(np.arange(16) * np.pi / 4)[None, :]
    zero = np.zeros_like(x)
    y, _ = s.step(x, zero, w.HALF)
    z, faces, _, _ = w.implicit(s, x, y, zero, zero, w.HALF)
    assert faces.sum() == pytest.approx(z["diffusion"].sum())
    assert w.energy(s, y) - w.energy(s, x) == pytest.approx(
        w.HALF * sum(v.sum() for v in z.values())
    )
    assert np.all(faces <= 0)
