"""Conditional examples, not estimates of mapped error."""

import json
import os
from pathlib import Path

import numpy as np
import pytest

from ssta_model.analysis import observation_uncertainty as u


def test_additive_and_infeasible():
    t = np.tile([1.0, -1.0, 1.0, -1.0], 15)
    noise = np.tile([1.0, 1.0, -1.0, -1.0], 15)
    z = u.required((t + noise).var(), t.var(), np.mean(t * (t + noise)))
    assert z["sd100"] == z["implied_r100"] == 1
    assert z["variance25"] == 0.25 and z["fraction50"] == 0.25
    assert z["lower"] == pytest.approx(np.sqrt(2) - 1)
    assert z["upper"] == pytest.approx(1 + np.sqrt(2))
    assert u.required(4, 1, 2)["implied_r100"] == 2
    assert not u.required(4, 1, 2)["feasible100"]
    assert "sd100" not in u.required(1, 2, 1)
    assert u.required(0, 0, 0)["r"] is None
    with pytest.raises(ValueError):
        u.required(1, 1, 2)


def test_common_error_smoothing_and_selection():
    t = np.tile([-1.0, 1.0], 30)
    a = np.outer(t, [1.0, -1.0, 2.0, -2.0])
    labels = [np.arange(4), np.repeat([0, 1], 2), np.zeros(4, int), np.zeros(4, int)]
    z = u.scales(a + t[:, None], a, np.ones(4), labels)
    np.testing.assert_allclose(z["regional"]["all"], [1, 0, 0], atol=1e-14)
    np.testing.assert_allclose(z["departure"]["all"], [2.5] * 3)
    np.testing.assert_allclose(z["1-4"]["all"], z["1-2"]["all"] + z["2-4"]["all"])
    assert z["2"]["all"][1] == 0
    assert u.smooth(a).var() < a.var()
    assert a[:, :2].var() == 1 < a.var()
    bad = u.required(*u.energies(a, -a, np.ones(4) / 4)["all"])
    assert (
        bad["retained"] == 1
        and bad["r"] == pytest.approx(-1, abs=1e-14)
        and bad["rms"] > 3
    )


def test_covariance_gain_and_band():
    op = u.temporal_response(np.arange(60), True)
    np.testing.assert_allclose(op @ op.T, op, atol=1e-14)
    assert op[0, 12] == pytest.approx(-0.2)
    labels = [np.arange(2)] + [np.zeros(2, int)] * 3
    rows = {(z["metric"], z["band"]): z for z in u.noise_gain(op, labels, [1, 3])}
    assert rows["regional", "all"]["independent"] == pytest.approx(0.8 * 10 / 16)
    assert rows["regional", "all"]["common"] == pytest.approx(0.8)
    assert rows["departure", "all"]["common"] == 0
    np.testing.assert_allclose(op @ np.ones(60), 0, atol=1e-14)
    x = op @ np.cos(2 * np.pi * 7 * np.arange(60) / 60)[:, None]
    x /= x.std()
    assert u.energies(x, x, np.ones(1))["subannual"][0] == pytest.approx(1)
    assert 0 < rows["local", "subannual"]["independent"] < 0.8
    assert u.temporal_response(np.arange(49, 109)).shape == (60, 180)


def test_linear_reconstruction():
    w = np.array([[0.4, 0.7], [0.4, 0.3], [0.2, 0]])
    z = np.array([[2.0, 2.0], [5.0, 5.0], [10.0, 10.0]])
    a, b = u.alternatives(w, z, np.array([0.1, 0.2]))
    np.testing.assert_allclose((b * z).sum(0), (w * z).sum(0))
    np.testing.assert_allclose((a * z).sum(0) - (w * z).sum(0), [0.3, 0.6])
    for v in [a, b]:
        np.testing.assert_allclose((v * 7).sum(0), 7)
        assert v[2, 1] == 0


@pytest.mark.skipif(not os.getenv("SSTA_A06_HISTORY"), reason="needs sealed history")
def test_source_and_replay(monkeypatch, tmp_path):
    monkeypatch.syspath_prepend(str(Path("experiments").resolve()))
    import a06

    frozen = a06.read(a06.D / "declaration.json")
    for f in [a06.t.SOURCE_T, a06.t.SOURCE_S, a06.OBS, a06.RAW]:
        assert a06.checksum(f) == frozen["inputs"][str(f)]
    expected = a06.read(a06.D / "baseline.json")
    monkeypatch.setattr(a06, "D", tmp_path)
    a06.baseline()
    assert json.loads((tmp_path / "baseline.json").read_text()) == expected
