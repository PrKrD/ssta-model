"""Finite-frequency and manufactured identifiability checks."""

import json
import os
from pathlib import Path

import numpy as np
import pytest

from ssta_model.analysis import feedback_identification as fb
from ssta_model.analysis import low_frequency as lf
from ssta_model.analysis.ecco_statistics import gate


@pytest.mark.parametrize("n,count", [(60, 0), (84, 0), (132, 1), (180, 2), (479, 5)])
def test_clock(n, count):
    f, b = lf.bins(n)
    gate(f, 12 * np.arange(len(f)) / n, 6)
    assert b["slow"].sum() == count
    np.testing.assert_array_equal(sum(b[k] for k in ["slow", "inter", "fast"]), f > 0)
    np.testing.assert_array_equal(sum(list(b.values())[3:]), (f > 0) & (f <= 1))
    if n == 84:
        assert b["inter"][1] and b["inter"][7]
    if n == 180:
        assert b["fifteen30"][1]
    if count == 0:
        assert np.isnan(lf.ratio(0, 0))
    x, y = np.random.default_rng(n).normal(size=(2, n))
    a, c = lf.transform(np.stack([x, y]))
    gate(abs(a) ** 2 @ np.ones(len(f)), x @ x / n, 1)
    gate(np.vdot(a, c).real, x @ y / n, 1)
    gate(lf.transform(np.ones(n))[0], 1, 1)
    if n % 2 == 0:
        gate(abs(lf.transform((-1.0) ** np.arange(n))[-1]), 1, 1)


def test_phases():
    t = np.arange(479)
    x = t % 12 + 0.12 * t + np.sin(t)
    design = np.column_stack([np.eye(12)[t % 12], t])
    y = lf.residual(x, "joint")
    gate(y, x - design @ np.linalg.lstsq(design, x, rcond=None)[0], 100)
    assert np.linalg.norm(y - lf.residual(x, "sequential")) > 0.01
    gate(
        lf.residual(x, "calendar"),
        lf.residual(lf.residual(x, "calendar"), "calendar"),
        1,
    )
    assert len(t[t % 12 == 11]) == 39
    for fit in ("joint", "linear"):
        gate(lf.residual(t, fit), 0, 479)
    assert abs(lf.transform(lf.residual(t, "mean"))[1]) > 1


@pytest.mark.parametrize("method", ["box", "hann", "dpss"])
def test_scales(method):
    x = np.random.default_rng(12).normal(size=(3, 180))
    w = np.array([0.1, 0.2, 0.7])
    p = lf.spectrum(x, w, method)
    gate(p[0], p[1] + p[2], 1)
    if method == "box":
        gate(p[1], abs(lf.transform(w @ x)) ** 2, 1)
        gate(p[0].sum(), w @ (x * x).mean(1), 1)
    assert p[0].sum() > p[1].sum()


def test_leakage_and_shape():
    t = np.arange(180)

    def sine(k):
        return np.sin(2 * np.pi * k * t / len(t))

    x, y = sine(1), sine(2)
    a, b = abs(lf.transform(x)) ** 2, abs(lf.transform(y)) ** 2
    gate(a[1], 0.5, 1)
    gate(b[2], 0.5, 1)
    gate(a[1:3].sum(), b[1:3].sum(), 1)
    z = abs(lf.transform(lf.residual(sine(0.75), "mean"))) ** 2
    assert z.argmax() == 1 and z[2:].sum() > 0.01
    assert lf.acf(x, 1) > lf.acf(sine(5), 1)
    assert 0.01 * lf.population(0.95)["slow"] < lf.population(0.5)["slow"]
    assert 0.8 * 0.35 + 0.2 * 0.99 == pytest.approx(0.478)
    assert (
        0.8 * lf.population(0.35)["slow"] + 0.2 * lf.population(0.99)["slow"]
        > 2 * lf.population(0.478)["slow"]
    )


def test_sampling():
    rng = np.random.default_rng(90)
    for phi in [0, 0.85]:
        x = lf.ar(rng, (800, 480), phi)
        v = abs(lf.transform(x)) ** 2
        gate(sum(lf.population(phi)[k] for k in ["slow", "inter", "fast"]), 1, 1)
        if not phi:
            gate(lf.population(phi)["fast"], 5 / 6, 1)
        # Discrete finite-window expectation via Toeplitz diagonal sums.
        lag = np.arange(480)
        exact = 2 * np.fft.rfft((480 - lag) * phi**lag).real / 480**2 - 1 / 480
        exact[1:-1] *= 2
        for key in ["fast", "slow", "inter"]:
            use = lf.bins(480)[1][key]
            a = v[:, use].sum(1)
            assert abs(a.mean() - exact[use].sum()) < 5 * a.std() / np.sqrt(len(a))
        if phi:
            z = abs(lf.transform(lf.residual(x, "linear"))) ** 2
            assert np.mean(z[:, 1]) < np.mean(v[:, 1])
    gate(
        lf.ar(np.random.default_rng(8), (3, 60), 0.3),
        lf.ar(np.random.default_rng(8), (3, 60), 0.3),
        1,
    )


def test_members():
    x = np.arange(60.0)
    a = np.stack([x, x[::-1]])
    gate(lf.acf(a, 12), np.ones(2), 1)
    assert lf.transform(a).shape == (2, 31)
    assert np.isnan(lf.acf(x * 0, 1))
    assert lf.persistence(a, np.array([0.3, 0.7]))["pairs36"] == 24
    lf.dates(np.arange("2004-01", "2019-01", dtype="datetime64[M]"))
    with pytest.raises(ValueError):
        lf.dates(["2004-01", "2004-03"])


@pytest.mark.parametrize("h", [50, 100, 150, 300])
def test_transfer(h):
    tau = fb.CP * h / (fb.GAMMA * 86400 * 365.25)
    gate(fb.transfer(h, 0) * fb.GAMMA, np.ones(3), 1)
    gate(abs(fb.transfer(h, 1 / (2 * np.pi * tau))[0] * fb.GAMMA) ** 2, 0.5, 1)
    assert abs(fb.transfer(h, 1 / tau)[0] * fb.GAMMA) ** 2 < 0.03
    assert abs(fb.transfer(h, 6)[2]) < abs(fb.transfer(h, 6)[1])


@pytest.mark.skipif(not os.getenv("SSTA_A12_HISTORY"), reason="retained history")
def test_alignment():
    import xarray as xr

    from ssta_model.analysis import long_reference as l
    from ssta_model.analysis import reference_cases as c

    labels = l.observed_windows()["Argo_full2004_2018"]
    for k in ["L0", "L_control"]:
        with xr.open_dataset(Path(c.OUT) / "analysis" / (k + "_common.nc")) as d:
            months = d.endpoint_time.values.astype("datetime64[M]")
            lf.dates(months)
            assert len(months) == 480
            np.testing.assert_array_equal(months[l.chosen_indices(labels)] - 1, labels)
    x = json.loads(Path("runs/a12/baseline.json").read_text())
    assert len(x["180_GlobalL0"]["longer_than7yr"]["bins"]) == 2
