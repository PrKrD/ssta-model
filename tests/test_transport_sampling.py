"""Independent manufactured identities and optional retained G/G2 evidence."""

import csv
import json
import os
from pathlib import Path

import numpy as np
import pytest
import xarray as xr

from ssta_model.analysis import transport_sampling as s


def test_local_means_and_projection():
    t = np.array([[1.0, 2], [2, 4], [4, 7]])
    w = np.array([1.0, 4])
    d = np.array([1.0, 2, 3])
    q = s.moments(3 * t + [0, 30], t, d, w)
    assert q["b"] == pytest.approx(3)
    assert q["corr"] == pytest.approx(1)
    assert q["pooled_b"] != pytest.approx(3)
    v = np.average(
        np.average((t - np.average(t, axis=0, weights=d)) ** 2, axis=0, weights=d),
        weights=w,
    )
    assert q["varT"] == pytest.approx(v)
    assert q["minimum"] == pytest.approx(2 * np.sqrt(v))
    assert np.isnan(s.moments(t, t * 0, d, w)["b"])


@pytest.mark.parametrize(
    "factor,noisy,expected",
    [(0, 0, 1), (-0.98, 0, 0.02), (0, 1, 0.5), (2, 1, 1.5), (-2, 1, -0.5)],
)
def test_shared_and_compensating(factor, noisy, expected):
    p = np.arange(128)[:, None] * np.pi / 64
    t = np.cos(p)
    e = np.sin(p) if noisy else t
    q = s.moments(t + factor * e, t + noisy * e, np.ones(len(p)), np.ones(1))
    assert q["b"] == pytest.approx(expected)
    assert q["minimum"] <= q["centred"] + 1e-12


def test_complete_connected_boxes_selection_and_volume():
    labels = np.array([0] * 4 + [1] * 4 + [2, 2, 3, 3])
    valid = np.ones(12, bool)
    valid[6] = False
    for w in [np.ones(12), np.arange(1.0, 13)]:
        ids, op, total = s.boxes(labels, valid, 2, w)
        np.testing.assert_array_equal(ids, np.arange(4))
        np.testing.assert_allclose(total, [w[:4].sum()])
        np.testing.assert_allclose(op @ np.ones(12), 1)
        x = np.tile([1, -1, 1, -1, 30, 30, 30, 30, 0, 0, 0, 0], (3, 1))
        assert np.mean(x[:, valid]) > np.mean(x[:, ids])
        np.testing.assert_allclose((op @ x.T).T @ total, x[:, ids] @ w[ids])


def test_nested_same_children():
    w = np.arange(1.0, 17)
    x = np.arange(16.0) ** 2
    _, a, v = s.boxes(np.repeat(np.arange(4), 4), w > 0, 2, w)
    _, b, _ = s.boxes(np.zeros(16, int), w > 0, 4, w)
    np.testing.assert_allclose(np.average(a @ x, weights=v), b @ x)


def test_physical_distance():
    assert s.crossing(0.1, 0, 0, 1, 30) == pytest.approx(259.2 / (6371 * np.pi / 180))
    assert s.crossing(0.1, 0, 60, 2, 30) == pytest.approx(s.crossing(0, 0.1, 0, 1, 30))


def test_wave_sampling():
    q = s.wave(0.1, 345.6, 30)
    assert q["trap"] == pytest.approx(-4 / (3 * np.pi), rel=1e-9)
    assert q["exact"] == pytest.approx(1)
    assert s.wave(0.1, 345.6, 30, 30, 30)["trap"] == pytest.approx(q["trap"])
    assert s.wave(0.1, 345.6, 30, 29, 31)["trap"] != pytest.approx(q["trap"])
    assert s.wave(0.1, 345.6, 30, 29, 31)["integral_error"] < 1e-12
    assert s.wave(0.1, 1e7, 1)["trap"] == pytest.approx(1, abs=1e-9)
    assert s.wave(0, 320, 30)["status"] == "stationary"
    assert np.isnan(s.wave(0.1, 518.4, 30)["trap"])
    assert s.wave(0.1, 259.2, 30)["status"] == "increment zero"
    assert s.wave(0.1, 259.2, 30, 30, 30)["status"] == "kernel zero"
    with pytest.raises(ValueError):
        s.wave(0.1, 320, 0)


def test_increments_calendar_and_gaps():
    d = np.array([29.5, 30.0, 31.0])
    t = np.array([[1.0], [2.0], [5.0], [4.0]])
    q, dt = s.integrate(np.diff(t, axis=0) / d[:, None], d, 2)
    np.testing.assert_allclose(q * dt[:, None], t[2:] - t[:-2])
    i, j = s.pairs(np.r_[0:5, 6:11], 1)
    np.testing.assert_array_equal(i, [2, 7])
    np.testing.assert_array_equal(j, [3, 8])
    with pytest.raises(ValueError):
        s.integrate(t, np.array([1.0, np.nan]), 2)


def test_spectral_sign_and_normalization():
    p = 2 * np.pi * np.arange(175)[:, None] / 35
    x = np.cos(p)
    z = s.spectrum(x, np.cos(p + 0.5), np.ones(1))
    np.testing.assert_allclose(z[0, [1, 2, 5, 6]], [0.5, 0.5, 0.5, 1], atol=1e-12)
    assert z[:, 1].sum() == pytest.approx(x.var())
    with pytest.raises(ValueError):
        s.spectrum(x[:35], x[:35], np.ones(1))


@pytest.mark.parametrize("flux", [[2.0, -1.0], [1.0, -2.0]])
def test_shift_all_faces_and_donor(flux):
    q = np.array(flux)
    assert s.paired(q, np.full(2, 7.0), 7, 7) == 0
    x = np.array([1.0, 5.0])
    assert s.paired(q, x, 3, 8) == s.paired(q, x + 273.15, 276.15, 281.15)


@pytest.mark.skipif(
    not os.getenv("SSTA_A08_HISTORY"), reason="requires retained diagnostic products"
)
def test_g_g2():
    d = Path("runs/a08")
    g2, g = sorted(Path("runs/scientific_analysis").glob("v04g*"))
    with (
        xr.open_dataset(g / "residual_products.nc") as z,
        xr.open_dataset(g2 / "observed_omission_fields.nc") as o,
    ):
        i = z.primary_support.values.astype(bool)
        assert i.sum() == 18513
        t = z.term_advection.values[:, i] + z.term_exchange.values[:, i]
        c = sum(
            z["term_" + k].values[:, i]
            for k in ["gamma", "diffusion", "raw_turbulent", "raw_ekman"]
        )
        y = z.observed_tendency.values[:, i] - c
        np.testing.assert_allclose(y - t, z.B.values[:, i], atol=1e-13)
        np.testing.assert_allclose(y, o.without_paired.values[:, i], atol=1e-13)
        w = np.load("runs/a03/primary/B_Global_0.npz")["area"][i]
        q = s.moments(y, t, z.interval_days.values, w)
        assert q["b"] == pytest.approx(-0.030765166065772148, abs=1e-10)
        assert q["rms"] == pytest.approx(0.02893269616369819, abs=1e-12)
    ref = json.loads((g2 / "perfect_model_statistics.json").read_bytes())
    with (d / "controls_metrics.csv").open() as f:
        rows = list(csv.DictReader(f))
    for k in ["B0", "D0"]:
        r = next(
            r
            for r in rows
            if r["case"] == k + "_primary"
            and r["kind"] == "native"
            and r["period"] == "all"
            and r["span"] == "1"
        )
        assert float(r["rms"]) == pytest.approx(
            ref[k]["primary_artificial_budget_residual"]["Global"]["RMS"], abs=1e-12
        )
