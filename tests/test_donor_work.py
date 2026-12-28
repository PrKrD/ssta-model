"""Manufactured fixed-rate, observation and transfer controls."""

import json
import os
from pathlib import Path

import numpy as np
import pytest
import xarray as xr

from ssta_model.analysis import donor_work as dw
from ssta_model.analysis.prescribed_subsurface import map_incoming
from ssta_model.analysis.subsurface_anomaly import brackets, extract_base
from ssta_model.analysis.transport_sampling import paired


@pytest.mark.parametrize("factor,sign", [(0, -1), (1, 0), (2, 1), (-1, -1)])
def test_work(factor, sign):
    t = np.array([[1.0, -2], [2.0, -3], [3.0, 1.0]])
    k = np.array([0.5, 0.1])
    v = np.array([10.0, 30.0])
    u = v * k
    days = np.array([30.0, 28.0, 31.0])
    for w in [np.array([2.0, 1.0]), v, u]:
        q = dw.exchange(t, factor * t, k, days, w)
        dw.same(q["workB"], (1 - factor) * q["work0"])
        assert np.sign(q["workB"]) == sign
        dw.same(
            q["gain"], np.average((t * t * factor * k) @ (w / w.sum()), weights=days)
        )
        dw.same(q["varB"], q["var0"] + q["var_source"] + 2 * q["cross"])
        assert q["work0"] != q["cov0"]
    dw.same(
        dw.exchange(t, factor * t, k, days, v)["workB"] * v.sum(),
        np.average((t * t * (factor - 1)) @ u, weights=days),
    )
    assert dw.exchange(t, t, np.zeros(2), days, v)["rmsB"] == 0
    with pytest.raises(ValueError):
        dw.exchange(t, t * np.nan, k, days, v)


def test_in_out_and_shift():
    for q in [[4.0, -1.0], [1.0, -4.0], [1.0, -1.0]]:
        flux = np.array(q)
        face = np.array([1.0, 2.0])
        expected = -flux @ face + max(sum(q), 0) * 4 - max(-sum(q), 0) * 3
        dw.same(paired(flux, face, 3, 4), expected)
        dw.same(paired(flux, face + 10, 13, 14), expected)
    assert np.maximum([2, -2], 0).mean() > max(np.mean([2, -2]), 0)


def test_clocks_missing_fast():
    k = np.array([1.0, 0.01, 0.0])
    tau, atm, rel, total = dw.clocks(k, np.full(3, 100.0), 16.072239642825945)
    assert np.isinf(tau[2])
    dw.same(total, atm / (1 + rel))
    status = dw.coverage(k, np.array([0, 0.01, 0]))
    assert list(status) == ["absent", "full", "none"]
    _, rate, covered = map_incoming(
        np.array([0, 0]),
        np.array([0.4, 0.6]),
        np.array([2.0, np.nan]),
        np.array([True, False]),
        np.ones(1),
        np.ones(1, bool),
    )
    dw.same(rate, [[0.8]])
    assert dw.coverage(np.ones(1), covered)[0] == "partial"
    with pytest.raises(ValueError):
        dw.coverage(k, k + 1)


def test_overlap_and_error_covariance():
    z = np.array([[0.0], [10.0], [20.0]])
    v = np.array([[0.0], [0.5], [0.5]])
    w = np.array([[0.4], [0.5], [0.1]])
    x = np.array([[5.0], [4.0], [2.0]])
    dw.same(extract_base(x, brackets(z, np.array([15.0])))[0], (v * x).sum(0))
    q = dw.overlap(w, v)
    dw.same(q["shared"], [2])
    dw.same(q["white_cov"], [0.3])
    sigma = np.eye(3) * 0.5 + np.ones((3, 3)) * 0.5
    dw.same(w.T @ sigma @ v, [[0.65]])
    dw.same((w - v).T @ np.ones((3, 3)) @ (w - v), [[0.0]])


def test_calendar_rates():
    k = np.repeat([0.0, 2.0, 1.0], 12)[:, None]
    c = 10 + np.arange(36)[:, None] / 12
    a, b, p = dw.calendar_product(k, c)
    assert np.max(abs(p)) > 0
    assert not np.allclose(
        a + b + p, k * (c - c.reshape(3, 12, 1).mean(0)[np.arange(36) % 12])
    )
    dw.same((a + b + p).reshape(3, 12, 1).mean(0), 0)


def test_transfer_limits():
    for f in [0, 1, 1e8]:
        dw.same(dw.transfer(2, 0, f, 3, 7), 3 / (2 + 1j * f))
        dw.same(dw.transfer(2, 1, f, 3, 0), 3 / (3 + 1j * f))
        t = dw.transfer(2, 0, f, 3, 0)
        dw.same(dw.transfer(2, 8, f, 3, t), t)
    dw.same(dw.transfer(1, 1e12, 0, 1, 2), 2)
    assert abs(dw.transfer(1, 1, 1e8, 1, 1)) < 1e-7
    assert dw.transfer(1, 1, 0, 1, -1) == 0
    assert abs(dw.transfer(1, 1, 0, 1, 1)) == 1


def test_paired_band_and_gaps():
    x = np.cos(np.arange(180) * np.pi / 2)[:, None]
    w = np.ones(1)
    dw.same(dw.bands(x, x, w)["fast"], 0.5)
    dw.same(dw.bands(x, -x, w)["fast"], -0.5)
    v, c = dw.change(x, x * 1.3, w)
    dw.same(v + 2 * c, 0.69 * x.var())
    assert (v + 2 * c) / (100 * x.var() - x.var()) < 0.01
    i = np.r_[0:3, 5:8]
    n, _, r = dw.lag(x[i], x[i], w, i, 1)
    assert n == 4
    dw.same(r, 0)
    assert dw.lag(x[i], x[i], w, i, 3)[0] == 0


@pytest.mark.skipif(
    not os.getenv("SSTA_A09_HISTORY"), reason="requires retained A09 evidence"
)
def test_retained():
    p = Path("runs/a09")
    z = json.loads((p / "baseline.json").read_bytes())
    for name, value in [
        ("Global", 1.2457824166322748),
        ("H_ge150", 1.7740447503433023),
    ]:
        dw.same(z["variance"]["B1"][name] / z["variance"]["B0"][name], value)
    with xr.open_dataset(
        "runs/scientific_analysis/v04b_prescribed_subsurface/model_grid_subsurface_source.nc"
    ) as src:
        i = np.isfinite(src.applied_incoming)
        dw.same(
            src.observed_incoming.values[i] + src.fallback_incoming.values[i],
            src.applied_incoming.values[i],
        )
        dw.same(src.observed_incoming.values[i].sum(), 807786162.3667392)
    q = z["O"]["deep"]["observed_base"]["upward_transport"]
    dw.same(q["layer_covariance_K2_day"], -5.274074882712111e-05)
