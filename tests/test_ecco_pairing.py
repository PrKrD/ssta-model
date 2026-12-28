"""Controlled boundaries, covariance, calendars and authenticated A10 checks."""

import os
from pathlib import Path

import numpy as np
import pytest
import xarray as xr

from ssta_model.analysis import ecco_pairing as p
from ssta_model.analysis.ecco_match import DT, Q
from ssta_model.analysis.ecco_reconstruction import neighbours
from ssta_model.analysis.ecco_statistics import gate


@pytest.mark.parametrize("dh,delta", [(0, 1), (2, 0), (-1, 2)])
def test_product_and_reference(dh, delta):
    t = np.array([[6.0], [6.0 + delta]])
    h = np.array([[10.0], [10.0 + dh]])
    v = np.array([[[5.0, -5.0, dh, 0.0, 0.0]]])
    q = np.array([[[40.0, -20.0, 6.0 * dh, 1.0, 0.0]]])
    q[..., 4] = np.diff(h * t, axis=0) - q.sum(-1)
    gate(np.diff(h * t, axis=0), p.midpoint(t) * dh + p.midpoint(h) * delta, 1)

    def calc(c):
        return p.temperature_terms(t - c, h, np.ones(1), (q - c * v) * p.RHO_CP, v)

    raw, move, a, assigned = calc(0)
    shifted, other, b, _ = calc(10)
    gate(a, b, 1)
    gate(a.sum(-1), delta, 1)
    gate(raw.sum(-1) + move, shifted.sum(-1) + other, 1)
    assert raw[..., 0] > 0 > shifted[..., 0]
    assert assigned[..., 0] == -assigned[..., 1] and a[..., 0] + a[..., 1] > 0
    assert a[..., 3] == b[..., 3]
    if dh:
        assert not np.allclose(a.sum(-1) + move, delta)
        with pytest.raises(ValueError):
            p.temperature_terms(t, h, np.ones(1), q * p.RHO_CP, v * 2)


def test_volume_only():
    h = np.array([[2.0], [3.0]])
    t = np.full_like(h, 5.0)
    v = np.ones((1, 1, 1))
    _, _, a, _ = p.temperature_terms(t, h, np.ones(1), 5 * p.RHO_CP * v, v)
    gate(a, 0, 1)


def test_steps_and_rotated_faces():
    n = neighbours(np.array([10, 2]), np.array([89, 85]), np.array([4, 0]))
    assert n[3, 0] == 1 and n[0, 1] == 0
    for flux in [7.0, -4.0]:
        f = np.array([0.7, 0.3])
        shared = np.min(f) * np.array([-flux, flux])
        exposed = (f - f.min()) * np.array([-flux, flux])
        assert shared.sum() == 0
        gate(shared + exposed, [-0.7 * flux, 0.3 * flux], 1)


def test_noncommutation():
    t = np.array([1.0, 3.0])
    v = np.array([2.0, -2.0])
    assert (t * v).mean() != t.mean() * v.mean()


def test_calendar_and_exposure():
    state = np.arange(61.0)[:, None]
    inc = np.zeros((60, 1, 8))
    inc[..., 0] = 1
    idx = np.arange(60)
    x, j = p.fit(state, inc, DT, idx, True)
    gate(j[::12, 0, -1], 12, 1)
    gate(j[idx % 12 != 0, 0, -1], 0, 1)
    s = inc.copy()
    s[..., 0] -= idx[:, None]
    s[..., 1] += idx[:, None]
    y, q = p.fit(state - 10, s, DT, idx, True)
    gate(x, y, 1)
    assert abs(q[..., 0] - j[..., 0]).max() > 10
    result = p.metrics(y, q, np.ones(1), DT, idx, detail=True)
    gate(result["bound"], result["feb"], 1)
    gate(result["exposure"], np.mean(p.midpoint(x) ** 2 * DT[:, None] / 86400), 1)
    gate(result["matrix"].sum(), result["increment"], 1)
    assert np.isnan(p.metrics(0 * x, 0 * j, np.ones(1), DT, idx)["ocean_net_rate"])


def test_draws_retain_pairs():
    draws = list(p.samples())
    assert len(draws) == 126
    assert sum(a for _, a, _ in draws) == 3125 and sum(b for _, _, b in draws) == 125
    for idx, _, _ in draws:
        assert (np.diff(idx.reshape(5, 12), axis=1) == 1).all()


@pytest.mark.skipif(
    not os.getenv("SSTA_A10_HISTORY"), reason="requires retained ledgers"
)
def test_native_top_residual_and_history():
    z = np.load(Path("runs/a10/fractional_reference.npz"))
    n = xr.load_dataset(Q / "native.nc", decode_timedelta=False).isel(cut=0)
    v = z["volume0"]
    gate(v[..., 1] + v[..., 5], n.vertical_volume.values, 1)
    gate(v[..., 5], n.volume_top.values, 1)
    assert abs(v[..., 7]).max() > 0
    gate(z["heat10"][..., 7], z["heat0"][..., 7] - 10 * p.RHO_CP * v[..., 7], 1)
    gate(z["paired10"], z["paired0"], 1)
    gate(z["paired0"].sum(-1), np.diff(n.T.values, axis=0), 1)
    gate(
        z["paired0"][..., 1],
        (n.lower_advection.values / p.RHO_CP - p.midpoint(n.T.values) * v[..., 1])
        * DT[:, None]
        / p.midpoint(n.h.values),
        1,
    )
    gate(
        z["paired0"][..., 5:7].sum(-1),
        (
            (n.surface.values + n.adv_top.values) / p.RHO_CP
            - p.midpoint(n.T.values) * v[..., 5]
        )
        * DT[:, None]
        / p.midpoint(n.h.values),
        1,
    )
