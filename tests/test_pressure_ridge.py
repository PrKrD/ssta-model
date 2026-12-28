"""A05b controlled estimation, split, physical and retained-product checks."""

import csv
import os
from pathlib import Path

import numpy as np
import pytest

from ssta_model.analysis import pressure_ridge as r
from ssta_model.analysis.atmosphere_skill import fit, spectrum
from ssta_model.analysis.atmosphere_targets import thermal
from ssta_model.analysis.forcing_representation import calendar_transform
from ssta_model.analysis.pressure_span import FOLD, MONTH, check, scores

E = np.geomspace(20, 0.1, 72)


def design():
    x = np.random.default_rng(42).normal(size=(150, 72))
    return np.linalg.qr(x - x.mean(0))[0] * np.sqrt(149)


@pytest.mark.parametrize("name", r.FAMILIES)
def test_ridge(name):
    x = design()
    y = np.random.default_rng(13).normal(size=(150, 4))
    b = fit(x, y, np.arange(150))
    w = r.penalties(E)[name]
    assert np.all(np.diff(w) >= 0)
    s = r.factors(E, name, 0.4)[0]
    np.testing.assert_array_equal(r.factors(E, name, 0)[0, :, None] * b, b)
    op = np.linalg.solve(x.T @ x + 149 * 0.4 * np.diag(w), x.T)
    check(op @ y, s[:, None] * b, atol=1e-13)
    check(np.trace(x @ op), s.sum(), atol=1e-12)
    if name == "M4":
        u = x * np.sqrt(E)
        check(
            u @ np.linalg.solve(u.T @ u + 149 * 0.4 * E[23] * np.eye(72), u.T @ y),
            x @ (s[:, None] * b),
            atol=1e-12,
        )
    if name == "M5":
        np.testing.assert_array_equal(s[:24], 1)
    check(r.factors(E, name, 1e18)[0], (w == 0).astype(float), atol=1e-13)
    sign = (-1.0) ** r.K
    check((x * sign) @ ((sign * s)[:, None] * b), x @ (s[:, None] * b), atol=1e-14)


def test_signals():
    x = design()
    tr = np.arange(150)

    def predict(y, f, strength):
        return x @ (r.factors(E, f, strength)[0] * fit(x, y, tr))

    lead = x[:, 3]
    high = x[:, 68]
    check(predict(lead, "M5", 1000), lead, atol=1e-13)
    check(predict(high, "M1", 0), high, atol=1e-13)
    assert np.linalg.norm(predict(high, "M5", 1000) - high) > 10
    noisy = lead + x[:, 24:] @ np.random.default_rng(1).normal(size=48)
    assert np.linalg.norm(predict(noisy, "M5", 1000) - lead) < np.linalg.norm(
        noisy - lead
    )
    check(predict(2 * lead, "M2", 1), lead, atol=1e-13)
    check(predict(noisy, "M2", 10), noisy / 11, atol=1e-13)


def test_isolation():
    tr, te = r.split(1, 3)
    assert not np.isin(FOLD[tr], [1, 3]).any() and np.all(FOLD[te] == 3)
    with pytest.raises(ValueError):
        r.split(2, 2)
    raw = np.random.default_rng(1).normal(size=(574, 80))
    c = calendar_transform(MONTH, tr)
    x, e = scores(raw @ raw.T, MONTH, tr, 72)
    copy = raw.copy()
    copy[FOLD == 1] += 100
    copy[FOLD == 3] -= 30
    z, d = scores(copy @ copy.T, MONTH, tr, 72)
    check(c[tr] @ copy, c[tr] @ raw, atol=1e-12)
    check(x[tr], z[tr], atol=1e-10)
    check(d, e, atol=1e-11)
    check(x.T[0, tr] @ x[tr, 0], len(tr) - 1)
    assert r.select({("M5", 1): 1, ("M3", 0): 1, ("M2", 0): 1 + 1e-13}) == ("M2", 0)
    with pytest.raises(ValueError):
        r.penalties(np.zeros(72))


def test_contrasts_and_bands():
    rng = np.random.default_rng(31)
    y, z = rng.normal(size=(2, 120, 8))
    w = np.arange(1, 9) / 36
    labels = [np.arange(8) // k for k in [1, 2, 4]]
    a = dict(r.metrics(y, z, w, [labels] * 2, "sum"))
    for k in ["target", "error", "power", "cross"]:
        check(a["sum_14"][k], a["sum_12"][k] + a["sum_24"][k], atol=1e-12)
    check((r.fast(y) ** 2).mean(0), spectrum(y)["fast"], atol=1e-12)
    check(((y + z) ** 2).sum(0) @ w, ((y * y + z * z + 2 * y * z).sum(0) @ w))
    assert np.isnan(r.ratio(1, 1e-14))
    depth = np.arange(8) + 70
    q = thermal(y, depth)
    from ssta_model.analysis.atmosphere_targets import GAMMA, SCALE

    decay = np.exp(-365.25 / 12 * GAMMA * SCALE / depth)
    check(
        q,
        decay * np.roll(q, 1, axis=0) + (1 - decay) * y * depth / (GAMMA * SCALE),
        atol=1e-11,
    )


@pytest.mark.skipif(os.getenv("SSTA_A05B_HISTORY") != "1", reason="retained A05b")
def test_original_scores():
    with Path("runs/a05b/scores.csv").open() as f:
        d = {
            (v["method"], v["metric"]): float(v["skill"])
            for v in csv.DictReader(f)
            if v["region"] == "Global" and v["block"] == "all"
        }
    with Path("runs/a05/held_scale.csv").open() as f:
        history = list(csv.DictReader(f))
    for n, local, field in [
        ("M0", 0.3371686453688493, "P24_error"),
        ("M1", 0.38524339739862934, "P72_error"),
    ]:
        check(d[n, "sum"], local, atol=1e-12, rtol=0)
        for prefix, metric in [("ms", "sum_14"), ("fast", "sum_fast14")]:
            target, error = [
                sum(
                    int(z["n"]) * (float(z[prefix + "1"]) - float(z[prefix + "4"]))
                    for z in history
                    if z["region"] == "Global" and z["field"] == key
                )
                for key in ["target", field]
            ]
            check(d[n, metric], 1 - error / target, atol=1e-12, rtol=0)
    for name in r.FAMILIES:
        check(d[name, "E"], d["M1", "E"], atol=1e-13)


def test_inner_quadratic_all_penalties():
    rng = np.random.default_rng(16)
    x = rng.normal(size=(20, 72))
    b = rng.normal(size=(2, 72, 8))
    y = rng.normal(size=(2, 20, 8))
    w = np.arange(1, 9) / 36
    ids = np.arange(8) // 4
    s = np.stack(
        [r.factors(E, f, t)[0] for f in r.FAMILIES for t in (0, 0.001, 1, 1000)]
    )
    errors, den = r.objectives(x, b, y, w, ids, s)
    assert den > 0
    for v, loss in zip(s, errors, strict=True):
        err = y.sum(0) - x @ (b[0] * v[:, None] + b[1])
        q, a = r.aggregate(err, w, ids)
        check(loss, (err**2).sum(0) @ w - (q**2).sum(0) @ a, atol=1e-10, rtol=1e-12)
