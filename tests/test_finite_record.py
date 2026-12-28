"""Finite conditional identities, manufactured counterexamples and retained gates."""

import csv
import json
import os
from pathlib import Path

import numpy as np
import pytest

from ssta_model.analysis import (
    ecco_statistics as es,
)
from ssta_model.analysis import (
    finite_record as f,
)


@pytest.mark.parametrize("years", [5, 10, 15])
def test_projection(years):
    n = years * 12
    c = f.calendar(n)
    es.gate(c @ c, c, 1)
    es.gate(c @ np.tile(np.arange(12), years), 0, 1)
    es.gate(np.trace(c @ c.T) / n, 1 - 1 / years, 1)
    x = np.arange(n, dtype=float)
    y = (c @ x).reshape(years, 12)
    es.gate(y.var(0) * years / (years - 1), y.var(0, ddof=1), y.var(0))
    sigma = 0.85 ** abs(np.subtract.outer(x, x))
    a = c @ np.linalg.cholesky(sigma)
    es.gate((a * a).sum(), np.trace(c @ sigma @ c.T), n)
    assert np.trace(c @ sigma @ c.T) < n - 12
    with pytest.raises(ValueError):
        f.calendar(n, np.arange(11))


@pytest.mark.parametrize(
    "width,count,num,mean", [(1, 3125, 126, 3.3616), (2, 125, 51, 3.56)]
)
def test_exact(width, count, num, mean):
    raw, v, m = f.design(width)
    assert len(raw) == count == m.sum() and len(v) == num
    es.gate(np.average((v > 0).sum(1), weights=m), mean, 1)
    if width == 1:
        assert m[(v == 1).all(1)].item() == 120
    x = np.array([3.0, 1, 2, -1, 7])
    h = np.eye(5) - 0.2
    b = h + np.roll(h, -1, axis=0)
    expected = h / 5 - (5 * h if width == 1 else 2 * b.T @ b + h) / 125
    es.gate(x[raw].var(1).mean(), x @ expected @ x, 1)
    es.gate(np.average(f.quadratic(v / 5), axis=0, weights=m), expected, 1)
    if width == 1:
        es.gate(x[raw].var(1).mean(), 0.8 * x.var(), 1)
    assert not np.isclose(x[raw].var(1).mean(), x.var())
    es.gate((2 * x[raw]).var(1), 4 * x[raw].var(1), 100)


def test_references_and_real_pairs():
    i = es.indices([0, 0, 2, 2, 3])
    x = np.arange(60.0)
    assert not np.allclose(f.calendar(60, i) @ x, f.calendar(60) @ x)
    a, b = f.pair_indices(i, 1, 60, False)
    assert 12 in b and 12 not in i and np.all(b - a == 1)
    assert 12 not in f.pair_indices(i, 1, 60, True)[1]
    assert np.all(
        f.pair_indices(i, 12, 60, True)[1] % 12
        == f.pair_indices(i, 12, 60, True)[0] % 12
    )
    state = np.arange(61.0)[:, None]
    z, j, *_ = es.anomalies(state, np.ones((60, 1, 1)), np.ones(60), np.arange(60))
    es.gate(j[::12, 0, -1], 12, 1)
    es.gate(j.sum(-1), np.diff(z, axis=0), 1)
    assert np.isnan(f.corr(x, x * 0)) and np.isnan(f.ess(x * 0, 6))
    assert f.ess(x, 12) < 10
    es.gate(f.corr(x[:-1], x[1:]), 1, 1)


def test_modes():
    rng = np.random.default_rng(42)
    w = np.arange(1, 21) / 210
    x = rng.normal(size=(60, len(w)))
    u, lam, t = f.basis(x, w, 2)
    es.gate(u @ u.T, np.eye(2), 1)
    alt = -u[::-1]
    es.gate(f.compare(u, alt, w)["matched"], 1, 1)
    v = np.array([[1, 1], [1, -1]]) @ u / np.sqrt(2)
    r = f.compare(u, v, w)
    assert r["matched"] < 0.8
    es.gate(r["canonical"], np.ones(2), 1)
    es.gate(f.compare(u[:1], v[:1], w)["angles"], 45, 45)
    es.gate(f.project(x - x.mean(0), w, u)[0], lam.sum(), t)
    train = f.calendar(60, np.arange(24))
    a = train @ x
    x[24:] += 4
    es.gate((train @ x)[:24], a[:24], 1)
    es.gate(f.basis((train @ x)[:24], w, 2)[1], f.basis(a[:24], w, 2)[1], 1)
    assert f.basis(np.zeros_like(x), w)[0].size == 0
    null = f.compare(u, f.basis(rng.normal(size=x.shape), w, 2)[0][::-1], w)
    assert null["matched"] >= null["ordered"]
    assert np.any(np.diff(x[:24].var(0)) > 0) and np.any(np.diff(x[:24].var(0)) < 0)


@pytest.mark.skipif(not os.getenv("SSTA_A11_HISTORY"), reason="authenticated products")
def test_retained():
    d = Path("runs/a11")
    base = json.loads((d / "baseline.json").read_text())
    for name in ["Q120Argo", "Q120B_mean", "Q120E_mean", "B_GlobalB0", "180_GlobalL0"]:
        tag = "Q120" if name.startswith("Q") else name.split("Global")[0] + "Global"
        truth = json.loads((Path("runs/a03/primary") / (tag + ".json")).read_text())
        es.gate(
            np.array(base[name]),
            truth["primary"]["1"]["fields"][name[len(tag) :]]["variance"],
            1,
        )
    with (d / "ranges.csv").open() as stream:
        r = {
            x["fit"]: float(x["lo"])
            for x in csv.DictReader(stream)
            if x["width"] == "1"
            and x["domain"] == "Q120"
            and x["metric"] == "local_margin_ocean_net"
        }
    assert r["fixed"] > 0 > r["refit"]
    with (d / "coverage.csv").open() as stream:
        for x in csv.DictReader(stream):
            if x["target"] == "variance":
                assert abs(float(x["estimate"]) - float(x["trace"])) < 5 * float(
                    x["estimate_se"]
                )
