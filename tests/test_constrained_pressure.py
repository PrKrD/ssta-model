"""Constrained A05c decision, analytical and retained evidence tests."""

import csv
import os
from pathlib import Path

import numpy as np
import pytest
from scipy import sparse

from ssta_model.analysis import constrained_pressure as c
from ssta_model.analysis import pressure_ridge as r
from ssta_model.analysis.atmosphere_targets import thermal
from ssta_model.analysis.forcing_representation import calendar_transform
from ssta_model.analysis.pressure_span import FOLD, MONTH, check, scores


@pytest.mark.parametrize(
    "local,temp,contrast,win",
    [
        (0.48, 0.48, 0.8, False),
        (0.49, 0.50, 0.3, True),
        (0.50, 0.49, 0.3, True),
        (0.48999999, 0.50, 0.3, False),
        (0.50, 0.48999999, 0.3, False),
        (0.50, 0.50, 0.1, False),
        (0.49, 0.49, 0.2, False),
        (0.49, 0.49, 0.21, True),
    ],
)
def test_limits(local, temp, contrast, win):
    key = ("M2", 0.1)
    values = {c.ZERO: (0.2, 0.5, 0.5), key: (contrast, local, temp)}
    assert (c.choose(values) == key) == win
    assert (100 * local >= 49 and 100 * temp >= 49) == c.eligible(
        values[key], values[c.ZERO]
    )


def test_nested_and_fallback():
    values = {
        c.ZERO: (0.2, 0.5, 0.5),
        ("M2", 1): (0.4, 0.51, 0.51),
        ("M4", 0.1): (0.4, 0.5, 0.5),
        ("M5", 0.1): (0.4 + 5e-13, 0.5, 0.5),
        ("M3", 0.01): (0.6, 0.4, 0.4),
    }
    assert c.choose(values) == ("M4", 0.1)
    assert c.choose(values, "M2") == ("M2", 1)
    assert c.choose(values, "M3") == c.ZERO
    assert (
        c.choose({c.ZERO: (0.1, 0.5, 0.5), ("M2", 1): (0.1 + 1e-13, 0.5, 0.5)})
        == c.ZERO
    )
    assert c.frontier({k: np.array(v) for k, v in values.items()}) == {
        ("M2", 1),
        ("M3", 0.01),
        ("M5", 0.1),
    }
    with pytest.raises(ValueError):
        c.choose({c.ZERO: (1, np.nan, 1)})


def test_ratio_and_moments():
    check(c.pooled(np.array([1 + 1]), np.array([2 + 8]), 2), 0.8)
    with pytest.raises(ValueError):
        c.pooled(np.ones(1), np.array([1e-12]), 1)
    x = np.arange(20.0).reshape(5, 4)
    w = np.ones(4) / 4
    m = r.summary(r.moments(x, 0.4 * x, w), 5)
    check(m["covariance"], 0.24 * x.var())
    check(m["variance"] + m["error_var"] + 2 * m["covariance"], m["target_var"])


def test_inner_filter_and_isolation():
    rng = np.random.default_rng(16)
    tr, te = r.split(1, 4)
    assert np.all(FOLD[te] == 4) and not np.isin(FOLD[tr], [1, 4]).any()
    p = rng.normal(size=(574, 84))
    x, e = scores(p @ p.T, MONTH, tr, 72)
    y = rng.normal(size=(2, 574, 6))
    h = np.array([30, 80, 150, 180, 90, 120])
    op = sparse.csr_matrix(np.kron(np.eye(3), [[0.35, 0.65]]))
    scales = [r.factors(e, f, 0) for f in r.FAMILIES] + [r.factors(e, "M4", 1)]
    for s in scales[:4]:
        np.testing.assert_array_equal(s, r.factors(e, "M1", 0))
    check(
        scales[-1][0].sum(), np.trace((x[tr] * scales[-1][0]) @ x[tr].T / (len(tr) - 1))
    )
    fields = c.filter_grid(y, h, op, x, tr, te, scales)
    check(fields, r.thermal_fields(y, h, op, x, tr, te, scales), atol=1e-10, rtol=1e-10)
    z = calendar_transform(MONTH, tr) @ y
    a, b = [thermal(q[te], h) for q in z]
    check(fields[0], (op @ (a + b).T).T, atol=1e-10, rtol=1e-10)
    y[:, FOLD == 1] += 100
    check(fields, c.filter_grid(y, h, op, x, tr, te, scales), atol=1e-10, rtol=1e-10)


@pytest.mark.skipif(os.getenv("SSTA_A05C_HISTORY") != "1", reason="retained A05c")
def test_retained():
    def read(stage, name):
        with Path("runs", stage, name + ".csv").open() as f:
            return list(csv.DictReader(f))

    old = read("a05b", "chosen")
    z = read("a05c", "trade")
    for row in old:
        candidates = {
            (q["family"], float(q["strength"])): 1 - float(q["contrast"])
            for q in z
            if q["outer"] == row["outer"]
            and (q["family"] in ("M1", row["method"]) or row["method"] == "Nested")
        }
        assert r.select(candidates) == (row["family"], float(row["strength"]))
        check(1 - min(candidates.values()), float(row["skill"]), atol=1e-12, rtol=0)
    for row in read("a05c", "selected"):
        assert float(row["dl"]) >= -0.01 - 1e-15 and float(row["dt"]) >= -0.01 - 1e-15
        group = [
            q
            for q in z
            if q["outer"] == row["outer"]
            and q["eligible"] == "True"
            and (row["method"] == "Joint" or q["family"] in ("M1", row["method"]))
        ]
        assert (
            float(row["contrast"]) >= max(float(q["contrast"]) for q in group) - 1e-12
        )
