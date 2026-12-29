"""Controlled E04g-2 cases. No retained model inputs required."""

from types import SimpleNamespace

import numpy as np
import pytest

from ssta_model import headless
from ssta_model import monthly_diagnostics as md
from ssta_model.analysis import refinement
from ssta_model.core.solver_diagnostics import weighted_percentiles
from ssta_model.monthly_audit import reporting_rows


@pytest.mark.parametrize("reverse", [False, True])
@pytest.mark.parametrize("polar", [False, True])
def test_gradient_exact(reverse, polar):
    rng = np.random.default_rng(42)
    lat = np.arange(9.0) * 5 + (50 if polar else 10)
    if reverse:
        lat = lat[::-1]
    wet = rng.random((9, 12)) > 0.12
    data = dict(
        latitude=lat,
        longitude=np.arange(12) * 30.0,
        active=wet,
        area=rng.uniform(1, 5, wet.shape),
    )
    stencil = md.GradientStencil(data)
    for _ in range(3):
        t = np.where(wet, rng.normal(size=wet.shape), np.nan)
        ref = md.gradient_magnitude(t, data)
        use = np.isfinite(ref)
        assert (
            stencil.rms(t)
            == np.sqrt(np.average(ref[use] ** 2, weights=data["area"][use])) * 1e5
        )


@pytest.mark.parametrize(
    "values,weights",
    [
        ([0, 1, 1, 2, 100], [2, 4, 1, 3, 1]),
        ([2], [1]),
        ([3, 3, 3], [2, 9, 1]),
        ([np.nan, 1, 7, 9], [1, 1, 0, np.inf]),
        ([-1, 1, 1e9], [1e6, 1, 1]),
    ],
)
def test_shared_sort_matches_separate_requests(values, weights):
    v = np.array(values, float)
    w = np.array(weights, float)
    np.testing.assert_array_equal(
        refinement.percentile(v, w, [95, 99]),
        [refinement.percentile(v, w, [p])[0] for p in (95, 99)],
    )


def test_one_sort(monkeypatch):
    sort = np.argsort
    calls = []

    def record(a):
        calls.append(len(a))
        return sort(a)

    monkeypatch.setattr(np, "argsort", record)
    v = np.array([-2.0, 4.0, 8.0])
    stats = refinement.difference_statistics(v, np.ones_like(v), v != 0)
    assert calls == [3] and stats["p99_K"] == 8


def test_distinct_interpolation():
    x = np.array([0.0, 10.0])
    w = np.array([1.0, 3.0])
    assert md.quantiles(x, w, [0.5]) == pytest.approx([10 / 3])
    assert weighted_percentiles(x, w, [50])[0] == 7.5
    assert md.quantiles(x, np.array([0.0, np.nan])) == [None] * 3


@pytest.mark.parametrize("days,control", [(0.25, False), (0.5, False), (0.5, True)])
def test_reporting_clock(days, control):
    stride = int(1 / days)
    stages = stride * (1 if control else 3)
    monitor = [
        dict.fromkeys(
            (
                "high_mode_projection_K",
                "neighbour_contrast_rms_K",
                "neighbour_contrast_maximum_K",
                "gradient_rms_K_100km",
            ),
            1.0 if i % stages == 0 else None,
        )
        for i in range(1, 2 * stages + 1)
    ]
    solves = [
        dict.fromkeys(
            ("physical_p95_W_m2", "physical_p99_W_m2"), 1.0 if i % stride == 0 else None
        )
        for i in range(1, 2 * stride + 1)
    ]
    assert len(reporting_rows(monitor, solves, "daily", days, control)) == 2
    with pytest.raises(ValueError):
        reporting_rows(monitor, solves, "full", days, control)
    solves[-1]["physical_p99_W_m2"] = None
    with pytest.raises(ValueError):
        reporting_rows(monitor, solves, "daily", days, control)


def test_portable_not_reduced(tmp_path):
    with pytest.raises(ValueError, match="cadence"):
        headless._execute(
            tmp_path,
            SimpleNamespace(plan=SimpleNamespace(portable=True)),
            None,
            reporting="daily",
        )
    assert not list(tmp_path.iterdir())


def test_solver_month_reset():
    sink = md.SolverSink(None, "test")
    sink.percentile_stride = 2
    sink.month_step = 1
    assert sink.report_percentiles
    sink.begin_month("2008-03")
    assert not sink.report_percentiles


def test_daily_misses_transient():
    # Identical temperatures as a multiset; same extrema/norm cannot trigger on permutation.
    row = np.array([1.0, 1.0, -1.0, -1.0])
    pulse = row[[0, 2, 1, 3]]
    data = {
        "active": np.ones((4, 4), bool),
        "area": np.ones((4, 4)),
        "latitude": np.arange(4.0),
    }

    def contrast(x):
        return md.roughness(np.tile(x, (4, 1)), {"data": data})[0]

    assert (row.min(), row.max(), row @ row) == (
        pulse.min(),
        pulse.max(),
        pulse @ pulse,
    )
    assert contrast(pulse) == 2 * contrast(row)
    samples = [contrast(pulse), contrast(row)]
    assert max(samples) > max(samples[1::2])


def test_full_default():
    from inspect import signature

    assert "reporting" in signature(headless.qualify).parameters
    assert signature(headless.qualify_annual).parameters["reporting"].default == "full"
    assert signature(headless.qualify).parameters["reporting"].default == "full"
