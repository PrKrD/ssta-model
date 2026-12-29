"""Controlled E04g-1 cases, not measurements."""

import numpy as np
import pytest
import xarray as xr

from ssta_model.analysis.fidelity import common_times, field, pool, samples
from ssta_model.analysis.fidelity_history import compatible, diagnostics, ledger
from ssta_model.analysis.pareto import frontier, timing, views


def grid(n=2):
    return dict(
        active=np.ones((1, n), bool),
        H=np.ones((1, n)),
        area=np.ones((1, n)),
        latitude=np.array([40.0]),
        longitude=np.arange(n),
    )


def measure(a, b, **kw):
    return field(np.array([a], float), np.array([b], float), grid(len(a)), "end", **kw)


def test_weighted():
    g = grid()
    g["area"][0, 1] = 3
    g["H"][0, 0] = 3
    x = field(np.zeros((1, 2)), np.array([[0.0, 2.0]], np.float32), g, "end")
    assert x["area"]["bias_K"] == 1.5
    assert x["volume"]["mae_K"] == 1
    assert x["volume"]["rms_K"] == pytest.approx(np.sqrt(2))
    assert x["area"]["abs_error_K"] == [2, 2]
    assert x["heat_J_m2"] == 1025 * 3990 * 1.5


def test_identical_and_bias():
    assert measure([1, 2], [1, 2])["area"]["nrmse"] == 0
    x = measure([-1, 1], [2, 4])["volume"]
    assert x["bias_K"] == x["rms_K"] == 3 and x["percent"] == 300
    assert x["centred_K"] == 0


def test_gain_displacement():
    x = measure([-1, 1], [-2, 2])["area"]
    assert x["correlation"] == 1 and x["variance_ratio"] == 4 and x["percent"] == 100
    assert measure([-1, 1], [1, -1])["area"]["correlation"] == -1


def test_compensation():
    x = measure([0, 0], [1, -1])
    assert x["heat_J"] == 0 and x["absolute_heat_J"] == 2 * 1025 * 3990


def test_sensitive_region():
    a = np.ones((1, 100))
    b = a.copy()
    b[0, -1] += 1
    x = field(a, b, grid(100), "end")
    assert x["volume"]["rms_K"] == 0.1 and x["longitude"] == 99
    assert field(a, b, grid(100), "end", region=b > 1)["volume"]["rms_K"] == 1


def test_contrast():
    assert measure([101], [102])["volume"]["percent"] < 1
    assert measure([1], [2])["volume"]["percent"] == 100


def test_drift():
    rows = [(i, measure([i], [2 * i - 1])) for i in (1, 2, 3)]
    result = pool(rows)
    assert result["volume"]["nrmse"] == pytest.approx(np.sqrt(14 / 36))
    assert result["max_K"] == 2


@pytest.mark.parametrize("a", [0.0, 1e-20])
def test_singular(a):
    x = measure([a, a], [1, 2])["area"]
    assert x["correlation"] is None and x["ill_conditioned"] and x["percent"] is None
    assert x["rms_K"] > 1


@pytest.mark.parametrize("bad", [np.nan, np.inf, -np.inf])
def test_support(bad):
    with pytest.raises(ValueError):
        measure([1, 2], [bad, 2])


def test_mask():
    g = grid()
    g["active"][0, 0] = False
    with pytest.raises(ValueError):
        field(np.array([[np.nan, 1]]), np.ones((1, 2)), g, "end")


def test_schedule():
    ds = xr.Dataset(
        {
            "temperature_anomaly": (
                ("time", "latitude", "longitude"),
                np.ones((2, 1, 2)),
                {"units": "K"},
            )
        },
        coords=dict(
            time=np.array(["2008-02-01", "2008-02-02"], dtype="datetime64[ns]"),
            elapsed_seconds=("time", [0, 86400]),
            latitude=[40.0],
            longitude=[0, 1],
        ),
    )
    a = samples(ds, grid(), "2008-02", [0, 86400])
    assert len(list(common_times(a, a, [86400]))) == 1
    with pytest.raises(ValueError):
        list(common_times(a, a, []))
    for changed in (
        ds.isel(time=[1]),
        ds.isel(longitude=[1, 0]),
        ds.assign_coords(elapsed_seconds=("time", [0, 1])),
    ):
        with pytest.raises(ValueError):
            samples(changed, grid(), "2008-02", [0, 86400])
    ds.temperature_anomaly.attrs["units"] = "C"
    with pytest.raises(ValueError):
        samples(ds, grid(), "2008-02", [0, 86400])


def test_manifest():
    with pytest.raises(ValueError):
        compatible({"gamma": 16}, {"gamma": 16.07})


def test_budget(monkeypatch):
    x = ({"boundary_J": 4}, 8, {})
    y = ({"boundary_J": 2}, 8, {})
    assert ledger([(x, y)])["delta_over_gross"]["boundary_J"] == -0.25
    with pytest.raises(ValueError):
        ledger([(x, ({}, 8, {}))])
    from pathlib import Path

    monkeypatch.setattr(
        "ssta_model.analysis.fidelity_history.read", lambda path: {"passed": False}
    )
    with pytest.raises(ValueError, match="audit"):
        diagnostics(Path("."), 1, 1, grid())


def test_frontier():
    def row(speed, error=0, **kw):
        return dict(
            dict(
                status="exact",
                scope="wall",
                workload="year",
                speedup=speed,
                error=error,
                memory=1,
            ),
            **kw,
        )

    rows = dict(
        a=row(1),
        b=row(1),
        c=row(0.9),
        d=row(2, 1, status="evaluable"),
        e=row(3, status="unstable"),
        f=row(3, status="failed"),
        g=row(4, scope="core"),
        h=row(3, None),
        i=row(4, np.nan),
    )
    assert views(rows, "year", "wall")["joint"]["a"] == "insufficient"
    assert frontier(
        rows, "year", "wall", minimize=["memory", "error"], maximize=["speedup"]
    ) == dict(
        a="frontier",
        b="frontier",
        c="dominated",
        d="frontier",
        e="unstable",
        f="failed",
        g="incomparable",
        h="insufficient",
        i="insufficient",
    )


def test_noise():
    x = timing([11, 9, 10], 10)
    assert x["mad"] == 1 and x["speed_range"][0] < 1 < x["speed_range"][1]
    with pytest.raises(ValueError):
        timing([0], 1)
