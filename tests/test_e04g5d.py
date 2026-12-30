"""Controlled checks of decade alignment, contrasts and temporal statistics."""

import importlib
from pathlib import Path

import numpy as np
import pytest
import xarray as xr


@pytest.fixture
def study(monkeypatch):
    monkeypatch.syspath_prepend(
        str(Path(__file__).resolve().parents[1] / "experiments")
    )
    return importlib.import_module("e04g5d_compare")


def test_calendar(study):
    m = study.MONTHS
    assert len(m) == 121 and str(m[1]) == "2008-02"
    assert str(m[60]) == "2013-01" and str(m[120]) == "2018-01"
    assert (m[-1] + 1).astype("datetime64[D]") - m[1].astype(
        "datetime64[D]"
    ) == np.timedelta64(3653, "D")
    for tag, start in [("u", "2017-08"), ("v", "2017-12")]:
        assert str(m[study.WINDOWS[tag][0]]) == start


def test_seasonal_removal(study):
    cycle = np.arange(12.0)
    result = study.series(np.tile(cycle, 10))
    assert result["anomaly_sd"] == 0 and result["lag"] == [None] * 12
    assert result["efold_month"] is None
    assert result["seasonal"] == pytest.approx(cycle.std())


def test_year_amplitude(study):
    x = np.repeat(np.arange(10.0), 12)
    result = study.series(x)
    assert result["annual"] == pytest.approx(x.std())
    assert result["anomaly_sd"] == pytest.approx(x.std())
    assert result["lag"][11] == pytest.approx(1)


def test_weighted_error(study):
    x = np.arange(48.0).reshape(24, 2)
    row = study.comparison(x, x + [3, -1], np.array([1.0, 3.0]))
    assert row["bias"] == 0 and row["rms"] == pytest.approx(np.sqrt(3))
    assert row["peak"] == 3 and row["sd_rms"] == 0


def test_local_variance(study):
    x = np.arange(48.0).reshape(24, 2)
    row = study.comparison(x, 2 * x, np.ones(2))
    assert row["sd_change"] == pytest.approx(x[:, 0].std())
    assert row["variance_change"] == pytest.approx(3 * x[:, 0].var())


@pytest.mark.parametrize(
    "key", ["elapsed_seconds", "time", "temperature_anomaly", "longitude"]
)
def test_daily_subset(study, key):
    a = xr.Dataset(
        {"temperature_anomaly": ("time", [1.0, 2.0, 3.0])},
        coords={
            "time": [0, 12, 24],
            "elapsed_seconds": ("time", [0, 43200, 86400]),
            "latitude": 10.0,
            "longitude": 15.0,
        },
    )
    b = a.isel(time=[0, 2])
    study.shared(a, b)
    b = b.assign({key: b[key] + 1})
    with pytest.raises((AssertionError, ValueError)):
        study.shared(a, b)


def test_jump_wraps_longitude_only(study):
    jump = importlib.import_module("e04g5d_gradients").jump
    x = np.array([[0.0, 1.0, 3.0], [np.nan, 2.0, 4.0], [10.0, 6.0, 5.0]])
    np.testing.assert_array_equal(jump(x), [[3, 2, 3], [np.nan, 4, 2], [5, 4, 5]])
