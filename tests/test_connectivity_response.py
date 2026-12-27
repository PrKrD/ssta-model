"""Small controlled checks of A02c analysis; no integration or historical writes."""

import os

import numpy as np
import pytest
import xarray as xr

from ssta_model.analysis import connectivity_response as cr


def test_separated_weightings_and_strict_threshold():
    d = np.array([[0.0, 2.0], [0.0, -2.0]])
    a = np.array([3.0, 1.0])
    v = a[::-1]
    result = cr.distribution(d, a, v)
    assert result["area_rms"] == 1 and result["volume_rms"] == pytest.approx(np.sqrt(3))
    assert result["signed_area"] == 0 and result["mae_area"] == 0.5
    assert result["p50_90_95_99_999"][0] == 0
    dist = np.array([0.0, np.inf])
    exceed = cr.extent(abs(d[0]), a, np.array([0.0, 5.0]), dist, dist, [1.0, 2.0])
    assert exceed["1.0"]["unreachable"] == 1 and exceed["2.0"]["count"] == 0


def test_graph_does_not_cross_coastal_wall():
    m = dict(
        latitude=np.zeros(4),
        longitude=np.arange(4),
        all=np.ones(4, bool),
        donors=np.array([True, False, False, False]),
        receivers=np.zeros(4, bool),
        neighbour=np.array([[-1, 0, 1, 2], [1, 2, 3, -1], [-1] * 4, [-1] * 4]),
        wet=np.array([[0, 1, 0, 1], [1, 0, 1, 0], [0] * 4, [0] * 4]),
    )
    geo, wet, hops = cr.distances(m)
    assert geo[2] > 0 and np.isinf(wet[2])
    np.testing.assert_array_equal(hops, [0, 1, np.inf, np.inf])


def test_fixed_area_decomposition_and_calendar():
    t = np.arange(60.0)
    x = np.stack([t, -t], axis=1)
    w = np.array([1.0, 3.0])
    s = cr.moments(x, x, w)
    assert s["coherence"] == pytest.approx(0.25)
    assert s["departure"] == pytest.approx(0.75 * t.var())
    assert s["local"]["crmse"] == 0
    centered = cr.q.prime(x, cr.q.ALL)
    np.testing.assert_allclose(centered.reshape(5, 12, 2).mean(0), 0)
    z = cr.comparison(x, x, 2 * x, w, w)
    assert z["gap_fraction"] == 0


@pytest.mark.parametrize("dense", [True, False])
def test_trapezoid_uses_prior_and_real_elapsed_time(tmp_path, dense):
    times = [0.0, 1.0, 4.0] if dense else [4.0]
    values = [1.0, 3.0, 5.0] if dense else [5.0]
    xr.Dataset(
        {
            "temperature_anomaly": (
                ("time", "lat", "lon"),
                np.array(values)[:, None, None],
            )
        },
        coords={"elapsed_seconds": ("time", times)},
    ).to_netcdf(tmp_path / "states.nc")
    x, mean = cr.p.sample(tmp_path, np.ones((1, 1)))
    assert x[0, 0, 0] == 1
    assert mean.item() == (3.5 if dense else 3.0)


def test_differing_dense_state_rejected_even_when_endpoint_identical(tmp_path):
    for name, value in [("legacy", 1.0), ("archive", 2.0)]:
        folder = tmp_path / name
        folder.mkdir()
        xr.Dataset(
            {
                "temperature_anomaly": (
                    ("time", "lat", "lon"),
                    np.array([value, 0.0])[:, None, None],
                )
            },
            coords={"time": [0, 1]},
        ).to_netcdf(folder / "states.nc")
    with pytest.raises(AssertionError, match="temperature_anomaly"):
        cr.p.compare(tmp_path / "legacy", tmp_path / "archive", np.ones((1, 1), bool))


@pytest.mark.skipif(
    os.getenv("SSTA_A02C_HISTORY") != "1",
    reason="Requires sealed paired outputs; never advances the model",
)
def test_retained_pair(tmp_path):
    pair = cr.PAIR
    assert (
        cr.p.checksum(pair / "receipt.json")
        == "4b10f1ec107e560b1d6c847fa5a5ff7d21c36fd8790a2e28020b185bf1937507"
    )
    out = tmp_path / "replay"
    cr.analyse(out)
    cr.audit_pair(out)
    with np.load(cr.p.A / "north.npz") as f:
        cr.saved_times(f["all"], out)
    for name in ("spatial", "O02", "Q3", "legacy", "budgets", "saved_times"):
        assert cr.p.read(out / (name + ".json")) == cr.p.read(
            cr.p.OUT / "results" / (name + ".json")
        )
    for name in ("O02", "Q3", "propagation"):
        with (
            np.load(out / (name + ".npz")) as x,
            np.load(cr.p.OUT / "results" / (name + ".npz")) as y,
        ):
            assert x.files == y.files
            for key in x.files:
                np.testing.assert_array_equal(x[key], y[key])
