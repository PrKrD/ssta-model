import numpy as np
import pytest

from ssta_model.analysis.ecco_reconstruction import DATES, gates, neighbours
from ssta_model.analysis.ecco_statistics import (
    anomalies,
    block_counts,
    gate,
    indices,
    metrics,
)


def test_calendar_reference_and_increments():
    dt = np.diff(DATES) / np.timedelta64(1, "s")
    assert len(dt) == 60 and (dt == 29 * 86400).sum() == 2
    state = np.arange(61.0)[:, None] ** 2
    delta = np.diff(state, axis=0)
    inc = np.stack([2 * delta, -delta], -1)
    for equal in (True, False):
        idx = indices(range(1, 5))
        x, j, b, fit = anomalies(state, inc, dt, idx, equal)
        assert b[0, 0] == np.mean(state[13::12])
        assert x[0] == state[0] - b[-1]
        assert not np.allclose(j[12::12, 0, -1], 0)
        np.testing.assert_allclose(j.sum(-1), np.diff(x, axis=0), atol=1e-12)
        np.testing.assert_allclose(
            j[idx].reshape(4, 12, 1, 3).mean(0)[..., :2], 0, atol=1e-12
        )


def test_seam_and_external():
    links = neighbours(np.array([10, 2]), np.array([89, 72]), np.array([17, 0]))
    assert links[3, 0] == 1 and links[0, 1] == 0
    assert (links < 0).sum() == 6


def test_strict_gates():
    for k, lim in [("heat_residual", 0.001), ("volume_residual", 1e-10)]:
        v = {key: np.zeros((3, 1)) for key in ["heat_residual", "volume_residual"]}
        v[k][2, 0] = lim
        with pytest.raises(ValueError):
            gates(v, np.ones(1))
    with pytest.raises(ValueError):
        gate(np.array([1.0]), np.array([1 + 2e-10]), 1.0)


def test_midpoint_nonzero_means_and_cancellation():
    rng = np.random.default_rng(42)
    j = rng.normal(size=(60, 2, 10))
    j[:, :, 1] = -j[:, :, 0]
    j[:, :, 2] += 2
    x = np.concatenate([np.zeros((1, 2)), np.cumsum(j.sum(-1), axis=0)])
    m = metrics(x, j, np.ones(60), np.arange(60), np.array([0.5, 0.5]))
    np.testing.assert_allclose(
        m["signed"], m["start_product"] + m["self_term"] + m["cross_term"]
    )
    assert not np.allclose(m["start_product"], m["start_cov"])
    assert m["covariance"][0, 0] == -m["covariance"][1, 0]
    assert m["lag12_pairs"] == 48
    assert sum(block_counts(1).values()) == 3125
    assert sum(block_counts(2).values()) == 125


def test_retained_native_regression():
    """Local only: no payload access, no implicit generation on CI."""
    import json

    import xarray as xr

    from ssta_model.analysis.ecco_reconstruction import CUTS, OUT, digest

    folder = OUT / "final"
    if not (folder / "outputs.json").exists():
        pytest.skip("local Q2b outputs not installed")
    for name, expected in json.loads((folder / "outputs.json").read_text())[
        "files"
    ].items():
        assert digest(folder / name) == expected
    with xr.open_dataset(folder / "native.nc", decode_timedelta=False) as ds:
        np.testing.assert_array_equal(ds.boundary.values, DATES)
        np.testing.assert_array_equal(ds.month.values, DATES[:-1])
        np.testing.assert_array_equal(ds.cut.values, CUTS)
        assert ds.sizes["cell"] == 195
        area = ds.area.values / ds.area.values.sum()
        np.testing.assert_allclose(
            ds.storage.values[0, 0] @ area, -138.7307483835653, atol=1e-9, rtol=0
        )
        np.testing.assert_allclose(
            ds.physical_adjustment.values[0] @ area,
            2.491600773738546,
            atol=1e-9,
            rtol=0,
        )
        for k, lim in [("heat_residual", 0.001), ("volume_residual", 1e-10)]:
            assert np.all(np.sqrt(ds[k].values ** 2 @ area) < lim)
        for k, prefix in [
            ("horizontal_advection", "adv"),
            ("lateral_diffusion", "diff"),
            ("lateral_volume", "volume"),
        ]:
            shared = ds[k] - ds[prefix + "_external"] - ds[prefix + "_step"]
            np.testing.assert_allclose(shared.values @ area, 0, atol=1e-10)
    for cut in CUTS:
        for label in ["primary", "equal", "omit_2008"]:
            with xr.open_dataset(folder / f"{cut}_{label}.nc") as d:
                for key in ["T", "C", "h"]:
                    j = d[key + "_J"].values
                    gate(
                        np.diff(d[key + "_prime"].values, axis=0),
                        j.sum(-1),
                        abs(j).sum(-1),
                    )
                work = d.T_work.values
                gate(
                    np.diff(d.T_prime.values**2, axis=0) / 2,
                    work.sum(-1),
                    abs(work).sum(-1),
                )
