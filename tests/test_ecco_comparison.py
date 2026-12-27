import numpy as np
import pytest
import xarray as xr

from ssta_model.analysis.ecco_comparison import (
    ALL,
    combined,
    origin,
    prime,
    process,
    rate,
)
from ssta_model.analysis.ecco_match import DT, OUT, digest, norm, read, span
from ssta_model.analysis.ecco_statistics import anomalies


def test_clipped_area_and_fixed_map():
    np.testing.assert_allclose(span(48, 49), span(48, 48.5) + span(48.5, 49))
    assert span(49, 48) == 0
    with pytest.raises(ValueError):
        norm(np.zeros((1, 2)))
    w = norm(np.array([[1.0, 2.0, 0.0], [0.0, 3.0, 1.0]]))
    rng = np.random.default_rng(7)
    inc = rng.normal(size=(60, 3, 8))
    x = np.vstack([np.zeros(3), np.cumsum(inc.sum(-1), axis=0)])
    y, j, *_ = anomalies(x @ w.T, np.einsum("mn,tnp->tmp", w, inc), DT, ALL)
    np.testing.assert_allclose(np.diff(y, axis=0), j.sum(-1), atol=1e-12)


def test_partitions_and_work():
    rng = np.random.default_rng(42)
    for e, n in [(True, 10), (False, 8)]:
        v = rng.normal(size=(60, 2, n))
        v[:, :, 1] = -v[:, :, 0]
        groups = combined(v, e)
        np.testing.assert_allclose(
            groups["surface"] + groups["ocean"], v[:, :, : 7 if e else 6].sum(-1)
        )
        x = np.vstack([np.zeros(2), np.cumsum(v.sum(-1), axis=0)])
        r = process(x, v, v[:, :, :9] if e else v, ALL, np.array([0.5, 0.5]), e)
        np.testing.assert_allclose(
            r["signed"], r["start_product"] + r["self_term"] + r["cross"], atol=1e-12
        )
        assert r["matrix"][0, 0] == -r["matrix"][1, 0]
        np.testing.assert_allclose(r["row_sums"].sum(), r["delta_variance"])
        np.testing.assert_allclose(
            r["positive"] + r["negative"], r["signed"], atol=1e-12
        )
        np.testing.assert_allclose(r["signed"] / r["exposure"], r["rate"])


def test_no_cross_gap_or_zero_denominator():
    idx = ALL[ALL // 12 != 2]
    assert 23 not in origin(idx, 1, 2)
    assert np.isnan(rate(1.0, 0.0))
    x = np.arange(60.0)[:, None]
    np.testing.assert_allclose(prime(x, idx)[idx].reshape(4, 12).mean(0), 0)


def test_final_evidence():
    p = OUT / "final"
    if not (p / "receipt.json").exists():
        pytest.skip("Local research outputs not installed")
    for name, h in read(p / "receipt.json")["files"].items():
        assert digest(p / name) == h
    m = xr.load_dataset(p / "matched.nc")
    assert m.sizes["cell"] == 120 and m.sizes["whole"] == 90
    np.testing.assert_allclose(m.node_area.sum(), m.area.sum())
    for k in ["ecco_map", "model_map", "ecco_area", "model_area"]:
        np.testing.assert_allclose(m[k].values.sum(-1), 1)
    z = xr.load_dataset(p / "anomalies.nc")
    for name in ("B0", "ECCO", "control"):
        np.testing.assert_allclose(
            np.diff(z[name + "_prime"], axis=0),
            z[name + "_increment"].values.sum(-1),
            atol=1e-10,
            rtol=0,
        )
    s = read(p / "states.json")["fractional_reference"]
    b = read(p / "process.json")["fractional_reference"]
    for scale in ["local", "regional"]:
        for name in ["B0", "ECCO"]:
            x = z[name + "_prime"].values
            j = z[name + "_increment"].values
            a = m.area.values / m.area.values.sum()
            if scale == "regional":
                x = (x @ a)[:, None]
                j = np.einsum("tcp,c->tp", j, a)[:, None]
                a = np.ones(1)
            np.testing.assert_allclose(
                a @ x[1:].var(0), s[scale]["states"][name]["variance"]
            )
            np.testing.assert_allclose(
                a
                @ (
                    ((x[1:] + x[:-1]) / 2)
                    * j[:, :, : 5 if name == "ECCO" else 4].sum(-1)
                ).mean(0),
                b[name][scale]["signed"][-1],
            )
    ranges = read(p / "blocks.json")
    for width in ("1", "2"):
        assert ranges[width]["local"]["B_mean-Argo"]["bounds"][1] < 0
        assert np.prod(ranges[width]["regional"]["B_mean-Argo"]["bounds"]) < 0
