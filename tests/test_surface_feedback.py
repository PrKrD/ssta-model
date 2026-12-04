import numpy as np
import pytest

from ssta_model.analysis.expanded_forcing import InterceptFreeDesign, anomalies
from ssta_model.analysis.surface_feedback import exchange_comparisons, relationship


def test_intercept_free_adjustment_identity_with_training_only_climate():
    rng = np.random.default_rng(3)
    months = np.datetime64("1979-01", "M") + np.arange(120)
    x = rng.normal(size=(120, 4))
    q = rng.normal(size=(120, 5))
    s = rng.normal(size=(120, 5))
    train = np.arange(96)
    gamma = 16.072239642825945
    q = anomalies(q, months, train)[0]
    s = anomalies(s, months, train)[0]
    d = InterceptFreeDesign(x, months, train, 4, False)
    np.testing.assert_allclose(
        d.fit(q + gamma * s), d.fit(q) + gamma * d.fit(s), atol=1e-14
    )


def test_exchange_comparisons_keep_identical_observed_target_and_signed_feedback():
    q = np.array([[1.0], [-2.0], [3.0]])
    s = np.array([[0.2], [-0.5], [0.8]])
    p = q * 0.4
    ps = s * 0.6
    gamma = 10.0
    c = exchange_comparisons(q, s, p, ps, gamma)
    for n in ["raw", "exchange_adjusted", "exchange_raw_subtract_feedback"]:
        np.testing.assert_array_equal(c[n][0], q)
    np.testing.assert_allclose(
        c["exchange_adjusted"][1] - q, (p - q) + gamma * (ps - s)
    )
    np.testing.assert_allclose(c["exchange_raw_subtract_feedback"][1], p - gamma * s)


def test_layer_relationship_is_not_a_causal_feedback_and_preserves_residual():
    t = np.arange(12.0)[:, None]
    s = 2 * t + 3
    r = relationship(s, t, 16.0)
    np.testing.assert_allclose(r["slope_SST_on_layer"], 2)
    np.testing.assert_allclose(r["correlation"], 1)
    np.testing.assert_allclose(r["variance_ratio"], 4)
    np.testing.assert_allclose(r["SST_minus_layer_variance_K2"], np.var(t, axis=0))
    np.testing.assert_allclose(r["SST_on_layer_residual_variance_K2"], 0, atol=1e-12)
    np.testing.assert_allclose(r["descriptive_gamma_times_slope_W_m2_K"], 32)
    with pytest.raises(ValueError):
        relationship(np.array([[np.nan]] * 4), np.ones((4, 1)), 16)


def test_native_SST_volume_comparator_uses_H_before_aggregation(tmp_path):
    import xarray as xr

    from ssta_model.surface_feedback_diagnosis import observation_operators

    root = tmp_path
    (root / "configs").mkdir()
    (root / "configs/v03g_surface_feedback.toml").write_text(
        '[inputs]\noverlap="runs/scientific_analysis/o01_argo_fixed_layer_observations/native_overlap_geometry.nc"\n'
    )
    folder = root / "data/processed/cnes_cls22_candidate"
    folder.mkdir(parents=True)
    for h, lat in [("north", [30.25, 30.0]), ("south", [-30.0, -30.25])]:
        xr.Dataset(coords={"latitude": lat, "longitude": [0.0, 0.25]}).to_netcdf(
            folder / f"supplied_{h}_native.nc"
        )
    geo = root / "runs/scientific_analysis/o01_argo_fixed_layer_observations"
    geo.mkdir(parents=True)
    xr.Dataset(
        {
            n: ("contribution", v)
            for n, v in {
                "argo_cell": [0, 0],
                "hemisphere": [0, 0],
                "native_flat_index": [0, 1],
                "overlap_area": [1.0, 3.0],
                "overlap_volume": [10.0, 300.0],
            }.items()
        }
    ).to_netcdf(geo / "native_overlap_geometry.nc")
    sst = xr.Dataset(
        coords={
            "latitude": np.arange(90.0, -90.25, -0.25),
            "longitude": np.arange(0, 360, 0.25),
        }
    )
    operators, totals = observation_operators(root, sst, np.array([0]))
    values = np.zeros(721 * 1440)
    j = int((90 - 30.25) * 4) * 1440
    values[j : j + 2] = [1.0, 3.0]
    np.testing.assert_allclose(operators[0] @ values, [2.5])
    np.testing.assert_allclose(operators[1] @ values, [910 / 310])
    np.testing.assert_allclose(totals[0], [4.0])
    np.testing.assert_allclose(totals[1], [310.0])
