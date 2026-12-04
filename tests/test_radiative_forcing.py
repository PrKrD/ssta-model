import numpy as np

from ssta_model.analysis.expanded_forcing import InterceptFreeDesign, anomalies
from ssta_model.analysis.forcing_characterization import apply, block_operator
from ssta_model.forcing.historical import reconstruct_month
from ssta_model.radiative_forcing import BASINS, integration_gate


def gate_metrics():
    rows = {}
    for i in range(5):
        for region in ["Global", *BASINS]:
            for name, mse in [
                ("combined", 0.8),
                ("radiation_omitted", 1.0),
                ("radiation", 0.6),
            ]:
                rows[f"{i} / {name} / tendency / {region} / all"] = {
                    "mean_square_error": mse,
                    "zero_prediction_mean_square": 1.0,
                }
    return rows


def test_gate_compares_identical_target_and_rejects_one_deteriorating_block():
    rows = gate_metrics()
    assert integration_gate(rows, [120, 120, 120, 108, 106], True)["passed"]
    rows["4 / combined / tendency / Global / all"]["mean_square_error"] = 1.01
    gate = integration_gate(rows, [120, 120, 120, 108, 106], True)
    assert not gate["passed"]
    assert gate["checks"]["aggregate_combined_MSE_improves"]


def test_gate_rejects_negative_radiation_skill_and_regional_loss():
    rows = gate_metrics()
    rows["0 / radiation / tendency / Global / all"]["mean_square_error"] = 5.0
    assert not integration_gate(rows, [120, 120, 120, 108, 106], True)["passed"]
    rows = gate_metrics()
    for i in range(5):
        rows[f"{i} / combined / tendency / North Atlantic / all"][
            "mean_square_error"
        ] = 1.1
    assert not integration_gate(rows, [120, 120, 120, 108, 106], True)["passed"]
    assert not integration_gate(gate_metrics(), [120, 120, 120, 108, 106], False)[
        "passed"
    ]


def test_radiation_component_fits_and_aggregation_commute_without_intercept():
    rng = np.random.default_rng(51)
    months = np.datetime64("1979-01", "M") + np.arange(120)
    pc = rng.normal(size=(120, 4))
    train = np.arange(96)
    design = InterceptFreeDesign(pc, months, train, 4, False)
    sw = rng.normal(size=(120, 2, 4)) + 3
    lw = rng.normal(size=(120, 2, 4)) - 2
    active = np.ones((2, 4), bool)
    op = block_operator(
        np.array([[0, 0, 1, 1], [0, 0, 1, 1]]),
        np.arange(1, 9).reshape(2, 4),
        active,
        np.arange(2),
    )
    beta = []
    for x in [sw, lw, sw + lw]:
        target = anomalies(x[:, active], months, train)[0]
        b = design.fit(target)[0]
        coarse = design.fit(anomalies(apply(op, x, active), months, train)[0])[0]
        np.testing.assert_allclose(
            apply(op, b.reshape(4, 2, 4), active), coarse, atol=2e-15
        )
        beta.append(b)
    np.testing.assert_allclose(beta[2], beta[0] + beta[1], atol=2e-15)
    zero = reconstruct_month(np.zeros(4), beta[2].reshape(4, 2, 4))
    np.testing.assert_array_equal(zero, np.zeros((2, 4)))
    changed = sw.copy()
    changed[96:] += 1000
    np.testing.assert_array_equal(
        anomalies(sw, months, train)[1], anomalies(changed, months, train)[1]
    )


def test_signed_component_covariance_keeps_cancellation():
    from ssta_model.radiative_forcing import component_covariance

    x = np.arange(24.0).reshape(6, 4)
    fields = np.stack([x, -0.8 * x, 0.2 * x, x[::-1]])
    area = np.arange(1, 5.0)
    covariance = component_covariance(fields, area)
    assert covariance[0, 1] < 0
    np.testing.assert_allclose(
        covariance.sum(),
        np.average(np.var(fields.sum(0), axis=0), weights=area),
        atol=1e-13,
    )


def test_common_summary_retains_empty_selections_as_empty(tmp_path, monkeypatch):
    import json

    import xarray as xr

    import ssta_model.radiative_forcing as radiation

    out = tmp_path / "summary"
    out.mkdir()
    monkeypatch.setattr(
        radiation.xr,
        "open_dataset",
        lambda *args, **kwargs: xr.Dataset(coords={"cell": [0, 1]}),
    )
    monkeypatch.setattr(
        radiation, "domains", lambda *args: {"Empty": np.zeros((145, 360), bool)}
    )
    common = np.random.default_rng(8).normal(size=(2, 4, 60, 2))
    radiation.common_statistics(
        tmp_path, out, common, np.ones(2), np.ones(2), np.ones(2), np.array([30, 80])
    )
    data = json.loads((out / "common_forcing_diagnostics.json").read_text())
    assert data["target / combined / Empty"] == {"cells": 0}
    assert data["reconstructed / radiation / H_ge150"] == {"cells": 0}
    assert np.isfinite(data["target / radiation / H_lt50"]["mean_local_lag1"])
