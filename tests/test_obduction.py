"""Analytical exchange, strict support, implicit sinks and independent processes."""

from threading import Event

import numpy as np
import pytest
from fastapi.testclient import TestClient

from ssta_model.analysis.obduction_validation import isolated_accuracy
from ssta_model.api import create_app
from ssta_model.core.diffusion import DiffusionStepper
from ssta_model.core.preview import advance_month, diffusion_stepper
from ssta_model.data.obduction import RHO_CP, coarse_obduction
from ssta_model.data.preview import cache_identity
from ssta_model.interactive_preview import parameters
from ssta_model.physics.horizontal_diffusion import build_diffusion


def fields():
    shape = (4, 8)
    area = np.full(shape, 1e8)
    h = 50 + np.indices(shape)[1].astype(float)
    active = np.ones(shape, bool)
    data = dict(H=h, area=area, active=active)
    geometry = build_diffusion(
        np.arange(50.0, 48.0, -0.5), np.arange(8) * 45.0, area, h, active, 1.0
    )
    return data, geometry


def test_coarse_exchange_is_volume_weighted_and_missing_is_not_zero():
    h = np.array([[10.0, 100.0, 20.0, 20.0]])
    area = np.array([[1.0, 3.0, 2.0, 2.0]])
    su = np.array([[-2.0, 1.0, 0.0, np.nan]]) * 1e-5
    active = np.ones(h.shape, bool)
    support = np.isfinite(su)
    mapping = np.array([[0, 0, 1, 1]])
    ca = np.array([[4.0, 4.0]])
    ch = np.array([[77.5, 20.0]])
    out = coarse_obduction(su, h, area, active, support, mapping, ca, ch)
    assert out["obduction_lambda"][0, 0] == 2e-5 / 310
    assert out["obduction_gamma"][0, 0] == pytest.approx(RHO_CP * 2e-5 / 4)
    assert (
        np.isnan(out["obduction_lambda"][0, 1]) and out["obduction_unsupported"][0, 1]
    )
    assert (
        not out["obduction_zero"][0, 1]
        and out["obduction_support_fraction"][0, 1] == 0.5
    )
    np.testing.assert_allclose(np.nansum(ca * ch * out["obduction_lambda"]), 2e-5)
    assert out["obduction_lambda"][0, 0] != np.mean([2e-5 / 10, 0])
    su[:] = 1e-5
    zero = coarse_obduction(su, h, area, active, active, mapping, ca, ch)
    assert zero["obduction_zero"].all() and np.all(zero["obduction_lambda"] == 0)


@pytest.mark.parametrize("sign", [-1.0, 1.0])
def test_implicit_exact_backward_euler_sink_and_heat_sign(sign):
    data, g = fields()
    rate = np.full(g.shape, 1 / (4 * 86400))
    initial = np.full(g.shape, 2 * sign)
    stepper = diffusion_stepper(g, data, 0.0, 0.0, rate)
    result, info = stepper.step(initial, np.zeros(g.shape), 7 * 86400)
    np.testing.assert_allclose(result, initial / (1 + 7 / 4), rtol=0, atol=2e-14)
    assert np.max(abs(result)) < np.max(abs(initial))
    assert info["maximum_budget_residual_w_m2"] < 1e-6
    new, budget = advance_month(
        data, stepper, None, initial, np.zeros(g.shape), "1979-02", 0.0
    )
    assert sign * budget["obduction_damping_J"] < 0
    assert budget["atmospheric_forcing_J"] == 0 and budget["air_sea_damping_J"] == 0
    assert (
        abs(budget["heat_content_change_J"] - budget["obduction_damping_J"])
        / abs(budget["obduction_damping_J"])
        < 1e-12
    )
    assert np.sum(data["area"] * data["H"] * new**2) < np.sum(
        data["area"] * data["H"] * initial**2
    )


def test_disabled_zero_equivalence_and_independent_matrix_cache():
    data, g = fields()
    initial = np.indices(g.shape)[1].astype(float)
    forcing = np.full(g.shape, 3.0)
    old = DiffusionStepper(g, data["H"], data["area"], 1025, 3990, 16.0)
    zero = DiffusionStepper(
        g, data["H"], data["area"], 1025, 3990, 16.0, additional_rate=np.zeros(g.shape)
    )
    a, _ = old.step(initial, forcing, 86400)
    b, _ = zero.step(initial, forcing, 86400)
    np.testing.assert_array_equal(a, b)
    rate = np.full(g.shape, 1e-5)
    strong = DiffusionStepper(
        g, data["H"], data["area"], 1025, 3990, 16.0, additional_rate=rate
    )
    rate[:] = 0
    assert (
        np.all(strong.additional_rate == 1e-5)
        and not strong.additional_rate.flags.writeable
    )
    strong.step(initial, forcing, 86400)
    assert np.all(
        strong.systems[86400][0].diagonal() > old.systems[86400][0].diagonal()
    )
    matrix = strong.systems[86400][0]
    strong.step(initial, forcing, 86400)
    assert strong.systems[86400][0] is matrix
    np.testing.assert_allclose(matrix.toarray(), matrix.T.toarray(), atol=0)
    assert np.linalg.eigvalsh(matrix.toarray()).min() > 0


def test_forced_variable_damping_diffusion_budget_and_invalid_rate():
    data, g = fields()
    rate = np.indices(g.shape)[1] * 1e-6
    initial = np.cos(np.indices(g.shape)[1])
    forcing = np.ones(g.shape) * 20
    result, budget = advance_month(
        data,
        diffusion_stepper(g, data, 16.0, 1000.0, rate),
        None,
        initial,
        forcing,
        "1980-02",
        16.0,
    )
    assert np.isfinite(result).all() and budget["coupling_pieces"] == 5
    scale = sum(
        abs(budget[k])
        for k in [
            "atmospheric_forcing_J",
            "air_sea_damping_J",
            "horizontal_diffusion_J",
            "obduction_damping_J",
        ]
    )
    assert abs(budget["heat_budget_residual_J"]) / scale < 1e-10
    for invalid in [np.full(g.shape, -1.0), np.full(g.shape, np.nan)]:
        with pytest.raises(ValueError, match="nonnegative"):
            diffusion_stepper(g, data, 16.0, 1000.0, invalid)
    with pytest.raises(ValueError, match="Combined"):
        advance_month(
            data,
            diffusion_stepper(g, data, 16.0, 1000.0, rate),
            object(),
            initial,
            forcing,
            "1979-02",
            16.0,
        )


def test_accuracy_is_distinct_from_stability():
    row = isolated_accuracy()[0]
    assert row["timescale_days"] == 4 and row["duration_days"] == 7
    assert row["7"]["remaining_fraction"] == pytest.approx(1 / (1 + 7 / 4))
    assert row["7"]["relative_remaining_error"] > 1
    assert (
        row["3"]["absolute_error_per_unit_initial"]
        < row["7"]["absolute_error_per_unit_initial"]
    )
    assert isolated_accuracy()[-1]["7"]["absolute_error_per_unit_initial"] < 1e-12


def test_process_flags_and_api_forwarding_reject_combination(tmp_path):
    with pytest.raises(ValueError, match="Combined"):
        parameters(advection=True, obduction=True, obduction_scheme="legacy")
    assert not parameters(advection=False, obduction=True)["advection"]
    assert not parameters(advection=True)["obduction"]
    assert cache_identity(parameters(advection=False)) != cache_identity(
        parameters(advection=False, obduction=True)
    )
    started, release = Event(), Event()
    received = []

    def execute(root, folder, settings):
        received.append(settings)
        started.set()
        assert release.wait(3)
        (folder / "display").mkdir()
        (folder / "display/manifest.json").write_text("{}")

    with TestClient(create_app(tmp_path, preview_execute=execute)) as client:
        bad = client.post(
            "/api/run",
            json={
                "mode": "preview",
                "gamma_w_m2_k": 16,
                "advection": True,
                "obduction": True,
                "obduction_scheme": "legacy",
            },
        )
        assert bad.status_code == 422 and "Combined" in bad.json()["detail"]
        assert (
            client.post(
                "/api/run",
                json={
                    "mode": "preview",
                    "gamma_w_m2_k": 16,
                    "obduction": "yes",
                    "advection": False,
                },
            ).status_code
            == 422
        )
        response = client.post(
            "/api/run",
            json={
                "mode": "preview",
                "gamma_w_m2_k": 16,
                "advection": False,
                "obduction": True,
            },
        )
        assert response.status_code == 202 and response.json()["obduction"] is True
        assert started.wait(1)
        try:
            assert client.post("/api/run", json={"gamma_w_m2_k": 16}).status_code == 409
        finally:
            release.set()
    assert received[0]["obduction"] and not received[0]["advection"]
