"""Controlled scalar-gradient, horizontal-heating and coupled-budget checks."""

import numpy as np
import pytest
from fastapi.testclient import TestClient

from ssta_model.api import RunRequest, create_app
from ssta_model.core.preview import advance_month, diffusion_stepper
from ssta_model.data.ekman_mean_gradient import coarse_heating
from ssta_model.interactive_preview import control_identity, identity, parameters
from ssta_model.physics.ekman_mean_gradient import (
    RADIUS,
    spherical_gradient,
    transport_heating,
)
from ssta_model.physics.horizontal_diffusion import build_diffusion


def coordinates():
    return np.arange(45.0, 39.0, -1), np.arange(0.0, 360.0, 30.0)


def test_constant_zero_transport_and_warming_cooling_signs():
    lat, lon = coordinates()
    wet = np.ones((len(lat), len(lon)), bool)
    gx, gy = spherical_gradient(np.full(wet.shape, 280.0), lat, lon, wet)
    np.testing.assert_array_equal(transport_heating(2.0, -3.0, gx, gy)[1:-1], 0)
    np.testing.assert_array_equal(transport_heating(0.0, 0.0, 1e-6, -2e-6), 0)
    assert transport_heating(2.0, 0.0, 1e-6, 0.0) == -1025 * 3990 * 2e-6
    assert transport_heating(0.0, 2.0, 0.0, -1e-6) == 1025 * 3990 * 2e-6
    assert np.isnan(transport_heating(0.0, 0.0, np.nan, 0.0))


@pytest.mark.parametrize("reverse", [False, True])
@pytest.mark.parametrize("southern", [False, True])
def test_spherical_units_periodicity_and_latitude_orientation(reverse, southern):
    lat, lon = coordinates()
    if southern:
        lat = -lat
    if reverse:
        lat = lat[::-1]
    phi, lam = np.deg2rad(lat), np.deg2rad(lon)
    temperature = 280 + 3 * phi[:, None] + np.sin(lam)[None, :]
    gx, gy = spherical_gradient(temperature, lat, lon, np.ones(temperature.shape, bool))
    expected = (
        np.cos(lam)[None, :]
        * np.sin(lam[1] - lam[0])
        / ((lam[1] - lam[0]) * RADIUS * np.cos(phi[:, None]))
    )
    np.testing.assert_allclose(gx[1:-1], expected[1:-1], rtol=1e-12, atol=1e-19)
    np.testing.assert_allclose(gy[1:-1], 3 / RADIUS, rtol=1e-12)
    assert np.isnan(gx[[0, -1]]).all() and np.isnan(gy[[0, -1]]).all()
    with pytest.raises(ValueError, match="cyclic"):
        spherical_gradient(
            temperature,
            lat,
            np.linspace(0, 360, len(lon)),
            np.ones(temperature.shape, bool),
        )


def test_land_missing_and_poles_never_create_gradients():
    lat, lon = coordinates()
    t = np.ones((len(lat), len(lon)))
    wet = np.ones(t.shape, bool)
    wet[2, 3] = False
    t[3, 8] = np.nan
    gx, gy = spherical_gradient(t, lat, lon, wet)
    for y, x in [
        (2, 3),
        (2, 2),
        (2, 4),
        (1, 3),
        (3, 3),
        (3, 8),
        (3, 7),
        (3, 9),
        (2, 8),
        (4, 8),
    ]:
        assert np.isnan(gx[y, x]) and np.isnan(gy[y, x])
    assert gx[2, 0] == gy[2, 0] == 0
    pole = spherical_gradient(t, np.linspace(90, 85, len(lat)), lon, wet)
    assert np.isnan(pole[0][0]).all()


def test_partial_coarse_tiles_preserve_native_supported_heat_and_missing():
    active = np.ones((2, 4), bool)
    mapping = np.array([[0, 0, 1, 1], [0, 0, 1, 1]])
    area = np.arange(1.0, 9.0).reshape(2, 4)
    c = np.ones((12, 2, 4)) * np.arange(1.0, 13.0)[:, None, None]
    c[:, 0, 0] = np.nan
    c[:, :, 2:] = np.nan
    coarse, fraction, support = coarse_heating(
        c,
        area,
        active,
        mapping,
        (1, 2),
        required=np.array([[False, True, False, False], [True, True, False, False]]),
    )
    expected = np.sum(area[support]) / np.sum(area[mapping == 0])
    assert fraction[0, 0] == expected and fraction[0, 1] == 0
    assert np.isnan(coarse[:, :, 1]).all()
    for k in range(12):
        assert coarse[k, 0, 0] * area[mapping == 0].sum() == pytest.approx(
            np.sum(area[support] * c[k][support])
        )


def example():
    lat, lon = coordinates()
    shape = (len(lat), len(lon))
    data = dict(
        latitude=lat,
        longitude=lon,
        H=np.full(shape, 50.0),
        area=np.full(shape, 1e8),
        active=np.ones(shape, bool),
    )
    geometry = build_diffusion(lat, lon, data["area"], data["H"], data["active"], 1.0)
    return data, geometry


def test_zero_anomaly_generation_discrete_heat_budget_and_disabled_bitwise():
    data, geometry = example()
    zero = np.zeros(data["active"].shape)
    q = np.full_like(zero, 5.0)
    q[0] = np.nan
    data["ekman_mean_gradient_support_fraction"] = np.ones_like(q)
    data["ekman_mean_gradient_support_fraction"][0] = 0
    stepper = diffusion_stepper(geometry, data, 16.0, 1000.0)
    before, old = advance_month(data, stepper, None, zero, zero, "1979-02", 16.0)
    disabled, _ = advance_month(
        data, stepper, None, zero, zero, "1979-02", 16.0, ekman_mean_gradient=None
    )
    np.testing.assert_array_equal(before, disabled)
    np.testing.assert_array_equal(before, 0)
    warmed, budget = advance_month(
        data, stepper, None, zero, zero, "1979-02", 16.0, ekman_mean_gradient=q
    )
    assert np.isfinite(warmed).all() and warmed.max() > 0
    again, repeated = advance_month(
        data, stepper, None, zero, zero, "1979-02", 16.0, ekman_mean_gradient=q
    )
    np.testing.assert_array_equal(warmed, again)
    assert budget == repeated
    assert budget["ekman_mean_gradient_J"] == pytest.approx(
        28 * 86400 * np.sum(data["area"][np.isfinite(q)] * 5.0)
    )
    assert budget["atmospheric_forcing_J"] == 0
    assert (
        abs(budget["heat_budget_residual_J"]) / budget["ekman_mean_gradient_J"] < 1e-10
    )
    assert budget["whole_step_relative_budget"] < 1e-10
    unchanged, _ = advance_month(
        data,
        stepper,
        None,
        zero,
        zero,
        "1979-02",
        16.0,
        ekman_mean_gradient=np.zeros_like(q),
    )
    np.testing.assert_array_equal(before, unchanged)
    assert old["ekman_mean_gradient_J"] == 0


def test_switch_validation_and_identity_separation(tmp_path):
    enabled = parameters(ekman_forcing="pc", ekman_mean_gradient=True)
    assert parameters()["ekman_mean_gradient"] is False
    for kwargs in [
        {"ekman_mean_gradient": 1},
        {"ekman_mean_gradient": "yes"},
        {"ekman_mean_gradient": True, "advection": 1},
        {"ekman_mean_gradient": True, "obduction": "yes"},
    ]:
        with pytest.raises(ValueError):
            parameters(**kwargs)
    off = parameters(ekman_forcing="pc")
    code = tmp_path / "src/ssta_model/interactive_preview.py"
    code.parent.mkdir(parents=True)
    code.write_text("test")
    assert identity(tmp_path, enabled, "static", {}) != identity(
        tmp_path, off, "static", {}
    )
    # Real repository sources: control identity must also distinguish source switches.
    from pathlib import Path

    root = Path(__file__).resolve().parents[1]
    assert control_identity(root, enabled, "static") != control_identity(
        root, off, "static"
    )
    assert RunRequest(gamma_w_m2_k=16.0).ekman_mean_gradient is False
    with TestClient(create_app(tmp_path)) as client:
        for extra in [
            {"ekman_mean_gradient": True},
            {"mode": "preview", "ekman_mean_gradient": "true"},
            {"mode": "preview", "ekman_forcing": "pc", "ekman_mean_gradient": 1},
        ]:
            assert (
                client.post(
                    "/api/run", json={"gamma_w_m2_k": 16.0, **extra}
                ).status_code
                == 422
            )


def test_api_passes_opt_in_to_worker_status_and_publication(tmp_path):
    import json
    import time

    calls = []

    def execute(root, folder, settings):
        calls.append(settings)
        (folder / "display").mkdir()
        (folder / "display/manifest.json").write_text(
            json.dumps({"parameters": settings})
        )

    with TestClient(create_app(tmp_path, preview_execute=execute)) as client:
        response = client.post(
            "/api/run",
            json={
                "mode": "preview",
                "gamma_w_m2_k": 16.0,
                "ekman_forcing": "pc",
                "ekman_mean_gradient": True,
            },
        )
        assert response.status_code == 202
        run = response.json()
        assert run["ekman_mean_gradient"] is True
        for _ in range(100):
            state = client.get(f"/api/status/{run['run_id']}").json()
            if state["status"] == "completed":
                break
            time.sleep(0.01)
        assert state["status"] == "completed" and state["ekman_mean_gradient"] is True
        assert calls[0]["ekman_mean_gradient"] and calls[0]["advection"]
        assert not calls[0]["obduction"]
        assert calls[0]["rho_kg_m3"] == 1025 and calls[0]["cp_j_kg_k"] == 3990
        assert calls[0]["kappa_m2_s"] == 1000 and calls[0]["ekman_forcing"] == "pc"
        manifest = client.get(f"/api/results/{run['run_id']}/manifest.json").json()
        assert manifest["parameters"]["ekman_mean_gradient"]


def test_diagnostic_statistics_use_area_weights_and_ignore_missing():
    from ssta_model.analysis.ekman_mean_gradient import statistics

    values = np.array([2.0, -1.0, np.nan, 0.0])
    weights = np.array([1.0, 3.0, 100.0, 2.0])
    stats = statistics(values, weights, np.ones(4, bool))
    assert stats["area_m2"] == 6
    assert stats["mean"] == pytest.approx(-1 / 6)
    assert stats["rms"] == pytest.approx(np.sqrt(7 / 6))
    assert stats["positive_area_fraction"] == pytest.approx(1 / 6)
    assert stats["negative_area_fraction"] == pytest.approx(1 / 2)
    assert stats["zero_area_fraction"] == pytest.approx(1 / 3)
