"""Preview physics reuse, spherical footprint alignment and API isolation."""

import json
import time
from threading import Event

import numpy as np
import pytest
from fastapi.testclient import TestClient

from ssta_model.api import create_app
from ssta_model.core.preview import MonthlyInflow, advance_month, diffusion_stepper
from ssta_model.data.prepare import checksum
from ssta_model.data.preview import preview_inputs
from ssta_model.data.preview_cache import footprint_weights
from ssta_model.interactive_preview import identity, parameters, verify_result
from ssta_model.physics.horizontal_diffusion import build_diffusion
from ssta_model.physics.masked_advection import MaskedMUSCL


@pytest.mark.parametrize("value", [-1, 5001, float("nan"), float("inf"), True, "1000"])
def test_invalid_diffusivity(value):
    with pytest.raises(ValueError):
        parameters(kappa=value)


def example():
    shape = (8, 16)
    y, x = np.indices(shape)
    data = dict(
        latitude=50 - np.arange(8) * 0.25,
        longitude=np.arange(16) * 22.5,
        area=np.full(shape, 1e8),
        H=np.full(shape, 50.0),
        active=np.ones(shape, bool),
    )
    geometry = build_diffusion(
        data["latitude"],
        data["longitude"],
        data["area"],
        data["H"],
        data["active"],
        1.0,
    )
    return data, geometry, np.sin(x / 3) + np.cos(y), np.zeros(shape)


def test_seven_day_surface_formula_parameter_changes_and_identical_initial():
    data, geometry, initial, forcing = example()
    saved = initial.copy()
    a, budget = advance_month(
        data,
        diffusion_stepper(geometry, data, 10.0, 0.0),
        None,
        initial,
        forcing,
        "1979-02",
        10.0,
    )
    dt = 7 * 86400
    expected = initial / (1 + 10 * dt / (1025 * 3990 * 50)) ** 4
    np.testing.assert_allclose(a, expected, atol=1e-13, rtol=0)
    b, _ = advance_month(
        data,
        diffusion_stepper(geometry, data, 20.0, 0.0),
        None,
        initial,
        forcing,
        "1979-02",
        20.0,
    )
    c, _ = advance_month(
        data,
        diffusion_stepper(geometry, data, 10.0, 2000.0),
        None,
        initial,
        forcing,
        "1979-02",
        10.0,
    )
    assert np.max(abs(a - b)) > 1e-3 and np.max(abs(a - c)) > 1e-3
    np.testing.assert_array_equal(initial, saved)
    np.testing.assert_array_equal(forcing, 0)
    assert (
        budget["coupling_pieces"] == 4 and budget["whole_step_relative_budget"] < 1e-10
    )
    _, march = advance_month(
        data,
        diffusion_stepper(geometry, data, 10.0, 0.0),
        None,
        initial,
        forcing,
        "1980-03",
        10.0,
    )
    assert march["coupling_pieces"] == 5
    assert march["coupling_dt_seconds"] * 5 == 31 * 86400
    _, leap = advance_month(
        data,
        diffusion_stepper(geometry, data, 10.0, 0.0),
        None,
        initial,
        forcing,
        "1980-02",
        10.0,
    )
    assert leap["coupling_pieces"] == 5
    assert leap["coupling_dt_seconds"] * 5 == 29 * 86400


def test_periodic_wet_overlap_conserves_area_and_scalar_at_dateline():
    lat = np.array([40.0, -40.0])
    lon = np.array([179.75, 180.0])
    area = np.array([[1.0, 2.0], [3.0, 4.0]])
    valid = np.ones((2, 2), bool)
    matrix = footprint_weights(
        lat, lon, area, valid, np.arange(4).reshape(2, 2), np.arange(259200)
    )
    np.testing.assert_allclose(
        np.asarray(matrix.sum(axis=0)).ravel(), area.ravel(), atol=2e-13
    )
    weights = np.asarray(matrix.sum(axis=1)).ravel()
    values = matrix @ np.full(4, 7.0)
    np.testing.assert_allclose(
        values[weights > 0] / weights[weights > 0], 7, atol=1e-14
    )
    assert weights.reshape(360, 720)[:, 0].sum() > 0
    assert weights.reshape(360, 720)[:, -1].sum() > 0
    assert (
        weights.reshape(360, 720)[:180].sum() > 0
        and weights.reshape(360, 720)[180:].sum() > 0
    )
    valid[0, 0] = False
    missing = footprint_weights(
        lat, lon, area, valid, np.arange(4).reshape(2, 2), np.arange(259200)
    )
    assert missing[:, 0].sum() == 0


def test_coarse_random_pc_forcing_preserves_integrated_surface_heat():
    data, _, initial, _ = example()
    rng = np.random.default_rng(3)
    shape = initial.shape
    fine = {
        **data,
        "initial": initial,
        "following": initial,
        "beta": rng.normal(size=(12, *shape)),
        "pc": rng.normal(size=12),
        "core": data["active"],
        "ocean": data["active"],
        "east": np.full(shape, 4.0),
        "south": np.zeros(shape),
    }
    coarse = preview_inputs(fine, 2)
    native_flux = np.sum(
        data["area"] * np.einsum("k,kij->ij", fine["pc"], fine["beta"])
    )
    coarse_flux = np.sum(coarse["area"] * coarse["forcing"])
    np.testing.assert_allclose(coarse_flux, native_flux, rtol=2e-14)
    assert np.all(coarse["east"] == 8.0)


def test_inflow_uses_matched_parameters_and_physical_stage_time():
    shape = (8, 16)
    core = np.zeros(shape, bool)
    core[2:-2, 2:-2] = True
    grid = MaskedMUSCL.idealized(
        np.full(shape, 1e10), core, np.ones(shape), np.zeros(shape)
    )
    inflow = MonthlyInflow(grid, np.full(shape, 1.0), np.full(shape, 3.0))
    new, info = inflow.substep(
        np.full(shape, 2.0),
        None,
        None,
        None,
        100.0,
        offset=50.0,
        month_duration=200.0,
        final=False,
    )
    assert np.isfinite(new).all() and info["advection_max_inward_CFL"] <= 0.25
    np.testing.assert_array_equal(inflow.before, 1)
    np.testing.assert_array_equal(inflow.after, 3)


def test_preview_api_validation_and_shared_active_job(tmp_path):
    started, release = Event(), Event()
    calls = []

    def execute(root, folder, settings):
        calls.append(settings)
        started.set()
        assert release.wait(4)
        (folder / "display/control").mkdir(parents=True)
        (folder / "display/manifest.json").write_text(json.dumps({"name": "preview"}))
        (folder / "display/control/manifest.json").write_text("{}")
        (folder / "display/coverage.bin").write_bytes(b"1234")

    with TestClient(create_app(tmp_path, preview_execute=execute)) as client:
        for extra in [
            {"kappa_m2_s": -1},
            {"kappa_m2_s": "1000"},
            {"kappa_m2_s": 5001},
            {"advection": 1},
        ]:
            assert (
                client.post(
                    "/api/run", json={"mode": "preview", "gamma_w_m2_k": 10, **extra}
                ).status_code
                == 422
            )
        response = client.post(
            "/api/run",
            json={
                "mode": "preview",
                "gamma_w_m2_k": 10,
                "kappa_m2_s": 500,
                "advection": False,
            },
        )
        run_id = response.json()["run_id"]
        assert started.wait(2)
        try:
            assert client.get(f"/api/status/{run_id}").json()["kappa_m2_s"] == 500
            assert client.post("/api/run", json={"gamma_w_m2_k": 10}).status_code == 409
            assert client.get(f"/api/results/{run_id}").status_code == 409
        finally:
            release.set()
    assert calls[0]["gamma_w_m2_k"] == 10 and calls[0]["kappa_m2_s"] == 500
    assert calls[0]["advection"] is False


def test_preview_failure_never_publishes_partial_products(tmp_path):
    def fail(root, folder, settings):
        (folder / "display").mkdir()
        (folder / "display/partial.bin").write_bytes(b"incomplete")
        raise RuntimeError("Controlled preview failure")

    with TestClient(create_app(tmp_path, preview_execute=fail)) as client:
        result = client.post(
            "/api/run", json={"mode": "preview", "gamma_w_m2_k": 10}
        ).json()
        run_id = result["run_id"]
        for _ in range(100):
            state = client.get(f"/api/status/{run_id}").json()
            if state["status"] == "failed":
                break
            time.sleep(0.01)
        assert (
            state["status"] == "failed"
            and "Controlled preview failure" in state["error"]
        )
        assert client.get(f"/api/results/{run_id}").status_code == 409
        assert not (tmp_path / "runs/interactive_damping" / run_id / "display").exists()


def test_result_integrity_and_configuration_isolation(tmp_path):
    code = tmp_path / "src/ssta_model/interactive_preview.py"
    code.parent.mkdir(parents=True)
    code.write_text("version one")
    original = identity(tmp_path, parameters(), "sources-a", {"engine": "c"})
    for settings in [
        parameters(gamma=10),
        parameters(kappa=500),
        parameters(advection=False),
    ]:
        assert identity(tmp_path, settings, "sources-a", {"engine": "c"}) != original
    assert identity(tmp_path, parameters(), "sources-b", {"engine": "c"}) != original
    assert (
        identity(tmp_path, parameters(), "sources-a", {"engine": "numpy"}) != original
    )
    code.write_text("version two")
    assert identity(tmp_path, parameters(), "sources-a", {"engine": "c"}) != original
    months = np.arange("1979-01", "1981-01", dtype="datetime64[M]").astype(str).tolist()
    for prefix in ["display", "display/control"]:
        folder = tmp_path / prefix
        (folder / "frames").mkdir(parents=True)
        manifest = {
            "format": "sst-comparison-f32-v4",
            "months": months,
            "grid": {"cells": [{}]},
            "frames": [{"file": f"frames/{i:04d}.bin"} for i in range(24)],
        }
        (folder / "manifest.json").write_text(json.dumps(manifest))
        for i in range(24):
            (folder / f"frames/{i:04d}.bin").write_bytes(b"01234567")
    files = {
        str(p.relative_to(tmp_path)): checksum(p)
        for p in (tmp_path / "display").rglob("*")
        if p.is_file()
    }
    (tmp_path / "integrity.json").write_text(
        json.dumps({"identity": "expected", "files": files})
    )
    assert not verify_result(tmp_path, "expected")  # display alone is incomplete
    assert not verify_result(tmp_path, "other")
    (tmp_path / "display/frames/0001.bin").write_bytes(b"corrupt!")
    assert not verify_result(tmp_path, "expected")
