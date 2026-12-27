"""Shared-face net exchange: volumes, temperature identities and split budgets."""

from itertools import product

import numpy as np
import pytest

from ssta_model.api import RunRequest
from ssta_model.core.preview import advance_month, diffusion_stepper
from ssta_model.data.preview import cache_identity
from ssta_model.interactive_preview import parameters
from ssta_model.physics.horizontal_diffusion import build_diffusion
from ssta_model.physics.masked_advection import MaskedMUSCL
from ssta_model.physics.paired_exchange import paired_exchange, temperature_forms


def example(flow=1.0):
    shape = (6, 12)
    area = np.full(shape, 1e8)
    h = np.full(shape, 50.0)
    core = np.zeros(shape, bool)
    core[2:4, 3:9] = True
    east = np.full(shape, flow * 100.0)
    south = np.zeros(shape)
    east[2, 5] *= 2
    grid = MaskedMUSCL.idealized(area * h, core, east, south)
    data = dict(
        H=h,
        area=area,
        active=np.ones(shape, bool),
        latitude=np.arange(45.0, 39.0, -1.0),
        longitude=np.arange(0.0, 360.0, 30.0),
    )
    geometry = build_diffusion(
        data["latitude"], data["longitude"], area, h, data["active"], 1.0
    )
    return data, geometry, grid


def test_zero_flow_missing_and_known_zero_land_faces():
    data, _, grid = example(0.0)
    e = paired_exchange(grid, data["area"], data["H"])
    for name in ["divergence_m3_s", "up_m3_s", "down_m3_s", "lambda", "S_u"]:
        np.testing.assert_array_equal(e[name][e["supported"]], 0.0)
        assert np.isnan(e[name][~e["supported"]]).all()
    east = np.zeros(grid.shape)
    east[2, 4] = np.nan
    with pytest.raises(ValueError, match="Unknown face"):
        MaskedMUSCL.idealized(
            data["area"] * data["H"], e["supported"], east, np.zeros(grid.shape)
        )


def test_divergent_upward_convergent_downward_and_open_volume_balance():
    data, _, grid = example()
    e = paired_exchange(grid, data["area"], data["H"])
    assert e["S_u"][2, 5] < 0 and e["lambda"][2, 5] > 0
    assert e["S_u"][2, 6] > 0 and e["lambda"][2, 6] == 0
    np.testing.assert_array_equal(
        e["divergence_m3_s"][e["supported"]],
        (e["up_m3_s"] - e["down_m3_s"])[e["supported"]],
    )
    np.testing.assert_allclose(
        np.nansum(e["divergence_m3_s"]), grid.outward.sum(), atol=1e-13
    )
    assert e["boundary_adjacent"].any()
    # Internal face divergences cancel, leaving exactly the signed open flux.
    assert np.nansum(e["up_m3_s"]) - np.nansum(e["down_m3_s"]) == pytest.approx(
        grid.outward.sum()
    )
    np.testing.assert_array_equal(e["supported"].ravel()[grid.active], True)


def test_two_finite_volume_temperature_forms_and_matching_uniform_reservoir():
    _, _, grid = example()
    rng = np.random.default_rng(17)
    t = rng.normal(size=len(grid.active))
    q = rng.normal(size=len(grid.flux))
    a, b = temperature_forms(grid, t, q, subsurface=0.25)
    np.testing.assert_allclose(a, b, atol=1e-12, rtol=1e-14)
    uniform = 0.75
    a, b = temperature_forms(
        grid, np.full_like(t, uniform), np.full_like(q, uniform), subsurface=uniform
    )
    np.testing.assert_allclose(a, 0, atol=1e-12)
    np.testing.assert_allclose(b, 0, atol=1e-12)
    # Convergent cells have zero independent vertical gradient-form exchange.
    assert np.all(np.maximum(grid.divergence, 0)[grid.divergence < 0] == 0)


def test_coupled_zero_warm_cold_budget_and_face_mismatch_rejection():
    data, g, grid = example()
    e = paired_exchange(grid, data["area"], data["H"])
    rate = np.where(e["supported"], e["lambda"], 0.0)
    step = diffusion_stepper(g, data, 0.0, 0.0, rate)
    zero = np.zeros(grid.shape)
    new, b = advance_month(
        data,
        step,
        grid,
        zero,
        zero,
        "1979-02",
        0.0,
        zero,
        zero,
        paired_exchange=e,
        max_days=1,
    )
    np.testing.assert_array_equal(new, 0.0)
    warm = np.ones(grid.shape)
    a, b = advance_month(
        data,
        step,
        grid,
        warm,
        zero,
        "1979-02",
        0.0,
        warm,
        warm,
        paired_exchange=e,
        max_days=1,
    )
    cold, bc = advance_month(
        data,
        step,
        grid,
        -warm,
        zero,
        "1979-02",
        0.0,
        -warm,
        -warm,
        paired_exchange=e,
        max_days=1,
    )
    np.testing.assert_allclose(cold, -a, atol=1e-14)
    assert 0 < a.min() < 1 and b["obduction_damping_J"] < 0 < bc["obduction_damping_J"]
    scale = max(abs(b["heat_content_change_J"]), abs(b["obduction_damping_J"]), 1.0)
    assert abs(b["heat_budget_residual_J"]) / scale < 1e-10
    assert b["paired_up_volume_m3"] - b["paired_down_volume_m3"] == pytest.approx(
        b["paired_horizontal_outward_volume_m3"], abs=1e-5
    )
    wrong = dict(e)
    wrong["lambda"] = e["lambda"] * 2
    with pytest.raises(ValueError, match="Implicit exchange"):
        advance_month(
            data,
            step,
            grid,
            warm,
            zero,
            "1979-02",
            0.0,
            warm,
            warm,
            paired_exchange=wrong,
        )
    other = example(2.0)[2]
    with pytest.raises(ValueError, match="different faces"):
        advance_month(
            data, step, other, warm, zero, "1979-02", 0.0, warm, warm, paired_exchange=e
        )


def test_disabled_exchange_and_all_off_stationary():
    data, g, grid = example()
    initial = np.arange(np.prod(grid.shape), dtype=float).reshape(grid.shape) / 100
    step = diffusion_stepper(g, data, 0.0, 0.0)
    zero = np.zeros_like(initial)
    a, b = advance_month(data, step, None, initial, zero, "1979-02", 0.0)
    np.testing.assert_array_equal(a, initial)
    a, _ = advance_month(
        data, step, grid, initial, zero, "1979-02", 0.0, initial, initial
    )
    repeated, _ = advance_month(
        data,
        step,
        grid,
        initial,
        zero,
        "1979-02",
        0.0,
        initial,
        initial,
        paired_exchange=None,
    )
    np.testing.assert_array_equal(a, repeated)
    assert (
        b["atmospheric_forcing_J"]
        == b["air_sea_damping_J"]
        == b["horizontal_diffusion_J"]
        == b["obduction_damping_J"]
        == 0
    )


def test_all_independent_combinations_are_valid_and_have_distinct_identities():
    identities = set()
    for atmospheric, heating, advection, pc, obduction in product(
        [False, True], repeat=5
    ):
        options = dict(
            atmospheric_forcing=atmospheric,
            ekman_mean_gradient=heating,
            advection=advection,
            ekman_forcing="pc" if pc else "mean",
            obduction=obduction,
            obduction_scheme="paired",
        )
        p = parameters(gamma=0, kappa=0, **options)
        request = RunRequest(mode="preview", gamma_w_m2_k=0, kappa_m2_s=0, **options)
        assert request.obduction_scheme == "paired"
        identities.add(cache_identity(p))
    assert len(identities) == 32
    assert parameters(advection=False, obduction=True)["obduction_scheme"] == "legacy"
    assert parameters(advection=True, obduction=True)["obduction_scheme"] == "paired"
    assert parameters()["atmospheric_forcing"] and not parameters()["obduction"]
    for key in ["atmospheric_forcing", "ekman_mean_gradient", "advection", "obduction"]:
        with pytest.raises(ValueError):
            parameters(**{key: 1})
    for days in [0, 8, float("nan"), True]:
        with pytest.raises(ValueError):
            parameters(max_coupling_days=days)


def test_paired_api_status_and_worker_receive_independent_switches(tmp_path):
    import json
    import time

    from fastapi.testclient import TestClient

    from ssta_model.api import create_app

    received = []

    def execute(root, folder, settings):
        received.append(settings)
        (folder / "display").mkdir()
        (folder / "display/manifest.json").write_text(
            json.dumps({"parameters": settings})
        )

    with TestClient(create_app(tmp_path, preview_execute=execute)) as client:
        result = client.post(
            "/api/run",
            json={
                "mode": "preview",
                "gamma_w_m2_k": 0.0,
                "kappa_m2_s": 0.0,
                "atmospheric_forcing": False,
                "ekman_mean_gradient": True,
                "advection": True,
                "obduction": True,
                "ekman_forcing": "mean",
                "max_coupling_days": 3.0,
            },
        )
        assert result.status_code == 202
        run = result.json()
        for _ in range(100):
            state = client.get(f"/api/status/{run['run_id']}").json()
            if state["status"] == "completed":
                break
            time.sleep(0.01)
        assert state["status"] == "completed"
        for key, value in {
            "obduction_scheme": "paired",
            "advection": True,
            "obduction": True,
            "atmospheric_forcing": False,
            "ekman_mean_gradient": True,
            "ekman_forcing": "mean",
            "max_coupling_days": 3.0,
        }.items():
            assert state[key] == received[0][key] == value
        manifest = client.get(f"/api/results/{run['run_id']}/manifest.json").json()
        assert manifest["parameters"]["obduction_closure"].startswith(
            "paired-coarse-face"
        )


def test_monthly_faces_drive_exchange_and_mean_selection_exactly():
    from ssta_model.data.wind_stress import monthly_faces

    data, _, mean = example()
    east = np.full(mean.shape, 100.0)
    east[2, 5] = 200.0
    south = np.zeros(mean.shape)
    prepared = {
        "east_coefficient": np.zeros((12, *mean.shape)),
        "south_coefficient": np.zeros((12, *mean.shape)),
    }
    prepared["east_coefficient"][0, 2, 5] = 50.0
    a, b = monthly_faces(prepared, np.zeros(12), east, south)
    np.testing.assert_array_equal(a, east)
    np.testing.assert_array_equal(b, south)
    mask = np.zeros(mean.shape, bool)
    mask.ravel()[mean.active] = True
    base = paired_exchange(
        MaskedMUSCL.idealized(data["area"] * data["H"], mask, a, b),
        data["area"],
        data["H"],
    )
    pc = np.zeros(12)
    pc[0] = 2.0
    a, b = monthly_faces(prepared, pc, east, south)
    current = paired_exchange(
        MaskedMUSCL.idealized(data["area"] * data["H"], mask, a, b),
        data["area"],
        data["H"],
    )
    assert current["divergence_m3_s"][2, 5] == 2 * base["divergence_m3_s"][2, 5]
    assert current["lambda"][2, 5] == 2 * base["lambda"][2, 5]
