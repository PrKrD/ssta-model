"""S04 weighting acts on temperature RHS and stage ledgers, not water fluxes."""

import numpy as np
import pytest

from ssta_model.core.preview import advance_month, diffusion_stepper
from ssta_model.core.weighted_advection import WeightedAdvection
from ssta_model.physics.paired_exchange import paired_exchange
from tests.test_paired_exchange import example


def test_preflight_reports_rms_and_maximum_local_difference():
    from ssta_model.blended_advection import preflight_message

    assert preflight_message(
        "c",
        "north",
        {
            "rms_3_minus_1_day_K": 0.0101868387,
            "maximum_absolute_difference_K": 0.6644556714,
        },
    ) == (
        "S04-C north preflight RMS 0.010187 K; "
        "maximum absolute local difference 0.664456 K"
    )


def test_weight_complete_rhs_correction_and_identical_tracer_identity():
    data, _, grid = example()
    tracer = np.linspace(-0.8, 1.2, len(grid.active))
    boundary = np.full(len(grid.outward), 0.2)
    rhs, ledger = grid.rhs(tracer, (boundary,))
    for alpha in [0.0, 0.1, 0.25, 0.5, 1.0]:
        weighted = WeightedAdvection(grid, 1 - alpha)
        rate, record = weighted.rhs(tracer, (boundary,))
        np.testing.assert_array_equal(weighted.flux, grid.flux)
        np.testing.assert_array_equal(weighted.divergence, grid.divergence)
        np.testing.assert_array_equal(weighted.absolute_rate, grid.absolute_rate)
        np.testing.assert_allclose(rate, (1 - alpha) * rhs, rtol=0, atol=0)
        for name, value in ledger.items():
            assert record[name] == (1 - alpha) * value
        np.testing.assert_allclose(rate + alpha * rhs, rhs, rtol=1e-14, atol=1e-18)


def test_bounded_endpoints_sources_no_double_count_and_obduction_unchanged():
    data, geometry, grid = example()
    exchange = paired_exchange(grid, data["area"], data["H"])
    rate = np.where(exchange["supported"], exchange["lambda"], 0)
    stepper = diffusion_stepper(geometry, data, 0, 0, rate)
    initial = np.broadcast_to(np.linspace(-1, 1, grid.shape[1]), grid.shape).copy()
    zero = np.zeros_like(initial)
    common = dict(max_days=3, paired_exchange=exchange)
    a, _ = advance_month(
        data, stepper, grid, initial, zero, "1979-02", 0, initial, initial, **common
    )
    b, _ = advance_month(
        data,
        stepper,
        grid,
        initial,
        zero,
        "1979-02",
        0,
        initial,
        initial,
        historical_advection_weight=0.0,
        **common,
    )
    np.testing.assert_array_equal(a, b)
    source = np.full_like(initial, np.nan)
    source[exchange["supported"]] = 1e-8
    a, old = advance_month(
        data,
        stepper,
        None,
        initial,
        zero,
        "1979-02",
        0,
        prescribed_transport={"advection": source},
        prescribed_support=exchange["supported"],
        **common,
    )
    b, new = advance_month(
        data,
        stepper,
        grid,
        initial,
        zero,
        "1979-02",
        0,
        initial,
        initial,
        prescribed_transport={"advection": source},
        prescribed_support=exchange["supported"],
        historical_advection_weight=1.0,
        **common,
    )
    np.testing.assert_array_equal(a, b)
    assert new["obduction_damping_J"] == old["obduction_damping_J"]
    for alpha in [0.1, 0.25, 0.5]:
        updated, budget = advance_month(
            data,
            stepper,
            grid,
            initial,
            zero,
            "1979-02",
            0,
            initial,
            initial,
            prescribed_transport={"advection": alpha * source},
            prescribed_support=exchange["supported"],
            historical_advection_weight=alpha,
            **common,
        )
        assert budget["prescribed_advection_J"] == pytest.approx(
            alpha * old["prescribed_advection_J"]
        )
        assert budget["whole_step_relative_budget"] < 1e-8
        assert np.isfinite(updated).all()
        np.testing.assert_array_equal(stepper.additional_rate, rate)
    with pytest.raises(ValueError, match="between zero and one"):
        advance_month(
            data,
            stepper,
            grid,
            initial,
            zero,
            "1979-02",
            0,
            initial,
            initial,
            historical_advection_weight=-0.1,
            **common,
        )


def test_weighted_rk_re_evaluates_evolving_tracer_and_retains_cfl():
    _, _, grid = example()
    recorded = []
    original = grid.rhs

    def rhs(state, boundary, order=2):
        recorded.append(state.copy())
        return original(state, boundary, order)

    grid.rhs = rhs
    field = np.zeros(grid.shape)
    field.ravel()[grid.active] = np.arange(len(grid.active)) * 0.01
    weighted = WeightedAdvection(grid, 0.75)
    _, record = weighted.step(
        field, 86400, lambda seconds: (np.zeros(len(grid.outward)),), cfl=0.25
    )
    assert len(recorded) >= 2 and not np.array_equal(recorded[0], recorded[1])
    assert record["max_absolute_face_CFL"] <= 0.25
    assert record["relative_budget_residual"] < 1e-10


def test_protected_precision_and_static_assets_survive_restart_and_clear(tmp_path):
    import json

    from fastapi.testclient import TestClient

    from ssta_model.api import create_app
    from ssta_model.data.prepare import checksum

    (tmp_path / "configs").mkdir()
    entries = []
    precise = np.array([1.2345678901234567], dtype="<f8")
    for name, kind, asset in [
        ("s04_a", "sst", "precision/0001.bin"),
        ("s03_audit", "transport-audit", "historical_mean.bin"),
    ]:
        folder = tmp_path / f"runs/pinned_experiments/{name}"
        (folder / "display" / asset).parent.mkdir(parents=True)
        (folder / "display/manifest.json").write_text("{}")
        (folder / "display" / asset).write_bytes(precise.tobytes())
        record = {
            str(p.relative_to(folder)): checksum(p)
            for p in folder.rglob("*")
            if p.is_file()
        }
        (folder / "integrity.json").write_text(json.dumps(record))
        entries.append(
            f'[experiments.{name}]\nname="{name}"\ndirectory="runs/pinned_experiments/{name}/display"\nkind="{kind}"\n'
        )
    (tmp_path / "configs/pinned_experiments.toml").write_text("\n".join(entries))
    for _ in range(2):
        with TestClient(create_app(tmp_path)) as client:
            entries = client.get("/api/experiments").json()["experiments"]
            assert all(e["pinned"] and e["available"] for e in entries)
            result = client.get("/api/experiments/s04_a/precision/0001.bin")
            assert result.status_code == 200
            np.testing.assert_array_equal(
                np.frombuffer(result.content, dtype="<f8"), precise
            )
            assert (
                client.get("/api/experiments/s03_audit/historical_mean.bin").status_code
                == 200
            )
            assert client.get("/api/experiments/clear-plan").json()["count"] == 0
            assert (
                client.get(
                    "/api/experiments/s04_a/precision/../configuration.json"
                ).status_code
                == 404
            )
