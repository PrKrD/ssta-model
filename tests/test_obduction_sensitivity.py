"""Controlled diagnostic tests; no external data or production-cache dependency."""

import numpy as np
import pytest

from ssta_model.analysis.obduction_sensitivity import (
    BudgetProbe,
    block_any,
    global_matched_comparisons,
    grid_distance,
    h_gradient,
    isolated_decay,
    metrics,
    omitted_rate,
    weighted_quantile,
)
from ssta_model.core.preview import advance_month, diffusion_stepper
from ssta_model.data.obduction import coarse_obduction
from ssta_model.physics.horizontal_diffusion import build_diffusion


@pytest.mark.parametrize("tau", [4.0, 6.0, 10.0, 30.0, 90.0, 365.25, 1e8])
def test_isolated_decay_exact_benchmark_and_interval_convergence(tau):
    runs = [isolated_decay(tau, 28.0, d) for d in [7.0, 3.0, 1.0]]
    assert [r["pieces"] for r in runs] == [4, 10, 28]
    assert [r["dt_days"] for r in runs] == [7.0, 2.8, 1.0]
    assert all(r["exact"] == pytest.approx(np.exp(-28 / tau)) for r in runs)
    assert (
        runs[0]["absolute_error"]
        >= runs[1]["absolute_error"] - 1e-15
        >= runs[2]["absolute_error"] - 2e-15
    )
    for r in runs:
        assert r["backward_euler"] == pytest.approx(
            (1 + r["dt_days"] / tau) ** (-r["pieces"])
        )
        assert r["relative_remaining_error"] == pytest.approx(
            r["backward_euler"] / r["exact"] - 1
        )
    with pytest.raises(ValueError):
        isolated_decay(tau, 28, 0)


def test_missing_support_distance_is_cyclic_only_in_longitude():
    seed = np.zeros((5, 8), bool)
    seed[0, 0] = True
    distance = grid_distance(seed)
    assert distance[0, -1] == 1 and distance[-1, 0] == 4
    assert distance[2, 2] == 4 and distance[0, 0] == 0
    assert np.isinf(grid_distance(np.zeros_like(seed))).all()


def test_spherical_h_gradient_and_missing_data():
    latitude = np.array([60.0, 59.0, 58.0, 57.0])
    longitude = np.arange(8) * 45.0
    depth = np.broadcast_to(1000 + 100 * np.deg2rad(latitude[:, None]), (4, 8)).copy()
    np.testing.assert_allclose(
        h_gradient(depth, latitude, longitude), 100 / 6371000, rtol=1e-12
    )
    depth = 100 + 10 * np.sin(np.deg2rad(longitude))[None, :] + np.zeros((4, 8))
    expected = abs(
        10
        * np.cos(np.deg2rad(longitude))
        * np.sin(np.pi / 4)
        / (np.pi / 4)
        / (6371000 * np.cos(np.deg2rad(latitude[:, None])))
    )
    np.testing.assert_allclose(
        h_gradient(depth, latitude, longitude), expected, atol=1e-18
    )
    depth[1, 2] = np.nan
    assert np.isnan(h_gradient(depth, latitude, longitude)[1, 1])
    assert (
        weighted_quantile(
            np.array([1.0, 2.0, 3.0]), np.array([1.0, 8.0, 1.0]), np.ones(3, bool), 0.95
        )
        == 3
    )


def test_omission_distinguishes_unknown_zero_and_positive_without_mutation():
    rate = np.array([[0.0, 2e-6, np.nan, 3e-6]])
    support = np.isfinite(rate)
    omitted = np.array([[False, True, False, False]])
    before = rate.copy()
    applied = omitted_rate(rate, support, omitted)
    np.testing.assert_array_equal(applied, [[0.0, 0.0, 0.0, 3e-6]])
    np.testing.assert_array_equal(rate, before)
    with pytest.raises(ValueError):
        omitted_rate(rate, support, np.ones_like(support))
    with pytest.raises(ValueError):
        omitted_rate(np.array([-1.0]), np.array([True]), np.array([False]))
    active = np.array([[True, False, True, True]])
    mapping = np.array([[0, 0, 1, 1]])
    np.testing.assert_array_equal(
        block_any([[False, True, False, True]], active, mapping, (1, 2)),
        [[False, True]],
    )


def test_positive_part_precedes_aggregation_and_volume_is_conserved():
    su = np.array([[-2.0, 1.0]]) * 1e-5
    depth = np.array([[10.0, 100.0]])
    active = np.ones((1, 2), bool)
    area = np.array([[1.0, 3.0]])
    result = coarse_obduction(
        su,
        depth,
        area,
        active,
        active,
        np.zeros((1, 2), int),
        np.array([[4.0]]),
        np.array([[77.5]]),
    )
    rate = result["obduction_lambda"][0, 0]
    assert rate == pytest.approx(2e-5 / 310.0) and rate > 0
    assert np.maximum(-np.average(su, weights=area), 0) == 0
    assert 310 * rate == pytest.approx(np.sum(area * np.maximum(-su, 0)))


@pytest.mark.parametrize("days,pieces", [(7, 4), (3, 10), (1, 28)])
def test_probe_preserves_solver_states_inputs_and_heat_quadratic_budgets(days, pieces):
    shape = (4, 8)
    area = np.full(shape, 1e8)
    depth = 50 + np.indices(shape)[1].astype(float)
    active = np.ones(shape, bool)
    data = {"area": area, "H": depth, "active": active}
    geometry = build_diffusion(
        np.arange(50.0, 48.0, -0.5), np.arange(8) * 45.0, area, depth, active, 1.0
    )
    initial = np.sin(np.indices(shape)[1])
    forcing = np.full(shape, 2.0)
    initial.setflags(write=False)
    forcing.setflags(write=False)
    rate = np.full(shape, 1 / (6 * 86400))
    rate[:, 0] = 0
    normal = diffusion_stepper(geometry, data, 16.0, 1000.0, rate)
    probe = BudgetProbe(diffusion_stepper(geometry, data, 16.0, 1000.0, rate), data)
    expected, _ = advance_month(
        data, normal, None, initial, forcing, "1979-02", 16.0, max_days=days
    )
    result, info = advance_month(
        data, probe, None, initial, forcing, "1979-02", 16.0, max_days=days
    )
    np.testing.assert_array_equal(expected, result)
    assert info["coupling_pieces"] == pieces and info["advection_substeps"] == 0
    assert probe.elapsed == 28 * 86400
    budget = probe.finish(initial, result)
    assert budget["heat_relative_residual"] < 1e-10
    assert budget["quadratic_relative_residual"] < 1e-10
    assert probe.quadratic["obduction"] < 0 and probe.quadratic["BE_dissipation"] < 0
    assert probe.absolute_exchange.sum() > 0
    np.testing.assert_allclose(
        probe.heat["obduction"], info["obduction_damping_J"], rtol=1e-13
    )


def test_global_comparison_uses_area_and_matching_control():
    data = {
        "north": {"area": np.array([1.0]), "active": np.array([True])},
        "south": {"area": np.array([3.0]), "active": np.array([True])},
    }
    fields = {}
    for h in data:
        fields[h] = {
            f"{case}_{day}day": np.array([0.0])
            for case in ["C0", "C1"]
            for day in [7, 3, 1]
        }
        fields[h].update(C2_1day=np.array([0.0]), C3_1day=np.array([0.0]))
    fields["north"]["C1_7day"][:] = 2
    fields["south"]["C1_7day"][:] = 4
    fields["north"]["C0_7day"][:] = 1
    fields["south"]["C0_7day"][:] = 3
    result = global_matched_comparisons(data, fields)
    assert result["response_7_vs_1"]["rms_K"] == 1
    assert metrics(np.array([2, 4]), np.zeros(2), np.array([1, 3]), np.ones(2, bool))[
        "rms_K"
    ] == pytest.approx(np.sqrt(13))


def test_saved_summary_uses_existing_endpoints_without_integration(
    tmp_path, monkeypatch
):
    import json

    from ssta_model.analysis import obduction_sensitivity as audit
    from ssta_model.data.prepare import checksum

    target = tmp_path / "runs/obduction_sensitivity_audit"
    target.mkdir(parents=True)
    hemispheres = {}
    fingerprints = {}
    for h, area, anomaly in [("north", 1.0, 1.0), ("south", 3.0, 2.0)]:
        arrays = {
            "area": np.array([[area]]),
            "active": np.array([[True]]),
            "support": np.array([[True]]),
            "coefficient": np.array([[1e-6]]),
            "H": np.array([[50.0]]),
            "latitude": np.array([40.0]),
            "longitude": np.array([0.0]),
            "C2_omitted": np.array([[False]]),
            "C3_omitted": np.array([[False]]),
        }
        names = [f"{case}_{days}day" for case in ["C0", "C1"] for days in [7, 3, 1]] + [
            "C2_1day",
            "C3_1day",
        ]
        for name in names:
            arrays[name] = np.array([[0.0 if name.startswith("C0") else anomaly]])
        path = target / f"{h}_monthly_diagnostics.npz"
        np.savez(path, **arrays)
        fingerprints[path] = checksum(path)
        record = {
            "area_m2": area,
            "integrated_exchange_m3_s": area,
            "response": {"rms_K": anomaly},
            "absolute_obduction_heat_fraction": 1.0,
            "quadratic_obduction_sink_fraction": 1.0,
            "response_squared_fraction": 1.0,
        }
        subset = {
            **record,
            "area_m2": 0.0 if h == "north" else area,
            "response": {} if h == "north" else record["response"],
            "absolute_obduction_heat_fraction": 0.0 if h == "north" else 1.0,
            "quadratic_obduction_sink_fraction": 0.0 if h == "north" else 1.0,
            "response_squared_fraction": 0.0 if h == "north" else 1.0,
            "integrated_exchange_m3_s": 0.0 if h == "north" else area,
        }
        runs = {name: {} for name in names}
        runs["C1_1day"] = {
            "diagnostics": {
                "obduction_warm_anomaly_removal_J": -area,
                "obduction_cold_anomaly_relaxation_J": 0.0,
            },
            "independent_budget": {"quadratic_terms_J_K": {"obduction": -2 * area}},
        }
        hemispheres[h] = {
            "runs": runs,
            "categories": {"active": record, "subset": subset},
        }
    (target / "summary.json").write_text(json.dumps({"hemispheres": hemispheres}))
    monkeypatch.setattr(audit, "make_figures", lambda *args: None)

    def forbidden(*args, **kwargs):
        raise AssertionError("Summary must not integrate")

    monkeypatch.setattr(audit, "advance_month", forbidden)
    result = audit.summarize_saved_audit(tmp_path)
    assert result["global_matched_comparisons"]["C1_response"][
        "rms_K"
    ] == pytest.approx(np.sqrt(13 / 4))
    subset = result["global_categories"]["subset"]
    assert subset["active_area_fraction"] == 0.75
    assert subset["absolute_heat_fraction"] == 0.75
    assert subset["response_squared_fraction"] == pytest.approx(12 / 13)
    assert subset["response_rms_K"] == 2
    for path, before in fingerprints.items():
        assert checksum(path) == before
