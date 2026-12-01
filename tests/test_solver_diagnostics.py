"""Independent numerical residuals, optional instrumentation and exact solutions."""

import numpy as np
import pytest
from scipy.sparse import diags
from scipy.sparse.linalg import spsolve

from ssta_model.core.diffusion import DiffusionStepper
from ssta_model.core.preview import MonthlyInflow
from ssta_model.core.solver_diagnostics import solver_record
from tests.test_horizontal_diffusion import setup


@pytest.mark.parametrize("polar", [False, True])
def test_manufactured_solution_varying_depth_mask_and_polar_reduction(polar):
    lat = (90, 89.75, 89.5) if polar else (40, 35, 30)
    depth = np.arange(12, dtype=float).reshape(3, 4) * 20 + 10
    valid = np.ones((3, 4), bool)
    if not polar:
        valid[1, 1] = False
    g, _, area, _, _ = setup(lat=lat, depth=depth, valid=valid, gamma=16)
    rate = np.full(valid.shape, 1e-7)
    events = []
    s = DiffusionStepper(
        g,
        depth,
        area,
        1025,
        3990,
        16,
        additional_rate=rate,
        rtol=1e-14,
        diagnostics=events.append,
    )
    target = np.linspace(-2, 2, len(g.mass))
    old = np.linspace(1, -1, len(g.mass))
    dt = 21600.0
    forcing = (
        s.rho_cp
        * (
            g.mass * (target - old) / dt
            + g.exchange(target)
            + s.additional_mass_rate * target
        )
        / g.area
        + 16 * target
    )
    actual, _ = s.step(g.expand(old), g.expand(forcing), dt)
    np.testing.assert_allclose(
        actual[valid], g.expand(target)[valid], atol=1e-11, rtol=1e-12
    )
    record = events[0]
    assert not record["rejected"] and record["cg_status"] == 0
    assert record["physical_maximum_W_m2"] < 1e-6
    assert record["conversion_roundoff_maximum_W_m2"] < 1e-6
    assert record["local_effective_H_m"] > 0 and record["native_members"] >= 1


def test_true_residual_conversion_with_independent_sparse_reference():
    g, s, area, depth, valid = setup(gamma=16)
    dt = 86400.0
    old = np.linspace(-1, 1, len(g.mass))
    source = np.linspace(0, 100, len(g.mass)) * g.area / s.rho_cp
    k = g.matrix + diags(g.mass / dt + g.area * 16 / s.rho_cp)
    scale = diags(1 / g.area)
    matrix = (scale @ k @ scale).tocsr()
    rhs = (g.mass * old / dt + source) / g.area
    x = spsolve(matrix, rhs)
    x[3] += g.area[3] * 1e-6  # Known deliberate solution error, not a solver policy.
    new = x / g.area
    physical = (
        s.rho_cp * (g.mass * (new - old) / dt + g.exchange(new) - source) / g.area
        + 16 * new
    )
    record = solver_record(s, matrix, rhs, x, old, new, source, physical, dt)
    expected = rhs - matrix @ x
    assert record["true_algebraic_residual_norm"] == pytest.approx(
        np.linalg.norm(expected)
    )
    np.testing.assert_allclose(physical, -s.rho_cp * expected, atol=2e-10, rtol=1e-6)
    assert record["physical_maximum_W_m2"] > 1e-6


def test_diagnostics_omitted_and_enabled_have_bitwise_identical_solutions():
    g, a, area, depth, valid = setup(gamma=16)
    records = []
    b = DiffusionStepper(g, depth, area, 1025, 3990, 16, diagnostics=records.append)
    old = np.arange(12, dtype=float).reshape(3, 4) / 7
    forcing = np.full(valid.shape, 25.0)
    x, dx = a.step(old, forcing, 86400)
    y, dy = b.step(old, forcing, 86400)
    np.testing.assert_array_equal(x, y)
    assert dx == dy and len(records) == 1


def test_rejected_solve_is_recorded_with_true_residual_and_location():
    g, s, area, depth, valid = setup()
    records = []
    s.diagnostics = records.append
    s.maxiter = 1
    with pytest.raises(RuntimeError, match="CG failed"):
        s.step(
            np.arange(12, dtype=float).reshape(3, 4), np.zeros(valid.shape), 31 * 86400
        )
    assert len(records) == 1 and records[0]["rejected"]
    assert (
        records[0]["cg_status"] != 0 and records[0]["representative_native_index"] >= 0
    )
    assert records[0]["true_algebraic_residual_norm"] > 0


def test_tighter_tolerance_reduces_error_without_weakening_budget_guard():
    g, _, area, depth, valid = setup(lat=(60, 50, 40), gamma=16)
    records = []
    errors = []
    old = np.arange(12, dtype=float).reshape(3, 4)
    forcing = np.full(valid.shape, 20.0)
    dt = 86400.0
    k = g.matrix + diags(g.mass / dt + g.area * 16 / (1025 * 3990))
    rhs = g.mass * old.ravel() / dt + g.area * forcing.ravel() / (1025 * 3990)
    reference = spsolve(k, rhs)
    for rtol in [1e-8, 1e-14]:
        s = DiffusionStepper(
            g, depth, area, 1025, 3990, 16, rtol=rtol, diagnostics=records.append
        )
        try:
            actual, _ = s.step(old, forcing, dt)
            errors.append(float(abs(actual.ravel() - reference).max()))
        except RuntimeError:
            errors.append(np.inf)
    assert errors[-1] < 1e-10 and errors[-1] <= errors[0]
    assert all(r["physical_maximum_limit_W_m2"] == 1e-6 for r in records)


def test_optional_advection_timing_keeps_physical_boundary_interpolation():
    class Grid:
        native_left = np.array([0])
        native_right = np.array([1])
        open = np.array([True])

        def step(self, state, duration, boundary, cfl):
            assert cfl == 0.25
            np.testing.assert_array_equal(boundary(0)[0], [4.0])
            np.testing.assert_array_equal(boundary(duration)[0], [8.0])
            return state.copy(), {"relative_budget_residual": 0.0, "substeps": 2}

    before = np.full((1, 2), 2.0)
    after = np.full((1, 2), 10.0)
    events = []
    for diagnostics in [None, events.append]:
        inflow = MonthlyInflow(Grid(), before, after, diagnostics=diagnostics)
        result, _ = inflow.substep(
            before,
            None,
            None,
            None,
            20.0,
            offset=10.0,
            month_duration=40.0,
            final=False,
        )
        np.testing.assert_array_equal(result, before)
    assert len(events) == 1 and events[0]["wall_seconds"] >= 0


def test_fixed_temperature_error_has_inverse_timestep_flux_sensitivity():
    g, s, area, depth, valid = setup(kappa=0, gamma=0)
    old = np.ones(len(g.mass))
    new = old + 1e-9
    residuals = []
    for dt in [86400.0, 43200.0]:
        physical = s.rho_cp * g.mass * (new - old) / dt / g.area
        residuals.append(physical)
    np.testing.assert_array_equal(residuals[1], 2 * residuals[0])


def test_n01_calendar_forcing_and_energy_identical_across_policies():
    from ssta_model.numerical_convergence import integrate_window
    from tests.test_boundary_consistency import integration_fixture

    context, p, data, grid = integration_fixture()
    data["latitude"] = np.arange(50.0, 46.0, -1.0)
    data["longitude"] = np.arange(0.0, 360.0, 45.0)
    data["beta"][:] = 1
    context["history"]["north_pcs"][1:3, 0] = [2.0, -1.0]
    baseline = context["hemispheres"]["north"]["baseline"]
    baseline.ekman_mean_gradient_forcing.values[1:3] = np.array([1.0, -0.5])[
        :, None, None
    ]
    initial = baseline.sst_anomaly.values[0].copy()
    volume = np.sum(data["area"] * data["H"])
    for days in [3.0, 1.0, 0.5, 0.25]:
        state, budgets, events, perf = integrate_window(
            context, p, "north", 1, days, 1e-14, "controlled"
        )
        np.testing.assert_array_equal(state[0], initial)
        expected = (3 * 28 - 1.5 * 31) * 86400 / (1025 * 3990 * 50)
        np.testing.assert_allclose(state[-1], expected, atol=1e-14, rtol=1e-12)
        assert perf["accepted"]
        assert [b["month"] for b in budgets] == ["1979-02", "1979-03"]
        for b, ndays in zip(budgets, [28, 31]):
            assert b["coupling_pieces"] * b["coupling_dt_seconds"] == pytest.approx(
                ndays * 86400
            )
            assert b["coupling_dt_seconds"] <= days * 86400
        total = sum(
            b["atmospheric_forcing_J"] + b["ekman_mean_gradient_J"] for b in budgets
        )
        assert total == pytest.approx(1025 * 3990 * volume * expected, rel=1e-12)


def test_n01_read_only_preservation_rejects_changed_evidence(tmp_path):
    import json

    from ssta_model.data.prepare import checksum
    from ssta_model.numerical_convergence import DESTINATION, verify

    evidence = tmp_path / "runs/pinned_experiments/original/evidence.nc"
    evidence.parent.mkdir(parents=True)
    evidence.write_bytes(b"protected scientific evidence")
    folder = tmp_path / DESTINATION
    folder.mkdir(parents=True)
    (folder / "preservation_before.json").write_text(
        json.dumps({str(evidence.relative_to(tmp_path)): checksum(evidence)})
    )
    assert verify(tmp_path)["protected_files_unchanged"] == 1
    evidence.write_bytes(b"changed")
    with pytest.raises(ValueError, match="Protected/input file changed"):
        verify(tmp_path)
