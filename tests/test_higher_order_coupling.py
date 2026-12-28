"""N02 analytical, manufactured, stage-ledger and physical-clock gates."""

import numpy as np
import pytest
from scipy.sparse import bmat, csr_matrix, diags
from scipy.sparse.linalg import expm_multiply, spsolve

from ssta_model.core.diffusion import DiffusionStepper
from ssta_model.core.higher_order_coupling import SCHEMES, advance_month, schedule
from ssta_model.core.preview import advance_month as legacy_month
from ssta_model.core.preview import diffusion_stepper
from ssta_model.physics.masked_advection import MaskedMUSCL
from ssta_model.physics.paired_exchange import paired_exchange
from tests.test_horizontal_diffusion import setup
from tests.test_paired_exchange import example


@pytest.mark.parametrize("z", [0.1, 1.0, 2.0, 4.0, 100.0])
def test_cn_affine_scalar_amplification(z):
    g, _, area, h, valid = setup(kappa=0)
    rate = 1 / 86400
    gamma = rate * 1025 * 3990 * 50
    s = DiffusionStepper(
        g, h, area, 1025, 3990, gamma, method="crank_nicolson", rtol=1e-14
    )
    old = np.ones(valid.shape)
    q = np.full(valid.shape, gamma * 0.3)
    new, _ = s.step(old, q, z / rate)
    expected = 0.3 + 0.7 * (1 - z / 2) / (1 + z / 2)
    np.testing.assert_allclose(new, expected, rtol=1e-12, atol=1e-12)


@pytest.mark.parametrize(
    "method,expected_order", [("backward_euler", 1), ("crank_nicolson", 2)]
)
def test_scalar_convergence_and_energy_quadrature(method, expected_order):
    g, _, area, h, valid = setup(kappa=0)
    gamma = 1025 * 3990 * 50 / 86400
    errors = []
    for n in [8, 16, 32]:
        s = DiffusionStepper(g, h, area, 1025, 3990, gamma, method=method, rtol=1e-14)
        state = np.ones(valid.shape)
        for _ in range(n):
            old = state
            state, _ = s.step(old, np.full(valid.shape, 0.3 * gamma), 2 * 86400 / n)
            avg = s.ledger_temperature(old, state)
            change = 1025 * 3990 * np.sum(area * h * (state - old))
            ledger = 2 * 86400 / n * np.sum(area * (0.3 * gamma - gamma * avg))
            assert change == pytest.approx(ledger, rel=1e-11)
        errors.append(abs(float(state[0, 0]) - (0.3 + 0.7 * np.exp(-2))))
    observed = np.log2(errors[-2] / errors[-1])
    assert expected_order - 0.15 < observed < expected_order + 0.15


@pytest.mark.parametrize("polar", [False, True])
def test_cn_conservation_varying_h_coast_pole_and_matrix(polar):
    h = np.arange(12, dtype=float).reshape(3, 4) * 10 + 20
    valid = np.ones((3, 4), bool)
    if not polar:
        valid[1, 1] = False
    g, _, area, h, _ = setup(
        lat=(90, 89.75, 89.5) if polar else (40, 35, 30), depth=h, valid=valid
    )
    s = DiffusionStepper(g, h, area, 1025, 3990, 0, method="crank_nicolson", rtol=1e-14)
    old = np.sin(np.arange(12)).reshape(3, 4)
    old[~valid] = np.nan
    snapshot = [v.copy() for v in [g.mass, g.area, g.mapping, g.conductance]]
    new, _ = s.step(old, np.zeros_like(old), 86400)
    assert np.sum(area[valid] * h[valid] * new[valid]) == pytest.approx(
        np.sum(area[valid] * h[valid] * old[valid]), rel=1e-11
    )
    assert np.sum(area[valid] * h[valid] * new[valid] ** 2) <= np.sum(
        area[valid] * h[valid] * old[valid] ** 2
    ) * (1 + 1e-12)
    reduced_old = g.reduce(old, s.native_mass) / g.mass
    k = g.matrix
    expected = spsolve(
        diags(g.mass / 86400) + k * 0.5,
        (g.mass / 86400) * reduced_old - 0.5 * g.exchange(reduced_old),
    )
    np.testing.assert_allclose(
        new[valid], g.expand(expected)[valid], atol=1e-11, rtol=1e-11
    )
    matrix = s.systems[("crank_nicolson", 86400)][0]
    assert np.linalg.eigvalsh(matrix.toarray()).min() > 0
    for a, b in zip(snapshot, [g.mass, g.area, g.mapping, g.conductance]):
        np.testing.assert_array_equal(a, b)


def test_method_and_stage_duration_cache_keys_are_distinct():
    g, s, area, h, valid = setup()
    old = np.arange(12, dtype=float).reshape(3, 4)
    for method, dt in [
        ("backward_euler", 86400),
        ("crank_nicolson", 86400),
        ("crank_nicolson", 43200),
    ]:
        s.method = method
        s.step(old, np.zeros_like(old), dt)
    assert len(s.systems) == 3
    s.method = "invalid"
    with pytest.raises(ValueError, match="method"):
        s.step(old, old, 86400)


@pytest.mark.parametrize("scheme", list(SCHEMES))
def test_actual_muscl_stage_energy_no_forcing_double_count_and_geometry(scheme):
    data, g, grid = example()
    e = paired_exchange(grid, data["area"], data["H"])
    rate = np.where(e["supported"], e["lambda"], 0.0)
    s = diffusion_stepper(g, data, 16, 1000, rate)
    s.method = SCHEMES[scheme][0]
    s.rtol = 1e-14
    old = np.broadcast_to(np.linspace(-0.2, 0.2, grid.shape[1]), grid.shape).copy()
    stages = []
    flux = grid.flux.copy()
    divergence = grid.divergence.copy()
    new, b = advance_month(
        data,
        s,
        grid,
        old,
        np.full(grid.shape, 10.0),
        "1979-02",
        old,
        old,
        scheme=scheme,
        max_days=7,
        ekman=np.full(grid.shape, 5.0),
        stages=stages,
    )
    assert np.isfinite(new).all() and b["whole_step_relative_budget"] < 1e-10
    assert b["atmospheric_forcing_J"] == pytest.approx(
        28 * 86400 * np.sum(data["area"]) * 10, rel=1e-14
    )
    assert b["ekman_mean_gradient_J"] == pytest.approx(
        28 * 86400 * np.sum(data["area"]) * 5, rel=1e-14
    )
    assert max(v["relative_budget_residual"] for v in stages) < 1e-10
    np.testing.assert_array_equal(grid.flux, flux)
    np.testing.assert_array_equal(grid.divergence, divergence)


def test_omitted_original_options_bitwise_equal_explicit_backward_euler():
    data, g, grid = example()
    e = paired_exchange(grid, data["area"], data["H"])
    rate = np.where(e["supported"], e["lambda"], 0)
    a = diffusion_stepper(g, data, 16, 1000, rate)
    b = diffusion_stepper(g, data, 16, 1000, rate)
    b.method = "backward_euler"
    old = np.broadcast_to(np.linspace(-1, 1, grid.shape[1]), grid.shape).copy()
    q = np.zeros_like(old)
    x, bx = legacy_month(
        data, a, grid, old, q, "1979-02", 16, old, old, paired_exchange=e
    )
    y, by = legacy_month(
        data, b, grid, old, q, "1979-02", 16, old, old, paired_exchange=e
    )
    np.testing.assert_array_equal(x, y)
    assert bx == by


def test_stage_clocks_do_not_concatenate_operator_durations():
    for order in ["BA", "BAB", "ABA"]:
        stages = schedule(order, 8, 10)
        assert sum(dt for kind, dt, _ in stages if kind == "A") == 8
        assert sum(dt for kind, dt, _ in stages if kind == "B") == 8
        a = [(dt, t) for kind, dt, t in stages if kind == "A"]
        assert a == ([(4, 10), (4, 14)] if order == "ABA" else [(8, 10)])


@pytest.mark.parametrize("scheme", list(SCHEMES))
def test_constant_field_under_compatible_nonzero_flow(scheme):
    data, g, original = example()
    core = np.zeros(original.shape, bool)
    core.ravel()[original.active] = True
    grid = MaskedMUSCL.idealized(
        data["area"] * data["H"], core, np.full(core.shape, 100.0), np.zeros(core.shape)
    )
    # Isolate compatible inflow/transport; diffusion's nullspace is tested below.
    s = diffusion_stepper(g, data, 0, 0)
    s.method = SCHEMES[scheme][0]
    s.rtol = 1e-14
    old = np.full(core.shape, 2.0)
    actual, budget = advance_month(
        data,
        s,
        grid,
        old,
        np.zeros(core.shape),
        "1979-02",
        old,
        old,
        scheme=scheme,
        transport="isolated",
        max_days=7,
        ekman=np.zeros(core.shape),
    )
    np.testing.assert_allclose(actual, 2.0, rtol=0, atol=1e-12)
    assert budget["whole_step_relative_budget"] < 1e-8


@pytest.mark.parametrize("method", ["backward_euler", "crank_nicolson"])
def test_uniform_diffusion_subproblem_preserves_constant_to_roundoff(method):
    g, s, area, h, valid = setup()
    s.method = method
    s.rtol = 1e-14
    actual, info = s.step(np.full(valid.shape, 2.0), np.zeros(valid.shape), 7 * 86400)
    np.testing.assert_allclose(actual, 2.0, rtol=0, atol=1e-12)
    assert info["maximum_budget_residual_w_m2"] <= 1e-6


def test_aba_actual_boundary_calls_use_first_and_second_physical_halves():
    data, g, original = example(0)
    seen = []

    class ClockGrid:
        native_left = np.array([0])
        native_right = np.array([1])
        open = np.array([True])

        def step(self, state, duration, boundary, cfl):
            seen.append((float(boundary(0)[0][0]), float(boundary(duration)[0][0])))
            return state.copy(), {
                "relative_budget_residual": 0.0,
                "external_outward_K_m3": 0.0,
                "divergence_correction_K_m3": 0.0,
                "substeps": 1,
                "max_absolute_face_CFL": 0.0,
            }

    s = diffusion_stepper(g, data, 0, 0)
    s.method = "crank_nicolson"
    zero = np.zeros(original.shape)
    advance_month(
        data,
        s,
        ClockGrid(),
        zero,
        zero,
        "1979-02",
        zero,
        np.ones(original.shape),
        scheme="c2",
        transport="isolated",
        max_days=28,
        ekman=zero,
    )
    assert seen == [(0.0, 0.5), (0.5, 1.0)]


def test_noncommuting_affine_split_orders_against_independent_exponential():
    g, _, area, h, valid = setup(kappa=0)
    volume = (area * h).ravel()
    duration = 28 * 86400.0
    flux = volume.min() * 0.8 / duration
    adv = np.zeros((12, 12))
    for j in range(12):
        other = (j // 4) * 4 + (j + 1) % 4
        adv[j, j] -= flux / volume[j]
        adv[other, j] += flux / volume[other]
    rate = np.linspace(0.2, 1.0, 12) / duration
    p = np.linspace(0.01, 0.1, 12) / duration
    initial = np.linspace(0.2, 1.0, 12)
    generator = csr_matrix(adv) - diags(rate)
    augmented = bmat(
        [[generator, csr_matrix(p[:, None])], [None, csr_matrix((1, 1))]], format="csr"
    )
    exact = expm_multiply(augmented * duration, np.r_[initial, 1])[:12]

    class Transport:
        native_left = np.array([], int)
        native_right = np.array([], int)
        open = np.array([], bool)

        def step(self, state, dt, boundary, cfl):
            n = max(1, int(np.ceil(dt * 2 * flux / volume.min() / cfl)))
            delta = dt / n
            t = state.ravel().copy()
            old = t.copy()
            for _ in range(n):
                first = t + delta * (adv @ t)
                t = 0.5 * t + 0.5 * (first + delta * (adv @ first))
            change = float(np.sum(volume * (t - old)))
            return t.reshape(state.shape), {
                "external_outward_K_m3": 0.0,
                "divergence_correction_K_m3": 0.0,
                "relative_budget_residual": abs(change)
                / max(float(np.sum(volume * abs(t - old))), 1),
                "substeps": n,
                "max_absolute_face_CFL": delta * 2 * flux / volume.min(),
            }

    data = {"active": valid, "area": area, "H": h}
    for scheme, expected_order in [("a", 1), ("b", 1), ("c1", 2), ("c2", 2)]:
        errors = []
        for n in [8, 16, 32]:
            s = DiffusionStepper(
                g,
                h,
                area,
                1025,
                3990,
                0,
                additional_rate=rate.reshape(valid.shape),
                method=SCHEMES[scheme][0],
                rtol=1e-14,
            )
            q = (1025 * 3990 * h.ravel() * p).reshape(valid.shape)
            actual, _ = advance_month(
                data,
                s,
                Transport(),
                initial.reshape(valid.shape),
                q,
                "1979-02",
                np.zeros(valid.shape),
                np.zeros(valid.shape),
                scheme=scheme,
                transport="isolated",
                max_days=28 / n,
                ekman=np.zeros(valid.shape),
            )
            errors.append(np.linalg.norm(actual.ravel() - exact))
        order = np.log2(errors[-2] / errors[-1])
        assert expected_order - 0.25 < order < expected_order + 0.25, (scheme, order)


@pytest.mark.parametrize("polar", [False, True])
def test_cn_mixed_diffusion_variable_relaxation_and_affine_source(polar):
    h = np.arange(12, dtype=float).reshape(3, 4) * 10 + 20
    valid = np.ones((3, 4), bool)
    if not polar:
        valid[1, 1] = False
    g, _, area, h, _ = setup(
        lat=(90, 89.75, 89.5) if polar else (40, 35, 30), depth=h, valid=valid, gamma=16
    )
    rate = np.linspace(0, 2e-6, 12).reshape(valid.shape)
    s = DiffusionStepper(
        g,
        h,
        area,
        1025,
        3990,
        16,
        additional_rate=rate,
        method="crank_nicolson",
        rtol=1e-14,
    )
    old = np.cos(np.arange(12)).reshape(valid.shape)
    q = np.arange(12, dtype=float).reshape(valid.shape) * 3 - 15
    old[~valid] = np.nan
    dt = 86400.0
    before = g.reduce(old, s.native_mass) / g.mass
    source = g.reduce(q, s.native_area) / s.rho_cp
    k = g.matrix + diags(g.area * 16 / s.rho_cp + s.additional_mass_rate)
    target = spsolve(
        diags(g.mass / dt) + k * 0.5, g.mass * before / dt - 0.5 * (k @ before) + source
    )
    actual, _ = s.step(old, q, dt)
    np.testing.assert_allclose(
        actual[valid], g.expand(target)[valid], rtol=1e-11, atol=1e-11
    )
    new = g.reduce(actual, s.native_mass) / g.mass
    avg = 0.5 * (before + new)
    residual = (
        s.rho_cp
        * (
            g.mass * (new - before) / dt
            + g.exchange(avg)
            + s.additional_mass_rate * avg
            - source
        )
        / g.area
        + 16 * avg
    )
    assert abs(residual).max() <= 1e-6


def test_cn_rejected_cg_solve_retains_method_and_location():
    g, _, area, h, valid = setup(gamma=16)
    records = []
    s = DiffusionStepper(
        g,
        h,
        area,
        1025,
        3990,
        16,
        method="crank_nicolson",
        rtol=1e-14,
        maxiter=1,
        diagnostics=records.append,
    )
    with pytest.raises(RuntimeError, match="CG failed"):
        s.step(
            np.sin(np.arange(12) * 1.3).reshape(valid.shape),
            np.cos(np.arange(12)).reshape(valid.shape) * 10,
            31 * 86400,
        )
    assert records[0]["rejected"] and records[0]["implicit_method"] == "crank_nicolson"
    assert records[0]["representative_native_index"] >= 0


def test_affine_strang_leading_commutator_coefficients():
    from scipy.linalg import expm

    a = np.array([[-0.5, 0.5, 0.0], [0.5, -0.5, 0.1], [0, 0, 0.0]])
    b = np.array([[-0.2, 0, 0.1], [0, -1.0, 0.2], [0, 0, 0.0]])

    def comm(x, y):
        return x @ y - y @ x

    h = 0.002
    for outer, inner in [(a, b), (b, a)]:
        actual = expm(outer * h / 2) @ expm(inner * h) @ expm(outer * h / 2) - expm(
            (a + b) * h
        )
        leading = h**3 * (
            -comm(outer, comm(outer, inner)) / 24 + comm(inner, comm(inner, outer)) / 12
        )
        np.testing.assert_allclose(actual, leading, rtol=0.02, atol=1e-12)


@pytest.mark.parametrize("bad", ["infinite", "wrong_shape"])
def test_split_keeps_original_ekman_input_validation(bad):
    data, g, grid = example()
    s = diffusion_stepper(g, data, 16, 1000)
    s.method = "crank_nicolson"
    old = np.zeros(grid.shape)
    q = np.full(grid.shape, np.inf) if bad == "infinite" else np.zeros((1, 1))
    with pytest.raises(ValueError, match="Invalid Ekman"):
        advance_month(
            data,
            s,
            grid,
            old,
            old,
            "1979-02",
            old,
            old,
            scheme="c2",
            max_days=3,
            ekman=q,
        )


def test_original_coupler_cannot_apply_endpoint_ledgers_to_cn():
    data, g, grid = example()
    s = diffusion_stepper(g, data, 16, 1000)
    s.method = "crank_nicolson"
    zero = np.zeros(grid.shape)
    with pytest.raises(ValueError, match="stage-average"):
        legacy_month(data, s, grid, zero, zero, "1979-02", 16, zero, zero)
