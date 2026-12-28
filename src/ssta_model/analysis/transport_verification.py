"""Native-volume heat accounting and diagnostic-only controlled transport tests."""

import numpy as np
from scipy.sparse import csr_matrix

from ssta_model.analysis.paint_drop_audit import centroid
from ssta_model.analysis.transport_tendencies import write_csv
from ssta_model.boundary_consistency import write_json
from ssta_model.core.diffusion import DiffusionStepper
from ssta_model.core.higher_order_coupling import schedule
from ssta_model.physics.horizontal_diffusion import DiffusionGeometry
from ssta_model.physics.masked_advection import MaskedMUSCL
from ssta_model.physics.paired_exchange import temperature_forms, verify_pair
from ssta_model.transport_verification import RHO_CP


def content(state, data):
    valid = data["active"]
    v = (data["area"] * data["H"])[valid]
    t = state[valid]
    if not np.isfinite(t).all():
        raise ValueError("Nonfinite active anomaly")
    positive = RHO_CP * float(np.sum(v * np.maximum(t, 0)))
    negative = RHO_CP * float(np.sum(v * np.minimum(t, 0)))
    weights = np.where(valid, data["area"] * data["H"], 0.0)
    spread = centroid(abs(state), weights, data["latitude"], data["longitude"])
    return {
        "signed_heat_J": positive + negative,
        "positive_heat_J": positive,
        "negative_heat_J": negative,
        "absolute_heat_J": positive - negative,
        "volume_weighted_mean_K": float(np.average(t, weights=v)),
        "volume_weighted_square_norm_K2_m3": float(np.sum(v * t * t)),
        "minimum_K": float(t.min()),
        "peak_K": float(t.max()),
        "absolute_centroid_latitude": spread["latitude"],
        "absolute_centroid_longitude": spread["longitude"],
        "absolute_spread_km": spread["spread_km"],
    }


class ProbeGrid(MaskedMUSCL):
    """Observe actual SSP-RK2 RHS quadrature, returning original kernel results."""

    def rhs(self, t, boundary, order=2):
        result = super().rhs(t, boundary, order)
        q = (
            self._q[self.open]
            if self.kernel is not None
            else self.reconstructed_faces(t, boundary, order)[self.open]
        )
        self.samples.append(
            (
                float(np.sum(np.maximum(self.divergence, 0) * t)),
                float(np.sum(np.maximum(-self.divergence, 0) * t)),
                float(np.sum(np.maximum(self.outward, 0) * q)),
                float(np.sum(np.maximum(-self.outward, 0) * q)),
            )
        )
        return result

    def step(self, *args, **kwargs):
        self.samples = []
        result = super().step(*args, **kwargs)
        dt = result[1]["dt_seconds"]
        summed = 0.5 * dt * np.sum(self.samples, axis=0)
        self.last_quadrature = dict(
            zip(
                ["up_A_K_m3", "down_A_K_m3", "export_K_m3", "import_K_m3"],
                map(float, summed),
            )
        )
        np.testing.assert_allclose(
            self.last_quadrature["up_A_K_m3"] - self.last_quadrature["down_A_K_m3"],
            result[1]["divergence_correction_K_m3"],
            rtol=1e-12,
            atol=1e-9,
        )
        return result


def process_interval(data, grid, s, state, duration, *, paired):
    """Existing A/B kernels and ABA schedule; all non-transport sources are zero."""
    if paired:
        verify_pair(data, s, grid)
    stages = []
    initial = state.copy()
    valid = data["active"]
    volume = (data["area"] * data["H"])[valid]
    for kind, dt, offset in schedule("ABA", duration, 0.0):
        if kind == "B" and not paired:
            continue
        old = state
        if kind == "A":
            state, info = grid.step(
                old, dt, lambda seconds: (np.zeros(grid.open.sum()),), cfl=0.25
            )
            q = grid.last_quadrature
            ledger = {
                "external_export_J": RHO_CP * q["export_K_m3"],
                "external_import_J": RHO_CP * q["import_K_m3"],
                "divergence_correction_J": RHO_CP * info["divergence_correction_K_m3"],
                "up_A_diagnostic_J": RHO_CP * q["up_A_K_m3"],
                "down_A_diagnostic_J": RHO_CP * q["down_A_K_m3"],
                "vertical_up_removal_J": 0.0,
            }
            expected = (
                -ledger["external_export_J"]
                + ledger["external_import_J"]
                + ledger["divergence_correction_J"]
            )
            if (
                info["relative_budget_residual"] > 1e-10
                or info["max_absolute_face_CFL"] > 0.25 + 1e-12
            ):
                raise RuntimeError("Original advection guard failed")
        else:
            state, info = s.step(old, np.zeros_like(old), dt)
            avg = s.ledger_temperature(old, state)
            removal = (
                RHO_CP
                * dt
                * float(np.sum(volume * s.additional_rate[valid] * avg[valid]))
            )
            ledger = {
                "external_export_J": 0.0,
                "external_import_J": 0.0,
                "divergence_correction_J": 0.0,
                "up_A_diagnostic_J": 0.0,
                "down_A_diagnostic_J": 0.0,
                "vertical_up_removal_J": removal,
            }
            expected = -removal
        change = RHO_CP * float(np.sum(volume * (state[valid] - old[valid])))
        scale = max(
            abs(change),
            abs(expected),
            RHO_CP * float(np.sum(volume * abs(state[valid] - old[valid]))),
            1.0,
        )
        relative = abs(change - expected) / scale
        if relative > 1e-10:
            raise RuntimeError("Original scale-aware split-stage guard failed")
        stages.append(
            {
                "operator": kind,
                "dt_seconds": dt,
                "offset_seconds": offset,
                "heat_change_J": change,
                "residual_J": change - expected,
                "relative_residual": relative,
                **ledger,
            }
        )
    totals = {
        k: sum(v[k] for v in stages)
        for k in [
            "external_export_J",
            "external_import_J",
            "divergence_correction_J",
            "vertical_up_removal_J",
            "up_A_diagnostic_J",
            "down_A_diagnostic_J",
        ]
    }
    totals["split_quadrature_mismatch_J"] = (
        totals["up_A_diagnostic_J"] - totals["vertical_up_removal_J"] if paired else 0.0
    )
    totals["heat_change_J"] = RHO_CP * float(
        np.sum(volume * (state[valid] - initial[valid]))
    )
    return state, totals, stages


def synthetic_geometry(depth, conductance=1.0):
    h = np.asarray(depth, float).reshape(1, -1)
    n = h.size
    matrix = np.array([[1.0, -1.0], [-1.0, 1.0]]) * conductance
    g = DiffusionGeometry(
        h.shape,
        np.arange(n),
        np.arange(n),
        h.ravel().copy(),
        np.ones(n),
        csr_matrix(matrix),
        csr_matrix(matrix),
        np.array([0]),
        np.array([1]),
        np.array([conductance]),
    )
    return h, g


def controlled(root, out):
    from ssta_model.analysis.advection_benchmarks import profile, ring
    from ssta_model.core.higher_order_coupling import advance_month

    folder = out / "controlled"
    folder.mkdir(exist_ok=False)
    h, g = synthetic_geometry([1.0, 3.0])
    s = DiffusionStepper(
        g, h, np.ones_like(h), 1025, 3990, 0.0, rtol=1e-14, method="crank_nicolson"
    )
    state = np.array([[1.0, 0.0]])
    diff = []
    for k in range(201):
        expected = np.array(
            [
                [
                    0.25 + 0.75 * np.exp(-4 * k * 0.1 / 3),
                    0.25 - 0.25 * np.exp(-4 * k * 0.1 / 3),
                ]
            ]
        )
        diff.append(
            {
                "seconds": k * 0.1,
                "heat_J": RHO_CP * float(np.sum(h * state)),
                "equilibrium_K": 0.25,
                "left_K": float(state[0, 0]),
                "right_K": float(state[0, 1]),
                "square_norm": float(np.sum(h * state**2)),
                "maximum_exact_error_K": float(abs(state - expected).max()),
            }
        )
        if k < 200:
            state, _ = s.step(state, np.zeros_like(state), 0.1)
    assert abs(diff[-1]["heat_J"] - diff[0]["heat_J"]) / diff[0]["heat_J"] < 1e-12
    assert max(np.diff([v["square_norm"] for v in diff])) <= 1e-12
    assert abs(state - 0.25).max() < 1e-10
    write_csv(folder / "A1_variable_depth_diffusion.csv", diff)
    rg = ring(128)
    initial = profile(128)

    def boundary(time):
        return (np.zeros(1), np.zeros(1), np.zeros(128), np.zeros(128))

    final, info = rg.advance(initial, 360 * 86400.0, boundary, "muscl", cfl=0.25)
    constant, _ = rg.advance(
        np.full_like(initial, 0.75), 360 * 86400.0, boundary, "muscl", cfl=0.25
    )
    zero, _ = rg.advance(
        np.zeros_like(initial), 360 * 86400.0, boundary, "muscl", cfl=0.25
    )
    np.testing.assert_array_equal(constant, np.full_like(initial, 0.75))
    np.testing.assert_array_equal(zero, 0.0)
    a2 = {
        "initial_heat_J": RHO_CP * float(np.sum(rg.volume * initial)),
        "final_heat_J": RHO_CP * float(np.sum(rg.volume * final)),
        "relative_heat_change": float(
            np.sum(rg.volume * (final - initial)) / np.sum(rg.volume * initial)
        ),
        "initial_peak_K": float(initial.max()),
        "final_peak_K": float(final.max()),
        "periodic_translation_RMS_error_K": float(
            np.sqrt(np.mean((final - initial) ** 2))
        ),
        "constant_preserved": True,
        "zero_preserved": True,
        "impermeable_north_south_walls": True,
        "actual_ledger": info,
    }
    assert abs(a2["relative_heat_change"]) < 1e-12
    write_json(folder / "A2_closed_nondivergent.json", a2)
    # Analytic two-cell closed divergent geometry: V=[2,2] m3, q=1 m3/s.
    depth, g = synthetic_geometry([2.0, 2.0], 0.0)
    data = {
        "H": depth,
        "area": np.ones_like(depth),
        "active": np.ones_like(depth, bool),
        "latitude": np.array([40.0]),
        "longitude": np.array([0.0, 180.0]),
    }
    grid = ProbeGrid.idealized(
        depth, np.ones_like(depth, bool), np.array([[1.0, 0.0]]), np.zeros_like(depth)
    )
    rate = np.maximum(grid.divergence, 0).reshape(depth.shape) / depth
    coupled = DiffusionStepper(
        g,
        depth,
        data["area"],
        1025,
        3990,
        0.0,
        additional_rate=rate,
        rtol=1e-14,
        method="crank_nicolson",
    )
    state = np.array([[1.0, 0.0]])
    records = []
    all_stages = []
    for k in range(41):
        t = k * 0.1
        e = np.exp(-t / 2)
        records.append(
            {
                "seconds": t,
                "gradient_alone_heat_J": RHO_CP * 2 * (2 - e),
                "flux_only_heat_J": RHO_CP * 2,
                "paired_exact_heat_J": RHO_CP * 2 * e * (1 + t / 2),
                "paired_split_heat_J": RHO_CP * float(np.sum(depth * state)),
                "paired_maximum_exact_error_K": float(
                    abs(state - np.array([[e, t / 2 * e]])).max()
                ),
            }
        )
        if k < 40:
            state, _, stages = process_interval(
                data, grid, coupled, state, 0.1, paired=True
            )
            all_stages.extend(stages)
    t = np.array([0.4, -0.3])
    q = grid.reconstructed_faces(t, (np.zeros(0),))
    a, b = temperature_forms(grid, t, q, 0.0)
    np.testing.assert_allclose(a, b, rtol=1e-14, atol=1e-14)
    write_csv(folder / "A3_closed_divergent.csv", records)
    write_json(folder / "A3_actual_stages.json", all_stages)
    cases = {}
    # Known-zero and unknown face support are deliberately different.
    try:
        MaskedMUSCL.idealized(
            depth,
            np.ones_like(depth, bool),
            np.array([[np.nan, 0.0]]),
            np.zeros_like(depth),
        )
    except ValueError as error:
        cases["unknown_ocean_face_rejected"] = str(error)
    else:
        raise AssertionError("Unknown transport was accepted")
    cases.update(
        {
            "instantaneous_algebra_max_K_m3_s": float(abs(a - b).max()),
            "closed_divergent_volume_D": grid.divergence.tolist(),
            "up_m3_s": np.maximum(grid.divergence, 0).tolist(),
            "down_m3_s": np.maximum(-grid.divergence, 0).tolist(),
            "flux_only_constant_initial_tendency_K_s": [-0.5, 0.5],
            "gradient_constant_matching_horizontal_preserved": True,
            "paired_constant_zero_reservoir_not_preserved": True,
            "known_zero_wall_omitted": not np.any(grid.flux == 0),
        }
    )
    packed = np.ones(len(grid.active))
    uniform = grid.reconstructed_faces(packed, (np.zeros(0),))
    grad, _ = grid.rhs(packed, (np.zeros(0),))
    np.testing.assert_array_equal(grad, 0.0)
    grad_match, cons_match = temperature_forms(grid, packed, uniform, 1.0)
    np.testing.assert_array_equal(grad_match, 0.0)
    np.testing.assert_array_equal(cons_match, 0.0)
    # Standard rectangular operator explicitly compares donor and MUSCL traces.
    from ssta_model.physics.advection import TransportGrid

    box = TransportGrid(
        np.ones((3, 8)), np.tile(np.r_[0.0, np.ones(7), 0.0], (3, 1)), np.zeros((4, 8))
    )
    test = np.tile(np.linspace(0.0, 1.0, 8), (3, 1))
    bd = (np.zeros(3), np.zeros(3), np.zeros(8), np.zeros(8))
    donor, _ = box.rhs(test, bd, 1)
    muscl, _ = box.rhs(test, bd, 2)
    cases["donor_MUSCL_tendency_max_difference_K_s"] = float(abs(donor - muscl).max())
    # A partial core has known open faces and missing reconstruction neighbours.
    core = np.ones((3, 8), bool)
    core[:, 0] = False
    core[:, -1] = False
    pg = MaskedMUSCL.idealized(
        np.ones(core.shape), core, np.ones(core.shape), np.zeros(core.shape)
    )
    cases["open_inflow_faces"] = int(np.sum(pg.outward < 0))
    cases["open_outflow_faces"] = int(np.sum(pg.outward > 0))
    cases["zero_slope_fringe_cells"] = int((~pg.slope_x).sum())
    donor_trace = test.ravel()[pg.active][pg.donor]
    mixed = pg.reconstructed_faces(test.ravel()[pg.active], (np.zeros(pg.open.sum()),))
    cases["hybrid_illustration"] = (
        "Current masked MUSCL already zeroes unavailable slopes. Expanding physical support is not activated; unknown face transport still rejected."
    )
    cases["fringe_donor_trace_equal"] = bool(
        np.array_equal(
            mixed[~pg.open & ~pg.slope_x[pg.donor]],
            donor_trace[~pg.open & ~pg.slope_x[pg.donor]],
        )
    )
    # Retain the known nullspace rejection of the production relative-work gate.
    h, g = synthetic_geometry([1.0, 3.0])
    plain = DiffusionStepper(
        g, h, np.ones_like(h), 1025, 3990, 0.0, rtol=1e-14, method="crank_nicolson"
    )
    null_data = {"H": h, "area": np.ones_like(h), "active": np.ones_like(h, bool)}
    try:
        advance_month(
            null_data,
            plain,
            None,
            np.ones_like(h),
            np.zeros_like(h),
            "1979-02",
            None,
            None,
            scheme="c2",
            max_days=3,
            ekman=np.zeros_like(h),
        )
    except RuntimeError as error:
        cases["constant_diffusion_production_guard_rejection"] = str(error)
    else:
        cases["constant_diffusion_production_guard_rejection"] = None
    write_json(folder / "A5_A6_boundaries_constants.json", cases)
    return folder


def supplement(root, out):
    """Complete signed-zero and large-step CN checks without replacing evidence."""
    from ssta_model.analysis.advection_benchmarks import profile, ring
    from ssta_model.historical_transport import load_context

    folder = out / "controlled_supplement"
    folder.mkdir(exist_ok=False)
    h, g = synthetic_geometry([1.0, 3.0])
    s = DiffusionStepper(
        g, h, np.ones_like(h), 1025, 3990, 0.0, rtol=1e-14, method="crank_nicolson"
    )
    old = np.array([[1.0, 0.0]])
    new, info = s.step(old, np.zeros_like(old), 10.0)
    write_json(
        folder / "CN_large_step_counterexample.json",
        {
            "declared_synthetic_volumes_m3": [1.0, 3.0],
            "conductance_m3_s": 1.0,
            "dt_seconds": 10.0,
            "before_K": old.tolist(),
            "after_K": new.tolist(),
            "signed_heat_before_J": RHO_CP * float(np.sum(h * old)),
            "signed_heat_after_J": RHO_CP * float(np.sum(h * new)),
            "absolute_heat_after_J": RHO_CP * float(np.sum(h * abs(new))),
            "square_norm_before_K2_m3": float(np.sum(h * old**2)),
            "square_norm_after_K2_m3": float(np.sum(h * new**2)),
            "positivity_preserved": bool(new.min() >= 0),
            "actual_solver_info": info,
            "meaning": "Conservative and energy-contracting CN need not preserve positivity at arbitrarily large step; no clipping.",
        },
    )
    null = np.ones_like(old)
    null_new, null_info = s.step(null, np.zeros_like(null), 28 * 86400 / 10)
    write_json(
        folder / "nullspace_absolute_accounting.json",
        {
            "maximum_temperature_change_K": float(abs(null_new - null).max()),
            "signed_heat_change_J": RHO_CP * float(np.sum(h * (null_new - null))),
            "initial_absolute_heat_J": RHO_CP * float(np.sum(h * abs(null))),
            "actual_solver_info": null_info,
            "production_gate": "The existing production relative-work rejection is retained separately in controlled/A5_A6_boundaries_constants.json; no weakened threshold.",
        },
    )
    grid = ring(128)
    warm = profile(128)
    signed = warm - np.roll(warm, 64, axis=1)

    def boundary(time):
        return (np.zeros(1), np.zeros(1), np.zeros(128), np.zeros(128))

    result, b = grid.advance(signed, 360 * 86400.0, boundary, "muscl", cfl=0.25)
    change = RHO_CP * float(np.sum(grid.volume * (result - signed)))
    scale = RHO_CP * float(np.sum(grid.volume * abs(signed)))
    assert abs(change) / scale < 1e-12
    write_json(
        folder / "closed_signed_zero_content.json",
        {
            "initial_signed_heat_J": RHO_CP * float(np.sum(grid.volume * signed)),
            "final_signed_heat_J": RHO_CP * float(np.sum(grid.volume * result)),
            "signed_change_J": change,
            "initial_absolute_heat_J": scale,
            "relative_to_absolute_content": abs(change) / scale,
            "actual_ledger": b,
            "normalization": "Absolute anomaly content rather than nearly zero signed total",
        },
    )
    depth, g = synthetic_geometry([2.0, 2.0], 0.0)
    data = {
        "H": depth,
        "area": np.ones_like(depth),
        "active": np.ones_like(depth, bool),
    }
    grid = ProbeGrid.idealized(
        depth, np.ones_like(depth, bool), np.array([[1.0, 0.0]]), np.zeros_like(depth)
    )
    s = DiffusionStepper(
        g,
        depth,
        data["area"],
        1025,
        3990,
        0.0,
        additional_rate=np.maximum(grid.divergence, 0).reshape(depth.shape) / depth,
        rtol=1e-14,
        method="crank_nicolson",
    )
    state = np.array([[1.0, 0.0]])
    rows = []
    for k in range(41):
        t = k * 0.1
        expected = np.array([[1.0, 1 - np.exp(-t / 2)]])
        rows.append(
            {
                "seconds": t,
                "gradient_numerical_heat_J": RHO_CP * float(np.sum(depth * state)),
                "gradient_exact_heat_J": RHO_CP * 2 * (2 - np.exp(-t / 2)),
                "maximum_exact_error_K": float(abs(state - expected).max()),
            }
        )
        if k < 40:
            state, _, _ = process_interval(data, grid, s, state, 0.1, paired=False)
    write_csv(folder / "closed_divergent_gradient_kernel.csv", rows)
    context = load_context(root)
    identities = []
    for h, item in context["hemispheres"].items():
        grid = item["grid"]
        t = item["baseline"].sst_anomaly.values[0].ravel()[grid.active]
        q = grid.reconstructed_faces(t, (np.zeros(grid.open.sum()),))
        internal = ~grid.open
        cell = np.bincount(
            grid.left[internal],
            weights=grid.flux[internal] * q[internal],
            minlength=len(t),
        ) - np.bincount(
            grid.right[internal],
            weights=grid.flux[internal] * q[internal],
            minlength=len(t),
        )
        residual = float(cell.sum())
        scale = max(float(abs(grid.flux[internal] * q[internal]).sum()), 1.0)
        assert abs(residual) / scale < 1e-12
        identities.append(
            {
                "hemisphere": h,
                "independent_cell_assembled_shared_flux_residual_K_m3_s": residual,
                "residual_W": residual * RHO_CP,
                "relative_to_absolute_face_transport": abs(residual) / scale,
                "method": "Independently accumulate outgoing/incoming internal face fluxes into cell bins, then sum cell totals. Replaces reliance on equal summed-face arrays in initial coverage diagnostic; no simulation changed.",
            }
        )
    write_json(folder / "independent_shared_face_cancellation.json", identities)
    return folder
