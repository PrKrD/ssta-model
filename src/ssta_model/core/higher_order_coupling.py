"""Explicit opt-in split compositions, retaining physical operators and clocks."""

import numpy as np

from ssta_model.physics.advection import require_state
from ssta_model.physics.paired_exchange import verify_pair

from .coupling import supported_heating
from .preview import MonthlyInflow

SCHEMES = {
    "a": ("backward_euler", "BAB"),
    "a2": ("backward_euler", "ABA"),
    "b": ("crank_nicolson", "BA"),
    "c1": ("crank_nicolson", "BAB"),
    "c2": ("crank_nicolson", "ABA"),
}


def schedule(order, delta, offset):
    """Both operators advance delta; their physical clocks are not concatenated."""
    if order == "BA":
        return [("B", delta, offset), ("A", delta, offset)]
    if order == "BAB":
        return [
            ("B", delta / 2, offset),
            ("A", delta, offset),
            ("B", delta / 2, offset + delta / 2),
        ]
    if order == "ABA":
        return [
            ("A", delta / 2, offset),
            ("B", delta, offset),
            ("A", delta / 2, offset + delta / 2),
        ]
    raise ValueError("Unknown split composition")


def advance_month(
    data,
    stepper,
    grid,
    initial,
    atmospheric,
    month,
    previous,
    following,
    *,
    scheme,
    max_days,
    ekman,
    stages=None,
    advection_diagnostics=None,
    stop_seconds=None,
    start_seconds=0.0,
    prescribed_sources=None,
    transport=None,
    exchange=None,
    evaluation=None,
):
    """Full implicit stage ledgers, with stage-average CN thermodynamic work.

    This entry point is deliberately separate from the original default path.
    It accepts no historical tendency, changed geometry or numerical clipping.
    Optional start/stop seconds select completed endpoints of the original
    month's schedule. They never shorten its calendar or boundary clock; source
    energy and integrated heat guards cover exactly the accepted duration.
    """
    method, order = SCHEMES[scheme]
    if stepper.method != method:
        raise ValueError("Implicit method differs from split scheme")
    if not np.isfinite(max_days) or max_days <= 0:
        raise ValueError("Maximum coupling interval must be positive")
    valid = data["active"]
    area = data["area"]
    volume = area[valid] * data["H"][valid]
    rho_cp = stepper.rho_cp
    month = np.datetime64(month, "M")
    start = month.astype("datetime64[s]")
    end = (month + 1).astype("datetime64[s]")
    duration = float((end - start) / np.timedelta64(1, "s"))
    pieces = int(np.ceil(duration / (max_days * 86400)))
    delta = duration / pieces
    completed = pieces
    if stop_seconds is not None:
        if not np.isfinite(stop_seconds) or not 0 < stop_seconds <= duration:
            raise ValueError("Stop must be within the original calendar month")
        completed = int(round(stop_seconds / delta))
        if completed < 1 or not np.isclose(
            completed * delta, stop_seconds, rtol=0, atol=1e-6
        ):
            raise ValueError("Stop must be a completed calendar coupling endpoint")
    first = int(round(start_seconds / delta)) if np.isfinite(start_seconds) else -1
    if (
        first < 0
        or first >= completed
        or not np.isclose(first * delta, start_seconds, rtol=0, atol=1e-6)
    ):
        raise ValueError("Start must be a completed earlier calendar coupling endpoint")
    accepted_duration = (
        (completed - first) * delta if stop_seconds is not None or first else duration
    )
    q, _ = supported_heating(
        ekman, valid, data.get("ekman_mean_gradient_support_fraction")
    )
    forcing = atmospheric + q
    extras = {} if prescribed_sources is None else prescribed_sources
    for name, field in extras.items():
        field = np.asarray(field, float)
        if (
            not isinstance(name, str)
            or not name
            or field.shape != atmospheric.shape
            or not np.isfinite(field[valid]).all()
        ):
            raise ValueError("Named finite active prescribed heat fluxes required")
        forcing = forcing + np.where(valid, field, 0.0)
    require_state(initial, valid.shape)
    if not np.isfinite(initial[valid]).all():
        raise ValueError("Nonfinite active initial state")
    if transport is None:
        transport = "control" if grid is None else "paired"
    if transport == "paired":
        if grid is None or not hasattr(grid, "verify_transport"):
            raise ValueError("Paired transport requires a masked graph")
        verify_pair(data, stepper, grid, exchange)
    elif transport == "control":
        stepper.check_operator()
        if (
            grid is not None
            or stepper.additional_rate is not None
            or exchange is not None
        ):
            raise ValueError("Thermal control cannot use transport or exchange")
    elif transport == "isolated":
        # No unverified joint MUSCL + replacement route. Non-MUSCL manufactured
        # operators and stand-alone thermal column tests are not physical pairs.
        if exchange is not None or (
            grid is not None
            and hasattr(grid, "verify_transport")
            and (stepper.additional_rate is not None or "core" in data)
        ):
            raise ValueError("Cannot bypass paired transport")
    else:
        raise ValueError("Unknown transport intent")
    state = initial.copy()
    inflow = (
        None
        if grid is None
        else MonthlyInflow(grid, previous, following, diagnostics=advection_diagnostics)
    )
    rates = stepper.additional_rate
    energy = {
        key: 0.0
        for key in [
            "atmospheric_forcing_J",
            "ekman_mean_gradient_J",
            "air_sea_damping_J",
            "horizontal_diffusion_J",
            "obduction_damping_J",
            "horizontal_advective_flux_J",
            "advection_divergence_correction_J",
        ]
    }
    if any(name + "_J" in energy for name in extras):
        raise ValueError("Prescribed-source name collides with existing heat ledger")
    energy.update({name + "_J": 0.0 for name in extras})
    adv = []
    iterations = 0
    maximum_residual = relative_residual = 0.0
    implicit_stages = 0
    max_iterations = 0
    compose = getattr(evaluation, "experimental_schedule", schedule)
    reuse = getattr(stepper, "reuse_stage", False)
    source_power = {}

    def power(name, field):
        # Only the opt-in fixed forcing service can reuse a monthly sum.
        if not reuse:
            return float(np.sum(area[valid] * field[valid]))
        if name not in source_power:
            source_power[name] = float(np.sum(area[valid] * field[valid]))
        return source_power[name]

    for k in range(first, completed):
        for kind, dt, offset in compose(order, delta, k * delta):
            old = state
            if kind == "B":
                state, info = stepper.step(old, forcing, dt)
                average = stepper.ledger_temperature(old, state)
                g = stepper.geometry
                pooled = g.reduce(average, stepper.native_mass) / g.mass
                ledger = {
                    "atmospheric_forcing_J": dt
                    * power("atmospheric_forcing_J", atmospheric),
                    "ekman_mean_gradient_J": dt * power("ekman_mean_gradient_J", q),
                    "air_sea_damping_J": -dt
                    * float(np.sum(area[valid] * stepper.gamma * average[valid])),
                    "horizontal_diffusion_J": -rho_cp
                    * dt
                    * float(g.exchange(pooled).sum()),
                    "obduction_damping_J": 0.0
                    if rates is None
                    else -rho_cp
                    * dt
                    * float(np.sum(volume * rates[valid] * average[valid])),
                }
                ledger.update(
                    {
                        name + "_J": dt * power(name + "_J", field)
                        for name, field in extras.items()
                    }
                )
                implicit_stages += 1
                iterations += info["solver_iterations"]
                max_iterations = max(max_iterations, info["solver_iterations"])
                maximum_residual = max(
                    maximum_residual, info["maximum_budget_residual_w_m2"]
                )
                relative_residual = max(
                    relative_residual, info["solver_relative_residual"]
                )
            elif inflow is not None:
                state, info = inflow.substep(
                    old,
                    month,
                    start,
                    end,
                    dt,
                    offset=offset,
                    month_duration=duration,
                    final=k == pieces - 1,
                )
                adv.append(info)
                ledger = {
                    "horizontal_advective_flux_J": -rho_cp
                    * info["advection_external_outward_K_m3"],
                    "advection_divergence_correction_J": rho_cp
                    * info["advection_divergence_correction_K_m3"],
                }
            else:
                continue
            active_state = state[valid]
            delta_state = active_state - old[valid]
            change = rho_cp * float(np.sum(volume * delta_state))
            residual = change - sum(ledger.values())
            magnitude = abs(delta_state) if reuse else abs(state[valid] - old[valid])
            scale = max(
                abs(change),
                sum(abs(v) for v in ledger.values()),
                rho_cp * float(np.sum(volume * magnitude)),
                1.0,
            )
            if evaluation is not None:
                evaluation.stage(
                    kind, active_state if reuse else state[valid], abs(residual) / scale
                )
            if not np.isfinite(active_state if reuse else state[valid]).all() or (
                (evaluation is None or kind != "B") and abs(residual) / scale > 1e-10
            ):
                raise RuntimeError(
                    f"Split {kind} stage heat budget failed: {abs(residual) / scale:.6g}"
                )
            for key, value in ledger.items():
                energy[key] += value
            if stages is not None:
                stages.append(
                    {
                        "month": str(month),
                        "coupling_index": k + 1,
                        "operator": kind,
                        "dt_seconds": dt,
                        "physical_offset_seconds": offset,
                        "heat_content_change_J": change,
                        "relative_budget_residual": abs(residual) / scale,
                        "temperature_quadrature": "actual SSP-RK2 stages"
                        if kind == "A"
                        else "endpoint"
                        if method == "backward_euler"
                        else "reduced old/new average",
                        **ledger,
                    }
                )
    change = rho_cp * float(np.sum(volume * (state[valid] - initial[valid])))
    residual = change - sum(energy.values())
    physical_source = sum(
        energy[k]
        for k in [
            "atmospheric_forcing_J",
            "ekman_mean_gradient_J",
            "air_sea_damping_J",
            "obduction_damping_J",
        ]
    ) + sum(energy[name + "_J"] for name in extras)
    scale = max(
        abs(change),
        abs(physical_source),
        abs(energy["horizontal_advective_flux_J"]),
        abs(energy["advection_divergence_correction_J"]),
        rho_cp * float(np.sum(volume * abs(state[valid] - initial[valid]))),
        1.0,
    )
    relative = abs(residual) / scale
    if evaluation is not None:
        evaluation.month(relative)
    elif relative > 1e-8:
        raise RuntimeError("Split coupled monthly heat budget failed")
    # Independent prescribed-energy check; split implicit halves must not double it.
    for key, field in [
        ("atmospheric_forcing_J", atmospheric),
        ("ekman_mean_gradient_J", q),
    ] + [(name + "_J", field) for name, field in extras.items()]:
        exact = accepted_duration * float(np.sum(area[valid] * field[valid]))
        normal = max(
            accepted_duration * float(np.sum(abs(area[valid] * field[valid]))), 1.0
        )
        if abs(energy[key] - exact) / normal > 1e-12:
            raise RuntimeError("Split prescribed-source energy or calendar differs")
    budget = {
        **energy,
        "month": str(month),
        "heat_content_change_J": change,
        "heat_budget_residual_J": residual,
        "whole_step_relative_budget": relative,
        "coupling_pieces": completed - first,
        "coupling_dt_seconds": delta,
        "implicit_stages": implicit_stages,
        "solver_iterations": iterations,
        "maximum_substep_solver_iterations": max_iterations,
        "maximum_budget_residual_w_m2": maximum_residual,
        "solver_relative_residual": relative_residual,
        "advection_substeps": sum(v["advection_substeps"] for v in adv),
        "advection_max_absolute_face_CFL": max(
            (v["advection_max_absolute_face_CFL"] for v in adv), default=0.0
        ),
        "advection_relative_budget_residual": max(
            (v["advection_relative_budget_residual"] for v in adv), default=0.0
        ),
    }
    if stop_seconds is not None or first:
        budget.update(
            integrated_start_seconds=start_seconds,
            calendar_duration_seconds=duration,
            integrated_duration_seconds=accepted_duration,
            calendar_coupling_pieces=pieces,
        )
    return state, budget
