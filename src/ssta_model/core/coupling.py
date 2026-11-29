"""Shorter Lie-coupling intervals using the existing physical update unchanged."""

import numpy as np

from .integration import backward_euler


def refined_month(
    temperature,
    forcing,
    depth,
    valid,
    area,
    duration,
    parameters,
    gamma,
    diffusion,
    advection,
    month,
    start,
    end,
    max_days,
    reverse,
):
    pieces = int(np.ceil(duration / (max_days * 86400)))
    delta = duration / pieces
    state = temperature.copy()
    rho_cp = parameters["rho_kg_m3"] * parameters["cp_j_kg_k"]
    volume = area[valid] * depth[valid]
    physical_source = 0.0
    records = []
    iterations = 0
    maximum_residual = relative_residual = 0.0
    max_iterations = 0
    for k in range(pieces):

        def transport(current):
            if advection is None:
                return current
            new, info = advection.substep(
                current,
                month,
                start,
                end,
                delta,
                offset=k * delta,
                month_duration=duration,
                final=k == pieces - 1,
            )
            records.append(info)
            return new

        if reverse:
            state = transport(state)
        if diffusion is not None:
            state, info = diffusion.step(state, forcing, delta)
            maximum_residual = max(
                maximum_residual, info["maximum_budget_residual_w_m2"]
            )
            relative_residual = max(relative_residual, info["solver_relative_residual"])
            iterations += info["solver_iterations"]
            max_iterations = max(max_iterations, info["solver_iterations"])
        else:
            state = backward_euler(
                state,
                forcing,
                depth,
                valid,
                delta,
                parameters["rho_kg_m3"],
                parameters["cp_j_kg_k"],
                gamma,
            )
        physical_source += delta * float(
            np.sum(area[valid] * (forcing[valid] - gamma * state[valid]) / rho_cp)
        )
        if not reverse:
            state = transport(state)
    summed = [
        "external_outward_K_m3",
        "divergence_correction_K_m3",
        "content_change_K_m3",
    ]
    diagnostics = {
        "advection_" + key: sum(r["advection_" + key] for r in records)
        for key in summed
    }
    diagnostics["advection_substeps"] = sum(r["advection_substeps"] for r in records)
    for key in ["max_inward_CFL", "max_absolute_face_CFL", "relative_budget_residual"]:
        diagnostics["advection_" + key] = max(
            (r["advection_" + key] for r in records), default=0.0
        )
    change = float(np.sum(volume * (state[valid] - temperature[valid])))
    external = diagnostics["advection_external_outward_K_m3"]
    correction = diagnostics["advection_divergence_correction_K_m3"]
    residual = change - physical_source + external - correction
    scale = max(
        abs(change),
        abs(physical_source),
        abs(external),
        abs(correction),
        float(np.sum(volume * abs(state[valid] - temperature[valid]))),
        1.0,
    )
    relative = abs(residual) / scale
    if relative > 1e-8:
        raise RuntimeError("Refined coupled monthly budget failed")
    diagnostics.update(
        coupling_pieces=pieces,
        coupling_dt_seconds=delta,
        whole_step_relative_budget=relative,
        whole_step_budget_residual_K_m3=residual,
        whole_step_budget_scale_K_m3=scale,
        physical_source_K_m3=physical_source,
        content_change_K_m3=change,
        maximum_substep_solver_iterations=max_iterations,
    )
    return (
        state,
        {
            "maximum_budget_residual_w_m2": maximum_residual,
            "solver_relative_residual": relative_residual,
            "solver_iterations": iterations,
        },
        diagnostics,
    )
