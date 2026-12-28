"""Shorter Lie-coupling intervals using the existing physical update unchanged."""

import numpy as np

from ssta_model.physics.advection import require_state

from .integration import backward_euler


def supported_heating(values, active, fraction=None):
    """Effective W/m² on full active area; zero fraction is explicit omission."""
    q = np.asarray(values, float)
    if q.shape != active.shape or np.isinf(q).any():
        raise ValueError("Invalid Ekman mean-gradient heating")
    required = active
    if fraction is not None:
        f = np.asarray(fraction)
        if (
            f.shape != active.shape
            or not np.isfinite(f[active]).all()
            or np.any((f[active] < 0) | (f[active] > 1))
        ):
            raise ValueError("Invalid Ekman support fraction")
        required = active & (f > 0)
    if not np.isfinite(q[required]).all():
        raise ValueError("Missing required Ekman mean-gradient heating")
    return np.where(required, q, 0.0), required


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
    *,
    ekman_mean_gradient=None,
    ekman_support_fraction=None,
    prescribed_transport=None,
    prescribed_support=None,
    historical_advection_weight=None,
):
    require_state(temperature, valid.shape)
    if not np.isfinite(temperature[valid]).all():
        raise ValueError("Nonfinite active temperature")
    pieces = int(np.ceil(duration / (max_days * 86400)))
    delta = duration / pieces
    state = temperature.copy()
    rho_cp = parameters["rho_kg_m3"] * parameters["cp_j_kg_k"]
    volume = area[valid] * depth[valid]
    atmospheric = forcing
    if ekman_mean_gradient is not None:
        q, support = supported_heating(
            ekman_mean_gradient, valid, ekman_support_fraction
        )
        forcing = forcing.copy()
        forcing[support] += q[support]
    prescribed_fluxes = {}
    if prescribed_transport:
        mask = np.asarray(prescribed_support, bool)
        if mask.shape != valid.shape or np.any(mask & ~valid):
            raise ValueError("Prescribed transport support differs from active domain")
        forcing = forcing.copy()
        for name, tendency in prescribed_transport.items():
            if name not in ("advection", "obduction"):
                raise ValueError("Unknown prescribed transport process")
            tendency = np.asarray(tendency, float)
            if tendency.shape != valid.shape or not np.isfinite(tendency[mask]).all():
                raise ValueError("Missing prescribed tendency within transport support")
            if name == "advection" and advection is not None:
                alpha = historical_advection_weight
                if (
                    alpha is None
                    or not 0 < alpha < 1
                    or getattr(advection.grid, "tendency_weight", None) != 1 - alpha
                ):
                    raise ValueError(
                        "Prescribed advection must replace prognostic advection unless explicitly blended"
                    )
            if (
                name == "obduction"
                and getattr(diffusion, "additional_rate", None) is not None
            ):
                raise ValueError(
                    "Prescribed obduction must replace prognostic relaxation"
                )
            flux = np.zeros_like(forcing)
            flux[mask] = rho_cp * depth[mask] * tendency[mask]
            forcing[mask] += flux[mask]
            prescribed_fluxes[name] = flux
    physical_source = 0.0
    records = []
    iterations = 0
    maximum_residual = relative_residual = 0.0
    max_iterations = 0
    obduction = getattr(diffusion, "additional_rate", None)
    heat_terms = {
        name: 0.0
        for name in [
            "atmospheric_forcing_J",
            "ekman_mean_gradient_J",
            "air_sea_damping_J",
            "horizontal_diffusion_J",
            "obduction_damping_J",
        ]
    }
    for name in prescribed_fluxes:
        heat_terms[f"prescribed_{name}_J"] = 0.0
    obduction_warm = obduction_cold = 0.0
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
        if obduction is not None:
            removal = delta * float(np.sum(volume * obduction[valid] * state[valid]))
            physical_source -= removal
        heat_terms["atmospheric_forcing_J"] += delta * float(
            np.sum(area[valid] * atmospheric[valid])
        )
        heat_terms["air_sea_damping_J"] -= delta * float(
            np.sum(area[valid] * gamma * state[valid])
        )
        for name, flux in prescribed_fluxes.items():
            heat_terms[f"prescribed_{name}_J"] += delta * float(
                np.sum(area[valid] * flux[valid])
            )
        if ekman_mean_gradient is not None:
            heat_terms["ekman_mean_gradient_J"] += delta * float(
                np.sum(area[support] * q[support])
            )
        if obduction is not None:
            heat_terms["obduction_damping_J"] -= rho_cp * removal
            obduction_warm -= (
                rho_cp
                * delta
                * float(np.sum(volume * obduction[valid] * np.maximum(state[valid], 0)))
            )
            obduction_cold -= (
                rho_cp
                * delta
                * float(np.sum(volume * obduction[valid] * np.minimum(state[valid], 0)))
            )
        if diffusion is not None:
            g = diffusion.geometry
            pooled = g.reduce(state, diffusion.native_mass) / g.mass
            heat_terms["horizontal_diffusion_J"] -= (
                rho_cp * delta * float(np.sum(g.exchange(pooled)))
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
    diagnostics.update(heat_terms)
    diagnostics["horizontal_advective_flux_J"] = -rho_cp * external
    diagnostics["advection_external_outward_J"] = rho_cp * external
    diagnostics["advection_divergence_correction_J"] = rho_cp * correction
    diagnostics["heat_content_change_J"] = rho_cp * change
    diagnostics["heat_budget_residual_J"] = (
        rho_cp * change - sum(heat_terms.values()) + rho_cp * (external - correction)
    )
    diagnostics["obduction_warm_anomaly_removal_J"] = obduction_warm
    diagnostics["obduction_cold_anomaly_relaxation_J"] = obduction_cold
    return (
        state,
        {
            "maximum_budget_residual_w_m2": maximum_residual,
            "solver_relative_residual": relative_residual,
            "solver_iterations": iterations,
        },
        diagnostics,
    )
