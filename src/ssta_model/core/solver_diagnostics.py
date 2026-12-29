"""Optional scalar residual diagnostics on actual reduced diffusion DOFs."""

import numpy as np


def weighted_percentiles(value, area, quantiles=(95, 99)):
    order = np.argsort(value)
    v, w = np.asarray(value)[order], np.asarray(area)[order]
    return np.interp(np.asarray(quantiles) / 100, (np.cumsum(w) - 0.5 * w) / w.sum(), v)


def solver_record(stepper, matrix, rhs, x, old, new, source, physical, dt):
    """r=b-Bx; physical residual E=-rho*cp*r up to evaluation roundoff.

    B=diag(1/A) K diag(1/A), x=A*Theta. Independent face differences
    define E; a fresh sparse matvec defines r. No solver residual is assumed.
    """
    g = stepper.geometry
    r = rhs - matrix @ x
    rhs_norm = float(np.linalg.norm(rhs))
    absolute = float(np.linalg.norm(r))
    magnitude = abs(physical)
    j = int(np.argmax(magnitude))
    members = g.active[g.mapping == j]
    p95 = p99 = None
    if getattr(getattr(stepper, "diagnostics", None), "report_percentiles", True):
        p95, p99 = map(float, weighted_percentiles(magnitude, g.area))
    diagonal = matrix.diagonal()
    rate = (
        0.0
        if stepper.additional_rate is None
        else float(stepper.additional_mass_rate[j] / g.mass[j])
    )
    return {
        "dt_seconds": float(dt),
        "rhs_norm": rhs_norm,
        "true_algebraic_residual_norm": absolute,
        "true_algebraic_relative_residual": absolute / rhs_norm
        if rhs_norm
        else absolute,
        "physical_maximum_W_m2": float(magnitude[j]),
        "physical_area_rms_W_m2": float(
            np.sqrt(np.average(physical**2, weights=g.area))
        ),
        "physical_p95_W_m2": p95,
        "physical_p99_W_m2": p99,
        "conversion_roundoff_maximum_W_m2": float(
            abs(physical + stepper.rho_cp * r).max()
        ),
        "maximum_dof": j,
        "representative_native_index": int(members[0]),
        "native_members": len(members),
        "maximum_signed_residual_W_m2": float(physical[j]),
        "local_area_m2": float(g.area[j]),
        "local_volume_m3": float(g.mass[j]),
        "local_effective_H_m": float(g.mass[j] / g.area[j]),
        "local_old_K": float(old[j]),
        "local_new_K": float(new[j]),
        "local_forcing_W_m2": float(stepper.rho_cp * source[j] / g.area[j]),
        "local_gamma_W_m2_K": float(stepper.gamma),
        "local_obduction_rate_s_1": rate,
        "scaled_diagonal_min": float(diagonal.min()),
        "scaled_diagonal_max": float(diagonal.max()),
        "local_scaled_diagonal": float(diagonal[j]),
        "area_scaling_min_m_minus2": float(1 / g.area.max()),
        "area_scaling_max_m_minus2": float(1 / g.area.min()),
        "preconditioner": "unchanged sparse longitude-line block Jacobi LU",
    }
