"""Array-only preview coupling; reuse the research diffusion and MUSCL kernels."""

from dataclasses import replace

import numpy as np

from .coupling import refined_month
from .diffusion import DiffusionStepper


def diffusion_stepper(geometry, data, gamma, kappa, obduction_rate=None):
    scaled = replace(
        geometry,
        matrix=geometry.matrix * kappa,
        line_matrix=geometry.line_matrix * kappa,
        conductance=geometry.conductance * kappa,
    )
    return DiffusionStepper(
        scaled,
        data["H"],
        data["area"],
        1025,
        3990,
        gamma,
        additional_rate=obduction_rate,
    )


class MonthlyInflow:
    """One matched monthly control pair, interpolated at physical RK stage times."""

    def __init__(self, grid, previous, following):
        self.grid = grid
        left, right = grid.native_left[grid.open], grid.native_right[grid.open]
        self.before = 0.5 * (previous.ravel()[left] + previous.ravel()[right])
        self.after = 0.5 * (following.ravel()[left] + following.ravel()[right])

    def substep(
        self, state, month, start, end, duration, *, offset, month_duration, final
    ):
        def boundary(seconds):
            fraction = (offset + seconds) / month_duration
            if not 0 <= fraction <= 1 + 1e-12:
                raise ValueError("Boundary extrapolation forbidden")
            return ((1 - fraction) * self.before + fraction * self.after,)

        new, info = self.grid.step(state, duration, boundary, cfl=0.25)
        if info["relative_budget_residual"] > 1e-10:
            raise RuntimeError("Preview advection budget failed")
        return new, {"advection_" + key: value for key, value in info.items()}


def advance_month(
    data,
    stepper,
    grid,
    state,
    forcing,
    month,
    gamma,
    previous=None,
    following=None,
    *,
    max_days=7,
    ekman_mean_gradient=None,
):
    if grid is not None and stepper.additional_rate is not None:
        raise ValueError("Combined horizontal advection and obduction is not supported")
    month = np.datetime64(month, "M")
    start = month.astype("datetime64[s]")
    end = (month + 1).astype("datetime64[s]")
    duration = float((end - start) / np.timedelta64(1, "s"))
    inflow = None if grid is None else MonthlyInflow(grid, previous, following)
    new, solver, budget = refined_month(
        state,
        forcing,
        data["H"],
        data["active"],
        data["area"],
        duration,
        {"rho_kg_m3": 1025.0, "cp_j_kg_k": 3990.0},
        gamma,
        stepper,
        inflow,
        month,
        start,
        end,
        max_days,
        False,
        ekman_mean_gradient=ekman_mean_gradient,
    )
    if not np.isfinite(new[data["active"]]).all():
        raise RuntimeError("Nonfinite active preview SST")
    return new, {**solver, **budget}
