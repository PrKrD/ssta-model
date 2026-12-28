"""Array-only preview coupling; reuse the research diffusion and MUSCL kernels."""

from dataclasses import replace

import numpy as np

from ssta_model.physics.advection import require_state
from ssta_model.physics.paired_exchange import verify_pair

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


ADVECTION_CFL = 0.25


class MonthlyInflow:
    """One matched monthly control pair, interpolated at physical RK stage times."""

    def __init__(self, grid, previous, following, *, diagnostics=None):
        if hasattr(grid, "shape"):
            for endpoint in (previous, following):
                require_state(endpoint, grid.shape)
        self.grid = grid
        self.diagnostics = diagnostics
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

        if self.diagnostics is not None:
            from time import perf_counter

            started = perf_counter()
        new, info = self.grid.step(state, duration, boundary, cfl=ADVECTION_CFL)
        if self.diagnostics is not None:
            self.diagnostics(
                {
                    **info,
                    "wall_seconds": perf_counter() - started,
                    "coupling_dt_seconds": duration,
                    "offset_seconds": offset,
                }
            )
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
    paired_exchange=None,
    prescribed_transport=None,
    prescribed_support=None,
    historical_advection_weight=None,
    advection_diagnostics=None,
):
    if getattr(stepper, "method", "backward_euler") != "backward_euler":
        raise ValueError(
            "Crank–Nicolson requires the explicit stage-average coupling path"
        )
    if (
        grid is not None
        and stepper.additional_rate is not None
        and paired_exchange is None
    ):
        raise ValueError(
            "Combined horizontal advection and obduction requires verified paired exchange"
        )
    if paired_exchange is not None:
        support = paired_exchange["supported"]
        expected = np.where(support, paired_exchange["lambda"], 0.0)
        if stepper.additional_rate is None or not np.array_equal(
            expected, stepper.additional_rate
        ):
            raise ValueError("Implicit exchange differs from paired face divergence")
        if grid is not None and not np.array_equal(
            grid.divergence, paired_exchange["divergence_m3_s"].ravel()[grid.active]
        ):
            raise ValueError("Advection and vertical exchange use different faces")
    require_state(state, data["active"].shape)
    if not np.isfinite(state[data["active"]]).all():
        raise ValueError("Nonfinite active initial state")
    if paired_exchange is not None and grid is not None:
        verify_pair(data, stepper, grid, paired_exchange)
    month = np.datetime64(month, "M")
    start = month.astype("datetime64[s]")
    end = (month + 1).astype("datetime64[s]")
    duration = float((end - start) / np.timedelta64(1, "s"))
    transport_grid = grid
    if historical_advection_weight is not None:
        alpha = historical_advection_weight
        if (
            type(alpha) not in (int, float)
            or not np.isfinite(alpha)
            or not 0 <= alpha <= 1
        ):
            raise ValueError("Historical advection weight must be between zero and one")
        if paired_exchange is None:
            raise ValueError("Blending requires unchanged paired prognostic obduction")
        sources = prescribed_transport or {}
        if (
            "obduction" in sources
            or (alpha == 0 and "advection" in sources)
            or (alpha > 0 and "advection" not in sources)
        ):
            raise ValueError("Blended source configuration differs from alpha")
        if alpha == 1:
            transport_grid = None
        elif grid is None:
            raise ValueError(
                "Blending retains prognostic advection for alpha below one"
            )
        elif alpha > 0:
            from .weighted_advection import WeightedAdvection

            transport_grid = WeightedAdvection(grid, 1 - alpha)
    inflow = (
        None
        if transport_grid is None
        else MonthlyInflow(
            transport_grid, previous, following, diagnostics=advection_diagnostics
        )
    )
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
        ekman_support_fraction=data.get("ekman_mean_gradient_support_fraction"),
        prescribed_transport=prescribed_transport,
        prescribed_support=prescribed_support,
        historical_advection_weight=historical_advection_weight,
    )
    if not np.isfinite(new[data["active"]]).all():
        raise RuntimeError("Nonfinite active preview SST")
    if paired_exchange is not None:
        support = paired_exchange["supported"]
        boundary = paired_exchange["boundary_adjacent"]
        budget.update(
            paired_up_volume_m3=duration * float(np.nansum(paired_exchange["up_m3_s"])),
            paired_down_volume_m3=duration
            * float(np.nansum(paired_exchange["down_m3_s"])),
            paired_horizontal_outward_volume_m3=duration
            * float(np.nansum(paired_exchange["divergence_m3_s"])),
            paired_open_volume_residual_m3=duration
            * paired_exchange["volume_balance_residual_m3_s"],
            paired_supported_area_m2=float(data["area"][support].sum()),
            paired_boundary_adjacent_area_m2=float(data["area"][boundary].sum()),
            paired_boundary_up_volume_m3=duration
            * float(np.nansum(paired_exchange["up_m3_s"][boundary])),
        )
    if historical_advection_weight is not None:
        budget.update(
            historical_advection_weight=float(historical_advection_weight),
            weighted_prognostic_advection_J=budget["horizontal_advective_flux_J"]
            + budget["advection_divergence_correction_J"],
            weighted_historical_advection_J=budget.get("prescribed_advection_J", 0.0),
        )
    return new, {**solver, **budget}
