"""Opt-in reporting services on admitted fixed-H CN/ABA control and B0 runners.

The caller supplies the numerical policy and owns output. Compact services
take exclusive ownership of a fresh runner, including its workspace and solver.
"""

from enum import Enum
from time import perf_counter

import numpy as np

from ssta_model.core.coupling import supported_heating
from ssta_model.core.higher_order_coupling import advance_month, schedule
from ssta_model.core.preview import MonthlyInflow
from ssta_model.monthly_diagnostics import ProbeGrid
from ssta_model.physics.advection import require_state
from ssta_model.physics.masked_advection import MaskedMUSCL
from ssta_model.physics.paired_exchange import verify_pair


class Service(str, Enum):
    VERIFICATION = "verification"
    SCIENTIFIC = "scientific"
    INTERACTIVE = "interactive"


def configure(runner, service):
    """Select observers before installing any specialised numerical kernels."""
    service = Service(service)
    if runner.s.systems or hasattr(runner, "service"):
        raise ValueError("Select once before first solve")
    runner.service = service
    if service is Service.VERIFICATION:
        return
    runner.s.diagnostics = None
    if not runner.control:
        data = runner.data
        cls = ScalarGrid if service is Service.SCIENTIFIC else MaskedMUSCL
        grid = cls(
            data["area"] * data["H"],
            data["core"],
            data["east"],
            data["south"],
            kernel=runner.grid.kernel,
            connectivity=runner.grid.connectivity,
        )
        if grid.kernel is not None:
            # The strict Stream RHS needs both directional bins even without a ledger.
            grid._bins = np.empty(2 * len(grid.active))
        runner.grid = grid


class ScalarGrid(ProbeGrid):
    """Borrow actual RK face values; no cell ledger or repeated reconstruction."""

    def _observe_faces(self, t, faces, info):
        if not hasattr(self, "positive"):
            self.positive = np.maximum(self.divergence, 0)
            self.negative = np.maximum(-self.divergence, 0)
            self.out = np.maximum(self.outward, 0)
            self.incoming_flux = np.maximum(-self.outward, 0)
            self.openings = np.flatnonzero(self.open)
        q = faces[self.openings]
        self.samples.append(
            (self.positive @ t, self.negative @ t, self.out @ q, self.incoming_flux @ q)
        )

    def step(self, *args, **kwargs):
        self.samples = []
        new, info = MaskedMUSCL.step(self, *args, **kwargs)
        totals = 0.5 * info["dt_seconds"] * np.sum(self.samples, axis=0)
        if not np.isfinite(totals).all():
            raise RuntimeError("Invalid RK quadrature")
        self.accumulated += totals
        return new, info


def check_solve(s, info):
    # With no SolverSink there is no rejected record to inspect. Enforce
    # the physical guards on every solve, not just the evaluation runaway bound.
    if not (
        0 <= info["solver_relative_residual"] <= s.relative_limit
        and 0 <= info["maximum_budget_residual_w_m2"] <= s.budget_limit
    ):
        raise RuntimeError("Thermal residual outside physical limits")


class Thermal:
    """Supply the admitted solver to the shared coupling loop."""

    reuse_stage = True

    def __init__(self, runner, solver):
        if not 0 < solver.experimental_cfl <= 0.5:
            raise ValueError("Unqualified CFL")
        self.s = runner.s
        self.solver = solver
        self.seconds = self.linear = 0.0
        self.count = 0

    def __getattr__(self, key):
        return getattr(self.s, key)

    def step(self, old, forcing, dt):
        start = perf_counter()
        state, info = self.s.step(old, forcing, dt, evaluation=self.solver)
        check_solve(self.s, info)
        self.seconds += perf_counter() - start
        self.linear += getattr(self.solver, "elapsed", 0.0)
        self.count += 1
        return state, info


def inputs(r, index, initial, previous, following):
    if (
        not 1 <= index < len(r.months)
        or r.s.method != "crank_nicolson"
        or not 0 < r.days <= 1
    ):
        raise ValueError("Invalid interval or thermal method")
    if r.days != r.case.days or r.s.gamma != r.case.gamma or r.s.rtol != r.case.cg_rtol:
        raise ValueError("Changed admitted configuration")
    wet = r.data["active"]
    for field in (initial,) if r.control else (initial, previous, following):
        require_state(field, wet.shape)
        if not np.isfinite(field[wet]).all() or not np.isnan(field[~wet]).all():
            raise ValueError("Invalid state or donor support")
    if index == 1 and np.any(initial[wet] != 0):
        raise ValueError("Historical integration starts from zero")
    atm, ek = r.forcing_provider(index)
    ek, _ = supported_heating(
        ek, wet, r.data.get("ekman_mean_gradient_support_fraction")
    )
    if atm.shape != wet.shape or not np.isfinite(atm[wet]).all():
        raise ValueError("Invalid atmospheric heating")
    sources = {} if r.control else r.prescribed_source_provider(index)
    if not r.control and (
        len(sources) != 1 or np.any(next(iter(sources.values()))[wet] != 0)
    ):
        raise ValueError("Only zero incoming B0 is supported")
    return atm, ek, sources


def check_import(inflow, seconds, rho_cp, actual):
    weights = np.maximum(-inflow.grid.outward, 0)
    a, b = inflow.before, inflow.after
    expected = rho_cp * seconds * np.sum(weights * 0.5 * (a + b))
    scale = rho_cp * seconds * np.sum(weights * 0.5 * (abs(a) + abs(b)))
    error = abs(expected - actual) / max(scale, 1.0)
    if not error < 1e-12:
        raise RuntimeError("Boundary import mismatch")
    return float(error)


def scientific_month(
    r, solver, index, initial, previous=None, following=None, *, observe=None
):
    """Return a restart endpoint and scalar monthly record. Observer receives owned copies."""
    if r.service is not Service.SCIENTIFIC:
        raise ValueError("Expected scientific service")
    atm, ek, sources = inputs(r, index, initial, previous, following)
    grid = None if r.control else r.grid
    if grid is not None:
        grid.accumulated = np.zeros(4)
    thermal = Thermal(r, solver)
    month = r.months[index]
    seconds = float(
        ((month + 1).astype("datetime64[s]") - month.astype("datetime64[s]"))
        / np.timedelta64(1, "s")
    )
    stats = dict(
        minimum_K=np.inf,
        maximum_K=-np.inf,
        stage_relative=0.0,
        advection_s=0.0,
        stages=0,
    )

    class Summary:
        def stage(self, kind, state, ratio):
            if not 0 <= ratio <= 1e-10:
                raise RuntimeError("Stage heat closure failed")
            solver.stage(kind, state, ratio)
            stats["minimum_K"] = min(stats["minimum_K"], float(state.min()))
            stats["maximum_K"] = max(stats["maximum_K"], float(state.max()))
            stats["stage_relative"] = max(stats["stage_relative"], ratio)
            stats["stages"] += 1
            if observe is not None and (r.control or stats["stages"] % 3 == 0):
                field = np.full(r.data["active"].shape, np.nan)
                field[r.data["active"]] = state
                observe(thermal.count, field)

        def month(self, ratio):
            if not 0 <= ratio <= 1e-8:
                raise RuntimeError("Monthly heat closure failed")
            solver.month(ratio)

    def advection(row):
        stats["advection_s"] += row["wall_seconds"]

    end, budget = advance_month(
        r.data,
        thermal,
        grid,
        initial,
        atm,
        month,
        previous,
        following,
        scheme="c2",
        max_days=r.days,
        ekman=ek,
        advection_diagnostics=advection,
        prescribed_sources=sources,
        exchange=None if r.control else r.item["exchange"],
        evaluation=Summary(),
    )
    if (
        not 0
        <= budget["advection_max_absolute_face_CFL"]
        <= solver.experimental_cfl + 1e-12
    ):
        raise RuntimeError("Invalid transport schedule")
    exchange = {}
    if grid is not None:
        up, down, export, incoming = r.s.rho_cp * grid.accumulated
        exchange = dict(
            up_A_J=up,
            down_A_J=down,
            export_J=export,
            import_J=incoming,
            up_B_J=-budget["obduction_damping_J"],
            split_quadrature_mismatch_J=up + budget["obduction_damping_J"],
        )
        stats["import_relative"] = check_import(
            MonthlyInflow(grid, previous, following), seconds, r.s.rho_cp, incoming
        )
        for actual, expected in [
            (incoming - export, budget["horizontal_advective_flux_J"]),
            (up - down, budget["advection_divergence_correction_J"]),
        ]:
            if not np.isclose(actual, expected, rtol=1e-11, atol=1e5):
                raise RuntimeError("Inconsistent transport partition")
    return end, dict(
        service=r.service.value,
        budget=budget,
        exchange=exchange,
        **stats,
        thermal_s=thermal.seconds,
        linear_s=thermal.linear,
        solves=thermal.count,
    )


class Interactive:
    """One persistent trajectory. Only completed intervals publish a new field."""

    def __init__(self, runner, solver, initial):
        if runner.service is not Service.INTERACTIVE:
            raise ValueError("Expected interactive service")
        self.r = runner
        self.thermal = Thermal(runner, solver)
        self._state = initial.copy()
        self.index = self.remaining = 0

    def snapshot(self):
        return self._state.copy()

    def begin(self, index, previous=None, following=None):
        if index != self.index + 1 or self.remaining:
            raise ValueError("Out-of-order month")
        r = self.r
        atm, ek, sources = inputs(r, index, self._state, previous, following)
        if r.control:
            r.s.check_operator()
            if r.s.additional_rate is not None:
                raise ValueError("Control with exchange")
            self.flow = None
        else:
            verify_pair(r.data, r.s, r.grid, r.item["exchange"])
            self.flow = MonthlyInflow(r.grid, previous, following)
        self.forcing = atm + ek
        for field in sources.values():
            self.forcing += np.where(r.data["active"], field, 0.0)
        self.month = r.months[index]
        self.start = self.month.astype("datetime64[s]")
        self.end = (self.month + 1).astype("datetime64[s]")
        self.duration = float((self.end - self.start) / np.timedelta64(1, "s"))
        self.pieces = self.remaining = int(np.ceil(self.duration / (r.days * 86400)))
        self.dt = self.duration / self.pieces
        self.index = index
        self.steps = 0
        self.cfl = self.advection = 0.0

    def advance(self):
        if not self.remaining:
            raise ValueError("Begin the next month first")
        state = self._state
        offset = (self.pieces - self.remaining) * self.dt
        for kind, dt, t in schedule("ABA", self.dt, offset):
            if kind == "B":
                state, _ = self.thermal.step(state, self.forcing, dt)
            elif self.flow is not None:
                start = perf_counter()
                state, info = self.flow.substep(
                    state,
                    self.month,
                    self.start,
                    self.end,
                    dt,
                    offset=t,
                    month_duration=self.duration,
                    final=self.remaining == 1,
                )
                self.advection += perf_counter() - start
                cfl = info["advection_max_absolute_face_CFL"]
                if not 0 <= cfl <= self.thermal.solver.experimental_cfl + 1e-12:
                    raise RuntimeError("CFL violation")
                self.cfl = max(self.cfl, cfl)
                self.steps += info["advection_substeps"]
        self._state = state
        self.remaining -= 1
