"""Shared fixed-layer monthly advancement and diagnostics; no experiment launch."""

import hashlib
import os
from dataclasses import asdict
from time import perf_counter

import numpy as np
import xarray as xr

from ssta_model import b_case as reference
from ssta_model.core.coupling import supported_heating
from ssta_model.core.higher_order_coupling import advance_month
from ssta_model.file_identity import digest as checksum
from ssta_model.monthly_diagnostics import RHO_CP as RHO_CP
from ssta_model.monthly_diagnostics import (
    ProbeGrid,
    SolverSink,
    StageMonitor,
    code_records,
    content,
    domains,
    stepper,
    weighted_stats,
    write_json,
)
from ssta_model.physics.masked_advection import MaskedMUSCL

CONFIG = "configs/v02_fixed_layer_baseline.toml"


PROCESSES = [
    "atmospheric_heating",
    "ekman_heating",
    "surface_damping",
    "horizontal_advection",
    "vertical_exchange",
    "horizontal_diffusion",
]


def _forcing_increments(s, atm, ek, dt, sources):
    g = s.geometry
    active = np.zeros_like(ek, dtype=bool)
    active.ravel()[g.active] = True
    fields = {
        "atmospheric_heating": atm,
        "ekman_heating": supported_heating(ek, active)[0],
        **(sources or {}),
    }
    return {
        name: g.expand(dt * g.reduce(field, s.native_area) / (s.rho_cp * g.mass))
        for name, field in fields.items()
    }


def implicit_increments(
    s, old, new, atm, ek, dt, prescribed_sources=None, *, forcing=None, midpoint=None
):
    """Actual CN increments on shared thermal DOFs, expanded to native cells.

    A cap is one physical thermal DOF. Any existing projection of its native
    representation is recorded separately and included in geometry redistribution.
    """
    g = s.geometry
    before = g.reduce(old, s.native_mass) / g.mass
    after = g.reduce(new, s.native_mass) / g.mass
    avg = 0.5 * (before + after)
    if midpoint is not None:
        midpoint.append(g.expand(avg))
    projection = g.expand(before) - old
    values = {
        **(
            _forcing_increments(s, atm, ek, dt, prescribed_sources)
            if forcing is None
            else forcing
        ),
        "surface_damping": g.expand(-dt * g.area * s.gamma * avg / (s.rho_cp * g.mass)),
        "vertical_exchange": g.expand(
            np.zeros_like(avg)
            if s.additional_rate is None
            else -dt * s.additional_mass_rate * avg / g.mass
        ),
        "horizontal_diffusion": g.expand(-dt * g.exchange(avg) / g.mass) + projection,
    }
    return values, projection


def checked_quadrature(
    samples, signed_samples, dt, expected, cells, native_absolute_samples=None
):
    """Check signed accumulation before subtracting separately large sums.

    The original physical guards are elsewhere and unchanged. Gross up/down
    diagnostics retain their floating-point cancellation discrepancy explicitly.
    """
    summed = 0.5 * dt * np.sum(samples, axis=0)
    q = dict(
        zip(
            ["up_A_K_m3", "down_A_K_m3", "export_K_m3", "import_K_m3"],
            map(float, summed),
        )
    )
    direct = sum(
        dt * 0.5 * (signed_samples[i] + signed_samples[i + 1])
        for i in range(0, len(signed_samples), 2)
    )
    np.testing.assert_allclose(direct, expected, rtol=1e-12, atol=1e-9)
    error = q["up_A_K_m3"] - q["down_A_K_m3"] - direct
    net_gross = 0.5 * dt * float(np.sum(np.abs(np.asarray(samples)[:, :2])))
    # Error in spatial sums depends on sum(abs(cell terms)), not abs(sum(terms)).
    # Temperature anomalies have either sign even within each up/down partition.
    gross = (
        net_gross
        if native_absolute_samples is None
        else 0.5 * dt * float(np.sum(native_absolute_samples))
    )
    bound = (
        np.finfo(float).eps
        * (2 * np.ceil(np.log2(max(cells, 2))) + 2 * len(signed_samples) + 16)
        * gross
    )
    if abs(error) > bound:
        raise RuntimeError(
            "Gross/signed quadrature differs beyond floating-point summation bound"
        )
    return q, {
        "gross_minus_signed_K_m3": error,
        "floating_point_bound_K_m3": float(bound),
        "native_absolute_scale_K_m3": float(gross),
        "original_net_gross_bound_K_m3": float(bound * net_gross / gross)
        if gross
        else 0.0,
        "direct_signed_error_K_m3": float(direct - expected),
        "direct_signed_K_m3": float(direct),
        "gross_up_K_m3": q["up_A_K_m3"],
        "gross_down_K_m3": q["down_A_K_m3"],
        "original_direct_check_rtol": 1e-12,
        "original_direct_check_atol": 1e-9,
    }


class CellProbe(ProbeGrid):
    """Read-only cell/face SSP-RK2 quadrature; original kernel values returned."""

    def _observe_faces(self, t, q, info):
        start = perf_counter()
        self.signed_samples.append(info["divergence_correction_K_m3_s"])
        if self.kernel is None:
            self._numpy_cells(t, q, info)
        else:
            # Synchronous borrow: finish all reductions before the next RHS.
            boundary = q[self._open_edges]
            incoming = np.maximum(-self.outward, 0) * boundary
            outgoing = np.maximum(self.outward, 0) * boundary
            self.kernel.accumulate(
                t,
                self.divergence,
                self.flux,
                self.left,
                self.right,
                q,
                self.open_cell,
                incoming,
                outgoing,
                self._ledger,
                self._work,
                binned=q is self._q and self._bins is not None,
            )
            up, down, absolute = self._work.reshape(5, len(t))[2:]
            self.samples.append(
                tuple(float(np.sum(v)) for v in (up, down, outgoing, incoming))
            )
            self.native_absolute_samples.append(float(np.sum(absolute)))
        self.observer_seconds += perf_counter() - start

    def _numpy_cells(self, t, q, info):
        up, down, export, incoming = super()._observe_faces(t, q, info)
        n = len(t)
        flux = np.bincount(
            self.left_cell, weights=self.left_flux * q[self.left_edge], minlength=n
        )
        flux += np.bincount(
            self.right_cell, weights=self.right_flux * q[self.right_edge], minlength=n
        )
        values = {
            "flux": flux,
            "divergence": self.divergence * t,
            "up_A": up,
            "down_A": down,
            "import": np.bincount(self.open_cell, weights=incoming, minlength=n),
            "export": np.bincount(self.open_cell, weights=export, minlength=n),
        }
        self.native_absolute_samples.append(float(np.sum(np.abs(values["divergence"]))))
        for k, v in values.items():
            self.cell_sums[k] += v

    def step(self, *args, **kwargs):
        start = perf_counter()
        self.observer_seconds = 0.0
        # Row order is the muscl_account ABI. Scratch is private to this A
        # interval, reused at every RK stage and never returned to callers.
        keys = ("flux", "divergence", "up_A", "down_A", "import", "export")
        n = len(self.active)
        self._ledger = np.zeros(6 * n)
        self.cell_sums = dict(zip(keys, self._ledger.reshape(6, n), strict=True))
        if self.kernel is not None:
            if not hasattr(self, "_work"):
                self._work = np.empty(5 * n)
            self._bins = self._work[: 2 * n]
        self.samples = []
        self.signed_samples = []
        self.native_absolute_samples = []
        self.observer_seconds += perf_counter() - start
        try:
            new, info = MaskedMUSCL.step(self, *args, **kwargs)
        finally:
            self._bins = None
        start = perf_counter()
        self.last_quadrature, roundoff = checked_quadrature(
            self.samples,
            self.signed_samples,
            info["dt_seconds"],
            info["divergence_correction_K_m3"],
            len(self.active),
            self.native_absolute_samples,
        )
        if not hasattr(self, "quadrature_roundoff_records"):
            self.quadrature_roundoff_records = []
        self.quadrature_roundoff_records.append(roundoff)
        self.cell_quadrature = {
            k: 0.5 * info["dt_seconds"] * v for k, v in self.cell_sums.items()
        }
        old = np.asarray(args[0]).ravel()[self.active]
        delta = new.ravel()[self.active] - old
        reconstructed = (
            self.cell_quadrature["flux"] + self.cell_quadrature["divergence"]
        ) / self.volume
        roundoff = (
            512
            * np.finfo(float).eps
            * (abs(old) + abs(new.ravel()[self.active]) + abs(reconstructed) + 1)
        )
        if np.any(abs(delta - reconstructed) > roundoff):
            raise RuntimeError(
                "Cellwise SSP-RK2 quadrature differs beyond floating-point roundoff"
            )
        self.observer_seconds += perf_counter() - start
        return new, info


def geometry_identity(item):
    data = item["data"]
    digest = hashlib.sha256()
    for key in ["H", "area", "active", "core", "east", "south"]:
        digest.update(np.ascontiguousarray(data[key]).tobytes())
    for key in ["divergence_m3_s", "lambda"]:
        digest.update(np.ascontiguousarray(item["exchange"][key]).tobytes())
    return digest.hexdigest()


class MonthlyRunner:
    def __init__(
        self,
        root,
        context,
        item,
        h,
        *,
        control=False,
        days=1.0,
        configuration_path=CONFIG,
        forcing_provider=None,
        months=None,
        prescribed_source_provider=None,
        b_case=None,
        preflight_only=False,
        sites=None,
    ):
        self.root, self.context, self.item, self.h = root, context, item, h
        self.control, self.days = control, days
        self.configuration_path = configuration_path
        self.forcing_provider = forcing_provider
        self.baseline_calendar = months is None
        if months is None:
            from ssta_model.historical.monthly_defaults import calendar

            self.months = calendar()
        else:
            self.months = np.asarray(months).astype("datetime64[M]")
        if (
            self.months.ndim != 1
            or len(self.months) < 2
            or not np.all(np.diff(self.months.astype(int)) == 1)
        ):
            raise ValueError("Continuous real-calendar month labels required")
        if control and prescribed_source_provider is not None:
            raise ValueError("No-obduction control cannot receive subsurface source")
        self.prescribed_source_provider = prescribed_source_provider
        self.data = item["data"]
        self.sink = SolverSink(item, f"V02_{h}_{'control' if control else 'main'}")
        if configuration_path == reference.CONFIG and b_case is None:
            raise ValueError("Missing resolved B case")
        self.case = b_case
        self.preflight_only = preflight_only
        if b_case:
            params = b_case.parameters()
        else:
            from ssta_model.historical.monthly_defaults import parameters

            params = parameters(root)
        rtol = b_case.cg_rtol if b_case else 1e-14
        self.s = stepper(item, params, rtol, self.sink, control=control)
        self.s.method = "crank_nicolson"
        self.monitor = StageMonitor(item, self.s)
        self.grid = CellProbe(
            self.data["area"] * self.data["H"],
            self.data["core"],
            self.data["east"],
            self.data["south"],
            kernel=item["grid"].kernel,
            connectivity=item["grid"].connectivity,
        )
        self.identity = geometry_identity(item)
        self.locations = (
            [] if preflight_only else (self._locations() if sites is None else sites)
        )
        self.masks = {
            "full_active": self.data["active"],
            "E3_support": self.data["core"],
            "unsupported_active_fringe": self.data["active"] & ~self.data["core"],
            **{
                k: v & self.data["active"]
                for k, v in domains(
                    self.data["latitude"], self.data["longitude"]
                ).items()
            },
        }

    def _locations(self):
        from ssta_model.historical.monthly_defaults import locations

        return locations(self.root, self.h)

    def _resolved(self, phase, backend):
        if self.configuration_path != reference.CONFIG or not np.array_equal(
            self.months, reference.MONTHS
        ):
            raise ValueError("Executed B calendar or configuration differs")
        return reference.resolve(self.root, phase, self.h, self.days, backend)

    def effective_case(self):
        from ssta_model.core import higher_order_coupling, preview
        from ssta_model.data.annual24 import AnnualForcing
        from ssta_model.physics.paired_exchange import verify_pair

        c = self.case
        operator = self.grid.operator_identity()
        selection = self.item["circulation_selection"]
        backend = "numpy" if self.grid.kernel is None else "native"
        phase = (
            "control"
            if self.control
            else (
                "B1"
                if getattr(self.prescribed_source_provider, "enabled", False)
                else "B0"
            )
        )
        if (
            c != self._resolved(phase, backend)
            or selection["source"] + "/" + selection["support"] != c.circulation
            or operator["scheme"] != c.operator
            or operator != self.item["grid"].operator_identity()
            or self.s.method != c.method
            or self.s.rtol != c.cg_rtol
            or self.s.gamma != c.gamma
            or self.s.rho_cp != RHO_CP
            or not np.array_equal(
                self.s.geometry.conductance, self.item["geometry"].conductance * c.kappa
            )
            or (self.s.additional_rate is None) != self.control
            or higher_order_coupling.SCHEMES["c2"] != (c.method, c.splitting)
            or preview.ADVECTION_CFL != c.cfl
            or type(self.forcing_provider) is not AnnualForcing
        ):
            raise ValueError("Executed B settings differ from resolved case")
        if not self.control:
            verify_pair(self.data, self.s, self.grid, self.item["exchange"])
        self._check_forcing()
        return dict(
            **asdict(c),
            geometry=self.identity,
            advection=operator if not self.control else None,
            boundary="none" if self.control else "matched control float64 endpoints",
            forcing_identity=self.forcing_provider.identity,
            donor="covered prescribed"
            if phase == "B1"
            else "disabled"
            if self.control
            else "zero anomaly",
            grid_shape=list(self.data["active"].shape),
            coordinates={
                k: reference.fingerprint(self.data[k])
                for k in ("latitude", "longitude")
            },
        )

    first_forcing_index = 0

    def _check_forcing(self):
        from ssta_model.data.annual24 import PAIRS

        f = self.forcing_provider
        if not self.preflight_only and (
            (f.identity.get("basis_sha256"), f.identity.get("runtime_sha256"))
            != PAIRS[self.h]
            or f.first_index != self.first_forcing_index
            or f.identity.get("historical_months")
            != self.months[f.first_index :].astype(str).tolist()
            or f.pcs.shape != (len(self.months) - f.first_index, 24)
            or not np.isfinite(f.pcs).all()
            or any(
                v.shape != (24, *self.data["active"].shape)
                or not np.array_equal(np.isfinite(v[0]), self.data["active"])
                for v in (f.turbulent, f.ekman)
            )
        ):
            raise ValueError("Invalid B forcing identity or support")

    def month(
        self,
        index,
        initial,
        previous,
        following,
        folder,
        *,
        detailed=False,
        completed_states=False,
        provenance=None,
        evaluation=None,
    ):
        if self.preflight_only:
            raise RuntimeError("Input qualification cannot integrate")
        if folder.exists():
            raise FileExistsError(
                "Completed/partial month exists; diagnose, never overwrite: "
                + str(folder)
            )
        if (
            isinstance(index, (bool, np.bool_))
            or not isinstance(index, (int, np.integer))
            or not 1 <= index < len(self.months)
        ):
            raise ValueError("Invalid forcing interval index")
        data = self.data
        valid = data["active"]
        volume = data["area"] * data["H"]
        month = self.months[index]
        effective = {} if provenance is None else provenance
        if self.case:
            if provenance is None:
                effective["resolved_case"] = self.effective_case()
            if (
                initial.shape != valid.shape
                or initial.dtype != np.float64
                or (index == 1 and np.any(initial[valid] != 0))
            ):
                raise ValueError("Expected float64 B state and zero initialization")
            if not self.control and any(
                x is None or x.dtype != np.float64 or x.shape != valid.shape
                for x in (previous, following)
            ):
                raise ValueError("Missing matched B control endpoints")
        self.sink.begin_month(month)
        daily_reporting = getattr(self, "reporting", "full") == "daily"
        self.sink.percentile_stride = round(1 / self.days) if daily_reporting else 1
        forcing_by_dt = {}
        self.sink.records = []
        monitor = self.monitor
        monitor.month = str(month)
        monitor.records = []
        monitor.seconds = {"A": 0.0, "B": 0.0, "initial": 0.0}
        if self.forcing_provider is None:
            from ssta_model.historical.monthly_defaults import heating

            atm, ek = heating(self.context, self.item, self.h, index)
        else:
            atm, ek = self.forcing_provider(index)
        sources = (
            {}
            if self.prescribed_source_provider is None
            else self.prescribed_source_provider(index)
        )
        if any(name in PROCESSES for name in sources):
            raise ValueError(
                "Prescribed source collides with original process increment"
            )
        ek, _ = supported_heating(
            ek, valid, data.get("ekman_mean_gradient_support_fraction")
        )
        folder.mkdir(parents=True)
        increments = {k: np.where(valid, 0.0, np.nan) for k in [*PROCESSES, *sources]}
        transport = {
            k: np.zeros(valid.shape)
            for k in ["flux", "divergence", "up_A", "down_A", "import", "export"]
        }
        projection = np.where(valid, 0.0, np.nan)
        initial = initial.copy()
        save_completed = detailed or completed_states
        daily = [initial.copy()] if save_completed else []
        times = [0.0] if save_completed else []
        saved_stages = [initial.copy()] if detailed else []
        operators = ["initial"] if detailed else []
        self.grid.quadrature_roundoff_records = []
        local = []
        stages = []
        adv = []
        wall = {"probe": 0.0, "A": 0.0, "B": 0.0, "cell_diagnostics": 0.0}
        physical = 0.0
        stage_count = 0
        split = getattr(evaluation, "experimental_split", None)
        stages_per_piece = (
            (2 if self.control else (3 if split == "BAB" else 5))
            if split
            else (1 if self.control else 3)
        )
        max_cell_projection = 0.0
        parent = self

        midpoint = (
            []
            if getattr(self, "service", None) == "verification"
            and self.s.method == "crank_nicolson"
            else None
        )

        class Observe:
            def __init__(self, actual, kind):
                self.actual, self.kind = actual, kind
                self.reuse_stage = midpoint is not None

            def __getattr__(self, name):
                return getattr(self.actual, name)

            def ledger_temperature(self, old, new):
                # Consume the exact reduced CN average once, within this B stage.
                if midpoint is not None:
                    return midpoint.pop()
                return self.actual.ledger_temperature(old, new)

            def step(self, *args, **kwargs):
                nonlocal stage_count, physical, max_cell_projection
                old = args[0]
                dt = args[2] if self.kind == "B" else args[1]
                start = perf_counter()
                if self.kind == "B" and evaluation is not None:
                    kwargs["evaluation"] = evaluation
                new, info = self.actual.step(*args, **kwargs)
                wall[self.kind] += perf_counter() - start
                start = perf_counter()
                if self.kind == "B":
                    if dt not in forcing_by_dt:
                        forcing_by_dt[dt] = _forcing_increments(
                            parent.s, atm, ek, dt, sources
                        )
                    fields, proj = implicit_increments(
                        parent.s,
                        old,
                        new,
                        atm,
                        ek,
                        dt,
                        sources,
                        forcing=forcing_by_dt[dt],
                        midpoint=midpoint,
                    )
                    for k, v in fields.items():
                        increments[k] += v
                    projection[:] += proj
                    max_cell_projection = max(
                        max_cell_projection, float(np.nanmax(abs(proj)))
                    )
                else:
                    wall["probe"] += parent.grid.observer_seconds
                    increments["horizontal_advection"][:] += new - old
                    for k, v in parent.grid.cell_quadrature.items():
                        transport[k].ravel()[parent.grid.active] += v
                stage_count += 1
                completed = stage_count % stages_per_piece == 0
                if completed:
                    physical += 86400.0 if split else (dt if parent.control else 2 * dt)
                wall["cell_diagnostics"] += perf_counter() - start
                monitor.sample(
                    new,
                    self.kind,
                    dt,
                    detail=not daily_reporting or (completed and physical % 86400 == 0),
                )
                local.append(
                    {
                        "operator": self.kind,
                        "physical_seconds_last_completed": physical,
                        "values_K": {
                            loc["name"]: float(new[loc["row"], loc["column"]])
                            for loc in parent.locations
                        },
                    }
                )
                if detailed:
                    saved_stages.append(new.copy())
                    operators.append(self.kind)
                if save_completed and completed:
                    daily.append(new.copy())
                    times.append(physical)
                return new, info

        if provenance is None:
            effective.update(
                code_sha256=code_records(self.root),
                configuration_sha256=checksum(self.root / self.configuration_path),
                masked_advection=self.grid.operator_identity(),
            )
        write_json(
            folder / "execution.json",
            {
                **effective,
                "month": str(month),
                "index": index,
                "days": self.days,
                "control": self.control,
                "geometry_identity": self.identity,
                "source_selection": self.item["circulation_selection"],
                "boundary": "no advection"
                if self.control
                else "Same-policy control float64 endpoints, original full-month physical-time interpolation",
                "threads": {
                    k: os.environ.get(k)
                    for k in ["OPENBLAS_NUM_THREADS", "OMP_NUM_THREADS"]
                },
                **(
                    {"forcing_identity": self.forcing_provider.identity}
                    if self.forcing_provider is not None
                    else {}
                ),
                **(
                    {
                        "prescribed_source_identity": self.prescribed_source_provider.identity
                    }
                    if self.prescribed_source_provider is not None
                    else {}
                ),
            },
        )
        started = perf_counter()
        try:
            state, budget = advance_month(
                data,
                Observe(self.s, "B"),
                None if self.control else Observe(self.grid, "A"),
                initial,
                atm,
                month,
                previous,
                following,
                scheme="c2",
                transport="control" if self.control else "paired",
                exchange=None if self.control else self.item["exchange"],
                max_days=self.days,
                ekman=ek,
                stages=stages,
                advection_diagnostics=adv.append,
                prescribed_sources=sources,
                evaluation=evaluation,
            )
        except Exception as error:
            write_json(
                folder / "failure.json",
                {
                    "error": repr(error),
                    "month": str(month),
                    "last_completed_seconds": physical,
                },
            )
            raise
        elapsed = perf_counter() - started
        duration = float(
            ((month + 1).astype("datetime64[s]") - month.astype("datetime64[s]"))
            / np.timedelta64(1, "s")
        )
        total = sum(increments.values())
        residual = state - initial - total
        g = self.s.geometry
        tolerance = g.expand(duration * 1e-6 * g.area / (self.s.rho_cp * g.mass))
        tolerance += (
            256
            * np.finfo(float).eps
            * (sum(abs(v) for v in increments.values()) + abs(initial) + abs(state) + 1)
        )
        if np.any(abs(residual[valid]) > tolerance[valid]):
            write_json(
                folder / "cell_closure_failure.json",
                {
                    "maximum_K": float(abs(residual[valid]).max()),
                    "maximum_ratio": float(
                        np.max(abs(residual[valid]) / tolerance[valid])
                    ),
                },
            )
            if evaluation is None:
                raise RuntimeError(
                    "Actual cellwise increments exceed original physical residual tolerance"
                )
        assert (
            geometry_identity(self.item) == self.identity
            and np.isfinite(state[valid]).all()
        )
        for key, field in [
            ("horizontal_advective_flux_J", transport["flux"]),
            ("advection_divergence_correction_J", transport["divergence"]),
        ]:
            np.testing.assert_allclose(
                RHO_CP * np.sum(field[valid]), budget[key], rtol=1e-11, atol=1e5
            )
        up_B = -RHO_CP * np.sum(volume[valid] * increments["vertical_exchange"][valid])
        exchange = {
            k + "_J": float(RHO_CP * np.sum(v[valid])) for k, v in transport.items()
        }
        exchange.update(
            up_B_J=float(up_B),
            split_quadrature_mismatch_J=exchange["up_A_J"] - float(up_B),
        )
        if sources:
            external_incoming = sum(budget[name + "_J"] for name in sources)
            exchange.update(
                prescribed_subsurface_incoming_J=external_incoming,
                generalized_vertical_exchange_J=float(-up_B + external_incoming),
                subsurface_reservoir="Externally prescribed; no simulated subsurface heat is debited",
            )
        np.testing.assert_allclose(
            -exchange["export_J"]
            + exchange["import_J"]
            - exchange["down_A_J"]
            + exchange["split_quadrature_mismatch_J"],
            budget["horizontal_advective_flux_J"]
            + budget["advection_divergence_correction_J"]
            + budget["obduction_damping_J"],
            rtol=1e-10,
            atol=1e5,
        )
        coords = {"latitude": data["latitude"], "longitude": data["longitude"]}
        write_start = perf_counter()
        if save_completed:
            array = np.array(daily)
            timestamps = month.astype("datetime64[ns]") + np.rint(times).astype(
                "timedelta64[s]"
            )
        else:
            array = state[None]
            timestamps = np.array([(month + 1).astype("datetime64[ns]")])
            times = [duration]
        ds = xr.Dataset(
            {"temperature_anomaly": (("time", "latitude", "longitude"), array)},
            coords={**coords, "time": timestamps, "elapsed_seconds": ("time", times)},
            attrs={
                "accepted": int(evaluation is None),
                **(
                    {"experimental": 1, "acceptance": "not a production history"}
                    if evaluation is not None
                    else {}
                ),
                "variable": "Fixed-layer temperature anomaly Theta prime, K",
                "month": str(month),
                "days": self.days,
                "initialization": "Exact zero only at1Feb1979; subsequent states continuous"
                if self.baseline_calendar
                else f"Exact zero at{self.months[1]}-01; subsequent states continuous",
            },
        )
        ds.temperature_anomaly.attrs["units"] = "K"
        ds.to_netcdf(
            folder / "states.nc",
            encoding={"temperature_anomaly": {"zlib": True, "complevel": 4}},
        )
        fields = {
            k: (("latitude", "longitude"), v / (duration / 86400))
            for k, v in increments.items()
        }
        fields.update(
            net_tendency=(
                ("latitude", "longitude"),
                (state - initial) / (duration / 86400),
            ),
            numerical_residual=(
                ("latitude", "longitude"),
                residual / (duration / 86400),
            ),
            native_cap_projection=(
                ("latitude", "longitude"),
                projection / (duration / 86400),
            ),
        )
        td = xr.Dataset(
            fields,
            coords=coords,
            attrs={
                "interval_start": str(month.astype("datetime64[s]")),
                "interval_end": str((month + 1).astype("datetime64[s]")),
                "temporal_meaning": "Actual integrated operator increments divided by real-calendar duration; not snapshot tendencies",
                "unsupported_transport": "Applied advection/vertical exchange are zero outside E3; physical transport there is unknown, not physically zero",
                "polar_geometry": "One shared thermal DOF per full polar cap; any native representation projection recorded and included in diffusion redistribution",
            },
        )
        for v in td.data_vars:
            td[v].attrs["units"] = "K/day"
        td.to_netcdf(
            folder / "tendencies.nc",
            encoding={k: {"zlib": True, "complevel": 4} for k in td.data_vars},
        )
        if detailed:
            sd = xr.Dataset(
                {
                    "temperature_anomaly": (
                        ("stage", "latitude", "longitude"),
                        np.array(saved_stages),
                    )
                },
                coords={**coords, "operator": ("stage", operators)},
                attrs={
                    "meaning": "Actual split stages; only completed coupling states are physical-time comparisons"
                },
            )
            sd.to_netcdf(
                folder / "stage_states.nc",
                encoding={"temperature_anomaly": {"zlib": True, "complevel": 4}},
            )
        regional = {}
        for name, mask in self.masks.items():
            if not mask.any():
                continue
            regional[name] = {
                "state": {
                    **weighted_stats(state, data["area"], mask),
                    "heat_J": float(RHO_CP * np.sum((volume * state)[mask])),
                    "volume_mean_K": float(
                        np.average(state[mask], weights=volume[mask])
                    ),
                },
                "process_J": {
                    k: float(RHO_CP * np.sum((volume * v)[mask]))
                    for k, v in increments.items()
                },
                "transport_J": {
                    k: float(RHO_CP * np.sum(v[mask])) for k, v in transport.items()
                },
                "heat_change_J": float(
                    RHO_CP * np.sum((volume * (state - initial))[mask])
                ),
                "numerical_residual_J": float(
                    RHO_CP * np.sum((volume * residual)[mask])
                ),
            }
        for name, obj in [
            ("quadrature_roundoff", self.grid.quadrature_roundoff_records),
            ("budget", budget),
            ("physical_exchange", exchange),
            ("stages", stages),
            ("solves", self.sink.records),
            ("monitor", monitor.records),
            ("local_histories", local),
            ("advection", adv),
            ("regional", regional),
            ("heat_content", content(state, data)),
        ]:
            write_json(folder / f"{name}.json", obj)
        solver = sum(r["diagnostics_seconds"] for r in self.sink.records)
        # Keep legacy inclusive fields for readers; only this partition is additive.
        exclusive = {
            "advection_except_probe": wall["A"] - wall["probe"],
            "advection_probe": wall["probe"],
            "implicit_except_record": wall["B"] - solver,
            "solver_record": solver,
            "cell_diagnostics": wall["cell_diagnostics"],
            "stage_monitor": sum(monitor.seconds.values()),
        }
        exclusive["coupling_other"] = elapsed - sum(exclusive.values())
        perf = {
            "exclusive_integration_seconds": exclusive,
            "integration_seconds": elapsed,
            "implicit_seconds": wall["B"],
            "advection_seconds": wall["A"],
            "cell_diagnostic_seconds": wall["cell_diagnostics"],
            "monitor_seconds": monitor.seconds,
            "solver_diagnostic_seconds": solver,
            "coupling_intervals": budget["coupling_pieces"],
            "advection_substeps": sum(r["substeps"] for r in adv),
            "CG_mean": float(np.mean([r["iterations"] for r in self.sink.records])),
            "CG_max": max(r["iterations"] for r in self.sink.records),
            "maximum_cell_closure_residual_K": float(np.max(abs(residual[valid]))),
            "maximum_cell_closure_tolerance_ratio": float(
                np.max(abs(residual[valid]) / tolerance[valid])
            ),
            "maximum_native_cap_projection_K": max_cell_projection,
            "output_seconds": perf_counter() - write_start,
        }
        if evaluation is not None:
            for stat in ("mean", "max"):
                perf["iterations_" + stat] = perf.pop("CG_" + stat)
        write_json(folder / "performance.json", perf)
        return state
