"""V02 continuous zero-initialized fixed-layer experiment and mandatory warm gate."""

import hashlib
import os
import shutil
import subprocess
import tomllib
from dataclasses import asdict
from pathlib import Path
from time import perf_counter

import numpy as np
import xarray as xr

from ssta_model import b_case as reference
from ssta_model.analysis.modern_circulation import domains, weighted_stats
from ssta_model.analysis.transport_verification import ProbeGrid, content
from ssta_model.baseline_sst import configuration
from ssta_model.boundary_consistency import code_records, write_json
from ssta_model.core.coupling import supported_heating
from ssta_model.core.higher_order_coupling import advance_month
from ssta_model.data.prepare import checksum
from ssta_model.data.preview_history import BASELINE_MONTHS
from ssta_model.expanded_cnes_transport import runtime, settings
from ssta_model.extended_coupling import StageMonitor
from ssta_model.historical_transport import load_context, verify_records
from ssta_model.numerical_convergence import SolverSink, forcing, stepper
from ssta_model.physics.masked_advection import MaskedMUSCL
from ssta_model.targeted_convergence import OLD, compare, read
from ssta_model.zero_initialized_policy import DESTINATION as G3

DESTINATION = "runs/scientific_analysis/v02_fixed_layer_baseline"
CONFIG = "configs/v02_fixed_layer_baseline.toml"
PROCESSES = [
    "atmospheric_heating",
    "ekman_heating",
    "surface_damping",
    "horizontal_advection",
    "vertical_exchange",
    "horizontal_diffusion",
]
RHO_CP = 1025.0 * 3990.0


def implicit_increments(s, old, new, atm, ek, dt, prescribed_sources=None):
    """Actual CN increments on shared thermal DOFs, expanded to native cells.

    A cap is one physical thermal DOF. Any existing projection of its native
    representation is recorded separately and included in geometry redistribution.
    """
    g = s.geometry
    active = np.zeros_like(ek, dtype=bool)
    active.ravel()[g.active] = True
    before = g.reduce(old, s.native_mass) / g.mass
    after = g.reduce(new, s.native_mass) / g.mass
    avg = 0.5 * (before + after)
    projection = g.expand(before) - old
    values = {
        "atmospheric_heating": g.expand(
            dt * g.reduce(atm, s.native_area) / (s.rho_cp * g.mass)
        ),
        "ekman_heating": g.expand(
            dt
            * g.reduce(supported_heating(ek, active)[0], s.native_area)
            / (s.rho_cp * g.mass)
        ),
        "surface_damping": g.expand(-dt * g.area * s.gamma * avg / (s.rho_cp * g.mass)),
        "vertical_exchange": g.expand(
            np.zeros_like(avg)
            if s.additional_rate is None
            else -dt * s.additional_mass_rate * avg / g.mass
        ),
        "horizontal_diffusion": g.expand(-dt * g.exchange(avg) / g.mass) + projection,
    }
    for name, field in (prescribed_sources or {}).items():
        values[name] = g.expand(
            dt * g.reduce(field, s.native_area) / (s.rho_cp * g.mass)
        )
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

    def rhs(self, t, boundary, order=2):
        result = super().rhs(t, boundary, order)
        self.signed_samples.append(result[1]["divergence_correction_K_m3_s"])
        q = (
            self._q
            if self.kernel is not None
            else self.reconstructed_faces(t, boundary, order)
        )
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
            "up_A": np.maximum(self.divergence, 0) * t,
            "down_A": np.maximum(-self.divergence, 0) * t,
            "import": np.bincount(
                self.open_cell,
                weights=np.maximum(-self.outward, 0) * q[self.open],
                minlength=n,
            ),
            "export": np.bincount(
                self.open_cell,
                weights=np.maximum(self.outward, 0) * q[self.open],
                minlength=n,
            ),
        }
        self.native_absolute_samples.append(float(np.sum(np.abs(values["divergence"]))))
        for k, v in values.items():
            self.cell_sums[k] += v
        return result

    def step(self, *args, **kwargs):
        self.cell_sums = {
            k: np.zeros(len(self.active))
            for k in ["flux", "divergence", "up_A", "down_A", "import", "export"]
        }
        self.samples = []
        self.signed_samples = []
        self.native_absolute_samples = []
        new, info = MaskedMUSCL.step(self, *args, **kwargs)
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
    ):
        self.root, self.context, self.item, self.h = root, context, item, h
        self.control, self.days = control, days
        self.configuration_path = configuration_path
        self.forcing_provider = forcing_provider
        self.months = (
            BASELINE_MONTHS
            if months is None
            else np.asarray(months).astype("datetime64[M]")
        )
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
        params = b_case.parameters() if b_case else configuration(root)[1]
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
        self.locations = [] if preflight_only else self._locations()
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
        return read(self.root / OLD / f"{self.h}_locations.json")

    def _resolved(self, phase, backend):
        if self.configuration_path != reference.CONFIG or not np.array_equal(
            self.months, reference.MONTHS
        ):
            raise ValueError("Executed B calendar or configuration differs")
        return reference.resolve(self.root, phase, self.h, self.days, backend)

    def effective_case(self):
        from ssta_model.core import higher_order_coupling, preview
        from ssta_model.expanded_annual_forcing import AnnualForcing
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

    def _check_forcing(self):
        from ssta_model.data.annual24 import PAIRS

        f = self.forcing_provider
        if not self.preflight_only and (
            (f.identity.get("basis_sha256"), f.identity.get("runtime_sha256"))
            != PAIRS[self.h]
            or f.identity.get("historical_months") != self.months.astype(str).tolist()
            or f.pcs.shape != (61, 24)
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
        effective = {}
        if self.case:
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
        self.sink.records = []
        monitor = self.monitor
        monitor.month = str(month)
        monitor.records = []
        monitor.seconds = {"A": 0.0, "B": 0.0, "initial": 0.0}
        if self.forcing_provider is None:
            atm = forcing(self.context, self.h, index)
            ek = self.item["baseline"].ekman_mean_gradient_forcing.values[index]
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
        wall = {"A": 0.0, "B": 0.0, "cell_diagnostics": 0.0}
        physical = 0.0
        a_count = 0
        max_cell_projection = 0.0
        parent = self

        class Observe:
            def __init__(self, actual, kind):
                self.actual, self.kind = actual, kind

            def __getattr__(self, name):
                return getattr(self.actual, name)

            def step(self, *args, **kwargs):
                nonlocal a_count, physical, max_cell_projection
                old = args[0]
                dt = args[2] if self.kind == "B" else args[1]
                start = perf_counter()
                new, info = self.actual.step(*args, **kwargs)
                wall[self.kind] += perf_counter() - start
                start = perf_counter()
                if self.kind == "B":
                    fields, proj = implicit_increments(
                        parent.s, old, new, atm, ek, dt, sources
                    )
                    for k, v in fields.items():
                        increments[k] += v
                    projection[:] += proj
                    max_cell_projection = max(
                        max_cell_projection, float(np.nanmax(abs(proj)))
                    )
                    if parent.control:
                        physical += dt
                else:
                    increments["horizontal_advection"][:] += new - old
                    for k, v in parent.grid.cell_quadrature.items():
                        transport[k].ravel()[parent.grid.active] += v
                    a_count += 1
                    if a_count % 2 == 0:
                        physical += 2 * dt
                wall["cell_diagnostics"] += perf_counter() - start
                monitor.sample(new, self.kind, dt)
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
                if save_completed and (
                    parent.control or self.kind == "A" and a_count % 2 == 0
                ):
                    daily.append(new.copy())
                    times.append(physical)
                return new, info

        write_json(
            folder / "execution.json",
            {
                **effective,
                "code_sha256": code_records(self.root),
                "configuration_sha256": checksum(self.root / self.configuration_path),
                "month": str(month),
                "index": index,
                "days": self.days,
                "control": self.control,
                "geometry_identity": self.identity,
                "masked_advection": self.grid.operator_identity(),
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
                "accepted": 1,
                "variable": "Fixed-layer temperature anomaly Theta prime, K",
                "month": str(month),
                "days": self.days,
                "initialization": "Exact zero only at1Feb1979; subsequent states continuous"
                if self.months is BASELINE_MONTHS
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
        perf = {
            "integration_seconds": elapsed,
            "implicit_seconds": wall["B"],
            "advection_seconds": wall["A"],
            "cell_diagnostic_seconds": wall["cell_diagnostics"],
            "monitor_seconds": monitor.seconds,
            "solver_diagnostic_seconds": sum(
                r["diagnostics_seconds"] for r in self.sink.records
            ),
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
        write_json(folder / "performance.json", perf)
        return state


def prepare(root):
    out = root / DESTINATION
    before = read(out / "preservation_before.json")
    verify_records(root, before)
    cfg = tomllib.loads((root / CONFIG).read_text())
    assert cfg["numerics"] == {
        "implicit_method": "crank_nicolson",
        "splitting": "ABA",
        "maximum_days": 1.0,
        "cfl": 0.25,
        "cg_rtol": 1e-14,
    }
    assert cfg["simulation"] == {
        "first_month": "1979-02",
        "last_month": "1984-01",
        "integrations": 60,
        "saved_states": 61,
        "initialization": "zero",
        "developed_check_month": "1980-02",
        "developed_reference_days": 0.25,
    }
    context = load_context(root)
    items = runtime(root, context, settings(root))
    if not (out / "definition.json").exists():
        for h, item in items.items():
            assert (
                item["circulation_selection"]
                == read(root / OLD / f"G3_{h}_1.0/execution.json")["source_selection"]
            )
            data = item["data"]
            initial = np.where(data["active"], 0.0, np.nan)
            xr.Dataset(
                {
                    "temperature_anomaly": (("latitude", "longitude"), initial),
                    **{
                        k: (
                            ("latitude", "longitude"),
                            data[k].astype("i1")
                            if k in ["active", "core"]
                            else data[k],
                        )
                        for k in ["H", "area", "active", "core"]
                    },
                    "volume": (("latitude", "longitude"), data["area"] * data["H"]),
                },
                coords={"latitude": data["latitude"], "longitude": data["longitude"]},
                attrs={
                    "initial_time": "1979-02-01T00:00:00",
                    "meaning": "Exact zero fixed-layer anomaly, not zero absolute temperature; initial tendencies unavailable",
                },
            ).to_netcdf(out / f"{h}_geometry_initial.nc")
        code = code_records(root)
        snapshot = out / "execution_sources"
        snapshot.mkdir()
        for name, digest in code.items():
            target = snapshot / name
            target.parent.mkdir(parents=True, exist_ok=True)
            shutil.copyfile(root / name, target)
            assert checksum(target) == digest
        write_json(
            out / "definition.json",
            {
                "configuration": cfg,
                "configuration_sha256": checksum(root / CONFIG),
                "code_sha256": code,
                "base_commit": subprocess.check_output(
                    ["git", "rev-parse", "HEAD"], cwd=root, text=True
                ).strip(),
                "physical_parameters": configuration(root)[1],
                "selection": {h: x["circulation_selection"] for h, x in items.items()},
                "geometry_identity": {
                    h: geometry_identity(x) for h, x in items.items()
                },
                "original_gate": str(Path(G3) / "acceptance_gate.json"),
            },
        )
    return context, items


def develop(root):
    if any(
        os.environ.get(k) != "1" for k in ["OPENBLAS_NUM_THREADS", "OMP_NUM_THREADS"]
    ):
        raise ValueError("Use single-thread settings")
    out = root / DESTINATION
    context, items = prepare(root)
    runners = {
        (phase, h): MonthlyRunner(root, context, item, h, control=phase == "control")
        for phase in ["control", "model"]
        for h, item in items.items()
    }
    states = {
        (phase, h): np.where(item["data"]["active"], 0.0, np.nan)
        for phase in ["control", "model"]
        for h, item in items.items()
    }
    # Month13 is February1980, after12 completed continuous months.
    for i in range(1, 14):
        for h in items:
            before = states["control", h]
            after = runners["control", h].month(
                i,
                before,
                None,
                None,
                out / "control" / h / str(BASELINE_MONTHS[i]),
                detailed=i == 13,
            )
            states["control", h] = after
            states["model", h] = runners["model", h].month(
                i,
                states["model", h],
                before,
                after,
                out / "model" / h / str(BASELINE_MONTHS[i]),
                detailed=i == 13,
            )
            print("V02", h, i, str(BASELINE_MONTHS[i]), flush=True)
    reports = {}
    for h, item in items.items():
        with xr.open_dataset(out / "model" / h / "1980-01/states.nc") as ds:
            initial = ds.temperature_anomaly.values[-1].copy()
        with xr.open_dataset(out / "control" / h / "1980-01/states.nc") as ds:
            previous = ds.temperature_anomaly.values[-1].copy()
        with xr.open_dataset(out / "control" / h / "1980-02/states.nc") as ds:
            following = ds.temperature_anomaly.values[-1].copy()
        fine = out / "developed_check" / h
        MonthlyRunner(root, context, item, h, days=0.25).month(
            13, initial, previous, following, fine, detailed=True
        )
        report = compare(
            root,
            item,
            h,
            out / "model" / h / "1980-02",
            fine,
            f"developed_{h}",
            destination=DESTINATION,
        )
        reports[h] = report
        print("Developed gate", h, report["all_passed"], report["failures"], flush=True)
    passed = all(r["all_passed"] for r in reports.values())
    write_json(
        out / "developed_gate.json",
        {
            "passed": passed,
            "month": "1980-02",
            "days_compared": list(range(1, 30)),
            "criteria": {"rms_K": 0.005, "p99_K": 0.01, "maximum_K": 0.05},
            "failures": {h: r["failures"] for h, r in reports.items()},
            "principal_boundary": "Same one-day control endpoints, identical original monthly interpolation",
            "warm_starts": "Exact state after12 continuous monthly integrations; principal month13 reused, not rerun",
            "continue_remaining_years": passed,
            "no_policy_splicing": True,
        },
    )
    if not passed:
        write_json(
            out / "acceptance_gate.json",
            {
                "authoritative_final_gate": True,
                "accepted": False,
                "published": False,
                "reason": "Developed-state per-date temporal accuracy gate failed",
                "completed_main_months": 13,
                "completed_control_months": 13,
                "five_year_completion": False,
                "remaining_years_started": False,
                "developed_gate": "developed_gate.json",
            },
        )
    return passed
