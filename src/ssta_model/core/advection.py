"""Optional, baseline-conditioned global-grid pilot adapter; no new physics closure."""

import json
from pathlib import Path
from time import perf_counter

import numpy as np
import xarray as xr

from ssta_model.data.prepare import checksum
from ssta_model.physics.masked_advection import (
    MaskedMUSCL,
    WetFaces,
    supported_geometry,
)


class AdvectionStepper:
    def __init__(self, surface, valid, area, config, hemisphere, output_dir):
        options = config["advection"]
        self.cfl = options["cfl"]
        self.held = options.get("held_boundary", False)
        self.rho_cp = (
            config["parameters"]["rho_kg_m3"] * config["parameters"]["cp_j_kg_k"]
        )
        source = Path(options["circulation"])
        manifest = json.loads(source.with_suffix(".manifest.json").read_text())
        if checksum(source) != manifest["output_fingerprint"]["sha256"]:
            raise ValueError("Circulation hash differs from prepared candidate")
        with xr.open_dataset(source) as original:
            d = (
                original[
                    [
                        "H",
                        "model_active",
                        "model_cell_area",
                        "ocean",
                        "u_geo",
                        "v_geo",
                        "u_Ek",
                        "v_Ek",
                    ]
                ]
                .sel(latitude=surface.latitude)
                .load()
            )
        if (
            not np.array_equal(d.longitude, surface.longitude)
            or not np.array_equal(d.H, surface.H, equal_nan=True)
            or not np.array_equal(d.model_active.values == 1, valid)
            or not np.array_equal(d.model_cell_area, area)
        ):
            raise ValueError(
                "Circulation grid/H/active domain/area differs from SST model"
            )
        geometry = supported_geometry(
            surface.latitude.values,
            area.values,
            surface.H.values,
            d.u_geo.values + d.u_Ek.values,
            d.v_geo.values + d.v_Ek.values,
            d.ocean.values == 1,
            valid,
        )
        kernel = None
        self.acceleration = {"engine": options.get("engine", "numpy")}
        if options.get("engine", "numpy") == "c":
            from ssta_model.core.advection_acceleration import load_kernel

            kernel, metadata = load_kernel()
            self.acceleration.update(metadata)
        self.grid = MaskedMUSCL(
            area.values * surface.H.values,
            geometry["core"],
            geometry["east"],
            geometry["south"],
            kernel=kernel,
            connectivity=WetFaces(d.ocean.values),
        )
        self.core = geometry["core"]
        self.acceleration["masked_advection"] = self.grid.operator_identity()
        self.valid = valid
        baseline_path = Path(options["baseline_directory"]) / f"{hemisphere}_sst.nc"
        require_saved_baseline(baseline_path)
        self.baseline = xr.open_dataset(baseline_path)
        try:
            baseline = self.baseline
            if (
                not np.array_equal(baseline.latitude, surface.latitude)
                or not np.array_equal(baseline.longitude, surface.longitude)
                or not np.array_equal(baseline.H, surface.H, equal_nan=True)
                or not np.array_equal(baseline.input_valid.values == 1, valid)
            ):
                raise ValueError("Baseline boundary grid, H or domain differs")
            original_config = json.loads(baseline.attrs["configuration_json"])
            for key in [
                "parameters",
                "surface_damping",
                "physics",
                "initial_conditions",
                "mixed_layer_depth",
                "inputs",
            ]:
                if original_config[key] != config[key]:
                    raise ValueError(f"Baseline boundary configuration mismatch: {key}")
            for kind in ["pcs", "regression"]:
                # The baseline provenance binds exactly the saved PC sequence/maps.
                filename = f"{hemisphere}_{kind}.nc"
                provenance = json.loads(baseline.attrs["provenance_json"])
                if (
                    checksum(Path(config["inputs"]["directory"]) / filename)
                    != provenance["inputs"][filename]["sha256"]
                ):
                    raise ValueError("Boundary forcing provenance mismatch")
            labels = baseline.forcing_month.values[:23]
            expected = np.arange(
                np.datetime64("1979-02"), np.datetime64("1981-01")
            ).astype(str)
            times = (
                np.arange(np.datetime64("1979-03"), np.datetime64("1981-02"))
            ).astype("datetime64[ns]")
            if not np.array_equal(labels, expected) or not np.array_equal(
                baseline.time.values[:23], times
            ):
                raise ValueError("Boundary timestamps/forcing labels differ")
            initial = baseline.initial_sst_anomaly.values
            self.previous = initial.astype(float)
            self.initial = initial.copy()
            self.index = 0
            self._boundary_month = None
            self._offset = 0.0
            self.elapsed = 0.0
            self.boundary_left = self.grid.native_left[self.grid.open]
            self.boundary_right = self.grid.native_right[self.grid.open]
            masks = {
                name: (("latitude", "longitude"), geometry[name].astype("i1"))
                for name in [
                    "vector",
                    "faces",
                    "stencil",
                    "core",
                    "halo",
                    "second_halo",
                    "original_physics_only",
                ]
            }
            xr.Dataset(
                masks,
                coords={"latitude": surface.latitude, "longitude": surface.longitude},
                attrs={
                    "definition": "vector=complete velocity; faces=all incident known; stencil=eligible MC stencil with coastal fallback; core=stencil plus supported exterior ring; halo=first ocean ring; second_halo=second cardinal ocean ring",
                    "unknown_ocean": "never a wall or zero-filled velocity; core eroded until all used faces supported",
                    "acceleration_json": json.dumps(self.acceleration),
                },
            ).to_netcdf(
                output_dir / f"{hemisphere}_advection_coverage.nc",
                encoding={k: {"zlib": True} for k in masks},
            )
            self.coverage = {
                name: {
                    "cells": int(geometry[name].sum()),
                    "area_km2": float(area.values[geometry[name]].sum() / 1e6),
                }
                for name in masks
            }
            self.coverage["parent"] = {
                "cells": int(valid.sum()),
                "area_km2": float(area.values[valid].sum() / 1e6),
            }
        except BaseException:
            self.baseline.close()
            raise

    def __enter__(self):
        return self

    def __exit__(self, *exc):
        self.baseline.close()

    def step(self, state, month, start, end, duration):
        return self.substep(
            state,
            month,
            start,
            end,
            duration,
            offset=0.0,
            month_duration=duration,
            final=True,
        )

    def substep(
        self, state, month, start, end, duration, *, offset, month_duration, final
    ):
        wall = perf_counter()
        if duration <= 0 or offset < 0 or offset + duration > month_duration + 1e-8:
            raise ValueError("Invalid coupling subinterval")
        if not np.isclose(offset, self._offset, rtol=0, atol=1e-8):
            raise ValueError("Non-contiguous boundary subinterval")
        b = self.baseline
        if str(b.forcing_month.values[self.index]) != str(month) or b.time.values[
            self.index
        ] != end.astype("datetime64[ns]"):
            raise ValueError("Boundary month mismatch")
        bounds = b.time_bounds.values[self.index]
        if not np.array_equal(
            bounds, [start.astype("datetime64[ns]"), end.astype("datetime64[ns]")]
        ):
            raise ValueError("Boundary interval mismatch")
        if self._boundary_month is None:
            self._following = b.sst_anomaly.isel(time=self.index).values.astype(float)
            self._boundary_month = str(month)
        if self._boundary_month != str(month):
            raise ValueError("Previous boundary month not completed")
        following = self._following
        if (
            not np.isfinite(following[self.valid]).all()
            or not np.isfinite(self.previous[self.valid]).all()
        ):
            raise ValueError("Missing prescribed baseline state")

        def faces(a):
            flat = a.ravel()
            return 0.5 * (flat[self.boundary_left] + flat[self.boundary_right])

        g0, g1 = faces(self.previous), faces(following)

        def boundary(seconds):
            fraction = 0.0 if self.held else (offset + seconds) / month_duration
            if not -1e-12 <= fraction <= 1 + 1e-12:
                raise ValueError("Boundary extrapolation forbidden")
            return ((1 - fraction) * g0 + fraction * g1,)

        new, info = self.grid.step(state, duration, boundary, self.cfl)
        if (
            info["relative_budget_residual"] > 1e-10
            or not np.isfinite(new[self.valid]).all()
        ):
            raise RuntimeError("Advection budget/nonfinite failure")
        if not np.array_equal(new[~self.core], state[~self.core], equal_nan=True):
            raise RuntimeError("Advection changed a non-core cell")
        self._offset = offset + duration
        if final:
            if not np.isclose(self._offset, month_duration, rtol=0, atol=1e-8):
                raise ValueError("Boundary month ended prematurely")
            self.previous = following
            self.index += 1
            self._boundary_month = None
            self._offset = 0.0
        self.elapsed += perf_counter() - wall
        return new, {"advection_" + k: v for k, v in info.items()}


def require_saved_baseline(path):
    """Legacy prescribed inflow must be explicitly regenerated after retirement."""
    if not Path(path).is_file():
        raise FileNotFoundError(
            f"Retired/missing prescribed baseline: {path}. "
            "Regenerate with python experiments/run_historical_surface_flux.py "
            "--config configs/historical_surface_flux_bilinear_h.toml before "
            "running legacy global pilots. Static and current previews do not need it."
        )
