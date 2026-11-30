"""Standalone fixed-field viewer assets, built only from authoritative inputs.

No model integration, monthly ERA5 loading, or dependency on historical results.
"""

import json
from pathlib import Path

import numpy as np
import xarray as xr

from ssta_model.paths import resolve_path, source_key
from ssta_model.physics.masked_advection import supported_geometry

from .comparison_export import comparison_bins
from .obduction import coarse_obduction
from .prepare import checksum
from .preview import preview_inputs
from .preview_cache import footprint_weights

YEAR_SECONDS = 365.25 * 86400


def display_geometry(root):
    counts = np.zeros(259200, int)
    for hemisphere in ("north", "south"):
        with (
            xr.open_dataset(
                resolve_path(root, f"data/processed/{hemisphere}_surface.nc")
            ) as old,
            xr.open_dataset(
                resolve_path(
                    root, f"data/processed/{hemisphere}_surface_h_era5_bilinear.nc"
                )
            ) as selected,
        ):
            for coordinate in ("latitude", "longitude"):
                np.testing.assert_array_equal(old[coordinate], selected[coordinate])
            bins = comparison_bins(selected.latitude, selected.longitude)
            union = (np.isfinite(old.H) & (old.H > 0)) | (
                np.isfinite(selected.H) & (selected.H > 0)
            )
            counts += np.bincount(bins[union.values], minlength=259200)
    keys = np.flatnonzero(counts)
    return {
        "id": "diffusion-comparison-0.5deg",
        "cells": [
            {
                "id": f"comparison-{k}",
                "west": -180 + int(k % 720) / 2,
                "east": -180 + int(k % 720 + 1) / 2,
                "south": -90 + int(k // 720) / 2,
                "north": -90 + int(k // 720 + 1) / 2,
                "nativeCellCount": int(counts[k]),
            }
            for k in keys
        ],
    }, keys


def weighted_mean(matrix, values, valid):
    valid = np.asarray(valid, bool) & np.isfinite(values)
    denominator = np.asarray(matrix @ valid.ravel().astype(float)).ravel()
    numerator = matrix @ np.where(valid, values, 0).ravel()
    result = np.full(len(denominator), np.nan)
    np.divide(numerator, denominator, out=result, where=denominator > 0)
    return result, denominator


def build_static(root):
    root = Path(root).resolve()
    destination = root / "frontend/public/data/static"
    destination.mkdir(parents=True, exist_ok=True)
    grid, keys = display_geometry(root)
    accum = {}

    def add(key, numerator, denominator):
        if key not in accum:
            accum[key] = [np.zeros(len(keys)), np.zeros(len(keys))]
        accum[key][0] += numerator
        accum[key][1] += denominator

    sources = [resolve_path(root, "data/processed/mean_circulation_era5_1979_2025.nc")]
    sources += [
        resolve_path(root, f"data/processed/{h}_{kind}.nc")
        for h in ("north", "south")
        for kind in ("surface", "surface_h_era5_bilinear")
    ]
    fingerprints = {source_key(root, p): checksum(p) for p in sources}
    with xr.open_dataset(sources[0]) as original:
        if original.S_u.attrs["units"] != "m s-1" or original.H.attrs["units"] != "m":
            raise ValueError("Unexpected authoritative circulation units")
        for hemisphere in ("north", "south"):
            latitude = (
                np.arange(90, 19.9, -0.25)
                if hemisphere == "north"
                else np.arange(-20, -90.1, -0.25)
            )
            d = original.sel(latitude=latitude).load()
            area, H = d.model_cell_area.values, d.H.values
            active, ocean = d.model_active.values == 1, d.ocean.values == 1
            with xr.open_dataset(
                resolve_path(
                    root, f"data/processed/{hemisphere}_surface_h_era5_bilinear.nc"
                )
            ) as selected:
                np.testing.assert_array_equal(selected.H, H)
            u, v = (d.u_geo + d.u_Ek).values, (d.v_geo + d.v_Ek).values
            velocity = active & np.isfinite(u) & np.isfinite(v)
            geom = supported_geometry(latitude, area, H, u, v, ocean, active)
            source = dict(
                latitude=latitude,
                longitude=d.longitude.values,
                area=area,
                H=H,
                active=active,
                ocean=ocean,
                initial=np.zeros_like(H),
                following=np.zeros_like(H),
                beta=np.zeros((1, *H.shape)),
                pc=np.zeros(1),
                **geom,
            )
            coarse = preview_inputs(source, 2)
            obd = coarse_obduction(
                d.S_u.values,
                H,
                area,
                active,
                d.valid_S_u.values == 1,
                coarse["mapping"],
                coarse["area"],
                coarse["H"],
            )
            native_weights = footprint_weights(
                latitude,
                d.longitude.values,
                area,
                np.ones_like(active),
                np.arange(active.size).reshape(active.shape),
                keys,
            )
            active_area = native_weights @ active.ravel().astype(float)
            full_area = np.asarray(native_weights.sum(axis=1)).ravel()
            coarse_weights = footprint_weights(
                latitude, d.longitude.values, area, active, coarse["mapping"], keys
            )

            def scalar(key, values, valid, matrix=native_weights):
                means, denominator = weighted_mean(matrix, values, valid)
                add(key, np.nan_to_num(means) * denominator, denominator)

            scalar("depth", H, np.isfinite(H) & (H > 0))
            for key, mask in [("active", active), ("ocean", ocean)]:
                add(key, native_weights @ mask.ravel().astype(float), full_area)
            for key, mask in [
                ("velocity_support", velocity),
                ("native_core", geom["core"]),
            ]:
                add(
                    key,
                    native_weights @ (mask & active).ravel().astype(float),
                    active_area,
                )
            add(
                "preview_core",
                coarse_weights @ coarse["core"].ravel().astype(float),
                active_area,
            )
            supported = obd["obduction_supported"]
            # Area fractions preserve unsupported, known-zero and positive support separately.
            for key, mask in [
                ("obduction_support", supported),
                ("obduction_zero", obd["obduction_zero"]),
                ("obduction_positive", obd["obduction_positive"]),
            ]:
                add(key, coarse_weights @ mask.ravel().astype(float), active_area)
            # Coarse lambda is volume-weighted before Gamma=rho cp H lambda.
            scalar("obduction_gamma", obd["obduction_gamma"], supported, coarse_weights)
            scalar("u", u, velocity)
            scalar("v", v, velocity)
            scalar("subduction", d.S_u.values, active & (d.valid_S_u.values == 1))
    values = {}
    for key, (num, den) in accum.items():
        value = np.full(len(keys), np.nan)
        np.divide(num, den, out=value, where=den > 0)
        values[key] = value
    values["speed"] = np.hypot(values.pop("u"), values.pop("v"))
    # Conversion for visualisation only; authoritative S_u remains m/s.
    values["subduction"] *= YEAR_SECONDS
    definitions = [
        (
            "depth",
            "Mixed-layer depth H",
            "m",
            "sequential",
            "Selected bilinear de Boyer Montégut (2023) maximum monthly MLD. Native finite-H wet-footprint area mean; limited baseline-containing-cell polar retention beyond ±89.5°. No seasonal evolution.",
        ),
        (
            "active",
            "Active SST model domain",
            "fraction",
            "sequential",
            "Native 0.25° active fraction of full displayed footprints. Compare ocean fraction: ocean minus active is inactive ocean; one minus ocean is land. Bare globe outside unchanged H tiles is not a model-domain claim.",
        ),
        (
            "ocean",
            "ERA5 ocean fraction",
            "fraction",
            "sequential",
            "ERA5 lsm < 0.5 ocean fraction of displayed footprints. 0 = land, 1 = ocean. Inactive ocean fraction = ocean minus active; tropical tiles are absent from the preserved extratropical geometry.",
        ),
        (
            "velocity_support",
            "Mean velocity availability · native 0.25°",
            "fraction",
            "sequential",
            "Combined geostrophic plus Ekman vector available over this fraction of active ocean. Availability does not imply a complete MUSCL stencil.",
        ),
        (
            "native_core",
            "MUSCL core · native 0.25°",
            "fraction",
            "sequential",
            "Actual supported native MUSCL core, divided by active-ocean footprint area. Unsupported ocean keeps surface forcing and diffusion.",
        ),
        (
            "preview_core",
            "MUSCL core · preview 0.5°",
            "fraction",
            "sequential",
            "Actual strict coarse MUSCL stencil from the same preview_inputs calculation as interactive runs. Wet-footprint supported-area fraction, not native coverage.",
        ),
        (
            "obduction_support",
            "Obduction support · preview 0.5°",
            "fraction",
            "sequential",
            "Strict complete-active-child S_u support. 0 = unsupported, not zero obduction. Compare known-zero and positive fractions; their sum equals support.",
        ),
        (
            "obduction_zero",
            "Known-zero obduction · preview 0.5°",
            "fraction",
            "sequential",
            "Supported active-ocean area with exactly zero candidate exchange, divided by all active area. Unsupported area is excluded from the numerator; compare support.",
        ),
        (
            "obduction_positive",
            "Positive obduction · preview 0.5°",
            "fraction",
            "sequential",
            "Supported positive-exchange active-ocean area divided by all active area. Support minus this equals known-zero exchange; missing support is never filled.",
        ),
        (
            "obduction_gamma",
            "Equivalent obduction damping Γ_obd",
            "W m⁻² K⁻¹",
            "sequential",
            "Candidate zero-subsurface-anomaly reservoir closure. Preview lambda=sum[A max(-S_u,0)]/sum[AH], Gamma=rho cp H lambda. Supported-area overlap mean of that coarse coefficient. Missing is unavailable, exact zero is supported zero. Display limits may saturate colours; physical values are unmodified.",
        ),
        (
            "speed",
            "Mean circulation speed",
            "m/s",
            "sequential",
            "Native combined mean geostrophic + Ekman velocity: aggregate both components on common supported wet-footprint area, then compute magnitude. Diagnostic on display tiles, not the preview face-transport velocity. Maximenko 1992–2002 and ERA5 1979–2025 are noncoeval.",
        ),
        (
            "subduction",
            "Total subduction / obduction S_u",
            "m/year",
            "diverging",
            "Native prepared S_u=-div(H v_geo)-w_Ek. Positive is downward subduction; negative is obduction. Supported-area weighted signed diagnostic, not a new conservative divergence on the display grid. Display conversion uses 365.25 days/year; source remains m/s.",
        ),
    ]
    fields = []
    for key, name, units, scale, description in definitions:
        path = destination / f"{key}.bin"
        values[key].astype("<f4").tofile(path)
        finite = np.sort(values[key][np.isfinite(values[key])])
        if units == "fraction":
            if finite.min() < -1e-12 or finite.max() > 1 + 1e-12:
                raise ValueError(f"Invalid fraction: {key}")
            # Fixed fraction limits, including true zero and one.
            population = [0, 0, 1, 1]
        else:
            population = sorted(
                [*finite[:: max(1, len(finite) // 4096)].tolist(), float(finite[-1])]
            )
        fields.append(
            dict(
                id=key,
                name=name,
                units=units,
                colorScale=scale,
                description=description,
                file=path.name,
                sha256=checksum(path),
                population=population,
            )
        )
    manifest = {
        "format": "sst-static-f32-v1",
        "grid": grid,
        "fields": fields,
        "source_sha256": fingerprints,
        "description": "Fixed scientific inputs; no simulation or monthly observations loaded. Existing display geometry and coastline tile membership retained. Uniform native wet fraction within spherical footprints; no missing-field extrapolation.",
    }
    (destination / "manifest.json").write_text(
        json.dumps(manifest, separators=(",", ":"), allow_nan=False)
    )
    for p in sources:
        if checksum(p) != fingerprints[source_key(root, p)]:
            raise ValueError("Scientific input changed during static export")
    return manifest


def comparison_template(root, *, months=None):
    """Calendar and fixed display limits for NEW runs, independent of retired cubes."""
    source = json.loads(
        (Path(root) / "frontend/public/data/static/manifest.json").read_text()
    )
    depth = next(f for f in source["fields"] if f["id"] == "depth")
    months = (
        np.arange("1979-01", "1981-01", dtype="datetime64[M]")
        if months is None
        else np.asarray(months, dtype="datetime64[M]")
    )
    return dict(
        format="sst-comparison-f32-v4",
        grid=source["grid"],
        months=months.astype(str).tolist(),
        timestamps=[str(m + 1) + "-01T00:00:00Z" for m in months],
        frameLabels=[
            str(m)
            + (
                " · ERA5 initial state"
                if i == 0
                else " · model interval-end / ERA5 monthly mean"
            )
            for i, m in enumerate(months)
        ],
        staticDepth={"file": "depth.bin", "sha256": depth["sha256"]},
        depthDescription=depth["description"],
        populations={
            "sst": [-3, -2, -1, 0, 1, 2, 3],
            "difference": [-3, -2, -1, 0, 1, 2, 3],
            "depth": depth["population"],
        },
    )
