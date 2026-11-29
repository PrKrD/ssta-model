"""Offline synthetic anomaly experiment using the unmodified preview MUSCL operator."""

import json
import resource
import shutil
import subprocess
from pathlib import Path
from time import perf_counter

import numpy as np
import xarray as xr

from ssta_model.core.advection_acceleration import load_kernel
from ssta_model.data.prepare import checksum
from ssta_model.data.preview_cache import load_cached, prepare_cache
from ssta_model.data.wind_stress import load_faces, monthly_faces, prepare_faces
from ssta_model.physics.masked_advection import MaskedMUSCL

START = np.datetime64("1979-02-01", "s")
END = np.datetime64("1984-02-01", "s")
DURATION_DAYS = int((END - START) / np.timedelta64(1, "D"))
DAYS = [*range(0, DURATION_DAYS, 7), DURATION_DAYS]
LABEL = "Synthetic Atlantic anomaly · horizontal advection only · five-year simulation"


def snapshot_times():
    return START + np.array(DAYS) * np.timedelta64(1, "D")


def intervals(times):
    """Split snapshots at actual Gregorian month boundaries; no month averaging."""
    for index, (start, end) in enumerate(zip(times[:-1], times[1:], strict=True), 1):
        while start < end:
            month = start.astype("datetime64[M]")
            stop = min(end, (month + 1).astype("datetime64[s]"))
            yield index, start, stop, int(month - np.datetime64("1979-01", "M"))
            start = stop


def choose_patch(data, variable_core):
    """Nearest integer centre to 40N,40W, with complete 4° square plus 2° buffer.

    Predeclared central Atlantic search: centres 36–44N, 46–34W. No transport
    speed or resulting animation enters selection; ties sort latitude/longitude.
    """
    lat = data["latitude"][:, None]
    lon = ((data["longitude"] + 180) % 360 - 180)[None, :]
    candidates = sorted(
        ((y, x) for y in range(36, 45) for x in range(-46, -33)),
        key=lambda c: ((c[0] - 40) ** 2 + (c[1] + 40) ** 2, c),
    )
    for y, x in candidates:
        patch = (abs(lat - y) < 2) & (abs(lon - x) < 2)
        buffer = (abs(lat - y) < 4) & (abs(lon - x) < 4)
        if patch.sum() != 64 or not np.all((data["core"] & variable_core)[buffer]):
            continue
        rows, cols = np.where(patch)
        return patch, {
            "centre_latitude": y,
            "centre_longitude": x,
            "bounds_degrees": {
                "south": y - 2,
                "north": y + 2,
                "west": x - 2,
                "east": x + 2,
            },
            "selection": "Nearest integer centre to (40,-40), latitude/longitude tie break; 36..44N, -46..-34E search; full square and 2-degree surrounding buffer in both fixed cores",
            "cells_row_column": np.column_stack([rows, cols]).tolist(),
            "cell_centres_lat_lon": np.column_stack(
                [data["latitude"][rows], ((data["longitude"][cols] + 180) % 360 - 180)]
            ).tolist(),
            "initial_cells": int(patch.sum()),
            "supported_area_m2": float(data["area"][patch].sum()),
        }
    raise ValueError(
        "No fully supported initial square in declared Atlantic search region"
    )


def advance(grid, field, seconds, *, cfl=0.25):
    """Zero incoming anomaly, natural outgoing flux. No historical boundary states."""
    packed, info = grid.advance(
        field.ravel()[grid.active],
        seconds,
        lambda _: (np.zeros(grid.open.sum()),),
        "muscl",
        cfl=cfl,
    )
    if info["relative_budget_residual"] > 1e-10:
        raise RuntimeError("Paint-drop discrete advection budget failed")
    if info["minimum"] < -2e-11 or info["maximum"] > 1 + 2e-11:
        raise RuntimeError("Paint-drop violated initial/inflow envelope")
    result = field.copy()
    result.ravel()[grid.active] = packed
    return result, info


def diagnostics(field, data):
    value = np.where(data["active"], field, 0.0)
    area, volume = data["area"], data["area"] * data["H"]
    weight = value * area
    total = weight.sum()
    lat = data["latitude"][:, None]
    lon = np.deg2rad(data["longitude"])[None, :]
    centre_lat = float((weight * lat).sum() / total)
    centre_lon = float(
        np.rad2deg(
            np.arctan2((weight * np.sin(lon)).sum(), (weight * np.cos(lon)).sum())
        )
    )
    delta_lon = lon - np.deg2rad(centre_lon)
    angle = 2 * np.arcsin(
        np.sqrt(
            np.clip(
                np.sin(np.deg2rad(lat - centre_lat) / 2) ** 2
                + np.cos(np.deg2rad(lat))
                * np.cos(np.deg2rad(centre_lat))
                * np.sin(delta_lon / 2) ** 2,
                0,
                1,
            )
        )
    )
    return {
        "centre_latitude": centre_lat,
        "centre_longitude": centre_lon,
        "rms_spread_km": float(np.sqrt((weight * (6371 * angle) ** 2).sum() / total)),
        "minimum_K": float(field[data["active"]].min()),
        "peak_K": float(field[data["active"]].max()),
        "positive_footprint_area_m2_above_1e_6_K": float(area[value > 1e-6].sum()),
        "intermediate_area_m2_1e_6_to_1_minus_1e_6_K": float(
            area[(value > 1e-6) & (value < 1 - 1e-6)].sum()
        ),
        "volume_weighted_anomaly_K_m3": float(np.nansum(volume * value)),
    }


def integrate(data, wind, patch, times, *, variable, kernel=None):
    np.testing.assert_array_equal(data["core"], wind["core"])
    state = np.where(data["active"], patch.astype(float), np.nan)
    frames = np.empty((len(times), *state.shape), dtype="f8")
    frames[0] = state
    records = []
    grid, previous_month = None, None
    for index, start, stop, month in intervals(times):
        if previous_month != month:
            faces = (
                monthly_faces(wind, data["pcs"][month], data["east"], data["south"])
                if variable
                else (data["east"], data["south"])
            )
            grid = MaskedMUSCL(
                data["area"] * data["H"], data["core"], *faces, kernel=kernel
            )
            previous_month = month
        state, info = advance(
            grid, state, float((stop - start) / np.timedelta64(1, "s"))
        )
        records.append(
            {"start": str(start), "end": str(stop), "pc_index": month, **info}
        )
        if stop == times[index]:
            frames[index] = state
    return frames, records


def run(root):
    root = Path(root).resolve()
    destination = root / "runs/pinned_experiments/atlantic_paint_drop"
    if destination.exists():
        raise FileExistsError(
            "Pinned output already exists; verify it rather than overwrite scientific evidence"
        )
    started = perf_counter()
    cache, base, prep = prepare_cache(root)
    wind_path, wind_manifest = prepare_faces(root, cache, base["identity"])
    kernel, acceleration = None, {"engine": "numpy"}
    if shutil.which("cc"):
        kernel, acceleration = load_kernel(root / "runs/advection_kernel_cache")
        acceleration["engine"] = "c"
    north, _, north_weights = load_cached(cache, "north")
    wind = load_faces(wind_path, "north")
    patch, patch_info = choose_patch(north, wind["core"])
    times = snapshot_times()
    # Southern zero background is an exact invariant of the same linear operator.
    # It cannot communicate with NH across the unsupported tropical gap.
    grids = json.loads(
        (root / "frontend/public/data/static/manifest.json").read_text()
    )["grid"]
    denominator = np.asarray(
        north_weights @ north["core"].ravel().astype(float)
    ).ravel()
    south, _, south_weights = load_cached(cache, "south")
    denominator += south_weights @ south["core"].ravel().astype(float)
    # Use original standardized PCs without refitting or changing normalization.
    pc_source = root / "data/processed/north_pcs.nc"
    with xr.open_dataset(pc_source) as original:
        selected = original.sel(time=slice("1979-01-01", "1984-01-01"))
        expected = np.arange("1979-01", "1984-02", dtype="datetime64[M]")
        if not np.array_equal(
            selected.time.values.astype("datetime64[M]"), expected
        ) or not np.array_equal(selected["mode"], np.arange(1, 13)):
            raise ValueError("Five-year historical PC calendar/modes differ")
        pcs = selected.standardized_pc.values.copy()
        pc_attributes = json.loads(
            json.dumps(
                dict(original.attrs),
                default=lambda value: value.tolist()
                if isinstance(value, np.ndarray)
                else value.item(),
            )
        )
    np.testing.assert_array_equal(pcs[:24], north["pcs"])
    if not np.isfinite(pcs).all():
        raise ValueError("Missing historical PC values")
    north["pcs"] = pcs
    initial = np.where(north["active"], patch.astype(float), np.nan)
    # This short refinement gate precedes the complete five-year integration.
    february_faces = monthly_faces(wind, pcs[1], north["east"], north["south"])
    grid = MaskedMUSCL(
        north["area"] * north["H"], north["core"], *february_faces, kernel=kernel
    )
    refined = [
        advance(grid, initial, 7 * 86400, cfl=c)[0] for c in [0.25, 0.125, 0.0625]
    ]
    errors = [
        float(np.sqrt(np.mean((a[north["core"]] - b[north["core"]]) ** 2)))
        for a, b in zip(refined[:-1], refined[1:], strict=True)
    ]
    if errors[1] > errors[0]:
        raise RuntimeError("Short timestep refinement failed")
    summary = {
        "seven_day_refinement": {
            "CFL": [0.25, 0.125, 0.0625],
            "successive_RMS_K": errors,
        },
        "pc_calendar": {
            "first_applied_month": "1979-02",
            "last_applied_month": "1984-01",
            "source_sha256": checksum(pc_source),
            "attributes": pc_attributes,
        },
    }
    destination.mkdir(parents=True)
    for case, variable in [("variable", True)]:
        clock = perf_counter()
        frames, records = integrate(
            north, wind, patch, times, variable=variable, kernel=kernel
        )
        folder = destination / case
        (folder / "frames").mkdir(parents=True)
        # Native-to-preview aggregation is already in the validated cache; these
        # snapshots retain the solver grid as well as the unchanged viewer tiles.
        np.savez_compressed(
            folder / "states.npz",
            anomaly=frames,
            timestamps=times,
            latitude=north["latitude"],
            longitude=north["longitude"],
            core=north["core"],
            active=north["active"],
        )
        files = []
        midpoint = START + (END - START) // 2
        reference_index = int(np.argmin(abs(times - midpoint)))
        colour_reference = None
        for i, state in enumerate(frames):
            value = north_weights @ np.where(north["core"], state, 0.0).ravel()
            displayed = np.full(len(denominator), np.nan)
            np.divide(value, denominator, out=displayed, where=denominator > 0)
            if i == reference_index:
                finite = displayed[np.isfinite(displayed)]
                percentiles = (
                    np.percentile(finite, [2, 98])
                    if finite.size
                    else np.array([np.nan, np.nan])
                )
                colour_reference = {
                    "index": i,
                    "timestamp": str(times[i]) + "Z",
                    "true_midpoint": str(midpoint) + "Z",
                    "p2": float(percentiles[0])
                    if np.isfinite(percentiles[0])
                    else None,
                    "p98": float(percentiles[1])
                    if np.isfinite(percentiles[1])
                    else None,
                    "policy": "Fixed 0–1 K sequential reference: sparse anomaly percentiles are degenerate or unsuitable; never rescale with decay",
                }
            path = folder / f"frames/{i:04d}.bin"
            displayed.astype("<f4").tofile(path)
            files.append({"file": f"frames/{i:04d}.bin", "sha256": checksum(path)})
        stats = [diagnostics(frame, north) for frame in frames]
        external = sum(r["external_outward_K_m3"] for r in records)
        correction = sum(r["divergence_correction_K_m3"] for r in records)
        change = (
            stats[-1]["volume_weighted_anomaly_K_m3"]
            - stats[0]["volume_weighted_anomaly_K_m3"]
        )
        residual = change + external - correction
        relative = abs(residual) / max(abs(change), abs(external), abs(correction), 1.0)
        if relative > 1e-10:
            raise RuntimeError("Integrated paint-drop budget failed")
        manifest = {
            "format": "sst-paint-drop-f32-v2",
            "name": "📌 Atlantic Paint Drop",
            "grid": grids,
            "description": LABEL
            + ". Zero incoming anomaly at supported-core open boundaries; unsupported ocean is not a coastline. Numerical mixing only; no physical diffusion.",
            "timestamps": [str(t) + "Z" for t in times],
            "elapsedDays": DAYS,
            "frameLabels": [
                f"Day {d} · {str(t).replace('T', ' ')} UTC"
                for d, t in zip(DAYS, times, strict=True)
            ],
            "frames": files,
            "colorScale": {"type": "sequential", "minimum": 0, "maximum": 1},
            "colourReference": colour_reference,
            "metadata": {
                "initial_square": patch_info,
                "circulation": "mean + monthly PC Ekman" if variable else "fixed mean",
                "source_grid": "Existing volume-consistent 0.5-degree preview",
                "display": "Supported-core spherical wet-footprint overlap on unchanged viewer grid; zero differs from missing circulation support",
                "southern_hemisphere": "Identically zero invariant, no cross-tropical connection; displayed on existing SH core",
            },
        }
        (folder / "manifest.json").write_text(
            json.dumps(manifest, separators=(",", ":"), allow_nan=False)
        )
        summary[case] = {
            "frames": stats,
            "intervals": records,
            "external_outward_K_m3": external,
            "divergence_correction_K_m3": correction,
            "content_change_K_m3": change,
            "budget_residual_K_m3": residual,
            "relative_budget_residual": relative,
            "maximum_CFL": max(r["max_absolute_face_CFL"] for r in records),
            "runtime_seconds": perf_counter() - clock,
        }
    summary.update(
        initial_square=patch_info,
        model_version={
            "format": "sst-paint-drop-f32-v2",
            "git_base": subprocess.check_output(
                ["git", "rev-parse", "HEAD"], cwd=root, text=True
            ).strip(),
            "working_source_identity": "Exact source hashes recorded below, including changes after git_base",
        },
        duration_days=DURATION_DAYS,
        start=str(START) + "Z",
        end=str(END) + "Z",
        numerical_settings={
            "scheme": "MUSCL-MC / SSP-RK2",
            "CFL_limit": 0.25,
            "integration_dtype": "float64",
            "snapshot_interval_days": 7,
            "longitude": "periodic",
            "stress": "fixed within each Gregorian month",
        },
        colour_reference=colour_reference,
        frame_count=len(times),
        initialization="Single +1 K top-hat; zero elsewhere on active ocean; no recurring injection",
        equation="V_i dT_i/dt = -sum_f F_if (T_face - T_i)",
        disabled=[
            "atmospheric forcing",
            "surface damping",
            "diffusion",
            "obduction",
            "subduction exchange",
            "ERA5 initialization",
            "subsurface memory",
        ],
        boundary="Zero incoming anomaly; outgoing flux leaves supported core, physical land faces remain zero",
        static_identity=base["identity"],
        pc_ekman_identity=wind_manifest["identity"],
        cache_reused=prep["reused"],
        acceleration=acceleration,
        seconds=perf_counter() - started,
        peak_rss_bytes=resource.getrusage(resource.RUSAGE_SELF).ru_maxrss,
    )
    summary["sources"] = {
        "static": base,
        "wind": wind_manifest,
        "code_sha256": {
            str(p.relative_to(root)): checksum(p)
            for p in [
                Path(__file__),
                root / "src/ssta_model/physics/masked_advection.py",
                root / "src/ssta_model/physics/advection.py",
                root / "src/ssta_model/physics/muscl_kernel.c",
                root / "experiments/run_atlantic_paint_drop.py",
                root / "src/ssta_model/data/wind_stress.py",
                root / "src/ssta_model/core/advection_acceleration.py",
            ]
        },
    }
    (destination / "diagnostics.json").write_text(
        json.dumps(summary, indent=2, allow_nan=False)
    )
    integrity = {
        str(p.relative_to(destination)): checksum(p)
        for p in destination.rglob("*")
        if p.is_file()
    }
    (destination / "integrity.json").write_text(json.dumps(integrity, indent=2))
    print(
        json.dumps(
            {
                k: summary[k]
                for k in [
                    "initial_square",
                    "duration_days",
                    "frame_count",
                    "start",
                    "end",
                    "seven_day_refinement",
                    "seconds",
                    "peak_rss_bytes",
                ]
            },
            indent=2,
        )
    )
    return summary
