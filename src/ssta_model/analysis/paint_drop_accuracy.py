"""Bounded advection-only timestep/native comparisons; never a historical SST run."""

import json
import shutil

import numpy as np
import xarray as xr

from ssta_model.analysis.advection_benchmarks import DAY, profile, ring
from ssta_model.analysis.circulation import ekman_pumping
from ssta_model.analysis.paint_drop_audit import centroid, great_circle, xyz
from ssta_model.core.advection_acceleration import load_kernel
from ssta_model.data.preview import aggregate
from ssta_model.data.preview_cache import prepare_cache
from ssta_model.data.wind_stress import (
    EXTERNAL,
    monthly_faces,
    prepare_faces,
    sum_faces,
)
from ssta_model.forcing.historical import reconstruct_month
from ssta_model.paint_drop import REGIONS, START, advance, integrate, load_inputs
from ssta_model.paths import resolve_path
from ssta_model.physics.masked_advection import (
    MaskedMUSCL,
    WetFaces,
    supported_geometry,
)


def metrics(state, data):
    c = centroid(state, data["area"], data["latitude"], data["longitude"])
    return {
        "peak_K": float(state[data["core"]].max()),
        "centroid": c,
        "area_above_0_001_K_m2": float(
            data["area"][(state > 0.001) & data["core"]].sum()
        ),
    }


def difference(candidate, reference, data):
    valid = data["core"] & np.isfinite(candidate) & np.isfinite(reference)
    signal = valid & ((candidate > 1e-6) | (reference > 1e-6))
    result = {}
    for name, mask in [("whole_core", valid), ("signal_above_1e_6_K_union", signal)]:
        result[name + "_area_RMS_K"] = (
            float(
                np.sqrt(
                    np.sum(
                        data["area"][mask] * (candidate[mask] - reference[mask]) ** 2
                    )
                    / data["area"][mask].sum()
                )
            )
            if mask.any()
            else None
        )
    a, b = metrics(candidate, data), metrics(reference, data)
    result.update(
        max_absolute_K=float(np.max(abs(candidate[valid] - reference[valid]))),
        candidate=a,
        reference=b,
        peak_difference_K=a["peak_K"] - b["peak_K"],
        spread_difference_km=a["centroid"]["spread_km"] - b["centroid"]["spread_km"],
        centroid_separation_km=great_circle(
            xyz(a["centroid"]["latitude"], a["centroid"]["longitude"]),
            xyz(b["centroid"]["latitude"], b["centroid"]["longitude"]),
        ),
    )
    return result


def timestep(root, region):
    cache, base, _ = prepare_cache(root)
    wind_path, _ = prepare_faces(root, cache, base["identity"])
    data, wind, _, _ = load_inputs(
        root, REGIONS[region]["hemisphere"], cache, wind_path
    )
    saved = json.loads(
        (
            root / f"runs/pinned_experiments/{region}_paint_drop/diagnostics.json"
        ).read_text()
    )
    cells = np.array(saved["initial_square"]["cells_row_column"])
    patch = np.zeros(data["core"].shape, bool)
    patch[cells[:, 0], cells[:, 1]] = True
    times = START + np.array([0, 7, 14, 21, 28, 30]) * np.timedelta64(1, "D")
    kernel = (
        load_kernel(root / "runs/advection_kernel_cache")[0]
        if shutil.which("cc")
        else None
    )
    final = []
    budgets = []
    for cfl in [0.25, 0.125, 0.0625]:
        states, records = integrate(
            data, wind, patch, times, variable=True, kernel=kernel, cfl=cfl
        )
        final.append(states[-1].copy())
        budgets.append(
            {
                "CFL": cfl,
                "maximum_relative_budget_residual": max(
                    r["relative_budget_residual"] for r in records
                ),
                "external_outward_K_m3": sum(
                    r["external_outward_K_m3"] for r in records
                ),
                "divergence_correction_K_m3": sum(
                    r["divergence_correction_K_m3"] for r in records
                ),
            }
        )
    result = {
        "region": region,
        "days": 30,
        "start": str(times[0]),
        "end": str(times[-1]),
        "snapshots": len(times),
        "CFL": [0.25, 0.125, 0.0625],
        "original_vs_half": difference(final[0], final[1], data),
        "half_vs_quarter": difference(final[1], final[2], data),
        "budgets": budgets,
        "scope": "30-day substep refinement only, with true February/March PC changes; not five-year or spatial convergence.",
    }
    output = root / "runs/paint_drop_audit" / region
    output.mkdir(parents=True, exist_ok=True)
    (output / "timestep.json").write_text(json.dumps(result, indent=2, allow_nan=False))
    return result


def spatial(root, region):
    """Seven-day real-flow comparison on identical native wet-child footprints.

    Restrict native evolution to children of the coarse core: no different open
    boundary geography or invented inflow. Both retain their existing face fluxes
    and spatial discretizations. This remains a scheme+coarsening comparison.
    """
    cache, base, _ = prepare_cache(root)
    wind_path, _ = prepare_faces(root, cache, base["identity"])
    h = REGIONS[region]["hemisphere"]
    data, wind, _, _ = load_inputs(root, h, cache, wind_path)
    with xr.open_dataset(
        resolve_path(root, "data/processed/mean_circulation_era5_1979_2025.nc")
    ) as source:
        variables = [
            "H",
            "model_cell_area",
            "model_active",
            "ocean",
            "u_geo",
            "v_geo",
            "u_Ek",
            "v_Ek",
        ]
        mean = (
            source[variables]
            .isel(
                latitude=np.flatnonzero(
                    source.latitude.values >= 20
                    if h == "north"
                    else source.latitude.values <= -20
                )
            )
            .load()
        )
    lat, lon = mean.latitude.values, mean.longitude.values
    H, area = mean.H.values, mean.model_cell_area.values
    active, ocean = mean.model_active.values == 1, mean.ocean.values == 1
    if H.shape != data["native_mapping"].shape:
        raise ValueError("Native mapping shape mismatch")
    beta = []
    for component in ["eastward", "northward"]:
        with xr.open_dataset(
            resolve_path(root, EXTERNAL) / f"{h}_{component}.nc"
        ) as source:
            beta.append(source.coefficient.sel(latitude=mean.latitude).values)
    common = np.isfinite(beta[0]).all(0) & np.isfinite(beta[1]).all(0)
    tx, ty = [reconstruct_month(data["pcs"][1], b) for b in beta]
    mx, my, _ = ekman_pumping(tx, ty, lat, lon, ocean=ocean)
    u, v = (mean.u_geo + mean.u_Ek).values, (mean.v_geo + mean.v_Ek).values
    original = supported_geometry(lat, area, H, u, v, ocean, active)
    anomaly = supported_geometry(
        lat,
        area,
        H,
        np.where(common & np.isfinite(u), mx / H, np.nan),
        np.where(common & np.isfinite(v), my / H, np.nan),
        ocean,
        active,
    )
    ef, sf = original["east"] + anomaly["east"], original["south"] + anomaly["south"]
    coarse_faces = monthly_faces(wind, data["pcs"][1], data["east"], data["south"])
    summed = sum_faces(ef, sf, lat, lon)
    relative = []
    for actual, expected in zip(summed, coarse_faces, strict=True):
        if not np.array_equal(np.isfinite(actual), np.isfinite(expected)):
            raise ValueError("Native/coarse face support differs")
        valid = np.isfinite(expected)
        error = float(
            np.max(abs(actual[valid] - expected[valid]))
            / max(np.max(abs(expected[valid])), 1)
        )
        relative.append(error)
        if error > 1e-10:
            raise ValueError(
                "Native transport sums do not reproduce cached coarse faces"
            )
    saved = json.loads(
        (
            root / f"runs/pinned_experiments/{region}_paint_drop/diagnostics.json"
        ).read_text()
    )
    cells = np.array(saved["initial_square"]["cells_row_column"])
    patch = np.zeros(data["core"].shape, bool)
    patch[cells[:, 0], cells[:, 1]] = True
    mapping = data["native_mapping"]
    shared = active & data["core"].ravel()[mapping]
    if not np.all(original["core"][shared]):
        raise ValueError("Fine active children lack common strict support")
    native_initial = np.where(active, patch.ravel()[mapping].astype(float), np.nan)
    coarse_initial = np.where(data["active"], patch.astype(float), np.nan)
    volume = area * H

    native_volume = np.bincount(
        mapping[active], weights=volume[active], minlength=data["core"].size
    ).reshape(data["core"].shape)
    np.testing.assert_allclose(
        native_volume[data["core"]],
        (data["area"] * data["H"])[data["core"]],
        rtol=1e-12,
        atol=0,
    )

    def coarsen(field):
        return aggregate(field, volume, mapping, data["H"].shape, active)

    np.testing.assert_allclose(
        coarsen(native_initial)[data["core"]],
        coarse_initial[data["core"]],
        rtol=0,
        atol=5e-15,
    )
    kernel = (
        load_kernel(root / "runs/advection_kernel_cache")[0]
        if shutil.which("cc")
        else None
    )
    fine_grid = MaskedMUSCL(
        volume, shared, ef, sf, kernel=kernel, connectivity=WetFaces(ocean)
    )
    coarse_grid = MaskedMUSCL(
        data["area"] * data["H"],
        data["core"],
        *coarse_faces,
        kernel=kernel,
        connectivity=data["connectivity"],
    )
    fine, fi = advance(fine_grid, native_initial, 7 * 86400)
    coarse, ci = advance(coarse_grid, coarse_initial, 7 * 86400)
    result = {
        "region": region,
        "days": 7,
        "start": "1979-02-01",
        "end": "1979-02-08",
        "native_resolution_degrees": 0.25,
        "coarse_resolution_degrees": 0.5,
        "face_sum_max_relative_errors": relative,
        "comparison": difference(coarse, coarsen(fine), data),
        "native_budget": fi,
        "coarse_budget": ci,
        "support": {
            "common_coarse_core_area_m2": float(data["area"][data["core"]].sum()),
            "common_fine_core_area_m2": float(area[shared].sum()),
            "natural_fine_core_area_m2": float(area[original["core"]].sum()),
            "discarded_fine_core_area_m2": float(
                area[original["core"] & ~shared].sum()
            ),
        },
        "interpretation": "Same physical wet-child initial footprints and zero incoming anomaly; native core restricted to coarse-core children. Volume-weighted aggregation for comparison. Differences combine MC truncation, subgrid stretching/narrow-flow loss and coarse transport/divergence approximations; not pure numerical diffusivity or five-year convergence. Unknown currents are never filled.",
    }
    output = root / "runs/paint_drop_audit" / region
    output.mkdir(parents=True, exist_ok=True)
    (output / "spatial.json").write_text(json.dumps(result, indent=2, allow_nan=False))
    return result


def analytical(root):
    results = []
    for sharp in [False, True]:
        for n in [64, 128]:
            initial = profile(n, sharp=sharp)
            grid = ring(n)
            final, info = grid.advance(
                initial,
                360 * DAY,
                lambda _: tuple(np.zeros(i) for i in [1, 1, n, n]),
                "muscl",
                cfl=0.25,
            )
            results.append(
                {
                    "shape": "sharp cell-average square"
                    if sharp
                    else "cell-average Gaussian",
                    "resolution_degrees": 32 / n,
                    "period_synthetic_days": 360,
                    "RMS_error_after_exact_period_K": float(
                        np.sqrt(np.mean((final - initial) ** 2))
                    ),
                    "peak_ratio": float(final.max() / initial.max()),
                    "content_change_K_m3": float(
                        np.sum(grid.volume * (final - initial))
                    ),
                    "budget": info,
                }
            )
    output = root / "runs/paint_drop_audit"
    output.mkdir(parents=True, exist_ok=True)
    (output / "analytical.json").write_text(
        json.dumps(
            {
                "source": "Existing analysis.advection_benchmarks.ring/profile; closed periodic nondivergent translation",
                "cases": results,
            },
            indent=2,
        )
    )
    return results
