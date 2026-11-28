"""Read saved monthly pilot fields, never integrate or regenerate scientific inputs."""

import json
from contextlib import ExitStack
from pathlib import Path

import numpy as np
import xarray as xr

from ssta_model.analysis.circulation_sensitivity import periodic_labels
from ssta_model.data.prepare import checksum
from ssta_model.physics.masked_advection import neighbours


def interior_masks(core, ocean, rings=12):
    """Cardinal ocean rings from artificial edges, without eroding physical coasts."""
    current = core.copy()
    distance = np.full(core.shape, -1, dtype=int)
    interior = None
    for ring in range(rings):
        following = current.copy()
        for neighbour in neighbours(current | ~ocean):
            following &= neighbour
        distance[current & ~following] = ring
        current = following
        if ring == 3:
            interior = current.copy()
    distance[current] = rings
    return interior, distance


def metric(a, b, weights):
    finite = np.isfinite(a) & np.isfinite(b)
    a, b, weights = a[finite], b[finite], weights[finite]
    if not len(a):
        raise ValueError("No matched diagnostic support")
    weights = weights / weights.sum()
    am, bm = np.sum(a * weights), np.sum(b * weights)
    av, bv = np.sum(weights * (a - am) ** 2), np.sum(weights * (b - bm) ** 2)
    return {
        "RMSE": float(np.sqrt(np.sum(weights * (a - b) ** 2))),
        "bias": float(np.sum(weights * (a - b))),
        "maximum_abs_difference": float(np.max(abs(a - b))),
        "spatial_r": float(np.sum(weights * (a - am) * (b - bm)) / np.sqrt(av * bv))
        if av * bv
        else None,
        "mean": float(am),
        "reference_mean": float(bm),
        "variance": float(av),
        "reference_variance": float(bv),
        "matched_cells": int(len(a)),
    }


def reduce_months(rows):
    correlations = [r["spatial_r"] for r in rows if r["spatial_r"] is not None]
    return {
        "RMSE": float(np.sqrt(np.mean([r["RMSE"] ** 2 for r in rows]))),
        "mean_monthly_spatial_r": float(np.mean(correlations))
        if correlations
        else None,
        "mean_variance": float(np.mean([r["variance"] for r in rows])),
        "reference_mean_variance": float(
            np.mean([r["reference_variance"] for r in rows])
        ),
        "bias": float(np.mean([r["bias"] for r in rows])),
        "maximum_abs_difference": max(r["maximum_abs_difference"] for r in rows),
        "minimum_matched_cells": min(r["matched_cells"] for r in rows),
        "monthly": rows,
    }


def analyse(folder):
    folder = Path(folder)
    if (folder / "diagnostics.json").exists():
        raise FileExistsError(folder / "diagnostics.json")
    pilot = json.loads((folder / "pilot.json").read_text())
    for filename, digest in pilot["protected"].items():
        if checksum(filename) != digest:
            raise ValueError(f"Protected input changed: {filename}")
    result = {"coverage": {}, "validation": {}, "comparisons": {}}
    scopes = ["global", "north", "south"]
    groups = ["parent", "core", "original_physics_only", "interior4"]
    series = {
        (scope, group, pair): []
        for scope in scopes
        for group in groups
        for pair in ["A_ERA5", "B_ERA5", "C_ERA5", "B_A", "C_B"]
    }
    arrays = {}
    with ExitStack() as stack:
        native, baseline, observed = {}, {}, {}
        for h in ["north", "south"]:
            native[h] = {
                case: stack.enter_context(
                    xr.open_dataset(folder / case / f"{h}_sst.nc")
                )
                for case in ["A", "B", "C"]
            }
            baseline[h] = stack.enter_context(
                xr.open_dataset(
                    Path(pilot["pilot"]["inputs"]["baseline_directory"]) / f"{h}_sst.nc"
                )
            )
            observed[h] = stack.enter_context(
                xr.open_dataset(f"data/processed/{h}_era5_ssta.nc")
            )
            with xr.open_dataset(folder / "B" / f"{h}_advection_coverage.nc") as ds:
                masks = {k: ds[k].values == 1 for k in ds}
            with xr.open_dataset("data/processed/era5_ocean_mask.nc") as ds:
                ocean = ds.ocean.sel(latitude=native[h]["A"].latitude).values == 1
            masks["parent"] = native[h]["A"].input_valid.values == 1
            masks["interior4"], distance = interior_masks(masks["core"], ocean)
            masks["distance"] = distance
            area = native[h]["A"].cell_area.values
            arrays[h] = {
                "masks": masks,
                "area": area,
                "latitude": native[h]["A"].latitude.values,
            }
            result["coverage"][h] = {
                k: {
                    "cells": int(masks[k].sum()),
                    "area_km2": float(area[masks[k]].sum() / 1e6),
                }
                for k in [*groups, "vector", "faces", "halo", "second_halo"]
            }
            labels = periodic_labels(masks["core"])
            ids = np.unique(labels[labels > 0])
            result["coverage"][h]["components"] = int(len(ids))
            result["coverage"][h]["smallest_component_cells"] = int(
                min(np.sum(labels == i) for i in ids)
            )
            vector_labels = periodic_labels(masks["vector"])
            vector_ids = np.unique(vector_labels[vector_labels > 0])
            surviving = np.unique(vector_labels[masks["core"]])
            lost = np.setdiff1d(vector_ids, surviving)
            excluded = np.isin(vector_labels, lost)
            result["coverage"][h]["excluded_vector_fragments"] = {
                "regions": int(len(lost)),
                "cells": int(excluded.sum()),
                "area_km2": float(area[excluded].sum() / 1e6),
            }
            for case, ds in native[h].items():
                assert ds.sizes["time"] == 23
                np.testing.assert_array_equal(
                    ds.forcing_month, baseline[h].forcing_month[:23]
                )
                np.testing.assert_array_equal(ds.time, baseline[h].time[:23])
                np.testing.assert_array_equal(
                    ds.time_bounds, baseline[h].time_bounds[:23]
                )
                np.testing.assert_array_equal(
                    ds.initial_sst_anomaly, baseline[h].initial_sst_anomaly
                )
                np.testing.assert_array_equal(
                    ds.input_valid, native[h]["A"].input_valid
                )
                np.testing.assert_array_equal(ds.H, native[h]["A"].H)
                assert ds.sst_anomaly.dtype == np.dtype("f4")
            np.testing.assert_array_equal(native[h]["B"].latitude, observed[h].latitude)
            np.testing.assert_array_equal(
                native[h]["B"].longitude, observed[h].longitude
            )
        baseline_max = 0.0
        for month in range(23):
            state = {}
            for h in ["north", "south"]:
                state[h] = {
                    c: native[h][c].sst_anomaly.isel(time=month).values.astype(float)
                    for c in ["A", "B", "C"]
                }
                state[h]["ERA5"] = (
                    observed[h].sst_anomaly.isel(time=month + 1).values.astype(float)
                )
                a = state[h]["A"]
                old = baseline[h].sst_anomaly.isel(time=month).values
                baseline_max = max(baseline_max, float(np.nanmax(abs(a - old))))
                valid = arrays[h]["masks"]["parent"]
                for c in ["A", "B", "C"]:
                    assert np.isfinite(state[h][c][valid]).all()
                    assert np.isnan(state[h][c][~valid]).all()
                assert str(
                    observed[h].time.values[month + 1].astype("datetime64[M]")
                ) == str(native[h]["A"].forcing_month.values[month])
            for scope in scopes:
                hemispheres = ["north", "south"] if scope == "global" else [scope]
                for group in groups:
                    weights = np.concatenate(
                        [
                            arrays[h]["area"][arrays[h]["masks"][group]]
                            for h in hemispheres
                        ]
                    )
                    values = {
                        c: np.concatenate(
                            [
                                state[h][c][arrays[h]["masks"][group]]
                                for h in hemispheres
                            ]
                        )
                        for c in ["A", "B", "C", "ERA5"]
                    }
                    for pair in ["A_ERA5", "B_ERA5", "C_ERA5", "B_A", "C_B"]:
                        a, b = pair.split("_")
                        series[scope, group, pair].append(
                            metric(values[a], values[b], weights)
                        )
            if month == 22:
                for h in ["north", "south"]:
                    arrays[h]["final"] = state[h]
        for scope in scopes:
            result["comparisons"][scope] = {
                g: {
                    p: reduce_months(series[scope, g, p])
                    for p in ["A_ERA5", "B_ERA5", "C_ERA5", "B_A", "C_B"]
                }
                for g in groups
            }
        result["validation"] = {
            "baseline_max_abs_K": baseline_max,
            "baseline_bitwise_float32": baseline_max == 0,
            "states": 24,
            "integrated_intervals": 23,
            "integrated_days": 700,
            "all_input_masks_H_initials_times_identical": True,
            "no_nonfinite_active": True,
            "protected_inputs_unchanged": True,
        }
        result["costs"] = {
            c: json.loads((folder / c / "cost.json").read_text())
            for c in ["A", "B", "C"]
        }
        result["storage_bytes"] = {
            c: sum(p.stat().st_size for p in (folder / c).glob("*.nc"))
            for c in ["A", "B", "C"]
        }
        result["budgets"] = {}
        for c in ["B", "C"]:
            result["budgets"][c] = {}
            summary = json.loads((folder / c / "summary.json").read_text())
            for h in ["north", "south"]:
                rows = summary["hemispheres"][h]["monthly"]
                result["budgets"][c][h] = {
                    "substeps_total": sum(r["advection_substeps"] for r in rows),
                    "substeps_min": min(r["advection_substeps"] for r in rows),
                    "substeps_max": max(r["advection_substeps"] for r in rows),
                    "max_CFL": max(r["advection_max_absolute_face_CFL"] for r in rows),
                    "max_advection_relative_budget": max(
                        r["advection_relative_budget_residual"] for r in rows
                    ),
                    "max_whole_step_relative_budget": max(
                        r["whole_step_relative_budget"] for r in rows
                    ),
                    "external_outward_K_m3": sum(
                        r["advection_external_outward_K_m3"] for r in rows
                    ),
                    "divergence_correction_K_m3": sum(
                        r["advection_divergence_correction_K_m3"] for r in rows
                    ),
                    "content_change_K_m3": sum(
                        r["advection_content_change_K_m3"] for r in rows
                    ),
                    "advection_seconds": summary["hemispheres"][h]["advection_seconds"],
                }
        figures(folder, arrays, result)
    (folder / "diagnostics.json").write_text(
        json.dumps(result, indent=2, allow_nan=False) + "\n"
    )
    return result


def figures(folder, arrays, result):
    import matplotlib

    matplotlib.use("Agg")
    import matplotlib.pyplot as plt

    def global_field(get):
        field = np.full((721, 1440), np.nan)
        for h in ["north", "south"]:
            indices = np.rint((90 - arrays[h]["latitude"]) * 4).astype(int)
            field[indices] = get(arrays[h])
        return field

    fig, axes = plt.subplots(2, 2, figsize=(13, 7), constrained_layout=True)
    for ax, name in zip(
        axes.ravel(), ["vector", "core", "halo", "interior4"], strict=True
    ):
        field = global_field(
            lambda a: np.where(
                a["masks"]["parent"], a["masks"][name].astype(float), np.nan
            )
        )
        im = ax.imshow(
            field,
            extent=(0, 360, -90, 90),
            origin="upper",
            aspect="auto",
            vmin=0,
            vmax=1,
            cmap="viridis",
        )
        ax.set(title=name, xlabel="Longitude (°E)", ylabel="Latitude (°N)")
        fig.colorbar(im, ax=ax, label="Supported mask (0/1)")
    fig.savefig(folder / "coverage.png", dpi=150)
    plt.close(fig)
    fig, axes = plt.subplots(2, 2, figsize=(13, 7), constrained_layout=True)
    for ax, name, limit in zip(
        axes.ravel(), ["B", "ERA5", "B − A", "C − B"], [3, 3, 0.5, 0.5], strict=True
    ):

        def field(a):
            if " − " in name:
                first, second = name.split(" − ")
                return a["final"][first] - a["final"][second]
            return a["final"][name]

        im = ax.imshow(
            global_field(field),
            extent=(0, 360, -90, 90),
            origin="upper",
            aspect="auto",
            vmin=-limit,
            vmax=limit,
            cmap="RdBu_r",
        )
        ax.set(
            title=f"{name}: December 1980",
            xlabel="Longitude (°E)",
            ylabel="Latitude (°N)",
        )
        fig.colorbar(im, ax=ax, label="K", extend="both")
    fig.savefig(folder / "SST_and_differences.png", dpi=150)
    plt.close(fig)
    fig, axes = plt.subplots(2, 2, figsize=(13, 7), constrained_layout=True)
    for c in ["A", "B", "C"]:
        rows = result["comparisons"]["global"]["core"][f"{c}_ERA5"]["monthly"]
        axes[0, 0].plot([r["RMSE"] for r in rows], label=c)
        axes[0, 1].plot([r["variance"] for r in rows], label=c)
        axes[1, 0].plot([r["mean"] for r in rows], label=c)
    rows = result["comparisons"]["global"]["core"]["A_ERA5"]["monthly"]
    axes[0, 1].plot([r["reference_variance"] for r in rows], "k--", label="ERA5")
    axes[1, 0].plot([r["reference_mean"] for r in rows], "k--", label="ERA5")
    for g in ["core", "original_physics_only", "interior4"]:
        axes[1, 1].plot(
            [r["RMSE"] for r in result["comparisons"]["global"][g]["C_B"]["monthly"]],
            label=g,
        )
    for ax, title in zip(
        axes.ravel(),
        [
            "Core ERA5 RMSE (K)",
            "Core spatial variance (K²)",
            "Core regional mean (K)",
            "Split-order RMS difference (K)",
        ],
        strict=True,
    ):
        ax.set_title(title)
        ax.legend()
        ax.set_xticks(
            [0, 5, 11, 17, 22],
            ["Feb 1979", "Jul 1979", "Jan 1980", "Jul 1980", "Dec 1980"],
            rotation=20,
        )
    fig.savefig(folder / "monthly_skill_and_splitting.png", dpi=150)
    plt.close(fig)
