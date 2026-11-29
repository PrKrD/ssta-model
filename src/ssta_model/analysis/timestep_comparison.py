"""Compare saved coupling policies with each policy's own no-advection control."""

import json
from contextlib import ExitStack
from pathlib import Path

import numpy as np
import xarray as xr

from .global_advection_diagnostics import interior_masks, metric, reduce_months
from .timestep_review import validate_case


def compare_policies(root):
    root = Path(root)
    output = root / "timestep_comparison.json"
    if output.exists():
        raise FileExistsError(output)
    folders = {
        "monthly": Path("runs/global_muscl_advection_pilot"),
        "7day": root / "7day",
    }
    if (root / "3day/diagnostics.json").is_file():
        folders["3day"] = root / "3day"
    for policy, folder in folders.items():
        for case in ["A", "B", "C"]:
            validate_case(
                folder / case, None if policy == "monthly" else int(policy[0])
            )
    comparisons = {f"order_{p}": (p, "C", p, "B") for p in folders}
    for p in folders:
        if p == "monthly":
            continue
        comparisons[f"SST_{p}_vs_monthly"] = (p, "B", "monthly", "B")
        comparisons[f"control_{p}_vs_monthly"] = (p, "A", "monthly", "A")
        comparisons[f"response_{p}_vs_monthly"] = (p, "response", "monthly", "response")
    if "3day" in folders:
        comparisons["SST_3day_vs_7day"] = ("3day", "B", "7day", "B")
        comparisons["control_3day_vs_7day"] = ("3day", "A", "7day", "A")
        comparisons["response_3day_vs_7day"] = ("3day", "response", "7day", "response")
    scopes = ["global", "north", "south"]
    groups = ["parent", "core", "original_physics_only", "interior4"]
    series = {(s, g, p): [] for s in scopes for g in groups for p in comparisons}
    with ExitStack() as stack:
        sources = {
            p: {
                h: {
                    c: stack.enter_context(xr.open_dataset(folder / c / f"{h}_sst.nc"))
                    for c in ["A", "B", "C"]
                }
                for h in ["north", "south"]
            }
            for p, folder in folders.items()
        }
        areas = {}
        masks = {}
        for h in ["north", "south"]:
            original = sources["monthly"][h]["A"]
            areas[h] = original.cell_area.values
            with xr.open_dataset(
                folders["monthly"] / "B" / f"{h}_advection_coverage.nc"
            ) as d:
                core = d.core.values == 1
                for p, folder in folders.items():
                    for c in ["B", "C"]:
                        with xr.open_dataset(
                            folder / c / f"{h}_advection_coverage.nc"
                        ) as other:
                            for variable in d:
                                np.testing.assert_array_equal(
                                    d[variable], other[variable]
                                )
            with xr.open_dataset("data/processed/era5_ocean_mask.nc") as d:
                ocean = d.ocean.sel(latitude=original.latitude).values == 1
            interior, _ = interior_masks(core, ocean)
            parent = original.input_valid.values == 1
            masks[h] = {
                "parent": parent,
                "core": core,
                "original_physics_only": parent & ~core,
                "interior4": interior,
            }
            for p in folders:
                for c in ["A", "B", "C"]:
                    d = sources[p][h][c]
                    for name in [
                        "H",
                        "input_valid",
                        "cell_area",
                        "initial_sst_anomaly",
                        "latitude",
                        "longitude",
                        "time",
                        "time_bounds",
                        "forcing_month",
                    ]:
                        np.testing.assert_array_equal(d[name], original[name])
        for month in range(23):
            fields = {
                p: {
                    h: {
                        c: d.sst_anomaly.isel(time=month).values.astype(float)
                        for c, d in hemis.items()
                    }
                    for h, hemis in hemispheres.items()
                }
                for p, hemispheres in sources.items()
            }
            for p in folders:
                for h in ["north", "south"]:
                    fields[p][h]["response"] = fields[p][h]["B"] - fields[p][h]["A"]
            for scope in scopes:
                hemis = ["north", "south"] if scope == "global" else [scope]
                for group in groups:
                    weights = np.concatenate([areas[h][masks[h][group]] for h in hemis])
                    for name, (pa, ca, pb, cb) in comparisons.items():
                        a = np.concatenate(
                            [fields[pa][h][ca][masks[h][group]] for h in hemis]
                        )
                        b = np.concatenate(
                            [fields[pb][h][cb][masks[h][group]] for h in hemis]
                        )
                        series[scope, group, name].append(metric(a, b, weights))
    result = {
        "policies": list(folders),
        "comparisons": {
            s: {
                g: {p: reduce_months(series[s, g, p]) for p in comparisons}
                for g in groups
            }
            for s in scopes
        },
        "frozen_masks_all_equal": True,
        "matched_controls": True,
        "months_exclude_initialization": 23,
        "case_diagnostics": {
            p: json.loads((folder / "diagnostics.json").read_text())
            for p, folder in folders.items()
        },
    }
    output.write_text(json.dumps(result, indent=2, allow_nan=False) + "\n")
    plot_review(root, result)
    return result


def plot_review(root, result):
    import matplotlib

    matplotlib.use("Agg")
    import matplotlib.pyplot as plt

    names = result["policies"]
    x = np.arange(len(names))
    fig, axes = plt.subplots(1, 2, figsize=(12, 4), constrained_layout=True)
    for scope in ["global", "north", "south"]:
        axes[0].plot(
            x,
            [result["comparisons"][scope]["core"][f"order_{p}"]["RMSE"] for p in names],
            "o-",
            label=scope,
        )
    axes[0].set(
        title="Core sensitivity to operator order",
        ylabel="Area-weighted RMS (K)",
        xticks=x,
        xticklabels=names,
    )
    for case in ["A", "B", "C"]:
        axes[1].plot(
            x,
            [
                result["case_diagnostics"][p]["comparisons"]["global"]["core"][
                    f"{case}_ERA5"
                ]["RMSE"]
                for p in names
            ],
            "o-",
            label=case,
        )
    axes[1].set(
        title="ERA5 comparison, matched controls",
        ylabel="Core RMSE (K)",
        xticks=x,
        xticklabels=names,
    )
    for ax in axes:
        ax.legend()
    fig.savefig(root / "coupling_convergence.png", dpi=150)
    plt.close(fig)
