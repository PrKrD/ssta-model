"""N04 common-mask comparisons reusing the N01/N02 estimators unchanged."""

import json
from pathlib import Path

import numpy as np
import xarray as xr

from ssta_model.analysis.higher_order_coupling import read
from ssta_model.analysis.numerical_convergence import ENERGIES, compare_case, scopes
from ssta_model.analysis.transport_tendencies import weighted, write_csv
from ssta_model.boundary_consistency import difference_statistics, write_json
from ssta_model.extended_coupling import DESTINATION, reference_path, seal, settings
from ssta_model.historical_transport import load_context, verify_records


def acceptance(rows, criteria):
    """A single failed scope or endpoint fails the entire policy."""
    if not rows:
        return {"passed": False, "reason": "No accepted comparison"}
    if any(
        not np.isfinite(float(r[k]))
        for r in rows
        for k in ["rms_K", "p99_K", "maximum_K"]
    ):
        return {"passed": False, "reason": "Nonfinite comparison"}
    worst = {
        key: max(float(r[key]) for r in rows) for key in ["rms_K", "p99_K", "maximum_K"]
    }
    return {
        **worst,
        "passed": all(np.isfinite(v) and v <= criteria[k] for k, v in worst.items()),
    }


def analyse(root):
    root = Path(root)
    out = root / DESTINATION
    folder = out / "assessment"
    folder.mkdir(exist_ok=False)
    verify_records(
        out / "screen",
        json.loads((out / "screen/provenance.json").read_text())["products"],
    )
    context = load_context(root)
    cfg = settings(root)
    rows = []
    monthly = []
    locations = []
    spatial = []
    budget_rows = []
    perfs = []
    for p in (out / "screen").glob("*_performance.json"):
        perfs.append(json.loads(p.read_text()))
    for perf in perfs:
        perf.setdefault("bitwise_matches_existing_N02_states", None)
    for days in [0.25, 1.0, 3.0, *cfg["screen"]["coupling_days"]]:
        for h, item in context["hemispheres"].items():
            path = (
                reference_path(root, h, days)
                if days <= 3
                else out / "screen" / f"c2_{h}_1_{days}.nc"
            )
            if not path.exists():
                continue
            a = read(path)
            for reference in [0.125, 3.0]:
                bpath = reference_path(root, h, reference)
                b = read(bpath)
                label = f"{days}_minus_{reference}"
                old = len(rows)
                oldm = len(monthly)
                oldl = len(locations)
                compare_case(
                    root,
                    out,
                    item,
                    h,
                    1,
                    a,
                    b,
                    label,
                    rows,
                    monthly,
                    locations,
                    spatial,
                )
                for table, start in [(rows, old), (monthly, oldm), (locations, oldl)]:
                    for row in table[start:]:
                        row.update(days=days, reference_days=reference)
                masks = scopes(root, item, h, 1)
                area = item["data"]["area"]
                diff = a[1:] - b[1:]
                for row in monthly[oldm:]:
                    t = 0 if row["month"].endswith("-02") else 1
                    mask = masks[row["scope"]]
                    row.update(difference_statistics(diff[t], area, mask))
                    row["mean_absolute_K"] = weighted(abs(diff[t]), area * mask)
                    row["gradient_magnitude_difference_rms_K_100km"] = float(
                        np.sqrt(weighted(spatial[-1][-1][t] ** 2, area * mask)) * 1e5
                    )
                    z = np.where(mask, abs(diff[t]), -np.inf)
                    y, x = np.unravel_index(z.argmax(), z.shape)
                    row.update(
                        maximum_latitude=float(item["data"]["latitude"][y]),
                        maximum_longitude=float(item["data"]["longitude"][x]),
                    )
                aa = json.loads(path.with_name(path.stem + "_budgets.json").read_text())
                bb = json.loads(
                    bpath.with_name(bpath.stem + "_budgets.json").read_text()
                )
                for ba, bc in zip(aa, bb):
                    for key in ENERGIES:
                        budget_rows.append(
                            {
                                "days": days,
                                "reference_days": reference,
                                "hemisphere": h,
                                "month": ba["month"],
                                "process": key,
                                "candidate_J": ba[key],
                                "reference_J": bc[key],
                                "difference_J": ba[key] - bc[key],
                            }
                        )
    summary = []
    for days in [0.25, 1.0, 3.0, *cfg["screen"]["coupling_days"]]:
        comparisons = [
            r
            for table in [rows, monthly]
            for r in table
            if r["days"] == days and r["reference_days"] == 0.125
        ]
        hemispheres = {r["hemisphere"] for r in comparisons}
        result = acceptance(comparisons, cfg["acceptance"])
        perf = [p for p in perfs if p["days"] == days]
        if days >= 3:
            result["physical_checks_passed"] = len(perf) == 2 and all(
                p["accepted"] for p in perf
            )
            result["passed"] = (
                result["passed"]
                and result["physical_checks_passed"]
                and hemispheres == {"north", "south"}
            )
            result.update(
                instrumented_runtime_seconds=sum(p["wall_seconds"] for p in perf),
                implicit_solves=sum(p["implicit_solves"] for p in perf),
                advection_substeps=sum(p["advection_substeps"] for p in perf),
            )
        result.update(
            days=days,
            criterion_population="Every hemisphere, mask and both individual monthly endpoints plus pooled two-month comparisons",
        )
        summary.append(result)
    candidates = [r for r in summary if r["days"] > 3 and r["passed"]]
    tested = [r for r in summary if r["days"] > 3 and r.get("physical_checks_passed")]
    chosen = (
        min(candidates, key=lambda r: r["instrumented_runtime_seconds"])
        if candidates
        else min(tested, key=lambda r: r["maximum_K"])
        if tested
        else None
    )
    decision = {
        "accuracy_passing_longer_days": [r["days"] for r in candidates],
        "production_benchmark_days": None if chosen is None else chosen["days"],
        "benchmark_reason": "Fastest strict pass"
        if candidates
        else "Least-error longer policy, timing only; no confirmation if all policies fail",
        "confirmation_authorized_after_speed_gate": bool(candidates),
        "confirmation_executed": False,
        "control_or_end_to_end_executed": False,
        "stop_if_no_accuracy_pass": not candidates,
    }
    for name, table in [
        ("convergence.csv", rows),
        ("monthly.csv", monthly),
        ("maximum_locations.csv", locations),
        ("process_budget_differences.csv", budget_rows),
        ("performance.csv", perfs),
    ]:
        write_csv(folder / name, table)
    for h in ["north", "south"]:
        selected = [v for v in spatial if v[0] == h]
        ds = xr.Dataset(
            {
                "difference": (
                    ("comparison", "endpoint", "latitude", "longitude"),
                    np.stack([v[3] for v in selected]),
                )
            },
            coords={
                "comparison": [v[2] for v in selected],
                "endpoint": ["1979-02", "1979-03"],
                "latitude": context["hemispheres"][h]["data"]["latitude"],
                "longitude": context["hemispheres"][h]["data"]["longitude"],
            },
        )
        ds.difference.attrs["units"] = "K"
        ds.to_netcdf(
            folder / f"{h}_spatial_differences.nc",
            encoding={"difference": {"zlib": True, "complevel": 4}},
        )
    write_json(folder / "summary.json", summary)
    write_json(folder / "decision.json", decision)
    seal(folder)
    print(json.dumps({"summary": summary, "decision": decision}, indent=2))


def finish(root):
    """Four figure families and a small numerical-policy decision, no simulations."""

    root = Path(root)
    out = root / DESTINATION
    dest = out / "diagnostics"
    dest.mkdir(exist_ok=False)
    summary = json.loads((out / "assessment/summary.json").read_text())
    timing = json.loads((out / "production_timing/summary.json").read_text())
    cfg = settings(root)
    if timing["confirmation_gate_passed"]:
        raise ValueError(
            "Passing candidate requires authorized bounded confirmation before final recommendation"
        )
    perfs = [
        json.loads(p.read_text()) for p in (out / "screen").glob("*_performance.json")
    ]
    monitors = {}
    monitor_rows = []
    days_list = [3.0, *cfg["screen"]["coupling_days"]]
    for h in ["north", "south"]:
        baseline = json.loads(
            (out / "screen" / f"c2_{h}_1_3.0_monitor.json").read_text()
        )
        for days in days_list:
            values = json.loads(
                (out / "screen" / f"c2_{h}_1_{days}_monitor.json").read_text()
            )
            monitors[h, days] = values
            implicit = [v for v in values if v["operator"] == "B"]
            internal = values[1:]
            ratios = {}
            for key in [
                "neighbour_contrast_rms_K",
                "neighbour_contrast_maximum_K",
                "gradient_rms_K_100km",
            ]:
                ratios[f"maximum_monthly_{key}_ratio_to_3day"] = max(
                    [v for v in values if v["month"] == month][-1][key]
                    / [v for v in baseline if v["month"] == month][-1][key]
                    for month in ["1979-02", "1979-03"]
                )
            monitor_rows.append(
                {
                    "hemisphere": h,
                    "days": days,
                    "stage_samples": len(values),
                    "initial_high_mode_K": values[0]["high_mode_projection_K"],
                    "maximum_abs_B_mode_K": max(
                        abs(v["high_mode_projection_K"]) for v in implicit
                    ),
                    "final_B_mode_K": implicit[-1]["high_mode_projection_K"],
                    "maximum_abs_all_stage_mode_K": max(
                        abs(v["high_mode_projection_K"]) for v in values
                    ),
                    "minimum_internal_K": min(v["minimum_K"] for v in internal),
                    "maximum_internal_K": max(v["maximum_K"] for v in internal),
                    **ratios,
                }
            )
    write_csv(dest / "stage_monitor_summary.csv", monitor_rows)
    performance = []
    base_time = sum(p["wall_seconds"] for p in perfs if p["days"] == 3.0)
    for days in days_list:
        case = [p for p in perfs if p["days"] == days]
        row = next(r for r in summary if r["days"] == days)
        performance.append(
            {
                **row,
                "instrumented_speedup": base_time / row["instrumented_runtime_seconds"],
                **{
                    k: sum(p[k] for p in case)
                    for k in [
                        "implicit_seconds",
                        "advection_seconds",
                        "matrix_setup_seconds",
                        "solver_diagnostics_seconds",
                        "stage_monitor_seconds",
                        "diagnostics_seconds",
                        "coupling_intervals",
                    ]
                },
                "mean_cg_iterations": sum(
                    p["mean_cg_iterations"] * p["implicit_solves"] for p in case
                )
                / sum(p["implicit_solves"] for p in case),
                "maximum_cg_iterations": max(p["maximum_cg_iterations"] for p in case),
            }
        )
    write_csv(dest / "policy_comparison.csv", performance)
    estimates = []
    for row in performance:
        for years in [5, 30, 75]:
            estimates.append(
                {
                    "days": row["days"],
                    "years": years,
                    "mode": "main-only instrumented early-window extrapolation",
                    "seconds": row["instrumented_runtime_seconds"] * (years * 12 / 2),
                    "control_included": False,
                }
            )
    for days, seconds in timing["global_two_month_mean_seconds"].items():
        for years in [5, 30, 75]:
            estimates.append(
                {
                    "days": float(days),
                    "years": years,
                    "mode": "main-only matched production-style early-window extrapolation",
                    "seconds": seconds * (years * 12 / 2),
                    "control_included": False,
                }
            )
    n03 = json.loads(
        (
            root / "runs/pinned_experiments/n03_refined_baseline/run_summary.json"
        ).read_text()
    )
    n03_total = sum(v["integration_seconds"] for v in n03["hemispheres"].values())
    for years in [5, 30, 75]:
        estimates.append(
            {
                "days": 3.0,
                "years": years,
                "mode": "N03 measured continuous five-year main+control loops, scaled for longer periods; different boundary/diagnostic setting from N04",
                "seconds": n03_total * years / 5,
                "control_included": True,
            }
        )
    write_csv(dest / "runtime_estimates.csv", estimates)
    write_json(
        dest / "summary.json",
        {
            "recommendation": "Retain three-day CN/ABA; preserve N03 and defaults",
            "longest_defensible_tested_days": 3.0,
            "all_longer_policies_fail": True,
            "fifteen_day_acceptable": False,
            "production_timing": timing,
            "confirmation_executed": False,
            "new_control_or_end_to_end_executed": False,
            "matched_control_total_for_longer_policies": "Not measured: no candidate passed screening, so no same-policy control was authorized; do not combine unmatched timing settings.",
            "stiffness": "Approximate one-mode projections plus actual internal A/B texture/gradient/extreme diagnostics; not a bound on all modes. Forced anomaly energy need not decrease.",
            "reference": "Existing eighth-day CN is finite; existing quarter/eighth maximum difference 0.0005384196 K; no new reference generated.",
        },
    )
    _figures(out, dest, performance, monitors)
    seal(dest)
    print(json.dumps(json.loads((dest / "summary.json").read_text()), indent=2))


def _figures(out, dest, performance, monitors):
    import csv

    import matplotlib

    matplotlib.use("Agg")
    import matplotlib.pyplot as plt

    plt.rcParams.update({"font.size": 9, "savefig.dpi": 220})
    x = np.array([v["days"] for v in performance])
    times = np.array([v["instrumented_runtime_seconds"] for v in performance])

    def save(fig, name):
        for ext in ["png", "pdf"]:
            fig.savefig(dest / f"{name}.{ext}", bbox_inches="tight")
        plt.close(fig)

    fig, axes = plt.subplots(1, 3, figsize=(12, 3.6), layout="constrained")
    for ax, key, target in zip(
        axes, ["rms_K", "p99_K", "maximum_K"], [0.005, 0.01, 0.05]
    ):
        ax.plot(x, [v[key] for v in performance], "o-")
        ax.axhline(target, ls="--", color="black", label="Target")
        ax.set(
            xlabel="Maximum coupling (days)",
            ylabel="K",
            title=key + " · worst scope/endpoint",
        )
        ax.legend()
        ax.grid(alpha=0.2)
    save(fig, "01_discrepancy")
    fig, axes = plt.subplots(1, 3, figsize=(13, 3.6), layout="constrained")
    axes[0].plot(x, times, "o-", label="Matched full instrumentation")
    axes[0].set(ylabel="Core wall seconds", xlabel="Maximum coupling (days)")
    axes[1].plot(x, times[0] / times, "o-", label="Instrumented")
    t = json.loads((out / "production_timing/summary.json").read_text())
    axes[1].plot(
        [3.0, t["candidate_days"]],
        [1.0, t["speedup"]],
        "s--",
        label="Matched production",
    )
    axes[1].set(ylabel="Speedup vs three days", xlabel="Maximum coupling (days)")
    axes[2].plot(
        x, [v["implicit_solves"] for v in performance], "o-", label="Implicit solves"
    )
    ax2 = axes[2].twinx()
    ax2.plot(
        x, [v["advection_substeps"] for v in performance], "s--", color="tab:orange"
    )
    axes[2].set(xlabel="Maximum coupling (days)", ylabel="Implicit solves")
    ax2.set_ylabel("Actual CFL advection substeps", color="tab:orange")
    for ax in axes:
        ax.grid(alpha=0.2)
        ax.legend(fontsize=7)
    save(fig, "02_runtime_speedup")
    fig, axes = plt.subplots(1, 2, figsize=(10, 3.6), layout="constrained")
    for ax, key, target in zip(axes, ["p99_K", "maximum_K"], [0.01, 0.05]):
        ax.scatter(
            times,
            [v[key] for v in performance],
            c=["tab:green" if v["passed"] else "tab:red" for v in performance],
        )
        ax.axhline(target, ls="--", color="black")
        for r in performance:
            ax.annotate(
                str(r["days"]) + "d",
                (r["instrumented_runtime_seconds"], r[key]),
                xytext=(4, 4),
                textcoords="offset points",
            )
        ax.set(xlabel="Matched instrumented core runtime (s)", ylabel=key + " (K)")
        ax.grid(alpha=0.2)
    save(fig, "03_accuracy_cost")
    locations = list(csv.DictReader((out / "assessment/maximum_locations.csv").open()))
    fig, axes = plt.subplots(3, 3, figsize=(15, 11), layout="constrained")
    for r, h in enumerate(["north", "south"]):
        with xr.open_dataset(out / "assessment" / f"{h}_spatial_differences.nc") as ds:
            lon = (ds.longitude.values + 180) % 360 - 180
            order = np.argsort(lon)
            for c, days in enumerate([5.0, 15.0, 30.0]):
                loc = next(
                    v
                    for v in locations
                    if v["hemisphere"] == h
                    and float(v["days"]) == days
                    and float(v["reference_days"]) == 0.125
                    and v["scope"] == "full_active"
                )
                field = ds.difference.sel(
                    comparison=f"{days}_minus_0.125", endpoint=loc["forcing_month"]
                ).values
                im = axes[r, c].pcolormesh(
                    lon[order],
                    ds.latitude,
                    field[:, order],
                    shading="nearest",
                    cmap="RdBu_r",
                    vmin=-0.05,
                    vmax=0.05,
                    rasterized=True,
                )
                axes[r, c].set(
                    title=f"{h} · {days}d · {loc['forcing_month']} · max {float(loc['maximum_K']):.3f} K",
                    xlim=(-180, 180),
                    ylim=(20, 85) if h == "north" else (-80, -20),
                    xlabel="Longitude (°E)",
                    ylabel="Latitude (°N)",
                )
                axes[r, c].set_facecolor("#e6e6e6")
    fig.colorbar(
        im,
        ax=axes[:2].ravel().tolist(),
        label="Candidate − finite CN eighth-day (K); shared target scale",
        extend="both",
    )
    for ax, h in zip(axes[2, :2], ["north", "south"]):
        for days in [3.0, 5.0, 15.0, 30.0]:
            values = [v for v in monitors[h, days] if v["operator"] == "B"]
            elapsed = np.cumsum([v["dt_seconds"] for v in values]) / 86400
            ax.plot(
                elapsed,
                [v["high_mode_projection_K"] for v in values],
                "o-",
                markersize=3,
                label=str(days) + "d",
            )
        ax.set(
            title=h + " · approximate stiff-mode projection after B",
            xlabel="B-interval end, elapsed days",
            ylabel="K",
        )
        ax.legend(fontsize=7)
        ax.grid(alpha=0.2)
    for h in ["north", "south"]:
        for field, style in [
            ("neighbour_contrast_rms_K", "-"),
            ("gradient_rms_K_100km", "--"),
        ]:
            ratios = []
            for days in x:
                a = monitors[h, float(days)]
                b = monitors[h, 3.0]
                ratios.append(
                    max(
                        [v for v in a if v["month"] == month][-1][field]
                        / [v for v in b if v["month"] == month][-1][field]
                        for month in ["1979-02", "1979-03"]
                    )
                )
            axes[2, 2].plot(
                x,
                ratios,
                style,
                label=h + " " + ("contrast" if style == "-" else "gradient"),
            )
    axes[2, 2].set(
        title="Monthly texture ratios to three-day",
        xlabel="Maximum coupling (days)",
        ylabel="Ratio",
    )
    axes[2, 2].legend(fontsize=7)
    axes[2, 2].grid(alpha=0.2)
    save(fig, "04_spatial_stiff_modes")
