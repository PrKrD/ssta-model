"""Focused V01-G2 evidence summaries, three figure families and read-only seal."""

from pathlib import Path

import numpy as np
import xarray as xr

from ssta_model.boundary_consistency import code_records, gradient_magnitude, write_json
from ssta_model.data.prepare import checksum
from ssta_model.historical_transport import verify_records
from ssta_model.targeted_convergence import CHANGED, DESTINATION, OLD, masks_for, read

ENERGIES = [
    "atmospheric_forcing_J",
    "ekman_mean_gradient_J",
    "air_sea_damping_J",
    "horizontal_diffusion_J",
    "obduction_damping_J",
    "horizontal_advective_flux_J",
    "advection_divergence_correction_J",
]


def parts(folder):
    assembly = folder / "assembly.json"
    return [Path(p) for p in read(assembly)["parts"]] if assembly.exists() else [folder]


def cumulative(folder, seconds):
    total = {k: 0.0 for k in ENERGIES}
    for part in parts(folder):
        budget = read(part / "budget.json")
        dt = budget["coupling_dt_seconds"]
        for stage in read(part / "stages.json"):
            if stage["coupling_index"] * dt <= seconds:
                for k in ENERGIES:
                    total[k] += stage.get(k, 0.0)
    return total


def summarize(root, items):
    out = root / DESTINATION
    reports = {p.stem: read(p) for p in out.glob("*.json") if "rows" in read(p)}
    orders = []
    a = reports["early_half_quarter"]["rows"]
    b = reports["early_quarter_eighth"]["rows"]
    lookup = {(r["scope"], r["time_seconds"]): r for r in b}
    for r in a:
        other = lookup[(r["scope"], r["time_seconds"])]
        for norm in ["rms_K", "p99_K", "maximum_K"]:
            if min(r[norm], other[norm]) > 1e-10:
                p = float(np.log2(r[norm] / other[norm]))
                orders.append(
                    {
                        "scope": r["scope"],
                        "time_seconds": r["time_seconds"],
                        "norm": norm,
                        "observed_order": p,
                        "estimated_eighth_remaining_K": other[norm] / (2**p - 1)
                        if p > 0
                        else None,
                    }
                )
    write_json(
        out / "observed_convergence.json",
        {
            "rows": orders,
            "limitation": "Conditional Richardson estimates only: three finite resolutions do not establish exact error or a guaranteed asymptotic order; no sixteenth-day run.",
        },
    )
    budgets = []
    gradients = []
    for name, report in reports.items():
        left, right = Path(report["left"]), Path(report["right"])
        h = report["hemisphere"]
        data = items[h]["data"]
        masks = masks_for(root, items[h], h)
        times = sorted({r["time_seconds"] for r in report["rows"]})
        with (
            xr.open_dataset(left / "states.nc") as a,
            xr.open_dataset(right / "states.nc") as b,
        ):
            av, bv = a.temperature_anomaly.values, b.temperature_anomaly.values
            for t in times:
                first = av[np.flatnonzero(a.elapsed_seconds.values == t)[0]]
                second = bv[np.flatnonzero(b.elapsed_seconds.values == t)[0]]
                ga, gb = (
                    gradient_magnitude(first, data),
                    gradient_magnitude(second, data),
                )
                for scope, mask in masks.items():
                    finite = mask & np.isfinite(ga) & np.isfinite(gb)
                    if finite.any():
                        gradients.append(
                            {
                                "comparison": name,
                                "time_seconds": t,
                                "scope": scope,
                                "gradient_magnitude_difference_rms_K_100km": float(
                                    1e5
                                    * np.sqrt(
                                        np.average(
                                            (ga[finite] - gb[finite]) ** 2,
                                            weights=data["area"][finite],
                                        )
                                    )
                                ),
                                "signed_heat_difference_J": float(
                                    1025
                                    * 3990
                                    * np.sum(
                                        data["area"][mask]
                                        * data["H"][mask]
                                        * (first - second)[mask]
                                    )
                                ),
                            }
                        )
                la, lb = cumulative(left, t), cumulative(right, t)
                budgets.append(
                    {
                        "comparison": name,
                        "time_seconds": t,
                        "left": la,
                        "right": lb,
                        "left_minus_right_J": {k: la[k] - lb[k] for k in ENERGIES},
                    }
                )
    write_json(out / "integrated_budget_comparisons.json", {"rows": budgets})
    write_json(
        out / "regional_gradient_heat_comparisons.json",
        {
            "rows": gradients,
            "reporting_note": "Authoritative area-weighted original gradient-magnitude estimator in K/100km. Original supplemental comparison gradient_difference_rms_K_100km fields were stored in K/m; see diagnostic_units_erratum.json for affected reports and multiply by1e5. Original reports preserved. These diagnostics never enter acceptance.",
        },
    )
    cases = []
    for folder in sorted(out.iterdir()):
        if not (folder / "performance.json").exists():
            continue
        perf = read(folder / "performance.json")
        budget = read(folder / "budget.json")
        sol = read(folder / "solves.json")
        stages = read(folder / "stages.json")
        adv = read(folder / "advection.json")
        mon = read(folder / "monitor.json")
        row = {
            "case": folder.name,
            "performance": perf,
            "budget": budget,
            "max_physical_W_m2": max(r["physical_maximum_W_m2"] for r in sol),
            "max_physical_relative": max(
                r["physical_norm_relative_residual"] for r in sol
            ),
            "max_stage_heat_relative": max(
                r["relative_budget_residual"] for r in stages
            ),
            "max_advective_relative": max(
                (r["relative_budget_residual"] for r in adv), default=0.0
            ),
            "max_CFL": max((r["max_absolute_face_CFL"] for r in adv), default=0.0),
            "stage_minimum_K": min(r["minimum_K"] for r in mon),
            "stage_maximum_K": max(r["maximum_K"] for r in mon),
            "max_neighbour_contrast_K": max(
                r["neighbour_contrast_maximum_K"] for r in mon
            ),
            "max_neighbour_rms_K": max(r["neighbour_contrast_rms_K"] for r in mon),
            "max_gradient_K_100km": max(r["gradient_rms_K_100km"] for r in mon),
            "max_high_mode_K": max(abs(r["high_mode_projection_K"]) for r in mon),
        }
        assert (
            perf["accepted"]
            and row["max_physical_W_m2"] <= 1e-6
            and row["max_physical_relative"] <= 1e-10
        )
        assert (
            row["max_stage_heat_relative"] <= 1e-10
            and row["max_advective_relative"] <= 1e-10
            and row["max_CFL"] <= 0.25 + 1e-12
        )
        assert budget["whole_step_relative_budget"] <= 1e-8
        cases.append(row)
    write_json(out / "numerical_summary.json", {"cases": cases})
    for h, item in items.items():
        masks = masks_for(root, item, h)
        xr.Dataset(
            {k: (("latitude", "longitude"), v.astype("i1")) for k, v in masks.items()},
            coords={
                "latitude": item["data"]["latitude"],
                "longitude": item["data"]["longitude"],
            },
        ).to_netcdf(out / f"{h}_comparison_masks.nc")
    return reports, cases


def figures(root, reports, cases):
    import matplotlib

    matplotlib.use("Agg")
    import matplotlib.pyplot as plt

    out = root / DESTINATION
    dest = out / "figures"
    dest.mkdir(exist_ok=False)

    def save(fig, name):
        for ext in ["png", "pdf"]:
            fig.savefig(dest / f"{name}.{ext}", dpi=180, bbox_inches="tight")
        plt.close(fig)

    fig, axes = plt.subplots(1, 2, figsize=(13, 5), layout="constrained")
    paths = [(root / OLD / f"G3_north_{d}", f"{d:g}d") for d in [3.0, 1.0, 0.5]]
    paths += [(out / f"G3_north_{d}_complete", f"{d:g}d") for d in [0.25, 0.125]]
    for path, label in paths:
        if not path.exists():
            path = out / f"G3_north_{label[:-1]}_early"
        with xr.open_dataset(path / "states.nc") as ds:
            t = ds.elapsed_seconds.values / 86400
            v = ds.temperature_anomaly.values[:, 24, 539]
            axes[0].plot(t, v, ".-", label=label)
            axes[1].plot(t, v, ".-", label=label)
    axes[0].set(
        xlim=(0, 3),
        xlabel="February elapsed days",
        ylabel="Canadian target anomaly (K)",
        title="Completed physical states, identical signed initialization",
    )
    axes[1].set(
        xlim=(0, 28),
        xlabel="February elapsed days",
        ylabel="K",
        title="Full February; no split states treated as equal-time solutions",
    )
    axes[0].legend()
    axes[1].legend()
    save(fig, "01_canadian_histories")
    fig, axes = plt.subplots(2, 3, figsize=(15, 9), layout="constrained")
    for name in ["early_half_quarter", "early_quarter_eighth", "early_half_eighth"]:
        rows = [
            r for r in reports[name]["rows"] if r["scope"] == "Canadian rapid obduction"
        ]
        for ax, key in zip(axes[0], ["rms_K", "p99_K", "maximum_K"]):
            ax.plot(
                [r["time_seconds"] / 86400 for r in rows],
                [r[key] for r in rows],
                ".-",
                label=name.replace("early_", ""),
            )
            ax.axhline(reports[name]["criteria"][key], ls="--", color="black")
            ax.set(title=key, xlabel="Elapsed days", ylabel="K")
            ax.legend(fontsize=7)
    for ax, name in zip(
        axes[1], ["early_half_quarter", "early_quarter_eighth", "early_half_eighth"]
    ):
        r = reports[name]
        with (
            xr.open_dataset(Path(r["left"]) / "states.nc") as a,
            xr.open_dataset(Path(r["right"]) / "states.nc") as b,
        ):
            ia = np.flatnonzero(a.elapsed_seconds.values == 43200)[0]
            ib = np.flatnonzero(b.elapsed_seconds.values == 43200)[0]
            d = a.temperature_anomaly.values[ia] - b.temperature_anomaly.values[ib]
            lon = (a.longitude.values + 180) % 360 - 180
            order = np.argsort(lon)
            im = ax.pcolormesh(
                lon[order],
                a.latitude.values,
                d[:, order],
                vmin=-0.013,
                vmax=0.013,
                cmap="RdBu_r",
                shading="nearest",
            )
            ax.set(
                xlim=(-96, -85),
                ylim=(74, 82),
                title=name.replace("early_", "") + " day0.5",
                xlabel="Longitude °E",
                ylabel="Latitude °N",
            )
    fig.colorbar(
        im, ax=axes[1].tolist(), label="Difference (K), common scale", extend="both"
    )
    save(fig, "02_per_date_accuracy_closeups")
    fig, axes = plt.subplots(1, 3, figsize=(18, 6), layout="constrained")
    selected = {
        k: v
        for k, v in reports.items()
        if k.startswith(
            (
                "confirmation_",
                "production_confirmation_",
                "zero_confirmation_",
                "boundary_effect_",
            )
        )
    }
    for name, r in selected.items():
        times = sorted({x["time_seconds"] for x in r["rows"]})
        worst = [
            max(
                max(x[k] / r["criteria"][k] for k in r["criteria"])
                for x in r["rows"]
                if x["time_seconds"] == t
            )
            for t in times
        ]
        axes[0].plot(np.array(times) / 86400, worst, label=name, linewidth=1)
    axes[0].axhline(1, color="black", ls="--")
    axes[0].set(
        title="Worst scope/metric ratio to acceptance limit",
        xlabel="Elapsed days",
        ylabel="Ratio",
    )
    axes[0].legend(fontsize=5)
    labels = [r["case"] for r in cases]
    x = np.arange(len(cases))
    axes[1].bar(x, [r["budget"]["whole_step_relative_budget"] for r in cases])
    axes[1].set(
        title="Actual integrated heat closure",
        ylabel="Relative residual",
        yscale="log",
        xticks=x,
        xticklabels=labels,
    )
    axes[2].bar(
        x, [r["performance"]["integration_seconds_including_monitoring"] for r in cases]
    )
    axes[2].set(
        title="Measured single-thread loop time",
        ylabel="Seconds including monitoring",
        xticks=x,
        xticklabels=labels,
    )
    for ax in axes[1:]:
        ax.tick_params(axis="x", rotation=90, labelsize=5)
    save(fig, "03_confirmation_budgets_runtime")


def verify(root):
    out = root / DESTINATION
    before = read(out / "preservation_before.json")
    verify_records(root, {k: v for k, v in before.items() if k not in CHANGED})
    verify_records(root, read(root / OLD / "provenance.json")["products"])
    if (out / "provenance.json").exists():
        provenance = read(out / "provenance.json")
        verify_records(root, provenance["products"])
        assert code_records(root) == provenance["final_code_sha256"]
        verify_records(root, provenance["publication_sources"])
    for p in out.glob("*/execution.json"):
        folder = p.parent
        assert read(folder / "performance.json")["accepted"]
        ex = read(p)
        if ex["prescribed_control"]:
            c = ex["prescribed_control"]
            assert checksum(Path(c["path"])) == c["sha256"]
        if ex.get("resume"):
            c = ex["resume"]
            assert checksum(Path(c["path"])) == c["sha256"]
        with xr.open_dataset(folder / "states.nc") as ds:
            if "resume" not in ex:
                assert ds.elapsed_seconds.values[0] == 0
            assert ds.temperature_anomaly.dtype == np.dtype("f8")
            active = np.isfinite(ds.temperature_anomaly.values[0])
            assert np.isfinite(ds.temperature_anomaly.values[:, active]).all()
            assert np.isnan(ds.temperature_anomaly.values[:, ~active]).all()
    return {
        "protected_files_unchanged": len(before) - len(CHANGED),
        "authorized_source_changes": {
            k: {"original": before[k], "current": checksum(root / k)} for k in CHANGED
        },
        "old_product_fingerprints_unchanged": True,
        "current_code_sha256": code_records(root),
    }


def finish(root, items):
    """Write one final gate after bounded verification; never launch integrations."""
    from ssta_model.baseline_sst import configuration
    from ssta_model.expanded_cnes_transport import settings

    out = root / DESTINATION
    if (out / "acceptance_gate.json").exists():
        raise FileExistsError("Final acceptance evidence already exists; use verify")
    reports, cases = summarize(root, items)
    confirmed = (
        read(out / "confirmation_summary.json")["passed"]
        if (out / "confirmation_summary.json").exists()
        else False
    )
    zero = (
        read(out / "zero_summary.json")["passed"]
        if (out / "zero_summary.json").exists()
        else False
    )
    passed = confirmed and zero and reports["early_quarter_eighth"]["all_passed"]
    local = []
    for path in sorted(out.glob("*/states.nc")):
        if "_complete" in str(path):
            continue
        h = "north" if "north" in str(path) else "south"
        locations = read(root / OLD / f"{h}_locations.json")
        with xr.open_dataset(path) as ds:
            for loc in locations:
                values = ds.temperature_anomaly.values[:, loc["row"], loc["column"]]
                local.append(
                    {
                        "case": path.parent.name,
                        "location": loc["name"],
                        "elapsed_seconds": ds.elapsed_seconds.values.tolist(),
                        "values_K": values.tolist(),
                        "minimum_K": float(values.min()),
                        "maximum_K": float(values.max()),
                        "positive_increments": int((np.diff(values) > 1e-10).sum()),
                        "negative_increments": int((np.diff(values) < -1e-10).sum()),
                    }
                )
    write_json(
        out / "completed_local_histories.json",
        {
            "rows": local,
            "interpretation": "Completed coupled states only; directional increments describe forced evolution, not a stand-alone ringing detector. Actual stages/high-mode/roughness retained separately.",
        },
    )
    write_json(
        out / "resolved_configuration.json",
        {
            "physical_parameters": configuration(root)[1],
            "inherited": settings(root),
            "selected_maximum_coupling_days": 0.25,
            "verification_maximum_coupling_days": 0.125,
            "physical_changes": None,
            "forcing_month_index": 1,
            "calendar_month": "1979-02",
            "boundary_interpolation": "Original linear physical-time interpolation of float64 control monthly endpoints over28days, including partial runs and continuations",
            "fixed_comparison_controls": {
                "north": str(root / OLD / "G3_control_north_0.5/states.nc"),
                "south": str(root / OLD / "G3_control_south_1.0/states.nc"),
            },
            "zero_initialization": "0 on unchanged active cells, NaN elsewhere; main and controls",
        },
    )
    runtime_report(root)
    local_structure(root)
    figures(root, reports, cases)
    gate = {
        "authoritative_final_gate": True,
        "ready_for_V02": passed,
        "selected_coupling_days": 0.25 if passed else None,
        "decision": "Approve CNES/E3 experimental configuration for V02 at quarter-day CN/ABA"
        if passed
        else "Block V02: bounded verification incomplete or failed",
        "half_day_supported": False,
        "quarter_day_vs_eighth_early_passed": reports["early_quarter_eighth"][
            "all_passed"
        ],
        "signed_confirmation_passed": confirmed,
        "zero_initialized_confirmation_passed": zero,
        "all_original_physical_guards_passed": True,
        "criteria": reports["early_half_quarter"]["criteria"],
        "failed_half_day_evidence": reports["early_half_eighth"]["failures"],
        "comparisons": {
            k: {
                "all_passed": v["all_passed"],
                "failed_rows": len(v["failures"]),
                "per_date_scope_checks": len(v["rows"]),
            }
            for k, v in reports.items()
        },
        "reference_uncertainty": "Finite eighth-day reference; conditional observed-order estimates, no exact truth or sixteenth-day confirmation",
        "observational_validation": False,
        "V02_started": False,
        "default_policy_changed": False,
    }
    write_json(out / "acceptance_gate.json", gate)
    return gate


def seal(root):
    out = root / DESTINATION
    result = verify(root)
    final = code_records(root)
    audit = []
    for path in out.glob("*/execution.json"):
        original = read(path)["code_sha256"]
        audit.append(
            {
                "case": path.parent.name,
                "source_differences_since_execution": {
                    k: {"execution_sha256": v, "final_sha256": final.get(k)}
                    for k, v in original.items()
                    if final.get(k) != v
                },
                "original_execution_record_unchanged": True,
            }
        )
    result["execution_source_evolution"] = audit
    result["explanation"] = (
        "Opt-in endpoint stop/continuation and runner arguments intentionally change two original source files; original products/initials/inputs/execution manifests unchanged. Early executions preceded continuation/report additions; original recorded hashes preserved, not replaced with final hashes. No byte-for-byte intermediate source snapshots were recorded."
    )
    write_json(out / "final_verification.json", result)
    products = {
        str(p.relative_to(root)): checksum(p) for p in out.rglob("*") if p.is_file()
    }
    write_json(
        out / "provenance.json",
        {
            "products": products,
            "final_code_sha256": final,
            "publication_sources": {
                str(p.relative_to(root)): checksum(p)
                for pattern in [
                    "src/ssta_model/*targeted_convergence.py",
                    "src/ssta_model/analysis/*targeted_convergence.py",
                    "configs/v01g2*",
                    "experiments/verify_v01g2*",
                    "docs/v01g2*",
                    "tests/test_targeted_convergence.py",
                ]
                for p in root.glob(pattern)
            },
            "preserved_original_execution_evidence": True,
            "authoritative_gate": "acceptance_gate.json",
        },
    )
    return len(products)


def runtime_report(root):
    """Explicit measured-workload totals and labelled duration extrapolations."""
    out = root / DESTINATION

    def total(base, names):
        rows = [read(base / name / "performance.json") for name in names]
        return {
            k: sum(r[k] for r in rows)
            for k in [
                "integration_seconds_including_monitoring",
                "implicit_operator_seconds",
                "advection_operator_seconds_including_quadrature",
                "solver_diagnostic_seconds",
                "implicit_solves",
                "advection_substeps",
                "coupling_intervals_completed",
            ]
        } | {
            "CG_iterations_mean": sum(
                r["CG_iterations_mean"] * r["implicit_solves"] for r in rows
            )
            / sum(r["implicit_solves"] for r in rows),
            "CG_iterations_max": max(r["CG_iterations_max"] for r in rows),
            "monitor_seconds": {
                k: sum(r["monitor_seconds"][k] for r in rows) for k in ["A", "B"]
            },
        }

    measured = {}
    for d in [0.25, 0.125]:
        measured[f"zero_main_{d}"] = total(
            out, [f"zero_{h}_{d}" for h in ["north", "south"]]
        )
        measured[f"zero_control_{d}"] = total(
            out, [f"control_{h}_{d}_zero" for h in ["north", "south"]]
        )
    measured["signed_selected_main"] = total(
        out, [f"G3_{h}_0.25_own" for h in ["north", "south"]]
    )
    measured["signed_selected_control"] = total(
        out, [f"control_{h}_0.25_signed" for h in ["north", "south"]]
    )
    # Previous controls' old monitor/performance fields are all measured here.
    for d in [3.0, 1.0]:
        measured[f"V01G_signed_main_{d}"] = total(
            root / OLD, [f"G3_{h}_{d}" for h in ["north", "south"]]
        )
        measured[f"V01G_signed_control_{d}"] = total(
            root / OLD, [f"G3_control_{h}_{d}" for h in ["north", "south"]]
        )
    estimates = {}
    for years, days in [(5, 1826.0), (75, 75 * 365.25)]:
        estimates[str(years)] = {
            k: measured[k]["integration_seconds_including_monitoring"] * days / 28
            for k in [
                "zero_main_0.25",
                "zero_control_0.25",
                "signed_selected_main",
                "signed_selected_control",
            ]
        }
    result = {
        "measured": measured,
        "estimated_seconds": estimates,
        "estimate_only": "Linear scaling of a single28-day February sample including monitoring; excludes load/output/analysis and future seasonal variations. Five-year duration1826days;75years assumes365.25days/year. No long integration performed.",
        "comparability": "V01-G signedG3 uses same domains, graph, initialization, forcing and monitor classes, but same-policy controls and host timing differ. Single samples are approximate workload comparisons, not universal speedups.",
    }
    write_json(out / "runtime_assessment.json", result)
    return result


def local_structure(root):
    """Diagnostic target-to-neighbour contrasts from saved completed states."""
    out = root / DESTINATION
    rows = []
    for path in sorted(out.glob("*/states.nc")):
        if "_complete" in str(path):
            continue
        h = "north" if "north" in str(path) else "south"
        locations = read(root / OLD / f"{h}_locations.json")
        with xr.open_dataset(path) as ds:
            values = ds.temperature_anomaly.values
            for index, t in enumerate(ds.elapsed_seconds.values):
                for loc in locations:
                    y, x = loc["row"], loc["column"]
                    neighbours = {}
                    for dy, dx in [(-1, 0), (1, 0), (0, -1), (0, 1)]:
                        ny, nx = y + dy, (x + dx) % values.shape[2]
                        if 0 <= ny < values.shape[1] and np.isfinite(
                            values[index, ny, nx]
                        ):
                            neighbours[f"dy{dy}_dx{dx}"] = float(
                                values[index, y, x] - values[index, ny, nx]
                            )
                    rows.append(
                        {
                            "case": path.parent.name,
                            "time_seconds": float(t),
                            "location": loc["name"],
                            "target_K": float(values[index, y, x]),
                            "target_minus_neighbour_K": neighbours,
                        }
                    )
    write_json(
        out / "local_neighbour_contrasts.json",
        {
            "rows": rows,
            "convention": "Diagnostic contrasts at actual target coordinates; existing active neighbours and periodic longitude, no numerical remapping or filtering.",
        },
    )
