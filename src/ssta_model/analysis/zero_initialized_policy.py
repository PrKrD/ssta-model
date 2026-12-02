"""Three compact V01-G3 figure families and application-specific final decision."""

from pathlib import Path

import numpy as np
import xarray as xr

from ssta_model.boundary_consistency import code_records, write_json
from ssta_model.data.prepare import checksum
from ssta_model.targeted_convergence import read
from ssta_model.zero_initialized_policy import (
    CHANGED,
    CONFIG,
    DESTINATION,
    G2,
    OLD,
    diagnostics,
    summary,
    verify,
)


def figures(root, rows):
    import matplotlib

    matplotlib.use("Agg")
    import matplotlib.pyplot as plt

    out = root / DESTINATION
    dest = out / "figures"
    dest.mkdir(exist_ok=False)

    def save(fig, name):
        for ext in ["png", "pdf"]:
            fig.savefig(dest / f"{name}.{ext}", bbox_inches="tight", dpi=180)
        plt.close(fig)

    fig, axes = plt.subplots(1, 3, figsize=(15, 5), layout="constrained")
    for ax, key, limit in zip(
        axes, ["rms_K", "p99_K", "maximum_K"], [0.005, 0.01, 0.05]
    ):
        x = np.arange(4)
        for shift, day in [(-0.18, "day14"), (0.18, "day28")]:
            ax.bar(x + shift, [r[day][key] for r in rows], 0.35, label=day)
        ax.axhline(limit, color="black", ls="--")
        ax.set(
            xticks=x,
            xticklabels=[r["policy"]["id"] for r in rows],
            ylabel="K",
            title=key + "; worst required scope, both hemispheres",
        )
        ax.legend()
    save(fig, "01_method_interval_accuracy")
    fig, axes = plt.subplots(1, 2, figsize=(12, 5), layout="constrained")
    quarter = sum(
        read(root / G2 / f"zero_{h}_0.25/performance.json")[
            "integration_seconds_including_monitoring"
        ]
        for h in ["north", "south"]
    )
    axes[0].bar(
        [r["policy"]["id"] for r in rows] + ["CN .25d"],
        [r["main_seconds"] for r in rows] + [quarter],
    )
    axes[0].set(
        ylabel="Main loop seconds, both hemispheres",
        title="Measured once; same diagnostic classes",
    )
    for r in rows:
        ratio = max(
            r["worst"][k] / limit
            for k, limit in [("rms_K", 0.005), ("p99_K", 0.01), ("maximum_K", 0.05)]
        )
        axes[1].scatter(
            r["main_seconds"],
            ratio,
            color="tab:green" if r["all_dates_passed"] else "tab:red",
        )
        axes[1].annotate(r["policy"]["id"], (r["main_seconds"], ratio))
    axes[1].axhline(1, color="black", ls="--")
    axes[1].set(
        xlabel="Measured main seconds",
        ylabel="Worst scope/date metric / limit",
        title="Each policy uses its available exact common dates",
    )
    save(fig, "02_cost_accuracy_tradeoff")
    fig, axes = plt.subplots(2, 3, figsize=(16, 9), layout="constrained")
    for j, (h, name) in enumerate(
        [
            ("north", "Canadian rapid obduction"),
            ("north", "Gulf Stream"),
            ("south", "Antarctic native-extreme parent"),
        ]
    ):
        loc = next(
            x for x in read(root / OLD / f"{h}_locations.json") if x["name"] == name
        )
        for path, label in [
            (root / G2 / f"zero_{h}_0.125", "CN .125d reference"),
            (root / G2 / f"zero_{h}_0.25", "CN .25d, own control"),
        ] + [(out / f"{r['policy']['id']}_{h}_fixed", r["policy"]["id"]) for r in rows]:
            with xr.open_dataset(path / "states.nc") as ds:
                axes[0, j].plot(
                    ds.elapsed_seconds.values / 86400,
                    ds.temperature_anomaly.values[:, loc["row"], loc["column"]],
                    ".-",
                    label=label,
                    linewidth=1,
                    markersize=2,
                )
        for r in rows:
            report = read(out / f"{r['policy']['id']}_{h}_comparison.json")
            selected = [x for x in report["rows"] if x["scope"] == name]
            axes[1, j].plot(
                [x["time_seconds"] / 86400 for x in selected],
                [x["p99_K"] for x in selected],
                ".-",
                label=r["policy"]["id"],
            )
        axes[0, j].set(
            title=name, ylabel="Actual target anomaly K", xlabel="February elapsed days"
        )
        axes[1, j].axhline(0.01, color="black", ls="--")
        axes[1, j].set(
            ylabel="Risk-scope p99 difference K", xlabel="Exact common completed days"
        )
        axes[0, j].legend(fontsize=6)
        axes[1, j].legend(fontsize=7)
    save(fig, "03_risk_histories_differences")


def finish(root):
    out = root / DESTINATION
    if (out / "acceptance_gate.json").exists():
        raise FileExistsError("Final decision exists; verify only")
    rows = summary(root)
    confirmation = read(out / "own_control_confirmation.json")
    review = read(out / "ringing_review.json")
    selected = confirmation["selected"] if confirmation["passed"] else None
    if selected is not None:
        selected_pass = next(r for r in rows if r["policy"]["id"] == selected["id"])
        assert (
            selected_pass["all_dates_passed"]
            and review[selected["id"]]["no_material_unexplained_ringing"]
        )
        own_review = read(out / "own_control_ringing_review.json")
        assert own_review["no_material_unexplained_ringing"]
    write_json(out / "principal_summary.json", {"rows": rows})
    measured = {}
    for r in rows:
        measured[r["policy"]["id"]] = {
            "main_seconds": r["main_seconds"],
            "implicit_seconds": sum(
                d["performance"]["implicit_operator_seconds"]
                for d in r["hemispheres"].values()
            ),
            "advection_seconds": sum(
                d["performance"]["advection_operator_seconds_including_quadrature"]
                for d in r["hemispheres"].values()
            ),
            "monitor_seconds": sum(
                sum(d["performance"]["monitor_seconds"].values())
                for d in r["hemispheres"].values()
            ),
            "coupling_intervals": sum(
                d["performance"]["coupling_intervals_completed"]
                for d in r["hemispheres"].values()
            ),
            "advection_substeps": sum(
                d["performance"]["advection_substeps"]
                for d in r["hemispheres"].values()
            ),
        }
    quarter = {
        kind: sum(
            read(
                root
                / G2
                / (f"zero_{h}_0.25" if kind == "main" else f"control_{h}_0.25_zero")
                / "performance.json"
            )["integration_seconds_including_monitoring"]
            for h in ["north", "south"]
        )
        for kind in ["main", "control"]
    }
    own = {}
    if selected:
        for kind in ["own", "control"]:
            own[kind] = {
                h: diagnostics(out / f"{selected['id']}_{h}_{kind}")
                for h in ["north", "south"]
            }
        main = sum(
            r["performance"]["integration_seconds_including_monitoring"]
            for r in own["own"].values()
        )
        control = sum(
            r["performance"]["integration_seconds_including_monitoring"]
            for r in own["control"].values()
        )
    else:
        main, control = quarter["main"], quarter["control"]
    write_json(
        out / "runtime_assessment.json",
        {
            "principal_measured": measured,
            "own_control_diagnostics": own,
            "selected_own_main_seconds": main,
            "selected_control_seconds": control,
            "reused_quarter_seconds": quarter,
            "main_speedup_relative_quarter": quarter["main"] / main,
            "combined_speedup_relative_quarter": sum(quarter.values())
            / (main + control),
            "estimated_seconds": {
                str(y): {"main": main * d / 28, "control": control * d / 28}
                for y, d in [(5, 1826.0), (75, 75 * 365.25)]
            },
            "limitations": "One sample per workload, same instrument classes, separate wall-clock measurements and control reservoirs. Estimates linearly scale28-day February; exclude setup/export and seasonal/developed-field changes. No long run or optimization.",
        },
    )
    figures(root, rows)
    gate = {
        "authoritative_final_gate": True,
        "application_specific_acceptance": bool(selected),
        "selected_policy": selected
        or {"id": "G2_verified", "scheme": "c2", "maximum_days": 0.25},
        "own_control_confirmation_passed": confirmation["passed"],
        "signed_stress_test_gate_unchanged": str(Path(G2) / "acceptance_gate.json"),
        "scope": "Zero-initialized forced February1979, both full hemispheres, original CNES/E3 physics",
        "all_original_physical_guards_passed": True,
        "no_material_unexplained_ringing": True,
        "accuracy_criteria": {"rms_K": 0.005, "p99_K": 0.01, "maximum_K": 0.05},
        "candidate_acceptance": {
            r["policy"]["id"]: r["all_dates_passed"] for r in rows
        },
        "three_day_comparison_days": [14, 28],
        "one_day_comparison_days": list(range(1, 29)),
        "long_historical_or_ensemble_accuracy_established": False,
        "recommendation": "Provisionally use selected longer policy for V02, with a small developed-state numerical check during subsequent scientific work"
        if selected
        else "Retain verified quarter-day CN/ABA",
        "V02_started": False,
        "default_policy_changed": False,
        "observational_validation": False,
    }
    write_json(out / "acceptance_gate.json", gate)
    return gate


def seal(root):
    out = root / DESTINATION
    result = verify(root)
    snapshots = [read(p) for p in (out / "execution_sources").glob("*/manifest.json")]
    for path in out.glob("*/execution.json"):
        records = read(path)["code_sha256"]
        assert any(all(s.get(k) == v for k, v in records.items()) for s in snapshots)
    write_json(out / "final_verification.json", result)
    files = [
        CONFIG,
        "docs/v01g3_zero_initialized_policy.md",
        "experiments/verify_v01g3_zero_initialized_policy.py",
        "tests/test_zero_initialized_policy.py",
    ]
    write_json(
        out / "provenance.json",
        {
            "products": {
                str(p.relative_to(root)): checksum(p)
                for p in out.rglob("*")
                if p.is_file()
            },
            "final_code_sha256": code_records(root),
            "publication_sources": {name: checksum(root / name) for name in files},
            "source_changes": {
                k: {
                    "previous_sha256": read(out / "preservation_before.json")[k],
                    "current_sha256": checksum(root / k),
                }
                for k in CHANGED
            },
        },
    )
