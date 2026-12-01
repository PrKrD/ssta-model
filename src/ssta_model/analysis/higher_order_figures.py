"""N02 scientific figures with explicit finite references and shared scales."""

import csv
import json

import numpy as np

from ssta_model.analysis.higher_order_coupling import read
from ssta_model.higher_order_coupling import DESTINATION, N01

NAMES = {
    "a": "BE / BAB",
    "b": "CN / Lie",
    "c1": "CN / BAB",
    "c2": "CN / ABA",
    "be_lie": "BE / Lie",
}


def records(path):
    return list(csv.DictReader(path.open()))


def figures(root, context):
    import matplotlib

    matplotlib.use("Agg")
    import matplotlib.pyplot as plt
    from matplotlib.patches import FancyArrowPatch, FancyBboxPatch

    out = root / DESTINATION
    dest = out / "diagnostics"
    plt.rcParams.update({"font.size": 9, "savefig.dpi": 220})

    def save(fig, name):
        fig.savefig(dest / f"{name}.png", bbox_inches="tight")
        fig.savefig(dest / f"{name}.pdf", bbox_inches="tight")
        plt.close(fig)

    fig, ax = plt.subplots(figsize=(13, 6), layout="constrained")
    ax.axis("off")
    ax.set(xlim=(0, 13), ylim=(-0.5, 5.5))
    methods = [
        ("Reference BE/Lie", ["B(Δ)", "A(Δ)"]),
        ("A: BE/BAB", ["B(Δ/2)", "A(Δ)", "B(Δ/2)"]),
        ("B: CN/Lie", ["B(Δ)", "A(Δ)"]),
        ("C1: CN/BAB", ["B(Δ/2)", "A(Δ)", "B(Δ/2)"]),
        ("C2: CN/ABA", ["A(Δ/2)", "B(Δ)", "A(Δ/2)"]),
    ]
    for i, (label, stages) in enumerate(methods):
        y = 4.5 - i
        ax.text(0.1, y + 0.2, label, va="center")
        for j, s in enumerate(stages):
            x = 3.2 + 3 * j
            ax.add_patch(
                FancyBboxPatch(
                    (x, y - 0.1),
                    2.1,
                    0.6,
                    boxstyle="round,pad=.1",
                    facecolor="#e7eef8" if s.startswith("B") else "#e4f2e7",
                )
            )
            ax.text(x + 1.05, y + 0.2, s, ha="center", va="center")
            if j:
                ax.add_patch(
                    FancyArrowPatch(
                        (x - 0.8, y + 0.2),
                        (x - 0.12, y + 0.2),
                        arrowstyle="->",
                        mutation_scale=12,
                    )
                )
    ax.text(
        6.5,
        -0.1,
        "Each operator covers Δ physical time; stage durations are not added to the boundary clock",
        ha="center",
    )
    save(fig, "01_schemes")
    r = records(out / "controlled/amplification.csv")
    z = np.array([float(v["z"]) for v in r])
    fig, axes = plt.subplots(1, 2, figsize=(12, 4.5), layout="constrained")
    for method in ["exact", "BE", "CN", "CN_two_halves"]:
        v = np.array([float(x[method]) for x in r])
        axes[0].plot(z, v, label=method)
        axes[1].plot(z, abs(v - np.exp(-z)), label=method)
    axes[0].axvline(2, color="gray", linestyle="--")
    axes[0].axhline(0, color="gray", linewidth=0.5)
    axes[0].set(
        xlabel="z = rate × stage duration",
        ylabel="Amplification",
        title="A-stability does not imply stiff damping",
    )
    axes[1].set(
        xlabel="z",
        ylabel="Absolute amplification error",
        title="Isolated scalar relaxation",
    )
    axes[0].set_xscale("symlog", linthresh=0.1)
    axes[1].set_xscale("symlog", linthresh=0.1)
    axes[1].set_yscale("symlog", linthresh=1e-6)
    axes[1].set_ylim(bottom=0)
    for a in axes:
        a.legend()
        a.grid(alpha=0.2)
    save(fig, "02_amplification")
    r = records(out / "controlled/manufactured_orders.csv")
    fig, axes = plt.subplots(1, 2, figsize=(12, 4.5), layout="constrained")
    for s in ["a", "b", "c1", "c2"]:
        v = [x for x in r if x["scheme"] == s]
        for a, key in zip(axes, ["rms_error", "maximum_error"]):
            a.loglog(
                [float(x["dt"]) for x in v],
                [float(x[key]) for x in v],
                marker="o",
                label=NAMES[s],
            )
    for a in axes:
        a.set(
            xlabel="Dimensionless step",
            ylabel="Error",
            title="Manufactured noncommuting affine problem",
        )
        a.legend()
        a.grid(alpha=0.2)
    save(fig, "03_manufactured_convergence")
    policy = json.loads((out / "refined_assessment/policy_selection.json").read_text())
    scores = policy["scores"]
    cases = [
        ("be_lie", 0.5),
        ("a", 3.0),
        ("a", 1.0),
        ("b", 3.0),
        ("b", 1.0),
        ("c1", 3.0),
        ("c1", 1.0),
        ("c2", 3.0),
        ("c2", 1.0),
    ]
    fig, axes = plt.subplots(1, 3, figsize=(16, 6), layout="constrained")
    for a, key, limit in zip(
        axes, ["worst_rms_K", "worst_p99_K", "worst_maximum_K"], [0.005, 0.01, 0.05]
    ):
        values = [
            next(r[key] for r in scores if r["scheme"] == s and r["days"] == d)
            for s, d in cases
        ]
        a.barh(np.arange(len(cases)), values)
        a.axvline(limit, color="red", linestyle="--")
        a.set(
            xscale="log",
            yticks=np.arange(len(cases)),
            yticklabels=[f"{NAMES[s]} {d:g} d" for s, d in cases],
            xlabel="K",
            title=key.replace("worst_", "").replace("_", " "),
        )
    fig.suptitle(
        "Worst across all common masks/windows · finite quarter-day CN/ABA reference"
    )
    save(fig, "04_real_data_errors")
    fig, axes = plt.subplots(2, 3, figsize=(14, 7), layout="constrained")
    fields = {}
    for h in ["north", "south"]:
        for first in [1, 3, 51]:
            a = read(out / "screen" / f"c2_{h}_{first}_3.0.nc")[1:]
            b = read(out / "refinement" / f"c2_{h}_{first}_0.25.nc")[1:]
            diff = a - b
            index = np.argmax(abs(np.nan_to_num(diff)), axis=0)
            fields[h, first] = np.take_along_axis(diff, index[None], axis=0)[0]
    limit = max(float(np.nanmax(abs(v))) for v in fields.values())
    for j, h in enumerate(["north", "south"]):
        data = context["hemispheres"][h]["data"]
        use = data["active"]
        lat, lon = np.meshgrid(data["latitude"], data["longitude"], indexing="ij")
        for k, first in enumerate([1, 3, 51]):
            sc = axes[j, k].scatter(
                (lon[use] + 180) % 360 - 180,
                lat[use],
                c=fields[h, first][use],
                s=0.8,
                cmap="RdBu_r",
                vmin=-limit,
                vmax=limit,
                rasterized=True,
            )
            axes[j, k].set(
                title=f"{h} · first forcing index {first}",
                xlabel="Longitude (°E)",
                ylabel="Latitude (°N)",
            )
            fig.colorbar(sc, ax=axes[j, k], label="K")
    fig.suptitle(
        "CN/ABA 3 minus 0.25 day · signed value at each cell's worst of two endpoints"
    )
    save(fig, "05_spatial_errors")
    fig, axes = plt.subplots(2, 2, figsize=(13, 7), layout="constrained")
    for j, h in enumerate(["north", "south"]):
        item = context["hemispheres"][h]
        data = item["data"]
        n01 = records(root / N01 / "assessment/principal_numerical_cells.csv")
        front = next(
            v for v in n01 if v["hemisphere"] == h and v["window"] == "1979-02"
        )
        front_id = int(front["native_index"])
        rate = np.nan_to_num(item["exchange"]["lambda"], nan=0)
        rapid_id = int(np.argmax(rate))
        for k, native in enumerate([front_id, rapid_id]):
            y, x = np.unravel_index(native, item["grid"].shape)
            curves = [
                ("BE/Lie .5", read(root / N01 / f"trajectories/main_{h}_1_0.5.nc")),
                ("CN/ABA 3", read(out / "screen" / f"c2_{h}_1_3.0.nc")),
                ("CN/ABA 1", read(out / "screen" / f"c2_{h}_1_1.0.nc")),
                ("CN/ABA .125", read(out / "higher_reference" / f"c2_{h}_1_0.125.nc")),
            ]
            for label, a in curves:
                axes[j, k].plot([0, 1, 2], a[:, y, x], marker="o", label=label)
            axes[j, k].set(
                xticks=[0, 1, 2],
                xlabel="Months since identical warm start",
                ylabel="K",
                title=f"{h} {'front' if k == 0 else 'rapid obduction'} · H={data['H'][y, x]:.1f} m",
            )
            axes[j, k].grid(alpha=0.2)
    axes[-1, -1].legend(fontsize=8)
    save(fig, "06_front_relaxation")
    r = records(out / "stiffness/unforced_modes.csv")
    fig, axes = plt.subplots(2, 2, figsize=(13, 7), layout="constrained")
    for j, h in enumerate(["north", "south"]):
        for method, halves, label in [
            ("backward_euler", 1, "BE full"),
            ("crank_nicolson", 1, "CN full"),
            ("crank_nicolson", 2, "CN two halves"),
        ]:
            v = [
                x
                for x in r
                if x["hemisphere"] == h
                and x["seed"] == "approximate_high_mode"
                and x["method"] == method
                and int(x["implicit_stages_per_interval"]) == halves
                and float(x["days"]) == 3.0
            ]
            time = [int(x["interval"]) * 3 for x in v]
            axes[j, 0].semilogy(
                time, [float(x["energy_ratio"]) for x in v], marker="o", label=label
            )
            axes[j, 1].plot(
                time,
                [float(x["initial_mode_projection"]) for x in v],
                marker="o",
                label=label,
            )
        axes[j, 0].set(
            title=h + " · unforced mass-weighted anomaly energy",
            xlabel="Days",
            ylabel="Energy / initial",
        )
        axes[j, 1].set(
            title=h + " · mode projection, sign and persistence",
            xlabel="Days",
            ylabel="Projection / initial",
        )
        for a in axes[j]:
            a.legend()
            a.grid(alpha=0.2)
    fig.suptitle(
        "Original physical implicit operator · unit-normalized diagnostic high mode; not an observed SST state"
    )
    save(fig, "07_stiff_modes")
    r = records(out / "refined_assessment/budget_differences.csv")
    processes = list(dict.fromkeys(v["process"] for v in r))
    fig, ax = plt.subplots(figsize=(13, 5), layout="constrained")
    for s, d in [("be_lie", 0.5), ("a", 1.0), ("c1", 3.0), ("c2", 3.0), ("c2", 1.0)]:
        v = [x for x in r if x["scheme"] == s and float(x["days"]) == d]
        scale = max(
            sum(
                abs(float(x["reference_J"]))
                for x in v
                if x["process"] != "heat_content_change_J"
            ),
            1,
        )
        values = [
            sum(abs(float(x["difference_J"])) for x in v if x["process"] == p) / scale
            for p in processes
        ]
        ax.plot(
            np.arange(len(processes)), values, marker="o", label=f"{NAMES[s]} {d:g} d"
        )
    ax.set(
        xticks=np.arange(len(processes)),
        xticklabels=[p.replace("_J", "").replace("_", "\n") for p in processes],
        ylabel="Absolute difference / common reference process-work scale",
        title="Actual integrated ledgers · conservative net diffusion remains roundoff",
    )
    ax.set_yscale("symlog", linthresh=1e-15)
    ax.set_ylim(bottom=0)
    ax.legend(fontsize=8)
    ax.grid(alpha=0.2)
    save(fig, "08_integrated_budgets")
    fig, axes = plt.subplots(1, 2, figsize=(13, 5), layout="constrained")
    for r in scores:
        axes[0].scatter(r["wall_seconds_six_global_months"], r["worst_maximum_K"])
        if r in policy["Pareto_frontier_maximum_error_vs_core_time"] or (
            r["scheme"] == "be_lie" and r["days"] == 0.5
        ):
            axes[0].annotate(
                f"{NAMES[r['scheme']]} {r['days']:g}",
                (r["wall_seconds_six_global_months"], r["worst_maximum_K"]),
                xytext=(3, 3),
                textcoords="offset points",
                fontsize=7,
            )
    frontier = sorted(
        policy["Pareto_frontier_maximum_error_vs_core_time"],
        key=lambda r: r["wall_seconds_six_global_months"],
    )
    axes[0].plot(
        [r["wall_seconds_six_global_months"] for r in frontier],
        [r["worst_maximum_K"] for r in frontier],
        linestyle="--",
        color="gray",
    )
    axes[0].axhline(0.05, color="red", linestyle=":")
    axes[0].set(
        yscale="log",
        xlabel="Instrumented core seconds / six global months",
        ylabel="Worst maximum error (K)",
        title="Finite CN quarter-day reference; Pareto frontier",
    )
    timing = json.loads((out / "production_timing/timings.json").read_text())
    for s, label in [("be_lie", "BE/Lie 0.5 d"), ("c2", "CN/ABA 3 d")]:
        totals = [
            sum(
                v["wall_seconds"]
                for v in timing
                if v["scheme"] == s and v["repeat"] == i
            )
            for i in [1, 2]
        ]
        axes[1].bar(label, np.mean(totals), yerr=np.ptp(totals) / 2)
    axes[1].set(
        ylabel="Core seconds / two global months",
        title="Paired production-style repeats · diagnostics off",
    )
    save(fig, "09_accuracy_runtime")
    r = records(out / "refined_assessment/observed_orders.csv")
    fig, axes = plt.subplots(1, 2, figsize=(14, 5), layout="constrained")
    scopes = [
        "full_active",
        "supported",
        "interior",
        "boundary_influenced",
        "strong_current_top_decile",
        "frontal_top_decile",
    ]
    for ax, key in zip(axes, ["rms_order", "maximum_order"]):
        for s, offset in [("a", -0.12), ("c2", 0.12)]:
            for i, scope in enumerate(scopes):
                v = [
                    float(x[key]) for x in r if x["scheme"] == s and x["scope"] == scope
                ]
                ax.errorbar(
                    i + offset,
                    np.mean(v),
                    yerr=[[np.mean(v) - min(v)], [max(v) - np.mean(v)]],
                    marker="o",
                    label=NAMES[s] if i == 0 else None,
                    capsize=3,
                )
        ax.axhline(1, color="gray", linestyle=":")
        ax.axhline(2, color="gray", linestyle="--")
        ax.set(
            xticks=np.arange(len(scopes)),
            xticklabels=[s.replace("_", "\n") for s in scopes],
            ylabel="Observed order",
            title=key.replace("_", " ") + " · range across windows/hemispheres",
        )
        ax.legend()
        ax.grid(alpha=0.2)
    fig.suptitle(
        "Uniform one / half / quarter day refinements; limiter and CFL quantization can reduce order"
    )
    save(fig, "10_observed_order")
