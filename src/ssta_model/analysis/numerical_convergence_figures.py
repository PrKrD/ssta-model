"""Publication figures for N01; all temperature trajectories are bounded tests."""

import csv
import json

import numpy as np

from ssta_model.numerical_convergence import DESTINATION


def figures(
    root, context, definition, rows, locations, states, budgets, performance, costs
):
    import matplotlib

    matplotlib.use("Agg")
    import matplotlib.pyplot as plt
    from matplotlib.patches import FancyArrowPatch, FancyBboxPatch

    out = root / DESTINATION / "diagnostics"
    plt.rcParams.update({"font.size": 9, "savefig.dpi": 220})

    def save(fig, name):
        fig.savefig(out / f"{name}.png", bbox_inches="tight")
        fig.savefig(out / f"{name}.pdf", bbox_inches="tight")
        plt.close(fig)

    fig, ax = plt.subplots(figsize=(12, 5), layout="constrained")
    ax.set(xlim=(0, 12), ylim=(0, 5))
    ax.axis("off")
    boxes = [
        (0.2, 3.2, "Real calendar forcing month\nF_turb + Q_Ek held fixed"),
        (4.2, 3.2, "n = ceil(month / max interval)\nActual interval Δt = month / n"),
        (8.2, 3.2, "Backward Euler\nSurface + diffusion + obduction"),
        (8.2, 0.8, "MUSCL–MC / SSP-RK2\nCFL ≤ 0.25 subcycling"),
        (4.2, 0.8, "Actual implicit and RK ledgers\nIndependent heat-budget guards"),
        (0.2, 0.8, "Repeat n coupling intervals\nSave float64 month-end state"),
    ]
    for x, y, text in boxes:
        ax.add_patch(
            FancyBboxPatch(
                (x, y),
                3.4,
                1.1,
                boxstyle="round,pad=0.1",
                facecolor="#eff3fa",
                edgecolor="#405879",
            )
        )
        ax.text(x + 1.7, y + 0.55, text, ha="center", va="center")
    for a, b in [
        ((3.7, 3.75), (4.05, 3.75)),
        ((7.7, 3.75), (8.05, 3.75)),
        ((9.9, 3.05), (9.9, 2.05)),
        ((8.05, 1.35), (7.7, 1.35)),
        ((4.05, 1.35), (3.7, 1.35)),
    ]:
        ax.add_patch(FancyArrowPatch(a, b, arrowstyle="->", mutation_scale=14))
    ax.text(
        5.7,
        2.55,
        "Original float64 matched-control temperatures\ninterpolated at the actual RK stage times",
        ha="center",
        va="center",
        fontsize=9,
    )
    fig.suptitle("N01 original prognostic method · first-order coupled scheme")
    save(fig, "01_numerical_method")
    audit = json.loads((root / DESTINATION / "solver_audit/solves.json").read_text())
    fig, axes = plt.subplots(1, 2, figsize=(12, 5), layout="constrained")
    for tol in [1e-12, 1e-13, 1e-14]:
        r = [v for v in audit if v["cg_rtol"] == tol]
        axes[0].scatter(
            [v["true_algebraic_relative_residual"] for v in r],
            [v["physical_maximum_W_m2"] for v in r],
            label=f"rtol={tol:g}",
            s=30,
        )
        axes[1].scatter(
            [v["rhs_norm"] for v in r],
            [v["conversion_roundoff_maximum_W_m2"] for v in r],
            label=f"rtol={tol:g}",
            s=30,
        )
    axes[0].axhline(1e-6, color="red", linestyle="--", label="Physical maximum guard")
    axes[0].set(
        xscale="log",
        yscale="log",
        xlabel="True algebraic relative L2 residual",
        ylabel="Maximum physical residual (W/m²)",
        title="Distinct norm and maximum-cell criteria",
    )
    axes[1].set(
        xscale="log",
        yscale="log",
        xlabel="Scaled RHS L2 norm",
        ylabel="max |E + ρcp r| (W/m²)",
        title="Independent flux and sparse-matvec evaluation",
    )
    for ax in axes:
        ax.legend()
        ax.grid(alpha=0.2)
    save(fig, "02_algebraic_physical_residuals")
    comparisons = list(
        csv.DictReader((root / DESTINATION / "solver_audit/comparisons.csv").open())
    )
    fig, axes = plt.subplots(1, 3, figsize=(14, 4), layout="constrained")
    tolerances = [1e-12, 1e-13, 1e-14]
    for ax, key, title in [
        (axes[0], "physical_maximum_W_m2", "Maximum physical residual (W/m²)"),
        (axes[1], "iterations", "CG iterations"),
    ]:
        values = [[r[key] for r in audit if r["cg_rtol"] == tol] for tol in tolerances]
        ax.plot(tolerances, [max(v) for v in values], marker="o", label="Maximum")
        ax.plot(tolerances, [np.mean(v) for v in values], marker="s", label="Mean")
        ax.set(xscale="log", xlabel="CG rtol", title=title)
        ax.invert_xaxis()
        ax.legend()
        ax.grid(alpha=0.2)
    axes[0].set_yscale("log")
    errors = [
        max(
            float(r["maximum_temperature_difference_from_tight_K"])
            for r in comparisons
            if float(r["rtol"]) == tol
            and r["maximum_temperature_difference_from_tight_K"]
        )
        for tol in tolerances
    ]
    axes[2].plot(tolerances, errors, marker="o")
    axes[2].set(
        xscale="log",
        xlabel="CG rtol",
        ylabel="K",
        title="Max temperature difference from 1e-14 solve",
    )
    axes[2].invert_xaxis()
    axes[2].grid(alpha=0.2)
    save(fig, "03_solver_tolerance")
    fig, axes = plt.subplots(1, 3, figsize=(15, 5), layout="constrained")
    for ax, key, title, limit in zip(
        axes,
        ["rms_K", "p99_K", "maximum_K"],
        ["Area-weighted RMS", "Area-weighted p99", "Maximum local difference"],
        [0.005, 0.01, 0.05],
    ):
        for h in ["north", "south"]:
            for first in definition["window_first_indices"]:
                selected = [
                    next(
                        r
                        for r in rows
                        if r["hemisphere"] == h
                        and r["first"] == first
                        and r["scope"] == "full_active"
                        and r["comparison"] == f"main_{days}_minus_0.25"
                    )
                    for days in [3.0, 1.0, 0.5]
                ]
                ax.plot(
                    [3, 1, 0.5],
                    [r[key] for r in selected],
                    marker="o",
                    label=f"{h} {selected[0]['window']}",
                )
        ax.axhline(limit, color="red", linestyle="--")
        ax.set(
            xscale="log",
            yscale="log",
            xlabel="Maximum coupling interval (days)",
            ylabel="K",
            title=title,
        )
        ax.grid(alpha=0.2)
    axes[-1].legend(fontsize=7)
    fig.suptitle(
        "Differences from finest tested 0.25 day policy · not an exact reference"
    )
    save(fig, "04_temporal_convergence")
    fig, axes = plt.subplots(2, 3, figsize=(14, 7), layout="constrained")
    bound = max(
        float(np.nanmax(abs(states[h, f, 3.0][1:] - states[h, f, 0.25][1:])))
        for h in ["north", "south"]
        for f in definition["window_first_indices"]
    )
    for j, h in enumerate(["north", "south"]):
        data = context["hemispheres"][h]["data"]
        lat, lon = np.meshgrid(data["latitude"], data["longitude"], indexing="ij")
        use = data["active"]
        for k, first in enumerate(definition["window_first_indices"]):
            d = states[h, first, 3.0][-1] - states[h, first, 0.25][-1]
            sc = axes[j, k].scatter(
                (lon[use] + 180) % 360 - 180,
                lat[use],
                c=d[use],
                s=0.8,
                vmin=-bound,
                vmax=bound,
                cmap="RdBu_r",
                rasterized=True,
            )
            axes[j, k].set(
                title=f"{h} · window {rows[next(i for i, r in enumerate(rows) if r['first'] == first)]['window']}",
                xlabel="Longitude (°E)",
                ylabel="Latitude (°N)",
            )
            fig.colorbar(sc, ax=axes[j, k], label="3 minus 0.25 day, endpoint K")
    fig.suptitle(
        "Main integration with identical fixed original control · common symmetric scale"
    )
    save(fig, "05_spatial_differences")
    fig, axes = plt.subplots(2, 3, figsize=(14, 7), layout="constrained")
    for j, h in enumerate(["north", "south"]):
        for k, first in enumerate(definition["window_first_indices"]):
            loc = next(
                r
                for r in locations
                if r["hemisphere"] == h
                and r["first"] == first
                and r["comparison"] == "main_3.0_minus_0.25"
                and r["scope"] == "full_active"
            )
            y, x = np.unravel_index(
                loc["native_index"], context["hemispheres"][h]["grid"].shape
            )
            for days in [3.0, 1.0, 0.5, 0.25]:
                axes[j, k].plot(
                    [0, 1, 2],
                    states[h, first, days][:, y, x],
                    marker="o",
                    label=f"{days} day",
                )
            axes[j, k].set(
                xlabel="Months since identical warm start",
                ylabel="K",
                xticks=[0, 1, 2],
                title=f"{h} {loc['window']} · {loc['latitude']:.3f}°, {loc['longitude']:.3f}°\nH={loc['H_m']:.1f} m",
            )
            axes[j, k].grid(alpha=0.2)
    axes[-1, -1].legend()
    save(fig, "06_local_temperature")
    scopes = [
        "full_active",
        "supported",
        "interior",
        "boundary_influenced",
        "strong_current_top_decile",
        "frontal_top_decile",
        *REGIONS,
    ]
    fig, ax = plt.subplots(figsize=(12, 6), layout="constrained")
    for offset, days in [(-0.2, 3.0), (0.2, 0.5)]:
        values = [
            max(
                r["maximum_K"]
                for r in rows
                if r["scope"] == scope and r["comparison"] == f"main_{days}_minus_0.25"
            )
            for scope in scopes
        ]
        ax.barh(
            np.arange(len(scopes)) + offset,
            values,
            height=0.38,
            label=f"{days} minus 0.25 day",
        )
    ax.axvline(0.05, color="red", linestyle="--", label="Local criterion")
    ax.set(
        yticks=np.arange(len(scopes)),
        yticklabels=[s.replace("_", " ") for s in scopes],
        xlabel="Maximum absolute local difference (K)",
        title="Worst across windows and hemispheres; same geographical masks for each comparison",
    )
    ax.legend()
    ax.grid(axis="x", alpha=0.2)
    save(fig, "07_region_convergence")
    fig = budget_figure(budgets)
    save(fig, "08_process_budgets")
    fig, axes = plt.subplots(1, 2, figsize=(12, 5), layout="constrained")
    for days in [3.0, 1.0, 0.5]:
        cost = next(r for r in costs if r["days"] == days)
        selected = [r for r in rows if r["comparison"] == f"main_{days}_minus_0.25"]
        x = cost["estimated_five_year_core_seconds"] / 60
        for ax, key, limit in [(axes[0], "rms_K", 0.005), (axes[1], "maximum_K", 0.05)]:
            y = max(r[key] for r in selected)
            ax.scatter([x], [y])
            ax.annotate(
                f"{days} day", (x, y), xytext=(4, 4), textcoords="offset points"
            )
            ax.axhline(limit, color="red", linestyle="--")
            ax.set(
                yscale="log",
                xlabel="Extrapolated five-year core runtime (minutes)",
                ylabel="K",
                title=f"Worst across tested masks · {key}",
            )
            ax.grid(alpha=0.2)
    fig.suptitle(
        "Bounded single-thread timings including scalar diagnostics · no long-run measurements"
    )
    save(fig, "09_accuracy_cost")


REGIONS = ["North Atlantic", "North Pacific", "South Atlantic", "Southern Indian Ocean"]


def budget_figure(budgets):
    """Use a common work scale; global conservative diffusion is nearly zero."""
    import matplotlib.pyplot as plt

    fig, ax = plt.subplots(figsize=(12, 5), layout="constrained")
    processes = list(dict.fromkeys(r["process"] for r in budgets))
    for days in [3.0, 1.0, 0.5]:
        selected = [r for r in budgets if r["comparison"] == f"main_{days}_minus_0.25"]
        scale = max(
            sum(
                abs(r["fine_J"])
                for r in selected
                if r["process"] != "heat_content_change_J"
            ),
            1,
        )
        values = [
            sum(abs(r["difference_J"]) for r in selected if r["process"] == key) / scale
            for key in processes
        ]
        ax.plot(
            np.arange(len(processes)),
            values,
            marker="o",
            label=f"{days} minus 0.25 day",
        )
    ax.set(
        xticks=np.arange(len(processes)),
        xticklabels=[p.replace("_J", "").replace("_", "\n") for p in processes],
        ylabel="Sum |budget difference| / common sum |fine process budgets|",
        title="Actual process ledgers · conservative net diffusion is roundoff",
    )
    ax.set_yscale("symlog", linthresh=1e-15)
    ax.legend()
    ax.grid(alpha=0.2)
    return fig


def export_corrected_budget(root):
    """Preserve the first export and append its stable presentation."""
    import csv

    import matplotlib

    matplotlib.use("Agg")
    import matplotlib.pyplot as plt

    from ssta_model.boundary_consistency import write_json
    from ssta_model.data.prepare import checksum

    output = root / DESTINATION
    folder = output / "presentation"
    folder.mkdir(exist_ok=False)
    rows = list(csv.DictReader((output / "diagnostics/budget_differences.csv").open()))
    for row in rows:
        for key in ["coarse_J", "fine_J", "difference_J"]:
            row[key] = float(row[key])
    fig = budget_figure(rows)
    for suffix in ["png", "pdf"]:
        fig.savefig(
            folder / f"08_process_budgets.{suffix}", bbox_inches="tight", dpi=220
        )
    plt.close(fig)
    write_json(
        folder / "provenance.json",
        {
            "reason": "The initial figure normalized by each net process budget. Global conservative diffusion is near zero, making that ratio ill-conditioned. This export uses a common absolute process-work scale. Original figure, budgets and hashes retained; no simulation or analysis field changed.",
            "source_sha256": checksum(output / "diagnostics/budget_differences.csv"),
            "products": {p.name: checksum(p) for p in folder.iterdir() if p.is_file()},
        },
    )
