"""Plot measured paired timings and source-count estimates from E04g-4a."""

import json
from pathlib import Path
from statistics import median

import matplotlib.pyplot as plt
import numpy as np

D = Path("docs/engineering")
COLORS = ("#526780", "#097a70")


def bars(ax, title, labels, values, unit):
    ax.set_title(title, loc="left", weight="bold", pad=12)
    y = np.arange(len(labels))
    high = max(map(max, values))
    for j, row in enumerate(values):
        b = ax.barh(y + (j - 0.5) * 0.37, row, 0.32, color=COLORS[j])
        ax.bar_label(b, fmt="%.2f", padding=4, fontsize=9)
    ax.set_yticks(y, labels)
    ax.invert_yaxis()
    ax.set_xlim(0, high * 1.25)
    ax.set_xlabel(unit, loc="left")
    ax.grid(axis="x", alpha=0.19)
    ax.set_axisbelow(True)
    ax.spines[:].set_visible(False)
    ax.tick_params(length=0, pad=6)


def canvas(title):
    fig, axes = plt.subplots(2, 2, figsize=(12, 7.6))
    fig.subplots_adjust(
        left=0.16, right=0.98, bottom=0.12, top=0.83, hspace=0.61, wspace=0.55
    )
    fig.text(0.035, 0.93, title, fontsize=18, weight="bold")
    for x, label, color in zip(
        (0.036, 0.19), ("■  Parent", "■  E04g-4a"), COLORS, strict=True
    ):
        fig.text(x, 0.882, label, color=color, weight="bold")
    return fig, axes.flat


def plot(r, out):
    out.mkdir(parents=True, exist_ok=True)
    year = list(map(r["annual"].get, ["original", "candidate"]))
    fig, ax = canvas("Full reporting  /  where the year goes")

    def series(keys):
        return [[a[k][0] for k in keys] for a in year]

    bars(
        ax[0],
        "Integration components",
        [
            "Implicit",
            "Advance*",
            "Observer*",
            "Solve report",
            "Monitor",
            "Cell checks",
            "Coupling",
        ],
        series(
            [
                "implicit_except_record",
                "advection_except_probe",
                "advection_probe",
                "solver_record",
                "stage_monitor",
                "cell_diagnostics",
                "coupling_other",
            ]
        ),
        "seconds per year",
    )
    bars(
        ax[1],
        "Same work, including both bins",
        ["Transport", "Control†", "B0†", "Refinement"],
        series(["transport", "control", "B0", "fine"]),
        "seconds · † main integration by case",
    )
    bars(
        ax[2],
        "Measured wall and integration",
        ["Year", "Integration", "Feb–Mar"],
        [
            v + [r["short"][k]["wall"][0]]
            for v, k in zip(
                series(["wall", "integration"]), ["base", "full"], strict=True
            )
        ],
        "seconds · median of 2 years or 3 short runs",
    )
    for i, k in enumerate(["original", "candidate"]):
        for j in ("", "2"):
            a = r["times"][k + j]
            ax[3].scatter(
                a["wall"],
                a["peak"] / 1e9,
                s=75,
                color=COLORS[i],
                marker="o" if not j else "s",
            )
    ax[3].set(
        title="Annual repeats · circles first, squares second",
        xlabel="wall seconds",
        ylabel="peak RSS (GB)",
    )
    ax[3].margins(0.2)
    ax[3].grid(alpha=0.19)
    fig.text(
        0.035,
        0.027,
        "* Conservative scatter moved from observer into advance. Compare their sum. All four years have zero decoded field error.",
        fontsize=10,
    )
    fig.savefig(out / "e04g4a_year.png", dpi=150)
    fig, ax = canvas("Transport  /  matched probes and memory costs")
    hs = ["north", "south"]

    def probes(fn):
        return [
            [
                median(fn(r["probes"][k + i]["L0/" + h], k) for i in ("", "2"))
                for h in hs
            ]
            for k in ("matched", "full")
        ]

    bars(
        ax[0],
        "RHS + accounting",
        hs,
        probes(lambda x, k: x["pair"]["ordinary" if k == "matched" else "fused"]["us"]),
        "µs per pair · checked native calls",
    )
    bars(
        ax[1],
        "Six-hour interval",
        hs,
        probes(lambda x, k: x["interval"]["step"]["us"] / 1e3),
        "ms · complete transport with observer",
    )
    bars(
        ax[2],
        "Selected reads · estimated",
        hs,
        [[r["traffic"][h][k] / 1e6 for h in hs] for k in ("old_stream", "new_stream")],
        "MB per RHS · indices + removed face pass",
    )
    bars(
        ax[3],
        "Warm temporary peak",
        hs,
        probes(lambda x, k: x["interval"]["step"]["peak"] / 1e6),
        "MB · tracemalloc, not process RSS",
    )
    fig.text(
        0.035,
        0.027,
        "March proxy from February endpoint · median of two batch medians · estimates count logical array operands, not DRAM transfers.",
        fontsize=10,
    )
    fig.savefig(out / "e04g4a_memory.png", dpi=150)


if __name__ == "__main__":
    plot(json.loads((D / "e04g4a_results.json").read_bytes()), Path("runs/e04g4a"))
