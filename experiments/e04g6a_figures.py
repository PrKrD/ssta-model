"""Direct timing and sustained latency plots for the service qualification."""

import matplotlib.pyplot as plt
import numpy as np
from e04g6a import D, read


def main():
    plt.rcParams.update(
        {
            "axes.spines.top": False,
            "axes.spines.right": False,
            "axes.titlelocation": "left",
            "axes.titleweight": "bold",
            "font.size": 9,
            "axes.grid": True,
            "axes.axisbelow": True,
            "grid.alpha": 0.18,
        }
    )
    r = read(D / "results.json")
    labels = ["E04f", "D50 baseline", "Verification", "Scientific", "Interactive"]
    colors = ["#576477", "#476c99", "#805d9d", "#007f74", "#c25529"]
    fig, (a, b) = plt.subplots(1, 2, figsize=(10, 3.8), layout="constrained")
    for j, k in enumerate("HBVSI"):
        v = r["summary"][k]
        for kind, alpha in [("wall", 0.28), ("integration", 1)]:
            x, y = v[kind]
            a.barh(j, x, xerr=y, color=colors[j], alpha=alpha, capsize=2)
        a.text(
            v["integration"][0] - 4,
            j,
            f"{v['integration'][0]:.1f}",
            color="white",
            ha="right",
            va="center",
        )
    a.set(
        title="One paired year • two fresh blocks",
        yticks=range(5),
        yticklabels=labels,
        xlabel="Seconds • darker = integration, pale = wall",
    )
    a.invert_yaxis()
    keys = [
        "implicit_except_record",
        "advection_except_probe",
        "solver_record",
        "coupling_other",
        "stage_monitor",
        "cell_diagnostics",
        "advection_probe",
    ]
    for j, key in enumerate(keys):
        x = np.mean([r["trials"][t][key] for t in ("aB", "bB")])
        b.barh(j, x, color=colors[1] if j < 2 else colors[2] if j != 3 else colors[0])
        b.text(x + 0.3, j, f"{x:.1f}", va="center")
    b.set(
        title="D50 baseline • inside integration",
        yticks=range(7),
        yticklabels=[
            "Thermal",
            "Advection",
            "Solver records",
            "Coupling",
            "Stage monitors",
            "Cell maps",
            "Face probes",
        ],
        xlabel="Seconds per paired year",
        xlim=(0, 33),
    )
    b.invert_yaxis()
    fig.savefig(D / "e04g6a_cost.png", dpi=160)
    plt.close(fig)
    fig, (a, b) = plt.subplots(1, 2, figsize=(10, 3.9), layout="constrained")
    for k, color, title in zip("SI", colors[3:], labels[3:], strict=True):
        records = read(D / ("l" + k) / "result.json")["records"]
        days = (
            np.array([v["solves"] for v in records.values()]).reshape(-1, 4)[:, 0] / 2
        )
        seconds = (
            np.array([v["integration"] for v in records.values()]).reshape(-1, 4).sum(1)
        )
        a.plot(np.arange(1, 61), seconds * 1000 / days, label=title, color=color)
    a.set(
        title="Five continuous years",
        xlabel="Month from February 2008",
        ylabel="Integration ms per simulated day • all four fields",
    )
    a.legend(frameon=False)
    for j, key in enumerate(
        ("L_control/north", "L_control/south", "L0/north", "L0/south")
    ):
        v = r["latency_ms"][key]
        for i, k in enumerate(("advance", "with_snapshot")):
            n, x, y, z, _ = v[k]
            pos = j + 0.18 * (2 * i - 1)
            b.plot([x, z], [pos, pos], color=colors[3 + i])
            b.scatter(
                [x, y, z],
                [pos] * 3,
                s=[42, 18, 8],
                color=colors[3 + i],
                label=("Advance", "With snapshot")[i] if j == 0 else None,
            )
    b.set(
        title="Warm interactive half-day calls",
        yticks=range(4),
        yticklabels=["Control N", "Control S", "B0 N", "B0 S"],
        xlabel="Milliseconds • median to p95 and p99",
        ylim=(-0.6, 4.4),
    )
    b.legend(frameon=False, loc="upper left", ncol=2)
    fig.savefig(D / "e04g6a_latency.png", dpi=160)
    plt.close(fig)


if __name__ == "__main__":
    main()
