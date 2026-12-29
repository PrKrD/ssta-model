"""Plot sealed E04f summaries and retained endpoint fields; no model execution."""

import hashlib
import json
import os
from pathlib import Path

import matplotlib as mpl
import matplotlib.pyplot as plt
import numpy as np

ROOT = Path(__file__).resolve().parents[1]
EVIDENCE = ROOT / "runs/e04f"
OUT = Path(os.environ.get("E04F_FIGURES", EVIDENCE / "plots"))
BLUE, ORANGE, TEAL, INK = "#225990", "#C05120", "#087F76", "#193149"


def save(fig, name):
    fig.savefig(OUT / (name + ".png"), dpi=320, bbox_inches="tight")
    if name != "fields":
        fig.savefig(OUT / (name + ".svg"), metadata={"Date": None}, bbox_inches="tight")
        path = OUT / (name + ".svg")
        lines = path.read_text().splitlines()
        path.write_text("".join(line.rstrip() + "\n" for line in lines))
    plt.close(fig)


def series(ax, x, y, label, color, marker="o"):
    ax.plot(x, y, label=label, color=color, marker=marker, ms=4, lw=1.6)


def main():
    OUT.mkdir(parents=True, exist_ok=False)
    data = json.loads((ROOT / "docs/engineering/e04f_results.json").read_text())
    mpl.rcParams.update(
        {
            "font.size": 10,
            "axes.spines.top": False,
            "axes.spines.right": False,
            "axes.labelcolor": INK,
            "text.color": INK,
            "axes.titleweight": "bold",
            "axes.titlelocation": "left",
            "axes.grid": True,
            "axes.axisbelow": True,
            "grid.color": "#E3E9EE",
            "svg.fonttype": "none",
            "svg.hashsalt": "E04f",
            "legend.frameon": False,
        }
    )
    fig, axes = plt.subplots(1, 3, figsize=(11, 3.8), layout="constrained", sharey=True)
    for ax, (key, label) in zip(
        axes,
        zip(
            ("native_first", "native_reverse", "numpy_first"),
            ("Native · first", "Native · reversed", "NumPy"),
        ),
        strict=True,
    ):
        ax.set_title(label)
        for i, k in enumerate(
            ("02_integration", "03_integration", "integration", "wall")
        ):
            values = data["direct"][key]["paired"][k]
            ax.scatter(np.arange(3) * 0.10 + i - 0.10, values["samples"], c=BLUE, s=24)
            ax.hlines(values["median"], i - 0.24, i + 0.24, color=ORANGE, lw=2)
        ax.axhline(1, color=INK, lw=0.9, ls="--")
        ax.set_xticks(range(4), ["Feb¹", "Mar", "Both", "Wall"])
        ax.set_ylim(bottom=0.9)
    axes[0].set_ylabel("E03d / E04e time (×)")
    fig.supxlabel(
        "First three: integration only   ·   ¹ includes refinement   ·   bars: paired medians",
        fontsize=10,
    )
    save(fig, "direct")

    p = data["summary"]["parts"]
    vals = [
        p[k]
        for k in (
            "implicit_except_record",
            "advection_except_probe",
            "advection_probe",
            "solver_record",
            "stage_monitor",
            "cell_diagnostics",
            "output",
            "coupling_other",
            "audit",
            "endpoint",
        )
    ]
    vals.append(sum(p.values()) - sum(vals))
    labels = [
        "Thermal step",
        "Advection step",
        "Advection accounting",
        "Solver record",
        "Stage monitoring",
        "Cell bookkeeping",
        "Output",
        "Other coupling",
        "Physical audit",
        "Endpoint reads",
        "Journal + other",
    ]
    fig, ax = plt.subplots(figsize=(8, 4.8), layout="constrained")
    ax.barh(
        labels,
        vals,
        color=[
            BLUE,
            BLUE,
            TEAL,
            TEAL,
            TEAL,
            TEAL,
            ORANGE,
            BLUE,
            ORANGE,
            ORANGE,
            ORANGE,
        ],
    )
    ax.invert_yaxis()
    ax.set(
        title="Eleven ordinary months  ·  matched control and full dynamics",
        xlabel="Exclusive time (s)",
        xlim=(0, max(vals) * 1.25),
    )
    for i, v in enumerate(vals):
        ax.text(
            v + 0.5,
            i,
            f"{v:.1f} s   {100 * v / sum(vals):.1f}%",
            va="center",
            fontsize=9,
        )
    save(fig, "breakdown")

    m = data["months"]
    x = np.arange(12)
    labels = "Feb Mar Apr May Jun Jul Aug Sep Oct Nov Dec Jan".split()

    def months(ax):
        ax.set_xticks(x, labels, rotation=35)

    def get(k):
        return np.array([v[k] for v in m])

    fig, axes = plt.subplots(2, 2, figsize=(11, 6), layout="constrained")
    for ax in axes.flat:
        months(ax)
    a, b, c, d = axes.flat
    for ax, scale in [(a, 1), (b, get("days"))]:
        series(ax, x, get("wall") / scale, "Transaction loop", BLUE)
        series(ax, x, get("integration") / scale, "Integration", ORANGE, "s")
        ax.set_ylim(bottom=0)
    a.set_title("Monthly cost (s)")
    a.legend()
    b.set_title("Seconds per simulated day")
    series(c, x, get("iterations") / get("days"), "CG iterations", BLUE)
    series(c, x, get("substeps") / get("days"), "CFL subdivisions", ORANGE, "x")
    c.set_title("Primary work per day · all trajectories")
    c.legend()
    series(d, x, get("rss") / 1e9, "Resident", TEAL)
    series(d, x, get("peak") / 1e9, "High water", ORANGE, "x")
    d.set_title("Process memory (GB)")
    d.legend()
    d.set_ylim(bottom=0)
    save(fig, "sustained")

    fig, axes = plt.subplots(
        3, 2, figsize=(11, 8), layout="constrained", sharex=True, sharey="row"
    )
    for col, h in enumerate(["north", "south"]):
        a, b, c = axes[:, col]
        a.set_title(h.capitalize() + " · volume mean (K)")
        for phase, name, color in [
            ("L_control", "Control", ORANGE),
            ("L0", "Full", BLUE),
        ]:
            rows = [
                data["annual"]["rows"][phase + "/" + h + "/" + v["month"]] for v in m
            ]
            series(a, x, [r["volume_mean_K"] for r in rows], name, color)
        a.axhline(0, color=INK, lw=0.7)
        series(
            b,
            x,
            [
                sum(
                    r["budget_J"][k]
                    for k in (
                        "atmospheric_forcing_J",
                        "ekman_mean_gradient_J",
                        "air_sea_damping_J",
                    )
                )
                / 1e21
                for r in rows
            ],
            "Surface + Ekman",
            BLUE,
        )
        series(
            b,
            x,
            [
                sum(
                    r["budget_J"][k]
                    for k in (
                        "horizontal_advective_flux_J",
                        "advection_divergence_correction_J",
                        "obduction_damping_J",
                    )
                )
                / 1e21
                for r in rows
            ],
            "Transport + sink",
            TEAL,
            "s",
        )
        b.set_title("Full · monthly energy (10²¹ J)")
        series(
            c,
            x,
            [r["budget_J"]["heat_budget_residual_J"] / 1e6 for r in rows],
            "Budget residual",
            BLUE,
        )
        series(
            c,
            x,
            [r["numerical_J"] / 1e6 for r in rows],
            "Cell residual integral",
            ORANGE,
            "x",
        )
        c.set_title("Full · signed residual (MJ)")
        months(c)
        for ax in (a, b, c):
            ax.legend(fontsize=8, loc="best")
    save(fig, "science")

    source = EVIDENCE / "fields.npz"
    if (
        hashlib.sha256(source.read_bytes()).hexdigest()
        != data["figures"]["fields_sha256"]
    ):
        raise ValueError("Wrong retained reference fields")
    with np.load(source) as fields:
        fig, axes = plt.subplots(4, 2, figsize=(12, 7.7), layout="constrained")
        limit = max(np.nanmax(abs(fields[k])) for k in fields if "/" in k)
        for i, (h, phase) in enumerate(
            (h, p) for h in ("north", "south") for p in ("L0", "L_control")
        ):
            lat = fields[h + "_lat"]
            lon = (fields[h + "_lon"] + 180) % 360 - 180
            order = np.argsort(lon)
            for ax, date in zip(axes[i], ["2008-05", "2008-11"], strict=True):
                ax.grid(False)
                ax.set_facecolor("#DDE1E5")
                image = ax.pcolormesh(
                    lon[order],
                    lat,
                    fields[phase + "/" + h + "/" + date][:, order],
                    shading="nearest",
                    vmin=-limit,
                    vmax=limit,
                    cmap="RdBu_r",
                    rasterized=True,
                )
                ax.set(
                    xlim=(-180, 180),
                    ylim=(min(lat), max(lat)),
                    xticks=np.arange(-180, 181, 60),
                )
                ax.set_ylabel(
                    h.title() + " · " + ("full" if phase == "L0" else "control")
                )
                if i == 0:
                    ax.set_title("End of " + date)
                if i == 3:
                    ax.set_xlabel("Longitude (°E)")
        fig.colorbar(
            image, ax=axes, shrink=0.8, label="Potential-temperature anomaly (K)"
        )
        save(fig, "fields")

    fig, axes = plt.subplots(1, 2, figsize=(10, 4), layout="constrained")
    years = list(data["projections"])
    x = np.arange(len(years))
    for ax, k, unit in zip(
        axes, ["execution_h", "base_GB"], ["Elapsed hours", "Storage (GB)"], strict=True
    ):
        values = list(data["projections"].values())
        for scenario, label, color, marker in [
            ("annual", "Annual check", ORANGE, "s"),
            ("decadal", "Decadal check", TEAL, "^"),
            (None, "Ordinary", BLUE, "o"),
        ]:
            series(
                ax,
                x,
                [
                    v[scenario]["h" if k == "execution_h" else "GB"]
                    if scenario
                    else v[k]
                    for v in values
                ],
                label,
                color,
                marker,
            )
        ax.set_yscale("log")
        ax.set_xticks(x, years[:-1] + ["4 × 250"])
        ax.set(
            title=unit + " · conditional",
            xlabel="Paired years (last: separate members)",
        )
        ax.legend(fontsize=8)
    save(fig, "feasibility")


if __name__ == "__main__":
    main()
