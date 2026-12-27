"""Render compact A02c figures from sealed paired diagnostics only."""

import argparse

import matplotlib as mpl
import matplotlib.pyplot as plt
import numpy as np
from matplotlib.colors import LogNorm

from ssta_model.analysis import connectivity_response as cr

p = cr.p
BLUE = "#14678d"
RED = "#b6492d"
DARK = "#163653"
GREEN = "#00856e"
N = np.arange(1, 61)


def canvas(title, nrows=1, ncols=2, height=4):
    fig, ax = plt.subplots(
        nrows, ncols, figsize=(11, height), layout="constrained", squeeze=False
    )
    fig.suptitle(title, fontsize=15, fontweight="bold", color=DARK)
    return fig, ax.ravel()


def timeaxis(ax):
    ax.set_xticks(
        [1, 13, 25, 37, 49, 60],
        ["Feb 08", "Feb 09", "Feb 10", "Feb 11", "Feb 12", "Jan 13"],
    )
    ax.set_xlim(0.5, 60.5)
    ax.grid(axis="y", alpha=0.22)


def render(out):
    data = p.read(out / "spatial.json")
    rows = [p.read(cr.PAIR / (m + ".json")) for m in p.MONTHS]
    plots = out / "figures"
    plots.mkdir()

    def finish(fig, name):
        fig.savefig(plots / (name + ".png"), dpi=115)
        plt.close(fig)

    mpl.rcParams.update(
        {
            "axes.spines.right": False,
            "axes.spines.top": False,
            "axes.titlelocation": "left",
            "axes.titleweight": "bold",
            "font.size": 9,
            "axes.labelcolor": DARK,
            "axes.titlecolor": DARK,
        }
    )
    fig, (a, b) = canvas(
        "01   |   Exact legacy replay and independently evolving northern states"
    )
    for ax in [a, b]:
        timeaxis(ax)
    a.set_title("Fresh legacy minus retained B0")
    a.plot(
        N, [r["reproduction"]["endpoint"]["maximum"] for r in rows], ".-", color=GREEN
    )
    a.set_yticks([0])
    a.set_ylabel("Maximum absolute error (K)")
    a.text(
        0.03,
        0.7,
        "Every saved state and applied tendency matched",
        transform=a.transAxes,
    )
    b.set_title("Corrected minus fresh legacy")
    for k, j, label, c in [
        ("all", "peak", "Peak active", RED),
        ("union", "area_rms", "Six-cell RMS", DARK),
        ("core", "area_rms", "Core RMS", BLUE),
        ("core", "volume_rms", "Core volume RMS", GREEN),
    ]:
        b.semilogy(
            N, [z[j] for z in data[k]["monthly"]], label=label, color=c, linewidth=1.3
        )
    b.set_ylabel("Endpoint |ΔT| (K); RMS by area unless noted")
    b.legend(
        ncol=2,
        fontsize=8,
        frameon=False,
        loc="lower center",
        bbox_to_anchor=(0.5, -0.27),
    )
    finish(fig, "replay")
    fig, axes = canvas(
        "02   |   Three exposed pathways • endpoint response and common-state trace",
        3,
        2,
        7,
    )
    for i, row in enumerate(data["pathways"]):
        a, b = axes[2 * i : 2 * i + 2]
        for ax in [a, b]:
            timeaxis(ax)
            ax.axhline(0, color="grey", lw=0.6)
        a.set_title(f"{row['lat']}°N  {row['lon']}°E   ·   face {row['face']}")
        for k, c in [("donor", BLUE), ("receiver", RED)]:
            a.plot(N, np.array(row[k + "_series"]) * 1e3, label=k, color=c)
        a.set_ylabel("ΔT (mK)")
        if not i:
            a.legend(frameon=False, ncol=2, fontsize=8)
        b.set_title("Trace change on legacy state")
        b.bar(N, [r["common"]["direct_trace_K"][i] * 1000 for r in rows], color=GREEN)
        b.set_ylabel("Δq (mK)")
    finish(fig, "paths")
    fig, axes = canvas(
        "03   |   Where the response reached • maximum across 60 monthly endpoints",
        2,
        2,
        6.6,
    )
    with np.load(out / "propagation.npz") as f, np.load(p.A / "north.npz") as m:
        lat = m["latitude"][m["all"]]
        lon = (m["longitude"][m["all"]] + 180) % 360 - 180
        z = f["peak_K"]
        for ax, bounds, title in [
            (axes[0], (-180, 180, 20, 91), "Northern active grid"),
            (axes[1], (-4, 15, 48, 60), "Netherlands sector"),
            (axes[2], (5, 105, 73, 90), "High Arctic"),
        ]:
            lo, hi, bottom, top = bounds
            keep = (lon >= lo) & (lon <= hi) & (lat >= bottom) & (lat <= top)
            ax.scatter(lon[keep], lat[keep], s=3, c="#dbe4eb", marker="s", linewidths=0)
            use = keep & (z > 1e-8)
            im = ax.scatter(
                lon[use],
                lat[use],
                c=z[use],
                norm=LogNorm(1e-8, 1e-1),
                cmap="inferno",
                s=6 if hi - lo > 100 else 14,
                marker="s",
                linewidths=0,
            )
            for row in data["pathways"]:
                ax.scatter(row["lon"], row["lat"], marker="+", s=68, c="#26bdda")
            ax.set(
                xlim=(lo, hi),
                ylim=(bottom, top),
                xlabel="Longitude (°E)",
                ylabel="Latitude (°N)",
                title=title,
            )
        fig.colorbar(
            im,
            ax=list(axes[:3]),
            orientation="horizontal",
            shrink=0.75,
            label="Peak |ΔT| (K) • pale = ≤10⁻⁸ K; cyan + = donor",
        )
    ax = axes[3]
    for k, c in [("1e-08", BLUE), ("1e-06", GREEN), ("0.0001", RED)]:
        ax.plot(
            N,
            [z[k]["wet_km"] for z in data["monthly_extent"]],
            label=f">{float(k):g} K",
            color=c,
        )
    timeaxis(ax)
    ax.set_title("Farthest wet-graph response")
    ax.set_ylabel("Shortest wet route (km)")
    ax.legend(frameon=False, fontsize=8)
    finish(fig, "extent")
    fig, axes = canvas(
        "04   |   Observational support • variance and paired temperature differences",
        1,
        3,
        4.2,
    )
    o = p.read(out / "O02.json")
    q = p.read(out / "Q3.json")
    records = [o["Global"], o["H_ge150"], *q.values()]
    labels = ["O02", "Deep", "Q120", "Q90"]
    for ax, scale in zip(axes[:2], ["local", "regional"], strict=True):
        ax.set_title(
            "Mean local variance" if scale == "local" else "Regional-mean variance"
        )
        for j, (name, c) in enumerate(
            [("legacy", BLUE), ("corrected", GREEN), ("Argo", RED)]
        ):
            ax.bar(
                np.arange(4) + 0.24 * (j - 1),
                [r[name][scale]["variance"] for r in records],
                width=0.23,
                color=c,
                label=name,
            )
        ax.set_xticks(range(4), labels)
        ax.set_ylabel("K²")
    axes[0].legend(frameon=False, fontsize=8)
    ax = axes[2]
    ax.set_title("RMS correction on support")
    ax.bar(range(4), [r["delta"]["area_rms"] for r in records], color=BLUE)
    ax.set_yscale("log")
    ax.axhline(1e-8, ls="--", color=RED, label="10⁻⁸ K screen")
    ax.legend(frameon=False)
    ax.set_xticks(range(4), labels)
    ax.set_ylabel("ΔT RMS (K), including roundoff")
    fig.supxlabel(
        "O02: completed endpoints.  Q3: saved trapezoids with separate calendar fits.  Equal bars can conceal tiny differences.",
        fontsize=9,
    )
    finish(fig, "support")
    fig, axes = canvas(
        "05   |   Heat closure and instantaneous reconstruction work", 1, 3, 4.2
    )
    for ax in axes:
        timeaxis(ax)
    for key, c in [("legacy", BLUE), ("corrected", RED)]:
        axes[0].semilogy(
            N,
            [r[key]["budget"]["whole_step_relative_budget"] for r in rows],
            color=c,
            label=key,
        )
    axes[0].axhline(1e-8, ls="--", color=DARK, label="limit")
    axes[0].legend(frameon=False)
    axes[0].set(title="Monthly heat residual", ylabel="Relative magnitude")
    axes[1].plot(
        N,
        np.array(p.read(out / "budgets.json")["delta_half_square"]) / 1e9,
        color=GREEN,
    )
    axes[1].set(title="Endpoint Δ(ΣVT²/2)", ylabel="10⁹ K² m³")
    for i, row in enumerate(data["pathways"]):
        axes[2].plot(
            N, [r["common"]["direct_work"][i] for r in rows], label=str(row["face"])
        )
    axes[2].legend(frameon=False, title="Face")
    axes[2].set(title="Direct work at common T", ylabel="K² m³/s")
    fig.supxlabel(
        "Endpoint differences include all processes. Instantaneous rates are not integrated dissipation.",
        fontsize=9,
    )
    finish(fig, "budget")


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("name")
    arg = parser.parse_args().name
    if not arg.isidentifier():
        raise ValueError("Simple diagnostic name required")
    render(p.OUT / arg)
