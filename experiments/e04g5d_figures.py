"""Plot measured paired services and observed differences, not forecast speedups."""

import matplotlib.pyplot as plt
import numpy as np
from e04g5d import D, read
from e04g5d_compare import ARMS, grid
from matplotlib.colors import LogNorm

colors = ["#34445c", "#72869e", "#3572aa", "#008273", "#8260aa", "#d15a29"]


def finish(fig, name):
    fig.savefig(D / f"e04g5d_{name}.png", dpi=155, bbox_inches="tight")
    plt.close(fig)


def main():
    plt.rcParams.update(
        {
            "axes.spines.top": False,
            "axes.spines.right": False,
            "font.size": 9,
            "axes.titleweight": "bold",
            "axes.titlelocation": "left",
            "axes.grid": True,
            "grid.alpha": 0.18,
            "axes.axisbelow": True,
        }
    )
    r = read(D / "results.json")
    rows = r["rows"]
    p = r["performance"]
    m = read(D / "monthly.json")
    z = np.load(D / "plots.npz")
    labels = ["E04f", *ARMS]
    fig, (a, b) = plt.subplots(1, 2, figsize=(10, 3.8), layout="constrained")
    for j, k in enumerate(rows):
        v = rows[k]
        a.barh(j, v["wall"]["runtime"], color=colors[j], alpha=0.3)
        a.barh(j, v["integration"]["runtime"], color=colors[j])
        for t in ["yH", "zH"] if k == "H" else ["a" + k, "b" + k]:
            a.plot(p[t]["wall"], j, "|", ms=15, color="#242933")
        if k != "H":
            b.scatter(
                v["decade"] / 60,
                1e3 * v["p99"],
                s=85,
                c=colors[j],
                marker="x" if v["status"] == "failed" else "o",
            )
            b.annotate(
                k,
                (v["decade"] / 60, 1e3 * v["p99"]),
                xytext=(-16, -14) if k == "Q6" else (3, 7),
                textcoords="offset points",
            )
    a.set(
        yticks=range(6),
        yticklabels=labels,
        title="Annual integration and total wall time",
        xlabel="Seconds • darker = integration; ticks = wall runs",
    )
    a.invert_yaxis()
    b.axhline(10, ls="--", color="#444")
    b.set(
        xlabel="Measured minutes for ten years",
        ylabel="Worst local p99 (mK)",
        title="Throughput versus fine-window error",
    )
    b.margins(x=0.18, y=0.25)
    finish(fig, "cost")
    fig, axes = plt.subplots(2, 2, figsize=(10, 5.3), layout="constrained")
    for j, k in [(3, "D50"), (5, "D24")]:
        x = m["R-" + k + "/B0"]
        for i, h in enumerate(("north", "south")):
            sub = [row for _, _, row in x if row["hemisphere"] == h]
            for a, values in zip(
                axes.flat,
                (
                    [v["area"]["rms_K"] * 1e3 for v in sub],
                    [v["max_K"] * 1e3 for v in sub],
                    [v["heat_J"] / 1e18 for v in sub],
                    [v["area"]["bias_K"] * 1e6 for v in sub],
                ),
                strict=True,
            ):
                a.plot(
                    np.arange(1, 121) / 12,
                    values,
                    color=colors[j],
                    lw=1,
                    ls="--" if i else "-",
                    label=k + " " + h,
                )
    for a, title in zip(
        axes.flat,
        [
            "Area RMS (mK)",
            "Largest cell difference (mK)",
            "Signed heat difference (EJ)",
            "Area bias (µK)",
        ],
        strict=True,
    ):
        a.set(title=title, xlabel="Years since February 2008", xlim=(0, 10))
        a.axvline(5, color="#888", lw=0.8)
    for a in axes[0]:
        a.set_yscale("log")
    axes[1, 0].set_yscale("symlog", linthresh=0.001)
    axes[1, 1].set_yscale("symlog", linthresh=0.02)
    axes[0, 0].legend(ncol=2, fontsize=7)
    finish(fig, "growth")
    fig, axes = plt.subplots(2, 2, figsize=(11, 4.8), layout="constrained")
    for i, h in enumerate(("north", "south")):
        g, _ = grid(h)
        for j, k in enumerate(("D50", "D24")):
            a = axes[i, j]
            a.grid(False)
            field = z[h + "R-" + k + "/B0"] * 1e3
            im = a.pcolormesh(
                (g["longitude"] - 180),
                g["latitude"],
                np.roll(field, field.shape[1] // 2, axis=1),
                norm=LogNorm(0.001, 100),
                cmap="inferno",
                shading="nearest",
            )
            a.set(
                title=k + " − R  /  " + h,
                ylabel="Latitude (°N)",
                xlabel="Longitude (°E)",
                facecolor="#dce2e6",
            )
    fig.colorbar(
        im, ax=axes, label="Maximum absolute monthly B0 difference (mK)", extend="both"
    )
    finish(fig, "space")
    fig, axes = plt.subplots(2, 2, figsize=(10, 5), layout="constrained")
    for j, region in enumerate(("north/Gulf Stream", "south/Agulhas")):
        series = z[region + "/R-D50/contrast"]
        axes[0, j].plot(series[0], color=colors[0], lw=1.6, label="R")
        axes[0, j].plot(series[1], color=colors[3], ls="--", lw=1, label="D50")
        axes[0, j].set(
            title=region.split("/")[1] + " • B0 minus own control",
            ylabel="Area mean (K)",
            xlabel="Month index from February 2008",
        )
        axes[0, j].legend(ncol=2)
        for i, k in [(3, "D50"), (5, "D24")]:
            item = r["statistics"][region + "/R-" + k + "/contrast"]
            delta = np.subtract(item["candidate"]["lag"], item["reference"]["lag"])
            axes[1, j].plot(
                np.arange(1, 13), delta * 1000, ".-", color=colors[i], label=k
            )
        axes[1, j].set(
            title="Change in deseasonalised correlation",
            xlabel="Lag (months)",
            ylabel="Δ correlation × 1000",
        )
        axes[1, j].legend(ncol=2)
    finish(fig, "statistics")


if __name__ == "__main__":
    main()
