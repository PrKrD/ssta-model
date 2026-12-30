"""Plot measured paired workloads, numerical cost and the held-out stress event."""

import matplotlib.pyplot as plt
import numpy as np
from e04g6b import D, read
from e04g6b_compare import DAY, REF, grid, state
from matplotlib.colors import SymLogNorm

NAVY = "#19364a"
TEAL = "#007f78"
COPPER = "#b54523"


def finish(fig, name):
    fig.savefig(D / f"e04g6b_{name}.png", dpi=165, bbox_inches="tight")
    plt.close(fig)


def main():
    data = read(D / "measurements.json")
    rows = data["rows"]
    names = sorted(rows, key=lambda k: rows[k]["runtime"])
    colors = [TEAL if k.endswith("12") else COPPER for k in names]
    plt.rcParams.update(
        {
            "axes.spines.right": False,
            "axes.spines.top": False,
            "axes.titlelocation": "left",
            "axes.titleweight": "bold",
            "text.color": NAVY,
            "font.size": 9,
            "axes.axisbelow": True,
        }
    )
    fig, (ax, b, c) = plt.subplots(
        1, 3, figsize=(12, 7), width_ratios=[2, 1, 1], layout="constrained", sharey=True
    )
    y = np.arange(len(names))

    def take(k):
        return np.array([rows[n][k] for n in names])

    start = 0
    for v, title, color in [
        (take("linear"), "Linear", NAVY),
        (take("implicit") - take("linear"), "Other thermal", TEAL),
        (take("advection"), "Transport", "#e5a84c"),
        (take("runtime") - take("implicit") - take("advection"), "Other", "#acbec9"),
    ]:
        ax.barh(y, v, left=start, color=color, label=title)
        start = start + v
    ax.errorbar(
        take("runtime"), y, xerr=take("mad"), fmt="none", ecolor="black", capsize=2
    )
    ax.set_yticks(y, names)
    ax.invert_yaxis()
    ax.legend(loc="upper left", bbox_to_anchor=(0, -0.06), ncol=2, frameon=False)
    ax.set_title("Paired annual integration · s")
    b.barh(y, take("vs_history"), color=colors)
    b.set_title("vs E04f · ×")
    c.barh(y, take("latency"), color=colors)
    c.set_title("South B0 · ms / interval")
    for a in ax, b, c:
        a.grid(axis="x", alpha=0.2)
    fig.suptitle(
        "Median of two blocks  |  ranges shown  |  teal 12 h, rust 24 h  |  prepared donor latency",
        fontsize=13,
    )
    finish(fig, "cost")

    fig, axes = plt.subplots(2, 2, figsize=(12, 8), layout="constrained")
    for ax, key, label in zip(
        axes.flat,
        ["area", "maximum", "gulf", "residual"],
        [
            "B0 relative area RMS · %",
            "B0 maximum · K",
            "Gulf Stream worst monthly p99 · K",
            "Peak physical residual · W m⁻²",
        ],
        strict=True,
    ):
        front = sorted(
            [
                k
                for k in names
                if data["views"][key][k] == "frontier" and rows[k][key] > 0
            ],
            key=lambda k: rows[k][key],
        )
        ax.plot(
            [rows[k][key] for k in front],
            [rows[k]["speedup"] for k in front],
            color=NAVY,
            alpha=0.55,
            lw=1,
        )
        for i, k in enumerate(names):
            v = rows[k]
            if not v[key]:
                continue
            ax.scatter(
                v[key],
                v["speedup"],
                color=colors[i],
                marker="o" if k.endswith("12") else "^",
                s=27,
            )
            # Separate close pairs without moving measured points.
            side = -1 if i % 2 else 1
            ax.annotate(
                str(i + 1),
                (v[key], v["speedup"]),
                xytext=(side * 4, 2 if side == 1 else -6),
                ha="right" if side < 0 else "left",
                textcoords="offset points",
                fontsize=8,
            )
        ax.axhline(1, lw=0.8, ls="--", color=NAVY)
        ax.set_xscale("log")
        ax.set_xlabel(label)
        ax.set_ylabel("Speed vs LU64-12 · ×")
        ax.grid(alpha=0.22)
        ax.margins(0.09, 0.16)
    fig.suptitle(
        "Annual Pareto projections · exact zero omitted on log axes · numbers follow cost order",
        fontsize=13,
    )
    for j in range(2):
        fig.text(
            0.05,
            -0.025 - 0.03 * j,
            "     ".join(f"{i + 1} {k}" for i, k in enumerate(names) if i // 9 == j),
            fontsize=8,
        )
    finish(fig, "frontier")

    fig, axes = plt.subplots(2, 2, figsize=(12, 7), layout="constrained")
    for ax, clock in zip(axes[0], ["12", "24"], strict=True):
        for k, r in data["sustained"].items():
            if k.endswith(clock) and k != REF:
                vals = r["B0"]["months"]
                ax.semilogy(range(1, 61), np.array(vals) * 1e6, label=k, lw=1.5)
        ax.set_title(f"{clock} h  ·  paired B0 area RMS vs D50 (µK)")
        ax.set_xlabel("Completed month")
        ax.axvline(25, ls=":", color=NAVY)
        ax.legend(ncol=2, frameon=False, fontsize=8)
        ax.grid(alpha=0.2)
    ax = axes[1, 0]
    for k, item in data["interaction"]["sustained"].items():
        v = np.array(item["north/Gulf Stream"])
        if len(v) == 60:
            ax.semilogy(range(1, 61), v[:, 4] * 1e6, label=k)
    ax.set_title("Gulf Stream · signed interaction field RMS (µK)")
    ax.legend(ncol=2, fontsize=8, frameon=False)
    ax.set_xlabel("Completed month")
    ax.grid(alpha=0.2)
    ax = axes[1, 1]
    sel = sorted(
        data["gates"], key=lambda k: data["gates"][k]["north/Gulf Stream"]["p99_K"]
    )
    v = [data["gates"][k]["north/Gulf Stream"]["p99_K"] * 1000 for k in sel]
    ax.barh(sel, v, color=[TEAL if k.endswith("12") else COPPER for k in sel])
    ax.axvline(10, ls="--", color=NAVY)
    ax.set_title("1 Mar 2010 · Gulf Stream p99 vs 6 h (mK)")
    finish(fig, "growth")

    fig, (ax, b) = plt.subplots(1, 2, figsize=(12, 5), layout="constrained")
    compact = read(D / "results.json")
    vectors = compact["sustained_vectors"]
    for k, r in vectors.items():
        if k == REF:
            continue
        rate = 18000 / r["runtime"]
        color = TEAL if k.endswith("12") else COPPER
        ax.scatter(r["area"], rate, color=color)
        left = k in {"SX1-24", "P1-24", DAY, "P1-12"}
        ax.annotate(
            k,
            (r["area"], rate),
            xytext=(-5 if left else 5, -3 if left else 2),
            ha="right" if left else "left",
            textcoords="offset points",
            fontsize=8,
        )
    ax.axhline(
        18000 / vectors[REF]["runtime"], color=NAVY, ls="--", label="D50 · zero error"
    )
    ax.set(
        xscale="log",
        xlabel="Relative B0 area RMS (%)",
        ylabel="Paired years / wall hour",
        title="Five years · one measurement per arm",
    )
    ax.margins(0.18, 0.12)
    ax.legend(loc="upper left", frameon=False)
    methods = compact["interaction"]["sustained"]
    y = np.arange(len(methods))
    for offset, index, label, color in [
        (-0.25, 2, "12 h solver", TEAL),
        (0, 3, "24 h solver", COPPER),
        (0.25, 4, "24 h combined", NAVY),
    ]:
        b.barh(
            y + offset,
            [r["north/full_active"][index] * 1e6 for r in methods.values()],
            height=0.23,
            label=label,
            color=color,
        )
    b.axvline(
        next(iter(methods.values()))["north/full_active"][1] * 1e6,
        ls="--",
        color="black",
        label="Coupling alone",
    )
    b.set_yticks(y, list(methods))
    b.set(
        xscale="log",
        xlabel="Monthly field RMS (µK) · log scale",
        title="Northern B0 · same-clock vs combined error",
    )
    b.legend(loc="upper center", bbox_to_anchor=(0.5, -0.13), ncol=2, frameon=False)
    finish(fig, "sustained")

    fig, axes = plt.subplots(2, 2, figsize=(11, 6), layout="constrained")
    g, masks = grid("north")
    lon = g["longitude"] - 360
    lat = g["latitude"]
    for ax, k in zip(axes.flat, ["FC2-12", "SX1-12", DAY, "SX1-24"], strict=True):
        delta = state("l" + k, "north", 25) - state("base", "north", 25)
        mesh = ax.pcolormesh(
            lon,
            lat,
            delta * 1e3,
            norm=SymLogNorm(0.001, vmin=-100, vmax=100),
            cmap="RdBu_r",
            shading="nearest",
            rasterized=True,
        )
        ax.contour(
            lon,
            lat,
            masks["Gulf Stream"].astype(float),
            levels=[0.5],
            colors="black",
            linewidths=0.8,
        )
        ax.set(
            xlim=(-85, -49),
            ylim=(28, 49),
            xlabel="Longitude (°E)",
            ylabel="Latitude (°N)",
        )
        ax.set_facecolor("#d5d9de")
        ax.set_title(k + " − LU64-12")
    fig.colorbar(mesh, ax=axes, label="B0 difference (mK) · symmetric log")
    fig.suptitle(
        "1 March 2010  |  continuous histories  |  black outline: Gulf Stream mask",
        fontsize=13,
    )
    finish(fig, "space")


if __name__ == "__main__":
    main()
