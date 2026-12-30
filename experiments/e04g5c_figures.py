"""Figures from verified full-service histories; all errors in millikelvin."""

import matplotlib.pyplot as plt
import numpy as np
from e04g5c import OLD, D, read

COLORS = {
    "H": "#076785",
    "D": "#bf4e27",
    "BAB": "#863e76",
    "Q4": "#138063",
    "Q6": "#725baf",
    "R": "#727b86",
}
KEYS = {"H": "12500", "D": "24500", "BAB": "BAB", "Q4": "Q4", "Q6": "Q6", "R": "12250"}
LABEL = {
    "H": "12 h",
    "D": "Daily ABA",
    "BAB": "BAB",
    "Q4": "Q4",
    "Q6": "Q6",
    "R": "12 h / .25",
}


def finish(f, key):
    for ax in f.axes:
        ax.spines[["top", "right"]].set_visible(False)
        ax.grid(axis="y", alpha=0.17)
        ax.set_axisbelow(True)
    f.savefig(D / f"e04g5c_{key}.png", dpi=165, bbox_inches="tight")
    plt.close(f)


def mechanism(v):
    f, (a, b) = plt.subplots(1, 2, figsize=(11, 4.2), layout="constrained")
    for name in ("D", "BAB", "Q4", "Q6"):
        k = KEYS[name]
        series = read((OLD / "pairs" if name == "D" else D) / f"n06125-n{k}.json")[
            "gate"
        ]["series"]
        y = [r[3] * 1000 for r in series if r[0] == "north/Gulf Stream"]
        a.plot(range(1, 63), y, label=LABEL[name], color=COLORS[name])
    a.axhline(10, color="black", ls=":")
    a.axvline(31, color="gray", ls="--", lw=0.8)
    a.set(
        title="Gulf Stream · developed winter",
        xlabel="Days since 1 December 2008",
        ylabel="Area p99 vs 6 h / .125 (mK)",
    )
    a.legend(ncol=2, frameon=False, loc="upper center", fontsize=9)
    a.set_ylim(0, 29)
    r = v["diagnosis"]["days"]["31"]
    labels = ["Full", "No obduction", "No forcing", "No diffusion", "No surface loss"]
    values = [
        1000 * r[k]["cell"]
        for k in (
            "placement_and_CN",
            "without_obduction",
            "without_source",
            "without_diffusion",
            "without_surface",
        )
    ]
    b.barh(labels, values, color=[COLORS["D"]] + [COLORS["H"]] * 4)
    b.invert_yaxis()
    b.set(
        title="31 January reset · diagnostic omissions",
        xlabel="Daily minus half-day at 35.625°N, 74.375°W (mK)",
    )
    for i, x in enumerate(values):
        b.text(x - 0.15, i, f"{x:.2f}", ha="right", va="center")
    b.set_xlim(-12, 0)
    finish(f, "mechanism")


def schedules(v):
    f, (a, b) = plt.subplots(1, 2, figsize=(11, 4.3), layout="constrained")
    names = ["D", "BAB", "Q4", "Q6", "H"]
    for i, (name, spans) in enumerate(
        zip(
            names,
            [[12, 12], [0, 24, 0], [4, 16, 4], [6, 12, 6], [6, 6, 6, 6]],
            strict=True,
        )
    ):
        for j, w in enumerate(spans):
            if w:
                a.barh(
                    i,
                    w,
                    left=sum(spans[:j]),
                    height=0.34,
                    color=COLORS[name],
                    edgecolor="white",
                )
        points = (
            [12] if name == "D" else [6, 18] if name == "H" else np.cumsum(spans)[:-1]
        )
        a.scatter(
            points,
            [i] * len(points),
            s=80 if name == "D" else 42,
            color="#222b37",
            zorder=4,
        )
    a.set(
        yticks=range(5),
        yticklabels=[LABEL[n] for n in names],
        xticks=range(0, 25, 4),
        xlim=(-0.6, 24.6),
        xlabel="Transport clock (h) · dots mark thermal solves",
        title="Placement within one day",
    )
    a.invert_yaxis()
    for i, n in enumerate(names):
        row = v["performance"]["a" + n]
        b.barh(i, row["rk"] / 120, color=COLORS[n], height=0.42)
        b.text(
            row["rk"] / 120 - 0.18,
            i,
            " + ".join(
                str(sum(row["steps"][h]) * (2 if n == "H" else 1))
                for h in ("north", "south")
            ),
            color="white",
            ha="right",
            va="center",
        )
    b.set(
        title="RK2 per hemisphere per day",
        xlabel="Mean of north and south (labels: north + south)",
        yticks=range(5),
        yticklabels=[LABEL[n] for n in names],
        xlim=(0, 13),
    )
    b.invert_yaxis()
    finish(f, "schedules")


def screen(v):
    f, (a, b) = plt.subplots(1, 2, figsize=(11, 4.5), layout="constrained")
    for i, name in enumerate(("D", "BAB", "Q4", "Q6", "H")):
        z = [
            v["pairs"][p + KEYS[name]]["worst"]["p99_K"] * 1000
            for p in ("a06125-a", "sF-s", "n06125-n")
        ]
        a.bar(
            np.arange(3) + (i - 2) * 0.16,
            z,
            0.15,
            label=LABEL[name],
            color=COLORS[name],
        )
    a.axhline(10, color="black", ls=":")
    a.set(
        xticks=range(3),
        xticklabels=["Feb–Mar", "Aug–Sep", "Dec–Jan"],
        ylabel="Worst individual regional p99 (mK)",
        title="Independent windows and winter regression",
    )
    a.legend(frameon=False, fontsize=9)
    for name in KEYS:
        r = v["rows"]["a" + name]
        x = r["wall"]["runtime"]
        y = r["regional"] * 1000
        b.scatter(x, y, color=COLORS[name], marker="x" if r["failures"] else "o", s=56)
        b.annotate(
            LABEL[name],
            (x, y),
            xytext=(0, 8),
            ha="center",
            textcoords="offset points",
            color=COLORS[name],
        )
    b.set(
        xlabel="Feb–Mar wall time (s) · median of two",
        ylabel="Worst p99 across windows (mK)",
        title="Speed versus error · crosses fail",
        ylim=(0, 27),
    )
    b.margins(x=0.14)
    b.axhline(10, color="black", ls=":")
    finish(f, "screen")


def annual(v):
    f, axes = plt.subplots(2, 2, figsize=(11, 6.7), layout="constrained")
    for i, name in enumerate(("H", "D", "Q4", "Q6")):
        key = "y" + name
        r = v["performance"][key]
        ax = axes[0, 0]
        ax.barh(i, r["wall"], color=COLORS[name], alpha=0.27)
        ax.barh(i, r["integration"], color=COLORS[name])
        ax.text(r["wall"] + 1, i, f"{r['wall']:.1f}", va="center", fontsize=9)
        axes[0, 1].bar(i, v["modes"][key]["south"]["three"] * 1e6, color=COLORS[name])
        if name not in ("D", "Q4"):
            continue
        rows = v["pairs"]["yH-" + key]["monthly"]
        months = sorted({k.split("/")[1] for k in rows})
        for ax, ys in [
            (axes[1, 0], [rows["north/" + m + "/B0"][0] * 1e3 for m in months]),
            (
                axes[1, 1],
                [
                    sum(rows[h + "/" + m + "/B0"][-1] for h in ("north", "south"))
                    / 1e15
                    for m in months
                ],
            ),
        ]:
            ax.plot(range(12), ys, ".-", color=COLORS[name], label=LABEL[name])
            ax.set(
                xticks=range(12),
                xticklabels=list("FMAMJJASONDJ"),
                xlabel="Month end · Feb 2008 – Jan 2009",
            )
            ax.legend(frameon=False)
    names = ["12 h", "Daily ABA", "Q4", "Q6"]
    axes[0, 0].set(
        yticks=range(4),
        yticklabels=names,
        xlabel="Seconds",
        title="Integration (solid) and total wall time",
    )
    axes[0, 0].margins(x=0.15)
    axes[0, 1].set(
        xticks=range(4),
        xticklabels=names,
        title="South · peak of three fastest projections",
        ylabel="Forced B0 amplitude (µK)",
    )
    axes[1, 0].set(title="North · B0 vs 12 h / .50", ylabel="Volume RMS (mK)")
    axes[1, 1].set(
        title="Both domains · B0 vs 12 h / .50",
        ylabel="Signed heat difference (10¹⁵ J)",
    )
    finish(f, "annual")


if __name__ == "__main__":
    data = read(D / "results.json")
    for draw in (mechanism, schedules, screen, annual):
        draw(data)
