"""Finite-record evidence plates; no confidence interpretation of year ranges."""

import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
from a11 import D, read


def data(name):
    return pd.read_csv(D / (name + ".csv"))


blue, orange, teal, ink = "#30649a", "#bd5422", "#08786e", "#152c42"
plt.rcParams.update(
    {
        "axes.spines.top": False,
        "axes.spines.right": False,
        "axes.edgecolor": "#9eadb9",
        "text.color": ink,
        "axes.titlelocation": "left",
        "axes.titleweight": "bold",
        "font.size": 10,
        "axes.titlesize": 12,
        "legend.frameon": False,
        "axes.prop_cycle": plt.cycler(color=[blue, orange, teal, ink]),
    }
)
out = D / "figures"


def plate(title, note):
    fig, axes = plt.subplots(2, 2, figsize=(12, 8))
    fig.subplots_adjust(
        left=0.12, right=0.97, top=0.85, bottom=0.10, hspace=0.53, wspace=0.36
    )
    fig.text(0.05, 0.94, title, size=20, weight="bold")
    fig.text(0.05, 0.895, note, size=11)
    for ax in axes.flat:
        ax.set_axisbelow(True)
        ax.grid(axis="y", color="#e2e8ee")
    return axes.flat


def save(name):
    for suffix, dpi in [(".pdf", 220), (".png", 220), ("_preview.png", 65)]:
        plt.savefig(out / (name + suffix), dpi=dpi, bbox_inches="tight")
    plt.close()


def history():
    a, b, c, d = plate(
        "01    What the historical records support",
        "Shared periods are not new observations. B0 and L0 are endpoints; Q uses a monthly proxy and mapped means.",
    )
    for i, (label, start, end) in enumerate(
        [
            ("B / D / Q", 2008.08, 2013.08),
            ("RG", 2004, 2019),
            ("L", 1979.08, 2019),
            ("O02 model", 1979.08, 1984.08),
            ("ERA fits", 1979, 2026.83),
        ]
    ):
        a.barh(label, end - start, left=start, color=[orange, teal, blue, blue, ink][i])
    a.axvspan(2008.08, 2013.08, color=orange, alpha=0.12)
    a.set_xlim(1978, 2028)
    a.set_title("A   Reuse of the 2008–13 window")
    t = data("calendar")
    for j, (fit, k) in enumerate([("supplied", "Original"), ("own", "Own calendar")]):
        vals = []
        for tag, key in [
            ("B_Global", "B0"),
            ("180_Global", "L0"),
            ("B_H_ge150", "B0"),
            ("Q120", "B_mean"),
        ]:
            x = t.query("domain==@tag and fit==@fit").set_index("field")
            vals.append(x.loc[key, "local"] / x.loc["Argo", "local"])
        b.bar(np.arange(4) + 0.32 * j, vals, 0.32, label=k)
    b.set_xticks(np.arange(4) + 0.16, ["B0", "L0", "B0 deep", "Q proxy"])
    b.legend(ncol=2)
    b.set_ylim(0, 0.35)
    b.set_title("B   Local variance / mapped Argo")
    t = t.query("domain=='Q120' and fit=='own'").set_index("field")
    for j, k in enumerate(["B_mean", "E_mean"]):
        keys = ["regional", "departure", "to4", "subannual"]
        c.bar(
            np.arange(4) + j * 0.34,
            t.loc[k, keys] / t.loc["Argo", keys],
            0.34,
            label=["B proxy", "ECCO"][j],
        )
    c.set_xticks(np.arange(4) + 0.17, ["Region", "Departure", "1° to 4°", "Fast"])
    c.legend()
    c.set_title("C   Q120 retention by scale")
    grades = read(D / "decision.json")["claims"]
    for i, x in enumerate(grades):
        d.scatter(i + 1, x, s=105, color=[teal, blue, orange, ink]["ABCD".index(x)])
    d.set_xticks(range(1, 15))
    d.set_yticks(list("ABCD"), ["Record", "Stable", "Conditional", "Insufficient"])
    d.set_ylim(3.5, -0.5)
    d.set_xlabel("Claim number in report")
    d.set_title("D   Scope of each conclusion")
    save("history")


def calibration():
    a, b, c, d = plate(
        "02    Estimating the seasonal cycle twice",
        "Synthetic Gaussian records except panel B. Coverage tests population variance, not a historical ocean interval.",
    )
    t = data("coverage").query("shared==0 and target=='variance' and width==1")
    for phi, x in t.query("fit=='refit'").groupby("phi"):
        a.plot(x.months, x.trace, "o-", label=f"φ = {phi}")
        a.scatter(x.months, x.centre, marker="x", s=60)
    a.set_xticks([60, 120, 180])
    a.set_ylim(0.5, 1)
    a.legend(ncol=3, fontsize=8)
    a.set_title("A   Expected variance • fit   × resample mean")
    for w, x in data("vectors").groupby("width"):
        y = x.groupby("distinct").prob.sum()
        b.bar(y.index + (w - 1.5) * 0.32, y, 0.32, label=f"{w}-year")
    b.set_xticks(range(1, 6))
    b.legend()
    b.set_title("B   Probability by distinct years drawn")
    for (phi, fit), x in t.query("phi!=.35").groupby(["phi", "fit"]):
        c.plot(x.months, x.coverage, "o-", label=f"{phi} {fit}")
    c.axhline(0.95, color=ink, ls=":")
    c.set_ylim(0, 1)
    c.set_xticks([60, 120, 180])
    c.legend(ncol=2, fontsize=8)
    c.set_title("C   Coverage vs nominal 95% • months")
    x = data("selection").groupby("months").mean()
    for k in x:
        d.plot(x.index, x[k], "o-", label=k)
    d.set_xticks(x.index)
    d.legend()
    d.set_title("D   Noise correlation • best of eight vs fresh")
    save("calibration")


def inference():
    a, b, c, d = plate(
        "03    Five February years in the North Atlantic",
        "Q120 • central 95% of ordered one-year draws, not confidence intervals. Lines show ranges; dots show medians.",
    )
    t = data("ranges").query("domain=='Q120' and width==1")
    for ax, keys, labels, title in [
        (
            a,
            ["B_mean_ratio_" + s for s in ["departure", "local", "region"]],
            ["Departure", "Local", "Region"],
            "A   B proxy / Argo variance",
        ),
        (
            b,
            ["BminusA_lag" + s for s in ["1_origin", "1_both", "12_origin", "12_both"]],
            ["1 origin", "1 both", "12 origin", "12 both"],
            "B   B proxy − Argo persistence",
        ),
        (
            d,
            [
                "local_" + s
                for s in ["ocean_net", "margin_ocean_net", "margin_ocean_positive"]
            ],
            ["Net", "Net margin", "Positive margin"],
            "D   ECCO − B0 work • K² per interval",
        ),
    ]:
        for j, fit in enumerate(["fixed", "refit"]):
            x = t[t.fit == fit].set_index("metric").loc[keys]
            y = np.arange(len(keys)) + 0.24 * j
            ax.hlines(y, x.lo, x.hi, color=[blue, orange][j], lw=3)
            ax.scatter(x["median"], y, color=[blue, orange][j], label=fit)
        ax.axvline(1 if ax is a else 0, color=ink, ls=":")
        ax.set_yticks(np.arange(len(keys)) + 0.12, labels)
        ax.set_title(title)
        ax.margins(y=0.23)
    a.legend(ncol=2, loc="lower right")
    t = data("effective").query(
        "domain=='Q120' and field=='B_mean' and fit=='own' and scale=='local'"
    )
    for k in [3, 6, 12]:
        c.plot(range(6), t["k" + str(k)], "o-", label=str(k))
    c.set_xticks(range(6), ["Mean", "Var", "Gap", "MSE", "Corr", "Paired"])
    c.legend(ncol=3, fontsize=8)
    c.set_ylim(0, 42)
    c.set_title("C   Effective months • Bartlett bandwidth")
    save("inference")


def structure():
    a, b, c, d = plate(
        "04    Pattern agreement depends on the benchmark",
        "Physical-area geometry • disjoint five-year blocks (A, B), excluded February 2008–January 2013 (C), synthetic controls (D).",
    )
    t = data("patterns")
    for j, (src, color) in enumerate([("RG", orange), ("L", blue)]):
        x = t[(t.fit == "split") & t.source.str.startswith(src)]
        for _, y in x.groupby(["source", "target"]):
            b.plot(y.k, y.overlap, "o-", color=color, alpha=0.7)
        z = x.query("k==1")
        a.bar(
            np.arange(3) + j * 0.35,
            [z.eigen.iloc[0], z.target_eigen.iloc[0], z.target_eigen.iloc[-1]],
            0.35,
            color=color,
            label=src,
        )
    a.set_xticks(np.arange(3) + 0.175, ["2004–08", "2009–13", "2014–18"])
    a.legend()
    a.set_title("A   Leading eigenvalue • K²")
    b.set_title("B   Within-record mean squared overlap")
    b.set_xticks([1, 2, 3, 5, 10])
    b.set_xlabel("Rank • orange RG, blue L")
    for k, label in [("RG3", "RG"), ("B0", "B0"), ("other", "L")]:
        x = t.query("source=='RGtrain' and target==@k")
        c.plot(x.k, x.variance, "o-", label=label)
    c.legend()
    c.set_title("C   Variance in withheld-date RG basis • K²")
    c.set_xlabel("Rank")
    x = (
        data("spatial_null")
        .query("months==60 and kind!='truth'")
        .groupby(["kind", "rank"])
        .mean()
        .loc[[("shared", 1), ("shared", 2), ("unrelated", 5)]]
    )
    for j, k in enumerate(["ordered", "matched", "overlap"]):
        d.bar(np.arange(3) + j * 0.26, x[k], 0.26, label=k)
    d.set_xticks(np.arange(3) + 0.26, ["Shared 1", "Shared 2", "Unrelated 5"])
    d.set_ylim(0, 1.3)
    d.legend(ncol=3, fontsize=8)
    d.set_title("D   Rotation and matching • 60 months")
    save("structure")


if __name__ == "__main__":
    out.mkdir()
    history()
    calibration()
    inference()
    structure()
