"""Plot measured transport costs separately from full-service annual trials."""

import matplotlib.pyplot as plt
import numpy as np
from e04g4c import D, read

COLORS = {
    "ref": "#496078",
    "stream": "#008275",
    "cached": "#6755ae",
    "quick": "#b44b20",
    "fast": "#9d356a",
}


def finish(fig, name):
    fig.savefig(D / ("e04g4c_" + name + ".png"), dpi=155, bbox_inches="tight")
    plt.close(fig)


def kernels(data):
    fig, (a, b) = plt.subplots(
        1, 2, figsize=(10, 7), layout="constrained", width_ratios=[1.6, 1]
    )
    keys = list(data["screen"]["north"]["rows"])
    y = np.arange(len(keys))
    for h, c, d in [("north", "#11766e", -0.13), ("south", "#b55b24", 0.13)]:
        rows = data["screen"][h]["rows"]
        t = np.array([rows[k]["us"][:2] for k in keys])
        x = rows["ref"]["runtime"] / t[:, 0]
        a.errorbar(
            x, y + d, xerr=x * t[:, 1] / t[:, 0], fmt="o", ms=4, color=c, label=h
        )
    a.set_yticks(y, keys)
    a.axvline(1, color="#8592a0", ls="--")
    a.set_title("RHS + ledger speedup · median ± scaled MAD")
    a.legend(loc="lower left")
    counter = data["build"]["builds"]
    offset = 0
    for field, c, label in [
        ("muscl_rhs", "#536685", "RHS"),
        ("muscl_account", "#67b7b2", "ledger"),
    ]:
        values = [counter[k]["instructions"][field]["vector_fp"] for k in keys[1:]]
        b.barh(
            y[1:],
            values,
            left=0 if field == "muscl_rhs" else offset,
            color=c,
            label=label,
        )
        offset = values
    b.legend(loc="upper right")
    b.set_title("Static vector FP instructions")
    b.set_yticks([])
    for ax in (a, b):
        ax.set_ylim(len(keys) - 0.4, -0.6)
    finish(fig, "kernels")


def costs(data):
    fig, (a, b) = plt.subplots(
        1, 2, figsize=(11, 4.2), layout="constrained", width_ratios=[1, 1.35]
    )
    for i, (k, c) in enumerate(COLORS.items()):
        check = data["checks"][k]
        p = data["years"][k]["cost"]
        t = check["paired"]["wall"] if "paired" in check else [p["wall"]] * 4
        a.plot([t[0], t[3]], [i, i], color=c, lw=3)
        a.scatter(t[1], i, color=c, s=64, zorder=3)
        a.text(
            1.02,
            i,
            f"{(data['checks']['ref']['paired']['wall'][1] if 'paired' in check else data['annual']['rows']['ref']['runtime']) / t[1]:.3f}×",
            transform=a.get_yaxis_transform(),
            va="center",
        )
        v = p["parts"]
        left = 0
        parts = [
            v[x]
            for x in (
                "advection_except_probe",
                "advection_probe",
                "implicit_except_record",
                "solver_record",
                "output",
            )
        ]
        parts.extend(
            [
                v["integration"] - sum(parts[:4]),
                p["wall"] - v["integration"] - v["output"],
            ]
        )
        for cost, label, color in zip(
            parts,
            [
                "advance A",
                "observer",
                "implicit",
                "solve report",
                "output",
                "other integration",
                "outside",
            ],
            [
                "#017b73",
                "#7ac9b9",
                "#385877",
                "#7797b8",
                "#bb6a39",
                "#edb679",
                "#d9dcdf",
            ],
            strict=True,
        ):
            b.barh(
                i, cost, left=left, color=color, label=None if i else label, height=0.63
            )
            left += cost
    a.set_title("Wall seconds · range and median")
    b.set_title("First year · exclusive seconds")
    for ax in (a, b):
        ax.set_yticks(range(5), list(COLORS))
        ax.invert_yaxis()
    b.legend(ncol=3, loc="upper center", bbox_to_anchor=(0.5, -0.1), fontsize=8)
    finish(fig, "cost")


def accuracy(data):
    fig, (a, b, d) = plt.subplots(1, 3, figsize=(13, 4.2), layout="constrained")
    for i, (k, c) in enumerate(COLORS.items()):
        row = data["annual"]["rows"][k]
        a.scatter(row["runtime"], row["volume"], color=c, s=60, label=k)
        d.barh(i, row["local"] * 1e12, color=c)
        if row["volume"]:
            series = data["years"][k]["series"]["B0"]
            b.semilogy(
                range(1, 13),
                [x[0] for x in series],
                marker=["o", "v", "s", "^", "x"][i],
                color=c,
                label=k,
            )
    a.set_yscale("symlog", linthresh=1e-16)
    a.set_title("First year · full B0 volume NRMSE")
    a.set_xlabel("Wall seconds (lower is better)")
    a.legend(fontsize=8, loc="best")
    b.set_title("Monthly endpoint · volume RMS (K)")
    b.set_xticks(range(1, 13), list("FMAMJJASONDJ"))
    b.set_xlabel("February 2008 – January 2009 · zero omitted")
    b.legend(fontsize=8)
    d.set_title("Peak cell closure · 10⁻¹² K")
    d.set_yticks(range(5), list(COLORS))
    d.invert_yaxis()
    finish(fig, "errors")


if __name__ == "__main__":
    plt.rcParams.update(
        {
            "axes.spines.top": False,
            "axes.spines.right": False,
            "axes.titleweight": "bold",
            "axes.titlesize": 11,
            "font.size": 9,
        }
    )
    data = read(D / "results.json")
    kernels(data)
    costs(data)
    accuracy(data)
