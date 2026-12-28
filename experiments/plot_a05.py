"""A05 final plates from sealed reductions; no refits or integrations."""

import argparse

import matplotlib.pyplot as plt
import numpy as np
from a05 import BASE, a03, p
from analyse_a05 import MAIN, K, partitions
from assess_a05 import read

C = ["#20374e", "#c04d27", "#00796d", "#75569e"]
NAMES = ["ERA5 target", "Annual24", "Pressure72", "Joint F72"]


def plate(title, n=2):
    fig, axes = plt.subplots(1, n, figsize=(5 * n, 4.35), layout="constrained")
    fig.suptitle(title, weight="bold", color=C[0], fontsize=14)
    return fig, axes


def save(f, out, name):
    f.savefig(out / (name + ".pdf"))
    f.savefig(out / (name + ".png"), dpi=150)
    f.savefig(out / (name + "_proof.png"), dpi=48)
    plt.close(f)


def bars(ax, data, labels, unit, title, series=NAMES, colors=C):
    x = np.arange(len(labels))
    width = 0.78 / len(data)
    for j, (row, label, color) in enumerate(zip(data, series, colors, strict=True)):
        ax.bar(
            x + (j - (len(data) - 1) / 2) * width, row, width, label=label, color=color
        )
    ax.set(xticks=x, xticklabels=labels, ylabel=unit, title=title)
    ax.axhline(0, color=".45", lw=0.6)


def atlas(out):
    root = BASE / "analysis"
    a03.verify(p.read(root / "receipt.json")["files"])
    decision = p.read(BASE / "assessment/decision.json")
    data = np.load(root / "maps.npz")
    base, _ = partitions()
    scales = {
        (z["name"], z["region"], z["ch"], z["scale"]): z
        for z in read("scales")
        if z["shift"] == "0"
    }
    cv = {
        (z["channel"], int(z["k"]), int(z["fold"])): z
        for z in read("validation")
        if z["region"] == "Global"
    }

    def power(name, ch="sum", level=1, key="local", region="Global"):
        return float(scales[name, region, ch, str(level)][key])

    def held(k, ch="sum", fold=5):
        return 100 * float(cv[ch, k, fold]["held"])

    def contrast(name, level, ch="sum", region="Global"):
        return power(name, ch, level, "loss_local", region)

    def grid(a, x, y, z, label, unit, vmin, vmax, cmap="viridis"):
        arr = np.full((180, 360), np.nan)
        arr[(y + 89.5).astype(int), (x + 179.5).astype(int)] = z
        im = a.imshow(
            arr,
            extent=(-180, 180, -90, 90),
            origin="lower",
            aspect="auto",
            vmin=vmin,
            vmax=vmax,
            cmap=cmap,
            interpolation="nearest",
        )
        a.set(
            title=label, xlabel="Longitude (°E)", ylabel="Latitude (°N)", ylim=(-75, 85)
        )
        a.figure.colorbar(im, ax=a, label=unit, shrink=0.8)

    f, ax = plate(
        "Two different representation questions   /   January 1979 – October 2026"
    )
    ax[0].axis("off")
    for i, (label, col) in enumerate(
        zip(
            [
                "MSLP anomalies → area-weighted PCs",
                "Annual OLS → turbulent flux and stresses",
                "Fixed gradient × stress → Ekman heating",
                "Active-area mean → divide by ρ cₚ H",
                "Volume map → common spatial contrast",
            ],
            [C[0], C[1], C[1], C[2], C[2]],
            strict=True,
        )
    ):
        y = 0.9 - 0.18 * i
        ax[0].text(
            0.5,
            y,
            label,
            ha="center",
            va="center",
            fontsize=10,
            color="white",
            bbox=dict(boxstyle="round,pad=.65", fc=col, ec="none"),
        )
        if i < 4:
            ax[0].text(0.5, y - 0.09, "↓", ha="center", va="center")
    ax[0].text(
        0.5,
        0.015,
        "F72 uses realized heating, not pressure scores.",
        ha="center",
        color=C[3],
        fontsize=10,
    )
    for h, label, color in [("north", "North", C[0]), ("south", "South", C[1])]:
        eigen = np.load(BASE / "pressure" / (h + ".npz"))["eigen"]
        ax[1].plot(
            np.arange(1, 121),
            100 * np.cumsum(eigen[:120]) / eigen.sum(),
            color=color,
            label=label,
        )
    for k in (24, 72):
        ax[1].axvline(k, color=".6", ls=":")
    ax[1].set(
        xlabel="Pressure modes per hemisphere",
        ylabel="Cumulative variance (%)",
        title="Pressure variance is not heating variance",
    )
    ax[1].legend()
    save(f, out, "chain")
    f, ax = plate("Pressure truncation   /   basis and prediction")
    for h, label, color in [("north", "North", C[0]), ("south", "South", C[1])]:
        z = np.load(BASE / "pressure" / (h + ".npz"))
        eig = z["eigen"][:562]
        ax[0].semilogy(np.arange(1, 563), eig / eig.sum(), color=color, label=label)
    ax[0].set(
        title="Non-null pressure spectrum", xlabel="Mode", ylabel="Eigenvalue / trace"
    )
    ax[0].legend()
    for i, ch in enumerate(["A", "E", "sum"]):
        ax[1].plot(
            K,
            [held(k, ch) for k in K],
            ".-",
            color=C[i],
            label=["Turbulent", "Ekman", "Combined"][i],
        )
    ax[1].plot(
        K,
        [100 * float(cv["sum", k, 5]["training"]) for k in K],
        "--",
        color=C[2],
        label="Combined • train",
    )
    ax[1].set(
        xticks=K,
        title="Blocked pressure skill • O02",
        xlabel="Modes per hemisphere",
        ylabel="1 − SSE / zero-anomaly SSE (%)",
    )
    ax[1].legend(fontsize=8)
    save(f, out, "skill")
    f, ax = plt.subplots(2, 2, figsize=(12, 6.8), layout="constrained")
    f.suptitle(
        "Combined forcing   /   temporal standard deviation • common support",
        weight="bold",
    )
    for a, name, label in zip(
        ax.ravel(),
        ["raw", "P24", "P72", "R72"],
        NAMES[:3] + ["Target minus Pressure72"],
        strict=True,
    ):
        grid(
            a,
            base["lon"],
            base["lat"],
            np.sqrt(data[name]) * 1000,
            label,
            "mK/day",
            0,
            15,
        )
    save(f, out, "maps")
    f, ax = plate("Spatial and temporal retention   /   combined forcing")
    bars(
        ax[0],
        [
            [100 * contrast(n, j) / contrast("raw", j) for j in (2, 4, 8)]
            for n in MAIN[1:]
        ],
        ["1°–2°", "2°–4°", "4°–8°"],
        "Target contrast retained (%)",
        "Nested spatial variance",
        NAMES[1:],
        C[1:],
    )
    bars(
        ax[1],
        [
            [
                100 * power(n, key=j) / power("raw", key=j)
                for j in ("fast", "inter", "slow")
            ]
            for n in MAIN[1:]
        ],
        ["<1 y", "1–7 y", ">7 y"],
        "Target band power retained (%)",
        "Period • six bins beyond 7 years",
        NAMES[1:],
        C[1:],
    )
    ax[0].legend(fontsize=8)
    save(f, out, "scales")
    f, ax = plate("Joint heating and withheld evaluation   /   O02")
    chan = {z["name"]: z for z in read("channels") if z["region"] == "Global"}
    bars(
        ax[0],
        [
            [
                1e6 * float(chan[n][k]) * (2 if k == "cov" else 1)
                for k in ["A", "E", "cov", "total"]
            ]
            for n in MAIN
        ],
        ["Turbulent", "Ekman", "2 cov", "Sum"],
        "(mK/day)²",
        "Signed covariance retained",
    )
    ax[0].legend(fontsize=8)
    bars(
        ax[1],
        [[held(k, fold=j) for j in range(5)] for k in (24, 72)],
        ["1979", "1989", "1999", "2009", "2018"],
        "Held skill (%)",
        "Withheld block • first year",
        NAMES[1:3],
        C[1:3],
    )
    ax[1].legend(fontsize=8, loc="lower right")
    save(f, out, "joint")
    f, ax = plate("Local thermal filtering   /   monthly ends, no ocean transport")
    groups = ["H_lt50", "H_50_150", "H_ge150", "Global"]
    for a, ch, title in zip(
        ax,
        ["sum", "thermal"],
        ["Applied tendency", "Periodic thermal response"],
        strict=True,
    ):
        bars(
            a,
            [
                [
                    100 * power(n, ch, region=g) / power("raw", ch, region=g)
                    for g in groups
                ]
                for n in MAIN[1:]
            ],
            ["<50", "50–<150", "≥150", "All"],
            "Local variance retained (%)",
            title,
            NAMES[1:],
            C[1:],
        )
        a.set_xlabel("Fixed winter depth (m)")
    ax[0].legend(fontsize=8)
    save(f, out, "thermal")
    f, ax = plate("Local generalization   /   blocked combined-forcing skill")
    for a, val, title, lo, hi in [
        (ax[0], data["held"][2], "Annual24", -80, 80),
        (
            ax[1],
            data["held"][5] - data["held"][2],
            "Pressure72 minus Annual24",
            -25,
            25,
        ),
    ]:
        grid(
            a,
            base["lon"],
            base["lat"],
            100 * val,
            title,
            "%" if a is ax[0] else "percentage points",
            lo,
            hi,
            "RdBu_r",
        )
    save(f, out, "validation")
    f, ax = plate("Representation and historical response   /   different denominators")
    bars(
        ax[0],
        [
            [100 * power(n) / power("raw") for n in MAIN],
            [
                100 * 0.0660846 / 0.181189,
                100 * 0.0429201 / 0.181189,
                np.nan,
                100 * 0.0607195 / 0.181189,
            ],
        ],
        ["Raw", "P24", "P72", "F72"],
        "Local variance (%)",
        "No P72 ocean replay",
        ["Heating / target • full", "Temperature / Argo • V04-F"],
        [C[2], C[0]],
    )
    ax[0].legend(fontsize=8)
    gains = decision["gains"]
    bars(
        ax[1],
        [
            [100 * gains[k] for k in ("held", "contrast", "fast", "thermal")],
            [5, 10, 5, 5],
        ],
        ["Held", "1°–4°", "Fast", "Thermal"],
        "Percentage points",
        "P72 − P24 • predeclared gates",
        ["Measured", "Required"],
        [C[1], C[0]],
    )
    ax[1].legend(fontsize=8)
    save(f, out, "decision")


if __name__ == "__main__":
    parser = argparse.ArgumentParser()
    parser.add_argument("folder")
    name = parser.parse_args().folder
    assert name.isidentifier()
    out = BASE / name
    out.mkdir()
    atlas(out)
