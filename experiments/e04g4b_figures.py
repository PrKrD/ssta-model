"""Plot measured precision trade-offs and matched terminal maps."""

import matplotlib.pyplot as plt
import numpy as np
from e04g3_bench import REF, read
from e04g4b import D
from matplotlib.colors import TwoSlopeNorm

from ssta_model.monthly_audit import endpoint

LABELS = dict(
    ref="CG64",
    direct="LU64",
    ir="Refine",
    mixed="MC32",
    defect="Defect",
    low="LU32",
    rounded="Round",
)
COLORS = dict(
    zip(
        LABELS,
        ["#3f546e", "#0c806f", "#497bb9", "#8a62ae", "#c58b1f", "#cb513d", "#9f3559"],
        strict=True,
    )
)


def canvas(title):
    fig, axes = plt.subplots(2, 2, figsize=(12, 8), layout="constrained")
    fig.suptitle(title, fontsize=17, fontweight="bold")
    for ax in axes.flat:
        ax.spines[["top", "right"]].set_visible(False)
        ax.grid(axis="y", alpha=0.22)
        ax.set_axisbelow(True)
    return fig, axes.flat


def plot(r):
    a = r["annual"]["rows"]
    year = r["years"]
    tags = list(LABELS)
    labels = list(LABELS.values())
    colors = list(COLORS.values())
    fig, ax = canvas("Precision costs  /  Apple M1, one thread, full service")
    names = ["wide", "store", "mixed", "face", "packed"]
    x = np.arange(len(names))
    for j, h in enumerate(("north", "south")):
        d = r["screen"][h]["rows"]
        for i, k in enumerate(("memory", "runtime")):
            ax[i].bar(
                x + (j - 0.5) * 0.37,
                [d[n][k] / (1e6 if i == 0 else 1000) for n in names],
                0.35,
                label=h,
                color=["#465f82", "#138473"][j],
            )
            ax[i].set_xticks(x, names)
    ax[0].set_title("Slope + face + rate storage (MB, calculated)")
    ax[1].set_title("Isolated RHS including signed bins (ms)")
    for i in [0, 1]:
        ax[i].margins(y=0.25)
        ax[i].legend(frameon=False, loc="upper right", ncol=2)
    for i, k in enumerate(("linear", "runtime"), start=2):
        bars = ax[i].bar(labels, [a[t][k] for t in tags], color=colors)
        ax[i].bar_label(bars, fmt="%.1f", padding=3)
        ax[i].margins(y=0.16)
        ax[i].tick_params(axis="x", labelrotation=25)
    ax[2].set_title("Annual linear solves (s, excludes factor setup)")
    ax[3].set_title("Annual wall (s, first complete matched block)")
    fig.savefig(D / "e04g4b_cost.png", dpi=145)
    fig, ax = canvas("Error and cost  /  monthly B0 endpoints against native E04f")
    for k in tags:
        col = COLORS[k]
        if k != "ref":
            # Zero CG error is not a small positive surrogate on this log axis.
            ax[0].scatter(
                a[k]["volume"],
                a[k]["runtime"],
                color=col,
                s=75,
                marker="x" if year[k]["cost"]["rejected"] else "o",
            )
            v = read(D / ("y" + k + ".summary.json"))["series"]["B0"]
            ax[1].semilogy(
                range(1, 13), [x[0] for x in v], color=col, label=LABELS[k], lw=2
            )
    ax[0].axhline(a["ref"]["runtime"], ls="--", color=COLORS["ref"])
    ax[0].set(
        xscale="log",
        xlabel="Volume NRMSE · × original guard failure",
        ylabel="Annual wall (s)",
        title="Trade-offs · dashed CG at zero error",
    )
    ax[1].set(
        xlabel="Endpoint number · February to January",
        ylabel="Volume RMS (K)",
        title="Error growth",
    )
    ax[1].legend(ncol=3, fontsize=9, frameon=False)
    for i, vals in enumerate(
        (
            [a[k]["physical"] for k in tags],
            [year[k]["balance"]["gross_J"] for k in tags],
        ),
        start=2,
    ):
        ax[i].bar(labels, vals, color=colors)
        ax[i].set_yscale("log")
        ax[i].tick_params(axis="x", labelrotation=25)
    ax[2].axhline(1e-6, color="#333333", ls="--")
    ax[2].set_title("Peak physical residual (W/m²) · dashed limit")
    ax[3].set_title("Absolute cell-month numerical imbalance (J)")
    fig.savefig(D / "e04g4b_frontier.png", dpi=145)
    fig, ax = canvas("Where precision is lost  /  terminal anomalies and weak updates")
    for i, h in enumerate(("north", "south")):
        rel = "L0/" + h + "/2009-01/states.nc"
        base = endpoint(REF / rel)
        diff = (endpoint(D / "ydefect/output" / rel) - base) * 1e9
        import xarray as xr

        with xr.open_dataset(REF / rel) as ds:
            limit = np.nanpercentile(abs(diff), 99)
            p = ax[i].pcolormesh(
                ds.longitude,
                ds.latitude,
                diff,
                cmap="RdBu_r",
                norm=TwoSlopeNorm(0, -limit, limit),
                shading="nearest",
                rasterized=True,
            )
        ax[i].set(
            title=h.capitalize() + " · Defect minus reference (nK)",
            xlabel="Longitude °E",
            ylabel="Latitude °N",
            facecolor="#d9dce1",
        )
        fig.colorbar(
            p,
            ax=ax[i],
            orientation="horizontal",
            extend="both",
            label="nK · clipped at local 99th absolute percentile",
        )
    weak = np.array(r["screen"]["weak"]["steady"])
    for j, name in enumerate(("Float64", "Float32", "Feedback")):
        ax[2].plot(
            np.arange(100, 10001, 100),
            (weak[:, j] - 1) * 1e6,
            label=name,
            ls=["-", "-", "--"][j],
            lw=[4, 2, 2][j],
        )
    ax[2].set(
        title="Synthetic +2×10⁻⁸ K per update at 1 K",
        xlabel="Updates",
        ylabel="Increase (µK)",
    )
    ax[2].legend(frameon=False)
    for j, h in enumerate(("north", "south")):
        v = r["updates"][h]["Euler"]
        ax[3].bar(
            np.arange(3) + (j - 0.5) * 0.36,
            v["bands"],
            0.34,
            label=h,
            color=["#465f82", "#138473"][j],
        )
    ax[3].set_xticks(range(3), ["<45°", "45–70°", "≥70°"])
    ax[3].set(
        title="Unchanged float32 states · March Euler replay",
        xlabel="Absolute latitude · counts, not rates",
        ylabel="Lost nonzero increments",
    )
    ax[3].legend(frameon=False)
    fig.savefig(D / "e04g4b_space.png", dpi=145)


if __name__ == "__main__":
    plot(read(D / "results.json"))
