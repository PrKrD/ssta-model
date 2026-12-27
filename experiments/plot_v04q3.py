"""Render Q3 comparisons from compact, sealed-run inputs; no model advancement."""

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
import xarray as xr

from ssta_model.analysis.ecco_comparison import ALL, prime, state_inputs
from ssta_model.analysis.ecco_match import CUTS, OUT, read

INK = "#1e364c"
BLUE = "#2663a0"
RED = "#b64731"
TEAL = "#007f76"
GOLD = "#b97b19"
COLORS = [INK, TEAL, RED, GOLD]
NAMES = ["Argo", "ECCO", "B0", "Control"]
KEYS = ["Argo", "E_mean", "B_mean", "control"]


def figures(out):
    plt.rcParams.update(
        {
            "font.size": 10,
            "axes.spines.top": False,
            "axes.spines.right": False,
            "axes.edgecolor": "#b9c3cf",
            "text.color": INK,
            "axes.labelcolor": INK,
            "axes.titleweight": "bold",
            "legend.frameon": False,
            "pdf.fonttype": 42,
        }
    )
    d = xr.load_dataset(out / "matched.nc").isel(cut=0)
    s, b, u = [read(out / (k + ".json")) for k in ["states", "process", "blocks"]]
    f = CUTS[0]

    def make(title, rows=1, cols=2, height=4.2):
        fig, axes = plt.subplots(
            rows, cols, figsize=(11, height), layout="constrained", squeeze=False
        )
        fig.suptitle(title, fontsize=15, fontweight="bold")
        for ax in axes.flat:
            ax.set_axisbelow(True)
            ax.grid(axis="y", alpha=0.22)
        return fig, axes.ravel()

    def finish(fig, name):
        fig.savefig(out / (name + ".pdf"))
        fig.savefig(out / (name + ".png"), dpi=165)
        plt.close(fig)

    def maps(ax, v, title, lo, hi, cmap):
        ax.grid(False)
        m = ax.pcolormesh(
            np.arange(-45, -29),
            np.arange(48, 57),
            np.array(v).reshape(8, 15),
            vmin=lo,
            vmax=hi,
            cmap=cmap,
            edgecolors="white",
            linewidth=0.4,
        )
        ax.set(
            title=title, xlabel="Longitude (°E)", ylabel="Latitude (°N)", aspect=1.55
        )
        return m

    np.testing.assert_array_equal(d.latitude.values, np.repeat(np.arange(48.5, 56), 15))
    np.testing.assert_array_equal(d.longitude.values, np.tile(np.arange(-44.5, -30), 8))
    fig, ax = make("01    Matched Argo footprints  |  clipped edge rows", cols=3)
    for axis, v, title, unit, low, high, cmap in zip(
        ax,
        [d.coverage.values * 100, d.argo_H.values, d.ecco_H.values - d.argo_H.values],
        ["Coverage", "Argo winter H", "ECCO minus Argo"],
        ["%", "m", "m"],
        [85, 0, -15],
        [100, 550, 15],
        ["Blues", "viridis", "RdBu_r"],
    ):
        im = maps(axis, v, title, low, high, cmap)
        fig.colorbar(im, ax=axis, orientation="horizontal", label=unit, shrink=0.85)
    finish(fig, "01_support")
    fig, ax = make("02    Regional layer anomalies  |  forcing-month labels", 2, 1, 6)
    data = state_inputs(d)
    w = d.area.values / d.area.values.sum()
    for axis, keys, labels in zip(
        ax,
        [KEYS[:3], ["Argo", "ECCO", "B0", "control"]],
        [
            ["Argo mean", "ECCO mean", "B0 trapezoid"],
            ["Argo mean", "ECCO end", "B0 end", "Control end"],
        ],
    ):
        for key, label, c in zip(keys, labels, COLORS):
            axis.plot(d.month, prime(data[key], ALL) @ w, label=label, color=c, lw=1.7)
        axis.axhline(0, color=INK, lw=0.6)
        axis.legend(ncol=4, loc="lower left", bbox_to_anchor=(0, 1))
        axis.set_ylabel("Temperature (K)")
    finish(fig, "02_series")
    fig, ax = make("03    Temporal variance  |  common 1° footprints", 2, 2, 7)
    values = [s[f]["local"]["states"][k]["variance_map"] for k in KEYS]
    for axis, v, name in zip(
        ax, values, ["Argo mean", "ECCO mean", "B0 trapezoid", "Control endpoint"]
    ):
        im = maps(axis, v, name, 0, np.max(values), "magma")
    fig.colorbar(im, ax=list(ax), label="Variance (K²)", shrink=0.8)
    finish(fig, "03_variance")
    fig, ax = make(
        "04    Seasonal variance and persistence  |  B0 trapezoid, control endpoint",
        2,
        2,
        6.6,
    )
    for n, scale in enumerate(["local", "regional"]):
        for k, name, color in zip(KEYS, NAMES, COLORS):
            z = s[f][scale]["states"][k]
            ax[2 * n].plot(
                ["DJF", "MAM", "JJA", "SON"], z["season"], "o-", label=name, c=color
            )
            ax[2 * n + 1].plot(
                ["1", "3", "6", "12"],
                [z["r" + str(i)] for i in [1, 3, 6, 12]],
                "o-",
                c=color,
            )
        ax[2 * n].set(ylabel=scale.capitalize() + " variance (K²)", ylim=(0, 0.65))
        ax[2 * n + 1].set(xlabel="Lag (months)", ylabel="Correlation", ylim=(-0.8, 1))
        ax[2 * n + 1].axhline(0, color=INK, lw=0.7)
    ax[0].legend(ncol=2)
    finish(fig, "04_season")

    def bars(axis, scale, stat, unit):
        for n, (name, c) in enumerate(zip(["ECCO", "B0"], [TEAL, RED])):
            row = b[f][name][scale]
            labels = [
                "surface",
                "ocean",
                "advection" if n == 0 else "transport",
                "diffusion" if n == 0 else "horizontal_diffusion",
            ]
            values = row[stat]["rms"] if stat in ("K", "W_m2") else row[stat]
            axis.bar(
                np.arange(4) + (n - 0.5) * 0.36,
                [values[row["labels"].index(x)] for x in labels],
                width=0.34,
                color=c,
                label=name,
            )
        axis.set_xticks(range(4), ["Surface", "Ocean", "Paired ADV", "Diffusion"])
        axis.axhline(0, color=INK, lw=0.7)
        axis.set_ylabel(unit)
        axis.set_title(scale.capitalize())

    for name, title, items in [
        (
            "05_magnitude",
            "05    Process RMS",
            [("K", "K per interval"), ("W_m2", "W m⁻²")],
        ),
        (
            "06_work",
            "06    Signed midpoint work",
            [("signed", "K² per interval"), ("rate", "Normalized (day⁻¹)")],
        ),
    ]:
        fig, ax = make(
            title + "  |  B0 diffusion is lateral only; groups overlap", 2, 2, 6.5
        )
        for n, (k, unit) in enumerate(items):
            for i, scale in enumerate(["local", "regional"]):
                bars(ax[2 * n + i], scale, k, unit)
        ax[0].legend(ncol=2, loc="lower left", bbox_to_anchor=(0, 1))
        finish(fig, name)
    fig, ax = make(
        "07    Component compensation  |  local covariance matrices", height=5.1
    )
    for axis, name, labels in zip(
        ax,
        ["ECCO", "B0"],
        [
            ["ADV H", "ADV V", "DF H", "DF V exp", "DF V imp", "Non-SW", "SW"],
            ["ADV H", "Exchange", "DF H", "Ekman", "Air", "Damping"],
        ],
    ):
        z = np.array(b[f][name]["local"]["matrix"])[: len(labels), : len(labels)]
        axis.grid(False)
        im = axis.imshow(
            z,
            cmap="RdBu_r",
            norm=matplotlib.colors.SymLogNorm(
                linthresh=0.0003, vmin=-0.085, vmax=0.085
            ),
        )
        axis.set_xticks(range(len(labels)), labels, rotation=40, ha="right")
        axis.set_yticks(range(len(labels)), labels)
        axis.set_title(name)
    fig.colorbar(im, ax=list(ax), label="K²  •  symmetric log scale", shrink=0.8)
    finish(fig, "07_compensation")
    fig, ax = make("08    Surface–ocean increment covariance  |  lag direction")
    for axis, scale in zip(ax, ["local", "regional"]):
        for name, c in zip(["ECCO", "B0"], [TEAL, RED]):
            z = b[f][name][scale]["interaction"]
            y = (
                [z[str(k)][1] for k in [12, 6, 3, 1]]
                + [z["cov"]]
                + [z[str(k)][0] for k in [1, 3, 6, 12]]
            )
            axis.plot(range(9), y, "o-", c=c, label=name)
        axis.set_xticks(range(9), ["−12", "−6", "−3", "−1", "0", "1", "3", "6", "12"])
        axis.axhline(0, color=INK, lw=0.6)
        axis.set(
            title=scale.capitalize(),
            xlabel="Ocean leads    ←    months    →    Surface leads",
            ylabel="Covariance (K²)",
            ylim=(-0.006, 0.007),
        )
        axis.legend()
    finish(fig, "08_interaction")
    fig, ax = make(
        "09    Initialization and circulation  |  90 complete footprints, endpoints"
    )
    for axis, metric, label in zip(
        ax, ["variance", "r1"], ["Local variance (K²)", "Local lag-1 correlation"]
    ):
        for n, (keys, c, title) in enumerate(
            [
                (["B0", "control"], BLUE, "Zero start"),
                (["L0", "L_control"], GOLD, "Developed"),
            ]
        ):
            axis.bar(
                np.arange(2) + (n - 0.5) * 0.36,
                [s[f + "_whole"]["local"]["states"][k][metric] for k in keys],
                0.34,
                color=c,
                label=title,
            )
        axis.set_xticks([0, 1], ["Circulation", "No transport"])
        axis.set_ylabel(label)
        axis.legend(ncol=2, loc="lower left", bbox_to_anchor=(0, 1))
    finish(fig, "09_controls")
    fig, ax = make(
        "10    Sampling and depth  |  regional variance and paired block ranges"
    )
    for n, (key, label, c) in enumerate(
        zip(
            ["E_mean", "ECCO", "B_mean", "B0", "Argo"],
            ["ECCO mean", "ECCO end", "B0 trap.", "B0 end", "Argo"],
            [TEAL, BLUE, RED, GOLD, INK],
        )
    ):
        ax[0].plot(
            ["Fraction", "Shallow", "Deep"],
            [s[k]["regional"]["states"][key]["variance"] for k in CUTS],
            "o-",
            label=label,
            c=c,
        )
    ax[0].legend(ncol=2, fontsize=8, loc="lower left", bbox_to_anchor=(0, 1))
    ax[0].set_ylabel("Regional variance (K²)")
    for i, c in zip([1, 2], [BLUE, GOLD]):
        for n, k in enumerate(["B_mean-Argo", "E_mean-Argo", "B_mean-E_mean"]):
            bounds = u[str(i)]["regional"][k]["bounds"]
            ax[1].plot(
                bounds,
                [n + 0.17 * (i - 1.5)] * 2,
                "o-",
                color=c,
                label=f"{i}-year" if not n else None,
            )
    ax[1].axvline(0, c=INK, lw=0.7)
    ax[1].set_yticks(range(3), ["B0 − Argo", "ECCO − Argo", "B0 − ECCO"])
    ax[1].set_xlabel("Mean-sampled variance gap (K²)")
    ax[1].legend(ncol=2, loc="lower left", bbox_to_anchor=(0, 1))
    finish(fig, "10_sensitivity")
    fig, ax = make(
        "11    Hypothesis checks  |  ECCO minus B0, descriptive 95% ranges",
        cols=3,
        height=3.9,
    )
    for axis, k, title, unit in zip(
        ax,
        ["ocean_positive", "ocean_negative_rate", "surface_rms"],
        ["H1   Positive ocean work", "H2   Negative ocean rate", "H3   Surface RMS"],
        ["K² per interval", "day⁻¹", "K per interval"],
    ):
        for n, scale in enumerate(["regional", "local"]):
            for i, c in zip([1, 2], [BLUE, GOLD]):
                limits = u[str(i)][scale]["difference_" + k]["bounds"]
                axis.plot(
                    limits,
                    [n + 0.17 * (i - 1.5)] * 2,
                    "o-",
                    color=c,
                    label=f"{i}-year" if not n else None,
                )
        axis.axvline(0, c=INK, lw=0.8)
        axis.set_yticks([0, 1], ["Regional", "Local"])
        axis.set(title=title, xlabel=unit, ylim=(-0.3, 1.3))
        axis.tick_params(axis="x", labelsize=8)
    ax[0].legend(ncol=2, loc="center", fontsize=8)
    finish(fig, "11_evidence")


if __name__ == "__main__":
    figures(OUT / "final")
