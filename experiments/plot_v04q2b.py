"""Render nine vector figures and raster previews from retained Q2b products."""

import json

import matplotlib

matplotlib.use("Agg")
import matplotlib.dates as mdates
import matplotlib.pyplot as plt
import numpy as np
import xarray as xr
from matplotlib.collections import PolyCollection

from ssta_model.analysis.ecco_reconstruction import CUTS, OUT

BLUE, RED, GREEN, GOLD, INK = "#28639b", "#ba4939", "#008477", "#b37b17", "#20364a"
COLORS = [BLUE, RED, GREEN, GOLD, INK]
NAMES = ["Fractional", "Shallow", "Deep"]
SHORT = [
    "Adv H",
    "Adv V",
    "Diff H",
    "Diff V exp",
    "Diff V imp",
    "Non-SW",
    "SW",
    "Residual",
    "Volume",
    "Calendar",
]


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
    with xr.open_dataset(out / "native.nc", decode_timedelta=False) as f:
        d = f.load()

    def load(k):
        with xr.open_dataset(out / f"{k}_primary.nc") as f:
            return f.load()

    series = list(map(load, CUTS))
    p = series[0]
    stats = json.loads((out / "statistics.json").read_text())["cuts"][CUTS[0]][
        "primary"
    ]
    a = d.area.values / d.area.values.sum()
    time = d.month.values

    def panels(title, n=2):
        fig, axs = plt.subplots(
            n, 1, figsize=(10, 2.4 * n + 1), layout="constrained", squeeze=False
        )
        fig.suptitle(title, fontsize=15, fontweight="bold")
        for ax in axs[:, 0]:
            ax.grid(axis="y", alpha=0.22)
            ax.set_axisbelow(True)
        return fig, axs[:, 0]

    def finish(fig, name):
        fig.savefig(out / (name + ".pdf"))
        fig.savefig(out / (name + ".png"), dpi=170)
        plt.close(fig)

    def lines(ax, x, items, unit, log=False):
        for (name, y), color in zip(items, COLORS):
            ax.plot(x, y, label=name, lw=1.6, color=color)
        if log:
            ax.set_yscale("log")
        else:
            ax.axhline(0, color=INK, lw=0.6)
        ax.xaxis.set_major_locator(mdates.YearLocator())
        ax.xaxis.set_major_formatter(mdates.DateFormatter("%Y"))
        ax.set_ylabel(unit)
        ax.legend(loc="lower left", bbox_to_anchor=(0, 1), ncol=4, fontsize=9)

    fig, ax = plt.subplots(figsize=(9, 6.6), layout="constrained")
    poly = PolyCollection(
        d.corners.values,
        array=d.H.values,
        cmap="viridis",
        edgecolors="white",
        linewidths=0.45,
    )
    ax.add_collection(poly)
    ax.autoscale()
    ax.set_aspect(1 / np.cos(np.deg2rad(52)))
    seam = (d.tile == 10) & (d.j == 89)
    ax.scatter(
        d.longitude[seam],
        d.latitude[seam],
        marker="o",
        s=13,
        color="white",
        edgecolor=INK,
        label="Tile 10 north seam",
    )
    ax.set(
        xlabel="Longitude (°E)",
        ylabel="Latitude (°N)",
        title="01   Fixed winter depth  |  195 native wet footprints",
    )
    ax.legend(loc="upper center", bbox_to_anchor=(0.5, -0.1))
    fig.colorbar(poly, ax=ax, label="Mapped H (m)", shrink=0.8)
    finish(fig, "01_geometry")
    fig, axs = panels("02   Native closure  |  area-weighted spatial RMS")
    for ax, k, limit, unit in zip(
        axs, ["heat_residual", "volume_residual"], [1e-3, 1e-10], ["W m⁻²", "m s⁻¹"]
    ):
        ax.axhline(limit, color=INK, ls="--", lw=1, label="Gate")
        lines(ax, time, list(zip(NAMES, np.sqrt(d[k].values ** 2 @ a).T)), unit, True)
    finish(fig, "02_closure")
    fig, axs = panels("03   Layer temperature  |  fixed reference-volume weights")
    vol = d.reference_h.values[0] * a
    vol /= vol.sum()
    for ax, key, label, unit in zip(
        axs, ["T", "T_prime"], ["Absolute", "Anomaly"], ["°C", "K"]
    ):
        y = d.T.values[:, 0] @ vol if key == "T" else p.T_regional.values
        mean = d.mean_theta.values[:, 0] if key == "T" else p.mean_theta_prime.values
        ax.plot(d.boundary.values, y, color=BLUE, label=label + " at boundary")
        ax.scatter(
            time + np.diff(d.boundary.values) // 2,
            mean @ vol,
            s=12,
            color=RED,
            label="Monthly mean",
        )
        ax.set_ylabel(unit)
        ax.legend(ncol=2, loc="lower left", bbox_to_anchor=(0, 1))
    finish(fig, "03_temperature")
    q = np.einsum("tcp,c->tp", p.C_flux_prime.values, a)
    fig, axs = panels(
        "04   Heat increments per second  |  fractional cut, positive warms", 3
    )
    lines(
        axs[0],
        time,
        [
            ("Storage anomaly", q.sum(1)),
            ("Surface", q[:, 5:7].sum(1)),
            ("Ocean", q[:, :5].sum(1)),
        ],
        "W m⁻²",
    )
    lines(
        axs[1],
        time,
        [
            ("Horizontal ADV", q[:, 0]),
            ("Vertical ADV", q[:, 1]),
            ("Combined ADV", q[:, :2].sum(1)),
        ],
        "W m⁻²",
    )
    lines(
        axs[2],
        time,
        [
            ("Lateral DF", q[:, 2]),
            ("Explicit vertical", q[:, 3]),
            ("Implicit vertical", q[:, 4]),
            ("Total DF", q[:, 2:5].sum(1)),
        ],
        "W m⁻²",
    )
    finish(fig, "04_heat")
    fig, axs = panels("05   Seasonal increments  |  fractional cut, regional mean")
    for ax, k, unit in zip(
        axs, ["increment_rms", "signed"], ["RMS (K)", "Midpoint work (K²)"]
    ):
        for n, (name, row) in enumerate(stats["regional"]["season"].items()):
            ax.bar(
                np.arange(7) + (n - 1.5) * 0.2,
                row[k][:7],
                width=0.19,
                label=name,
                color=COLORS[n],
            )
        ax.set_xticks(range(7), SHORT[:7])
        ax.set_ylabel(unit)
        ax.legend(ncol=4, loc="lower left", bbox_to_anchor=(0, 1))
        ax.axhline(0, color=INK, lw=0.6)
    finish(fig, "05_seasons")
    v = p.J_regional.values
    fig, axs = plt.subplots(1, 3, figsize=(11, 4), layout="constrained")
    fig.suptitle(
        "06   Compensation  |  regional temperature increments (K)",
        fontsize=15,
        fontweight="bold",
    )
    for ax, (u, w, xlab, ylab) in zip(
        axs,
        [
            (v[:, 0], v[:, 1], "Horizontal ADV", "Vertical ADV"),
            (v[:, :2].sum(1), v[:, 2:5].sum(1), "Advection", "Diffusion"),
            (v[:, 5:7].sum(1), v[:, :5].sum(1), "Surface", "Ocean"),
        ],
    ):
        ax.scatter(u, w, s=20, color=GREEN, alpha=0.72)
        ax.axhline(0, lw=0.6, color=INK)
        ax.axvline(0, lw=0.6, color=INK)
        ax.set(
            xlabel=xlab,
            ylabel=ylab,
            title=f"Cov = {np.mean((u - u.mean()) * (w - w.mean())):.3g} K²",
        )
    finish(fig, "06_compensation")
    fig, axs = plt.subplots(1, 2, figsize=(12, 5.6), layout="constrained")
    fig.suptitle(
        "07   Regional increment covariance and midpoint work",
        fontsize=15,
        fontweight="bold",
    )
    matrix = np.array(stats["regional"]["covariance"])
    bound = abs(matrix).max()
    image = axs[0].imshow(matrix, cmap="RdBu_r", vmin=-bound, vmax=bound)
    axs[0].set_xticks(range(10), SHORT, rotation=55, ha="right")
    axs[0].set_yticks(range(10), SHORT)
    fig.colorbar(image, ax=axs[0], shrink=0.75, label="Covariance (K²)")
    for n, key in enumerate(["regional", "local"]):
        axs[1].barh(
            np.arange(10) + (n - 0.5) * 0.36,
            stats[key]["signed"],
            0.34,
            color=COLORS[n],
            label=key.capitalize(),
        )
    axs[1].set_yticks(range(10), SHORT)
    axs[1].invert_yaxis()
    axs[1].axvline(0, lw=0.8, color=INK)
    axs[1].set_xlabel("Mean midpoint work (K² per interval)")
    axs[1].legend(loc="lower left", bbox_to_anchor=(0, 1), ncol=2)
    finish(fig, "07_covariance")
    fig, axs = panels(
        "08   Vertical representation  |  reference cuts vs geometric storage"
    )
    lines(
        axs[0],
        time,
        [(name, s.T_regional.values[1:]) for name, s in zip(NAMES, series)],
        "End anomaly (K)",
    )
    lines(
        axs[1],
        time,
        [
            ("Physical minus fractional", d.physical_adjustment.values @ a),
            ("Spatial RMS", np.sqrt(d.physical_adjustment.values**2 @ a)),
            (
                "Surface-following minus fractional",
                d.surface_following_adjustment.values @ a,
            ),
        ],
        "W m⁻²",
    )
    finish(fig, "08_cuts")
    fig, axs = panels("09   Corrections  |  regional temperature increments", 3)
    for ax, k, label in zip(
        axs, [-1, -2, -3], ["Calendar", "Moving volume", "Heat residual"]
    ):
        lines(ax, time, [(label, v[:, k])], "K per interval")
        ax.ticklabel_format(axis="y", style="sci", scilimits=(-2, 2))
    finish(fig, "09_corrections")


if __name__ == "__main__":
    figures(OUT / "final")
