"""Publication panels from compact A04b ledgers; no simulation entry points."""

import argparse
import csv

import matplotlib.pyplot as plt
import numpy as np
from a04b import BASE
from matplotlib.patches import Rectangle

from ssta_model.analysis import connectivity_pair as p

NAVY = "#143956"
TEAL = "#00857e"
RUST = "#c25733"
GOLD = "#a17415"
COLORS = [NAVY, TEAL, RUST, GOLD]


def read(name):
    with (BASE / (name + ".csv")).open() as f:
        return list(csv.DictReader(f))


def figure(title, n=2, rows=1):
    fig, ax = plt.subplots(
        rows, n, figsize=(11, 4 * rows), layout="constrained", squeeze=False
    )
    fig.suptitle(title, fontsize=15, weight="bold", color=NAVY)
    return fig, ax.ravel()


def plot(out):
    out.mkdir()

    def save(fig, name):
        for ext in ["png", "pdf"]:
            fig.savefig(out / (name + "." + ext), dpi=170)
        plt.close(fig)

    plt.rcParams.update(
        {
            "axes.spines.top": False,
            "axes.spines.right": False,
            "legend.frameon": False,
            "axes.titleweight": "bold",
            "font.size": 9,
        }
    )
    rates = {
        r["region"]: r
        for r in read("summary/rates")
        if r["hemisphere"] == "both" and r["window"] == "all"
    }

    def val(k, metric):
        return float(rates[k][metric])

    fig, axes = figure(
        "01   |   Native transport environment and historical exposure", rows=2
    )
    for h in ["north", "south"]:
        with (
            np.load(BASE / f"fixed/{h}_geometry.npz") as z,
            np.load(BASE / f"fixed/{h}_maps.npz") as y,
        ):
            ids = z["donor"]

            def bins(value):
                return np.bincount(ids, value, minlength=z["lat"].size)

            count = bins(None)
            flux = bins(z["abs_flux"])
            data = [
                z["dx_m"] / 1000,
                bins(z["speed"] * z["abs_flux"]) / np.maximum(flux, 1e-12),
                bins(y["frequency"]) / np.maximum(count, 1) / 60 * 100,
                bins(y["work"]) / np.maximum(z["area"], 1) * 1e9,
            ]
            for ax, x, lim, cmap, title in zip(
                axes,
                data,
                [(0, 56), (0, 0.3), (0, 70), (-20, 20)],
                ["viridis", "magma", "viridis", "RdBu_r"],
                [
                    "Zonal spacing (km)",
                    "Transport-weighted face proxy (m/s)",
                    "Limited donor faces (%)",
                    "Mean MC work / area (10⁻⁹ K² m/s)",
                ],
                strict=True,
            ):
                keep = (count > 0) & np.isfinite(x)
                im = ax.scatter(
                    (z["lon"].ravel()[keep] + 180) % 360 - 180,
                    z["lat"].ravel()[keep],
                    c=x[keep],
                    marker="s",
                    s=1.3,
                    linewidths=0,
                    cmap=cmap,
                    vmin=lim[0],
                    vmax=lim[1],
                    rasterized=True,
                )
                ax.set(
                    title=title,
                    xlabel="Longitude (°E)",
                    ylabel="Latitude (°N)",
                    xlim=(-180, 180),
                    ylim=(-90, 90),
                )
                if h == "south":
                    fig.colorbar(im, ax=ax, shrink=0.8, extend="both")
    save(fig, "maps")
    fig, (ax, bx) = figure(
        "02   |   Fixed endpoints  ·  60-month mean work rates and concentration"
    )
    keys = ["mc", "diffusion", "basal", "damping", "atmosphere", "ekman"]
    labels = [
        "MC residual",
        "Physical diffusion",
        "Paired basal",
        "Surface damping",
        "Atmosphere",
        "Ekman",
    ]
    y = np.array([val("all", k) / 1e6 for k in keys])
    ax.barh(labels, y, color=np.where(y < 0, NAVY, RUST))
    ax.axvline(0, color="gray", lw=0.8)
    ax.set(
        title="Both hemispheres · signed terms",
        xlabel="10⁶ K² m³/s  ·  open terms separate",
    )
    regions = [
        "all",
        "interior",
        "ge150",
        "Q120",
        "coast",
        "rapid",
        "Gulf_Stream",
        "Extension",
        "Kuroshio",
        "Agulhas",
    ]
    bx.barh(
        [r.replace("_", " ") for r in regions],
        [100 * val(r, "ratio") for r in regions],
        color=TEAL,
    )
    bx.set(
        title="Donor attribution, not regional balances",
        xlabel="Net MC sink / attributed diffusion (%)",
    )
    save(fig, "process")
    fig, (ax, bx) = figure(
        "03   |   Independent ABA replays  ·  both hemispheres, no chaining"
    )
    for i, m in enumerate(["2008-02", "2009-02"]):
        x = [p.read(BASE / f"dense/{h}_{m}.json") for h in ["north", "south"]]
        ratios = [
            sum(v["mc"] for v in group) / sum(v["diffusion"] for v in group)
            for group in zip(*x, strict=True)
        ]
        ax.plot(
            np.arange(1, len(ratios) + 1) / 2,
            100 * np.array(ratios),
            color=COLORS[i],
            label=m,
        )
        for h, seq in zip(["N", "S"], x, strict=True):
            bx.semilogy(
                np.arange(1, len(seq) + 1) / 2,
                [max(z["relative"], 1e-18) for z in seq],
                ls="-" if h == "N" else "--",
                color=COLORS[i],
                label=m + " " + h,
            )
    ax.set(
        title="Integrated half-day work",
        xlabel="Elapsed days",
        ylabel="MC sink / CN diffusion (%)",
    )
    ax.legend()
    bx.axhline(1e-10, color=RUST, ls=":", label="Gate")
    bx.set(
        title="Scaled closure residual · display floor 10⁻¹⁸",
        xlabel="Elapsed days",
        ylabel="Absolute residual / scale",
    )
    bx.legend(ncol=2, fontsize=8)
    save(fig, "dense")
    rows = read("structure/scales")
    pairs = read("structure/increments")
    fig, axes = figure(
        "04   |   Q3 spatial structure  ·  calendar refit, 120 matches", rows=2
    )
    for i, (k, label) in enumerate(
        [
            ("Argo", "Argo"),
            ("E_mean", "ECCO mean"),
            ("B_mean", "B0 proxy"),
            ("control", "Control end"),
        ]
    ):
        r = [
            v
            for v in rows
            if v["key"] == "Q120" and v["shift"] == "0" and v["field"] == k
        ]
        for ax, metric, title in zip(
            axes[:2],
            ["local", "subannual"],
            ["All frequencies", "Subannual"],
            strict=True,
        ):
            ax.plot(
                ["1°", "2°", "4°", "8°", "Mean"],
                [float(v[metric]) for v in r],
                "o-",
                label=label,
                color=COLORS[i],
            )
            ax.set(title=title, ylabel="Variance (K²)")
        for ax, axis in zip(axes[2:], ["east", "north"], strict=True):
            v = [
                a
                for a in pairs
                if a["key"] == "Q120" and a["field"] == k and a["axis"] == axis
            ]
            ax.plot(
                [float(a["km"]) for a in v],
                [np.sqrt(float(a["increment2"])) for a in v],
                "o-",
                color=COLORS[i],
                label=label,
            )
            ax.set(
                title=axis.capitalize() + "ward connected increments",
                xlabel="Mean separation (km)",
                ylabel="RMS increment (K)",
            )
    for ax in axes:
        ax.legend(ncol=2, fontsize=8)
    save(fig, "structure")
    fig, (ax, bx) = figure("05   |   Historical overlap with the synthetic screen")
    pers = read("summary/persistence")
    labels = ["4–16 cells", "Also ≥0.05 m/s", "Strongest 10%¹", "Limited ≥45 mo"]
    for i, key in enumerate(["count", "flux", "absolute"]):

        def value(mask):
            return sum(float(r[key]) for r in pers if r["mask"] == mask)

        ax.barh(
            np.arange(4) + 0.24 * (i - 1),
            [
                100 * value(k) / value("all")
                for k in ["4to16", "fast4to16", "top10", "persistent"]
            ],
            0.24,
            color=COLORS[i],
            label=["Faces", "|Transport|", "|MC work|"][i],
        )
    ax.set_yticks(range(4), labels=labels)
    ax.set(
        title="320 km benchmark · not a spectrum",
        xlabel="Share (%)   ¹ By mean absolute work in each hemisphere",
    )
    ax.legend(loc="lower center", bbox_to_anchor=(0.5, -0.35), ncol=3, fontsize=8)
    names = ["Q90", "B_Global", "B_H_ge150", "B_Gulf_Stream"]
    for i, k in enumerate(["Atmos", "Ekman", "Sum", "B0"]):
        values = []
        for name in names:
            r = [
                float(v["local"])
                for v in rows
                if v["key"] == name and v["shift"] == "0" and v["field"] == k
            ]
            values.append(100 * (1 - r[2] / r[0]))
        bx.bar(np.arange(4) + 0.19 * (i - 1.5), values, 0.19, color=COLORS[i], label=k)
    bx.set_xticks(range(4), labels=["Q90", "All", "Deep", "Gulf Stream"])
    bx.set(
        title="Fraction removed on averaging 1° → 4°",
        ylabel="Within-field power loss (%)",
    )
    bx.legend(ncol=2)
    save(fig, "overlap")
    fig, (ax, bx) = figure(
        "06   |   Preselected Q3 support  ·  proposed numerical comparison only"
    )
    with (
        np.load(BASE / "fixed/north_geometry.npz") as z,
        np.load(BASE / "fixed/north_maps.npz") as y,
    ):
        i = z["donor"]
        lon = (z["lon"].ravel() + 180) % 360 - 180
        lat = z["lat"].ravel()
        use = (lon >= -51) & (lon <= -24) & (lat >= 42) & (lat <= 62) & z["mask_all"]
        for a, v, title, cmap, lo, hi in [
            (
                ax,
                z["mask_Q90"].astype(float) + z["mask_Q120"].astype(float),
                "Contributors: 0 outside, 1 clipped only, 2 complete",
                "viridis",
                0,
                2,
            ),
            (
                bx,
                np.bincount(i, y["work"], minlength=len(lat)),
                "Mean donor MC work (K² m³/s)",
                "RdBu_r",
                -120,
                120,
            ),
        ]:
            if a == bx:
                use = use & (np.bincount(i, minlength=len(lat)) > 0)
            im = a.scatter(
                lon[use],
                lat[use],
                c=v[use],
                cmap=cmap,
                vmin=lo,
                vmax=hi,
                s=23,
                marker="s",
                linewidths=0,
            )
            a.add_patch(
                Rectangle((-45, 48), 15, 8, fill=False, edgecolor="black", lw=1.5)
            )
            a.set(title=title, xlabel="Longitude (°E)", ylabel="Latitude (°N)")
            fig.colorbar(im, ax=a, shrink=0.7)
    save(fig, "support")


if __name__ == "__main__":
    parser = argparse.ArgumentParser()
    parser.add_argument("name")
    name = parser.parse_args().name
    if not name.isidentifier():
        raise ValueError(name)
    plot(BASE / name)
