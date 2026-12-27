"""Offline publication panels and tidy extracts of A03 numerical records."""

import argparse
import csv
from pathlib import Path

import matplotlib as mpl
import matplotlib.pyplot as plt
import numpy as np
import xarray as xr
from a03 import BASE, Q, read

from ssta_model.analysis import ecco_comparison as q
from ssta_model.data.prepare import checksum

NAVY = "#15364b"
TEAL = "#007f7c"
RUST = "#c45032"
GOLD = "#d99424"
COLORS = [NAVY, TEAL, RUST, GOLD]
S = ["1°", "2°", "4°", "8°", "Mean"]
BANDS = ["longer_than7yr", "1to7yr", "subannual"]
NAMES = [">7 yr", "1–7 yr", "<1 yr"]


def panel(title, n=2, rows=1, height=4):
    fig, axes = plt.subplots(
        rows, n, figsize=(11, height), layout="constrained", squeeze=False
    )
    fig.suptitle(title, fontsize=15, fontweight="bold", color=NAVY)
    return fig, axes.ravel()


def matrix(ax, x, y, v, title, lo=0, hi=1.2, cmap="YlGnBu", decimals=2):
    v = np.array(v, float)
    im = ax.imshow(v, aspect="auto", cmap=cmap, vmin=lo, vmax=hi)
    ax.set_xticks(range(len(x)), x)
    ax.set_yticks(range(len(y)), y)
    ax.set_title(title)
    for (i, j), val in np.ndenumerate(v):
        rgb = im.cmap(im.norm(val))[:3]
        ax.text(
            j,
            i,
            f"{val:.{decimals}f}" if np.isfinite(val) else "—",
            ha="center",
            va="center",
            color="white" if np.mean(rgb) < 0.48 and np.isfinite(val) else NAVY,
            fontsize=8,
        )


def tables(data, out):
    with (out / "scales.csv").open("x") as f, (out / "bands.csv").open("x") as g:
        w = csv.writer(f)
        b = csv.writer(g)
        w.writerow(
            "support origin scale pair cells groups Kish area_m2 H50_m wet_fraction km50 VL VR VD refL refR refD retentionL retentionR retentionD gap_shareD rD skill crmseL crmseR cell_r pattern_r lag1 lag12".split()
        )
        b.writerow(
            "support origin scale pair period bins obsL obsR obsD modelL modelR modelD retentionL retentionR retentionD gapL gapR gapD share_total share_contrast gap_removed_next".split()
        )
        for key, d in data.items():
            for kind in ["primary", "shift"]:
                levels = list(d[kind].items())
                for j, (scale, level) in enumerate(levels):
                    for name, v in level["pairs"].items():
                        k = name.split("-")[0]
                        lag = level["fields"][k]["lag"]
                        prefix = [key, kind, scale, name]
                        w.writerow(
                            prefix
                            + [
                                d["cells"],
                                level["count"],
                                level["effective"],
                                d["area"],
                                d["depth"][2],
                                d["coverage"],
                                level["km"][2],
                                *v["model"],
                                *v["reference"],
                                *v["retention"],
                                v["shares"][1],
                                v["r"],
                                v["skill"],
                                *v["crmse"],
                                v["cell_r"],
                                v["pattern_r"],
                                lag["1"][0],
                                lag["12"][0],
                            ]
                        )
                        for band, z in v["band"].items():
                            if z is None:
                                continue
                            power = level["fields"][k]["band"][band]
                            ref = level["fields"][name.split("-")[1]]["band"][band]
                            removed = (
                                z["gap"][0]
                                - levels[j + 1][1]["pairs"][name]["band"][band]["gap"][
                                    0
                                ]
                                if j + 1 < len(levels)
                                else None
                            )
                            b.writerow(
                                prefix
                                + [
                                    band,
                                    len(power["bins"]),
                                    *ref["power"],
                                    *power["power"],
                                    *z["retention"],
                                    *z["gap"],
                                    z["total_gap_share"],
                                    z["contrast_share"],
                                    removed,
                                ]
                            )


def plot(folder, out):
    def get(key):
        return read(folder / (key + ".json"))

    def finish(fig, name):
        fig.savefig(out / (name + ".png"), dpi=115)
        fig.savefig(out / (name + ".pdf"))
        plt.close(fig)

    mpl.rcParams.update(
        {
            "axes.spines.right": False,
            "axes.spines.top": False,
            "axes.titlelocation": "left",
            "axes.titleweight": "bold",
            "font.size": 9,
            "axes.labelcolor": NAVY,
            "axes.titlecolor": NAVY,
            "pdf.fonttype": 42,
        }
    )
    data = {p.stem[:-2]: get(p.stem[:-2]) for p in sorted(folder.glob("*_0.npz"))}
    tables(data, out)
    m = xr.load_dataset(Q / "matched.nc").isel(cut=0)
    fig, axes = panel(
        "01   |   Fixed observational support and nested wet-area groups", 2, 2, 6
    )
    for ax, key, j in zip(
        axes, ["180_Global", "Q120", "Q120", "Q120"], [0, 0, 1, 3], strict=True
    ):
        with np.load(folder / (key + "_0.npz")) as d:
            lat, lon, ids = d["lat"], d["lon"], d["labels"][j]
            if key == "180_Global":
                ax.scatter(lon, lat, s=1, c=TEAL)
                ax.set_title("22,052 qualified 1° footprints")
            else:
                ax.set(xlim=(-45.2, -29.8), ylim=(47.9, 56.1))
                ax.scatter(
                    lon,
                    lat,
                    c=ids % 17 if j else m.complete.values,
                    cmap="tab20" if j else "coolwarm",
                    marker="s",
                    s=182,
                )
                ax.set_title(
                    f"Q3 · {S[j]} · {ids.max() + 1} groups · median √area {np.median(np.sqrt(np.bincount(ids, d['area']))) / 1000:.0f} km"
                )
            ax.set(xlabel="Longitude (°E)", ylabel="Latitude (°N)")
    fig.supxlabel(
        "Q3 1°: red complete, blue clipped. Coarser colours distinguish groups, not magnitudes.",
        fontsize=9,
    )
    finish(fig, "support")
    fields = q.state_inputs(m)
    fig, axes = panel(
        "02   |   Q3 spatial departures from each product’s own box mean", 3, 2, 5.7
    )
    a = m.area.values / m.area.values.sum()
    arrays = []
    for k in ["Argo", "B_mean", "E_mean"]:
        x = q.prime(fields[k], q.ALL)
        arrays.append((x - (x @ a)[:, None])[[0, 12]])
    limit = np.max(np.abs(arrays))
    for j, ax in enumerate(axes):
        z = arrays[j % 3][j // 3].reshape(8, 15)
        im = ax.imshow(
            z,
            extent=(-45, -30, 48, 56),
            origin="lower",
            cmap="RdBu_r",
            vmin=-limit,
            vmax=limit,
        )
        ax.set_title(
            ["Argo", "B0 proxy", "ECCO"][j % 3] + " · Feb " + str(2008 + j // 3)
        )
    fig.colorbar(im, ax=list(axes), shrink=0.78, label="Calendar-centred departure (K)")
    finish(fig, "maps")
    fig, (ax, bx) = panel("03   |   Amplitude and agreement are different questions")
    z = data["Q120"]["primary"]["1"]
    names = ["Argo", "B_mean", "E_mean", "B0", "control"]
    labs = ["Argo", "B0 proxy", "ECCO", "B0 end", "Control"]
    r = [z["fields"][k]["variance"][1] for k in names]
    ax.bar(labs, r, color=NAVY, label="Regional")
    ax.bar(
        labs,
        [z["fields"][k]["variance"][2] for k in names],
        bottom=r,
        color=TEAL,
        label="Departure",
    )
    ax.set(ylabel="Variance (K²)", title="Q3 · 120 footprints")
    ax.legend(frameon=False)
    for j, (metric, c, title) in enumerate(
        [("r", TEAL, "Pooled r"), ("skill", RUST, "Skill vs zero")]
    ):
        bx.bar(
            np.arange(4) + 0.32 * (j - 0.5),
            [z["pairs"][k + "-Argo"][metric] for k in names[1:]],
            width=0.31,
            color=c,
            label=title,
        )
    bx.set_xticks(range(4), labs[1:])
    bx.axhline(0, color=NAVY, lw=0.6)
    bx.legend(frameon=False)
    bx.set_title("Departures vs Argo · dimensionless")
    finish(fig, "contrast")
    fig, (ax, bx) = panel(
        "04   |   Spatial averaging changes the apparent adequacy", height=6
    )
    for color, key, k in zip(
        COLORS,
        ["Q120", "Q90", "B_Global", "180_Global"],
        ["B_mean", "B_mean", "B0", "L0"],
        strict=True,
    ):
        for kind, ls in [("primary", "-"), ("shift", ":")]:
            ax.plot(
                S,
                [
                    v["pairs"][k + "-Argo"]["retention"][0]
                    for v in data[key][kind].values()
                ],
                marker=".",
                ls=ls,
                color=color,
                label=key if ls == "-" else None,
            )
    ax.set(
        ylabel="Model / Argo variance",
        title="Solid: original bins   ·   dotted: shifted 1°",
    )
    ax.legend(frameon=False)
    keys = [k for k in data if k.startswith("180_")]
    matrix(
        bx,
        S,
        [k[4:].replace("_", " ") for k in keys],
        [
            [
                v["pairs"]["L0-Argo"]["retention"][0]
                for v in data[key]["primary"].values()
            ]
            for key in keys
        ],
        "L0 / Argo · 2004–18",
    )
    finish(fig, "scales")
    fig, (ax, bx) = panel("05   |   Monthly power • 2004–18 fixed support")
    d = data["180_Global"]
    for i, k in enumerate(["Argo", "L0", "L_control"]):
        z = d["spectrum"][k]
        p = np.array(z["local"][1:])
        # A fitted annual cycle gives arithmetic zeros, not physical notches.
        ax.loglog(
            z["f"][1:],
            np.where(p > 1e-12, p, np.nan),
            color=COLORS[i],
            label=k,
            marker=".",
            ms=3,
        )
        bx.bar(
            np.arange(3) + 0.25 * (i - 1),
            [d["primary"]["1"]["fields"][k]["band"][b]["power"][0] for b in BANDS],
            width=0.24,
            color=COLORS[i],
            label=k,
        )
    for x in [1 / 7, 1]:
        ax.axvline(x, color="grey", ls=":")
    ax.legend(frameon=False)
    ax.set(
        title="One-sided boxcar · DC omitted",
        xlabel="Cycles per nominal year",
        ylabel="Area-mean variance per bin (K²)",
    )
    bx.set_xticks(range(3), NAMES)
    bx.set(title="Integrated bands · 2 / 13 / 75 bins", ylabel="Variance (K²)")
    fig.supxlabel(
        "Gaps: fitted Argo calendar harmonics below 10⁻¹² K². Band sums include every positive bin.",
        fontsize=9,
    )
    finish(fig, "power")
    fig, axes = panel("06   |   Joint spatial and temporal diagnosis", 3, 2, 6.6)
    for j, key in enumerate(["180_Global", "180_H_ge150", "Q120"]):
        model = "B_mean" if j == 2 else "L0"
        for i, k in enumerate(["retention", "gap"]):
            values = [
                [
                    v["pairs"][model + "-Argo"]["band"][b][k][0]
                    if v["pairs"][model + "-Argo"]["band"][b]
                    else np.nan
                    for b in BANDS
                ]
                for v in data[key]["primary"].values()
            ]
            title = ["L0 all", "L0 deep", "B0 proxy Q3"][j]
            if not i:
                matrix(axes[j], NAMES, S, values, title + " · model / Argo")
            else:
                matrix(
                    axes[j + 3],
                    NAMES,
                    S,
                    values,
                    "Argo − model (K²)",
                    -0.25,
                    0.25,
                    "RdBu_r",
                    3,
                )
    fig.supxlabel(
        "Mean = terminal regional statistic, not a connected pixel. Dashes: no Fourier bin.",
        fontsize=9,
    )
    finish(fig, "joint")
    fig, (ax, bx) = panel(
        "07   |   Removing transport does not uniformly restore contrasts"
    )
    for a, key, models in [
        (ax, "Q120", ["B0", "control"]),
        (bx, "180_Global", ["L0", "L_control"]),
    ]:
        for i, k in enumerate(["Argo", *models]):
            v = data[key]["primary"]["1"]["fields"][k]["variance"]
            a.bar(
                np.arange(3) + (i - 1) * 0.25, v, width=0.24, label=k, color=COLORS[i]
            )
        a.set_xticks(range(3), ["Local", "Regional", "Departure"])
        a.set(title=key + " · model endpoints", ylabel="Variance (K²)")
        a.legend(frameon=False)
    finish(fig, "transport")
    fig, (ax, bx) = panel("08   |   Sampling and reference sensitivity")
    qrows = [
        z["pairs"][k + "-Argo"]
        for z, k in [
            (data["Q120"]["primary"]["1"], j)
            for j in ["B_mean", "trapezoid", "B0", "E_mean", "ECCO"]
        ]
        + [(get("Q120_historical"), "B_mean")]
    ]
    matrix(
        ax,
        ["Local", "Regional", "Contrast"],
        ["B0 proxy", "Two ends", "B0 end", "ECCO mean", "ECCO end", "B0 historical"],
        [z["retention"] for z in qrows],
        "Q3 · variance retention",
        hi=1.4,
    )
    t = data["180_Global"]
    rows = [t["primary"]["1"], *t["filters"].values()]
    matrix(
        bx,
        NAMES,
        ["Mean only", *t["filters"]],
        [
            [z["pairs"]["L0-Argo"]["band"][b]["retention"][0] for b in BANDS]
            for z in rows
        ],
        "L0 · band retention",
        hi=1.4,
    )
    finish(fig, "sampling")
    fig, (ax, bx) = panel("09   |   Joint year sensitivity • Q3 B0 proxy")
    for j, k in enumerate(["Q120", "Q90"]):
        t = get(k + "_draws")["refit"]
        ax.plot(
            np.arange(5) + 2008,
            [row["B_mean"]["shares"][1] for row in t["omit"]],
            "o-",
            label=k,
            color=COLORS[j],
        )
        for h, width in enumerate(["1", "2"]):
            z = t[width]["B_mean"]["skill"]["range"]
            bx.plot([z[1], z[3]], [j * 2 + h] * 2, color=COLORS[j], lw=3)
            bx.plot(z[2], j * 2 + h, "o", color=COLORS[j])
    ax.axhline(0.5, ls="--", color=RUST)
    ax.set_xticks(np.arange(5) + 2008)
    ax.set(
        title="Contrast share of gap · dashed H1 rule",
        xlabel="Omitted February–January year starting",
        ylabel="Signed share",
    )
    ax.legend(frameon=False)
    bx.axvline(0, ls="--", color=RUST)
    bx.set_yticks(range(4), ["120 · 1 yr", "120 · 2 yr", "90 · 1 yr", "90 · 2 yr"])
    bx.set(
        title="Refitted skill · 2.5 / 50 / 97.5 percentiles",
        xlabel="Skill vs zero departure · descriptive draws",
    )
    finish(fig, "uncertainty")
    keys = [
        "Q120",
        "Q90",
        "B_Global",
        "180_Global",
        "132_Global",
        "180_H_ge150",
        "180_Gulf_Stream",
        "180_Kuroshio",
    ]
    values = []
    for k in keys:
        model = "B_mean" if k.startswith("Q") else "B0" if k.startswith("B") else "L0"
        z = data[k]["primary"]["1"]["pairs"][model + "-Argo"]
        values.append([*z["retention"], z["r"], z["skill"]])
    fig, (ax, bx) = panel(
        "10   |   Scale-dependent adequacy • amplitudes are not explained variance"
    )
    labels = [
        "Q3 proxy · 120",
        "Q3 proxy · 90",
        "B0 · all",
        "L0 · 15 yr",
        "L0 · 11 yr",
        "L0 · deep",
        "L0 · Gulf Stream",
        "L0 · Kuroshio",
    ]
    matrix(
        ax,
        ["Local", "Regional", "Departure"],
        labels,
        np.array(values)[:, :3],
        "Model / Argo variance",
        hi=1,
    )
    matrix(
        bx,
        ["Pooled r", "Skill vs zero"],
        labels,
        np.array(values)[:, 3:],
        "Historical departure agreement",
        -0.4,
        0.4,
        "RdBu_r",
        3,
    )
    finish(fig, "summary")


if __name__ == "__main__":
    parser = argparse.ArgumentParser()
    parser.add_argument("name")
    arg = parser.parse_args().name
    if not arg.isidentifier():
        raise ValueError("Fresh name required")
    root = BASE / "primary"
    for k, v in read(root / "receipt.json")["files"].items():
        assert checksum(Path(k)) == v
    dest = BASE / arg
    dest.mkdir()
    plot(root, dest)
