"""A04a publication panels and flat exports from verified synthetic records."""

import csv
import json
from pathlib import Path

import matplotlib.pyplot as plt
import numpy as np
from a04a import BASE

from ssta_model.analysis.attenuation import AUDIT
from ssta_model.data.prepare import checksum

ROOT = BASE / "verified"
W = [80, 160, 320, 640, 1280, 2560]
DX = [80, 40, 20, 10]
C = ["#153957", "#007d79", "#ca542d", "#8360a7", "#a3740a", "#666666"]


def export(out, name, rows):
    with (out / (name + ".csv")).open("x") as f:
        writer = csv.DictWriter(
            f, fieldnames=sorted(set().union(*(row.keys() for row in rows)))
        )
        writer.writeheader()
        writer.writerows(rows)


def panel(title, n=2):
    fig, axes = plt.subplots(1, n, figsize=(11, 3.8), layout="constrained")
    fig.suptitle(title, fontsize=15, color=C[0], weight="bold")
    return fig, axes


def finish(fig, out, name):
    for ext in ["png", "pdf"]:
        fig.savefig(out / (name + "." + ext), dpi=155)
    plt.close(fig)


def curve(ax, x, y, label, color):
    ax.plot(x, y, "o-", ms=4, color=color, label=label)


def wavelength(ax, y):
    ax.set(xscale="log", xlabel="Wavelength (km)", ylabel=y)
    ax.set_xticks(W, labels=W)
    ax.minorticks_off()


def plot(out):
    for p, v in json.loads((ROOT / "receipt.json").read_bytes())["files"].items():
        assert checksum(Path(p)) == v
    out.mkdir()
    modes, patches = (
        [json.loads(s) for s in (ROOT / (key + ".jsonl")).read_text().splitlines()]
        for key in ["modes", "patches"]
    )
    audit = json.loads((ROOT / "audit.json").read_bytes())
    export(out, "audit", audit)
    export(out, "modes", modes)
    export(
        out,
        "patches",
        patches + json.loads((BASE / "final/extra.json").read_bytes()),
    )
    index = {
        (r["dx"], r["wave"], r["u"], r["days"], r["kappa"], r["h"], r["order"]): r
        for r in modes
    }

    def m(dx, w, u=0.1, days=30, k=0, h=12):
        return index[dx, w, u, days, k, h, "ABA"]

    plt.rcParams.update(
        {
            "axes.spines.top": False,
            "axes.spines.right": False,
            "axes.titleweight": "bold",
            "axes.labelcolor": C[0],
            "legend.frameon": False,
            "legend.fontsize": 8,
            "font.size": 9,
        }
    )
    fig, (ax, bx) = panel(
        "01   |   Audit reproduction and finite-volume attenuation  ·  30 days east at 0.1 m/s"
    )
    for i, (dx, h) in enumerate([(40, 6), (40, 3), (20, 6), (10, 6)]):
        y = [
            r["retention"]
            for r in audit
            if r["dx"] == dx and r["h"] == h and r["backend"] == "C"
        ]
        curve(ax, W[1:5], y, f"{dx} km / {h} h", C[i])
        ax.scatter(W[1:5], AUDIT[:, i], s=65, edgecolors=C[i], facecolors="none")
    ax.set(
        title="Point samples · open rings = published",
        xlabel="Wavelength (km)",
        ylabel="Variance retained",
        xscale="log",
        yscale="log",
    )
    ax.set_xticks(W[1:5], labels=W[1:5])
    ax.minorticks_off()
    ax.legend()
    for i, dx in enumerate(DX):
        waves = [w for w in W if w >= 4 * dx]
        curve(
            bx,
            np.array(waves) / dx,
            [m(dx, w)["retention"] for w in waves],
            f"{dx} km",
            C[i],
        )
    bx.set(
        title="Cell means · fixed physical duration",
        xscale="log",
        xlabel="Cells per wavelength",
        ylabel="Variance retained",
        ylim=(-0.04, 1.05),
    )
    bx.set_xticks([4, 8, 16, 32, 64, 128, 256], labels=[4, 8, 16, 32, 64, 128, 256])
    bx.minorticks_off()
    bx.legend()
    finish(fig, out, "audit")
    fig, (ax, bx) = panel(
        "02   |   Pure transport  ·  finite-volume waves, 30 days east at 0.1 m/s"
    )
    for i, dx in enumerate(DX):
        waves = [w for w in W if w >= 4 * dx]
        for a, key in [(ax, "retention"), (bx, "equivalent")]:
            curve(
                a, waves, [m(dx, w).get(key, np.nan) for w in waves], f"{dx} km", C[i]
            )
    wavelength(ax, "Variance retained")
    wavelength(bx, "Equivalent κ (m²/s)")
    bx.set_yscale("log")
    bx.axhline(1000, ls=":", color="gray", label="Physical κ for comparison")
    ax.set_title("Total, including redistributed power")
    bx.set_title("Mode diagnostic, not a coefficient fit")
    ax.legend()
    bx.legend()
    finish(fig, out, "waves")
    fig, (ax, bx) = panel(
        "03   |   Exposure to translation  ·  40 km cells, no diffusion"
    )
    speeds = [0, 0.01, 0.05, 0.1, 0.25, 0.5]
    for i, u in enumerate(speeds):
        days = [1, 7, 30, 90]
        curve(
            ax, days, [m(40, 320, u, t)["retention"] for t in days], f"{u:g} m/s", C[i]
        )
    ax.set(title="320 km wave", xlabel="Elapsed days", ylabel="Variance retained")
    ax.legend(ncol=3, loc="upper center", bbox_to_anchor=(0.5, -0.17))
    arr = np.array([[1 - m(40, w, u)["retention"] for w in W[1:]] for u in speeds])
    bx.imshow(arr, vmin=0, vmax=1, cmap="YlOrRd", aspect="auto")
    bx.set_xticks(range(5), labels=W[1:])
    bx.set_yticks(range(6), labels=speeds)
    bx.set(
        title="30-day numerical variance loss (%)",
        xlabel="Wavelength (km)",
        ylabel="Eastward speed (m/s)",
    )
    for (i, j), val in np.ndenumerate(arr):
        bx.text(
            j,
            i,
            f"{100 * val:.1f}",
            ha="center",
            va="center",
            color="white" if val > 0.65 else "black",
        )
    finish(fig, out, "exposure")
    fig, (ax, bx) = panel(
        "04   |   Refinement and phase  ·  30 days east at 0.1 m/s, no diffusion"
    )
    for i, dx in enumerate(DX):
        rows = [m(dx, 320, h=h) for h in [12, 6, 3]]
        curve(
            ax,
            [r["dt"] / 3600 for r in rows],
            [r["retention"] for r in rows],
            f"{dx} km",
            C[i],
        )
    ax.set(
        title="320 km · overlapping steps coincide",
        xlabel="Actual RK step (h)",
        ylabel="Variance retained",
    )
    ax.legend(ncol=2, loc="center right", bbox_to_anchor=(1, 0.68))
    rows = [m(40, w) for w in W[1:]]
    ax2 = bx.twinx()
    bx.bar(np.arange(5), [100 * r["harmonics"] for r in rows], color=C[1], alpha=0.6)
    curve(ax2, np.arange(5), [np.degrees(r["phase"]) for r in rows], "Phase", C[2])
    bx.set_xticks(range(5), labels=W[1:])
    bx.set(
        title="40 km · numerical minus exact phase",
        xlabel="Wavelength (km)",
        ylabel="Other modes (% initial power)",
    )
    ax2.set_ylabel("Phase error (°)", color=C[2])
    finish(fig, out, "refinement")
    fig, (ax, bx) = panel(
        "05   |   Physical diffusion versus split evolution  ·  40 km, 30 days, κ = 1,000 m²/s"
    )
    for a, title in [(ax, "Pure diffusion"), (bx, "East 0.1 m/s + diffusion")]:
        waves = W[1:]
        b = [m(40, w, 0, k=1000) for w in waves]
        curve(a, waves, [r["physical"] for r in b], "Continuum", C[0])
        if a == ax:
            curve(a, waves, [r["semi"] for r in b], "Spatial symbol", C[2])
            a.scatter(
                waves,
                [r["retention"] for r in b],
                facecolors="none",
                edgecolors=C[1],
                s=72,
                label="CN solver",
            )
        else:
            curve(a, waves, [m(40, w, k=1000)["retention"] for w in waves], "ABA", C[1])
            a.scatter(
                waves,
                [
                    m(40, w)["retention"] * r["retention"]
                    for w, r in zip(waves, b, strict=True)
                ],
                marker="x",
                color=C[2],
                label="Isolated product",
            )
        a.set(title=title, yscale="log")
        wavelength(a, "Variance retained")
        a.legend()
    finish(fig, out, "diffusion")

    def fields(name, k):
        i = next(
            i
            for i, r in enumerate(patches)
            if r["name"] == name and r["dx"] == 40 and r["kappa"] == k and r["h"] == 12
        )
        return np.load(ROOT / f"patch{i}.npz")["fields"]

    fig, axes = panel("06   |   Profile distortion  ·  40 km, 30 days, oblique flow")
    for ax, name in zip(axes, ["gaussian", "narrow"], strict=True):
        for i, k in enumerate([0, 1000]):
            _, t, ref = fields(name, k)
            j = ref.max(1).argmax()
            x = np.arange(20, 960, 40)
            ax.plot(x, ref[j], "--", color=C[i], label=f"Exact κ={k}")
            ax.plot(x, t[j], color=C[i], label=f"ABA κ={k}")
        ax.set(
            title=name.capitalize() + " · section through exact peak row",
            xlabel="East (km)",
            ylabel="Temperature (K)",
        )
        ax.legend()
    finish(fig, out, "profiles")
    fig, axes = panel(
        "07   |   Oblique wave after 30 days  ·  40 km cells, no diffusion", 3
    )
    _, t, ref = fields("smooth", 0)
    for ax, z, title in zip(
        axes,
        [ref, t, t - ref],
        ["Exact (K)", "Numerical (K)", "Signed difference (K)"],
        strict=True,
    ):
        lim = 0.2 if ax == axes[2] else 1
        im = ax.imshow(z, extent=(0, 960, 960, 0), cmap="RdBu_r", vmin=-lim, vmax=lim)
        ax.set(title=title, xlabel="East (km)", ylabel="South (km)")
        fig.colorbar(im, ax=ax, shrink=0.72)
    finish(fig, out, "oblique")
    fig, axes = panel(
        "08   |   Common 80 km footprints  ·  30 days, outer interval 1.5 h"
    )
    extra = json.loads((BASE / "final/extra.json").read_bytes())
    for ax, name in zip(axes, ["smooth", "narrow"], strict=True):
        for i, k in enumerate([0, 1000]):
            rows = [r for r in extra if r["name"] == name and r["kappa"] == k]
            curve(ax, [40, 20, 10], [r["common"] for r in rows], f"κ={k} m²/s", C[i])
            ax.axhline(rows[0]["common_exact"], color=C[i], ls="--", label="Exact")
        ax.set(
            title=name.capitalize(),
            xlabel="Grid spacing (km)",
            ylabel="Contrast power (K²)",
            xticks=[40, 20, 10],
        )
        ax.invert_xaxis()
        ax.legend(ncol=2, loc="center")
    finish(fig, out, "footprints")
    fig, (ax, bx) = panel(
        "09   |   Temperature half-square  ·  40 km, 30 days east at 0.1 m/s"
    )
    for a, k in [(ax, 0), (bx, 1000)]:
        keys = ["E1", "E2", "CN", "remainder", "dE"]
        for i, w in enumerate([160, 320, 640]):
            a.bar(
                np.arange(5) + 0.23 * (i - 1),
                [m(40, w, k=k)[z] for z in keys],
                0.23,
                label=f"{w} km",
                color=C[i],
            )
        a.set_xticks(range(5), labels=["RK 1", "RK 2", "CN", "Remainder", "Net"])
        a.set(title=f"κ = {k} m²/s", ylabel="Work per volume (K²)", ylim=(-0.26, 0.018))
        a.axhline(0, color="gray", lw=0.6)
        a.legend()
    finish(fig, out, "budget")


if __name__ == "__main__":
    plot(BASE / "atlas")
