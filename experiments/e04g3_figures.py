"""Publication panels from compact E04g-3 results; no model inputs required."""

import argparse
import json
from pathlib import Path

import matplotlib.pyplot as plt
import numpy as np


def figures(data, out):
    plt.rcParams.update(
        {
            "axes.spines.right": False,
            "axes.spines.top": False,
            "font.size": 10,
            "axes.titleweight": "bold",
            "axes.titlelocation": "left",
            "axes.titlepad": 10,
        }
    )
    years = data["years"]
    rows = data["annual"]["rows"]
    iso = data["isolated"]
    colors = ["#19334d", "#008070", "#3a76bc", "#9860a1", "#ad8614", "#d55423"]
    labels = [
        "Reference",
        "Direct LU",
        "CG 1e−7",
        "3 corrections",
        "2 corrections",
        "1 correction",
    ]
    names = list(years)

    def page(title):
        f, axes = plt.subplots(2, 2, figsize=(11, 7.3), layout="constrained")
        f.suptitle(title, fontsize=15, weight="bold", color=colors[0])
        for a in axes.flat:
            a.grid(alpha=0.18)
            a.set_axisbelow(True)
        return f, axes.flat

    def save(f, name):
        f.savefig(out / ("e04g3_" + name + ".png"), dpi=155)
        plt.close(f)

    def legend(f):
        handles = [plt.Line2D([0], [0], marker="o", color=c, lw=1.5) for c in colors]
        f.legend(handles, labels, ncol=3, loc="outside lower center", frameon=False)

    f, (a, b, c, d) = page(
        "One right-hand side at a time   /   ten actual thermal systems"
    )
    systems = iso["systems"]
    for k, x in systems.items():
        if not k.startswith("L0"):
            continue
        a.semilogy(
            x["decay"],
            "o-",
            ms=4,
            label=k[3:].replace("/1", " · Feb").replace("/2", " · Mar"),
        )
    a.set(
        title="B0 residual decay · line CG",
        xlabel="Completed iterations",
        ylabel="True relative residual",
    )
    a.legend(frameon=False, fontsize=8, ncol=2)
    v = iso["rows"]
    ks = ["ref", "line", "65", "direct", "predict", "absolute", "fix3", "fix1"]
    b.barh(
        [
            "Reference",
            "CSC lines",
            "65° hybrid",
            "Direct LU",
            "Predictor",
            "Combined stop",
            "3 corrections",
            "1 correction",
        ],
        [v[k]["runtime"] * 1000 for k in ks],
        color=colors[1],
    )
    b.invert_yaxis()
    b.set(title="Median repeated solve · no setup", xlabel="Milliseconds")
    x = np.arange(4, 15)
    for ax, key, title, y in [
        (c, "maximum", "Worst state discrepancy", "Maximum |ΔT| (K)"),
        (d, "physical", "Worst independent residual", "Maximum |E| (W m⁻²)"),
    ]:
        ax.loglog(10.0**-x, [v["cg" + str(i)][key] for i in x], "o-", color=colors[2])
        ax.set(title=title, xlabel="Requested CG relative tolerance", ylabel=y)
    d.axhline(1e-6, ls="--", color=colors[-1], label="Reference limit")
    d.legend(frameon=False)
    save(f, "screen")
    f, (a, b, c, d) = page(
        "Annual comparison   /   full reporting, no scientific acceptance"
    )
    for ax, key, title in [
        (a, "linear_speed", "Linear solve speedup"),
        (b, "runtime_speed", "End-to-end speedup"),
    ]:
        front = data["annual"]["views"]["linear" if ax is a else "volume"]
        points = sorted(
            (r[key], r["volume"]) for k, r in rows.items() if front[k] == "frontier"
        )
        ax.plot(*zip(*points, strict=True), ls=":", color="#8594a4")
        for k, col in zip(names, colors, strict=True):
            ax.scatter(rows[k][key], rows[k]["volume"], c=col, s=58, zorder=3)
        ax.set_yscale("symlog", linthresh=1e-16)
        ax.set(
            title=title,
            xlabel="Speed relative to fresh CG (×)",
            ylabel="B0 volume NRMSE",
        )
        ax.set_yticks(
            [0, 1e-14, 1e-10, 1e-6, 1e-2], ["0", "10⁻¹⁴", "10⁻¹⁰", "10⁻⁶", "10⁻²"]
        )
    for k, col in zip(names, colors, strict=True):
        p = years[k]["performance"]
        c.scatter(p["wall"], p["physical"], color=col, s=58, zorder=3)
        d.scatter(p["wall"], p["rss"] / 2**30, color=col, s=58, zorder=3)
    c.axhline(1e-6, color=colors[-1], ls="--")
    c.set_yscale("log")
    c.set(
        title="Peak local flux error · dashed limit",
        xlabel="Wall time (s)",
        ylabel="Maximum |E| (W m⁻²)",
    )
    d.set(title="Process memory", xlabel="Wall time (s)", ylabel="Peak RSS (GiB)")
    legend(f)
    save(f, "frontier")
    f, (a, b, c, d) = page("Consequences   /   February 2008 to January 2009")
    for k, col in zip(names[1:], colors[1:], strict=True):
        v = years[k]
        for ax, key in [(a, "B0"), (b, "contrast")]:
            ax.semilogy(
                range(12), np.array(v["series"][key])[:, 0], "o-", color=col, ms=3
            )
        c.scatter(rows[k]["regional"], rows[k]["maximum"], color=col, s=58)
        d.scatter(
            v["performance"]["peak_monthly"],
            v["performance"]["peak_local_K"],
            color=col,
            s=58,
        )
    for ax, title in [(a, "B0 · endpoint error"), (b, "B0 minus matched control")]:
        ax.set_xticks(range(12), list("FMAMJJASONDJ"))
        ax.set(title=title, ylabel="Volume RMS (K)")
    c.set(
        xscale="log",
        yscale="log",
        title="Regional concentration",
        xlabel="Worst B0 regional volume RMS (K)",
        ylabel="Largest B0 |ΔT| (K)",
    )
    d.set(
        xscale="log",
        yscale="log",
        title="Monthly heat closure",
        xlabel="Worst fractional imbalance",
        ylabel="Peak cell residual (K)",
    )
    d.axvline(1e-8, ls="--", color=colors[-1])
    f.legend(
        [plt.Line2D([], [], marker="o", color=c) for c in colors[1:]],
        labels[1:],
        loc="outside lower center",
        ncol=3,
        frameon=False,
    )
    save(f, "consequences")
    f, ax = plt.subplots(figsize=(11, 4.2), layout="constrained")
    left = np.zeros(len(names))
    for j, (label, key) in enumerate(
        [
            ("Linear solve", "linear"),
            ("Other implicit", "implicit_except_record"),
            ("Solver record", "solver_record"),
            ("Transport", "advection_except_probe"),
            ("Observer", "advection_probe"),
            ("Cells + monitors", "cell"),
            ("Other", "other"),
        ]
    ):

        def value(p):
            t = p["parts"]
            if key == "linear":
                return p["linear"]
            if key == "implicit_except_record":
                return t[key] - p["linear"]
            if key == "cell":
                return t["cell_diagnostics"] + t["stage_monitor"]
            if key == "other":
                return p["wall"] - t["integration"] + t["coupling_other"]
            return t[key]

        width = np.array([value(years[k]["performance"]) for k in names])
        ax.barh(
            labels,
            width,
            left=left,
            color=(colors[:4] + ["#d55423", "#e8ac54", "#b1bdc8"])[j],
            label=label,
        )
        left += width
    ax.invert_yaxis()
    ax.set(
        title="Annual wall time · exclusive components",
        xlabel="Seconds including admission, audits and output",
    )
    ax.legend(loc="upper center", bbox_to_anchor=(0.5, -0.17), ncol=4, frameon=False)
    save(f, "cost")


if __name__ == "__main__":
    parser = argparse.ArgumentParser()
    parser.add_argument("results", type=Path)
    parser.add_argument("out", type=Path)
    args = parser.parse_args()
    figures(json.loads(args.results.read_bytes()), args.out)
