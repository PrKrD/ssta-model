"""A06 matched evidence plates; thresholds are not error estimates."""

import csv

import matplotlib.pyplot as plt
import numpy as np
from a06 import D, read
from assess_a06 import get, index
from plot_a05b import C, bars, plate


def save(fig, key):
    for suffix, dpi in [("pdf", 190), ("png", 185), ("proof.png", 55)]:
        fig.savefig(D / "figures" / (key + "." + suffix), dpi=dpi)
    plt.close(fig)


def maps(v, key, title, options):
    f, axes = plt.subplots(2, 2, figsize=(12, 6.6), layout="constrained")
    f.suptitle(title, weight="bold", color=C[0], fontsize=15)
    for a, (k, label, limit, pal) in zip(axes.flat, options, strict=True):
        u = v[k]
        cm = plt.get_cmap(pal).copy()
        if k.endswith("gap"):
            cm.set_under("#00bcd4")
            u = np.where(u < 0, -1, np.sqrt(np.maximum(0, u)))
        grid = np.full((145, 360), np.nan)
        grid[(v["lat"] + 64.5).astype(int), (v["lon"] + 179.5).astype(int)] = u
        a.set_facecolor("#e4e9ed")
        m = a.imshow(
            grid,
            origin="lower",
            extent=(-180, 180, -65, 80),
            vmin=0,
            vmax=limit,
            cmap=cm,
            interpolation="nearest",
        )
        a.set(title=label, xticks=[-150, -75, 0, 75, 150], yticks=[-60, -30, 0, 30, 60])
        f.colorbar(m, ax=a, shrink=0.83, extend="max")
    save(f, key)


def main():
    assert read(D / "decision.json")["outcome"] == "A"
    (D / "figures").mkdir(exist_ok=True)
    data = index()
    v = np.load(D / "maps.npz")
    f, (a, b) = plate("RG 2019   /   from mapped fields to a fixed-layer comparison")
    for ax, title, items in [
        (
            a,
            "Known processing",
            [
                "01    Monthly 1° T and SP  •  58 pressures",
                "02    Restore means, convert to θ at 0 dbar",
                "03    Integrate to each native winter H",
                "04    Combine by wet volume, then subtract climatology",
                "05    Match 22,052 cells; score by wet area",
            ],
        ),
        (
            b,
            "What the evidence supports",
            [
                "Documented   /   sparse early array, smoothing",
                "Unavailable   /   local counts, QC, error covariance",
                "Tested   /   vertical, calendar and support choices",
                "Conditional   /   error needed, not measured error",
                "Outcome A   /   weak local and fast variability persists",
            ],
        ),
    ]:
        ax.axis("off")
        ax.set_title(title, color=C[0])
        for i, s in enumerate(items):
            ax.text(
                0.02,
                0.88 - 0.19 * i,
                s,
                transform=ax.transAxes,
                color=C[1] if i in (1, 3) and ax == b else C[0],
                fontsize=11,
                bbox=dict(facecolor="#edf3f6", edgecolor="none", pad=8),
            )
    save(f, "chain")
    maps(
        v,
        "support",
        "Common support   /   degrees east and north • grey outside comparison",
        [
            (
                "coverage",
                "Active fraction of footprint • not float density",
                1,
                "viridis",
            ),
            ("H", "Effective winter thickness (m)", 350, "viridis"),
            ("levels", "Required mapped pressures (count)", 50, "cividis"),
            ("B_coarse", "B window • coarsening anomaly RMS (K)", 0.035, "magma"),
        ],
    )
    maps(
        v,
        "thresholds",
        "Local break-even   /   cyan: model exceeds Argo • grey: no match",
        [
            ("B_obs", "Argo • B window variance (K²)", 0.65, "viridis"),
            ("B_model", "B0 endpoint variance (K²)", 0.65, "viridis"),
            ("B_gap", "B0 • required uncorrelated RMS (K)", 0.85, "magma"),
            ("L_gap", "L0 • required uncorrelated RMS (K)", 0.85, "magma"),
        ],
    )

    def vals(p, keys, **kw):
        return [100 * get(data, p, k, **kw) for k in keys]

    periods = {"B0": "B", "L0": "L", "Q proxy": "Q120"}
    f, (a, b) = plate("Spatial averaging   /   variance retention by scale")
    bars(
        a,
        ["1°", "2°", "4°", "8°", "Mean"],
        {n: vals(p, ["local", "2", "4", "8", "regional"]) for n, p in periods.items()},
        "Remaining fields",
        "Model / Argo variance (%)",
    )
    bars(
        b,
        ["1–2°", "2–4°", "1–4°", "4–8°"],
        {n: vals(p, ["1-2", "2-4", "1-4", "4-8"]) for n, p in periods.items()},
        "Contrasts removed by averaging",
        "Model / Argo variance (%)",
    )
    save(f, "scale")
    f, (a, b) = plate("Sensitivity   /   processing differences are not error bars")
    with (D / "sensitivity.csv").open() as fp:
        sens = {
            (z["group"], z["method"]): 1000 * float(z["rms"])
            for z in csv.DictReader(fp)
            if z["period"] == "B" and z["season"] == "all"
        }
    groups = ["Global", "H_lt50", "H_50_150", "H_ge150"]
    bars(
        a,
        ["All", "<50", "50–150", "≥150"],
        {m: [sens[g, m] for g in groups] for m in ["shallow", "coarse", "source"]},
        "B window • winter thickness (m)",
        "Anomaly RMS change (mK)",
    )
    bars(
        b,
        ["Original", "Refit", "2008+ ref", "3-month"],
        {
            n: [
                100 * get(data, p, method=m, band="subannual")
                for m in ["primary", "refit", "climate08", "box3"]
            ]
            for n, p in list(periods.items())[:2]
        },
        "Fast local power • last pair filtered",
        "Model / Argo variance (%)",
    )
    save(f, "processing")
    f, (a, b) = plate(
        "North Atlantic   /   mean agreement does not extend to departures"
    )
    keys = ["local", "regional", "departure"]
    bars(
        a,
        ["Local", "Mean", "Departure"],
        {
            n: [get(data, "Q120", k, m, field=field) for k in keys]
            for n, m, field in [
                ("Argo", "primary", "obs"),
                ("B proxy", "primary", "model"),
                ("ECCO mean", "E_mean", "model"),
            ]
        },
        "120 matches • shared calendar fit",
        "Variance (K²)",
    )
    bars(
        b,
        ["Local", "Mean", "Departure"],
        {
            n: vals(p, keys, method=m)
            for n, p, m in [
                ("Proxy", "Q120", "primary"),
                ("Endpoint", "Q120", "B0"),
                ("Complete proxy", "Q90", "primary"),
                ("ECCO mean", "Q120", "E_mean"),
            ]
        },
        "Support and time operator",
        "Variance relative to Argo (%)",
    )
    save(f, "north")
    f, (a, b) = plate("Geography   /   historical endpoints on identical wet support")
    for ax, names, group, title in [
        (
            a,
            ["North", "South", "Interior", "Partial"],
            ["North", "South", "fully_supported_interior", "Global_partial"],
            "Composition",
        ),
        (
            b,
            ["Stream", "Extension", "Kuroshio", "Agulhas"],
            ["Gulf_Stream", "Extension", "Kuroshio", "Agulhas"],
            "Current systems",
        ),
    ]:
        bars(
            ax,
            names,
            {
                label: [100 * get(data, p, k, g=g) for g in group]
                for label, p, k in [
                    ("B local", "B", "local"),
                    ("L local", "L", "local"),
                    ("B contrast 1–4°", "B", "1-4"),
                ]
            },
            title,
            "Model / Argo variance (%)",
        )
    save(f, "regions")
    f, (a, b) = plate(
        "Equal variance hypothesis   /   no matching error estimates supplied"
    )
    for ax, p, title in [(a, "B", "B0 endpoints"), (b, "Q120", "North Atlantic proxy")]:
        bars(
            ax,
            ["Local", "Mean", "Departure", "1–4°", "Fast local"],
            {
                n: [get(data, p, k, field=field) for k in keys + ["1-4"]]
                + [get(data, p, band="subannual", field=field)]
                for n, field in [
                    ("Minimum", "lower"),
                    ("Uncorrelated", "sd100"),
                    ("Actual discrepancy", "rms"),
                ]
            },
            title,
            "Transformed RMS (K)",
        )
    save(f, "required")


if __name__ == "__main__":
    main()
