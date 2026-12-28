"""Vector and raster A10 plates. All work is per original calendar interval."""

import matplotlib.pyplot as plt
import numpy as np
from a10 import D, read
from assess_a10 import rows
from baseline_a10 import er

out = D / "figures"
navy, red, green, gold = "#244968", "#b94e2c", "#007d70", "#9c761b"
cases = ["raw0", "raw10", "paired0", "B0"]
names = ["Gross 0", "Gross 10", "Paired", "B0"]
colors = [navy, red, green, gold]
base = dict(cut=er.CUTS[0], support="Q120", equal=False)


def panel(title):
    fig, ax = plt.subplots(2, 2, figsize=(12, 7.8), layout="constrained")
    fig.suptitle(title, fontsize=16, color=navy, weight="bold")
    for a in ax.flat:
        a.spines[["top", "right"]].set_visible(False)
        a.set_axisbelow(True)
        a.grid(axis="y", alpha=0.22)
    return ax.flat


def save(key):
    for suffix, dpi in [(".pdf", 220), (".png", 220), ("_preview.png", 65)]:
        with (out / (key + suffix)).open("xb") as f:
            plt.savefig(f, format=suffix[-3:], dpi=dpi)
    plt.close()


def bars(a, labels, values, title, series=names, cols=colors):
    step = 0.8 / len(values)
    i = np.arange(len(labels))
    for k, data in enumerate(values):
        a.bar(
            i + step * (k - (len(values) - 1) / 2),
            data,
            step * 0.94,
            color=cols[k],
            label=series[k],
        )
    a.set_xticks(i, labels)
    a.set_title(title, fontsize=12)
    a.axhline(0, color="#45515a", lw=0.6)
    a.margins(y=0.22)
    a.legend(frameon=False, fontsize=8, ncol=len(values), loc="upper center")


def plot():
    out.mkdir()
    points = rows("points", **base, mode="all")

    def value(case, metric, scale="local"):
        return float(
            next(r for r in points if r["case"] == case and r["scale"] == scale)[metric]
        )

    a, b, c, d = panel(
        "01    Why a small volume remainder can mask large exchanges   |   Native ECCO"
    )
    z = np.load(D / (er.CUTS[0] + ".npz"))
    for ax, field, factor, title in [
        (a, "volume0", 1e6, "Volume convergence (µm/s)"),
        (b, "heat0", 1, "Gross convergence (W/m²)"),
    ]:
        y = z[field]
        ax.scatter(
            y[..., 0] * factor,
            y[..., 1] * factor,
            s=2,
            alpha=0.16,
            color=navy,
            rasterized=True,
        )
        ax.set(xlabel="Lateral", ylabel="Vertical" if ax == b else "Lower", title=title)
    s = rows(
        "sensitivity", cut=er.CUTS[0], support="native", scale="local", test="pair"
    )
    ids = [0, 1, 5, 8, 9]
    bars(
        c,
        ["Lateral", "Lower", "Surface", "Move", "Ocean"],
        [[float(s[i][k]) for i in ids] for k in ["physical", "anomaly"]],
        "RMS reassignment (K) · log scale",
        ["Physical", "Calendar anomaly"],
        [navy, green],
    )
    c.set_yscale("log")
    c.set_ylim(0.0001, 5)
    err = list(read(D / "errors.json").values())
    for i, cut in enumerate(er.CUTS):
        vals = [
            r["scaled"]
            for r in err
            if r["cut"] == cut and r["term"].startswith("paired_")
        ]
        d.scatter(
            np.arange(8) + 0.15 * (i - 1),
            np.maximum(vals, 1e-17),
            label=["Fractional", "Shallow", "Deep"][i],
            color=colors[i],
        )
    d.set_xticks(range(8), ["Lat", "Low", "HD", "VE", "VI", "Top", "SW", "Resid"])
    d.set(
        yscale="log",
        ylim=(5e-18, 2e-9),
        title="Paired shift error · zeros shown at 10⁻¹⁷",
    )
    d.axhline(1e-10, color=red, ls="--")
    d.legend(ncol=3, fontsize=8, frameon=False, loc="center")
    save("native")
    a, b, c, d = panel(
        "02    Temperature attribution   |   Fractional cut, 120 matched footprints"
    )
    table = rows("components", **base)
    for ax, scale, key in [
        (a, "local", "rms"),
        (b, "regional", "rms"),
        (c, "local", "net"),
        (d, "regional", "net"),
    ]:

        def data(case):
            pool = {
                r["term"]: float(r[key])
                for r in table
                if r["case"] == case and r["scale"] == scale
            }
            return [
                pool[k]
                for k in [
                    "horizontal_advection",
                    {"B0": "vertical_exchange", "paired0": "lower_advection"}.get(
                        case, "vertical_advection"
                    ),
                    "ocean",
                    "surface",
                ]
            ]

        bars(
            ax,
            ["Lateral", "Vertical¹", "Ocean", "Surface"],
            [data(case) for case in cases],
            scale.title() + (" RMS (K)" if key == "rms" else " midpoint work (K²)"),
        )
        if ax in [c, d]:
            ax.set_xlabel("¹ Gross vertical / paired lower / B0 exchange")
    save("partition")
    a, b, c, d = panel(
        "03    Work, initial covariance and compensation   |   Matched monthly anomalies"
    )
    for ax, scale in [(a, "local"), (b, "regional")]:
        bars(
            ax,
            ["Positive", "Negative", "Net"],
            [
                [value(k, "ocean_" + m, scale) for m in ["positive", "negative", "net"]]
                for k in cases
            ],
            scale.title() + " ocean work (K²)",
        )
    bars(
        c,
        ["Ocean start", "Midpoint", "Surface start", "Midpoint"],
        [
            [
                value(k, m)
                for m in ["ocean_start", "ocean_net", "surface_start", "surface_net"]
            ]
            for k in cases
        ],
        "Local start covariance versus work (K²)",
    )
    bars(
        d,
        ["Local", "Regional"],
        [
            [value(k, "twice_cov_fraction", level) for level in ["local", "regional"]]
            for k in cases
        ],
        "2 Cov(surface, ocean) / increment variance",
    )
    save("work")
    a, b, c, d = panel(
        "04    The first phase controls the correction test   |   Joint February years"
    )
    bars(
        a,
        ["Feb 2008", "Other Feb", "Mar–Jan"],
        [
            [
                value(k, "initial") * 1000,
                (value(k, "feb") - value(k, "initial")) * 1000,
                value(k, "rest") * 1000,
            ]
            for k in cases
        ],
        "Local correction bound (10⁻³ K² per interval)",
    )
    ref = rows("ranges", **base, case="paired0", scale="local")
    for ax, metric, title in [
        (b, "margin_ocean_positive", "Positive ocean margin (K²)"),
        (c, "margin_ocean_negative_rate", "Normalized removal margin (day⁻¹)"),
    ]:
        ax.axvline(0, lw=1, color=navy)
        for i, (fixed, width) in enumerate(
            [(False, 1), (False, 2), (True, 1), (True, 2)]
        ):
            r = next(
                r
                for r in ref
                if r["metric"] == metric
                and r["fixed"] == str(fixed)
                and r["width"] == str(width)
            )
            ax.plot(
                [float(r["lo"]), float(r["hi"])],
                [i, i],
                "o-",
                lw=3,
                color=green if fixed else red,
            )
        ax.set_yticks(range(4), ["Refit 1 y", "Refit 2 y", "Fixed 1 y", "Fixed 2 y"])
        ax.set(
            title=title,
            xlabel="Central 95% · paired ECCO − B0 after bounds",
            ylim=(3.5, -0.5),
        )
    d.axis("off")
    d.text(
        0.02,
        0.93,
        "B   Revise component attribution",
        color=green,
        weight="bold",
        fontsize=15,
        va="top",
    )
    d.text(
        0.02,
        0.75,
        "Horizontal work changes rank against B0.\nTotal state and grouped conclusions survive.\n\nH1   Positive work: suggestive locally\nH2   Removal: relative, not absolute\nH3   Mixed differences: descriptive only\n\nFixed fits do not replace refitted draws.",
        va="top",
        linespacing=1.5,
        fontsize=12,
    )
    save("bounds")


if __name__ == "__main__":
    plot()
