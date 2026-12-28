"""A05b comparison plates from compact ledgers only."""

import matplotlib.pyplot as plt
import numpy as np
from a05b import D, p
from assess_a05 import read

C = ["#244161", "#b95024", "#008477", "#765698", "#9a7415", "#546871"]


def plate(title):
    fig, ax = plt.subplots(1, 2, figsize=(11, 4.7), layout="constrained")
    fig.suptitle(title, fontsize=15, weight="bold", color=C[0])
    for a in ax:
        a.spines[["top", "right"]].set_visible(False)
        a.grid(axis="y", alpha=0.18)
        a.set_axisbelow(True)
    return fig, ax


def save(fig, key):
    for suffix, dpi in [("pdf", 160), ("png", 165), ("proof.png", 52)]:
        fig.savefig(D / "figures" / (key + "." + suffix), dpi=dpi)
    plt.close(fig)


def bars(a, names, rows, title, unit="Held skill (%)"):
    x = np.arange(len(names))
    width = 0.8 / len(rows)
    for i, (label, v) in enumerate(rows.items()):
        a.bar(x + width * (i - (len(rows) - 1) / 2), v, width, color=C[i], label=label)
    a.set(xticks=x, xticklabels=names, ylabel=unit, title=title)
    a.axhline(0, color=".4", lw=0.6)
    a.legend(fontsize=8, loc="best", framealpha=0.85)


def main():
    (D / "figures").mkdir()
    data = {
        (z["method"], z["region"], z["block"], z["metric"]): z
        for z in read("scores", D)
    }

    def val(n, k="sum_14", reg="Global", block="all", field="skill"):
        return 100 * float(data[n, reg, str(block), k][field])

    coef = read("coefficients", D)

    def array(n, key):
        return np.array([float(z[key]) for z in coef if z["method"] == n]).reshape(
            10, 72
        )

    fam = ["M2", "M3", "M4", "M5"]
    names = ["M0", "M1", "T24", "T36", "T48", *fam]
    f, (a, b) = plate(
        "Turbulent slopes   /   selected shrinkage and effective complexity"
    )
    for i, n in enumerate(fam):
        s = array(n, "factor")
        a.plot(range(1, 73), s.mean(0), color=C[i], label=n)
        a.fill_between(range(1, 73), s.min(0), s.max(0), color=C[i], alpha=0.1)
        b.plot(range(1, 6), s.sum(1).reshape(5, 2).mean(1), ".-", color=C[i], label=n)
    a.set(
        xlabel="Pressure mode",
        ylabel="Multiplier",
        title="Mean and range across refits",
    )
    a.legend()
    b.set(
        xlabel="Outer block",
        ylabel="Effective slopes per hemisphere",
        title="Trace of smoother • hemisphere mean",
        xticks=range(1, 6),
    )
    b.axhline(24, color=".45", ls=":")
    save(f, "penalties")
    f, (a, b) = plate(
        "Nested validation   /   selection uses only the other four blocks"
    )
    mask = np.array(
        [
            [2 if i == j else 1 if k == j else 0 for j in range(5)]
            for i in range(5)
            for k in range(5)
            if i != k
        ]
    )
    from matplotlib.colors import ListedColormap

    a.imshow(mask, aspect="auto", cmap=ListedColormap(["#d0e4e6", C[2], C[1]]))
    years = ["1979", "1989", "1999", "2009", "2018"]
    a.set(
        xticks=range(5),
        xticklabels=years,
        yticks=np.arange(5) * 4 + 1.5,
        yticklabels=range(1, 6),
        ylabel="Outer block",
        xlabel="Block start year",
        title="Light: fit   •   green: inner   •   orange: outer",
    )
    z = read("chosen", D)
    for i, n in enumerate(fam):
        b.plot(
            np.arange(1, 6) + 0.06 * (i - 1.5),
            [float(q["strength"]) for q in z if q["method"] == n],
            "o",
            label=n,
            color=C[i],
        )
    b.set(
        yscale="log",
        xticks=range(1, 6),
        xlabel="Outer block",
        ylabel="Selected λ",
        title="Joint choice: M4 in every block",
        ylim=(0.5, 2500),
    )
    b.legend(ncol=2, fontsize=8)
    save(f, "selection")
    f, ax = plate(
        "Blocked prediction   /   same 22,052 footprints, different objectives"
    )
    for a, title, channels in zip(
        ax,
        ["Local tendency", "1°–4° contrast"],
        [
            {"Turbulent": "A", "Combined": "sum"},
            {"Combined": "sum_14", "Fast combined": "sum_fast14"},
        ],
        strict=True,
    ):
        bars(
            a,
            names,
            {k: [val(n, v) for n in names] for k, v in channels.items()},
            title,
        )
    save(f, "skill")
    f, (a, b) = plate("Attribution   /   Ekman dimension versus turbulent shrinkage")
    mix = ["M0", "E24", "T24", "M1", "M2", "M4"]
    bars(
        a,
        mix,
        {
            k: [val(n, v) for n in mix]
            for k, v in [("Turbulent", "A"), ("Ekman", "E"), ("Sum", "sum")]
        },
        "Channel skill",
    )
    for i, n in enumerate(names):
        b.scatter(
            val(n, "A", field="sd_ratio"), val(n, "A", field="pattern"), color=C[i % 6]
        )
        b.annotate(
            n,
            (val(n, "A", field="sd_ratio"), val(n, "A", field="pattern")),
            xytext=(0, (i % 3 - 1) * 12 + 4),
            textcoords="offset points",
            fontsize=8,
        )
    b.margins(0.18, 0.25)
    b.set(
        xlabel="Predicted / target SD (%)",
        ylabel="Mean monthly pattern r × 100",
        title="Turbulent amplitude and geography",
    )
    save(f, "channels")
    f, (a, b) = plate(
        "Coefficient sensitivity   /   common pressure inputs across refits"
    )
    for i, n in enumerate(["M1", *fam]):
        a.plot(range(1, 73), array(n, "norm").mean(0) * 1000, color=C[i], label=n)
    a.set(
        xlabel="Mode within training basis",
        ylabel="RMS mK/day per standardized PC",
        title="Area-weighted slope norms",
    )
    a.legend(fontsize=8)
    g = read("groups", D)
    bars(
        b,
        ["M1", *fam],
        {
            str(k) + "–" + str(k + 23): [
                100
                * np.mean(
                    [
                        float(z["skill_increment"])
                        for z in g
                        if int(z["start"]) == k and z["method"] == n
                    ]
                )
                for n in ["M1", *fam]
            ]
            for k in [1, 25, 49]
        },
        "Sequential additions • mean over refits",
        "Turbulent skill change (points)",
    )
    save(f, "modes")
    f, (a, b) = plate("Spatial transfer   /   nested choice relative to P72")
    regions = [
        "North",
        "South",
        "Q90",
        "Gulf_Stream",
        "Extension",
        "Kuroshio",
        "Agulhas",
        "fully_supported_interior",
        "H_lt50",
        "H_50_150",
        "H_ge150",
    ]
    for ax, k, title in [
        (a, "sum_14", "Combined 1°–4° contrast"),
        (b, "sum", "Local combined tendency"),
    ]:
        v = [val("Nested", k, r, field="vs_M1") for r in regions]
        ax.barh(range(len(v)), v, color=[C[2] if x > 0 else C[1] for x in v])
        ax.set(
            yticks=range(len(v)),
            yticklabels=[
                "North",
                "South",
                "Q90",
                "Gulf Stream",
                "Extension",
                "Kuroshio",
                "Agulhas",
                "Interior",
                "<50 m",
                "50–150 m",
                "≥150 m",
            ],
            xlabel="Held skill change (points)",
            title=title,
        )
        ax.axvline(0, color=".3", lw=0.7)
    save(f, "regions")
    f, (a, b) = plate(
        "Fixed-layer temperature   /   periodic monthly ends, no ocean transport"
    )
    bars(
        a,
        names,
        {
            k: [val(n, v) for n in names]
            for k, v in [("Local", "thermal"), ("Contrast", "thermal_14")]
        },
        "Filtered local and contrast skill",
    )
    bars(
        b,
        ["<50", "50–150", "≥150"],
        {
            n: [val(n, "thermal", reg) for reg in regions[-3:]]
            for n in ["M0", "M1", "M2", "M4"]
        },
        "Thermal skill by fixed depth (m)",
    )
    save(f, "thermal")
    f, (a, b) = plate(
        "Outcome "
        + p.read(D / "decision.json")["outcome"]
        + "   /   nested choice versus frozen screens"
    )
    for i, k in enumerate(["sum_14", "sum", "thermal"]):
        a.plot(
            years,
            [val("Nested", k, block=j, field="vs_M1") for j in range(5)],
            "o-",
            color=C[i],
            label=["Contrast", "Local", "Thermal"][i],
        )
    a.axhline(0, color=".4", lw=0.7)
    a.legend(fontsize=8)
    a.set(
        xlabel="First year withheld",
        ylabel="Skill change vs P72 (points)",
        title="Five paired outer evaluations",
    )
    bars(
        b,
        ["vs P72", "vs P24", "Local", "Thermal"],
        {
            "Observed": [
                val("Nested", k, field="vs_" + n)
                for k, n in [
                    ("sum_14", "M1"),
                    ("sum_14", "M0"),
                    ("sum", "M1"),
                    ("thermal", "M1"),
                ]
            ],
            "Required": [3, 2, -1, -1],
        },
        "Contrast gains and local safeguards",
        "Skill change (points)",
    )
    save(f, "decision")


if __name__ == "__main__":
    main()
