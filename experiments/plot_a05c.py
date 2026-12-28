"""Constrained pressure selection and held evaluation; no fitting."""

import matplotlib.pyplot as plt
import numpy as np
from a05c import D, p, read
from matplotlib.colors import ListedColormap
from plot_a05b import C, bars, plate

YEARS = ["1979", "1989", "1999", "2009", "2018"]


def save(f, name):
    for suffix, dpi in [("pdf", 160), ("png", 165), ("proof.png", 55)]:
        f.savefig(D / "figures" / (name + "." + suffix), dpi=dpi)
    plt.close(f)


def inner():
    choices = read("selected", D)
    joint = [z for z in choices if z["method"] == "Joint"]
    f, (a, b) = plate(
        "Constrained selection   /   five outer blocks, four inner tests each"
    )
    mask = [
        [2 if j == i else 1 if k == j else 0 for j in range(5)]
        for i in range(5)
        for k in range(5)
        if i != k
    ]
    a.imshow(mask, aspect="auto", cmap=ListedColormap(["#d0e4e6", C[2], C[1]]))
    a.set(
        xticks=range(5),
        xticklabels=YEARS,
        yticks=np.arange(5) * 4 + 1.5,
        yticklabels=range(1, 6),
        ylabel="Outer block",
        xlabel="Block start year",
        title="Light: fit   •   green: inner   •   orange: outer",
    )
    bars(
        b,
        YEARS,
        {
            k: [int(z[col]) for z in joint]
            for k, col in [
                ("Eligible", "eligible"),
                ("Local fail", "local_rejected"),
                ("Thermal fail", "thermal_rejected"),
            ]
        },
        "33 candidates • failures may overlap",
        "Number of candidates",
    )
    save(f, "design")
    trade = read("trade", D)
    f, ax = plate("Inner validation   /   contrast versus the two safeguards")
    for a, key, title in zip(
        ax, ["dl", "dt"], ["Local tendency", "Filtered temperature"], strict=True
    ):
        a.axvspan(-1, 15, color="#e7f2ef", zorder=-1)
        for marker, col, rows, label in [
            (
                "x",
                "#a9a7a5",
                [z for z in trade if z["eligible"] == "False"],
                "Ineligible",
            ),
            ("o", C[0], [z for z in trade if z["eligible"] == "True"], "Eligible"),
            ("*", C[1], joint, "Selected"),
        ]:
            a.scatter(
                [100 * float(z[key]) for z in rows],
                [100 * float(z["dc"]) for z in rows],
                marker=marker,
                color=col,
                s=95 if marker == "*" else 17,
                label=label,
                alpha=0.85,
            )
        a.axvline(-1, color=C[2], ls="--")
        vals = [100 * float(z[key]) for z in trade]
        a.set(
            xlim=(min(vals) - 0.8, max(vals) + 0.8),
            xlabel=title + " gain (points)",
            ylabel="Contrast gain vs P72 (points)",
            title=title + " • floor −1 point",
        )
        a.legend(fontsize=8, loc="lower left")
    save(f, "feasibility")
    f, (a, b) = plate("Penalty and complexity   /   joint choice M4 in every refit")
    for i, name in enumerate(["M2", "M3", "M4", "M5"]):
        arr = [z for z in choices if z["method"] == name]
        a.scatter(
            np.arange(5) + 0.07 * (i - 1.5),
            [float(z["strength"]) for z in arr],
            color=C[i],
            label=name,
        )
    a.set(
        xticks=range(5),
        xticklabels=YEARS,
        yscale="log",
        ylim=(0.5, 2000),
        xlabel="Outer block start",
        ylabel="Selected λ",
        title="Constrained choices by family",
    )
    a.legend(ncol=2, fontsize=8)
    for i, h in enumerate(["north", "south"]):
        b.plot(YEARS, [float(z[h]) for z in joint], "o-", label=h.title(), color=C[i])
    b.set(
        ylabel="Effective turbulent slopes",
        xlabel="Outer block start",
        title="Joint choice • trace of smoother",
    )
    b.legend(fontsize=8)
    save(f, "complexity")


def outer():
    data = {
        (z["method"], z["region"], z["block"], z["metric"]): z
        for z in read("scores", D)
    }

    def val(n, k, reg="Global", block="all", field="skill"):
        return 100 * float(data[n, reg, str(block), k][field])

    names = [
        "M0",
        "M1",
        "T24",
        "T36",
        "T48",
        "E24",
        "Nested",
        "M2",
        "M3",
        "M5",
        "Joint",
    ]
    f, ax = plate(
        "Outer evaluation   /   constrained versus historical and mixed controls"
    )
    for a, title, channels in zip(
        ax,
        ["Local response", "Spatial contrast • 1°–4°"],
        [
            {"Combined": "sum", "Thermal": "thermal"},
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
        a.tick_params(axis="x", rotation=50, labelsize=9)
        a.legend(loc="upper center", ncol=2, fontsize=8)
        a.set_ylim(0, 1.22 * a.get_ylim()[1])
    save(f, "skill")
    f, (a, b) = plate("Amplitude and calibration   /   pooled outer predictions")
    subset = ["M0", "M1", "Nested", "M2", "Joint"]
    bars(
        a,
        subset,
        {
            k: [val(n, v, field="retention") for n in subset]
            for k, v in [
                ("A", "A"),
                ("Sum", "sum"),
                ("Contrast", "sum_14"),
                ("Thermal", "thermal"),
            ]
        },
        "Variance relative to original target",
        "Variance retained (%)",
    )
    a.legend(ncol=2, fontsize=8, loc="upper right")
    a.set_ylim(0, 1.25 * a.get_ylim()[1])
    for i, n in enumerate(subset):
        b.scatter(
            val(n, "sum", field="pattern"),
            val(n, "sum", field="slope") / 100,
            label=n,
            color=C[i],
            s=60,
        )
    b.axhline(1, ls=":", color=".4")
    b.set(
        xlabel="Mean monthly pattern r × 100",
        ylabel="Target-on-prediction slope",
        title="Combined tendency",
    )
    b.legend(fontsize=8)
    save(f, "amplitude")
    f, (a, b) = plate("Robustness   /   joint choice minus P72, percentage points")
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
    for i, (k, label) in enumerate(
        [("sum_14", "Contrast"), ("sum", "Local"), ("thermal", "Thermal")]
    ):
        a.scatter(
            [val("Joint", k, g, field="vs_M1") for g in regions],
            np.arange(len(regions)) + 0.15 * (i - 1),
            color=C[i],
            label=label,
        )
        b.plot(
            YEARS,
            [val("Joint", k, block=j, field="vs_M1") for j in range(5)],
            "o-",
            color=C[i],
            label=label,
        )
    a.set(
        yticks=range(len(regions)),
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
        xlabel="Skill change (points)",
        title="Fixed geographical supports",
    )
    a.axvline(0, color=".4", lw=0.8)
    b.set(
        xlabel="First year withheld",
        ylabel="Skill change (points)",
        title="Paired outer blocks",
    )
    b.axhline(-1, color=".4", ls="--", lw=0.8)
    b.legend(fontsize=8)
    save(f, "robustness")
    decision = p.read(D / "decision.json")
    f, (a, b) = plate(
        "Outcome " + decision["outcome"] + "   /   generalization and decision margins"
    )
    gaps = read("gaps", D)
    for i, k in enumerate(["sum_14", "sum", "thermal"]):
        z = [v for v in gaps if v["method"] == "Joint" and v["metric"] == k]
        a.plot(
            YEARS,
            [100 * float(v["gain_gap"]) for v in z],
            "o-",
            color=C[i],
            label=["Contrast", "Local", "Thermal"][i],
        )
    a.set(
        xlabel="First year withheld",
        ylabel="Outer gain minus inner gain (points)",
        title="Transfer of gain relative to P72",
    )
    a.axhline(0, color=".4", lw=0.8)
    a.legend(fontsize=8)
    m = decision["margins"]
    labels = ["P72", "Annual24", "T24", "Local", "Thermal", "Simpler fits"]
    v = [100 * m[k] for k in ["p72", "p24", "matched", "local", "thermal", "beyond"]]
    b.barh(labels, v, color=[C[2] if x > 0 else C[1] for x in v])
    b.axvline(0, color=".4", lw=0.7)
    b.set(
        xlabel="Margin above requirement (points)",
        title="Frozen screens • negative fails",
    )
    save(f, "decision")


if __name__ == "__main__":
    (D / "figures").mkdir()
    inner()
    outer()
