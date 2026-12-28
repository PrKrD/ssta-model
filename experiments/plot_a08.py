"""Generate print and screen plates from checked tables."""

import matplotlib.pyplot as plt
import numpy as np
from a08 import D, G, read
from verify_a08 import rows


def main():
    out = D / "figures"
    out.mkdir()
    plt.rcParams.update(
        {
            "axes.spines.top": False,
            "axes.spines.right": False,
            "font.size": 10,
            "axes.titleweight": "bold",
            "axes.titlelocation": "left",
            "axes.titlepad": 10,
            "axes.prop_cycle": plt.cycler(
                color=["#006b79", "#cf5537", "#45428b", "#af7300"]
            ),
        }
    )
    data = rows("observed_metrics") + rows("controls_metrics")
    idx = {
        (
            i["case"],
            i["kind"],
            int(i["scale"]),
            int(i["shift"]),
            i["region"],
            i["period"],
            int(i["span"]),
            i["lag"],
            i["term"],
        ): i
        for i in data
    }

    def get(
        n=1,
        k=None,
        j=0,
        g="Global",
        p="all",
        span=1,
        lag="base",
        term="AE",
        case="G",
        key="b",
    ):
        x = idx.get(
            (
                case,
                k or ("native" if n == 1 else "box"),
                n,
                j,
                g,
                p,
                span,
                str(lag),
                term,
            )
        )
        return float(x[key]) if x else np.nan

    def plate(title):
        fig, ax = plt.subplots(2, 2, figsize=(11, 7.3), layout="constrained")
        fig.suptitle(title, fontsize=16, fontweight="bold", color="#143347")
        for a in ax.flat:
            a.grid(axis="y", alpha=0.22)
            a.set_axisbelow(True)
        return fig, *ax.flat

    def finish(fig, name):
        fig.savefig(out / (name + ".pdf"))
        fig.savefig(out / (name + ".png"), dpi=180)
        fig.savefig(out / (name + "_preview.png"), dpi=75)
        plt.close(fig)

    def line(ax, x, y, name):
        ax.plot(x, y, "o-", ms=4, label=name)
        ax.legend(frameon=False, fontsize=9)

    fig, a, b, c, d = plate("01   |   Mapped Argo   ·   Budget B, 2004–2018")
    keys = [
        "observed",
        "raw_combined",
        "gamma",
        "diffusion",
        "advection",
        "exchange",
        "residual_B",
    ]
    a.bar(
        ["Y", "Air+Ek", "Damp", "Diff", "A", "E", "R"],
        [read(G / "term_statistics.json")[k]["Global"]["RMS_K_day"] for k in keys],
    )
    a.set(title="Monthly budget amplitudes", ylabel="RMS (K/day)")
    x = np.arange(4)
    for i, k in enumerate(["A", "AE"]):
        b.bar(
            x + (i - 0.5) * 0.36,
            [get(g=g, term=k) for g in ["Global", "H_lt50", "H_50_150", "H_ge150"]],
            0.36,
            label=k,
        )
    b.set(
        xticks=x,
        xticklabels=["All", "<50", "50–150", "≥150"],
        xlabel="Effective depth (m)",
        title="Projection of required on evaluated",
        ylabel="Slope (perfect = 1)",
    )
    b.legend(frameon=False)
    for j in [0, 1]:
        for k in ["box", "matched"]:
            line(c, [2, 4, 8], [get(n, k, j) for n in [2, 4, 8]], f"{k} · shift {j}°")
    c.set(
        title="Paired transport on identical footprints",
        xlabel="Box width (degrees)",
        ylabel="Projection",
        xticks=[2, 4, 8],
    )
    c.axhline(0, color="grey", lw=0.8)
    for n in [1, 2, 4, 8]:
        line(d, x, [get(n, g=f"chi{i}", key="corr") for i in x], f"{n}°")
    d.set(
        title="Smaller crossings do not restore alignment",
        xticks=x,
        xticklabels=["<¼", "¼–½", "½–1", "≥1"],
        xlabel="Monthly box crossings · primary origin",
        ylabel="Correlation",
    )
    finish(fig, "budget")
    fig, a, b, c, d = plate(
        "02   |   Sampling   ·   manufactured waves above, observed budgets below"
    )
    x = np.linspace(0.00001, 2, 2001)
    for i in range(3):
        q = x[(x > i - 0.5) & (x < i + 0.5)]
        a.plot(q, np.tan(np.pi * q) / (np.pi * q), color="#006b79")
    for v in [0.5, 1.5]:
        a.axvline(v, color="grey", ls=":")
    a.axhline(0, color="grey", lw=0.8)
    a.scatter(0.75, -0.424413, color="#cf5537")
    a.set(
        ylim=(-3, 3),
        xlabel="Displacement / wavelength",
        ylabel="D / trapezoid",
        title="Exact translation · poles shown dotted",
    )
    for k in ["centred", "MUSCL", "lift"]:
        z = [r for r in rows("gradient_verified") if r["method"] == k]
        line(b, [float(r["km"]) for r in z], [float(r["relative"]) for r in z], k)
    b.set(
        title="Spatial error alone · ½° to 1°",
        ylabel="Relative RMS vs exact FV",
        xlabel="Wavelength (km)",
        xscale="log",
    )
    for n in [1, 8]:
        line(c, [1, 2, 3, 6], [get(n, span=span) for span in [1, 2, 3, 6]], f"{n}°")
        line(
            d,
            range(-2, 3),
            [get(n, p="phase", lag=span, key="corr") for span in range(-2, 3)],
            f"{n}°",
        )
    c.set(
        title="Integrated paired budgets",
        xlabel="Consecutive midpoint gaps",
        ylabel="Projection",
        xticks=[1, 2, 3, 6],
    )
    d.set(
        title="Matched lead–lag · 175 pairs",
        xlabel="Evaluated later → (months)",
        ylabel="Correlation",
        xticks=range(-2, 3),
    )
    finish(fig, "sampling")
    fig, a, b, c, d = plate(
        "03   |   Evidence for mismatch   ·   not a velocity correction"
    )
    for case in ["B0_native", "B0_primary", "D0_native", "D0_primary"]:
        line(
            a,
            [1, 2, 4, 8],
            [get(n, case=case) for n in [1, 2, 4, 8]],
            case.replace("_primary", " lifted").replace("_native", " native"),
        )
    a.set(
        title="Saved model controls · paired transport",
        ylabel="Projection",
        xlabel="Width (degrees)",
        xticks=[1, 2, 4, 8],
    )
    regions = [
        "North",
        "South",
        "Q90",
        "Gulf_Stream",
        "Extension",
        "Kuroshio",
        "Agulhas",
        "rapid",
        "front",
    ]
    b.barh(np.arange(len(regions)), [get(g=k) for k in regions])
    b.set(
        yticks=np.arange(len(regions)),
        yticklabels=regions,
        title="Overlapping groups · G support",
        xlabel="Paired projection",
    )
    for key in ["minimum", "centred"]:
        line(
            c,
            [1, 2, 4, 8],
            [get(n, key=key) for n in [1, 2, 4, 8]],
            "Conditional minimum" if key == "minimum" else "Actual discrepancy",
        )
    c.set(
        title="If evaluated transport were exact",
        xlabel="Width (degrees)",
        ylabel="Centred RMS (K/day)",
        xticks=[1, 2, 4, 8],
    )
    for n in [1, 4, 8]:
        line(d, [0, 1, 2], [get(n, p="block" + str(j)) for j in range(3)], f"{n}°")
    d.axhline(0.2, ls=":", color="grey")
    d.set(
        title="B · no material recovery",
        xticks=[0, 1, 2],
        xticklabels=["2004–08", "2009–13", "2014–18"],
        ylabel="Projection · dotted minimum 0.2",
    )
    finish(fig, "decision")


if __name__ == "__main__":
    main()
