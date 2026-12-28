"""Generate print and inspection copies from compact A07 diagnostics."""

import matplotlib.pyplot as plt
import numpy as np
from a07 import D, read
from assess_a07 import records
from plot_a05b import C, bars, plate

from ssta_model.analysis.feedback_identification import GAMMA, select


def save(fig, key):
    if key in {"calibration", "epochs", "sources", "layer", "thermal"}:
        for ax in fig.axes:
            ax.margins(y=0.33)
            ax.legend(loc="upper center", ncol=2, fontsize=8, frameon=False)
    for suffix, dpi in [("pdf", 190), ("png", 185), ("proof.png", 55)]:
        fig.savefig(D / "figures" / (key + "." + suffix), dpi=dpi)
    plt.close(fig)


def maps(axes, fields):
    for a, (x, title, limits, pal) in zip(axes, fields, strict=True):
        a.set_facecolor("#e1e8ed")
        m = a.imshow(
            x,
            origin="lower",
            extent=(-180, 180, -90, 90),
            vmin=limits[0],
            vmax=limits[1],
            cmap=pal,
            interpolation="nearest",
        )
        a.set(title=title, xticks=[-150, -75, 0, 75, 150], yticks=[-60, -30, 0, 30, 60])
        a.figure.colorbar(
            m, ax=a, orientation="horizontal", shrink=0.8, extend="both", pad=0.12
        )


def main():
    (D / "figures").mkdir(exist_ok=True)
    dec = read(D / "decision.json")
    f, (a, b) = plate("Air–sea exchange   /   B • retain conditional emulation")
    for ax, title, items in [
        (
            a,
            "Downward heat flux · W m⁻²",
            [
                "Realized exchange     Q = F − γS   (assumed)",
                "Current                         P(Q) − γΘ",
                "Adjusted                      P(Q + γS) − γΘ",
                "Difference                   γP(S)   at fixed Θ",
                "S = SST anomaly    •    Θ = winter-layer anomaly",
            ],
        ),
        (
            b,
            "Identification limits",
            [
                "Lagged SST need not be independent of F.",
                "Pressure carries some realized SST information.",
                "Only the simulated state supplies explicit damping.",
                "Observed-state gains are conditional diagnostics.",
                "Autonomous heating is not identified.",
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
                color=C[1] if i in (0, 4) and ax == b else C[0],
                fontsize=11,
                bbox=dict(facecolor="#edf3f6", edgecolor="none", pad=8),
            )
    save(f, "exchange")
    d = np.load(D / "native.npz")
    z = d["z"]
    r = select(z, d["ok"])

    def grid(v):
        x = np.full(721 * 1440, np.nan)
        x[d["ix"][r]] = v[r]
        return np.roll(x.reshape(721, 1440)[::-1], 720, 1)

    f, ax = plate(
        "ERA5   /   joint reliability • grey outside support • degrees east and north"
    )
    maps(
        ax,
        [
            (grid(z[k, 4]), f"Signed lag {k + 1} (W m⁻² K⁻¹)", (-35, 35), "RdBu_r")
            for k in [0, 2]
        ],
    )
    save(f, "native")
    ep = {
        (z["case"], z["support"], z["k"]): z
        for z in records("epochs")
        if z["group"] == "Global"
    }

    def v(case="original", key="signed", support="joint"):
        return [float(ep[case, support, str(i)][key]) for i in [1, 2, 3]]

    f, (a, b) = plate(
        "Historical calibration   /   April 1979 – October 2026 response months"
    )
    labs = ["Lag 1", "Lag 2", "Lag 3"]
    unit = "W m⁻² K⁻¹"
    bars(
        a,
        labs,
        {
            n: v(key=k)
            for n, k in [
                ("Signed", "signed"),
                ("Positive", "positive"),
                ("Pooled ratio", "ratio"),
            ]
        },
        "Area-weighted estimates",
        unit,
    )
    bars(
        b,
        labs,
        {
            n: v(key=k)
            for n, k in [
                ("5th percentile", "d05"),
                ("Median", "d50"),
                ("95th percentile", "d95"),
            ]
        },
        "Lagged SST covariance • reliable cells",
        "K²",
    )
    save(f, "calibration")
    f, ax = plate("SST epochs   /   separating calendar and selection effects")
    for a, support, title in zip(
        ax,
        ["joint", "fixed"],
        ["Own reliable support", "Common reliable intersection"],
        strict=True,
    ):
        bars(
            a,
            labs,
            {
                label: v(k, support=support)
                for label, k in [
                    ("Early", "early"),
                    ("Late", "late"),
                    ("Early detrended", "early_trend"),
                    ("Late detrended", "late_trend"),
                ]
            },
            title,
            unit,
        )
    save(f, "epochs")
    slab = [
        z for z in records("slab_verified") if z["width"] == "30" and z["H"] == "100"
    ]
    f, (a, b) = plate(
        "Synthetic slab   /   100 m • 30-day months • not an ERA5 correction"
    )
    for i, tau in enumerate(["5", "10", "20"]):
        a.plot(
            [1, 2, 3],
            [float(z["box"]) for z in slab if z["tau"] == tau],
            "o-",
            label=tau + " days",
            color=C[i],
        )
    a.axhline(GAMMA, ls="--", label="Truth", color=C[3])
    a.set(
        xticks=[1, 2, 3],
        xlabel="SST lead (months)",
        ylabel=unit,
        title="Monthly-mean recovery",
    )
    a.legend()
    bars(
        b,
        ["5 days", "10 days", "20 days"],
        {
            label: [float(z[k]) for z in slab if z["k"] == "1"]
            for label, k in [("Instant", "r_instant"), ("Averaged", "r_box")]
        },
        "Atmospheric decorrelation time",
        "Lag-one correlation",
    )
    save(f, "synthetic")
    f, (a, b) = plate(
        "Representativeness   /   paired observations and conditional geometry bound"
    )
    groups = ["Global", "H_lt50", "H_50_150", "H_ge150"]
    layer = {
        (r["group"], r["season"]): float(r["flux"])
        for r in records("layer")
        if r["sst"] == "area" and r["support"] == "whole"
    }
    bars(
        a,
        ["All", "<50", "50–150", "≥150"],
        {s: [layer[g, s] for g in groups] for s in ["winter", "summer"]},
        "2004–18 • local seasons by H (m)",
        "RMS γ(S − Θ) (W m⁻²)",
    )
    rows = [
        z
        for z in records("geometry")
        if z["group"] in ["all", "Extension", "Gulf_Stream", "Kuroshio", "Agulhas"]
    ]
    bars(
        b,
        ["N", "Stream", "Ext.", "Kuro.", "S", "Agul."],
        {
            n: [GAMMA * float(z[k]) for z in rows]
            for n, k in [("Area mean", "mean"), ("Parent p95", "p95")]
        },
        "γ × within-parent H coefficient of variation",
        "Bound per K of child SD (W m⁻² K⁻¹)",
    )
    save(f, "layer")
    f, ax = plate("Annual24   /   projected SST term • O02 flux equivalents")
    proj = np.load(D / "projection.npz")
    base = np.load(D.parent / "a03/primary/B_Global_0.npz")

    def matrix(k):
        m = np.full((180, 360), np.nan)
        for h in ["north", "south"]:
            ix = proj[h + "_idx"]
            m[
                (base["lat"][ix] + 90).astype(int), (base["lon"][ix] + 180).astype(int)
            ] = proj[h + "_" + k]
        return m

    maps(
        ax,
        [
            (np.sqrt(matrix("delta")), "SD of γP(S) (W m⁻²)", (0, 8), "viridis"),
            (matrix("cross"), "Covariance with P(Q) (W² m⁻⁴)", (-80, 80), "RdBu_r"),
        ],
    )
    save(f, "overlap")
    f, (a, b) = plate("Reconstructed variance   /   fixed γ • 574 months")
    for ax, keys, title in [
        (a, ["all", "winter", "summer"], "Local • response season"),
        (b, ["contrast"], "1–4° residual contrast"),
    ]:
        bars(
            ax,
            keys,
            {
                n: [dec["effects"][k][col] for k in keys]
                for n, col in [
                    ("Raw", "raw"),
                    ("Adjusted", "adjusted"),
                    ("Raw + Ekman", "combined"),
                    ("Adjusted + Ekman", "combined_adj"),
                ]
            },
            title,
            "W² m⁻⁴",
        )
    save(f, "sources")
    f, (a, b) = plate("Withheld exchange   /   contemporaneous observations supplied")
    for i, (name, z) in enumerate(dec["conditional_exchange"].items()):
        a.plot(range(5), z["percent"][1:], "o-", label=name, color=C[i])
    a.set(
        xticks=range(5),
        xticklabels=["1979", "1989", "1999", "2009", "2018"],
        title="Observed SST restoration vs direct raw fit",
        xlabel="Block start year",
        ylabel="Flux MSE reduction (%)",
    )
    a.legend(fontsize=8)
    agg = {
        (r["group"], r["sample"]): r
        for r in records("aggregate")
        if r["scenario"] == "fixed" and r["fold"] == "all"
    }
    bars(
        b,
        ["All", "North", "South", "Q90"],
        {
            "Adjusted vs current": [
                float(agg[g, "paired"]["gain_t"])
                for g in ["Global", "North", "South", "Q90"]
            ]
        },
        "Same observed layer • 2004–18",
        "Flux MSE reduction (%)",
    )
    save(f, "blocks")
    f, (a, b) = plate(
        "Synthetic sampling   /   equal months, not the historical transport model"
    )
    bars(
        a,
        ["5 days", "10 days", "20 days"],
        {
            n: [float(z[k]) for z in slab if z["k"] == "1"]
            for n, k in [("Box exact", "dc"), ("Lag-one AR(1)", "ar_dc")]
        },
        "Forcing memory • 30-day means",
        "Zero-frequency power / white",
    )
    bars(
        b,
        ["1/7", "1", "3", "6"],
        {
            n: [float(z[k]) for z in records("thermal_verified") if z["H"] == "150"]
            for n, k in [("Endpoint", "end"), ("Mean", "mean")]
        },
        "150 m • cycles per year",
        "Power / continuous harmonic",
    )
    b.axhline(1, ls="--", color=C[2])
    save(f, "thermal")


if __name__ == "__main__":
    main()
