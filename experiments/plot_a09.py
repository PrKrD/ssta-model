"""Render A09 evidence from sealed-stage tables, without recomputing estimates."""

import matplotlib.pyplot as plt
import numpy as np
from a09 import D
from assess_a09 import rows

blue, teal, orange = "#334f76", "#008579", "#c45826"
out = D / "figures"
labels = ["<7", "7–30", "30–90", "90–180", "180–365", "365–1095", "≥1095"]


def plate(title):
    fig, axes = plt.subplots(2, 2, figsize=(12, 7.6), layout="constrained")
    fig.suptitle(title, fontsize=17, fontweight="bold", color=blue)
    for ax in axes.flat:
        ax.spines[["top", "right"]].set_visible(False)
        ax.set_axisbelow(True)
        ax.grid(axis="y", alpha=0.2)
    return axes.flat


def save(name):
    for suffix, dpi in [(".pdf", 240), (".png", 220), ("_preview.png", 70)]:
        with (out / (name + suffix)).open("xb") as f:
            plt.savefig(f, format=suffix[-3:], dpi=dpi)
    plt.close()


def values(data, key):
    return np.array([float(i[key]) for i in data])


def bars(ax, names, x, y, title, legend=("Zero", "Mapped")):
    i = np.arange(len(names))
    for j, (z, c) in enumerate([(x, blue), (y, teal)]):
        ax.bar(i + 0.19 * (2 * j - 1), z, 0.37, color=c, label=legend[j])
    ax.set_xticks(i, names, rotation=25 if len(names) > 5 else 0)
    ax.set_title(title)
    ax.legend(frameon=False, fontsize=9)


def select(file, groups, **kwargs):
    return [next(iter(rows(file, group=g, **kwargs))) for g in groups]


def plot():
    out.mkdir()
    tau = ["tau" + str(j) for j in range(7)]
    a, b, c, d = plate(
        "01    Incoming water  |  analytical contrast and historical solver inventory"
    )
    x = np.linspace(-1, 2)
    a.plot(x, x - 1, color=blue)
    a.fill_between(x, x - 1, 0, where=x > 1, color=teal, alpha=0.3)
    a.fill_between(x, x - 1, 0, where=x <= 1, color=orange, alpha=0.25)
    a.set(
        title="Upward import: E = λ(B − Θ),  Θ ≠ 0",
        xlabel="Donor / layer anomaly",
        ylabel="Work / (λΘ²)",
    )
    a.text(-0.8, -0.4, "Damping")
    a.text(1.25, 0.1, "Reinforcement")
    z = select("coverage", tau)
    b.bar(labels, values(z, "observed"), color=teal, label="Supported")
    b.bar(
        labels,
        values(z, "fallback"),
        bottom=values(z, "observed"),
        color=orange,
        label="Fallback",
    )
    b.tick_params(axis="x", rotation=25)
    b.set(title="Incoming transport (Sv)", xlabel="Exchange time (days)")
    b.legend(frameon=False)
    g = np.load(D / "geography.npz")
    m = g["ratio"] > 0
    im = c.scatter(
        g["lon"][m],
        g["lat"][m],
        c=np.log10(g["ratio"][m]),
        s=1,
        cmap="RdBu_r",
        vmin=-2,
        vmax=2,
        rasterized=True,
    )
    c.set(
        title="Exchange / atmosphere  ·  positive import",
        xlabel="Longitude (°E)",
        ylabel="Latitude (°N)",
    )
    plt.colorbar(im, ax=c, label="log₁₀ rate ratio", extend="both")
    h = ["H_lt50", "H_50_150", "H_ge150"]
    ht = ["<50", "50–150", "≥150"]
    z = select("coverage", h)
    bars(
        d,
        ht,
        values(z, "tau_atm"),
        values(z, "combined"),
        "Mean relaxation time (days) by H (m)",
        ("Atmosphere", "With zero donor"),
    )
    save("inventory")
    a, b, c, d = plate(
        "02    Same receiving layer and rates  |  mapped footprints, 2004–2018"
    )

    def work(keys):
        return select("work", keys, weight="area", period="all", donor="base")

    z = work(tau)
    bars(
        a,
        labels,
        values(z, "work0") * 1000,
        values(z, "workB") * 1000,
        "Work (10⁻³ K²/day) by exchange days · <7: n=3",
    )
    z = work(h + ["slow", "fast", "front"])
    names = ht + ["Slow", "Fast", "Front"]
    bars(
        b,
        names,
        values(z, "rms0") * 1000,
        values(z, "rmsB") * 1000,
        "Exchange RMS (mK/day) · H (m) and flow",
    )
    bars(
        c,
        names,
        values(z, "corr"),
        values(z, "reinforce"),
        "Association and positive work",
        ("Correlation", "Reinforcing fraction"),
    )
    c.set_ylim(0, 1.22)
    z = select("overlap", h, weight="area")
    bars(
        d,
        ht,
        values(z, "cosine"),
        values(z, "layer_mass"),
        "Shared vertical inputs by H (m) · not error shares",
        ("Weight cosine", "Layer mass fraction"),
    )
    save("work")
    a, b, c, d = plate("03    Memory  |  mapped associations and analytical limits")
    z = rows("lags", group="Global", weight="area")
    for key, col in zip(["TT", "BB", "BT", "EE"], [blue, teal, orange, "#795895"]):
        a.plot(values(z, "lag"), values(z, key), ".-", label=key, color=col)
    a.set(
        title="Lag correlation · T layer, B donor, E exchange",
        xlabel="Months (+ means B leads T for BT)",
    )
    a.legend(frameon=False)
    z = select("season", ["Global"], weight="area", winter=True) + select(
        "season", ["Global"], weight="area", winter=False
    )
    bars(
        b,
        ["Winter", "Summer"],
        values(z, "work0") * 1000,
        values(z, "workB") * 1000,
        "Local seasonal work (10⁻³ K²/day)",
    )

    def band(term):
        (row,) = rows("cycles", group="Global", weight="area", term=term)
        return [float(row[k]) * 1e6 for k in ["fast", "middle", "slow"]]

    bars(
        c,
        ["<1 yr", "1–7 yr", ">7 yr (2 bins)"],
        band("zero"),
        band("mapped"),
        "Exchange power (mK²/day²)",
    )
    for tag, col in zip(
        ["zero", "in_phase", "quadrature", "opposite"], [blue, teal, orange, "#795895"]
    ):
        z = rows("transfer", exchange=1, donor=tag)
        d.plot(
            values(z, "frequency"),
            values(z, "power"),
            "o-",
            label=tag.replace("_", " "),
            color=col,
        )
    d.set(
        xscale="symlog",
        xlim=(-0.05, 120),
        title="Analytical response power · λ/r = 1, unit forcing",
        xlabel="Angular frequency / atmospheric rate",
    )
    d.legend(frameon=False)
    save("memory")
    a, b, c, d = plate(
        "04    Historical response  |  prescribed information, not prediction"
    )
    z = rows("trajectories", group="Global")[:5]
    bars(
        a,
        [q["case"] for q in z],
        values(z, "fast"),
        values(z, "middle"),
        "Local variance (K²) · 60 months",
        ("<1 yr", "1–7 yr"),
    )
    z = rows("pairs", group="Global") + rows("pairs", group="H_ge150")
    bars(
        b,
        ["B", "D", "B deep", "D deep"],
        values(z, "local_change"),
        values(z, "local_remaining"),
        "Observed variance gap (K²)",
        ("Recovered", "Remaining"),
    )

    def proj(key):
        return values(
            [
                rows("budget", group="Global", source=key, scale=n, shift=0)[0]
                for n in [1, 2, 4, 8]
            ],
            "b",
        )

    bars(
        c,
        ["1°", "2°", "4°", "8°"],
        proj("zero"),
        proj("applied"),
        "Required on evaluated slope · 59 intervals",
    )
    d.axis("off")
    d.text(
        0.02, 0.85, "B   Material sensitivity", color=teal, fontsize=18, weight="bold"
    )
    d.text(
        0.02,
        0.7,
        "Fixed-state RMS falls in all three blocks.\nShared mapped levels limit validation.\nFast and spatial gaps largely remain.\n\nRetain zero as a named limiting case.\nNo replacement closure identified.",
        va="top",
        linespacing=1.6,
        fontsize=13,
    )
    save("response")


if __name__ == "__main__":
    plot()
