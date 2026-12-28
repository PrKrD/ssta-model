"""Low-frequency plates; no confidence interpretation of year ranges."""

import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
from a12 import D, read


def data(name):
    return pd.read_csv(D / (name + ".csv"))


blue, orange, teal, ink = "#30649a", "#bd5422", "#08786e", "#152c42"
plt.rcParams.update(
    {
        "axes.spines.top": False,
        "axes.spines.right": False,
        "axes.edgecolor": "#9eadb9",
        "text.color": ink,
        "axes.titlelocation": "left",
        "axes.titleweight": "bold",
        "font.size": 10,
        "axes.titlesize": 12,
        "legend.frameon": False,
        "axes.prop_cycle": plt.cycler(color=[blue, orange, teal, ink]),
    }
)
out = D / "figures"


def plate(title, note):
    fig, axes = plt.subplots(2, 2, figsize=(12, 8))
    fig.subplots_adjust(
        left=0.12, right=0.97, top=0.85, bottom=0.10, hspace=0.53, wspace=0.36
    )
    fig.text(0.05, 0.94, title, size=20, weight="bold")
    fig.text(0.05, 0.895, note, size=11)
    for ax in axes.flat:
        ax.set_axisbelow(True)
        ax.grid(axis="y", color="#e2e8ee")
    return axes.flat


def save(name):
    for suffix, dpi in [(".pdf", 220), (".png", 220), ("_preview.png", 65)]:
        plt.savefig(out / (name + suffix), dpi=dpi, bbox_inches="tight")
    plt.close()


names = ["Argo", "L0", "L_control"]
keys = ["fast", "inter", "slow"]
labels = ["<1 y", "1–7 y", ">7 y"]


def bars(ax, x, labs):
    for j, key in enumerate(names):
        ax.bar(
            np.arange(len(labs)) + 0.24 * (j - 1),
            x.loc[key],
            0.24,
            label=key.replace("_", " "),
        )
    ax.set_xticks(np.arange(len(labs)), labs)


def historical():
    a, b, c, d = plate(
        "01    The slow band contains only two matched bins",
        "Historical records • 2004–18 common extratropics, equal months. Power of each local series averaged with physical area.",
    )
    clock = data("clock")
    for j, n in enumerate([60, 132, 180, 479]):
        x = clock.query("n==@n and f<=.35")
        a.scatter(x.f, np.full(len(x), j), color=np.where(x.slow == 1, orange, blue))
    a.set_yticks(range(4), ["B · 60", "Modern · 132", "Matched · 180", "L · 479"])
    a.axvline(1 / 7, color=ink, ls=":")
    a.set_xlim(0, 0.35)
    a.set_xlabel("Cycles/year • orange: periods >7 years")
    a.set_title("A   Positive frequencies • months")
    x = data("bands").query(
        "window=='matched' and method=='box' and fit=='mean' and stat=='local' and scale==1"
    )
    t = x.query("domain=='Global'").set_index("field")
    bars(b, t[keys], labels)
    b.set_title("B   Absolute variance • K²")
    b.legend(fontsize=9)
    bars(c, t[[k + "_fraction" for k in keys]], labels)
    c.set_title("C   Fraction of each record’s variance")
    for j, key in enumerate(keys):
        z = (
            x.query("field=='L0'")
            .set_index("domain")
            .loc[["H_lt50", "H_50_150", "H_ge150"]]
        )
        d.bar(
            np.arange(3) + 0.24 * (j - 1), z[key + "_retention"], 0.24, label=labels[j]
        )
    d.set_xticks(range(3), ["<50 m", "50–<150 m", "≥150 m"])
    d.set_title("D   L0 / Argo variance by depth")
    d.legend(fontsize=8)
    save("historical")


def sensitivity():
    a, b, c, d = plate(
        "02    The deep control match depends on treatment",
        "Historical sensitivities • H ≥150 m in A and B; common extratropics in C and D. Connected aggregation is not wavelength.",
    )
    t = data("bands").query("window=='matched' and stat=='local'")
    x = t.query("domain=='H_ge150' and scale==1")
    cols = [
        ("mean", "box"),
        ("calendar", "box"),
        ("joint", "box"),
        ("mean", "hann"),
        ("mean", "dpss"),
    ]
    y = pd.concat(
        [x.query("fit==@f and method==@m").set_index("field").slow for f, m in cols],
        axis=1,
    )
    bars(a, y, ["Original", "Calendar", "Joint", "Hann", "DPSS"])
    a.set_title("A   Deep slow variance • K²")
    a.legend(ncol=3, fontsize=8, loc="upper center")
    a.set_ylim(0, 0.052)
    z = data("curves").query(
        "window=='matched' and domain=='H_ge150' and method=='box' and fit=='mean' and k in [1,2]"
    )
    bars(
        b,
        z.pivot(index="field", columns="k", values="local"),
        ["15 years", "7.5 years"],
    )
    b.set_title("B   Contributions of the two bins • K²")
    q = t.query(
        "domain=='Global' and field=='L0' and method=='box' and fit=='mean'"
    ).sort_values("scale")
    for j, k in enumerate(keys):
        c.plot(q.scale, q[k + "_retention"], "o-", label=labels[j])
    c.set_xticks([1, 2, 4, 8])
    c.set_xlabel("Connected aggregation • degrees")
    c.set_title("C   L0 / Argo local power")
    c.legend(ncol=3, fontsize=8)
    lag = (
        data("lags")
        .query("domain=='Global' and window=='matched' and fit=='mean'")
        .set_index("field")
    )
    for key in names:
        ks = [1, 3, 6, 12, 24, 36]
        d.plot(
            ks,
            lag.loc[key, ["local" + str(i) for i in ks]],
            "o-",
            label=key.replace("_", " "),
        )
    d.set_xlabel("Lag • months")
    d.set_title("D   Mean local Pearson correlation")
    d.axhline(0, color=ink, ls=":")
    save("sensitivity")


def samples():
    a, b, c, d = plate(
        "03    Window dependence and thermal filtering",
        "A–B: overlapping model windows, not independent samples. C–D: isolated analytical response, not the historical operator.",
    )
    t = data("windows").query("domain=='Global' and fit=='mean'")
    for key in names[1:]:
        z = t[t.field == key]
        x = z.query("n==180")
        a.plot(
            x.start.str[:4].astype(int), x.slow, "o-", ms=3, label=key.replace("_", " ")
        )
        g = z.groupby("n").inter
        b.errorbar(
            g.mean().index / 12,
            g.mean(),
            yerr=[g.mean() - g.min(), g.max() - g.mean()],
            fmt="o",
            capsize=4,
        )
    a.set_title("A   Slow power • 15-year windows, K²")
    a.set_xlabel("First year • last window starts in 2004")
    a.legend(fontsize=8)
    b.set_title("B   Interannual power • mean and span, K²")
    b.set_xlabel("Window length • years")
    x = data("thermal").groupby("H").first()
    c.bar(np.arange(4) - 0.17, x.tau, 0.34, label="Relaxation")
    c.bar(np.arange(4) + 0.17, x.half, 0.34, label="Half-power period")
    c.set_xticks(range(4), x.index)
    c.set_xlabel("H • metres")
    c.set_title("C   Different thermal clocks • years")
    c.legend(fontsize=8)
    p = np.geomspace(0.2, 50, 300)
    for h, tau in x.tau.items():
        d.semilogx(p, 1 / (1 + (2 * np.pi * tau / p) ** 2), label=str(h) + " m")
    d.axhline(0.5, ls=":", color=ink)
    d.set_xlabel("Period • years")
    d.set_title("D   Continuous power gain / DC gain")
    d.legend(fontsize=8)
    save("windows")


def simulation():
    a, b, c, d = plate(
        "04    The model distribution and the ocean are different targets",
        "Synthetic Gaussian controls • 1,000 trials per design. Error bars in A span the middle 95% of estimates, not confidence limits.",
    )
    r = data("recovery")
    x = r.query(
        "case=='mix' and fit=='mean' and metric=='slow' and members==1 and months in [120,180,479,1200,3000,12000]"
    )
    a.errorbar(
        np.arange(len(x)),
        x["median"],
        yerr=[x["median"] - x.lo, x.hi - x["median"]],
        fmt="o",
        capsize=4,
    )
    a.axhline(x.target.iloc[0], color=orange, ls=":", label="Population")
    a.set_xticks(range(len(x)), [f"{i / 12:.1f}" for i in x.months])
    a.set_title("A   Mixture slow power • K²")
    a.set_xlabel("Years per record")
    a.legend()
    z = data("trends").query(
        "case in ['strong','trend','mix'] and months<=479 and fit.isna()"
    )
    for k, y in z.groupby("case"):
        b.plot(y.months, y.exceed, "o-", label=k)
    b.set_title("B   Probability |slope| ≥0.02 K/year")
    b.set_xlabel("Months per record")
    b.legend(fontsize=8)
    z = r.query(
        "case=='mix' and fit=='mean' and metric=='fifteen30' and (members>1 or months==12000)"
    )
    for i, (_, y) in enumerate(z.iterrows()):
        c.bar(i, y.success, color=orange if y.shared else blue)
    c.axhline(0.8, color=ink, ls=":")
    c.set_xticks(
        range(7),
        ["10×100", "shared", "4×250", "shared", "2×500", "shared", "1×1000"],
        rotation=20,
    )
    c.set_ylim(0, 1)
    c.set_title("C   Within 30% of 15–30 y power")
    c.set_xlabel("Members × years • orange shares half the variance")
    d.axis("off")
    d.set_title("D   Scope of historical claims")
    for j, (k, v) in enumerate(read(D / "decision.json")["claims"].items()):
        d.text(0.02, 0.85 - 0.15 * j, k, transform=d.transAxes)
        d.text(
            0.65,
            0.85 - 0.15 * j,
            v,
            color={"Observed": teal, "Conditional": blue, "Unresolved": orange}[v],
            weight="bold",
            transform=d.transAxes,
        )
    save("simulation")


if __name__ == "__main__":
    out.mkdir()
    historical()
    sensitivity()
    samples()
    simulation()
