"""Report graphics from verified E04g-5a data (no temporal interpolation)."""

import matplotlib.pyplot as plt
import numpy as np
from e04g5a import HEMS, D, endpoint, read
from e04g5a_compare import folder
from e04g5a_limits import amplification
from matplotlib.colors import LogNorm

blue = "#126880"
red = "#bb482e"
gold = "#a7710d"
plt.rcParams.update(
    {
        "axes.spines.top": False,
        "axes.spines.right": False,
        "font.size": 10,
        "axes.titleweight": "bold",
        "axes.titlelocation": "left",
        "axes.labelcolor": "#243848",
        "text.color": "#182e40",
    }
)


def finish(f, key):
    f.savefig(D / f"e04g5a_{key}.png", dpi=155, bbox_inches="tight")
    plt.close(f)


def clocks():
    f, a = plt.subplots(figsize=(11, 4.4), layout="constrained")
    a.axis("off")
    a.set(xlim=(-2, 12.5), ylim=(-0.6, 5.6))
    a.set_title(
        "February 2008   /   29 days → 58 completed intervals of 12 hours", fontsize=15
    )
    for y, left, right, label, c in [
        (
            4.8,
            0,
            12,
            "Monthly heat flux + Ekman held fixed     •     control donors vary linearly",
            blue,
        ),
        (3.8, 0, 6, "1   Transport A", red),
        (2.8, 0, 12, "2   Thermal B    /    CN midpoint over the full interval", blue),
        (1.8, 6, 12, "3   Transport A", red),
    ]:
        a.barh(y, right - left, left=left, height=0.76, color=c)
        a.text(
            (left + right) / 2,
            y,
            label,
            ha="center",
            va="center",
            color="white",
            weight="bold",
        )
    for x in range(13):
        a.plot([x, x], [0.28, 0.6], color=blue)
        a.text(x, 0.02, str(x), ha="center")
    for x in range(12):
        a.annotate(
            "", (x + 1, 0.45), (x, 0.45), arrowprops=dict(arrowstyle="|-|", color=blue)
        )
    a.text(-1.95, 0.42, "Elapsed h", va="center")
    a.text(
        6,
        1.05,
        "6 + 6 equal substeps; each samples inflow at its start and end (SSP-RK2)",
        ha="center",
    )
    a.text(
        6,
        -0.53,
        "Only the completed A–B–A endpoint advances the coupled clock. Monthly output and checkpoint follow interval 58.",
        ha="center",
    )
    finish(f, "clock")


def limits(data):
    f, axes = plt.subplots(2, 2, figsize=(11, 6.3), layout="constrained")
    for i, h in enumerate(HEMS):
        z = np.load(D / (h + ".npz"))
        a = axes[i, 0]
        order = np.argsort(z["hours"])
        p = a.scatter(
            z["lon"],
            z["lat"],
            c=z["hours"],
            norm=LogNorm(0.9, 200),
            cmap="viridis_r",
            s=1,
            linewidths=0,
        )
        a.scatter(
            z["lon"][order[0]],
            z["lat"][order[0]],
            s=95,
            facecolors="none",
            edgecolors=red,
        )
        a.set(
            title=h.title() + "  /  local limit at CFL 0.25",
            xlabel="Longitude (°E)",
            ylabel="Latitude (°N)",
        )
        f.colorbar(p, ax=a, label="Hours", extend="max")
        a = axes[i, 1]
        for k, c in [("area", blue), ("volume", red)]:
            w = z[k][order]
            a.semilogx(
                z["hours"][order], np.cumsum(w) * 100 / w.sum(), label=k, color=c, lw=2
            )
        a.set(
            xlabel="Local limit (h)",
            ylabel="Cumulative support (%)",
            xlim=(0.9, 1000),
            title=h.title() + "  /  advected support",
        )
        a.legend(frameon=False)
        a.grid(alpha=0.2)
    finish(f, "limits")
    f, (a, b) = plt.subplots(1, 2, figsize=(11, 3.8), layout="constrained")
    x = np.logspace(-3, 4, 500)
    a.semilogx(x, np.exp(-x), color=blue, label="Exact")
    a.semilogx(x, amplification(x), color=red, label="CN")
    a.axhline(0, lw=0.6, color="gray")
    a.axvline(2, lw=0.8, ls=":", color="gray")
    a.set(
        title="Decay of one mode",
        xlabel="Rate × interval  (λΔ)",
        ylabel="Signed amplification",
    )
    a.legend(frameon=False)
    for h, c in zip(HEMS, [blue, red], strict=True):
        for k, ls in [("L_control", "--"), ("L0", "-")]:
            r = data["limits"][h]["thermal"][k]
            t = np.geomspace(0.01, 72, 200)
            b.semilogx(
                t, amplification(t * 3600 * r["fast"]), ls, color=c, label=h + " " + k
            )
    b.axhline(0, lw=0.6, color="gray")
    b.set(
        xlabel="Interval (h)",
        ylabel="CN amplification",
        title="Fastest estimated modes",
    )
    b.legend(frameon=False, fontsize=8, ncol=2)
    finish(f, "thermal")


def trade(data):
    f, axes = plt.subplots(2, 2, figsize=(11, 7), layout="constrained")
    hours = list(map(int, data["rows"]))
    rows = list(data["rows"].values())
    for k, c, label in [("n", blue, "Thermal solves"), ("steps", red, "RK2 substeps")]:
        axes[0, 0].plot(
            hours,
            [
                sum(
                    x[k]
                    for key, v in data["forecast"].items()
                    if key.endswith("/" + str(h))
                    for x in v
                )
                for h in hours
            ],
            "o-",
            label=label,
            color=c,
        )
    axes[0, 0].set(title="Annual primary work", ylabel="Both hemispheres · count")
    for k, c, label in [
        ("prediction", gold, "Model"),
        ("runtime", blue, "Integration"),
        ("wall", red, "Trial wall"),
    ]:
        axes[0, 1].plot(hours, [r[k] for r in rows], "o-", color=c, label=label)
    axes[0, 1].set(title="February–March 2008", ylabel="Seconds")
    for a in axes[0]:
        a.legend(frameon=False, fontsize=9)
        a.set(xlabel="Maximum interval (h)", xticks=hours)
    for a, k, title in zip(
        axes[1], ["volume", "contrast"], ["B0", "B0 minus control"], strict=True
    ):
        for h, r in zip(hours, rows, strict=True):
            x, y = r["runtime"], 100 * r[k]
            a.scatter(
                x,
                y,
                color=blue if data["fronts"][k][str(h)] == "frontier" else red,
                s=50,
            )
            a.annotate(
                str(h) + "h",
                (x, y),
                xytext=(5, 4),
                textcoords="offset points",
                fontsize=9,
            )
        a.margins(0.16)
        a.set(
            title=title + "  /  relative to 6 h",
            xlabel="Median integration (s)",
            ylabel="Volume relative RMS (%)",
        )
    for a in axes.flat:
        a.grid(alpha=0.2)
    finish(f, "trade")


def spatial():
    f, axes = plt.subplots(2, 2, figsize=(11, 6), layout="constrained")
    for i, h in enumerate(HEMS):
        import xarray as xr

        def file(tag, h=h):
            return folder(tag, "L0", h, "2008-03") / "states.nc"

        with xr.open_dataset(file("a6")) as ds:
            a = axes[i, 0]
            p = a.pcolormesh(
                ds.longitude,
                ds.latitude,
                abs(endpoint(file("a24")) - endpoint(file("a6"))),
                norm=LogNorm(1e-7, 1e-2),
                cmap="magma_r",
                shading="auto",
            )
            a.set(
                title=h.title() + "  /  24 vs 6 h · 1 April",
                xlabel="Longitude (°E)",
                ylabel="Latitude (°N)",
            )
            f.colorbar(p, ax=a, label="Absolute error (K)", extend="both")
        a = axes[i, 1]
        for tag, c in [("a12", blue), ("a24", red), ("a72", gold)]:
            rows = [
                r
                for r in read(D / "pairs" / ("a6-" + tag + "-common.json"))
                if r["h"] == h
            ]
            a.scatter(
                [r["seconds"] / 86400 for r in rows],
                [r["volume"]["rms_K"] * 1000 for r in rows],
                label=tag[1:] + " h",
                s=15,
                color=c,
            )
        a.set(
            title=h.title() + "  /  coincident states vs 6 h",
            xlabel="Elapsed days in February",
            ylabel="Volume RMS (mK)",
            yscale="log",
        )
        a.legend(frameon=False)
    finish(f, "space")


if __name__ == "__main__":
    data = read(D / "results.json")
    clocks()
    limits(data)
    trade(data)
    spatial()
