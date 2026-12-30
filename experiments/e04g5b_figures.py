"""Plot measured schedules, completed states, and separate controlled responses."""

import matplotlib.pyplot as plt
import numpy as np
from e04g5b import D, read
from e04g5b_compare import controls, months

BLUE = "#14677d"
RED = "#b94024"
GOLD = "#a16b08"
PURPLE = "#64499c"
COLORS = [BLUE, RED, GOLD, PURPLE]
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
    for a in f.axes:
        a.grid(alpha=0.18)
        if a.get_legend_handles_labels()[0]:
            if key == "modes":
                a.legend(
                    loc="upper center",
                    bbox_to_anchor=(0.5, -0.23),
                    ncol=4,
                    frameon=False,
                    fontsize=8,
                )
            else:
                a.legend(frameon=False, fontsize=8)
    f.savefig(D / f"e04g5b_{key}.png", dpi=160, bbox_inches="tight")
    plt.close(f)


def transport():
    f, axes = plt.subplots(2, 2, figsize=(11, 6.6), layout="constrained")
    targets = np.linspace(0.125, 0.5, 2001)
    for h, c in zip(("north", "south"), COLORS):
        for hours, ls in ((12, "-"), (24, "--")):
            plan = controls()["clocks"][h + "/" + str(hours)][0]
            rate = plan["cfl"] * 2 * plan["sub"] / plan["dt"]
            a = axes[0, 0]
            a.plot(
                targets,
                48 / hours * np.ceil(rate * hours * 1800 / targets),
                ls,
                color=c,
                label=f"{h} {hours} h",
            )
        for a, name, key, title, unit in [
            (
                axes[0, 1],
                "developed",
                "rms",
                "Transport of July fields",
                "Volume RMS vs .125 (µK)",
            ),
            (
                axes[1, 0],
                "pulse",
                "peak",
                "Compact pulse · extra peak loss",
                "Peak at .125 minus peak (mK)",
            ),
            (
                axes[1, 1],
                "pulse",
                "width_cells",
                "Compact pulse · spreading",
                "Width change (10⁻³ cells)",
            ),
        ]:
            rows = list(controls()["tests"][h][name].values())
            y = np.array([v[key] for v in rows])
            y = (
                y * 1e6
                if key == "rms"
                else (y - y[0]) * (-1000 if key == "peak" else 1000)
            )
            a.plot([v["cfl"][0] for v in rows], y, "o-", c=c, label=h)
            a.set(title=title, ylabel=unit, xlabel="Achieved absolute CFL")
    axes[0, 0].set(
        title="Integer schedule · per simulated day",
        ylabel="RK2 substeps",
        xlabel="Target CFL",
    )
    f.suptitle(
        "Coupled clocks (top left) and isolated 48-hour transport", weight="bold"
    )
    finish(f, "transport")


def risk():
    f, axes = plt.subplots(2, 2, figsize=(11, 6.5), layout="constrained")
    axes[0, 0].plot(
        np.arange(1, 30),
        np.array(controls()["history"]["p99"]) * 1000,
        color=RED,
        marker=".",
    )
    axes[0, 0].set(
        title="V02 · February 1980 · fixed daily donors", xlabel="Completed days"
    )
    for a, mode, title in zip(
        axes.flat[1:],
        "asn",
        [
            "Feb–Mar · zero start",
            "Aug–Sep · common July state",
            "Dec–Jan · common November state",
        ],
        strict=True,
    ):
        for key, c in zip(["12250", "24250", "12500", "24500"], COLORS, strict=True):
            rows = read(D / "pairs" / f"{mode}06250-{mode}{key}.json")["gate"]["series"]
            pairs = [
                (np.datetime64(t), v * 1000)
                for name, t, _, v, _ in rows
                if name == "north/Gulf Stream"
            ]
            a.plot(
                [
                    float(
                        (t - np.datetime64(months(mode)[0], "D"))
                        / np.timedelta64(1, "D")
                    )
                    for t, _ in pairs
                ],
                [v for _, v in pairs],
                color=c,
                label=key[:2] + " h / " + key[2:],
                lw=1.6,
            )
        a.set(title=title, xlabel="Completed days")
    for a in axes.flat:
        a.axhline(10, ls=":", color="black")
        a.set(ylabel="Gulf Stream area p99 (mK)", ylim=(0, None))
    f.suptitle(
        "Against 6 h / .25 · current controls regenerated · CFL labels in thousandths",
        weight="bold",
    )
    finish(f, "risk")


def stiff():
    f, axes = plt.subplots(2, 2, figsize=(11, 6.6), layout="constrained")
    for i, h in enumerate(["north", "south"]):
        a, b = axes[i]
        for c, hour in zip(COLORS, [1, 6, 12, 24], strict=True):
            rows = read(D / "checker.json")[h][str(hour)]
            a.plot(
                np.arange(len(rows) + 1) * hour,
                [1] + [x[0] for x in rows],
                "o-",
                ms=3,
                color=c,
                label=str(hour) + " h",
            )
        for key, c in zip(["06250", "12250", "24250"], COLORS):
            rows = read(D / ("n" + key) / "modes.json")[h]["completed"][0]["projection"]
            b.plot(
                np.linspace(0, 31, len(rows)),
                np.array(rows)[:, -1],
                ".-",
                ms=3,
                color=c,
                label=key[:2] + " h",
            )
        a.set(
            xlabel="Elapsed hours",
            ylabel="Signed overlap / initial",
            title=h.title() + " · synthetic checkerboard",
        )
        b.set(
            xlabel="December · elapsed days",
            ylabel="Peak-normalised coefficient (K)",
            title=h.title() + " · forced B0, fastest mode",
        )
        b.ticklabel_format(axis="y", style="sci", scilimits=(0, 0))
    finish(f, "modes")


def performance(data):
    f, axes = plt.subplots(2, 2, figsize=(11, 7), layout="constrained")
    rows = data["rows"]
    for a, k, title in zip(
        axes.flat,
        ["volume", "contrast", "p99", "prediction"],
        [
            "B0 volume relative RMS (%)",
            "Contrast volume relative RMS (%)",
            "Worst regional p99 (mK)",
            "Predicted integration (s)",
        ],
        strict=True,
    ):
        for hours, c in zip(["06", "12", "18", "24"], COLORS, strict=True):
            v = [(tag, x) for tag, x in rows.items() if tag.startswith("a" + hours)]
            a.scatter(
                [x["runtime"] for _, x in v],
                [x[k] * (1000 if k == "p99" else 1) for _, x in v],
                color=c,
                label=hours + " h",
                s=27,
            )
            for tag, x in v:
                if tag[3:] in ["250", "500"] and hours in ("12", "24"):
                    a.annotate(
                        tag[3:],
                        (x["runtime"], x[k] * (1000 if k == "p99" else 1)),
                        xytext=(2, 7 if tag[3:] == "250" else -11),
                        textcoords="offset points",
                        fontsize=8,
                        color=c,
                    )
        a.set(title=title, xlabel="Feb–Mar median integration (s)")
        a.margins(0.18)
        if k == "prediction":
            a.plot(a.get_xlim(), a.get_xlim(), ls=":", color="gray")
    f.suptitle(
        "Short screen vs 6 h / .125  •  labels show CFL thousandths", weight="bold"
    )
    finish(f, "frontier")


def annual():
    f, axes = plt.subplots(2, 2, figsize=(11, 6.7), layout="constrained")
    for tag, c in zip(["y24250", "y12500", "y24500", "y18500"], COLORS, strict=True):
        v = read(D / "pairs" / ("y12250-" + tag + ".json"))
        for a, h in zip(axes[0], ["north", "south"], strict=True):
            rows = [v["records"][h + "/" + m + "/B0"] for m in months(tag)]
            a.plot(
                range(12),
                [r["volume"]["rms_K"] * 1000 for r in rows],
                ".-",
                color=c,
                label=tag[1:3] + " h / " + tag[3:],
            )
            a.set(title=h.title() + " · B0 error", ylabel="Volume RMS (mK)")
        axes[1, 0].plot(
            range(12),
            [
                sum(
                    v["records"][h + "/" + m + "/B0"]["heat_J"]
                    for h in ("north", "south")
                )
                / 1e18
                for m in months(tag)
            ],
            ".-",
            color=c,
            label=tag[1:3] + " h / " + tag[3:],
        )
    axes[1, 0].set(title="B0 · signed heat difference", ylabel="Combined (10¹⁸ J)")
    v = read(D / "pairs/interaction-y24500.json")
    for k, c, name in zip(
        range(4), COLORS, ["Coupling", "CFL", "Joint", "Interaction"], strict=True
    ):
        axes[1, 1].plot(
            range(12),
            [
                x["rms"][k] * 1000
                for x in v
                if x["name"] == "Gulf Stream" and x["weight"] == "area"
            ],
            ".-",
            color=c,
            label=name,
        )
    axes[1, 1].set(title="Gulf Stream · 24 h / .50", ylabel="Area RMS (mK)")
    for a in axes.flat:
        a.set(
            xticks=range(12),
            xticklabels="F M A M J J A S O N D J".split(),
            xlabel="Month end · Feb 2008 to Jan 2009",
        )
    f.suptitle(
        "Continuous trajectories vs 12 h / .25  •  labels show CFL thousandths",
        weight="bold",
    )
    finish(f, "annual")


if __name__ == "__main__":
    transport()
    risk()
    stiff()
    performance(read(D / "results.json"))
    annual()
