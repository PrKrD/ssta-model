"""Plot measured scopes and extrapolations without combining power regimes."""

import matplotlib.pyplot as plt
import numpy as np
from e04g4d import D, read

KEYS = "HRABCDE"
COLORS = ["#63717c", "#416087", "#416087", "#416087", "#008373", "#008373", "#008373"]


def finish(fig, key):
    fig.savefig(D / f"e04g4d_{key}.png", dpi=155, bbox_inches="tight")
    plt.close(fig)


def speed(t):
    fig, (a, b, c) = plt.subplots(1, 3, figsize=(12, 4), layout="constrained")
    for j, k in enumerate(KEYS):
        for metric, dy, color in [
            ("wall", -0.13, COLORS[j]),
            ("integration", 0.13, "#d28c36"),
        ]:
            x = t[k][metric]
            a.plot([x[0], x[3]], [j + dy] * 2, lw=2, color=color)
            a.scatter(x[1], j + dy, s=34, color=color)
    a.set_yticks(range(7), list(KEYS))
    a.invert_yaxis()
    a.set_title("Service wall • integration (gold)")
    a.set_xlabel("Seconds · median and range")
    for keys, label, color in [("RAB", "CG", "#416087"), ("CDE", "Direct", "#008373")]:
        b.plot(
            ["Native", "Stream", "Cached"],
            [t[k]["wall"][1] for k in keys],
            "o-",
            label=label,
            color=color,
        )
    b.legend()
    b.set_title("Factorial · wall seconds")
    for i, k in enumerate(KEYS):
        v = t[k]
        c.scatter(
            v["rss"][1] / 2**20,
            v["wall"][1],
            s=45 * (v["setup"][1] + v["matrix_setup"][1]),
            color=COLORS[i],
            alpha=0.78,
        )
        c.annotate(
            k,
            (v["rss"][1] / 2**20, v["wall"][1]),
            xytext=(0, 8 if k not in "AE" else -14),
            textcoords="offset points",
            ha="center",
        )
    c.margins(0.18)
    c.set_title("Wall seconds · area ∝ setup")
    c.set_xlabel("Peak process RSS (MiB)")
    finish(fig, "speed")


def costs(t, p):
    fig, (a, b) = plt.subplots(1, 2, figsize=(11, 4.7), layout="constrained")
    offsets = np.zeros(len(KEYS))
    for metric, label, color in zip(
        (
            "advection_except_probe",
            "implicit_except_record",
            "advection_probe",
            "solver_record",
            "cell_diagnostics",
            "stage_monitor",
            "coupling_other",
            "output",
            "audit",
            "setup",
            "outside",
        ),
        (
            "A",
            "B",
            "A observer",
            "solve report",
            "cell budgets",
            "monitor",
            "coupling",
            "output",
            "audit",
            "setup",
            "other",
        ),
        (
            "#135d65",
            "#35689a",
            "#45a79b",
            "#76a5ca",
            "#ccb05b",
            "#bd7049",
            "#985977",
            "#8d84ae",
            "#657175",
            "#a6acae",
            "#d6dcdf",
        ),
        strict=True,
    ):
        values = np.array([t[k][metric][1] for k in KEYS])
        a.barh(list(KEYS), values, left=offsets, color=color, label=label, height=0.7)
        offsets += values
    a.invert_yaxis()
    a.set_title("Full-service seconds · two-run means")
    a.legend(ncol=4, fontsize=7, loc="upper center", bbox_to_anchor=(0.5, -0.06))
    for k, color in zip(
        "HRCD", ["#63717c", "#416087", "#b46726", "#008373"], strict=True
    ):
        b.plot(
            list(p[k]),
            [v["decadal"] / 3600 for v in p[k].values()],
            "o-",
            color=color,
            label=f"{k}  {t['H']['integration'][1] / t[k]['integration'][1]:.2f}×",
        )
    b.set_yscale("log")
    b.set_title("Projected integration hours · decadal checks")
    b.set_xlabel("Simulated years · final point serial members")
    b.legend(title="Annual integration", fontsize=8, title_fontsize=8)
    finish(fig, "costs")


def errors(sc, t):
    fig, (a, b, c) = plt.subplots(1, 3, figsize=(12, 4), layout="constrained")
    for j, k in enumerate(KEYS[1:]):
        v = sc[k]
        x = t[k]["wall"][1]
        y = v["pool"]["both/B0"]["volume"]["nrmse"]
        a.scatter(x, y, color=COLORS[j + 1])
        a.annotate(
            k, (x, y), xytext=(0, -13 if k in "EB" else 7), textcoords="offset points"
        )
    a.margins(0.18)
    a.set_title("B0 volume NRMSE vs E04f")
    a.set_xlabel("Trial wall seconds")
    for k, color in zip("BDE", ["#416087", "#008373", "#bc652a"], strict=True):
        b.plot(
            range(12),
            [v[0] * 1e15 for v in sc[k]["series"]["B0"]],
            label=k,
            color=color,
            marker=".",
        )
    b.set_xticks(range(12), list("FMAMJJASONDJ"))
    b.set_title("Monthly volume RMS · 10⁻¹⁵ K")
    b.legend()
    keys = sorted(sc["D"]["regional"], key=sc["D"]["regional"].get)[-7:]
    c.barh(
        [v.replace("/B0/", " · ") for v in keys],
        [sc["D"]["regional"][k] * 1e15 for k in keys],
        color="#008373",
    )
    c.set_title("D · regional RMS · 10⁻¹⁵ K")
    finish(fig, "fidelity")


if __name__ == "__main__":
    plt.rcParams.update(
        {
            "axes.spines.top": False,
            "axes.spines.right": False,
            "axes.titleweight": "bold",
            "axes.titlesize": 10,
            "font.size": 9,
        }
    )
    data = read(D / "results.json")
    speed(data["times"])
    costs(data["times"], data["projections"])
    errors(data["science"], data["times"])
