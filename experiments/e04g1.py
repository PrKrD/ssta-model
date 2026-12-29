"""Calibrate on the retained E04f roots. Run from repository root."""

import argparse
import json
import math
from hashlib import sha256
from pathlib import Path

from ssta_model.analysis.fidelity import pool
from ssta_model.analysis.fidelity_history import (
    admitted,
    compare,
    compatible,
    domain,
    exact_restart,
)
from ssta_model.analysis.pareto import frontier, timing
from ssta_model.file_identity import digest
from ssta_model.representative import calendar


def demo():
    rows = {}
    for name, times, error, memory, status in [
        ("A", [99, 100, 101], 0, 4, "exact"),
        ("B", [79, 80, 81], 1, 3, "evaluable"),
        ("C", [84, 85, 86], 2, 5, "evaluable"),
        ("D", [59, 60, 61], 4, 6, "evaluable"),
        ("E", [39, 40, 41], 1, 4, "unstable"),
        ("F", [49, 50, 51], None, 3, "insufficient"),
    ]:
        rows[name] = dict(
            workload="toy",
            scope="wall",
            status=status,
            memory=memory,
            error=error,
            **timing(times, 100),
        )
    return dict(
        rows=rows,
        error=frontier(rows, "toy", "wall", minimize=["error"], maximize=["speedup"]),
        resources=frontier(rows, "toy", "wall", minimize=["runtime", "memory"]),
    )


def analyse(out):
    repo = Path.cwd()
    data = repo / "runs/e04f"
    raw = Path("docs/engineering/e04f_results.json").read_bytes()
    if (
        sha256(raw).hexdigest()
        != "fd88aaa903d29eedded19c267a362231a91d5463a57a4c10404383b0550542cc"
    ):
        raise ValueError("Changed E04f authority")
    prior = json.loads(raw)
    pins = {k: v["pin"] for k, v in prior["annual"]["history"].items()}
    manifests = {k: admitted(data / k, v) for k, v in pins.items()}
    ref = manifests["native-annual"]
    root = data / "native-annual/output"
    for k, m in manifests.items():
        compatible(ref, m, backend_change=k == "numpy-annual")
    execution = ref["execution"]
    for path, identity in execution["source"]["files"].items():
        if digest(repo / path) != identity:
            raise ValueError(f"Changed qualification source: {path}")
    native = execution["native"]["implementation"]
    if (
        digest(data / "newcache/verified-v2" / (native["build"] + ".dylib"))
        != native["binary"]
    ):
        raise ValueError("Changed native binary")
    count = exact_restart(root, data / "native-split/output")
    result = dict(
        pins=pins,
        native=native,
        differences=dict(
            self="none",
            restart="native after July restart",
            numpy="NumPy backend",
            quarter="February 21600 s B0, same half-day control endpoints",
        ),
        restart_values=count,
        qualification_tree=prior["annual_tree"],
        synthetic=demo(),
        convention="C-R; kg/m3 1025, J/(kg K) 3990; right endpoints; relative floor 1e-14 K",
        unavailable=[
            "intra-month control and contrast",
            "fine control",
            "fine March-January",
            "paired annual timing replicates",
        ],
        days=366,
        source_revision=ref["execution"]["source"]["revision"],
        years_per_wall_day=86400 / prior["summary"]["wall"],
        reference=prior["summary"],
        numpy_anchor=prior["numpy_annual"],
        comparisons={},
    )
    domains = {h: domain(repo, ref, h) for h in ("north", "south")}
    for label, name in [
        ("self", "native-annual"),
        ("restart", "native-split"),
        ("numpy", "numpy-annual"),
        ("quarter", "native-annual"),
    ]:
        both = {}
        summary = result["comparisons"][label] = {}
        for h, (grid, masks) in domains.items():
            groups, regions, budgets = compare(
                root, data / name / "output", grid, masks, h, fine=label == "quarter"
            )
            print(label, h, flush=True)
            with (out / f"{label}-{h}.json").open("x") as stream:
                json.dump(dict(groups), stream, allow_nan=False)
            summary[h] = (
                dict(regions=regions, budgets=budgets)
                if label in ("numpy", "quarter")
                else {}
            )
            for k, rows in groups.items():
                both.setdefault(k, []).extend(rows)
                summary[h][k] = pool(rows)
                if label in ("self", "restart") and summary[h][k]["max_K"]:
                    raise ValueError("Expected exact agreement")
                if label == "numpy" and k == "B0":
                    for (_, x), month in zip(rows, calendar(True)[1:], strict=True):
                        old = prior["annual"]["rows"][f"L0/{h}/{month}"]
                        if x["max_K"] != old["np_max_K"] or not math.isclose(
                            x["volume"]["rms_K"],
                            old["np_rms_K"],
                            rel_tol=1e-14,
                            abs_tol=0,
                        ):
                            raise ValueError("Backend mismatch")
        summary["both"] = {}
        for k, rows in both.items():
            n = len(rows) // 2
            series = [pool([a, b]) for a, b in zip(rows[:n], rows[n:], strict=True)]
            summary["both"][k] = dict(
                pooled=pool(rows),
                terminal=series[-1],
                evolution_K=[x["volume"]["rms_K"] for x in series],
                bias_K=[x["volume"]["bias_K"] for x in series],
                terminal_heat_J=rows[n - 1][1]["heat_J"] + rows[-1][1]["heat_J"],
                terminal_absolute_heat_J=rows[n - 1][1]["absolute_heat_J"]
                + rows[-1][1]["absolute_heat_J"],
            )
    point = result["comparisons"]["self"]["both"]
    result["reference_point"] = dict(
        workload="E04f annual with prefix",
        scope="wall",
        status="exact",
        runtime=prior["summary"]["wall"],
        speedup=1.0,
        memory=prior["summary"]["peak"],
        storage=prior["summary"]["bytes"],
        area=point["B0"]["pooled"]["area"]["nrmse"],
        volume=point["B0"]["pooled"]["volume"]["nrmse"],
        maximum=point["B0"]["pooled"]["max_K"],
        contrast=point["contrast"]["pooled"]["volume"]["nrmse"],
    )
    with (out / "results.json").open("x") as stream:
        json.dump(result, stream, allow_nan=False, indent=2)
    return result


def figures(result, out):
    import matplotlib.pyplot as plt
    import numpy as np

    blue, orange = "#166480", "#bf501d"

    def panels(title):
        fig, axes = plt.subplots(1, 2, figsize=(10, 3.8), layout="constrained")
        fig.suptitle(title, weight="bold")
        for ax in axes:
            ax.spines[["top", "right"]].set_visible(False)
            ax.grid(alpha=0.2)
            ax.set_axisbelow(True)
        return fig, *axes

    def save(fig, name):
        fig.savefig(out / f"e04g1_{name}.png", dpi=155)
        plt.close(fig)

    v = result["comparisons"]
    annual = v["numpy"]["both"]["B0"]
    fine = v["quarter"]["both"]["February"]
    fig, a, b = panels("B0  /  volume RMS difference from native half-day")
    for ax, series, factor, unit, step, color in [
        (a, annual, 1e18, "10⁻¹⁸ K", 1, blue),
        (b, fine, 1e6, "µK", 0.5, orange),
    ]:
        y = np.array(series["evolution_K"]) * factor
        ax.plot(step * np.arange(1, len(y) + 1), y, color=color, marker=".")
        ax.set_ylim(bottom=0)
        ax.set_ylabel(unit)
    a.set(title="NumPy  ·  monthly endpoints", xlabel="Month number from February 2008")
    b.set(title="Quarter-day  ·  common half days", xlabel="Elapsed February days")
    save(fig, "evolution")

    fig, a, b = panels("February refinement  /  spatial concentration and signal")
    entries = [
        ("north", "Gulf Stream"),
        ("north", "strong_current_top_decile"),
        ("north", "Kuroshio"),
        ("south", "shallow"),
        ("south", "ACC"),
        ("north", "deep"),
    ]
    vals = [v["quarter"][h]["regions"][k]["volume"]["rms_K"] * 1e6 for h, k in entries]
    a.barh(
        [
            "Gulf Stream site",
            "N strong currents",
            "Kuroshio",
            "S shallow",
            "ACC",
            "N deep",
        ],
        vals,
        color=blue,
    )
    a.axvline(
        fine["pooled"]["volume"]["rms_K"] * 1e6,
        ls="--",
        color=orange,
        label="Both hemispheres",
    )
    a.invert_yaxis()
    a.legend(frameon=False)
    a.set(xlabel="Time-pooled volume RMS (µK)", title="B0  ·  58 common times")
    contrast = v["quarter"]["both"]["contrast"]
    b.bar(
        ["B0", "B0 − control"],
        [x["terminal"]["volume"]["percent"] for x in (fine, contrast)],
        color=[blue, orange],
        width=0.55,
    )
    b.set(title="1 March  ·  same control", ylabel="Volume NRMSE (%)")
    save(fig, "signal")

    fig, a, b = panels("Physical differences and a separate decision example")
    keys = [
        "air_sea_damping_J",
        "horizontal_advective_flux_J",
        "advection_divergence_correction_J",
        "obduction_damping_J",
        "heat_content_change_J",
    ]
    for h, offset, color in [("north", -0.18, blue), ("south", 0.18, orange)]:
        terms = v["quarter"][h]["budgets"]["B0"]["delta"]
        a.barh(
            np.arange(len(keys)) + offset,
            [terms[k] / 1e15 for k in keys],
            0.36,
            color=color,
            label=h,
        )
    a.set_yticks(
        range(len(keys)), ["Air–sea", "Flux", "Divergence", "Obduction", "Heat change"]
    )
    a.set(title="Measured  ·  February B0", xlabel="Quarter minus half day (10¹⁵ J)")
    a.legend(frameon=False)
    toy = result["synthetic"]
    for name, row in toy["rows"].items():
        status = toy["error"][name]
        if row["error"] is None:
            continue
        color = {"frontier": blue, "dominated": "gray", "unstable": orange}[status]
        b.scatter(
            row["error"],
            row["speedup"],
            marker="x" if status == "unstable" else "o",
            color=color,
        )
        b.annotate(
            name + " · " + status,
            (row["error"], row["speedup"]),
            xytext=(5, 4),
            textcoords="offset points",
            fontsize=9,
        )
    b.set(
        xlim=(-0.25, 5.8),
        ylim=(0.85, 2.8),
        title="Synthetic only  ·  F lacks evidence",
        xlabel="Toy error (lower is better)",
        ylabel="Toy speedup (×)",
    )
    save(fig, "budget")


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("name")
    name = parser.parse_args().name
    if not name.isidentifier():
        parser.error("Use a fresh simple run name")
    out = Path("runs/e04g1") / name
    out.mkdir(parents=True, exist_ok=False)
    figures(analyse(out), out)
