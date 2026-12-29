"""E04g-2 cost, completeness and accuracy analysis of the retained experiment."""

import json
import pstats
from collections import Counter
from pathlib import Path
from statistics import median
from time import perf_counter

import numpy as np
import xarray as xr
from e04g2_compare import DETAIL, PIN, REFERENCE, TAIL, check

from ssta_model.analysis.fidelity_history import admitted, domain
from ssta_model.analysis.pareto import frontier, timing
from ssta_model.analysis.refinement import percentile
from ssta_model.file_identity import digest
from ssta_model.monthly_audit import read
from ssta_model.monthly_diagnostics import quantiles

D = Path("runs/e04g2")


def profile(name):
    stats = pstats.Stats(str(D / (name + ".prof")))
    selected = {
        "sample",
        "roughness",
        "rms",
        "gradient_magnitude",
        "spherical_gradient",
        "high_mode",
        "_contrast_support",
        "implicit_increments",
        "_forcing_increments",
        "solver_record",
        "weighted_percentiles",
        "weighted_stats",
        "quantiles",
        "percentile",
        "refinement_reports",
        "_observe_faces",
        "write_json",
        "verify",
        "audit_case",
        "reduce",
        "expand",
        "exchange",
        "accumulate",
        "domains",
        "content",
        "__call__",
        "accept",
        "advance_month",
    }
    result = {}
    for (f, line, k), (_, n, own, total, _) in stats.stats.items():
        path = Path(f)
        if ("ssta_model" in path.parts and k in selected) or (path.name, k) in {
            ("dataset.py", "to_netcdf"),
            ("fromnumeric.py", "argsort"),
            ("fromnumeric.py", "cumsum"),
        }:
            result[path.name + ":" + k] = dict(n=n, self_s=own, inclusive_s=total)
    return result


def clocks(root, kind):
    run = read(D / (root.name + "-" + kind + ".json"))
    stamps = {(event.split("_")[0], i): t for event, i, t in run.pop("events")}
    parts = Counter()
    for path in (root / "output").rglob("performance.json"):
        obs = read(path)
        parts.update(obs["exclusive_integration_seconds"])
        feb = path.parent.name == "2008-02"
        parts["feb_s" if feb else "ordinary_s"] += obs["integration_seconds"]
        parts["output"] += obs["output_seconds"]

    def spans(start, end, first=0):
        return sum(
            t - stamps[start, i]
            for (event, i), t in stamps.items()
            if event == end and i >= first
        )

    parts["accept"] = spans("validated", "computed")
    parts["ordinary_validation"] = spans("validation", "validated", 4)
    parts["integration"] = parts["feb_s"] + parts["ordinary_s"]
    parts["advance"] = parts["advection_except_probe"] + parts["implicit_except_record"]
    parts["diagnostics"] = sum(
        parts[k]
        for k in (
            "cell_diagnostics",
            "advection_probe",
            "solver_record",
            "stage_monitor",
        )
    )
    parts["rest"] = run["wall"] - sum(
        parts[k] for k in ("integration", "output", "accept", "ordinary_validation")
    )
    if kind == "annual":
        parts["years_day"] = 86400 / run["wall"]
    return dict(run, **parts)


def cadence():
    """Use only the original records. Subsample independently within each month."""
    report = {}
    for group in ("primary", "fine"):
        groups = []
        for path in sorted((REFERENCE / "output").rglob("monitor.json")):
            if ("numerical_verification" in path.parts) != (group == "fine"):
                continue
            groups.append((read(path), read(path.parent / "solves.json")))
        report[group] = {}
        for label, days in (
            ("stage", 0),
            ("completed", None),
            ("daily", 1),
            ("weekly", 7),
            ("monthly", 31),
        ):
            result = report[group][label] = {}
            for k in (*DETAIL, "minimum_K", "maximum_K", *TAIL):
                all_values = []
                kept = []
                peak_loss = []
                for stages, solves in groups:
                    rows = solves if k in TAIL else stages
                    step = len(rows) // len(solves)
                    stride = (
                        1
                        if days == 0
                        else step
                        if days is None
                        else step * round(days * 86400 / solves[0]["dt_seconds"])
                    )
                    v = np.array([r[k] for r in rows])
                    if k == "high_mode_projection_K":
                        v = abs(v)
                    if k == "minimum_K":
                        v = -v
                    ix = np.union1d(np.arange(stride - 1, len(v), stride), [len(v) - 1])
                    sample = v[ix]
                    all_values.extend(v)
                    kept.extend(sample)
                    peak_loss.append(float(v.max() - sample.max()))
                result[k] = dict(
                    count=len(kept),
                    peak=float(max(kept)) * (-1 if k == "minimum_K" else 1),
                    mean=float(np.mean(kept)) * (-1 if k == "minimum_K" else 1),
                    max_monthly_miss=max(peak_loss),
                    missed_months=sum(x > 0 for x in peak_loss),
                )
    return report


def histogram(v, w, probs, bins=256):
    """Experimental equal-width, within-bin uniform interpolation; never a verifier."""
    good = np.isfinite(v) & np.isfinite(w) & (w > 0)
    v, w = v[good], w[good]
    if not v.size:
        return [None] * len(probs)
    lo, hi = v.min(), v.max()
    if lo == hi:
        return [float(lo)] * len(probs)
    index = np.minimum(((v - lo) * (bins / (hi - lo))).astype(int), bins - 1)
    c = np.cumsum(np.bincount(index, weights=w, minlength=bins))
    targets = np.asarray(probs) * c[-1]
    i = np.searchsorted(c, targets)
    prev = np.where(i == 0, 0, c[i - 1])
    return (lo + (i + (targets - prev) / (c[i] - prev)) * (hi - lo) / bins).tolist()


def statistics():
    ref = admitted(REFERENCE, PIN)
    result = {}
    for h in ("north", "south"):
        grid, _ = domain(Path.cwd(), ref, h)
        wet = grid["active"]
        w = grid["area"][wet]

        def values(folder):
            with xr.open_dataset(REFERENCE / "output" / folder / "states.nc") as ds:
                return ds.temperature_anomaly[-1].values[wet]

        feb = Path("L0") / h / "2008-02"
        for label, v in [
            ("march", values(Path("L0") / h / "2008-03")),
            (
                "refinement",
                abs(values(feb) - values(Path("numerical_verification") / feb)),
            ),
        ]:
            methods = {
                "histogram": lambda: histogram(
                    v, w, [0.95, 0.99] if label == "refinement" else [0.01, 0.5, 0.99]
                )
            }
            if label == "march":
                methods["exact"] = lambda: quantiles(v, w)
            else:
                methods["exact"] = lambda: percentile(v, w, [95, 99])
                methods["separate"] = lambda: [
                    percentile(v, w, [p])[0] for p in (95, 99)
                ]
            outputs = {k: np.asarray(fn()) for k, fn in methods.items()}
            if "separate" in outputs:
                np.testing.assert_array_equal(outputs["exact"], outputs["separate"])
            times = {k: [] for k in methods}
            for i in range(7):
                for k in list(methods)[:: (-1 if i % 2 else 1)]:
                    start = perf_counter()
                    for _ in range(5):
                        methods[k]()
                    times[k].append((perf_counter() - start) / 5)
            error = outputs["histogram"] - outputs["exact"]
            sd = np.sqrt(np.average((v - np.average(v, weights=w)) ** 2, weights=w))
            result[h + "_" + label] = dict(
                n=len(w),
                sd_K=float(sd),
                exact_K=outputs["exact"].tolist(),
                hist_error_K=error.tolist(),
                error_over_sd=(error / sd).tolist(),
                seconds={k: median(t) for k, t in times.items()},
            )
    for label, v, w in [
        ("small", [0, 10], [1, 3]),
        ("constant", [2, 2, 2], [1, 2, 3]),
        ("ties", [0, 0, 1, 1, 1, 3], [1, 1, 1, 2, 3, 1]),
        ("outlier", [0] * 999 + [100], [1] * 1000),
        ("invalid", [np.nan, 1, 3, 2], [1, 1, 0, np.inf]),
    ]:
        v, w = np.array(v, float), np.array(w, float)
        exact = quantiles(v, w)
        estimate = histogram(v, w, [0.01, 0.5, 0.99])
        result["toy_" + label] = dict(
            exact_K=exact, hist_error_K=(np.asarray(estimate) - exact).tolist()
        )
    return result


def benchmark():
    result = {}
    for mode, name in (
        ("base", "reference"),
        ("full", "optimized"),
        ("daily", "daily"),
    ):
        short = [clocks(D / f"{mode}{i}", "short") for i in range(1, 4)]
        result[mode] = dict(annual=clocks(D / name, "annual"), short=short)
    for mode, v in result.items():
        v["timings"] = {}
        for key in (
            "wall",
            "integration",
            "ordinary_s",
            "feb_s",
            "diagnostics",
            "output",
        ):
            base = [x[key] for x in result["base"]["short"]]
            samples = [x[key] for x in v["short"]]
            ratios = [a / b for a, b in zip(base, samples, strict=True)]
            v["timings"][key] = dict(
                timing(samples, median(base)),
                paired=ratios,
                paired_median=median(ratios),
            )
        v["annual"]["wall_ratio"] = (
            result["base"]["annual"]["wall"] / v["annual"]["wall"]
        )
    return result


def selection(bench, verified, loss):
    rows = {}
    for mode, name in (
        ("base", "reference"),
        ("full", "optimized"),
        ("daily", "daily"),
    ):
        v = bench[mode]["annual"]
        check_result = verified[name]
        data = check_result["counts"]
        row = dict(
            workload=check_result["reporting"],
            scope="annual",
            status="exact",
            runtime=v["wall"],
            memory=v["peak"],
            maximum=check_result["both"]["B0"]["max_K"],
            speedup=v["wall_ratio"],
            retained=data["details"] / data["stages"],
            gradient_miss=loss["primary"]["daily" if mode == "daily" else "stage"][
                DETAIL[0]
            ]["max_monthly_miss"],
        )
        rows[mode] = row
    return dict(
        rows=rows,
        **{
            workload: {
                k: frontier(rows, workload, "annual", minimize=keys)
                for k, keys in {
                    "resources": ["runtime", "memory"],
                    "state": ["runtime", "maximum"],
                    "observations": ["runtime", "gradient_miss"],
                }.items()
            }
            for workload in ("full", "daily")
        },
    )


def verify_all():
    verified = {}
    for name in [
        "reference",
        "optimized",
        "daily",
        "fullsplit",
        "dailysplit",
        "profile",
        "fastprofile",
        "dailyprofile",
        *[f"{mode}{i}" for mode in ("base", "full", "daily") for i in (1, 2, 3)],
    ]:
        root = D / name
        pin = digest(root / "output/inputs.json")
        annual = name in ("reference", "optimized", "daily")
        # E04g-1 scores also cover regional support and contrast. Repeated short
        # histories need only exact comparisons, not another statistical pass.
        result = check(
            root,
            pin,
            "daily" if name.startswith("daily") else "full",
            annual=annual,
            restart=name.endswith("split"),
            metrics=annual,
        )
        print(name, result["counts"], flush=True)
        verified[name] = result
    return verified


def analyse(out):
    verified = verify_all()
    loss = cadence()
    bench = benchmark()
    profiles = {
        k: dict(profile=profile(k), measured=clocks(D / k, "profile"))
        for k in ("profile", "fastprofile", "dailyprofile")
    }
    result = dict(
        reference_pin=PIN,
        build=read(D / "pin.json"),
        bench=bench,
        verified=verified,
        loss=loss,
        statistics=statistics(),
        profiles=profiles,
        pareto=selection(bench, verified, loss),
    )
    with (out / "results.json").open("x") as f:
        json.dump(result, f, indent=2, allow_nan=False)
    return result


def figures(result, out):
    import matplotlib.pyplot as plt

    names = ["Original", "Full", "Daily"]
    modes = ["base", "full", "daily"]
    colors = ["#576475", "#166480", "#bf501d"]

    def panels(title):
        fig, axes = plt.subplots(1, 2, figsize=(10, 3.8), layout="constrained")
        fig.suptitle(title, weight="bold")
        for ax in axes:
            ax.spines[["top", "right"]].set_visible(False)
            ax.grid(axis="y", alpha=0.2)
            ax.set_axisbelow(True)
        return fig, *axes

    def save(fig, name):
        fig.savefig(out / f"e04g2_{name}.png", dpi=155)
        plt.close(fig)

    bench = result["bench"]
    years = [bench[m]["annual"] for m in modes]
    fig, a, b = panels("Native annual execution  /  measured wall time")
    base = np.zeros(3)
    for k, label, c in zip(
        (
            "advance",
            "diagnostics",
            "coupling_other",
            "output",
            "ordinary_validation",
            "accept",
            "rest",
        ),
        (
            "Advancement",
            "Diagnostics",
            "Coupling",
            "Output",
            "Validation¹",
            "Acceptance",
            "Other²",
        ),
        ("#16566c", "#d57039", "#a3c6c1", "#7884aa", "#d7b662", "#272236", "#c9cbd2"),
        strict=True,
    ):
        values = [x[k] for x in years]
        a.bar(names, values, bottom=base, label=label, color=c, width=0.6)
        base += values
    a.set(ylabel="Seconds", title="All work")
    a.legend(fontsize=8, frameon=False, bbox_to_anchor=(1, 1))
    keys = ["advection_probe", "solver_record", "cell_diagnostics", "stage_monitor"]
    for i, x in enumerate(years):
        b.bar(
            np.arange(4) + (i - 1) * 0.25,
            [x[k] for k in keys],
            0.25,
            label=names[i],
            color=colors[i],
        )
    b.set_xticks(range(4), ["Transport", "Solver", "Cells", "Monitor"])
    b.set(ylabel="Seconds", title="Diagnostics within integration")
    b.legend(frameon=False, fontsize=8)
    save(fig, "cost")

    fig, a, b = panels("Repeated February–March blocks  /  daily changes service")
    for j, key in enumerate(("wall", "integration", "ordinary_s")):
        for i, k in enumerate(modes[1:]):
            y = bench[k]["timings"][key]["paired"]
            x = j + (i - 0.5) * 0.24
            a.scatter(
                x + np.array([-0.05, 0, 0.05]),
                y,
                color=colors[i + 1],
                label=names[i + 1] if j == 0 else None,
            )
            a.hlines(median(y), x - 0.09, x + 0.09, color=colors[i + 1])
    a.axhline(1, color="gray", ls="--")
    a.set_xticks(range(3), ["Total", "Integration", "March core"])
    a.set(
        ylabel="Original / candidate (×)", title="Paired ratios  ·  bars mark medians"
    )
    a.legend(frameon=False, fontsize=8)
    stat = result["statistics"]
    for i, k in enumerate(("north_refinement", "south_refinement")):
        b.bar(
            np.arange(3) + 0.36 * (i - 0.5),
            [
                stat[k]["seconds"][label] * 1000
                for label in ("separate", "exact", "histogram")
            ],
            0.36,
            color=colors[i],
            label=k.split("_")[0],
        )
    b.set_xticks(range(3), ["Two sorts", "One sort", "Histogram*"])
    b.set(ylabel="Median ms per field", title="Refinement p95 + p99  ·  *approximate")
    b.legend(frameon=False)
    save(fig, "timing")

    fig, a, b = panels("What daily detail leaves out  /  original primary records")
    loss = result["loss"]["primary"]
    for ax, key, title, unit in [
        (a, DETAIL[0], "Spatial gradient RMS", "K / 100 km"),
        (b, DETAIL[2], "Maximum neighbour contrast", "K"),
    ]:
        ax.bar(
            ["Stage", "Step", "Day", "Week", "Month"],
            [v[key]["max_monthly_miss"] for v in loss.values()],
            color=[colors[0], colors[1], colors[2], colors[0], colors[0]],
        )
        ax.set(title=title, ylabel="Largest missed monthly peak (" + unit + ")")
    save(fig, "coverage")


if __name__ == "__main__":
    import argparse

    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("name")
    name = parser.parse_args().name
    if not name.isidentifier():
        parser.error("Use a fresh simple run name")
    out = D / name
    out.mkdir(exist_ok=False)
    figures(analyse(out), out)
