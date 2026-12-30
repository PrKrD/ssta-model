"""Read isolated E04g-3 trials, never relax the accepted-history reader."""

from collections import Counter, defaultdict
from statistics import median

import numpy as np
import xarray as xr
from e04g3_bench import REF, ROOT, D, digest, read, save

from ssta_model.analysis.fidelity import common_times, field, pool, samples
from ssta_model.analysis.fidelity_history import domain
from ssta_model.analysis.pareto import frontier, timing
from ssta_model.representative import calendar


def stats(v):
    m = median(v)
    return [min(v), m, median(abs(x - m) for x in v), max(v)]


def performance(path):
    run = read(path / "result.json")
    for key, h in run["states"].items():
        if digest(path / key) != h:
            raise ValueError("Changed state")
    totals = Counter()
    counts = Counter()
    breaches = Counter()
    memory = {}
    records = []
    groups = defaultdict(list)
    monthly = {}
    for state in sorted(run["states"]):
        folder = (path / state).parent
        m = folder.name
        h = folder.parent.name
        p = folder.parent.parent.name
        audit = read(folder / "evaluation.json")
        assert not audit["accepted"] and not audit["audit"]["passed"]
        breaches.update(row[0] for row in audit["breaches"])
        perf = read(folder / "performance.json")
        totals.update(perf["exclusive_integration_seconds"])
        totals["integration"] += perf["integration_seconds"]
        totals["output"] += perf["output_seconds"]
        solves = read(folder / "solves.json")
        assert len(solves) == perf["coupling_intervals"]
        records.extend(solves)
        counts.update(x["iterations"] for x in solves)
        key = p + "/" + h
        memory[key] = solves[0]["extra_bytes"]
        groups[key + ("/February" if m == "2008-02" else "/ordinary")].extend(solves)
        if p == "fine":
            ref = REF / "numerical_verification/L0" / h / m
            breaches["refinement"] += len(
                read(folder / "refinement.json")[0]["failures"]
            )
        else:
            ref = REF / p / h / m
        b = read(folder / "budget.json")
        base = read(ref / "budget.json")
        diff = {k: b[k] - base[k] for k in b if k.endswith("_J")}
        monthly[key + "/" + m] = dict(
            delta_J=diff,
            imbalance=b["whole_step_relative_budget"],
            closure=perf["maximum_cell_closure_tolerance_ratio"],
            local_K=perf["maximum_cell_closure_residual_K"],
            stage=max(
                v["relative_budget_residual"] for v in read(folder / "stages.json")
            ),
            failures=len(audit["breaches"]),
        )

    def metrics(rows):
        return dict(
            n=len(rows),
            iterations=dict(Counter(r["iterations"] for r in rows)),
            linear=sum(x["linear_seconds"] for x in rows),
            matrix_setup=sum(x["matrix_setup_seconds"] for x in rows),
            linear_range=stats([x["linear_seconds"] for x in rows]),
            physical=max(x["physical_maximum_W_m2"] for x in rows),
            algebraic=max(x["true_algebraic_relative_residual"] for x in rows),
            relative=max(x["physical_norm_relative_residual"] for x in rows),
            above_1e14=sum(x["true_algebraic_relative_residual"] > 1e-14 for x in rows),
            rejected=sum(x["rejected"] for x in rows),
        )

    return dict(
        **{k: v for k, v in run.items() if k != "states"},
        **metrics(records),
        parts=dict(totals),
        extra=sum(memory.values()),
        groups={k: metrics(rows) for k, rows in groups.items()},
        breaches=dict(breaches),
        months=monthly,
        peak_monthly=max(x["imbalance"] for x in monthly.values()),
        peak_local_K=max(x["local_K"] for x in monthly.values()),
        net_J={
            p: sum(
                x["delta_J"]["heat_budget_residual_J"]
                for k, x in monthly.items()
                if k.startswith(p + "/")
            )
            for p in ["L0", "L_control"]
        },
    )


def fidelity(path, grids, n):
    rows = defaultdict(list)
    regions = defaultdict(list)
    for h, (g, masks) in grids.items():
        for m in calendar(True)[1 : n + 1]:
            start = np.datetime64(m)
            seconds = int(
                ((start + 1).astype("datetime64[D]") - start.astype("datetime64[D]"))
                / np.timedelta64(1, "s")
            )
            end = str((start + 1).astype("datetime64[D]"))

            def record(k, a, b, dt=seconds, label=end):
                row = field(a, b, g, label)
                for zone in (h, "both"):
                    rows[zone + "/" + k].append((dt, row))
                if k != "February":
                    for region, mask in masks.items():
                        regions[h + "/" + k + "/" + region].append(
                            (dt, field(a, b, g, label, region=mask, detail=False))
                        )

            for phase in ["L_control", "L0"]:
                file = f"{phase}/{h}/{m}/states.nc"
                detailed = m == "2008-02" and phase == "L0"
                times = np.arange(0, seconds + 1, 43200) if detailed else [seconds]
                with (
                    xr.open_dataset(REF / file) as a,
                    xr.open_dataset(path / "output" / file) as b,
                ):
                    x = samples(a, g, m, times)
                    y = samples(b, g, m, times)
                    if detailed:
                        np.testing.assert_array_equal(x[0].values, y[0].values)
                        for t, u, v in common_times(x, y, times[1:]):
                            record(
                                "February",
                                u,
                                v,
                                43200,
                                start.astype("datetime64[s]") + np.timedelta64(t, "s"),
                            )
                    else:
                        u, v = x[0].values, y[0].values
                    if phase == "L_control":
                        ctrl = u, v
                        record("control", u, v)
                    else:
                        record("B0", u, v)
                        record("contrast", u - ctrl[0], v - ctrl[1])
    pooled = {k: pool(v) for k, v in rows.items()}
    series = {}
    for name in ("control", "B0", "contrast", "February"):
        a = rows["north/" + name]
        b = rows["south/" + name]
        series[name] = [
            dict(pool(pair), net_J=sum(row["heat_J"] for _, row in pair))
            for pair in zip(a, b, strict=True)
        ]
    return dict(
        pooled=pooled,
        series=series,
        regions={k: pool(v) for k, v in regions.items()},
        details={k: v for k, v in rows.items() if not k.startswith("both/")},
    )


def replay(left, right):
    count = 0
    for file in read(right / "result.json")["states"]:
        root = (left / file).parent
        for path in (right / file).parent.glob("*.nc"):
            with xr.open_dataset(root / path.name) as a, xr.open_dataset(path) as b:
                xr.testing.assert_identical(a, b)
                for k in a.variables:
                    x, y = a[k].values, b[k].values
                    assert x.dtype == y.dtype and (
                        x.dtype.kind != "f" or x.tobytes() == y.tobytes()
                    )
                    count += x.size
        for name in (
            "budget",
            "stages",
            "regional",
            "physical_exchange",
            "monitor",
            "solves",
        ):

            def clean(folder):
                obj = read(folder / (name + ".json"))
                if name == "solves":
                    for solve in obj:
                        for k in (
                            "linear_seconds",
                            "matrix_setup_seconds",
                            "diagnostics_seconds",
                            "wall_seconds",
                            "matrix_reused",
                        ):
                            solve.pop(k)
                return obj

            assert clean(root) == clean((right / file).parent), file
    return count


def summarise(path, grids, n, *, directory=D):
    f = fidelity(path, grids, n)
    t = performance(path)
    save(directory / (path.name + ".details.json"), dict(fidelity=f, performance=t))
    peak = max(
        (k for k in f["regions"] if "/B0/" in k),
        key=lambda k: f["regions"][k]["volume"]["rms_K"],
    )

    def envelope(rows):
        v = [x["volume"] for _, x in rows]
        return dict(
            peak_p95_K=max(x["abs_error_K"][0] for x in v),
            peak_p99_K=max(x["abs_error_K"][1] for x in v),
            minimum_pattern=min(x["correlation"] for x in v),
            max_std_change=max(abs(x["std_ratio"] - 1) for x in v),
            max_variance_change=max(abs(x["variance_ratio"] - 1) for x in v),
        )

    return dict(
        distribution={k: envelope(rows) for k, rows in f["details"].items()},
        budget_delta_J={
            p: {
                key: sum(
                    row["delta_J"][key]
                    for k, row in t["months"].items()
                    if k.startswith(p + "/")
                )
                for key in next(
                    row["delta_J"]
                    for k, row in t["months"].items()
                    if k.startswith(p + "/")
                )
            }
            for p in ("L0", "L_control")
        },
        performance={k: v for k, v in t.items() if k != "months"},
        pooled=f["pooled"],
        regional={
            k: v["volume"]["rms_K"] for k, v in f["regions"].items() if "/B0/" in k
        },
        worst_region=peak,
        series={
            k: [
                [v["volume"]["rms_K"], v["volume"]["bias_K"], v["net_J"]]
                for v in series
            ]
            for k, series in f["series"].items()
            if k != "February"
        },
    )


def trade(data, workload):
    rows = {}
    for k, v in data.items():
        p = v["performance"]
        m = v["pooled"]["both/B0"]
        rows[k] = dict(
            status="evaluable" if m["max_K"] else "exact",
            workload=workload,
            scope="full",
            runtime=p["wall"],
            memory=p["rss"],
            linear=p["linear"],
            volume=m["volume"]["nrmse"],
            maximum=m["max_K"],
            regional=max(v["regional"].values()),
            contrast=v["pooled"]["both/contrast"]["volume"]["nrmse"],
            physical=p["physical"],
            iterations=sum(int(j) * v for j, v in p["iterations"].items()) / p["n"],
        )
    for k, r in rows.items():
        for fieldname in ("runtime", "linear"):
            r[fieldname + "_speed"] = timing([r[fieldname]], rows["ref"][fieldname])[
                "speedup"
            ]
    return dict(
        rows=rows,
        views={
            fieldname: frontier(
                rows,
                workload,
                "full",
                minimize=[
                    "runtime" if fieldname != "linear" else "linear",
                    fieldname if fieldname != "linear" else "volume",
                ],
            )
            for fieldname in (
                "linear",
                "volume",
                "maximum",
                "regional",
                "contrast",
                "physical",
                "memory",
            )
        },
    )


if __name__ == "__main__":
    import sys

    grids = {h: domain(ROOT, read(REF / "inputs.json"), h) for h in ("north", "south")}
    for tag in sys.argv[1:]:
        n = 12 if tag.startswith("y") else 2
        v = summarise(D / tag, grids, n)
        save(D / (tag + ".summary.json"), v)
        print(
            tag,
            v["pooled"]["both/B0"]["volume"],
            v["performance"]["breaches"],
            flush=True,
        )
