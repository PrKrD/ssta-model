"""Condense timed repetitions, scientific holdbacks and full-service counts."""

from collections import defaultdict
from statistics import median

import numpy as np
from e04g5d import POLICIES, ROOT, D, digest, read, save
from e04g5d_compare import ARMS

from ssta_model.analysis.pareto import frontier, timing


def performance(tag):
    root = D / tag
    r = read(root / "result.json")
    historical = tag.endswith("H")
    budgets = defaultdict(lambda: defaultdict(float))
    peaks = defaultdict(float)
    monthly = {}
    paths = sorted((root / "output").glob("*/*/*/states.nc"))
    assert len(paths) == (432 if tag.startswith("l") else 48)
    total = defaultdict(float)
    worst = defaultdict(float)
    steps = {}
    for path in paths:
        f = path.parent
        phase, h, m = f.parts[-3:]
        p = read(f / "performance.json")
        if historical:
            audit = read(f / "independent_physical_audit.json")
            assert audit["passed"]
        else:
            a = read(f / "evaluation.json")
            assert not a["accepted"]
            audit = a["audit"]
        for file in ("budget", "physical_exchange"):
            for k, v in read(f / (file + ".json")).items():
                if k.endswith("_J"):
                    budgets[phase + "/" + h][k] += v
                    peaks[phase + "/" + h + "/" + k] = max(
                        peaks[phase + "/" + h + "/" + k], abs(v)
                    )
        solves = read(f / "solves.json")
        adv = read(f / "advection.json")
        total["builds"] += sum(not x["matrix_reused"] for x in solves)
        total["matrix_setup"] += sum(x["matrix_setup_seconds"] for x in solves)
        assert all(not x["cg_status"] and not x["rejected"] for x in solves)
        total["solves"] += len(solves)
        if not historical:
            total["linear"] += sum(x["linear_seconds"] for x in solves)
        total["completed"] += p["coupling_intervals"]
        monitors = read(f / "monitor.json")
        monthly["/".join((phase, h, m))] = dict(
            integration=p["integration_seconds"],
            mode=max(
                abs(x["high_mode_projection_K"])
                for x in monitors
                if x["operator"] == "B"
            ),
            gradient=max(x["gradient_rms_K_100km"] for x in monitors),
        )
        total["stages"] += len(monitors)
        total["intervals"] += len(adv)
        total["rk"] += p["advection_substeps"]
        total["rhs"] += 2 * p["advection_substeps"]
        if adv:
            pattern = [
                x["substeps"] for x in adv[: len(adv) // p["coupling_intervals"]]
            ]
            assert pattern * p["coupling_intervals"] == [x["substeps"] for x in adv]
            steps[f.parent.name] = pattern
        for k, v in dict(
            p["exclusive_integration_seconds"],
            integration=p["integration_seconds"],
            output=p["output_seconds"],
        ).items():
            total[k] += v
        for k, v in dict(
            audit["physical_guard_summary"],
            algebraic=max(x["true_algebraic_relative_residual"] for x in solves),
            cell_K=audit["cellwise_closure_K"],
            boundary=audit["boundary_import_relative_error"] or 0,
            source=max(
                x["relative_error"]
                for x in audit["independent_source_energies"].values()
            ),
            heat=audit["heat_content_change_relative_error"],
            month=read(f / "budget.json")["whole_step_relative_budget"],
        ).items():
            worst[k] = max(worst[k], abs(v))
    return dict(
        total,
        steps=steps,
        budgets=budgets,
        absolute_peaks=peaks,
        monthly=monthly,
        bytes=sum(f.stat().st_size for f in root.rglob("*") if f.is_file()),
        guards=worst,
        lu=sum(x["setup"] for x in r.get("storage", {}).values()),
        factor_bytes=sum(x["factor"] for x in r.get("storage", {}).values()),
        **{k: r[k] for k in ("wall", "setup", "audit", "rss", "cpu")},
    )


def main():
    old = read(ROOT / "docs/engineering/e04g5c_results.json")
    gates = read(D / "gates.json")
    for prefix in ("a06125-a", "sF-s", "n06125-n"):
        for arm, suffix in dict(D25="12250", D50="12500", Q6="Q6", D24="24500").items():
            pair = old["pairs"][prefix + suffix]
            extra = old["sites"]["south"][prefix[0] + suffix]
            assert not extra["failed"]
            gates[prefix[0] + arm] = {
                k: pair[k] for k in ("worst", "dates", "count", "regions")
            } | dict(southern=extra["peaks"])
    perf = {
        tag: performance(tag)
        for tag in ["yH", "zH"] + [p + k for p in "abl" for k in ARMS]
    }
    save(D / "performance.json", perf)
    decade_J = {
        k: {
            scope: {
                term: value + perf["a" + k]["budgets"][scope][term]
                for term, value in terms.items()
            }
            for scope, terms in perf["l" + k]["budgets"].items()
        }
        for k in ARMS
    }
    projections = np.load(D / "plots.npz")
    for tag, r in perf.items():
        rows = r.pop("monthly")
        r.pop("absolute_peaks")
        r.pop("budgets")
        if tag.startswith("l"):
            r["mode_peaks"] = {
                h: [
                    abs(x).max(0).tolist()
                    for x in np.split(projections[h + tag[1:] + "modes"], 2)
                ]
                for h in ("north", "south")
            }
        r["stage_peak"] = max(x["mode"] for x in rows.values())
        r["max_gradient"] = max(x["gradient"] for x in rows.values())
    errors = read(D / "errors.json")
    stats = read(D / "regions.json")
    rows = {}

    def reps(k):
        return [perf[t + k] for t in ("yz" if k == "H" else "ab")]

    def mid(k, f):
        return median(r[f] for r in reps(k))

    for k in ("H", *ARMS):
        row = {
            f: timing([r[f] for r in reps(k)], mid("R", f))
            for f in ("integration", "wall")
        }
        rows[k] = row
        if k == "H":
            continue
        service = perf["l" + k]
        annual = (service["wall"] - service["setup"]) / 9
        duration = service["wall"] + perf["a" + k]["wall"]
        source = "D50" if k == "Q6" else k
        err = (
            errors["R-" + source + "/B0"]["both"]["full"]["area"]["rms_K"]
            if k != "R"
            else 0.0
        )
        sd = max(
            (
                r["sd_rms"]
                for key, r in stats.items()
                if key.endswith("R-" + source + "/B0")
            ),
            default=0.0,
        )
        local = [v for t, v in gates.items() if t[1:] == k]
        row.update(
            workload="paired",
            scope="daily" if k in ("Q6", "D24") else "half-day",
            runtime=row["wall"]["runtime"],
            decade=duration,
            years_per_hour=36000 / duration,
            forecast_s={str(n): service["setup"] + annual * n for n in (10, 50, 100)},
            memory=max(r["rss"] for r in [service, *reps(k)]),
            output=service["output"],
            audit=service["audit"],
            error=err,
            regional_sd=sd,
            p99=max(v["worst"]["p99_K"] for v in local),
            status="failed" if any(v["count"] for v in local) else "evaluable",
        )
    fronts = {
        s: frontier(
            {k: rows[k] for k in ARMS},
            "paired",
            s,
            minimize=[
                "runtime",
                "decade",
                "memory",
                "output",
                "audit",
                "error",
                "regional_sd",
                "p99",
            ],
        )
        for s in ("daily", "half-day")
    }
    keys = (
        "mean",
        "sd",
        "anomaly_sd",
        "annual",
        "seasonal",
        "min",
        "max",
        "lag",
        "efold_month",
    )
    selected = {
        k: {**r, **{j: {q: r[j][q] for q in keys} for j in ("reference", "candidate")}}
        for k, r in stats.items()
        if k.split("/")[1]
        in ("Gulf Stream", "Agulhas", "full_active", "Kuroshio", "rapid", "limiting")
        and "/R-" in k
    }
    evidence = {
        str(p.relative_to(D.parent)): digest(p)
        for p in [
            *D.glob("*/result.json"),
            *D.glob("*/trial.json"),
            D / "plan.md",
            D / "peak/summary.json",
            D / "peak/uF/result.json",
            D / "peak/uF/trial.json",
            D / "monthly.json",
            D / "regions.json",
            D / "plots.npz",
            D / "performance.json",
            ROOT / "runs/e04g5c/results.json",
        ]
    }
    save(
        D / "results.json",
        dict(
            base=read(D / "declaration.json")["base"],
            decade_J=decade_J,
            retrospective_endpoint=read(D / "peak/summary.json"),
            later_daily_failures=read(D / "vD24-gate.json")["failures"],
            roles=dict(
                R="historical",
                D25="optimised historical clock",
                D50="recommended scientific, not adopted",
                Q6="optional daily observations",
                D24="exploratory only",
            ),
            local_limits_K=dict(rms=0.005, p99=0.010, maximum=0.050),
            historical_pin=read(D / "yH/result.json")["pin"],
            period=["2008-02", "2018-01"],
            policies=POLICIES,
            precision={k: read(D / ("a" + k) / "trial.json")["identity"] for k in ARMS},
            checks=read(D / "checks.json"),
            rows=rows,
            fronts=fronts,
            performance=perf,
            gates=gates,
            errors=errors,
            statistics=selected,
            evidence=evidence,
        ),
    )


if __name__ == "__main__":
    main()
