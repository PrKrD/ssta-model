"""Condense timed repetitions, scientific holdbacks and full-service counts."""

from collections import defaultdict
from statistics import median
from unittest.mock import patch

import e04g5b_modes as modes
from e04g5c import OLD, D, digest, read, save
from e04g5c_compare import verify

from ssta_model.analysis.pareto import frontier, timing


def performance(tag):
    r = verify(tag)
    total = defaultdict(float)
    worst = defaultdict(float)
    steps = {}
    for path in r["states"]:
        f = (D / tag / path).parent
        p = read(f / "performance.json")
        a = read(f / "evaluation.json")
        assert not a["accepted"]
        audit = a["audit"]
        solves = read(f / "solves.json")
        adv = read(f / "advection.json")
        total["builds"] += sum(not x["matrix_reused"] for x in solves)
        total["matrix_setup"] += sum(x["matrix_setup_seconds"] for x in solves)
        total["solves"] += len(solves)
        total["stages"] += len(read(f / "monitor.json"))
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
        guards=worst,
        lu=sum(x["setup"] for x in r["storage"].values()),
        factor_bytes=sum(x["factor"] for x in r["storage"].values()),
        **{k: r[k] for k in ("wall", "setup", "audit", "rss")},
    )


def pair(v):
    g = v["gate"]
    out = dict(
        count=g["count"],
        dates=g["dates"],
        failed=g["failures"],
        worst=g["worst"],
        regions=g["regions"],
        budget_J=v["budgets"],
    )
    for k in ("control", "B0", "contrast"):
        out[k] = v["summary"][k]
    out["monthly"] = {
        k: [
            x["volume"]["rms_K"],
            x["volume"]["bias_K"],
            x["volume"]["mae_K"],
            *x["area"]["abs_error_K"],
            x["max_K"],
            x["latitude"],
            x["longitude"],
            x["volume"]["correlation"],
            x["volume"]["variance_ratio"],
            x["heat_J"],
        ]
        for k, x in v["records"].items()
        if k.endswith("/B0")
    }
    return out


def saving(base, modified, daily):
    return (base - modified) / (base - daily) if base > daily else None


def main():
    perf = {
        p.parent.name: performance(p.parent.name)
        for p in sorted(D.glob("*/result.json"))
    }
    pairs = {f.stem: pair(read(f)) for f in D.glob("*-*.json")}
    with patch.object(modes, "D", D):
        modal = {
            p.parent.name: modes.compact(p.parent.name) for p in D.glob("*/modes.json")
        }
    sites = read(D / "sites.json")
    prior = read(OLD / "results.json")
    rows = {}
    for name, suffix in {
        "R": "12250",
        "H": "12500",
        "D": "24500",
        "BAB": "BAB",
        "Q4": "Q4",
        "Q6": "Q6",
    }.items():
        comparisons = []
        for prefix in ("a06125-a", "sF-s", "n06125-n"):
            k = prefix + suffix
            if k not in pairs:
                pairs[k] = pair(read(OLD / "pairs" / (k + ".json")))
            comparisons.append(pairs[k])
        for block in ("ab", "y"):
            if block[0] + name not in perf:
                continue

            def times(n, key, block=block):
                return [perf[x + n][key] for x in block]

            def stats(key, name=name, times=times):
                base = median(times("H", key))
                values = times(name, key)
                return dict(
                    timing(values, base),
                    samples=values,
                    retained=saving(base, median(values), median(times("D", key))),
                )

            obs = [perf[x + name] for x in block]
            z = [
                modal[t] if t in modal else prior["modes"][t]
                for t in ("a" + suffix, "s" + suffix, "n" + suffix)
            ]
            bad = sum(x["count"] for x in comparisons) + sum(
                len(sites["south"][m + suffix]["failed"]) for m in "asn"
            )
            rows[block[0] + name] = dict(
                **stats("integration"),
                wall=stats("wall"),
                workload=block[0],
                scope="integration",
                status="failed" if bad else "evaluable",
                failures=bad,
                gulf=max(x["regions"]["north/Gulf Stream"] for x in comparisons),
                regional=max(x["worst"]["p99_K"] for x in comparisons),
                maximum=max(x["worst"]["maximum_K"] for x in comparisons),
                volume=max(x["B0"]["volume"]["percent"] for x in comparisons),
                contrast=max(x["contrast"]["volume"]["percent"] for x in comparisons),
                modal=max(u["three"] for item in z for u in item.values()),
                memory=max(x["rss"] for x in obs),
                residual=max(x["guards"]["month"] for x in obs),
                stages=obs[0]["stages"],
            )
    fronts = {
        block: {
            k: frontier(
                {n: r for n, r in rows.items() if n.startswith(block)},
                block,
                "integration",
                minimize=["runtime", k],
            )
            for k in (
                "gulf",
                "regional",
                "maximum",
                "volume",
                "contrast",
                "modal",
                "memory",
                "residual",
                "stages",
            )
        }
        for block in "ay"
    }
    paths = [
        *D.glob("*/result.json"),
        *D.glob("*/trial.json"),
        *D.glob("*/modes.json"),
        *D.glob("*-*.json"),
        D / "sites.json",
        D / "diagnosis.json",
        D / "placement.json",
        OLD / "results.json",
    ]
    save(
        D / "results.json",
        dict(
            rows=rows,
            fronts=fronts,
            performance=perf,
            pairs=pairs,
            modes=modal,
            sites=sites,
            diagnosis=read(D / "diagnosis.json"),
            placement=read(D / "placement.json")["days"],
            evidence={str(p.relative_to(D.parent)): digest(p) for p in paths},
        ),
    )


if __name__ == "__main__":
    main()
