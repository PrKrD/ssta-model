"""Compact empirical results. Keep full precision trial details outside Git."""

import json
from pathlib import Path
from statistics import median

from e04g3_bench import D, digest, read
from e04g3_compare import replay, stats, trade

from ssta_model.analysis.pareto import frontier
from ssta_model.verify_history import inspect


def isolated():
    trials = read(D / "screen.json")
    rows = {}
    for name in next(iter(trials.values()))["rows"]:
        v = [s["rows"][name] for s in trials.values()]
        ok = [x for x in v if x["status"] != "failed"]
        rows[name] = dict(
            workload="isolated",
            scope="solve",
            status="evaluable" if len(ok) == len(v) else "failed",
            failures=len(v) - len(ok),
            runtime=median(x["runtime"] for x in ok) if ok else None,
            range_s=stats([x["runtime"] for x in ok]) if ok else None,
            iterations=[x["iterations"] for x in v],
            volume=max(x["volume"] for x in v),
            maximum=max(x["maxK"] for x in v),
            physical=max(x["physical"] for x in v),
            actual=max(x["actual"] for x in v),
        )
    return dict(
        systems={
            k: dict(
                properties=x["properties"],
                setup=x["setup"],
                costs=x["costs"],
                decay=x["rows"]["ref"]["decay"],
            )
            for k, x in trials.items()
        },
        rows=rows,
        front=frontier(rows, "isolated", "solve", minimize=["runtime", "volume"]),
    )


def annual():
    names = ["ref", "direct", "cg7", "fix3", "fix2", "fix1"]
    years = {}
    short = {}
    checks = {}
    repeats = {}
    for name in names + ["cg11", "cg4"]:
        tag = {"direct": "dd", "fix2": "warmtwo"}.get(name, "s" + name)
        case = read(D / (tag + ".summary.json"))
        short[name] = case
        if name not in names:
            continue
        years[name] = read(D / ("y" + name + ".summary.json"))
        y = D / ("y" + name)
        s = D / tag
        r = D / ("r" + name)
        checks[name] = dict(short_elements=replay(y, s), restart_elements=replay(y, r))

        # March only: two warm runs and one cold matrix rebuild.
        def march(path):
            perf = [
                read(f) for f in (path / "output").glob("*/*/2008-03/performance.json")
            ]
            assert len(perf) == 4
            return sum(x["integration_seconds"] for x in perf)

        vals = [march(p) for p in (s, y, r)]
        repeats[name] = dict(seconds=vals, range_median_mad_max=stats(vals))
    for k in ("ref", "direct"):
        assert not any(years[k]["performance"]["breaches"].values())
    assert all(v["max_K"] == 0 for v in years["ref"]["pooled"].values())
    root = D / "production"
    pin = digest(root / "output/inputs.json")
    assert inspect(root.resolve(), pin)[:2] == (3, 48)
    prod = read(D / "production-annual.json")
    perf = [read(f) for f in (root / "output").rglob("performance.json")]
    assert len(perf) == 50
    from e04g2_compare import exact_nc
    from e04g3_bench import REF

    decoded = 0
    for file in read(D / "yref/result.json")["states"]:
        folder = (D / "yref" / file).parent
        rel = folder.relative_to(D / "yref/output")
        original = (
            Path("numerical_verification/L0", *rel.parts[1:])
            if rel.parts[0] == "fine"
            else rel
        )
        for path in folder.glob("*.nc"):
            baseline = REF / original / path.name
            decoded += exact_nc(baseline, path)
            exact_nc(baseline, root / "output" / original / path.name)
    production = dict(
        decoded=decoded,
        pin=pin,
        wall=prod["wall"],
        rss=prod["peak"],
        integration=sum(x["integration_seconds"] for x in perf),
        parts={
            k: sum(x["exclusive_integration_seconds"][k] for x in perf)
            for k in perf[0]["exclusive_integration_seconds"]
        },
    )
    result = dict(
        annual=trade(years, "annual"),
        short=trade(short, "February-March"),
        production=production,
        replay=checks,
        march=repeats,
        years=years,
        screens={k: v["performance"] for k, v in short.items()},
        isolated=isolated(),
        profiles=read(D / "profile.json"),
        evidence={f.name: digest(f) for f in D.glob("*.details.json")},
        trial_source=read(D / "yref/trial.json")["inputs"]["execution"]["source"][
            "qualification_tree"
        ],
        reference=digest(D.parent / "e04f/native-annual/output/inputs.json"),
    )
    return result


def compact(obj):
    if isinstance(obj, dict):
        return {k: compact(v) for k, v in obj.items()}
    if isinstance(obj, (list, tuple)):
        return [compact(v) for v in obj]
    if isinstance(obj, float):
        return float(f"{obj:.8g}")
    return obj


if __name__ == "__main__":
    result = annual()
    with (D / "results.json").open("x") as stream:
        json.dump(compact(result), stream, allow_nan=False, indent=1)
