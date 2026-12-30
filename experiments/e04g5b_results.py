"""Condense full time series without pooling away scope/date failures."""

from statistics import median

from e04g5b import HEMS, PHASES, ROOT, D, decode, digest, read, save
from e04g5b_compare import controls, months
from e04g5b_modes import compact

from ssta_model.analysis.pareto import frontier, timing


def price(tag):
    # Frozen yD model: count the actual internal steps, not elapsed days.
    old = read(ROOT / "runs/e04g5a/forecast.json")
    _, hours, target = decode(tag)
    total = 0.0
    for h in HEMS:
        for p in PHASES:
            base = ROOT / "runs/e04g4d/yD/output" / p / h
            adv = sum(
                read(x)["advection_seconds"] for x in base.glob("*/performance.json")
            )
            rate = adv / sum(x["steps"] for x in old[f"{p}/{h}/12"]) if p == "L0" else 0
            for x in old[f"{p}/{h}/{hours}"]:
                if x["month"] not in months(tag):
                    continue
                y = next(
                    r
                    for r in controls()["clocks"][h + "/" + str(hours)]
                    if r["month"] == x["month"]
                )
                total += x["prediction"] + rate * (
                    2 * x["n"] * y["targets"][str(target)] - x["steps"]
                )
    return total


def pair(file):
    v = read(file)
    s = v["summary"]
    result = {
        k: {w: x[w]["percent"] for w in ("volume", "area")}
        | dict(rms=x["volume"]["rms_K"], maximum=x["max_K"])
        for k, x in s.items()
        if not k.startswith("region/")
    }
    if file.stem.startswith(("y12250-", "a06125-", "R-y", "a24500-f")):
        result["budget_peak_J"] = v["budgets"]
        result["regions_rms_K"] = {
            k[7:]: x["area"]["rms_K"] for k, x in s.items() if k.startswith("region/")
        }
        result["endpoints"] = {
            k: [
                x["volume"]["bias_K"],
                x["volume"]["mae_K"],
                x["volume"]["rms_K"],
                *x["area"]["abs_error_K"],
                x["max_K"],
                x["latitude"],
                x["longitude"],
                x["volume"]["correlation"],
                x["volume"]["std_ratio"],
                x["volume"]["variance_ratio"],
                x["heat_J"],
            ]
            for k, x in v["records"].items()
            if k.endswith("/B0")
        }
    if "gate" in v:
        a = v["gate"]
        result.update(
            dates=a["dates"],
            failures=a["count"],
            first=a["first"],
            failed_dates=a["failures"],
            regional_peak_p99_K=a["regions"],
            worst=a["worst"],
            Gulf=a["regions"]["north/Gulf Stream"],
        )
    return result


def summarize():
    t = {p.parent.name: read(p) for p in sorted(D.glob("*/stats.json"))}
    pairs = {
        p.stem: pair(p)
        for p in sorted((D / "pairs").glob("*.json"))
        if not p.name.startswith("interaction")
    }
    modes = {
        p.parent.name: compact(p.parent.name) for p in sorted(D.glob("*/modes.json"))
    }
    interaction = {}
    for file in sorted((D / "pairs").glob("interaction*.json")):
        v = read(file)
        interaction[file.stem] = [
            max(
                [x for x in v if x["name"] == region and x["weight"] == w],
                key=lambda x: x["rms"][-1],
            )
            for region in ("full_active", "Gulf Stream")
            for w in ("area", "volume")
        ]
    rows = {}
    for k in t:
        if k[0] not in "ay":
            continue
        obs = [t[k]]
        if "b" + k[1:] in t and k.startswith("a"):
            obs.append(t["b" + k[1:]])
        scope = k[0]
        base = [t[scope + "12250"]] + ([t["b12250"]] if scope == "a" else [])

        def times(key, obs=obs, base=base):
            return timing([x[key] for x in obs], median(x[key] for x in base))

        ref = "a06125" if scope == "a" else "y12250"
        p = pairs.get(ref + "-" + k)
        if p is None:
            assert k == ref
        result = dict(
            **times("integration_seconds"),
            wall=times("wall"),
            memory=max(x["rss"] for x in obs),
            builds=t[k]["builds"],
            prediction=price(k),
            workload=scope,
            scope="integration",
            status="evaluable",
            hours=decode(k)[1],
            steps=t[k]["steps"],
            cfl=t[k]["guards"]["maximum_CFL"],
            closure=t[k]["guards"]["month"],
        )
        for name in ("volume", "area", "maximum"):
            result[name] = p["B0"][name] if p else 0.0
        result.update(
            contrast=p["contrast"]["volume"] if p else 0.0,
            p99=p["worst"]["p99_K"] if p else 0.0,
            regional=p["worst"]["rms_K"] if p else 0.0,
            failures=p["failures"] if p else 0,
        )
        if k in modes:
            result["modal"] = max(z["three"] for z in modes[k].values())
            result["gradient_delta"] = max(
                abs(modes[k][h]["gradient"] - modes[ref][h]["gradient"]) for h in HEMS
            )
        checks = {
            name: v["failures"]
            for name, v in pairs.items()
            if name
            in {prefix + k[1:] for prefix in ("n06250-n", "s06250-s", "n06125-n")}
        }
        result["holdback_failures"] = checks
        if result["failures"] or any(checks.values()):
            result["status"] = "failed"
        elif not checks:
            result["status"] = "insufficient"
        rows[k] = result
    fronts = {}
    for mode in "ay":
        subset = {k: v for k, v in rows.items() if k.startswith(mode)}
        fronts[mode] = {
            key: frontier(subset, mode, "integration", minimize=["runtime", key])
            for key in [
                "hours",
                "cfl",
                "area",
                "volume",
                "maximum",
                "p99",
                "regional",
                "contrast",
                "memory",
                "builds",
                "steps",
                "closure",
                "modal",
                "gradient_delta",
            ]
        }
    results = dict(
        clocks=controls()["clocks"],
        history=controls()["history"],
        controlled=controls()["tests"],
        eigen=controls()["modes"],
        checker=read(D / "checker.json"),
        rows=rows,
        fronts=fronts,
        pairs=pairs,
        interaction=interaction,
        modes=modes,
        performance=t,
    )
    paths = [
        D / "controls.json",
        D / "checker.json",
        *sorted(D.glob("*.npz")),
        *sorted(D.glob("*/result.json")),
        *sorted(D.glob("*/trial.json")),
        *sorted(D.glob("*/modes.json")),
        *sorted((D / "pairs").glob("*.json")),
    ]
    results["evidence"] = {str(p.relative_to(D)): digest(p) for p in paths}
    save(D / "results.json", results)


if __name__ == "__main__":
    summarize()
