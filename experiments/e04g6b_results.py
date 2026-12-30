"""Cross-check repeated timings and calculate unweighted Pareto projections."""

from statistics import median
from unittest.mock import patch

import e04g6a_results as prior
import numpy as np
from e04g6b import HEMS, METHODS, PHASES, ROOT, D, digest, read, save
from e04g6b_compare import (
    GULF,
    REF,
    fine,
    grid,
    interaction,
    result,
    state,
    trajectory,
    verify,
)

from ssta_model.analysis.pareto import frontier, timing


def pct(x):
    return np.percentile(x, [50, 95, 99]).tolist()


def defects(rows, dt):
    """Within-month residuals; integrate area means over time, not over systems."""
    groups = [np.asarray(r["health"]) for r in rows]
    all_steps = np.concatenate(groups)
    signed = all_steps[:, 3]
    return dict(
        peak_by_position=[np.max([a[j, 1] for a in groups]) for j in range(3)],
        mature_peak=max(a[3:, 1].max() for a in groups),
        mature_median=np.median(np.concatenate([a[3:, 1] for a in groups])),
        positive=int((signed > 0).sum()),
        count=len(signed),
        signed_J_m2=float(signed.sum() * dt),
        absolute_J_m2=float(all_steps[:, 2].sum() * dt),
        monthly_J_m2=[float(a[:, 3].sum() * dt) for a in groups],
        peak_mean_absolute=all_steps[:, 2].max(),
        peak_relative_algebraic=all_steps[:, 4].max(),
    )


def performance(tag):
    with patch.object(prior, "D", D):
        if tag.endswith("H"):
            return prior.full(tag)
        data = prior.compact(tag)
    r = result(tag)
    rows = list(r["records"].values())
    if tag.endswith("S"):
        return data
    costs = np.array([v for row in rows for v in row["health"]])
    assert np.isfinite(costs).all()
    k = METHODS[tag[1:].split("-")[0]]
    days = 1827 if tag.startswith("l") else 366
    data.update(
        corrections=int(k[-1]) * len(costs)
        + (4 * len(rows) if tag[1:].startswith("SX1") else 0)
        if k.startswith("fix")
        else 0,
        cg_iterations=int(costs[:, 8].sum()),
        max_cfl=max(x["cfl"] for x in rows),
        residual_s=costs[:, 6].sum(),
        peak=costs[:, 1].max(),
        relative=costs[:, 0].max(),
        over=int(np.count_nonzero((costs[:, 1] > 1e-6) | (costs[:, 0] > 1e-10))),
        absolute_Wm2=costs[:, 2].mean() if k.startswith("fix") else None,
        signed_Wm2=costs[:, 3].mean() if k.startswith("fix") else None,
        prep=sum(x["prep"] for x in rows),
        days_s=days / r["wall"],
        years_h=3600 * (days // 365) / r["wall"],
        month_s=pct(np.array([x["integration"] for x in rows]).reshape(-1, 4).sum(1)),
    )
    data["latency"] = {}
    data["defects"] = {}
    for p in PHASES:
        for h in HEMS:
            if tag[0] == "l" and k.startswith("fix"):
                group = [
                    v for key, v in r["records"].items() if key.startswith(f"{p}/{h}/")
                ]
                data["defects"][p + "/" + h] = defects(group, group[0]["dt"])
            a = [
                (t * 1000, s * 1000 if s is not None else None)
                for i, q, g, j, t, s in r["latency"]
                if p == q and h == g and i > 1
            ]
            data["latency"][p + "/" + h] = {
                "advance": pct([t for t, s in a if s is None])
            }
            if tag[0] == "l":
                data["latency"][p + "/" + h].update(
                    combined=pct([t + s for t, s in a if s is not None]),
                    snapshot=pct([s for t, s in a if s is not None]),
                )
    return data


def screen(tag):
    out = {}
    for key, r in result(tag)["records"].items():
        p, h, _ = key.split("/")
        health = np.array(r["health"])
        setup, costs, storage = r["samples"][0]
        i = 25 if tag[0] != "v" else 31
        field = state(tag, h, i, p)
        lu = (
            state(tag[0] + "LU64-" + tag[-2:], h, i, p)
            if tag[0] != "d"
            else state("u" + tag[1:], h, i, p)
        )
        g, _ = grid(h)
        initial = state("base", h, i - 1, p)
        delta = float(np.nansum((field - initial) * g["area"] * g["H"]) * 1025 * 3990)
        up, down, export, imp = r["exchange"] or (0, 0, 0, 0)
        closure = delta - (imp - export + up - down + r["energy"][0])
        assert abs(closure) < 1e-10 * max(abs(delta), abs(r["energy"][0]), 1e16)
        out[p + "/" + h] = dict(
            setup=setup,
            factor_bytes=storage,
            first_s=pct(costs),
            solve_s=pct(health[:, 7]),
            residual_s=pct(health[:, 6]),
            maximum=abs(health[:, :6]).max(0).tolist(),
            thermal=r["energy"],
            transport=r["exchange"],
            closure=closure,
            endpoint_peak=float(np.nanmax(abs(field - lu))),
            endpoint_rms=np.sqrt(
                np.average(
                    (field - lu)[g["active"]] ** 2, weights=g["area"][g["active"]]
                )
            ),
        )
    return out


def summary(trials, annual, names):
    def mid(name, key):
        return median(trials[t + name][key] for t in "ab")

    rows = {}
    for name in names:
        pair = [trials[t + name] for t in "ab"]
        v = annual[name]
        b = v["B0"]["total"]
        runtime = timing([x["integration"] for x in pair], mid(REF, "integration"))
        rows[name] = dict(
            runtime,
            workload="paired",
            scope="annual",
            status="exact" if name == REF else "evaluable",
            wall=mid(name, "wall"),
            wall_speedup=mid(REF, "wall") / mid(name, "wall"),
            reduction=100 * (1 - 1 / runtime["speedup"]),
            vs_science=mid("S", "integration") / runtime["runtime"],
            vs_history=trials["yH"]["integration"] / runtime["runtime"],
            memory=mid(name, "rss") / 2**20,
            linear=mid(name, "linear"),
            implicit=mid(name, "implicit"),
            advection=mid(name, "advection"),
            area=b["area"]["percent"],
            volume=b["volume"]["percent"],
            maximum=b["max_K"],
            contrast=v["contrast"]["total"]["area"]["percent"],
            control=v["control"]["total"]["area"]["percent"],
            gulf=v["north/B0"]["regions"][GULF]["peak_p99"],
            latency=median(x["latency"]["L0/south"]["advance"][0] for x in pair),
            residual=mid(name, "peak"),
            variance=max(
                abs(z["variance"] - 1) for h in HEMS for z in v[h + "/B0"]["rows"]
            ),
            spread=[x["integration"] for x in pair],
        )
    for n, r in rows.items():
        r["overlap"] = [
            k
            for k, v in rows.items()
            if k != n
            and max(min(r["spread"]), min(v["spread"]))
            <= min(max(r["spread"]), max(v["spread"]))
        ]
    keys = [
        "area",
        "volume",
        "maximum",
        "contrast",
        "gulf",
        "control",
        "residual",
        "variance",
    ]
    views = {
        k: frontier(rows, "paired", "annual", minimize=["runtime", k]) for k in keys
    }
    views["joint"] = frontier(
        rows, "paired", "annual", minimize=["runtime", "memory", "latency", *keys]
    )
    return rows, views


def main():
    if not __debug__:
        raise RuntimeError("Verification requires assertions")
    names = [
        f"{method}-{d}"
        for method in METHODS
        for d in (12, 24)
        if (D / f"a{method}-{d}/result.json").exists()
    ]
    sustained = [k for k in names if (D / ("l" + k) / "result.json").exists()]
    tags = [b + k for b in "ab" for k in names + ["S"]] + ["l" + k for k in sustained]
    audits = sorted(p.parent.name for p in D.glob("[uvd]*/result.json"))
    assert len(names) == 18 and len(sustained) == 13
    assert set(audits) == {b + n for b in "uv" for n in names} | {
        "d" + n for n in names if n.split("-")[0] in ("FC2", "FC3", "P1", "X1", "SX1")
    }
    identities = {}
    for tag in tags + audits:
        identities[tag] = verify(tag)
    trials = {tag: performance(tag) for tag in tags + ["yH"]}
    screens = {tag: screen(tag) for tag in audits}
    stats = {}
    for block, group, n in [("a", names, 12), ("l", sustained, 60)]:
        stats[block] = {}
        for name in group:
            print(block, name, flush=True)
            stats[block][name] = trajectory(block + name, n)
    rows, views = summary(trials, stats["a"], names)
    decomposition = {"annual": {}, "sustained": {}}
    for method in METHODS:
        if method == "LU64":
            continue
        for b, group, n in [("a", names, 12), ("l", sustained, 60)]:
            if all(f"{method}-{d}" in group for d in (12, 24)):
                scope = "annual" if b == "a" else "sustained"
                decomposition[scope][method] = interaction(method, b, n)
    gates = {name: fine(name) for name in sustained}
    evidence = {
        str(p.relative_to(D)): digest(p)
        for t in tags + audits + ["yH"]
        for p in (D / t / "trial.json", D / t / "result.json", D / (t + ".host"))
        if p.exists()
    }
    output = dict(
        rows=rows,
        views=views,
        gates=gates,
        interaction=decomposition,
        screens=screens,
        trials=trials,
        identity=identities,
        evidence=evidence,
        historical_pin=read(ROOT / "docs/engineering/e04g6a_results.json")[
            "historical_pin"
        ],
    )
    for b in stats:
        for n, v in stats[b].items():
            for k, region in v.items():
                if "/" not in k:
                    continue
                for key in list(region["regions"]):
                    record = region["regions"][key]
                    if key not in (
                        GULF,
                        "Kuroshio",
                        "Agulhas",
                        "full_active",
                        "limiting",
                    ):
                        region["regions"][key] = {
                            j: record[j]
                            for j in (
                                "rms",
                                "peak",
                                "bias",
                                "sd_change",
                                "sd_rms",
                                "mean_peak",
                            )
                        }
                    else:
                        for series in (
                            ("reference", "candidate") if "reference" in record else ()
                        ):
                            record[series]["lag"] = record[series]["lag"][:2]
    output["annual"], output["sustained"] = stats["a"], stats["l"]
    save(D / "measurements.json", output)


if __name__ == "__main__":
    main()
