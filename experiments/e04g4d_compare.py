"""Audit annual service identities, retain common clocks and compute paired effects."""

import sys
from collections import Counter

import numpy as np
from e04g2_compare import PIN, exact_nc
from e04g3_bench import REF, ROOT, digest, read, save
from e04g3_compare import replay, stats, summarise
from e04g4b_compare import balance, compact
from e04g4c_compare import exact_nc as experimental_nc
from e04g4d import POLICIES, D, Experiment

from ssta_model.analysis.fidelity_history import admitted, domain
from ssta_model.analysis.pareto import frontier
from ssta_model.monthly_audit import endpoint
from ssta_model.verify_history import inspect

ALL = "HRABCDE"
EDGES = "RA RB RC AD BE CD CE DE AB".split()


def verify(path):
    tag = path.name
    n = {"s": 10, "r": 4, "y": 50, "z": 50, "w": 50}[tag[0]]
    run = read(path / "result.json")
    if tag[1] == "H":
        assert run["pin"] == PIN and digest(path / "output/inputs.json") == PIN
        if n == 10:
            from ssta_model.verify_history import (
                LABELS,
                CompactHistory,
                calendar,
                history_contract,
                schedule,
            )

            out = path / "output"
            order = schedule(calendar(True))
            layout = [LABELS[k.split("/")[0]] + "/" + k.split("/", 1)[1] for k in order]
            history = CompactHistory(
                path,
                out,
                read(out / "inputs.json"),
                layout,
                history_contract(path, out, calendar(True), True),
            )
            assert history.verified_prefix() == 8
        else:
            assert inspect(path.resolve(), PIN)[:2] == (3, 48)
        assert all(str(D / "history/src/") + "/" in v for v in run["modules"].values())
    else:
        trial = read(path / "trial.json")
        assert trial["policy"] == tag[1] and trial["experimental"]
        assert trial["inputs"] == read(D / "sR/trial.json")["inputs"]
        assert all(trial[k] == v for k, v in Experiment(tag[1]).identity().items())
        assert len(run["states"]) == n
        for p, h in run["states"].items():
            if digest(path / p) != h:
                raise ValueError("Changed state")
        assert run["restart"] == ("s" + tag[1] if n == 4 else None)
        assert len(read(path / "cost.json")["audit"]) == n
    return n


def clocks(path):
    n = verify(path)
    run = read(path / "result.json")
    old = path.name.endswith("H")
    cost = {} if old else read(path / "cost.json")
    result = {k: run[k] for k in ("wall", "setup", "cpu", "rss")}
    result["audit"] = run["audit"] if old else sum(cost["audit"])
    if not old:
        for field in ("matrix", "factor", "workspace", "reciprocal", "setup"):
            result["arrays_" + field] = sum(v[field] for v in cost["storage"].values())
    perf = sorted((path / "output").rglob("performance.json"))
    assert len(perf) == n
    months = {}
    total = Counter()
    for file in perf:
        p = read(file)
        month = file.parent.name
        v = Counter(p["exclusive_integration_seconds"])
        v.update(
            integration=p["integration_seconds"],
            output=p["output_seconds"],
            steps=p["coupling_intervals"],
            substeps=p["advection_substeps"],
        )
        solves = read(file.with_name("solves.json"))
        assert len(solves) == v["steps"] and all(not row["rejected"] for row in solves)
        if not old:
            audit = read(file.with_name("evaluation.json"))
            assert not audit["accepted"] and not audit["breaches"]
            direct = POLICIES[path.name[1]][1] == "direct"
            for row in solves:
                assert row["algorithm"] == ("direct LU" if direct else "CG")
                assert row["cg_status"] == (None if direct else 0)
                assert np.isfinite(row["true_algebraic_relative_residual"])
            v["linear"] = sum(row["linear_seconds"] for row in solves)
        v["advance"] = v["advection_except_probe"] + v["implicit_except_record"]
        v["matrix_setup"] = sum(row["matrix_setup_seconds"] for row in solves)
        total.update(v)
        months.setdefault(month, Counter()).update(v)
    assert total["steps"] == {4: 248, 10: 712, 50: 3160}[n]
    result.update(total)
    result["outside"] = (
        result["wall"]
        - result["integration"]
        - result["output"]
        - result["audit"]
        - result["setup"]
    )
    if n == 50:
        ordinary = [v for k, v in months.items() if k != "2008-02"]
        assert len(ordinary) == 11
        for key in ("integration", "output", "advance", "steps", "substeps"):
            result["ordinary_" + key] = sum(v[key] for v in ordinary)
        result["ordinary_months"] = [v["integration"] for v in ordinary]
        if not old:
            result["ordinary_audit"] = sum(cost["audit"][6:])
    return result


def decoded(path, target=REF, *, historical=False):
    count = 0
    for p in (path / "output").rglob("performance.json"):
        for file in p.parent.glob("*.nc"):
            rel = file.relative_to(path / "output")
            if rel.parts[0] == "fine" and target == REF:
                rel = "numerical_verification/L0/" + str(rel.relative_to("fine"))
            count += (exact_nc if historical else experimental_nc)(target / rel, file)
    return count


def qualify(tag, grids):
    path = D / tag
    v = clocks(path)
    out = {"clock": v}
    if tag.endswith("H"):
        out["decoded"] = decoded(path, historical=True)
    else:
        y = summarise(path, grids, 12 if tag.startswith("y") else 2, directory=D)
        y["balance"] = balance(path, grids)
        assert not any(y["performance"]["breaches"].values())
        if tag[1] in "RA":
            y["decoded"] = decoded(path)
        out["science"] = dict(
            compact(y),
            series=y["series"],
            budget=y["budget_delta_J"],
            distribution=y["distribution"],
        )
    save(D / (tag + ".summary.json"), out)
    print(tag, v["wall"], v["integration"], flush=True)


def projections(times):
    # Consistent integration clock across both services. Charge full February
    # (including setup) once, then its measured excess per decade.
    ordinary = times["ordinary_integration"][1] / 337
    excess = times["integration"][1] - 366 * ordinary

    def estimate(years):
        windows = (years + 9) // 10
        return dict(
            ordinary=ordinary * 365.2425 * years,
            decadal=ordinary * 365.2425 * years + excess * windows,
            annual=ordinary * 365.2425 * years + excess * years,
        )

    result = {str(k): estimate(k) for k in (1, 10, 100, 250)}
    result["4x250"] = {k: 4 * v for k, v in result["250"].items()}
    return result


def effect(rows, pair, clock):
    a, b = [rows[k][clock][1] for k in pair]
    return dict(speed=a / b, saved=1 - b / a, seconds=a - b)


def compare_fields(left, right, grids):
    ss = weight = 0.0
    peak = 0.0
    for h, (g, _) in grids.items():
        w = (g["area"] * g["H"])[g["active"]]
        for file in sorted((left / "output/L0" / h).glob("*/states.nc")):
            rhs = right / file.relative_to(left)
            d = (endpoint(file) - endpoint(rhs))[g["active"]]
            m = np.datetime64(file.parent.name, "M")
            days = int(
                ((m + 1).astype("datetime64[D]") - m.astype("datetime64[D]"))
                / np.timedelta64(1, "D")
            )
            ss += float(w @ (d * d)) * days
            weight += float(w.sum()) * days
            peak = max(peak, float(np.max(abs(d))))
    return dict(volume_rms_K=(ss / weight) ** 0.5, maximum_K=peak)


def aggregate(grids):
    short = {k: read(D / f"s{k}.summary.json") for k in ALL}
    first = {k: read(D / f"y{k}.summary.json") for k in ALL}
    checks = {}
    observations = {}
    times = {}
    rows = {}
    for k in ALL:
        y, z, s, r = (D / (p + k) for p in "yzsr")
        a = first[k]["clock"]
        b = clocks(z)
        w = D / ("w" + k)
        c = clocks(w)
        observations[k] = [a, b, c]
        t = times[k] = {
            key: stats([b[key], c[key]]) for key in a if key != "ordinary_months"
        }
        if k == "H":
            checks[k] = dict(
                first=first[k]["decoded"],
                repeat=decoded(z, historical=True),
                third=decoded(w, historical=True),
            )
            continue
        restart = clocks(r)
        proof = checks[k] = dict(
            short=replay(y, s),
            restart=replay(y, r),
            repeat=replay(y, z),
            third=replay(y, w),
            restart_cost=restart,
        )
        if k in "RAB":
            proof["component"] = replay(
                D.parent / "e04g4c" / ("y" + dict(R="ref", A="stream", B="cached")[k]),
                y,
            )
        if k == "C":
            proof["component"] = decoded(y, D.parent / "e04g4b/ydirect/output")
        if k == "D":
            proof["component"] = replay(D / "yC", y)
        sc = first[k]["science"]
        rows[k] = dict(
            workload="annual",
            scope="full",
            status="exact" if sc["decoded"] else "evaluable",
            runtime=t["wall"][1],
            memory=t["rss"][1],
            advance=t["advance"][1],
            setup=t["setup"][1] + t["matrix_setup"][1],
            restart=restart["wall"],
            error=sc["pool"]["both/B0"]["volume"]["nrmse"],
            short=short[k]["clock"]["wall"],
        )
        print(k, proof["repeat"], flush=True)
    assert all(t["substeps"] == times["H"]["substeps"] for t in times.values())
    effects = {
        pair: {
            clock: effect(times, pair, clock)
            for clock in (
                "wall",
                "integration",
                "advance",
                "advection_except_probe",
                "implicit_except_record",
            )
        }
        for pair in EDGES + ["H" + k for k in POLICIES] + ["RD", "RE"]
    }
    comparison = {
        pair: compare_fields(D / ("y" + pair[0]), D / ("y" + pair[1]), grids)
        for pair in EDGES
    }
    views = {
        x + "_" + y: frontier(rows, "annual", "full", minimize=(x, y))
        for x, y in (
            ("runtime", "error"),
            ("runtime", "memory"),
            ("runtime", "setup"),
            ("runtime", "restart"),
            ("advance", "error"),
            ("short", "error"),
        )
    }
    save(
        D / "results.json",
        dict(
            probe=read(D / "probe.json"),
            pin=PIN,
            policies=POLICIES,
            observations=observations,
            times=times,
            checks=checks,
            science={k: first[k]["science"] for k in POLICIES},
            short={k: v["clock"] for k, v in short.items()},
            effects=effects,
            component_errors=comparison,
            rows=rows,
            views=views,
            projections={k: projections(v) for k, v in times.items()},
            evidence={
                p.name: digest(p)
                for pattern in ("*.host", "*.details.json", "*.summary.json")
                for p in D.glob(pattern)
            },
        ),
    )


if __name__ == "__main__":
    admitted(REF.parent, PIN)
    manifest = read(D / "sR/trial.json")["inputs"]
    grids = {h: domain(ROOT, manifest, h) for h in ("north", "south")}
    for tag in sys.argv[1:]:
        if tag == "aggregate":
            aggregate(grids)
        else:
            qualify(tag, grids)
