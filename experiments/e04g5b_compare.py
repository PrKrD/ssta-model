"""Exact-time comparisons; no interpolation of states, clocks or failures."""

import sys
from collections import defaultdict
from functools import lru_cache

import numpy as np
import xarray as xr
from e04g5a_compare import matched
from e04g5b import (
    HEMS,
    PHASES,
    REF,
    ROOT,
    WINDOWS,
    D,
    Experiment,
    check_schedule,
    clock,
    decode,
    digest,
    endpoint,
    read,
    rep,
    save,
)

from ssta_model.analysis.fidelity import field, pool
from ssta_model.analysis.fidelity_history import domain
from ssta_model.analysis.refinement import difference_statistics


def months(tag):
    a, b = WINDOWS[tag[0]]
    return [str(m) for m in rep.b.MONTHS[a : b + 1]]


def folder(tag, h, m, p="L0"):
    return (REF if tag == "R" else D / tag / "output") / p / h / m


@lru_cache(maxsize=2)
def grid(h):
    g, masks = domain(ROOT, read(D / "a12250/trial.json")["inputs"], h)
    z = np.load(ROOT / f"runs/e04g5a/{h}.npz")
    for key in ["rapid", "high_latitude"]:
        masks[key] = z[key]
    masks["full_active"] = g["active"]
    if h == "north":
        y, x = np.indices(g["active"].shape)
        i, j = (
            np.flatnonzero(g["latitude"] == 36.125)[0],
            np.flatnonzero(g["longitude"] == 286.125)[0],
        )
        np.testing.assert_array_equal(
            masks["Gulf Stream"], g["active"] & ((x - j) ** 2 + (y - i) ** 2 <= 25)
        )
    return g, masks


@lru_cache
def controls():
    return read(D / "controls.json")


def verify(root):
    tag = root.name
    mode, hours, target = decode(tag)
    t, r = read(root / "trial.json"), read(root / "result.json")
    identity = Experiment("D").identity()
    for name in ("e04g5a.py", "e04g5b.py", "e04g5b_controls.py"):
        identity["artifacts"][name] = digest(ROOT / "experiments" / name)
    assert all(t[k] == v for k, v in identity.items()) and t["controls"] == digest(
        D / "controls.json"
    )
    assert t["experimental"] and t["inputs"] == read(D / "a12250/trial.json")["inputs"]
    assert (t["hours"], t["target"], t["fixed"], t["first"], t["last"]) == (
        hours,
        target,
        mode == "f",
        *WINDOWS[mode],
    )
    for name, value in r["reference"].items():
        assert digest(REF / name) == value
    assert len(r["states"]) == len(months(tag)) * (2 if t["fixed"] else 4)
    for name, value in r["states"].items():
        path = root / name
        assert digest(path) == value
        a = read(path.parent / "evaluation.json")
        assert not a["accepted"] and not a["breaches"]
        check_schedule(path.parent, a["schedule"])
        p, h, m = path.parent.parts[-3:]
        assert m in months(tag) and h in HEMS and p in PHASES
        execution = read(path.parent / "execution.json")
        assert (
            execution["experimental_cfl"] == target
            and execution["fixed_E04f_bracket"] == t["fixed"]
        )
        assert execution["resolved_case"] == dict(
            t["inputs"]["cases"][p + "/" + h], days=hours / 24
        )
        assert a["exceeds"] == (a["schedule"]["cfl"] > 0.25)
        assert a["audit"]["physical_guard_summary"]["maximum_CFL"] <= target + 1e-12
    return len(r["states"])


def performance(tag):
    root = D / tag
    verify(root)
    result = read(root / "result.json")
    _, hours, target = decode(tag)
    steps = defaultdict(float)
    worst = defaultdict(float)
    per_month = defaultdict(float)
    for name in result["states"]:
        f = (root / name).parent
        p, h, m = f.parts[-3:]
        ev = read(f / "evaluation.json")
        audit = ev["audit"]
        perf = read(f / "performance.json")
        solves = read(f / "solves.json")
        stages = read(f / "stages.json")
        adv = read(f / "advection.json")
        rate = controls()["clocks"][h + "/12"][0]["cfl"] / 3600 if p == "L0" else 0
        plan = clock(np.datetime64(m), hours, rate, target)
        check_schedule(f, plan)
        assert len(stages) == plan["monitors"] and len(solves) == plan["n"]
        for x in adv:
            assert x["experimental_target"] == target and x["exceeds_reference"] == (
                x["max_absolute_face_CFL"] > 0.25
            )
        for k in ("steps", "rhs", "half", "n", "monitors"):
            steps[k] += plan[k]
        for k, v in perf["exclusive_integration_seconds"].items():
            steps[k] += v
        for k in ("integration_seconds", "output_seconds"):
            steps[k] += perf[k]
        per_month[m] += perf["integration_seconds"]
        steps["builds"] += sum(not x["matrix_reused"] for x in solves)
        steps["matrix_setup"] += sum(x["matrix_setup_seconds"] for x in solves)
        steps["linear"] += sum(x["linear_seconds"] for x in solves)
        steps["exceedances"] += sum(x["exceeds_reference"] for x in adv)
        for k, v in dict(
            **audit["physical_guard_summary"],
            source=max(
                x["relative_error"]
                for x in audit["independent_source_energies"].values()
            ),
            boundary=audit["boundary_import_relative_error"] or 0,
            closure_K=audit["cellwise_closure_K"],
            month=read(f / "budget.json")["whole_step_relative_budget"],
        ).items():
            worst[k] = max(worst[k], abs(v))
    factors = [x for group in result["storage"].values() for x in group]
    assert steps["builds"] == len(factors)
    return dict(
        steps,
        guards=worst,
        monthly=per_month,
        lu=sum(x["setup"] for x in factors),
        factor_bytes=sum(x["factor"] for x in factors),
        **{k: result[k] for k in ["wall", "setup", "cpu", "audit", "rss"]},
    )


def limits(row):
    return [k for k, v in controls()["history"]["criteria"].items() if row[k] > v]


def gate(left, right):
    worst = {k: 0.0 for k in controls()["history"]["criteria"]}
    regions = defaultdict(float)
    failures = []
    rows = []
    for m in months(right):
        for h in HEMS:
            g, masks = grid(h)
            with (
                xr.open_dataset(folder(left, h, m) / "states.nc") as a,
                xr.open_dataset(folder(right, h, m) / "states.nc") as b,
            ):
                n, q = len(a.time) - 1, len(b.time) - 1
                indices = matched(n, q) if n and q else [(n, q)]
                for i, j in indices:
                    assert a.time.values[i] == b.time.values[j]
                    assert (
                        abs(a.elapsed_seconds.values[i] - b.elapsed_seconds.values[j])
                        < 1e-6
                    )
                    delta = (
                        b.temperature_anomaly.values[j]
                        - a.temperature_anomaly.values[i]
                    )
                    stamp = str(a.time.values[i].astype("datetime64[s]"))
                    for name, mask in masks.items():
                        v = difference_statistics(delta, g["area"], mask)
                        key = h + "/" + name
                        regions[key] = max(regions[key], v["p99_K"])
                        for k in controls()["history"]["criteria"]:
                            if v[k] > worst[k]:
                                worst[k] = v[k]
                                worst[k + "_where"] = [key, stamp]
                        fail = limits(v)
                        if fail:
                            ij = np.unravel_index(
                                np.argmax(np.where(mask, abs(delta), -1)), mask.shape
                            )
                            failures.append(
                                dict(
                                    scope=key,
                                    time=stamp,
                                    failed=fail,
                                    latitude=float(g["latitude"][ij[0]]),
                                    longitude=float(g["longitude"][ij[1]]),
                                    **v,
                                )
                            )
                        if name in (
                            "Gulf Stream",
                            "full_active",
                            "rapid",
                            "strong_current_top_decile",
                        ):
                            rows.append(
                                [key, stamp, v["rms_K"], v["p99_K"], v["maximum_K"]]
                            )
    failures.sort(key=lambda x: x["time"])
    return dict(
        worst=worst,
        regions=regions,
        first=failures[0] if failures else None,
        count=len(failures),
        dates=sum(x[0] == "north/full_active" for x in rows),
        failures=failures,
        series=rows,
    )


def values(tag, h, m):
    b = endpoint(folder(tag, h, m) / "states.nc")
    c = endpoint(
        folder("R" if tag.startswith("f") else tag, h, m, "L_control") / "states.nc"
    )
    return dict(B0=b, control=c, contrast=b - c)


def compare(left, right):
    groups = defaultdict(list)
    records = {}
    budgets = defaultdict(float)
    fixed = left.startswith("f") or right.startswith("f")
    for m in months(right):
        for h in HEMS:
            g, masks = grid(h)
            a, b = values(left, h, m), values(right, h, m)
            seconds = read(folder(right, h, m) / "evaluation.json")["audit"][
                "duration_seconds"
            ]
            for k in ["B0"] if fixed else b:
                v = field(a[k], b[k], g, m)
                groups[k].append((seconds, v))
                records[h + "/" + m + "/" + k] = v
                if k == "B0":
                    for name, mask in masks.items():
                        groups["region/" + name].append(
                            (
                                seconds,
                                field(a[k], b[k], g, m, region=mask, detail=False),
                            )
                        )
            for p in ["L0"] if fixed else PHASES:
                for f in ("budget", "physical_exchange"):
                    x, y = [
                        read(folder(tag, h, m, p) / (f + ".json"))
                        for tag in (left, right)
                    ]
                    for key, v in x.items():
                        if key.endswith("_J"):
                            budgets[key] = max(budgets[key], abs(y[key] - v))
    summary = {k: pool(v) for k, v in groups.items()}
    return dict(summary=summary, records=records, budgets=budgets)


def interaction(r, c, a, j):
    return j - c - a + r


def interactions(tags):
    rows = []
    for m in months(tags[-1]):
        for h in HEMS:
            g, masks = grid(h)
            r, c, a, j = [endpoint(folder(tag, h, m) / "states.nc") for tag in tags]
            x, y = c - r, a - r
            i = interaction(r, c, a, j)
            for name in (
                "full_active",
                "strong_current_top_decile",
                "artificial_boundary_neighbourhood",
                "rapid",
                "Gulf Stream",
                "Kuroshio",
                "wet_edge",
            ):
                if name not in masks:
                    continue
                mask = masks[name]
                for key, w in (("area", g["area"]), ("volume", g["area"] * g["H"])):

                    def mean(z, mask=mask, w=w):
                        return float(np.average(z[mask], weights=w[mask]))

                    rows.append(
                        dict(
                            h=h,
                            m=m,
                            name=name,
                            weight=key,
                            rms=[mean(z * z) ** 0.5 for z in [x, y, j - r, i]],
                            cross=mean(x * y),
                            cancel=mean((x * y < 0).astype(float)),
                        )
                    )
    return rows


def record(left, right, with_gate):
    file = D / "pairs" / f"{left}-{right}.json"
    if file.exists():
        return read(file)
    result = compare(left, right)
    if with_gate:
        result["gate"] = gate(left, right)
    save(file, result)
    print(left, right, result.get("gate", {}).get("count"), flush=True)
    return result


def evaluate(tags):
    (D / "pairs").mkdir(exist_ok=True)
    for tag in tags:
        root = D / tag
        stats = root / "stats.json"
        if not stats.exists():
            save(stats, performance(tag))
        mode, hours, target = decode(tag)
        if mode in "wbr":
            if mode != "w":
                prior = ("a" if mode == "b" else "y") + tag[1:]
                for path in read(root / "result.json")["states"]:
                    with (
                        xr.open_dataset(root / path) as a,
                        xr.open_dataset(D / prior / path) as b,
                    ):
                        np.testing.assert_array_equal(a.time, b.time)
                        np.testing.assert_array_equal(
                            a.temperature_anomaly, b.temperature_anomaly
                        )
            continue
        if mode == "f":
            record("a" + tag[1:], tag, True)
            if tag != "f06250":
                record("f06250", tag, True)
            if tag == "f24500":
                path = D / "pairs" / "interaction-f24500.json"
                if not path.exists():
                    save(path, interactions(["f12250", "f24250", "f12500", "f24500"]))
            continue
        for left in [
            "R",
            mode + "12250",
            mode + "06250",
            mode + "06125",
            mode + "12125",
        ]:
            if left == tag or (left != "R" and not (D / left / "result.json").exists()):
                continue
            if left.endswith("12125") and hours != 12:
                continue
            record(left, tag, left != "R")
        if hours in (18, 24) and target > 0.25:
            group = [
                mode + k for k in ("12250", tag[1:3] + "250", "12" + tag[-3:], tag[1:])
            ]
            path = D / "pairs" / ("interaction-" + tag + ".json")
            if (
                all((D / k / "result.json").exists() for k in group)
                and not path.exists()
            ):
                save(path, interactions(group))


if __name__ == "__main__":
    evaluate(sys.argv[1:])
