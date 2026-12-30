"""Cross-service qualification from fresh and preserved reference evidence."""

from collections import defaultdict
from statistics import median

import numpy as np
import xarray as xr
from e04g6a import MONTHS, REF, ROOT, D, digest, endpoint, fingerprint, read, save

OLD = ROOT / "runs/e04g5d"


def location(tag):
    return (
        D / tag / ("wD50" if tag[0] in "wp" else "aD50") if tag[-1] in "BV" else D / tag
    )


def physical(rows):
    return [
        {
            k: v
            for k, v in x.items()
            if k
            not in (
                "diagnostics_seconds",
                "linear_seconds",
                "matrix_setup_seconds",
                "wall_seconds",
            )
        }
        for x in rows
    ]


def full(tag):
    path = location(tag)
    r = read(path / "result.json")
    out = defaultdict(float)
    files = list((path / "output").glob("*/*/*/performance.json"))
    assert len(files) == (8 if tag[0] in "wp" else 48)
    for f in files:
        p = read(f)
        for k, v in p["exclusive_integration_seconds"].items():
            out[k] += v
        for k in ("integration", "output", "advection", "implicit"):
            out[k] += p[k + "_seconds"]
        out["steps"] += p["advection_substeps"]
        solves = read(f.parent / "solves.json")
        out["solves"] += len(solves)
        out["matrix_setup"] += sum(x["matrix_setup_seconds"] for x in solves)
        if tag[-1] != "H":
            out["linear"] += sum(x["linear_seconds"] for x in solves)
        assert not any(x["rejected"] for x in solves)
    return dict(
        out,
        **{k: r[k] for k in ("wall", "setup", "cpu", "audit", "rss")},
        factor_s=sum(x["setup"] for x in r["storage"].values())
        if "storage" in r
        else None,
    )


def compact(tag):
    r = read(D / tag / "result.json")
    rows = list(r["records"].values())
    total = {
        k: sum(x[k] for x in rows)
        for k in (
            "solves",
            "output",
            "integration",
            "linear_s",
            "advection_s",
            "thermal_s",
        )
    }
    steps = sum(
        x["budget"]["advection_substeps"] if "budget" in x else x["steps"] for x in rows
    )
    return dict(
        wall=r["wall"],
        cpu=r["cpu"],
        setup=r["setup"],
        rss=max(r["rss"]),
        monthly_peak=r["rss"][3::4],
        steps=steps,
        factor_s=r["factor_s"],
        advection=total.pop("advection_s"),
        implicit=total.pop("thermal_s"),
        linear=total.pop("linear_s"),
        **total,
    )


def latency():
    r = read(D / "lI/result.json")

    def quantile(x):
        return [len(x), *np.percentile(np.array(x) * 1000, [50, 95, 99, 100]).tolist()]

    warm = [x for x in r["latency"] if x[0] > 1]
    result = {
        "burst": quantile(r["burst"]),
        "snapshot": quantile([x[-1] for x in warm if x[-1] is not None]),
    }
    for phase in ("L0", "L_control"):
        for h in ("north", "south"):
            rows = [x for x in warm if x[1:3] == [phase, h]]
            result[phase + "/" + h] = dict(
                advance=quantile([x[4] for x in rows if x[5] is None]),
                with_snapshot=quantile([x[4] + x[5] for x in rows if x[5] is not None]),
            )
    return result


def verify_full(tag):
    path = location(tag)
    expected = OLD / ("aR" if tag.endswith("H") else "aD50") / "output"
    fields = 0
    for f in (path / "output").glob("*/*/*/states.nc"):
        ref = expected / f.relative_to(path / "output")
        with xr.open_dataset(f) as a, xr.open_dataset(ref) as b:
            for k in (
                "time",
                "elapsed_seconds",
                "latitude",
                "longitude",
                "temperature_anomaly",
            ):
                np.testing.assert_array_equal(a[k], b[k])
            fields += len(a.time)
        if not tag.endswith("H"):
            for name in (
                "budget",
                "physical_exchange",
                "stages",
                "monitor",
                "advection",
                "solves",
            ):
                left, right = [read(p.parent / (name + ".json")) for p in (ref, f)]
                if name in ("advection", "solves"):
                    left, right = physical(left), physical(right)
                assert left == right, (tag, f, name)
            with (
                xr.open_dataset(f.parent / "tendencies.nc") as a,
                xr.open_dataset(ref.parent / "tendencies.nc") as b,
            ):
                xr.testing.assert_equal(a, b)
    return fields


def compare(tag):
    r = read(D / tag / "result.json")
    scientific = tag.endswith("S")
    first, last = (13, 13) if tag == "rS" else (1, 60 if tag[0] == "l" else 12)
    fields = 0
    worst = defaultdict(float)
    prior = {}
    for i in range(first, last + 1):
        m = str(MONTHS[i])
        base = OLD / ("aD50" if i <= 12 else "lD50") / "output"
        for h in ("north", "south"):
            for phase in ("L_control", "L0"):
                key = f"{phase}/{h}/{m}"
                x = r["records"][key]
                if (phase, h) not in prior:
                    path = (
                        REF / f"initial_{h}.nc"
                        if first == 1
                        else OLD
                        / "aD50/output"
                        / phase
                        / h
                        / str(MONTHS[i - 1])
                        / "states.nc"
                    )
                    prior[phase, h] = fingerprint(endpoint(path))
                assert x["initial"] == prior[phase, h]
                if phase == "L_control":
                    donors = [x["initial"], x["state"]]
                else:
                    assert x["donors"] == donors
                ref = base / key
                with xr.open_dataset(ref / "states.nc") as a:
                    arr = a.temperature_anomaly.values
                    assert fingerprint(arr[-1]) == x["state"]
                    assert a.time.values[-1] == MONTHS[i] + 1
                    assert len(x["obs"]) == max(len(arr) - 1, 0)
                    for j, v in x["obs"].items():
                        assert int(j) * 43200 == a.elapsed_seconds.values[int(j)]
                        assert fingerprint(arr[int(j)]) == v
                    fields += max(len(arr) - 1, 1)
                prior[phase, h] = x["state"]
                budget = read(ref / "budget.json")
                assert x["solves"] == budget["implicit_stages"]
                if not scientific:
                    assert (
                        x["dt"] == budget["coupling_dt_seconds"]
                        and x["steps"] == budget["advection_substeps"]
                        and x["cfl"] == budget["advection_max_absolute_face_CFL"]
                    )
                    continue
                assert (
                    fingerprint(np.load(D / tag / (key + ".npy"), allow_pickle=False))
                    == x["state"]
                )
                assert x["budget"] == budget, (key, x["budget"], budget)
                monitor = read(ref / "monitor.json")
                assert x["stages"] == len(monitor)
                assert x["minimum_K"] == min(v["minimum_K"] for v in monitor)
                assert x["maximum_K"] == max(v["maximum_K"] for v in monitor)
                assert x["stage_relative"] == max(
                    v["relative_budget_residual"] for v in read(ref / "stages.json")
                )
                for name in (
                    "maximum_budget_residual_w_m2",
                    "solver_relative_residual",
                    "whole_step_relative_budget",
                    "advection_relative_budget_residual",
                    "advection_max_absolute_face_CFL",
                ):
                    worst[name] = max(worst[name], budget[name])
                worst["stage"] = max(worst["stage"], x["stage_relative"])
                if phase == "L0":
                    expected = read(ref / "physical_exchange.json")
                    worst["import_relative"] = max(
                        worst["import_relative"], x["import_relative"]
                    )
                    for k, v in x["exchange"].items():
                        scale = (
                            max(abs(expected[k]), 1.0)
                            if k != "split_quadrature_mismatch_J"
                            else max(
                                abs(expected["up_A_J"]), abs(expected["up_B_J"]), 1.0
                            )
                        )
                        delta = abs(v - expected[k])
                        assert delta <= 1e5 + 1e-11 * scale, (key, k, v, expected[k])
                        worst[k] = max(worst[k], delta)
                        worst[k + "_scaled"] = max(worst[k + "_scaled"], delta / scale)
    return dict(
        fields=fields,
        months=last - first + 1,
        transactions=len(r["records"]),
        worst=worst,
    )


def main():
    tags = "yH aB aV aS aI bI bS bV bB zH lS rS lI".split()
    trials = {}
    checks = {}
    for tag in tags:
        print(tag, flush=True)
        path = location(tag)
        v = full(tag) if tag[-1] in "HBV" else compact(tag)
        v["bytes"] = sum(f.stat().st_size for f in path.rglob("*") if f.is_file())
        v["host"] = (D / (tag + ".host")).read_text().splitlines()
        trials[tag] = v
        checks[tag] = verify_full(tag) if tag[-1] in "HBV" else compare(tag)
    summary = {}
    for k in "HBVSI":
        pair = [trials[p + k] for p in ("yz" if k == "H" else "ab")]
        summary[k] = {}
        for field in (
            "integration",
            "wall",
            "setup",
            "output",
            "advection",
            "implicit",
            "cpu",
            "bytes",
            "rss",
        ):
            a, b = [x[field] for x in pair]
            summary[k][field] = [median([a, b]), abs(a - b) / 2]
    profiles = {}
    for k in "BVSI":
        p = read(D / ("p" + k) / "profile.json")
        profiles[k] = dict(
            bytes=p["traced_bytes"],
            rows=[
                v
                for v in p["rows"]
                if v["name"]
                in (
                    "_observe_faces",
                    "weighted_percentiles",
                    "ledger_temperature",
                    "implicit_increments",
                    "solver_record",
                    "_advance_steps",
                    "sample",
                    "advance_month",
                    "reduce",
                    "exchange",
                    "solve",
                    "verify_pair",
                    "audit_case",
                )
                and v["total_s"] > 0.05
            ],
        )
    evidence = {
        str(f.relative_to(D)): digest(f)
        for tag in tags
        for f in location(tag).glob("*.json")
    }
    manifest = read(D / "lS/trial.json")
    save(
        D / "results.json",
        dict(
            summary=summary,
            trials=trials,
            checks=checks,
            latency_ms=latency(),
            profiles=profiles,
            evidence=evidence,
            base=read(D / "declaration.json")["base"],
            identity=manifest["identity"],
            source=manifest["inputs"]["execution"]["source"],
            historical_pin=read(D / "yH/result.json")["pin"],
            policy="D50; fixed H, matched control and B0, 12h, CFL .50",
            services=dict(
                B="5d full",
                H="historical E04f 12h .25",
                V="verification",
                S="scientific",
                I="interactive",
            ),
            first="2008-02",
            annual_end="2009-01",
            sustained_end="2013-01",
        ),
    )


if __name__ == "__main__":
    main()
