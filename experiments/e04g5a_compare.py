"""Audit clocks, aggregate real timings and compare matched scientific states."""

from collections import defaultdict
from math import gcd
from statistics import median

import numpy as np
import xarray as xr
from e04g5a import (
    HEMS,
    HOURS,
    PHASES,
    REF,
    ROOT,
    D,
    Experiment,
    digest,
    endpoint,
    read,
    save,
)

from ssta_model.analysis.fidelity import field, pool
from ssta_model.analysis.fidelity_history import domain
from ssta_model.analysis.pareto import frontier, timing


def matched(n, m):
    k = gcd(n, m)
    return [(j * n // k, j * m // k) for j in range(1, k + 1)]


def verify(root):
    t = read(root / "trial.json")
    r = read(root / "result.json")
    identity = Experiment("D").identity()
    identity["artifacts"]["e04g5a.py"] = digest(ROOT / "experiments/e04g5a.py")
    assert all(t[k] == v for k, v in identity.items()) and t["experimental"]
    assert t["inputs"] == read(D / "a12/trial.json")["inputs"]
    for path, value in r["reference"].items():
        assert digest(REF / path) == value
    assert len(r["states"]) == (4 if t["fixed"] else 8)
    for path, value in r["states"].items():
        file = root / path
        assert digest(file) == value
        audit = read(file.parent / "evaluation.json")
        assert not audit["breaches"] and not audit["accepted"]
    return len(r["states"])


def performance(tag, forecast):
    root = D / tag
    verify(root)
    t = read(root / "trial.json")
    r = read(root / "result.json")
    total = defaultdict(float)
    worst = defaultdict(float)
    for name in r["states"]:
        folder = (root / name).parent
        p, h, m = folder.parts[-3:]
        plan = next(x for x in forecast[f"{p}/{h}/{t['hours']}"] if x["month"] == m)
        perf = read(folder / "performance.json")
        b = read(folder / "budget.json")
        a = read(folder / "evaluation.json")["audit"]
        s = read(folder / "solves.json")
        stages = read(folder / "stages.json")
        assert plan["n"] == len(s) == perf["coupling_intervals"]
        assert plan["monitors"] == len(stages)
        assert plan["steps"] == perf["advection_substeps"]
        assert plan["dt"] == b["coupling_dt_seconds"]
        assert b["advection_max_absolute_face_CFL"] <= 0.25
        for key in [
            "integration_seconds",
            "output_seconds",
            "coupling_intervals",
            "advection_substeps",
        ]:
            total[key] += perf[key]
        for k, v in perf["exclusive_integration_seconds"].items():
            total[k] += v
        total["matrix_setup"] += sum(x["matrix_setup_seconds"] for x in s)
        total["linear"] += sum(x["linear_seconds"] for x in s)
        total["builds"] += sum(not x["matrix_reused"] for x in s)
        total["stages"] += len(stages)
        for k, v in dict(
            month=b["whole_step_relative_budget"],
            stage=max(x["relative_budget_residual"] for x in stages),
            closure_K=a["cellwise_closure_K"],
            physical_W_m2=max(x["physical_maximum_W_m2"] for x in s),
            source=max(
                x["relative_error"] for x in a["independent_source_energies"].values()
            ),
            boundary=a["boundary_import_relative_error"] or 0,
            cfl=b["advection_max_absolute_face_CFL"],
        ).items():
            worst[k] = max(worst[k], abs(v))
    factors = [x for group in r["storage"].values() for x in group]
    assert total["builds"] == len(factors)
    return dict(
        total,
        guards=worst,
        lu=sum(x["setup"] for x in factors),
        bytes=sum(x["factor"] for x in factors),
        **{k: r[k] for k in ["wall", "rss", "cpu", "setup", "audit"]},
    )


def folder(tag, p, h, m):
    return (REF if tag == "R" else D / tag / "output") / p / h / m


def compare(left, right, grids, months, detail):
    groups = defaultdict(list)
    records = {}
    for h, (g, masks) in grids.items():
        for m in months:

            def fields(tag, h=h, m=m):
                c, b = (folder(tag, p, h, m) for p in PHASES)
                control = endpoint(
                    (folder("R", PHASES[0], h, m) if tag.startswith("f") else c)
                    / "states.nc"
                )
                full = endpoint(b / "states.nc")
                return dict(control=control, B0=full, contrast=full - control)

            ref, alt = fields(left), fields(right)
            seconds = read(folder(right, "L0", h, m) / "evaluation.json")["audit"][
                "duration_seconds"
            ]
            for k, v in alt.items():
                if k != "B0" and (left.startswith("f") or right.startswith("f")):
                    continue
                row = field(ref[k], v, g, m)
                groups[k].append((seconds, row))
                regions = (
                    {
                        name: field(ref[k], v, g, m, region=mask)
                        for name, mask in masks.items()
                    }
                    if detail
                    else {}
                )
                for name, x in regions.items():
                    groups[k + "/" + name].append((seconds, x))
                records[f"{h}/{m}/{k}"] = dict(row, regions=regions)
            for p in PHASES:
                if p == "L_control" and (left.startswith("f") or right.startswith("f")):
                    continue
                for file in ("budget", "physical_exchange"):
                    a, b = [
                        read(folder(tag, p, h, m) / (file + ".json"))
                        for tag in (left, right)
                    ]
                    records[f"{h}/{m}/{p}/{file}"] = {
                        k: b[k] - v for k, v in a.items() if k.endswith("_J")
                    }
    summary = {k: pool(v) for k, v in groups.items()}
    save(
        D / "pairs" / (left + "-" + right + ".json"),
        dict(summary=summary, records=records),
    )
    out = {k: v for k, v in summary.items() if "/" not in k}
    if detail:
        out["endpoints"] = {}
        for key, row in records.items():
            if "regions" not in row:
                continue
            vol = row["volume"]
            out["endpoints"][key] = [
                row["area"]["rms_K"],
                vol["rms_K"],
                *row["area"]["abs_error_K"],
                row["max_K"],
                row["heat_J"],
                vol["correlation"],
                vol["std_ratio"],
                vol["variance_ratio"],
            ]
        out["budget_peak_J"] = {
            k: max(abs(row[k]) for row in records.values() if k in row)
            for k in (
                "atmospheric_forcing_J",
                "ekman_mean_gradient_J",
                "air_sea_damping_J",
                "obduction_damping_J",
                "import_J",
                "export_J",
                "split_quadrature_mismatch_J",
            )
        }
        out["regional"] = max(
            (
                dict(name=k, rms=v["area"]["rms_K"])
                for k, v in summary.items()
                if k.startswith("B0/")
            ),
            key=lambda x: x["rms"],
        )
    return out


def february(tag, grids, reference="R"):
    worst = {"rms": 0.0, "p99": 0.0, "peak": 0.0}
    rows = []
    for h, (g, masks) in grids.items():
        with (
            xr.open_dataset(folder(tag, "L0", h, "2008-02") / "states.nc") as trial,
            xr.open_dataset(folder(reference, "L0", h, "2008-02") / "states.nc") as ref,
        ):
            n, m = len(ref.time) - 1, len(trial.time) - 1
            for i, j in matched(n, m):
                assert (
                    abs(float(ref.elapsed_seconds[i]) - float(trial.elapsed_seconds[j]))
                    < 1e-6
                )
                assert ref.time.values[i] == trial.time.values[j]
                a, b = (
                    ref.temperature_anomaly.values[i],
                    trial.temperature_anomaly.values[j],
                )
                item = field(a, b, g, ref.time.values[i])
                if reference == "a6":
                    for name, mask in masks.items():
                        if not mask.any():
                            continue
                        reg = field(a, b, g, ref.time.values[i], region=mask)
                        for key, value in [
                            ("rms", reg["area"]["rms_K"]),
                            ("p99", reg["area"]["abs_error_K"][1]),
                            ("peak", reg["max_K"]),
                        ]:
                            if value > worst[key]:
                                worst[key] = value
                                worst[key + "_where"] = [
                                    h,
                                    name,
                                    str(ref.time.values[i]),
                                ]
                rows.append(dict(h=h, seconds=int(ref.elapsed_seconds[i]), **item))
    save(D / "pairs" / (reference + "-" + tag + "-common.json"), rows)
    return dict(
        per_hemisphere=len(rows) // 2,
        regional=worst if reference == "a6" else None,
        peak=max(x["max_K"] for x in rows),
        terminal=max(x["max_K"] for x in rows if x["seconds"] == 29 * 86400),
    )


def analysis():
    forecast = read(D / "forecast.json")
    times = {
        p.parent.name: performance(p.parent.name, forecast)
        for p in sorted(D.glob("*/result.json"))
    }
    grids = {}
    for h in HEMS:
        g, masks = domain(ROOT, read(D / "a12/trial.json")["inputs"], h)
        z = np.load(D / (h + ".npz"))
        for k in ("rapid", "high_latitude"):
            masks[k] = z[k]
        grids[h] = (g, masks)
    (D / "pairs").mkdir(exist_ok=True)
    stats = {}
    common = {}
    rows = {}
    base = median(times[k]["integration_seconds"] for k in ["a12", "b12", "r12"])
    for h in HOURS[1:]:
        tag = "a" + str(h)
        tags = [k + str(h) for k in "abr" if k + str(h) in times]
        for rep in tags[1:]:
            for path in read(D / tag / "result.json")["states"]:
                np.testing.assert_array_equal(
                    endpoint(D / tag / path), endpoint(D / rep / path)
                )
        common[tag] = february(tag, grids)
        common["fine-" + tag] = february(tag, grids, "a6")
        for left in ["R", "a6", "a12"]:
            stats[left + "-" + tag] = compare(
                left, tag, grids, ["2008-02", "2008-03"], left != "a12"
            )
        s = stats["a6-" + tag]
        rows[h] = dict(
            workload="FebMar",
            scope="integration",
            status="evaluable",
            **timing([times[k]["integration_seconds"] for k in tags], base),
            wall=median(times[k]["wall"] for k in tags),
            memory=max(times[k]["rss"] for k in tags),
            volume=s["B0"]["volume"]["nrmse"],
            area=s["B0"]["area"]["nrmse"],
            maximum=s["B0"]["max_K"],
            regional=s["regional"]["rms"],
            contrast=s["contrast"]["volume"]["nrmse"],
            builds=times[tag]["builds"],
            prediction=sum(
                x["prediction"]
                for k, v in forecast.items()
                if k.endswith("/" + str(h))
                for x in v[:2]
            ),
        )
    for tag in times:
        if tag.startswith("f"):
            for left in ["R", "a" + tag[1:], "f6"]:
                stats[left + "-" + tag] = compare(
                    left, tag, grids, ["2008-02", "2008-03"], left == "R"
                )
        if tag.startswith("s"):
            for left in ["R", "s12"]:
                stats[left + "-" + tag] = compare(
                    left, tag, grids, ["2008-08", "2008-09"], left == "R"
                )
    fronts = {
        k: frontier(rows, "FebMar", "integration", minimize=["runtime", k])
        for k in (
            "area",
            "volume",
            "contrast",
            "maximum",
            "regional",
            "builds",
            "memory",
        )
    }
    anchors = {}
    for h in HEMS:
        for tag, ref in [("f6", REF / "numerical_verification"), ("a12", REF)]:
            with (
                xr.open_dataset(ref / "L0" / h / "2008-02/states.nc") as a,
                xr.open_dataset(folder(tag, "L0", h, "2008-02") / "states.nc") as b,
            ):
                np.testing.assert_array_equal(a.time, b.time)
                np.testing.assert_array_equal(a.elapsed_seconds, b.elapsed_seconds)
                anchors[tag + "/" + h] = float(
                    np.nanmax(
                        abs(a.temperature_anomaly.values - b.temperature_anomaly.values)
                    )
                )
    result = dict(
        anchor_peak_K=anchors,
        times=times,
        fronts=fronts,
        rows=rows,
        common=common,
        science=stats,
        limits=read(D / "limits.json"),
        forecast=forecast,
        evidence={
            str(p.relative_to(D)): digest(p)
            for p in [
                D / "forecast.json",
                D / "limits.json",
                *D.glob("*.npz"),
                *D.glob("*/result.json"),
                *D.glob("*/trial.json"),
                *sorted((D / "pairs").glob("*.json")),
            ]
        },
    )
    save(D / "results.json", result)


if __name__ == "__main__":
    analysis()
