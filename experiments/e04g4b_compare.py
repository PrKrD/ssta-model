"""Evaluate opt-in precision trials against the uninterrupted native E04f fields."""

import sys
from pathlib import Path

import numpy as np
import xarray as xr
from e04g2_compare import PIN, exact_nc
from e04g3_bench import REF, ROOT, digest, read, save
from e04g3_compare import performance, replay, stats, summarise, trade
from e04g4b import D, Experiment

from ssta_model.analysis.fidelity_history import admitted, domain
from ssta_model.analysis.pareto import frontier
from ssta_model.monthly_audit import endpoint

YEAR = ("ref", "direct", "ir", "defect", "low", "rounded", "mixed")
SHORT = (*YEAR, "store")


def verify(path, n):
    trial = read(path / "trial.json")
    policy = trial["policy"]
    for k, v in Experiment(policy).identity().items():
        if trial[k] != v:
            raise ValueError("Changed experiment")
    if (
        not trial["experimental"]
        or trial["inputs"] != read(D / "sref/trial.json")["inputs"]
    ):
        raise ValueError("Changed admission")
    states = read(path / "result.json")["states"]
    if len(states) != n:
        raise ValueError("Incomplete trajectory")
    for p, h in states.items():
        if digest(path / p) != h:
            raise ValueError("Changed output")
    return policy


def balance(path, grids):
    signed = gross = scale = mass = 0.0
    local = {}
    cfl = 0.0
    for h, (g, masks) in grids.items():
        wet = g["active"]
        volume = g["area"] * g["H"]
        mass += float(volume[wet].sum())
        residual = np.zeros_like(volume)
        for folder in sorted((path / "output/L0" / h).iterdir()):
            audit = read(folder / "evaluation.json")
            if audit["accepted"]:
                raise ValueError("Not a trial")
            b = read(folder / "budget.json")
            cfl = max(cfl, b["advection_max_absolute_face_CFL"])
            days = audit["audit"]["duration_seconds"] / 86400
            with xr.open_dataset(folder / "tendencies.nc") as d:
                x = d.numerical_residual.values * days
                scale += float(
                    np.sum(abs(d.net_tendency.values[wet]) * days * volume[wet])
                )
            residual[wet] += x[wet]
            signed += float(np.sum(x[wet] * volume[wet]))
            gross += float(np.sum(abs(x[wet]) * volume[wet]))
        for name, m in masks.items():
            local[h + "/" + name] = float(
                np.average(abs(residual[m]), weights=volume[m])
            )
    return dict(
        signed_K=signed / mass,
        gross_K=gross / mass,
        gross_J=gross * 1025 * 3990,
        gross_relative=gross / scale,
        maximum_CFL=cfl,
        worst=max(local, key=local.get),
        worst_K=max(local.values()),
    )


def boundary():
    # First February, zero initial control. Re-evaluate the independent inflow.
    from e04g3_bench import admit
    from e04g4b import CACHE

    _, rs, _ = admit(CACHE)
    g = rs["L0", "north"].grid
    path = D / "sface/output"
    t = endpoint(path / "L_control/north/2008-02/states.nc")
    actual = read(path / "L0/north/2008-02/physical_exchange.json")["import_J"]
    face = 0.5 * (t.ravel()[g.native_left[g.open]] + t.ravel()[g.native_right[g.open]])
    terms = 1025.0 * 3990.0 * 29 * 86400 * 0.5 * np.maximum(-g.outward, 0) * face
    return dict(
        predicted_J=float(terms.sum()),
        actual_J=actual,
        relative=float(abs(terms.sum() - actual) / abs(terms).sum()),
    )


def evaluate(tag, grids):
    path = D / tag
    short = tag.startswith("s")
    policy = verify(path, 10 if short else 50)
    if tag[1:] != policy:
        raise ValueError("Wrong trial name")
    v = summarise(path, grids, 2 if short else 12, directory=D)
    v["balance"] = balance(path, grids)
    if policy == "ref":
        count = 0
        for file in read(path / "result.json")["states"]:
            folder = (path / file).parent
            rel = folder.relative_to(path / "output")
            if rel.parts[0] == "fine":
                rel = Path("numerical_verification/L0", *rel.parts[1:])
            for f in folder.glob("*.nc"):
                count += exact_nc(REF / rel / f.name, f)
        v["decoded"] = count
    save(D / (tag + ".summary.json"), v)
    print(
        tag,
        v["performance"]["wall"],
        v["pooled"]["both/B0"]["volume"]["nrmse"],
        v["performance"]["breaches"],
        flush=True,
    )


def compact(v):
    p = v["performance"]
    return dict(
        cost={
            k: p[k]
            for k in (
                "wall",
                "setup",
                "cpu",
                "rss",
                "linear",
                "matrix_setup",
                "parts",
                "extra",
                "breaches",
                "rejected",
                "physical",
                "algebraic",
                "relative",
                "peak_monthly",
                "peak_local_K",
                "net_J",
            )
        },
        balance=v["balance"],
        pool={
            k: y
            for k, y in v["pooled"].items()
            if k.startswith("both/") or k.endswith("/B0")
        },
        tails={k: y for k, y in v["distribution"].items() if k.endswith("/B0")},
        worst=v["worst_region"],
        regional=v["regional"],
        terminal={k: y[-1] for k, y in v["series"].items()},
        decoded=v.get("decoded"),
    )


def aggregate():
    years = {k: read(D / ("y" + k + ".summary.json")) for k in YEAR}
    short = {k: read(D / ("s" + k + ".summary.json")) for k in SHORT}
    checks = {}
    for k in YEAR:
        y, s, r = [D / (t + k) for t in "ysr"]
        if verify(r, 4) != k:
            raise ValueError("Wrong restart policy")
        march = [
            sum(
                read(f)["integration_seconds"]
                for f in p.glob("output/*/*/2008-03/performance.json")
            )
            for p in (y, s, r)
        ]
        checks[k] = dict(short=replay(y, s), restart=replay(y, r), march=stats(march))
    annual = trade(years, "annual")
    rows = annual["rows"]
    annual["views"]["memory_error"] = frontier(
        rows, "annual", "full", minimize=("memory", "volume")
    )
    repeats = {}
    for name in YEAR:
        first = years[name]["performance"]
        repeat = D / ("z" + name)
        if (repeat / "result.json").exists():
            if verify(repeat, 50) != name:
                raise ValueError("Wrong repeat")
            checks[name]["repeat"] = replay(D / ("y" + name), repeat)
            second = performance(repeat)
            checks[name]["paired"] = {
                k: stats([first[k], second[k]])
                for k in ("wall", "linear", "rss", "setup", "matrix_setup")
            }
            checks[name]["parts"] = {
                k: stats([v, second["parts"][k]]) for k, v in first["parts"].items()
            }
            repeats[name] = dict(
                rows[name],
                workload="repeat",
                runtime=checks[name]["paired"]["wall"][1],
                memory=checks[name]["paired"]["rss"][1],
            )
            repeats[name]["runtime_speed"] = (
                checks["ref"]["paired"]["wall"][1] / repeats[name]["runtime"]
            )
            repeats[name]["linear"] = checks[name]["paired"]["linear"][1]
            repeats[name]["linear_speed"] = (
                checks["ref"]["paired"]["linear"][1] / repeats[name]["linear"]
            )
    paired = dict(
        rows=repeats,
        views={
            key: frontier(repeats, "repeat", "full", minimize=("runtime", key))
            for key in (
                "volume",
                "memory",
                "physical",
                "contrast",
                "regional",
                "maximum",
            )
        },
    )
    save(
        D / "results.json",
        dict(
            base="45d4f9cc3540a9985523c388519ab7a39e098b84",
            reference=PIN,
            build=read(D / "build.json"),
            annual=annual,
            paired=paired,
            short=trade(short, "short"),
            failure=boundary(),
            checks=checks,
            years={k: compact(v) for k, v in years.items()},
            screen=read(D / "screen.json"),
            updates=read(D / "updates.json"),
            evidence={
                f.name: digest(f)
                for f in [
                    *D.glob("*.summary.json"),
                    *D.glob("*.details.json"),
                    *D.glob("*.host"),
                ]
            },
        ),
    )


if __name__ == "__main__":
    admitted(REF.parent, PIN)
    manifest = read(D / "sref/trial.json")["inputs"]
    grids = {h: domain(ROOT, manifest, h) for h in ("north", "south")}
    for tag in sys.argv[1:]:
        if tag == "aggregate":
            aggregate()
        else:
            evaluate(tag, grids)
