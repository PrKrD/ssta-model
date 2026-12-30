"""Evaluate opt-in arithmetic trials against the uninterrupted native E04f fields."""

import sys
from pathlib import Path

import numpy as np
import xarray as xr
from e04g2_compare import PIN
from e04g3_bench import REF, ROOT, digest, read, save
from e04g3_compare import performance, replay, stats, summarise, trade
from e04g4b_compare import balance, compact
from e04g4c import D, Experiment

from ssta_model.analysis.fidelity_history import admitted, domain
from ssta_model.analysis.pareto import frontier

YEAR = ("ref", "stream", "cached", "quick", "fast")
SHORT = (*YEAR, "strict", "fused")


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


def exact_nc(left, right):
    with xr.open_dataset(left) as x, xr.open_dataset(right) as y:
        if right.name == "states.nc":
            assert x.attrs["accepted"] == 1 and y.attrs["accepted"] == 0
            assert y.attrs.pop("experimental") == 1
            assert y.attrs.pop("acceptance") == "not a production history"
            y.attrs["accepted"] = 1
        xr.testing.assert_identical(x, y)
        total = 0
        for key in x.variables:
            a, b = x[key].values, y[key].values
            if a.dtype != b.dtype or (
                a.dtype.kind == "f"
                and (
                    np.isinf(a).any()
                    or a[~np.isnan(a)].tobytes() != b[~np.isnan(b)].tobytes()
                )
            ):
                raise ValueError(f"Changed bits: {right} {key}")
            total += a.size
        return total


def evaluate(tag, grids):
    path = D / tag
    short = tag.startswith("s")
    policy = verify(path, 10 if short else 50)
    if tag[1:] != policy:
        raise ValueError("Wrong trial name")
    v = summarise(path, grids, 2 if short else 12, directory=D)
    v["balance"] = balance(path, grids)
    if policy in {"ref", "stream", "strict"}:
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


def aggregate():
    years = {k: read(D / ("y" + k + ".summary.json")) for k in YEAR}
    short = {k: read(D / ("s" + k + ".summary.json")) for k in SHORT}
    stops = {}
    log = (D / "short.log").read_text()
    for name in ("nr1", "nr2"):
        reason = "Cellwise SSP-RK2 quadrature differs beyond floating-point roundoff"
        if (
            f"RuntimeError: {reason}\nfailed s{name}" not in log
            or (D / ("s" + name) / "result.json").exists()
        ):
            raise ValueError("Unexpected reciprocal outcome")
        stops[name] = reason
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
    faces = read(D / "faces.json")
    for k, row in rows.items():
        p = years[k]["performance"]
        row.update(
            face_excess=max(
                r["excess_K"]
                for g in faces.values()
                for r in g["months"]["strict" if k == "ref" else k]
            ),
            local=p["peak_local_K"],
            violations=sum(p["breaches"].values()) + p["rejected"],
        )
    for metric in ("local", "violations", "face_excess"):
        annual["views"][metric] = frontier(
            rows, "annual", "full", minimize=("runtime", metric)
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
                "local",
                "violations",
                "face_excess",
            )
        },
    )
    save(
        D / "results.json",
        dict(
            base="bffffd8b38335e58aa98bf274e11ceaa12233dd2",
            reference=PIN,
            build=read(D / "matrix/build.json"),
            annual=annual,
            paired=paired,
            short=trade(short, "short"),
            checks=checks,
            years={k: dict(compact(v), series=v["series"]) for k, v in years.items()},
            screen=read(D / "matrix.json"),
            faces=read(D / "faces.json"),
            stopped=stops,
            evidence={
                f.name: digest(f)
                for f in [
                    D / "short.log",
                    D / "annual.log",
                    D / "matrix.json",
                    D / "faces.json",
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
