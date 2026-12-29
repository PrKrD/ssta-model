"""Read-only adapter for admitted E04f annual products."""

from collections import defaultdict
from copy import deepcopy
from math import fsum
from types import SimpleNamespace

import numpy as np
import xarray as xr

from ssta_model import b_case as b
from ssta_model import prospective as p
from ssta_model.monthly_audit import REQUIRED, read
from ssta_model.representative import calendar, masks_for, sites
from ssta_model.verify_history import inspect

from .fidelity import common_times, field, pool, samples


def admitted(root, pin):
    if inspect(root.resolve(), pin)[:2] != (3, 48):
        raise ValueError("Incomplete annual history")
    return read(root / "output/inputs.json")


def compatible(reference, candidate, *, backend_change=False):
    """Only exempt implementation fields for an explicitly declared backend pair."""

    def physical(record):
        m = deepcopy(record)
        if backend_change:
            ex = m["execution"]
            ex.pop("native")
            for x in ex["inputs"].values():
                x["operator"].pop("backend")
            for case in m["cases"].values():
                case.pop("backend")
                if case["advection"]:
                    case["advection"].pop("backend")
            for case in ex["request"]["cases"]:
                case.pop("backend")
        return p.encode(m)

    if physical(reference) != physical(candidate):
        raise ValueError("Undeclared manifest difference")


def domain(repo, manifest, h):
    item, forcing = p.extract(repo, h, b.MONTHS, None)
    expected = manifest["execution"]["inputs"][h]
    actual = p.input_record(item, forcing, h, False)
    actual["operator"]["backend"] = expected["operator"]["backend"]
    if p.encode(actual) != p.encode(expected):
        raise ValueError("Changed inputs or geometry")
    d = item["data"]
    masks = masks_for(
        SimpleNamespace(item=item, h=h, root=repo, data=d, locations=sites(d, h))
    )
    wet = d["active"]
    masks["shallow"] = wet & (d["H"] < 50)
    masks["deep"] = wet & (d["H"] >= 150)
    masks["polar_row"] = wet & (abs(d["latitude"][:, None]) == max(abs(d["latitude"])))
    coast = wet & (~np.roll(wet, 1, 1) | ~np.roll(wet, -1, 1))
    coast[1:] |= wet[1:] & ~wet[:-1]
    coast[:-1] |= wet[:-1] & ~wet[1:]
    masks["wet_edge"] = coast
    return d, {k: v for k, v in masks.items() if v.any() and not np.array_equal(v, wet)}


def diagnostics(folder, dt, seconds, grid):
    budget = read(folder / "budget.json")
    audit = read(folder / "independent_physical_audit.json")
    solves = read(folder / "solves.json")
    if (
        not audit["passed"]
        or audit["duration_seconds"] != seconds
        or budget["coupling_dt_seconds"] != dt
        or budget["coupling_pieces"] != len(solves)
        or len(solves) * dt != seconds
        or any(s["cg_status"] or s["rejected"] for s in solves)
    ):
        raise ValueError("Failed audit or solver schedule")
    terms = {k: v for k, v in budget.items() if k.endswith("_J")}
    gross = fsum(
        abs(v)
        for k, v in terms.items()
        if k not in ("heat_budget_residual_J", "heat_content_change_J")
    )
    terms.update(
        {
            k: v
            for k, v in read(folder / "physical_exchange.json").items()
            if k.endswith("_J")
        }
    )
    m = grid["active"]
    with xr.open_dataset(folder / "tendencies.nc") as ds:
        terms["numerical_J"] = fsum(
            1025
            * 3990
            * grid["area"][m]
            * grid["H"][m]
            * ds.numerical_residual.values[m]
            * (seconds / 86400)
        )
    return (
        terms,
        gross,
        dict(
            audit["physical_guard_summary"],
            closure_K=audit["cellwise_closure_K"],
            algebraic=max(x["true_algebraic_relative_residual"] for x in solves),
            iterations=max(x["iterations"] for x in solves),
        ),
    )


def ledger(pairs):
    """Sum monthly differences, not differences of rounded annual totals."""
    gross = fsum(a[1] for a, b in pairs)
    keys = pairs[0][0][0].keys()
    if any(x[0].keys() != keys for pair in pairs for x in pair):
        raise ValueError("Unmatched energy records")
    delta = {k: fsum(b[0][k] - a[0][k] for a, b in pairs) for k in keys}
    guards = [
        {k: max(pair[i][2][k] for pair in pairs) for k in pairs[0][i][2]}
        for i in range(2)
    ]
    return dict(
        reference_J={k: fsum(a[0][k] for a, b in pairs) for k in keys},
        delta=delta,
        gross_J=gross,
        delta_over_gross={k: v / gross if gross else None for k, v in delta.items()},
        guard_maxima=guards,
    )


def compare(reference, candidate, grid, masks, h, *, fine=False):
    """Compare verified output directories: monthly pair or embedded refinement."""
    groups = defaultdict(list)
    budgets = defaultdict(list)
    regions = defaultdict(list)

    def record(name, r, c, t, dt):
        row = field(r, c, grid, t)
        groups[name].append((dt, row))
        if name == "B0" or (fine and name == "February"):
            for k, m in masks.items():
                regions[k].append((dt, field(r, c, grid, t, region=m, detail=False)))
        return row

    for month in calendar(True)[1 : 2 if fine else None]:
        start = np.datetime64(month)
        seconds = int(
            ((start + 1).astype("datetime64[D]") - start.astype("datetime64[D]"))
            / np.timedelta64(1, "s")
        )
        end = str((start + 1).astype("datetime64[D]"))
        controls = []
        for root in (reference, candidate):
            folder = root / "L_control" / h / month
            with xr.open_dataset(folder / "states.nc") as ds:
                controls.append(
                    samples(ds, grid, month, [seconds]).values[0].astype(float)
                )
        if not fine:
            record("control", *controls, end, seconds)
            budgets["control"].append(
                [
                    diagnostics(root / "L_control" / h / month, 43200, seconds, grid)
                    for root in (reference, candidate)
                ]
            )
        left = reference / "L0" / h / month
        right = (
            (candidate / "numerical_verification" if fine else candidate)
            / "L0"
            / h
            / month
        )
        stride = 2 if fine else 1
        budgets["B0"].append(
            [
                diagnostics(left, 43200, seconds, grid),
                diagnostics(right, 43200 // stride, seconds, grid),
            ]
        )
        feb = month == "2008-02"

        def schedule(step):
            return np.arange(0, seconds + 1, step) if feb else [seconds]

        with (
            xr.open_dataset(left / "states.nc") as a,
            xr.open_dataset(right / "states.nc") as bds,
        ):
            x = samples(a, grid, month, schedule(43200))
            y = samples(bds, grid, month, schedule(43200 // stride))
            if feb:
                initial = x[0].values
                if (
                    not np.array_equal(initial, y[0].values, equal_nan=True)
                    or not (initial[grid["active"]] == 0).all()
                ):
                    raise ValueError("Changed initial anomaly")
                proofs = read(reference / f"half_quarter_L0_{h}_2008-02.json")["rows"]
                maxima = {
                    v["time_seconds"]: v["maximum_K"]
                    for v in proofs
                    if v["scope"] == "full_active"
                }
                for elapsed, r, c in common_times(x, y, schedule(43200)[1:]):
                    row = record(
                        "February",
                        r,
                        c,
                        start.astype("datetime64[s]") + np.timedelta64(elapsed, "s"),
                        43200,
                    )
                    if fine and row["max_K"] != maxima[elapsed]:
                        raise ValueError("Refinement mismatch")
            else:
                r, c = x[0].values.astype(float), y[0].values.astype(float)
            if not fine:
                record("B0", r, c, end, seconds)
            record("contrast", r - controls[0], c - controls[1], end, seconds)
    return (
        groups,
        {k: pool(v) for k, v in regions.items()},
        {k: ledger(v) for k, v in budgets.items()},
    )


def exact_restart(reference, candidate):
    """Check all decoded records, retaining signed zero and excluding runtime telemetry."""

    def deterministic(path):
        value = read(path)
        if path.name == "performance.json":
            value = {k: v for k, v in value.items() if not k.endswith("_seconds")}
        if path.name in ("solves.json", "advection.json"):
            for row in value:
                for k in (
                    "wall_seconds",
                    "diagnostics_seconds",
                    "matrix_setup_seconds",
                    "matrix_reused",
                ):
                    row.pop(k, None)
        return p.encode(value)

    count = 0
    folders = [
        root / h / m
        for root in (reference / "L_control", reference / "L0")
        for h in p.HEMISPHERES
        for m in calendar(True)[1:]
    ]
    folders.extend(
        reference / "numerical_verification" / "L0" / h / "2008-02"
        for h in p.HEMISPHERES
    )
    for folder in folders:
        for name in (*REQUIRED, "independent_physical_audit.json"):
            a = folder / name
            b = candidate / a.relative_to(reference)
            if name.endswith(".nc"):
                with xr.open_dataset(a) as x, xr.open_dataset(b) as y:
                    xr.testing.assert_identical(x, y)
                    for key in x.variables:
                        v, w = x[key].values, y[key].values
                        if v.dtype != w.dtype or (
                            v.dtype.kind == "f"
                            and (
                                np.isinf(v).any()
                                or v[~np.isnan(v)].tobytes()
                                != w[~np.isnan(w)].tobytes()
                            )
                        ):
                            raise ValueError(f"Restart mismatch: {a} {key}")
                        count += v.size
            elif deterministic(a) != deterministic(b):
                raise ValueError(f"Restart mismatch: {a}")
    for h in p.HEMISPHERES:
        for suffix in ("", "_physical"):
            name = f"half_quarter_L0_{h}_2008-02{suffix}.json"
            a, b = read(reference / name), read(candidate / name)
            if p.encode(a if suffix else a["rows"]) != p.encode(
                b if suffix else b["rows"]
            ):
                raise ValueError("Changed refinement proof")
    return count
