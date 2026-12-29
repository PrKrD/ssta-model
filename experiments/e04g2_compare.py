"""Read-only E04g-2 reporting-policy comparison against pinned native E04f."""

import json
from collections import Counter
from copy import deepcopy
from pathlib import Path

import numpy as np
import xarray as xr

from ssta_model.analysis.fidelity import pool
from ssta_model.analysis.fidelity_history import admitted, compare, compatible, domain
from ssta_model.monthly_audit import REQUIRED, read, reporting_rows
from ssta_model.verify_history import inspect

REFERENCE = Path("runs/e04f/native-annual")
PIN = "d0355b747565f8ac92442c5202493caf79af95b76938fc1bf9962aeab9d795f8"
DETAIL = (
    "gradient_rms_K_100km",
    "neighbour_contrast_rms_K",
    "neighbour_contrast_maximum_K",
    "high_mode_projection_K",
)
TAIL = ("physical_p95_W_m2", "physical_p99_W_m2")


def normalize(record, binary):
    """Build SHA, wrapper, sources and flags still have to match across rebuilds."""
    if isinstance(record, dict):
        if "binary" in record:
            if record.pop("binary") != binary:
                raise ValueError("Inconsistent build")
        for value in record.values():
            normalize(value, binary)
    elif isinstance(record, list):
        for value in record:
            normalize(value, binary)


def physical(manifest, reporting, annual):
    m = deepcopy(manifest)
    if m["qualification"].pop("reporting", "full") != reporting:
        raise ValueError("Wrong service")
    ex = m["execution"]
    source = ex.pop("source")
    if m.pop("code") != {
        k: v
        for k, v in source["files"].items()
        if k.startswith("src/ssta_model/") and k.endswith(".py")
    }:
        raise ValueError("Source inventory mismatch")
    normalize(m, ex["native"]["implementation"]["binary"])
    if not annual:
        if m["experiment"] == "E04f":
            m["experiment"] = "E03d"
            m["qualification"]["bounds"][1] = "2008-04-01"
            m["qualification"]["order"] = m["qualification"]["order"][:8]
    return m


def exact_nc(left, right):
    with xr.open_dataset(left) as x, xr.open_dataset(right) as y:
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


def canonical(path, manifest, restart):
    v = read(path)
    if path.name == "execution.json":
        if v.pop("code_sha256") != manifest["code"]:
            raise ValueError("Unbound execution")
        normalize(v, manifest["execution"]["native"]["implementation"]["binary"])
    if path.name == "performance.json":
        v = {k: x for k, x in v.items() if not k.endswith("_seconds")}
    if path.name in ("solves.json", "advection.json"):
        for x in v:
            for k in ("wall_seconds", "diagnostics_seconds", "matrix_setup_seconds"):
                x.pop(k, None)
            if restart:
                x.pop("matrix_reused", None)
    return v


def same(x, y, key):
    if json.dumps(x, sort_keys=True, allow_nan=False) != json.dumps(
        y, sort_keys=True, allow_nan=False
    ):
        raise ValueError(f"Changed deterministic values: {key}")


def check(root, pin, reporting, *, annual=False, restart=False, metrics=False):
    ref = admitted(REFERENCE, PIN)
    if inspect(root.resolve(), pin)[:2] != (3, 48 if annual else 8):
        raise ValueError("Incomplete history")
    current = read(root / "output/inputs.json")
    compatible(physical(ref, "full", annual), physical(current, reporting, annual))
    counts = Counter()
    for folder in sorted((root / "output").rglob("execution.json")):
        b = folder.parent
        a = REFERENCE / "output" / b.relative_to(root / "output")
        counts["cases"] += 1
        monitor, solves = read(b / "monitor.json"), read(b / "solves.json")
        case = read(b / "execution.json")
        detail = reporting_rows(
            monitor, solves, reporting, case["days"], case["control"]
        )
        counts.update(
            stages=len(monitor),
            details=len(detail),
            solves=len(solves),
            tails=sum(x[TAIL[0]] is not None for x in solves),
        )
        for name in (*REQUIRED, "independent_physical_audit.json"):
            if name.endswith(".nc"):
                counts["decoded"] += exact_nc(a / name, b / name)
                continue
            x, y = (
                canonical(a / name, ref, restart),
                canonical(b / name, current, restart),
            )
            if reporting == "daily" and name in ("solves.json", "monitor.json"):
                for original, r in zip(x, y, strict=True):
                    for key in TAIL if name == "solves.json" else DETAIL:
                        if r[key] is None:
                            original[key] = None
            same(x, y, b / name)
    if counts["cases"] != (50 if annual else 10):
        raise ValueError("Wrong product count")
    for h in ("north", "south"):
        for suffix in ("", "_physical"):
            name = f"half_quarter_L0_{h}_2008-02{suffix}.json"
            x, y = (read(parent / "output" / name) for parent in (REFERENCE, root))
            same(x if suffix else x["rows"], y if suffix else y["rows"], name)
    result = dict(
        pin=pin,
        source=current["execution"]["source"]["revision"],
        tree=current["execution"]["source"]["qualification_tree"],
        reporting=reporting,
        counts=counts,
    )
    if metrics and annual:
        both = {}
        for h in ("north", "south"):
            grid, masks = domain(Path.cwd(), ref, h)
            groups, regions, budgets = compare(
                REFERENCE / "output", root / "output", grid, masks, h
            )
            result[h] = dict(
                regions={k: v["max_K"] for k, v in regions.items()},
                guards={k: v["guard_maxima"][1] for k, v in budgets.items()},
            )
            for k, v in groups.items():
                both.setdefault(k, []).extend(v)
        result["both"] = {k: pool(v) for k, v in both.items()}
    return result


if __name__ == "__main__":
    import argparse

    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("root", type=Path)
    parser.add_argument("pin")
    parser.add_argument("reporting", choices=["full", "daily"])
    parser.add_argument("--annual", action="store_true")
    parser.add_argument("--restart", action="store_true")
    args = parser.parse_args()
    print(json.dumps(check(**vars(args), metrics=True), indent=2, allow_nan=False))
