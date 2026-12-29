"""Cross-build check for full CG histories; no relaxation of the history reader."""

import argparse
import json
from pathlib import Path

from e04g2_compare import PIN, REFERENCE, canonical, exact_nc, physical, same

from ssta_model.analysis.fidelity import pool
from ssta_model.analysis.fidelity_history import admitted, compare, compatible, domain
from ssta_model.monthly_audit import REQUIRED, read
from ssta_model.verify_history import inspect


def bound(record, manifest):
    if isinstance(record, dict):
        if set(record) == {"build", "source", "wrapper"}:
            identity = manifest["execution"]["native"]["implementation"].copy()
            identity.pop("binary")
            same(identity, record, "native binding")
            return "bound native"
        if set(record) == {"advection.py", "masked_advection.py"}:
            same(
                record,
                {k: manifest["code"]["src/ssta_model/physics/" + k] for k in record},
                "operator binding",
            )
            return "bound transport"
        return {k: bound(v, manifest) for k, v in record.items()}
    if isinstance(record, list):
        return [bound(v, manifest) for v in record]
    return record


def check(root, pin, annual=False, restart=False, metrics=False):
    ref = admitted(REFERENCE, PIN)
    if inspect(root.resolve(), pin)[:2] != (3, 48 if annual else 8):
        raise ValueError("Incomplete history")
    cur = read(root / "output/inputs.json")
    x, y = [bound(physical(m, "full", annual), m) for m in (ref, cur)]
    compatible(x, y)
    same(x, y, "physical contract")
    counts = dict(cases=0, stages=0, solves=0, decoded=0)
    for folder in sorted((root / "output").rglob("execution.json")):
        b = folder.parent
        a = REFERENCE / "output" / b.relative_to(root / "output")
        counts["cases"] += 1
        counts["stages"] += len(read(b / "monitor.json"))
        counts["solves"] += len(read(b / "solves.json"))
        for name in (*REQUIRED, "independent_physical_audit.json"):
            if name.endswith(".nc"):
                counts["decoded"] += exact_nc(a / name, b / name)
            else:
                x, y = [
                    canonical(d / name, m, restart) for d, m in ((a, ref), (b, cur))
                ]
                if name == "execution.json":
                    x, y = bound(x, ref), bound(y, cur)
                same(x, y, b / name)
    if counts["cases"] != (50 if annual else 10):
        raise ValueError("Wrong case count")
    for h in ("north", "south"):
        for suffix in ("", "_physical"):
            name = f"half_quarter_L0_{h}_2008-02{suffix}.json"
            x, y = [read(d / "output" / name) for d in (REFERENCE, root)]
            same(x if suffix else x["rows"], y if suffix else y["rows"], name)
    result = dict(
        pin=pin, tree=cur["execution"]["source"]["qualification_tree"], counts=counts
    )
    if metrics and annual:
        both = {}
        for h in ("north", "south"):
            grid, masks = domain(Path.cwd(), cur, h)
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
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("root", type=Path)
    parser.add_argument("pin")
    parser.add_argument("--annual", action="store_true")
    parser.add_argument("--restart", action="store_true")
    print(
        json.dumps(
            check(**vars(parser.parse_args()), metrics=True), allow_nan=False, indent=2
        )
    )
