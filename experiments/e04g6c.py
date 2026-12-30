"""One isolated Annual benchmark per process; compare retained endpoints off-clock."""

import hashlib
import json
import resource
import sys
from time import perf_counter

import numpy as np

from ssta_model.execution import ROOT, Annual
from ssta_model.file_identity import digest
from ssta_model.monthly_audit import endpoint, read

D = ROOT / "runs/e04g6c"


def fingerprint(x):
    return hashlib.sha256(x.tobytes()).hexdigest()


def run(tag, root):
    service, backend = {
        "R": ("verification", "R"),
        "V": ("verification", "auto"),
        "S": ("scientific", "auto"),
        "C": ("scientific", "C"),
        "I": ("interactive", "auto"),
    }[tag]
    start = perf_counter()
    a = Annual(root, service=service, backend=backend, qualification=True)
    setup = perf_counter() - start
    print(tag, a.backend, setup, flush=True)
    integration = output = audit = solves = steps = 0
    snapshots = []
    records = {}
    observations = {}

    def observe(phase, h, j, x):
        if phase == "B0":
            observations[h + "/" + str(j)] = fingerprint(x)

    for i in range(1, 13):
        month = str(np.datetime64("2008-01") + i)
        tick = perf_counter()
        rows = a.month(observe=observe if i == 1 and service == "scientific" else None)
        elapsed = perf_counter() - tick
        if service != "verification":
            integration += elapsed
        for key, row in rows.items():
            phase, h = key.split("/")
            label = "L0" if phase == "B0" else "L_control"
            name = f"{label}/{h}/{month}"
            tick = perf_counter()
            x = a.snapshot(phase, h)
            snapshots.append(perf_counter() - tick)
            record = dict(state=fingerprint(x))
            if service == "verification":
                integration += row["integration_seconds"]
                output += row["output_seconds"]
                audit += row["audit_seconds"]
                solves += row["coupling_intervals"]
                steps += row["advection_substeps"]
            elif service == "scientific":
                solves += row["solves"]
                steps += row["budget"]["advection_substeps"]
                record["budget"] = row["budget"]
                tick = perf_counter()
                np.save(root / (name.replace("/", "_") + ".npy"), x)
                (root / (name.replace("/", "_") + ".json")).write_text(
                    json.dumps(row, allow_nan=False)
                )
                output += perf_counter() - tick
            else:
                solves += row["solves"]
                steps += row["steps"]
            records[name] = record
        print(tag, i, perf_counter() - start, flush=True)
    a.check()
    wall = perf_counter() - start
    result = dict(
        backend=a.backend,
        service=service,
        setup_s=setup,
        integration_s=integration,
        output_s=output,
        audit_s=audit,
        wall_s=wall,
        peak_MiB=resource.getrusage(resource.RUSAGE_SELF).ru_maxrss / 2**20,
        global_factors=a.factors,
        solves=solves,
        rk2_steps=steps,
        years_hour=3600 / wall,
        days_second=366 / wall,
        median_snapshot_us=float(np.median(snapshots) * 1e6),
        manifest=digest(root / "identity.json"),
    )
    (root / "records.json").write_text(
        json.dumps(dict(records=records, observations=observations))
    )
    ref = read(ROOT / "runs/e04g6a/aS/result.json")["records"]
    for k, row in records.items():
        path = (
            ROOT
            / "runs/e04g5d"
            / ("aR" if tag == "R" else "aD50")
            / "output"
            / k
            / "states.nc"
        )
        if row["state"] != fingerprint(endpoint(path)):
            raise ValueError(f"5d mismatch {k}")
        if tag != "R" and any(v != ref[k][field] for field, v in row.items()):
            raise ValueError(f"6a mismatch {k}")
    if service == "scientific":
        expected = {
            h + "/" + j: v
            for h in ("north", "south")
            for j, v in ref[f"L0/{h}/2008-02"]["obs"].items()
        }
        if observations != expected:
            raise ValueError("Observation mismatch")
    result.update(
        exact_endpoints=len(records),
        exact_budgets=sum("budget" in v for v in records.values()),
        exact_observations=len(observations),
    )
    (root / "result.json").write_text(json.dumps(result, indent=2))
    print(result, flush=True)


if __name__ == "__main__":
    run(sys.argv[1], D / sys.argv[2])
