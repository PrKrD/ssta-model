"""Lossless raw measurements stay local. Print compact reference statistics."""

import json
import sys
from pathlib import Path

from .common import PLAN, stats


def read(p):
    return json.loads(p.read_bytes())


def dist(values):
    d = stats(list(values))
    return [float(f"{d[k]:.6g}") for k in ("median", "mad", "low", "high")]


def times(rows):
    return {k: dist(r["wall"] * 1000 for r in v) for k, v in rows.items()}


def exclusive(row):
    groups = dict(
        numerics="cg lu thermal rhs step",
        diagnostics="monitor solver_record cell_thermal cell_step cell_rhs probe_rhs",
        traces="trace",
        source="source_scan",
        output="netcdf json publish_json",
        read="open_dataset reload",
        verification="prefix audit journal_hash flush commit",
        setup="load packing geometry inputs resolve setup admit",
        remainder="other split month boundary_driver",
    )
    raw = row["exclusive"]
    parts = {
        name: sum(raw.get(k, 0) for k in keys.split()) for name, keys in groups.items()
    }
    assert abs(sum(parts.values()) - row["profile"]["wall"]) < 1e-4
    return parts


def payload(m, k=1, w=0):
    assert 0 <= w <= m
    v = 141 * 720 * 2 * 8 * k
    return dict(
        full=(m + 1) * v,
        pair=2 * (m + 1) * v,
        full_rich=(11 * m + 1) * v,
        pair_rich=(21 * m + 2) * v,
        windows=(2 * (m + 1) + 19 * w) * v,
        mapped=(m + 1) * 22052 * 8 * k,
        online=(4 + w) * v,
    )


def portable(root, key):
    paths = [root / (key + str(i)) for i in range(3)]
    rows = [read(p / "record.json") for p in paths]
    totals = [read(p.with_suffix(".json")) for p in paths]
    assert all(t["exit"] == 0 for t in totals)
    parts = [exclusive(r) for r in rows]

    def collect(f):
        return dist(map(f, rows))

    def size(r, k):
        return sum(e[k] for e in r["storage"].values())

    def phase(r, p):
        return sum(
            x["integration_seconds"]
            for name, x in r["months"].items()
            if name.startswith(p)
        )

    assert all(r["calls"] == rows[0]["calls"] and r["backend"] == key for r in rows)
    return dict(
        wall_s={
            k: collect(lambda r: r[k]["wall"])
            for k in rows[0]
            if isinstance(rows[0][k], dict) and "wall" in rows[0][k]
        },
        start_s=collect(lambda r: r["startup"]),
        worker_s={k: dist(t[k] for t in totals) for k in ("user", "system", "wall")},
        control_s=collect(lambda r: phase(r, "L_control")),
        full_s=collect(lambda r: phase(r, "L0")),
        paired_month_s=collect(lambda r: r["plain"]["wall"] / 2),
        overhead_pct=collect(
            lambda r: 100 * (r["profile"]["wall"] / r["plain"]["wall"] - 1)
        ),
        plain={k: collect(lambda r: r["plain"][k]) for k in ("user", "system", "peak")},
        peak=max(r["march"]["peak"] for r in rows),
        pct={
            k: round(
                100 * sum(p[k] for p in parts) / sum(sum(p.values()) for p in parts), 3
            )
            for k in parts[0]
        },
        categories_s={
            k: collect(lambda r: r["exclusive"][k]) for k in rows[0]["exclusive"]
        },
        builds=[r["build"]["implementation"] for r in rows if "build" in r],
        exclusive_s={k: dist(p[k] for p in parts) for k in parts[0]},
        calls=rows[0]["calls"],
        iterations=sum(m["iterations"] for m in rows[0]["months"].values()),
        storage={
            k: collect(lambda r: size(r, k)) for k in ("files", "logical", "allocated")
        },
    )


def grid(p):
    d = read(p / "setup.json")
    assert read(p.with_suffix(".json"))["exit"] == 0
    peak = d["inputs"]["peak"]
    cases = {}
    for path in sorted(p.glob("*-transport.json")):
        label = path.name.split("-transport")[0]
        a = read(path)
        b = read(p / (label + "-thermal.json"))
        assert a["identity"] == b["identity"]
        data = {**a["samples"], **b["samples"], **b["forcing"]}
        peak = max(peak, max(t["peak"] for rows in data.values() for t in rows))
        assert all(len(v) == PLAN["replicates"] for v in data.values())
        cases[label] = dict(
            identity=a["identity"],
            traces=a["face_hash"],
            endpoints=a["states"],
            thermal=b["state"],
            ms=times(data),
            iterations=b["iterations"],
            dt=a["dt"],
            substeps=a["ledger"]["substeps"],
            residual=b["residual"],
            step_difference=a["max_difference"],
            rhs_difference=a["rhs_difference"],
            relative=a["ledger"]["relative_budget_residual"],
            peak_alloc={
                k: v["peak"] for k, v in (a["allocation"] | b["allocation"]).items()
            },
        )
    return dict(
        **{
            k: d[k]
            for k in (
                "active",
                "core",
                "faces",
                "opens",
                "dof",
                "nnz",
                "sparse_bytes",
                "inputs",
            )
        },
        peak=peak,
        native=d["build"]["implementation"],
        authenticated=d["files"],
        fields=d["fields"],
        setup_ms=times(d["setup"]),
        cases=cases,
    )


def summary(root):
    h = root / "helpers/helpers"
    source = read(h / "source.json")
    writers, z, sizes = read(h / "writers.json")
    output = []
    for k in range(3):
        group = [r for r in writers if r["schedule"] == k]
        output.append(
            dict(
                ms=dist(r["timing"]["wall"] * 1000 for r in group),
                files=len(group[0]["files"]),
                shape=group[0]["shape"],
                bytes=[sum(v[i] for v in group[0]["files"].values()) for i in (0, 1)],
            )
        )
    grids = {
        p.name: grid(p)
        for level in ("b", "c")
        for p in sorted((root / level).iterdir())
        if p.is_dir()
    }
    assert len(grids) == 10 and sum(len(g["cases"]) for g in grids.values()) == 14
    return dict(
        base=PLAN["base"],
        units="Distributions: median, MAD, min, max; times ms unless _s or raw inputs (s); peak and payload bytes. n=3 portable/writers, n=5 kernels/helpers. Dispatch per 1000.",
        portable={k: portable(root / "a", k) for k in ("numpy", "c")},
        grids=grids,
        package={
            k: source[k] for k in ("files", "bytes", "mutation", "first", "start")
        },
        source_ms=times(source["times"]),
        dispatch_ms=times(dict(batch=read(root / "dispatch.json")["times"])),
        writers=output,
        compression_ms=times(z),
        sizes=sizes,
        polar=read(h / "polar.json"),
        wave=[
            {
                k: r[k]
                for k in ("dx", "h", "dt", "retention", "amplitude", "phase", "dE")
            }
            | dict(limited=r["x"]["limited"])
            for r in read(h / "wave.json")
        ],
        payload={
            f"{k}x{m}": payload(m, k, m // 12)
            for m, k in ((60, 1), (480, 1), (1200, 1), (3000, 1), (3000, 4))
        },
    )


if __name__ == "__main__":
    print(json.dumps(summary(Path(sys.argv[1])), allow_nan=False, indent=1))
