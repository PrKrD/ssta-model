"""A05c identity, reproduction and exact physical-cell subset."""

import shutil
import subprocess
import tomllib
from pathlib import Path

import a03
import numpy as np
from a05b import BASE, checksum, e, p
from a05b import PLAN as PREV
from a05b import D as B
from analyse_a05 import HEMI, table, target
from assess_a05 import read
from assess_a05b import decide
from scipy import sparse

from ssta_model.analysis import pressure_ridge as r
from ssta_model.analysis.pressure_span import check

D = Path("runs/a05c")
CFG = Path("configs/a05c.toml")
PLAN = tomllib.loads(CFG.read_text())
GRID = [("M1", 0)] + [(m, v) for m in r.FAMILIES for v in PLAN["grid"][1:]]


def freeze():
    f = B / "completion.json"
    assert checksum(f) == PLAN["receipt"] and PLAN["grid"] == PREV["grid"]
    seal = p.read(f)
    assert (
        seal["published"]
        == seal["verified_remote_main"]
        == PLAN["base"]
        == subprocess.check_output(["git", "rev-parse", "HEAD"], text=True).strip()
    )
    assert (
        checksum(B / "declaration.json")
        == seal["products"][str(B / "declaration.json")][0]
    )
    inputs = p.read(B / "declaration.json")["inputs"]
    for k, (a, b) in seal["authorized_live_changes"].items():
        assert inputs[k] == a
        inputs[k] = b
    for k, v in [
        *seal["source"].items(),
        *((k, v[0]) for k, v in seal["products"].items()),
        (str(f), checksum(f)),
        (str(CFG), checksum(CFG)),
    ]:
        assert inputs.setdefault(k, v) == v
    a03.verify(inputs)
    D.mkdir()
    p.save(
        D / "declaration.json",
        dict(
            inputs=inputs,
            plan=PLAN,
            free=shutil.disk_usage(".").free,
            status="clean main == remote before additions",
        ),
    )
    print(len(inputs), checksum(D / "declaration.json"), flush=True)


def reproduce():
    ledger = read("inner", B)
    for z in read("chosen", B):
        errors = {}
        for family in r.FAMILIES:
            if z["method"] not in (family, "Nested"):
                continue
            for strength in PLAN["grid"]:
                rows = [
                    v
                    for v in ledger
                    if v["outer"] == z["outer"]
                    and v["family"] == family
                    and float(v["strength"]) == strength
                ]
                assert len(rows) == 4
                errors[family, strength] = sum(float(v["sse"]) for v in rows) / sum(
                    float(v["target"]) for v in rows
                )
        key = r.select(errors)
        assert key == (z["family"], float(z["strength"]))
        check(1 - errors[key], float(z["skill"]), atol=1e-12, rtol=0)
    scores = {
        (
            z["method"],
            z["region"],
            z["metric"],
            int(z["block"]) if z["block"].isdigit() else z["block"],
        ): z
        for z in read("scores", B)
    }
    assert (
        decide(scores)
        == p.read(B / "decision.json")
        == p.read(B / "completion.json")["decision"]
    )
    rows = []
    for n in [*r.CONTROLS, "Nested"]:
        for metric in ["sum", "sum_14", "thermal"]:
            blocks = [scores[n, "Global", metric, j] for j in range(5)]
            err = sum(float(v["mse"]) * int(v["n"]) for v in blocks)
            den = sum(
                float(v["mse"]) * int(v["n"]) / (1 - float(v["skill"])) for v in blocks
            )
            check(
                1 - err / den,
                float(scores[n, "Global", metric, "all"]["skill"]),
                rtol=0,
                atol=1e-12,
            )
            rows.append(dict(method=n, metric=metric, skill=1 - err / den))
    table(D / "reproduction.csv", rows)
    print("A05b decisions, tuning and controls reproduced", flush=True)


def physical(h):
    geom, _, _, _, _, op = e.common_geometry(target.ROOT)
    off = 0 if h == "north" else 101520
    ref = np.load(BASE / (h + "_pair") / (h + ".npz"))
    ids, rows, area, depth = (ref[k] for k in ("ids", "rows", "area", "depth"))
    pole = abs(geom["lat"][off + ids]) == 90
    y, _, _ = target.targets(h, ids, area)
    pc = np.load(BASE / "pressure" / (h + ".npz"))["pc"]
    target.historical(h, ids, y, pc, area, depth, pole, off)
    if pole.any():
        depth[pole] = np.average(depth[pole], weights=area[pole])
    op = op[rows][:, off + ids].tocsr()
    keep = np.unique(op.indices)
    op = op[:, keep].tocsr()
    for a, b in zip(y, ref["common"], strict=True):
        check((op @ a[:, keep].T).T, b, rtol=2e-12, atol=3e-14)
    with (D / (h + ".npy")).open("xb") as f:
        np.save(f, y[:, :, keep].copy(order="C"))
    with (D / (h + ".npz")).open("xb") as f:
        np.savez(
            f,
            rows=rows,
            depth=depth[keep],
            cells=ids[keep],
            data=op.data,
            indices=op.indices,
            indptr=op.indptr,
        )
    print(h, len(keep), flush=True)


def load(h):
    z = np.load(D / (h + ".npz"))
    op = sparse.csr_matrix(
        (z["data"], z["indices"], z["indptr"]), shape=(len(z["rows"]), len(z["depth"]))
    )
    return np.load(D / (h + ".npy"), mmap_mode="r"), z["depth"], op, z["rows"]


if __name__ == "__main__":
    freeze()
    reproduce()
    for h in HEMI:
        physical(h)
