"""Recheck A05b errors; add the two physical safeguards inside selection."""

import sys
import time

import numpy as np
from a05c import GRID, HEMI, B, D, checksum, load, read, table
from analyse_a05 import partitions
from tune_a05b import inputs

from ssta_model.analysis import constrained_pressure as cp
from ssta_model.analysis import pressure_ridge as r
from ssta_model.analysis.pressure_span import check


def evaluate(j, i, h, w, labels, verify):
    tr, te = r.split(j, i)
    y, depth, op, ids = load(h)
    idx, common = inputs(h)
    np.testing.assert_array_equal(idx, ids)
    x, eig, b, t = r.model(np.load(B / f"{h}.npy"), common, tr, te)
    scales = np.array([r.factors(eig, *key) for key in GRID])
    for f in r.FAMILIES:
        np.testing.assert_array_equal(r.factors(eig, f, 0), scales[0])
    lab = np.unique(labels[0][2][ids], return_inverse=True)[1]
    err, den = r.objectives(x[te], b, t, w[ids], lab, scales[:, 0])
    loc = cp.local(x[te], b, t, w[ids], scales)
    start = time.monotonic()
    fields = cp.filter_grid(y, depth, op, x, tr, te, scales)
    print(j, i, h, "thermal seconds", time.monotonic() - start, flush=True)
    if verify:
        print(
            "direct max error",
            cp.verify_filter(fields, y, depth, op, x, tr, te, scales),
            flush=True,
        )
    thermal = cp.sums(fields, w[ids])
    return np.column_stack([err, np.full(len(GRID), den), loc, thermal]), scales[
        :, 0
    ].sum(1)


def run(bench):
    _, parts = partitions()
    _, w, labels, _ = parts["Global"]
    w = w / w.sum()
    if bench:
        evaluate(0, 1, "north", w, labels, True)
        return
    old = {
        (int(z["outer"]), int(z["inner"]), z["family"], float(z["strength"])): z
        for z in read("inner", B)
    }
    for j in range(5):
        rows = []
        for i in range(5):
            if i == j:
                continue
            tr, te = r.split(j, i)
            (a, n), (b, s) = [
                evaluate(j, i, h, w, labels, i == (j + 1) % 5) for h in HEMI
            ]
            for k, (f, v) in enumerate(GRID):
                data = a[k] + b[k]
                for family in r.FAMILIES if v == 0 else [f]:
                    prev = old[j, i, family, v]
                    check(
                        data[:2],
                        [float(prev["sse"]), float(prev["target"])],
                        atol=1e-14,
                        rtol=1e-10,
                    )
                rows.append(
                    dict(
                        outer=j,
                        inner=i,
                        n=len(te),
                        family=f,
                        strength=v,
                        north=n[k],
                        south=s[k],
                        **dict(
                            zip(
                                [
                                    "ce",
                                    "ct",
                                    "le",
                                    "lt",
                                    "lp",
                                    "lu",
                                    "lv",
                                    "te",
                                    "tt",
                                    "tp",
                                    "tu",
                                    "tv",
                                ],
                                data,
                                strict=True,
                            )
                        ),
                    )
                )
        table(D / f"inner{j}.csv", rows)
        print("verified", j, flush=True)


if __name__ == "__main__":
    assert (
        checksum(D / "declaration.json")
        == "f15b319a1cd55833236132bde28164a7d51114857e4c1f1d5d87e81f33c5a32c"
    )
    run(sys.argv[1] == "bench")
