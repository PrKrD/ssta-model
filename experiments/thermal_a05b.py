"""Rebuild applied fields and reduce thermal scores without retaining trajectories."""

import numpy as np
from a05b import BASE, D, e
from analyse_a05 import HEMI, partitions, table, target
from assess_a05 import read

from ssta_model.analysis import pressure_ridge as r
from ssta_model.analysis.pressure_span import MONTH, check, scores


def choices(j):
    return {
        **{k: (k, 0) for k in r.CONTROLS},
        **{
            z["method"]: (z["family"], float(z["strength"]))
            for z in read("chosen", D)
            if int(z["outer"]) == j
        },
    }


def run(h, parts):
    geom, _, _, _, _, op = e.common_geometry(target.ROOT)
    off = 0 if h == "north" else 101520
    ref = np.load(BASE / (h + "_pair") / (h + ".npz"))
    ids = ref["ids"]
    rows = ref["rows"]
    area = ref["area"]
    depth = ref["depth"]
    pole = abs(geom["lat"][off + ids]) == 90
    y, _, _ = target.targets(h, ids, area)
    pc = np.load(BASE / "pressure" / (h + ".npz"))["pc"]
    target.historical(h, ids, y, pc, area, depth, pole, off)
    if pole.any():
        depth[pole] = np.average(depth[pole], weights=area[pole])
    op = op[rows][:, off + ids].tocsr()
    for a, b in zip(y, ref["common"], strict=True):
        check((op @ a.T).T, b, rtol=2e-12, atol=3e-14)
    out = []
    for j in range(5):
        tr, te = r.split(j)
        x, eig = scores(np.load(D / f"{h}.npy"), MONTH, tr, 72)
        methods = choices(j)
        keys = list(dict.fromkeys(methods.values()))
        fields = r.thermal_fields(
            y, depth, op, x, tr, te, [r.factors(eig, *k) for k in keys]
        )
        check((fields[0] ** 2).sum(0), ref["cv_base"][j], atol=1e-10, rtol=1e-10)
        check(
            ((fields[1:3] - fields[0]) ** 2).sum(1),
            ref["cv_errors"][j],
            atol=1e-10,
            rtol=1e-10,
        )
        for reg, (ix, w, labels, _) in parts.items():
            _, loc, sub = np.intersect1d(rows, ix, return_indices=True)
            if not len(loc):
                continue
            labs = [
                [np.unique(label[sub], return_inverse=True)[1] for label in group[:3]]
                for group in labels
            ]
            for group in labels:
                assert not np.intersect1d(group[2][sub], np.delete(group[2], sub)).size
            for name, key in methods.items():
                for metric, m in r.metrics(
                    fields[0][:, loc],
                    fields[1 + keys.index(key)][:, loc],
                    w[sub] / w.sum(),
                    labs,
                    "thermal",
                ):
                    out.append(
                        dict(
                            fold=j,
                            method=name,
                            region=reg,
                            metric=metric,
                            n=len(te),
                            **m,
                        )
                    )
        print(h, j, flush=True)
    table(D / f"{h}_thermal.csv", out)


if __name__ == "__main__":
    _, parts = partitions()
    for h in HEMI:
        run(h, parts)
