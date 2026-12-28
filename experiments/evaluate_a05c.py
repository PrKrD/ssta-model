"""Refit after tuning, stream matched outer predictions and reduce to moments."""

import numpy as np
from a05c import HEMI, B, D, load, read, table
from analyse_a05 import partitions
from tune_a05b import inputs

from ssta_model.analysis import constrained_pressure as cp
from ssta_model.analysis import pressure_ridge as r
from ssta_model.analysis.expanded_forcing import seasons
from ssta_model.analysis.pressure_span import MONTH


def methods(j):
    result = {k: (k, 0) for k in r.CONTROLS}
    for path, name in [(B, "chosen"), (D, "selected")]:
        for row in read(name, path):
            if int(row["outer"]) == j and (path == D or row["method"] == "Nested"):
                result[row["method"]] = (row["family"], float(row["strength"]))
    assert len(result) == 12
    return result


def evaluate(j, parts):
    tr, te = r.split(j)
    season = seasons(MONTH[te])
    choices = methods(j)
    keys = list(dict.fromkeys(choices.values()))
    designs = []
    heat = np.empty((1 + len(keys), len(te), 22052))
    truth = np.empty((2, len(te), 22052))
    complexity = []
    for h in HEMI:
        y, depth, op, ids = load(h)
        idx, common = inputs(h)
        np.testing.assert_array_equal(idx, ids)
        x, eig, b, t = r.model(np.load(B / f"{h}.npy"), common, tr, te)
        scales = [r.factors(eig, *key) for key in keys]
        truth[:, :, ids] = t
        heat[:, :, ids] = cp.filter_grid(y, depth, op, x, tr, te, scales)
        for name, key in choices.items():
            a, e = scales[keys.index(key)]
            complexity.append(
                dict(
                    fold=j,
                    h=h,
                    method=name,
                    family=key[0],
                    strength=key[1],
                    df=a.sum(),
                    ekman=e.sum(),
                )
            )
        designs.append((ids, x[te], b, scales))
    rows = []
    for num, key in enumerate(keys):
        v = np.empty_like(truth)
        for ids, x, b, scales in designs:
            v[:, :, ids] = x @ (scales[num][:, :, None] * b)
        names = [name for name, k in choices.items() if k == key]
        for reg, (ix, w, labels, _) in parts.items():
            w = w / w.sum()
            a, e = truth[:, :, ix]
            u, z = v[:, :, ix]
            for ch, target, pred in [
                ("A", a, u),
                ("E", e, z),
                ("sum", a + e, u + z),
                ("thermal", heat[0][:, ix], heat[num + 1][:, ix]),
            ]:
                for metric, m in cp.block_metrics(target, pred, w, labels, ch, season):
                    rows.extend(
                        dict(fold=j, method=name, region=reg, metric=metric, **m)
                        for name in names
                    )
    table(D / f"outer{j}.csv", rows)
    table(D / f"df{j}.csv", complexity)
    print("outer", j, flush=True)


if __name__ == "__main__":
    _, parts = partitions()
    for j in range(5):
        evaluate(j, parts)
