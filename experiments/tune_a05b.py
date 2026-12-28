"""Reproduce A05 before inner-only tuning."""

import sys
import time

import numpy as np
from a05b import BASE, PLAN, D, checksum
from analyse_a05 import HEMI, partitions, table
from assess_a05 import read

from ssta_model.analysis import pressure_ridge as r
from ssta_model.analysis.atmosphere_skill import fit, spectrum
from ssta_model.analysis.forcing_representation import calendar_transform
from ssta_model.analysis.pressure_span import FOLD, MONTH, check
from ssta_model.analysis.spatial_temporal import aggregate


def inputs(h):
    with np.load(BASE / (h + "_pair") / (h + ".npz")) as z:
        return z["rows"], z["common"]


def baseline():
    np.testing.assert_array_equal(np.bincount(FOLD), [120, 120, 120, 108, 106])
    base, parts = partitions()
    assert len(base["area"]) == 22052
    _, w, labels, _ = parts["Global"]
    w = w / w.sum()
    hist = {
        (int(z["fold"]), int(z["k"]), z["channel"]): float(z["held"])
        for z in read("validation")
        if z["region"] == "Global"
    }
    old = {
        (int(z["fold"]), z["field"]): z
        for z in read("held_scale", BASE)
        if z["region"] == "Global"
    }
    fields = []
    for h in HEMI:
        ids, y = inputs(h)
        pc = np.load(BASE / "pressure" / (h + ".npz"))
        ref = np.load(BASE.parent / "a04b/fixed" / f"{h}_maps.npz")["sources"]
        b = pc["pc"].T @ y / 573
        from ssta_model.analysis.atmosphere_targets import OVER

        check(
            (pc["pc"][OVER, :24] @ b[:, :24]).transpose(1, 0, 2),
            ref[:, :, ids],
            atol=3e-14,
            rtol=2e-12,
        )
        fields.append((ids, y, pc["folds"]))
    rows = []
    for j in range(5):
        tr, te = r.split(j)
        c = calendar_transform(MONTH, tr)
        data = np.zeros((3, 2, len(te), len(w)))
        for ids, y, folds in fields:
            z = c @ y
            x = folds[j]
            b = np.array([fit(x, t, tr) for t in z])
            check(x[tr].T @ (z[:, tr] - x[tr] @ b) / (len(tr) - 1), 0, atol=1e-12)
            data[0][:, :, ids] = z[:, te]
            for i, k in enumerate([24, 72], 1):
                data[i][:, :, ids] = x[te, :k] @ b[:, :k]
        for i, k in enumerate([0, 24, 72]):
            row = dict(fold=j, k=k, n=len(te))
            if k:
                for ch, t, v in zip(
                    ["A", "E", "sum"],
                    [*data[0], data[0].sum(0)],
                    [*data[i], data[i].sum(0)],
                    strict=True,
                ):
                    row[ch] = r.summary(r.moments(t, v, w), len(te))["skill"]
                    check(row[ch], hist[j, k, ch], atol=1e-12, rtol=1e-10)
            error = (data[0] - data[i] if k else data[0]).sum(0)
            for level, lab in zip([1, 2, 4, 8], labels[0][:4], strict=True):
                q, a = aggregate(error, w, lab)
                for key, val in [
                    ("ms", np.mean(q * q, 0)),
                    ("fast", spectrum(q)["fast"]),
                ]:
                    name = key + str(level)
                    row[name] = val @ a
                    check(
                        row[name],
                        float(old[j, "target" if not k else f"P{k}_error"][name]),
                        atol=1e-15,
                        rtol=1e-10,
                    )
            rows.append(row)
    table(D / "baseline.csv", rows)
    print("All historical channel and scale checks passed")


def tune(bench):
    _, parts = partitions()
    _, w, labels, _ = parts["Global"]
    grid = [(f, strength) for f in r.FAMILIES for strength in PLAN["grid"]]
    records = []
    chosen = []
    for j in range(1 if bench else 5):
        start = time.monotonic()
        total = np.zeros(len(grid))
        target = 0
        for i in range(5):
            if i == j:
                continue
            tr, te = r.split(j, i)
            loss = np.zeros(len(grid))
            den = 0
            for h in HEMI:
                ids, y = inputs(h)
                x, e, b, t = r.model(np.load(D / f"{h}.npy"), y, tr, te)
                lab = np.unique(labels[0][2][ids], return_inverse=True)[1]
                assert np.unique(labels[0][0][ids]).size == len(ids)
                s = np.array([r.factors(e, *key)[0] for key in grid])
                err, d = r.objectives(x[te], b, t, w[ids] / w.sum(), lab, s)
                loss += err
                den += d
            assert den / len(te) > 1e-12
            records.extend(
                dict(outer=j, inner=i, family=f, strength=strength, sse=v, target=den)
                for (f, strength), v in zip(grid, loss, strict=True)
            )
            total += loss
            target += den
        errors = dict(zip(grid, total / target, strict=True))
        for method in (*r.FAMILIES, "Nested"):
            key = r.select(
                {k: v for k, v in errors.items() if method in (k[0], "Nested")}
            )
            chosen.append(
                dict(
                    outer=j,
                    method=method,
                    family=key[0],
                    strength=key[1],
                    skill=1 - errors[key],
                )
            )
        print("outer", j, time.monotonic() - start, flush=True)
    if not bench:
        table(D / "inner.csv", records)
        table(D / "chosen.csv", chosen)


if __name__ == "__main__":
    assert (
        checksum(D / "declaration.json")
        == "cc17890896a6768a1c89cb549eb875eb5995d22edef69c1bfc471527826e4b35"
    )
    if sys.argv[1] == "baseline":
        baseline()
    else:
        assert (D / "baseline.csv").exists()
        tune(sys.argv[1] == "bench")
