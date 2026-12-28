"""Finite conditional laws; preserve actual interval pairs and multiplicities."""

import csv

import numpy as np
import xarray as xr
from a11 import D, a03
from analyse_a04b import table
from baseline_a11 import ec, ep, fields, gate, process, st

from ssta_model.analysis import finite_record as fr


def designs():
    rawrows = []
    vectors = []
    weights = {}
    matrices = {}
    for width in [1, 2]:
        raw, v, m = fr.design(width)
        p = v / 5
        a = np.eye(5) - 0.2
        block = a + np.roll(a, -1, axis=0)
        expected = a / 5 - (5 * a if width == 1 else 2 * block.T @ block + a) / 125
        gate(np.average(fr.quadratic(p), axis=0, weights=m), expected, 1)
        matrices[width] = expected
        for seq in raw:
            rawrows.append(dict(width=width, order="".join(map(str, seq))))
        counts = ec.block_counts(width)
        for c, n in zip(v, m):
            years = tuple(np.repeat(np.arange(5), c))
            assert counts[years] == n
            weights.setdefault(years, [0, 0])[width - 1] = n
            vectors.append(
                dict(
                    width=width,
                    years="".join(map(str, years)),
                    vector="".join(map(str, c)),
                    count=n,
                    prob=n / len(raw),
                    distinct=np.count_nonzero(c),
                    maximum=c.max(),
                    inverse=25 / (c @ c),
                )
            )
    return weights, matrices, rawrows, vectors


def lag(x, w, i, k, both):
    left, r = fr.pair_indices(i, k, len(x), both)
    if len(left) < 3:
        return len(left), np.nan, np.nan
    vals = fr.corr(x[left], x[r])
    good = np.isfinite(vals)
    return (
        len(left),
        np.average(vals[good], weights=w[good]) if good.any() else np.nan,
        fr.corr(x[left] @ w, x[r] @ w),
    )


def state(data, w, i, train):
    y = {k: ec.prime(v, train) for k, v in data.items()}
    row = {}
    for key, x in y.items():
        z = x[i] - x[i].mean(0)
        v = st.moments(z, w)[0]
        u = z * np.sqrt(w)
        row[key + "_lambda"] = np.linalg.eigvalsh(u @ u.T / len(i))[-1]
        for j, label in enumerate(["local", "region", "departure"]):
            row[key + "_" + label] = v[j]
            if key != "Argo":
                ref = row["Argo_" + label]
                row[key + "_ratio_" + label] = v[j] / ref if ref > 1e-16 else np.nan
                row[key + "_gap_" + label] = ref - v[j]
        if key != "Argo":
            g = row[key + "_gap_local"]
            row[key + "_share"] = (
                row[key + "_gap_departure"] / g if abs(g) > 1e-16 else np.nan
            )
            q = y["Argo"][i] - y["Argo"][i].mean(0)
            den = row["Argo_local"]
            cov = (z * q).mean(0) @ w
            row[key + "_corr"] = (
                cov / np.sqrt(den * v[0]) if min(den, v[0]) > 1e-16 else np.nan
            )
            row[key + "_slope"] = cov / v[0] if v[0] > 1e-16 else np.nan
            row[key + "_absolute"] = abs(g)
            row[key + "_mae"] = abs(z - q).mean(0) @ w
        for k in [1, 12]:
            for both in [False, True]:
                count, r, s = lag(x, w, i, k, both)
                suf = str(k) + ("_both" if both else "_origin")
                row["pairs" + suf] = count
                row[key + "_lag" + suf] = r
                row[key + "_regional" + suf] = s
    for suf in ["1_origin", "1_both", "12_origin", "12_both"]:
        for name in ["lag", "regional"]:
            row["BminusA_" + name + suf] = (
                row["B_mean_" + name + suf] - row["Argo_" + name + suf]
            )
    return row


def work(proc, w, i, train, equal):
    rows = {"local": {}, "regional": {}}
    for key, (x, j) in proc.items():
        x, j = ep.fit(x, j, ec.DT, train, equal)
        for scale, (z, a) in ec.scales(x, w).items():
            rows[scale][key] = ep.metrics(
                z, ec.scales(j, w)[scale][0], a, ec.DT, i, key == "B0"
            )
    for scale, d in rows.items():
        yield (
            scale,
            ep.differences(d["ECCO"], d["B0"])
            | {k[0] + "_" + s: v for k, r in d.items() for s, v in r.items()},
        )


def run():
    weights, matrices, raw, vectors = designs()
    with open("runs/a10/draws.csv") as f:
        ref = {
            (r["years"], r["fixed"], r["scale"]): r
            for r in csv.DictReader(f)
            if r["cut"] == "fractional_reference"
            and r["support"] == "Q120"
            and r["equal"] == "False"
            and r["case"] == "paired0"
        }
    assert len(ref) == 504
    m = xr.load_dataset(a03.Q / "matched.nc").isel(cut=0)
    draws = []
    ranges = []
    influence = []
    checks = []
    for tag, q in [
        ("Q120", m),
        ("Q90", m.isel(cell=np.flatnonzero(m.complete.values))),
    ]:
        w = q.area.values / q.area.values.sum()
        data = fields(q)
        proc = process(q)

        def record(i, t, key, mode, one=0, two=0):
            meta = dict(domain=tag, years=key, fit=mode, one=one, two=two)
            row = state(data, w, i, t)
            for equal in [False, True]:
                for scale, r in work(proc, w, i, t, equal):
                    if tag == "Q120" and one and not equal:
                        old = ref[key, str(mode == "fixed"), scale]
                        for name in [
                            "margin_ocean_net",
                            "margin_ocean_positive",
                            "margin_ocean_negative_rate",
                            "surface_rms",
                            "ocean_rms",
                        ]:
                            a, b = r[name], float(old[name])
                            if np.isnan(a) and np.isnan(b):
                                continue
                            gate(a, b, 1)
                    row.update(
                        {
                            ("equal_" if equal else "") + scale + "_" + k: v
                            for k, v in r.items()
                        }
                    )
            (draws if one else influence).append(meta | row)
            return row

        point = record(ec.ALL, ec.ALL, "01234", "full")
        for j in range(5):
            train = ec.ALL[ec.ALL // 12 != j]
            record(train, train, str(j), "omit")
            record(ec.ALL[ec.ALL // 12 == j], train, str(j), "held")
        for years, (one, two) in weights.items():
            i = ec.indices(years)
            for mode, t in [("fixed", ec.ALL), ("refit", i)]:
                record(i, t, "".join(map(str, years)), mode, one, two)
        for width, label in enumerate(["one", "two"], 1):
            for mode in ["fixed", "refit"]:
                subset = [r for r in draws if r["domain"] == tag and r["fit"] == mode]
                for k, v in point.items():
                    z = np.repeat([r[k] for r in subset], [r[label] for r in subset])
                    a = z[np.isfinite(z)]
                    lo, mid, hi = np.percentile(a, [2.5, 50, 97.5])
                    ranges.append(
                        dict(
                            domain=tag,
                            width=width,
                            fit=mode,
                            metric=k,
                            point=v,
                            mean=a.mean(),
                            lo=lo,
                            median=mid,
                            hi=hi,
                            positive=(a > 0).mean(),
                            above_half=(a > 0.5).mean(),
                            invalid=len(z) - len(a),
                        )
                    )
            for key, x in data.items():
                for scale, y, a in [
                    ("local", x, w),
                    ("region", (x @ w)[:, None], np.ones(1)),
                    ("departure", x - (x @ w)[:, None], w),
                ]:
                    gram = fr.year_gram(y - y.mean(0), a)
                    expected = (gram * matrices[width]).sum()
                    metric = key + "_" + scale
                    (val,) = [
                        r["mean"]
                        for r in ranges
                        if r["domain"] == tag
                        and r["width"] == width
                        and r["fit"] == "refit"
                        and r["metric"] == metric
                    ]
                    gate(expected, val, 1)
                    checks.append(
                        dict(
                            domain=tag,
                            width=width,
                            metric=metric,
                            mean=val,
                            expected=expected,
                            factor=val / point[metric],
                        )
                    )
        print(tag, len(draws))
    for k, v in dict(
        orders=raw,
        vectors=vectors,
        draws=draws,
        ranges=ranges,
        influence=influence,
        identities=checks,
    ).items():
        table(D / (k + ".csv"), v)


if __name__ == "__main__":
    run()
