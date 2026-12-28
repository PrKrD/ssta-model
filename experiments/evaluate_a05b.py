"""Outer block evaluation and calibration sensitivity in common predictor space."""

import numpy as np
from a05b import D
from analyse_a05 import HEMI, partitions, table
from thermal_a05b import choices
from tune_a05b import inputs

from ssta_model.analysis import pressure_ridge as r
from ssta_model.analysis.expanded_forcing import seasons
from ssta_model.analysis.forcing_representation import calendar_transform
from ssta_model.analysis.pressure_span import ALL, MONTH, check


def outer(j, area, coef, groups, models):
    tr, te = r.split(j)
    methods = choices(j)
    fields = {name: np.zeros((2, len(te), len(area))) for name in ["target", *methods]}
    for h in HEMI:
        ids, y = inputs(h)
        w = area[ids] / area[ids].sum()
        x, e, b, t = r.model(np.load(D / f"{h}.npy"), y, tr, te)
        fields["target"][:, :, ids] = t
        # Same physical pressure anomalies (full-calendar reference) for stability only.
        common = calendar_transform(MONTH, ALL) @ x
        original = np.linalg.lstsq(
            x[tr], (r.calendar_transform(MONTH, tr) @ y[0])[tr, :5], rcond=None
        )[0]
        check(original, b[0, :, :5], rtol=1e-10, atol=1e-12)
        scale = {}
        for name, key in methods.items():
            s = r.factors(e, *key)
            scale[name] = s[0]
            beta = b * s[:, :, None]
            fields[name][:, :, ids] = x[te] @ beta
            a = beta[0]
            norm = (a * a) @ w
            var = norm - (a @ w) ** 2
            for k in range(72):
                coef.append(
                    dict(
                        fold=j,
                        h=h,
                        method=name,
                        k=k + 1,
                        eigen=e[k],
                        factor=s[0, k],
                        norm=np.sqrt(norm[k]),
                        variance=var[k],
                        df=s[0].sum(),
                    )
                )
            cum = np.zeros_like(t[0])
            for start in range(0, 72, 24):
                sl = slice(start, start + 24)
                inc = x[te, sl] @ a[sl]
                previous = ((t[0] - cum) ** 2).sum(0) @ w
                cum += inc
                groups.append(
                    dict(
                        fold=j,
                        h=h,
                        method=name,
                        start=start + 1,
                        power=(inc**2).mean(0) @ w,
                        skill_increment=(previous - ((t[0] - cum) ** 2).sum(0) @ w)
                        / ((t[0] ** 2).sum(0) @ w),
                    )
                )
            if name == "M2":
                check(cum, fields["M1"][0][:, ids] * s[0, 0], atol=1e-12)
        models[h].append((common, b[0], scale, w))
    return fields, te


def main():
    base, parts = partitions()
    rows, coef, groups, stability = [], [], [], []
    models = {h: [] for h in HEMI}
    for j in range(5):
        fields, te = outer(j, base["area"], coef, groups, models)
        season = seasons(MONTH[te])
        for reg, (ids, w, labels, _) in parts.items():
            w = w / w.sum()
            y = fields["target"][:, :, ids]
            for name in choices(j):
                z = fields[name][:, :, ids]
                for ch, t, v in zip(
                    ["A", "E", "sum"], [*y, y.sum(0)], [*z, z.sum(0)], strict=True
                ):
                    for metric, m in r.metrics(t, v, w, labels, ch):
                        row = dict(
                            fold=j,
                            method=name,
                            region=reg,
                            metric=metric,
                            n=len(te),
                            **m,
                        )
                        if metric == ch:
                            row["pattern"], row["count"] = r.pattern(t, v, w)
                        rows.append(row)
                    if ch != "E":
                        for i, label in enumerate(["DJF", "MAM", "JJA", "SON"]):
                            ix = season == i
                            rows.append(
                                dict(
                                    fold=j,
                                    method=name,
                                    region=reg,
                                    metric=ch + "_" + label,
                                    n=ix.sum(),
                                    **r.moments(t[ix], v[ix], w),
                                )
                            )
        print(j, flush=True)
        del fields
    for h, fits in models.items():
        for i, (x, a, s, w) in enumerate(fits):
            for j, (z, b, u, _) in enumerate(fits[:i]):
                # Frobenius inner products on exactly the same 574 input maps.
                def product(left, m):
                    return (left[0].T @ m[0]) * ((left[1] * w) @ m[1].T) / 574

                aa = product((x, a), (x, a))
                bb = product((z, b), (z, b))
                ab = product((x, a), (z, b))
                for name, v in s.items():
                    q = u[name]
                    left = v @ aa @ v
                    m = q @ bb @ q
                    c = v @ ab @ q
                    stability.append(
                        dict(
                            h=h,
                            i=i,
                            j=j,
                            method=name,
                            rms=np.sqrt(left + m - 2 * c),
                            cosine=c / np.sqrt(left * m),
                        )
                    )
    for k, data in [
        ("outer", rows),
        ("coefficients", coef),
        ("groups", groups),
        ("stability", stability),
    ]:
        table(D / (k + ".csv"), data)


if __name__ == "__main__":
    main()
