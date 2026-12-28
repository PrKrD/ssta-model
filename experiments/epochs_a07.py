"""Refit native calendars and positive selection in each buffered training set."""

import sys

import numpy as np
from a07 import D, check
from analyse_a04b import table
from native_a07 import chunks

from ssta_model.analysis import feedback_identification as f
from ssta_model.analysis.historical_transport import region_cells
from ssta_model.analysis.long_reference import fronts
from ssta_model.analysis.pressure_span import ALL, MONTH


def cases():
    yield "trend", ALL, True
    for name, use in [
        ("early", MONTH < np.datetime64("2007-09")),
        ("late", MONTH >= np.datetime64("2007-09")),
    ]:
        for suffix in ["", "_trend", "_fixed"]:
            yield name + suffix, ALL[use], suffix == "_trend"
    for i in range(5):
        yield "fold" + str(i), f.split(i)[0], False


def main(bench):
    base = np.load(D / "native.npz")
    ix, w, ok, z = [base[k] for k in ["ix", "w", "ok", "z"]]
    lookup = np.full(721 * 1440, -1, int)
    lookup[ix] = np.arange(len(ix))
    cube = {
        name: np.zeros((3, 6, len(ix)))
        for name, _, _ in cases()
        if not name.startswith("fold")
    }
    pool = np.zeros((5, 3, 5))
    for ids, a, s, q, ice in chunks(bench):
        for j in range(0, len(ids), 4096):
            sl = slice(j, j + 4096)
            dest = lookup[ids[sl]]
            check(a[sl], w[dest])
            for name, tr, trend in cases():
                good = np.all(
                    (ice[tr, sl] <= 0.05)
                    & np.isfinite(ice[tr, sl])
                    & np.isfinite(s[tr, sl])
                    & np.isfinite(q[tr, sl]),
                    axis=0,
                )
                if not good.any():
                    continue
                idx = dest[good]
                fit = ALL if name.endswith("_fixed") else tr
                x, y = [f.anomaly(v[:, sl][:, good], fit, trend) for v in [s, q]]
                field = f.lagged(x, y, tr)
                if name.startswith("fold"):
                    joint = f.select(field, np.ones(len(idx), bool))
                    for k, g in enumerate(field[:, 4]):
                        pos = joint & (g > 0)
                        b = w[idx]
                        pool[int(name[-1]), k] += [
                            g[pos] @ b[pos],
                            b[pos].sum(),
                            g[joint] @ b[joint],
                            b[joint].sum(),
                            pos.sum(),
                        ]
                else:
                    cube[name][:, :, idx] = field
    if bench:
        return
    rows = []
    for i, block in enumerate(pool):
        for k, (a, b, c, d, n) in enumerate(block):
            rows.append(
                dict(
                    fold=i,
                    k=k + 1,
                    gamma=a / b,
                    area=b,
                    signed=c / d,
                    reliable_area=d,
                    cells=int(n),
                    pairs=len(f.responses(f.split(i)[0])),
                )
            )
    table(D / "training.csv", rows)
    lat = 90 - ix // 1440 / 4
    lon = (ix % 1440 / 4 + 180) % 360 - 180
    groups = {
        key: region_cells(lat, lon, key)
        for key in ["Global", "North", "South", "North Atlantic", "North Pacific"]
    }
    groups.update(fronts(lat, lon))
    fixed = f.select(z, ok)
    for v in cube.values():
        fixed &= f.select(v, np.ones_like(ok))
    rows = []
    for name, v in {"original": z, **cube}.items():
        opening = ok if name == "original" else v[0, 0] > 0
        joint = f.select(v, opening)
        for group, mask in groups.items():
            for support, use in [
                ("joint", joint),
                ("fixed", fixed),
                ("open_joint", joint & ok),
                ("by_lag", opening),
            ]:
                for i, k in enumerate([1, 2, 3, 0, -1][: len(v)]):
                    valid = mask & use
                    if support == "by_lag":
                        valid &= v[i, 5] == 1
                    rows.append(
                        dict(
                            case=name,
                            group=group,
                            support=support,
                            k=k,
                            total=w[mask].sum(),
                            open_area=w[mask & opening].sum(),
                            **f.summary(v[i], w, valid),
                        )
                    )
    table(D / "epochs.csv", rows)


if __name__ == "__main__":
    main(sys.argv[1] == "bench")
