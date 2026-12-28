"""Historical fixed endpoint products and periodic local transfer; no ocean step."""

from pathlib import Path

import numpy as np
import xarray as xr
from a07 import D, a03, check
from analyse_a04b import table
from native_a07 import G

from ssta_model import atmospheric_representation as e
from ssta_model.analysis import atmosphere_targets as t
from ssta_model.analysis.feedback_identification import source
from ssta_model.analysis.long_reference import fronts


def main():
    context = a03.c.context(Path("."), "observations")[0]
    geom, cells, area, _, _, op = context
    full = a03.c.resolve(Path("."), "B0", context, native=True)[2][0][1:]
    response = np.zeros((2, 574, len(cells)))
    rows, work, geometry = [], [], []
    cv = np.load(D / "matched.npz")["cv"]
    for h, off in [("north", 0), ("south", 101520)]:
        ref = np.load(D.parent / "a05" / (h + "_pair") / (h + ".npz"))
        ids = ref["ids"]
        ix = ids + off
        w, depth = ref["area"], ref["depth"]
        pole = abs(geom["lat"][ix]) == 90
        producer = e.original_pressure(Path("."), h)
        pc = np.load(D.parent / "a05/pressure" / (h + ".npz"))["pc"][:, :24]
        check(pc[t.OVER], producer.pcs[1:], atol=0, rtol=0)
        with xr.open_dataset(G / "coefficients" / (h + ".nc")) as ds:
            delta = t.GAMMA * ds.sst_projection.values.reshape(24, -1)[:, ids]
            raw = producer.turbulent.reshape(24, -1)[:, ids]
            check(
                raw + delta,
                ds.adjusted_turbulent.values.reshape(24, -1)[:, ids],
                rtol=1e-9,
                atol=1e-10,
            )
        ek = producer.ekman.reshape(24, -1)[:, ids]
        x, y, z = [pc[t.OVER] @ field for field in [raw, delta, ek]]
        state = full[:, ix]
        damping = -t.GAMMA * state
        rows.append(dict(h=h, period="B0", area=w.sum(), **source(x, y, z, w)))
        # V03-G's original 60 months are V02-R, not the coeval B0 period.
        original = [pc[1:61] @ field for field in [raw, delta, ek]]
        rows.append(dict(h=h, period="V02R", area=w.sum(), **source(*original, w)))
        group = {
            "all": np.ones(len(w), bool),
            "deep": depth >= 150,
            "shallow": depth < 50,
            **fronts(geom["lat"][ix], (geom["lon"][ix] + 180) % 360 - 180),
        }
        for name, use in group.items():
            if not use.any():
                continue
            u = w[use] / w[use].sum()
            a = cv[ix[use]]
            geometry.append(
                dict(
                    h=h,
                    group=name,
                    parents=len(u),
                    area=w[use].sum(),
                    mean=a @ u,
                    rms=np.sqrt(a**2 @ u),
                    p95=np.percentile(a, 95),
                    max=a.max(),
                )
            )
        for name, val in [
            ("raw", x),
            ("delta", y),
            ("damping", damping),
            ("ekman", z),
            ("net", x + damping),
            ("net_adj", x + y + damping),
            ("sum", x + z + damping),
            ("sum_adj", x + y + z + damping),
        ]:
            u = w / w.sum()
            tend = t.tendency(val, depth)
            work.append(
                dict(
                    h=h,
                    field=name,
                    area=w.sum(),
                    mean=val.mean(0) @ u,
                    ms=(val**2).mean(0) @ u,
                    var=val.var(0) @ u,
                    cov_state=((state - state.mean(0)) * val).mean(0) @ u,
                    work=(state * val).mean(0) @ w,
                    tendency=np.sqrt((tend**2).mean(0) @ u),
                    K2day=(state * tend).mean(0) @ u,
                )
            )
        for i, b in enumerate([raw + ek, raw + ek + delta]):
            y = t.tendency(b, depth)
            t.cap(y, pole, w * depth)
            ht = depth.copy()
            if pole.any():
                ht[pole] = np.average(ht[pole], weights=w[pole])
            for j in range(0, len(ids), 2048):
                sl = slice(j, j + 2048)
                mat = op[:, ix[sl]].tocsr()
                sub = np.flatnonzero(np.diff(mat.indptr))
                if len(sub):
                    response[i][:, sub] += (
                        mat[sub] @ t.thermal(pc @ y[:, sl], ht[sl]).T
                    ).T
        check(response[0][:, ref["rows"]], ref["filtered"][1], rtol=1e-9, atol=1e-10)
    reference = [r for r in rows if r["period"] == "V02R"]
    for k, target in [("raw", 250.2190), ("adjusted", 315.0123)]:
        check(
            np.average(
                [r[k] for r in reference], weights=[r["area"] for r in reference]
            ),
            target,
            atol=0.000051,
            rtol=0,
        )
    for key, values in [("work", work), ("historical", rows), ("geometry", geometry)]:
        table(D / (key + ".csv"), values)
    table(
        D / "filtered.csv",
        [
            dict(
                raw=response[0].var(0) @ area / area.sum(),
                adjusted=response[1].var(0) @ area / area.sum(),
                delta=(response[1] - response[0]).var(0) @ area / area.sum(),
            )
        ],
    )


if __name__ == "__main__":
    main()
