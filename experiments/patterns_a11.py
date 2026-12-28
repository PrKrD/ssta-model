"""Common-support comparisons. Bases always fitted on the stated source."""

import sys

import numpy as np
import xarray as xr
from a09 import RAW, B
from a11 import PLAN, D, a03
from analyse_a04b import table
from baseline_a11 import ec, fields, load, st

from ssta_model.analysis import finite_record as fr


def run(bench):
    grid, groups, b, rg, long, m = load()
    area = grid.active_overlap_area.values
    modes = []
    stats = []
    effective = []

    def pair(tag, fit, source, target, x, y, w, held=False):
        u, eigen, t = fr.basis(x, w)
        v, h, s = fr.basis(y, w)
        for k in PLAN["ranks"]:
            if k > min(len(u), len(v)):
                continue
            val = fr.compare(u[:k], v[:k], w)
            z = y if held else y - y.mean(0)
            cap, err, f = fr.project(z, w, u[:k])
            modes.append(
                dict(
                    domain=tag,
                    fit=fit,
                    source=source,
                    target=target,
                    held=held,
                    k=k,
                    eigen=eigen[k - 1],
                    target_eigen=h[k - 1],
                    fraction=eigen[:k].sum() / t,
                    target_fraction=h[:k].sum() / s,
                    capture=cap,
                    variance=fr.project(y - y.mean(0), w, u[:k])[0],
                    error=err,
                    share=f,
                    **val,
                )
            )

    def assess(tag, fit, data, a, labels):
        w = a / a.sum()
        y = data["Argo"]
        for key, x in data.items():
            v, r, d = st.moments(x, w)
            ag, aa = st.aggregate(x, a, labels)
            four = ag.var(0) @ (aa / aa.sum())
            z = np.fft.rfft(x - x.mean(0), axis=0) / len(x)
            high = (2 * (abs(z[len(x) // 12 + 1 :]) ** 2).sum(0) - abs(z[-1]) ** 2) @ w
            stats.append(
                dict(
                    domain=tag,
                    fit=fit,
                    field=key,
                    n=len(w),
                    local=v[0],
                    regional=v[1],
                    departure=v[2],
                    to4=v[0] - four,
                    outer=four - v[1],
                    subannual=high,
                    increment=np.diff(x, axis=0).var(0) @ w,
                    corr=st.correlation(x, y, w),
                    lag1=st.correlation(x[:-1], x[1:], w),
                    lag12=st.correlation(x[:-12], x[12:], w),
                    regional1=fr.corr(r[:-1], r[1:]),
                    regional12=fr.corr(r[:-12], r[12:]),
                )
            )
            if key != "Argo" and len(w) > 11:
                pair(tag, fit, key, "Argo", x, y, w)
            if key == "Argo" or tag not in ["B_Global", "180_Global", "Q120", "Q90"]:
                continue
            for scale, weights in [("local", w), ("regional", np.ones(1))]:

                def clean(z):
                    z = z - z.mean(0)
                    return z if scale == "local" else (z @ w)[:, None]

                p, q = clean(x), clean(y)
                u = p / p.std(0)
                v = q / q.std(0)
                terms = dict(
                    mean=p,
                    variance=p * p,
                    gap=p * p - q * q,
                    mse=(p - q) ** 2,
                    correlation=u * v - (u * v).mean(0) * (u * u + v * v) / 2,
                )
                if key == "B_mean" and "E_mean" in data:
                    terms["paired"] = terms["mse"] - (clean(data["E_mean"]) - q) ** 2
                for name, z in terms.items():
                    s = z @ weights
                    effective.append(
                        dict(
                            domain=tag,
                            fit=fit,
                            field=key,
                            scale=scale,
                            metric=name,
                            acf1=fr.corr(s[:-1], s[1:]),
                            acf12=fr.corr(s[:-12], s[12:]),
                            **ec.effective(p, q, weights),
                            **{f"k{i}": fr.ess(s, i) for i in [3, 6, 12]},
                        )
                    )

    def evaluate(tag, data, a, fit):
        with np.load(a03.BASE / "primary" / (tag + "_0.npz")) as file:
            np.testing.assert_array_equal(file["area"], a)
            assess(tag, fit, data, a, file["labels"][2])

    short = {"B0": b}
    for key, folder in [("B1", B), ("D0", RAW), ("D1", RAW)]:
        d = xr.load_dataset(folder / "response" / (key + "_common_grid.nc"))
        np.testing.assert_array_equal(grid.cell, d.cell)
        short[key] = d.temperature_anomaly.values
    idx = np.arange(49, 109)
    for name, g in groups.items():
        name = name.replace(" ", "_")
        if not (a03.BASE / "primary" / ("B_" + name + ".json")).exists():
            continue
        if bench and name != "Global":
            continue
        for prefix, f in [
            ("B", dict(**short, Argo=rg[idx])),
            ("180", dict(L0=long, Argo=rg)),
        ]:
            data = {k: x[:, g] for k, x in f.items()}
            evaluate(prefix + "_" + name, data, area[g], "supplied")
            evaluate(
                prefix + "_" + name,
                {k: fr.calendar(len(x)) @ x for k, x in data.items()},
                area[g],
                "own",
            )
        print(name, len(stats))
    w = area / area.sum()
    for key, x in short.items():
        if key != "B0":
            pair("Global", "supplied", "B0", key, b, x, w)
    pair("Global", "supplied", "A", "B", rg[idx], rg[idx + 60], w)
    for key, x in [("RG", rg), ("L", long)]:
        blocks = np.split(np.arange(180), 3)
        for i, test in enumerate([*blocks, idx]):
            train = np.setdiff1d(np.arange(180), test)
            c = fr.calendar(180, train)
            z = c @ x
            pair(
                "Global",
                "exclude",
                key + "train",
                key + str(i),
                z[train],
                z[test],
                w,
                True,
            )
            if i == 3:
                pair("Global", "exclude", key + "train", "B0", z[train], b, w, True)
                pair(
                    "Global",
                    "exclude",
                    key + "train",
                    "other",
                    z[train],
                    (c @ (long if key == "RG" else rg))[test],
                    w,
                    True,
                )
            for j in range(i if i < 3 else 0):
                pair(
                    "Global",
                    "split",
                    key + str(j),
                    key + str(i),
                    fr.calendar(60) @ x[blocks[j]],
                    fr.calendar(60) @ x[test],
                    w,
                )
            y = (c @ rg)[test]
            if key == "L":
                with np.load(a03.BASE / "primary/B_Global_0.npz") as file:
                    assess(
                        "block" + str(i),
                        "exclude",
                        dict(L0=z[test], Argo=y, **(short if i == 3 else {})),
                        area,
                        file["labels"][2],
                    )

    def ends(tag, data, w):
        for key, x in data.items():
            z = fr.calendar(60, np.arange(24)) @ x
            pair(tag, "ends", key, key, z[:24], z[-24:], w, True)

    ends("Global", dict(**short, Argo=rg[idx]), w)
    for tag, q in [
        ("Q120", m),
        ("Q90", m.isel(cell=np.flatnonzero(m.complete.values))),
    ]:
        data = fields(q)
        a = q.area.values
        evaluate(tag, {k: fr.calendar(60) @ x for k, x in data.items()}, a, "own")
        ends(tag, data, a / a.sum())
        for fit, ref in [
            ("supplied", rg[idx]),
            ("exclude", fr.calendar(180, np.setdiff1d(np.arange(180), idx))[idx] @ rg),
        ]:
            evaluate(
                tag,
                dict(
                    Argo=ref[:, q.original_index.values],
                    B_mean=data["B_mean"],
                    B0=data["B0"],
                ),
                a,
                fit,
            )
    if not bench:
        for key, rows in [
            ("patterns", modes),
            ("calendar", stats),
            ("effective", effective),
        ]:
            table(D / (key + ".csv"), rows)
    print(len(modes), len(stats))


if __name__ == "__main__":
    run(sys.argv[1] == "bench")
