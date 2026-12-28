"""Authenticated compact histories; no interpolation of dates or grid cells."""

import numpy as np
import pandas as pd
import xarray as xr
from a09 import RAW, B
from a12 import D, a03, read
from analyse_a04b import table
from baseline_a11 import fields

from ssta_model.analysis import (
    feedback_identification as fb,
)
from ssta_model.analysis import (
    low_frequency as lf,
)
from ssta_model.analysis import (
    spatial_temporal as st,
)


def run():
    read(D / "baseline.json")
    grid, groups, b, windows, m = a03.load()
    full = {}
    for key in ["L0", "L_control"]:
        with xr.open_dataset(a03.L / (key + "_common.nc")) as ds:
            full[key] = ds.temperature_anomaly.values[1:]
    months = a03.l.MONTHS[1:]
    lf.dates(months)
    area = grid.active_overlap_area.values
    bands = []
    lags = []
    curves = []
    rolling = []
    clock = []
    for n in [48, 60, 120, 132, 180, 240, 360, 468, 479, 574]:
        f, masks = lf.bins(n)
        for k in range(1, len(f)):
            clock.append(
                dict(
                    n=n,
                    k=k,
                    f=f[k],
                    period=1 / f[k],
                    **{key: int(v[k]) for key, v in masks.items()},
                    **{
                        "cycles" + str(p): n / (12 * p)
                        for p in [1, 2, 3, 5, 7, 10, 15, 20, 30, 50]
                    },
                )
            )

    def assess(tag, group, data, weights, fit, scale=1, method="box", detail=False):
        w = weights / weights.sum()
        spectra = {}
        for key, x in data.items():
            n = len(x)
            f, masks = lf.bins(n)
            y = lf.residual(x.T, fit)
            meta = dict(
                window=tag,
                domain=group,
                fit=fit,
                method=method,
                scale=scale,
                field=key,
                n=n,
            )
            p = lf.spectrum(y, w, method)
            spectra[key] = p
            if detail and method == "box":
                lags.append(meta | lf.persistence(y, w))
            if group in ["Global", "H_ge150"] and scale == 1:
                for i in range(len(f)):
                    curves.append(
                        dict(
                            **meta,
                            k=i,
                            f=f[i],
                            local=p[0, i],
                            regional=p[1, i],
                            departure=p[2, i],
                        )
                    )
        for key, p in spectra.items():
            for j, label in enumerate(["local", "regional", "departure"]):
                ref = spectra.get("Argo", np.full_like(p, np.nan))[j]
                t = p[j]
                u = masks["inter"] & (t > 1e-16)
                slope = (
                    np.polyfit(np.log(f[u]), np.log(t[u] * n / 12), 1)[0]
                    if u.sum() >= 3
                    else np.nan
                )
                fast = t[masks["fast"]].sum()
                row = dict(
                    window=tag,
                    domain=group,
                    fit=fit,
                    method=method,
                    scale=scale,
                    field=key,
                    n=n,
                    stat=label,
                    total=t.sum(),
                    dc=t[0],
                    slope=slope,
                )
                for name, mask in masks.items():
                    if not mask.any():
                        continue
                    val = t[mask].sum()
                    obs = ref[mask].sum()
                    row[name] = val
                    for k, v in dict(
                        fraction=lf.ratio(val, t.sum()),
                        retention=lf.ratio(val, obs),
                        gap=obs - val,
                        gap_share=lf.ratio(obs - val, ref.sum() - t.sum()),
                        sd=np.sqrt(lf.ratio(val, obs)),
                        coherence=lf.ratio(p[1, mask].sum(), p[0, mask].sum()),
                        over_fast=lf.ratio(val, fast),
                    ).items():
                        row[name + "_" + k] = v
                if detail and j == 0 and method == "box":
                    v = t.copy()
                    if "Argo" in spectra:
                        v[masks["fast"]] *= lf.ratio(ref[masks["fast"]].sum(), fast)
                    row["circular1"] = t @ np.cos(2 * np.pi * f / 12) / t.sum()
                    row["restored1"] = v @ np.cos(2 * np.pi * f / 12) / v.sum()
                bands.append(row)

    def spatial(tag, group, data, a, path, fit):
        with np.load(a03.BASE / "primary" / (path + "_0.npz")) as z:
            np.testing.assert_array_equal(z["area"], a)
            for scale, ids in zip([2, 4, 8], z["labels"][1:4], strict=True):
                mapped = {}
                for k, x in data.items():
                    mapped[k], aa = st.aggregate(x, a, ids)
                assess(tag, group, mapped, aa, fit, scale)

    rg = windows["Argo_full2004_2018"]
    modern = windows["Argo_modern2008_2018"]
    short = {k: x[49:109] for k, x in rg.items()}
    np.testing.assert_array_equal(short["Argo"], b["Argo"])
    short.update(b)
    for k, path in [("B1", B), ("D0", RAW), ("D1", RAW)]:
        d = xr.load_dataset(path / "response" / (k + "_common_grid.nc"))
        np.testing.assert_array_equal(d.cell, grid.cell)
        np.testing.assert_array_equal(
            d.time.values.astype("datetime64[M]"),
            a03.c.DATES[1:].astype("datetime64[M]"),
        )
        short[k] = d.temperature_anomaly.values
    for name, g in groups.items():
        name = name.replace(" ", "_")
        if not (a03.BASE / "primary" / ("180_" + name + ".json")).exists():
            continue
        focus = name in ["Global", "H_ge150"]
        for tag, z in [
            ("matched", rg),
            ("modern", modern),
            ("A", short),
            ("omit", {k: x[12:] for k, x in short.items()}),
        ]:
            if tag != "matched" and not focus:
                continue
            data = {k: x[:, g] for k, x in z.items()}
            for fit in (
                ["mean", "calendar", "linear", "joint", "sequential", "harmonic"]
                if focus
                else ["mean", "joint"]
            ):
                assess(tag, name, data, area[g], fit, detail=focus or fit == "mean")
            if tag == "matched":
                spatial(tag, name, data, area[g], "180_" + name, "mean")
                if focus:
                    spatial(tag, name, data, area[g], "180_" + name, "joint")
                    for method in ["hann", "dpss"]:
                        assess(tag, name, data, area[g], "mean", method=method)
        if focus:
            ix = np.arange(49, 109)
            train = np.setdiff1d(np.arange(180), ix)
            comp = {}
            for k, x in rg.items():
                ref = np.stack([x[train[train % 12 == j]].mean(0) for j in range(12)])
                comp[k] = (x[ix] - ref[ix % 12])[:, g]
            assess("complement", name, comp, area[g], "mean", detail=True)
            for tag, start in [("full", 0), ("complete", 11)]:
                data = {k: x[start:, g] for k, x in full.items()}
                for fit in ["mean", "calendar", "linear", "joint"]:
                    assess(tag, name, data, area[g], fit, detail=True)
        print(name, len(bands))
    for whole in [False, True]:
        q = m.isel(cut=0)
        if whole:
            q = q.isel(cell=np.flatnonzero(q.complete.values))
        name = "Q90" if whole else "Q120"
        for fit in ["calendar", "joint"]:
            assess("Q", name, fields(q), q.area.values, fit, detail=True)
            spatial("Q", name, fields(q), q.area.values, name, fit)
    for k, v in dict(bands=bands, lags=lags, curves=curves, clock=clock).items():
        table(D / (k + ".csv"), v)
    for key, x in full.items():
        for group in ["Global", "H_ge150"]:
            g = groups[group]
            w = area[g] / area[g].sum()
            y = x[:, g].T
            for n in [60, 120, 180, 240, 360, 479]:
                for start in [0] if n == 479 else range(11, 480 - n, 12):
                    for fit in ["mean", "linear"]:
                        z = lf.residual(y[:, start : start + n], fit)
                        p = w @ (abs(lf.transform(z)) ** 2)
                        row = dict(
                            field=key,
                            domain=group,
                            n=n,
                            start=str(months[start]),
                            end=str(months[start + n - 1]),
                            fit=fit,
                            total=p.sum(),
                            lag1=w @ lf.acf(z, 1),
                            lag12=w @ lf.acf(z, 12),
                        )
                        rolling.append(
                            row
                            | {
                                k: p[v].sum()
                                for k, v in lf.bins(n)[1].items()
                                if v.any()
                            }
                        )
            print(key, group, len(rolling))
    table(D / "windows.csv", rolling)


def context():
    rows = []
    for h in [50, 100, 150, 300]:
        tau = fb.CP * h / (fb.GAMMA * 86400 * 365.25)
        for f in [0, 1 / (2 * np.pi * tau), 1 / 30, 1 / 15, 1 / 7, 1 / 3, 1, 3, 6]:
            c, e, m = fb.transfer(h, f)
            rows.append(
                dict(
                    H=h,
                    tau=tau,
                    half=2 * np.pi * tau,
                    f=f,
                    continuous=abs(c * fb.GAMMA) ** 2,
                    endpoint=abs(e * fb.GAMMA) ** 2,
                    mean=abs(m * fb.GAMMA) ** 2,
                )
            )
    table(D / "thermal.csv", rows)
    rows = []
    for h in ["north", "south"]:
        x = np.load("runs/a05/pressure/" + h + ".npz")["pc"][:, :24].T
        assert x.shape == (24, 574)
        for i, y in enumerate(x):
            rows.append(
                dict(hemisphere=h, mode=i + 1, lag1=lf.acf(y, 1), lag12=lf.acf(y, 12))
            )
    table(D / "pressure.csv", rows)
    a = pd.read_csv("runs/a05/analysis/windows.csv")
    table(
        D / "heating.csv", a.query("region=='Global' and scale==1").to_dict("records")
    )


if __name__ == "__main__":
    context()
    run()
