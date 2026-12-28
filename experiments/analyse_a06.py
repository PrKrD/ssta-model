"""Matched A06 sensitivities and operator-specific thresholds."""

import numpy as np
import xarray as xr
from a06 import MONTH, OBS, RAW, A, B, D, a03, check, read, st
from analyse_a04b import table
from analyse_a05 import partitions

from ssta_model.analysis import observation_uncertainty as u
from ssta_model.analysis.expanded_forcing import seasons


def main():
    grid, _, b, windows, q = a03.load()
    base, parts = partitions()
    cells = grid.cell.values
    v = np.load(D / "vertical.npz")
    np.testing.assert_array_equal(v["cell"], cells)

    def flat(ds, key):
        return ds[key].values.reshape(-1, 52200)[:, cells]

    with xr.open_dataset(OBS) as obs, xr.open_dataset(RAW) as orig:
        absolute = flat(obs, "theta_candidate")
        prim = flat(obs, "theta_prime_candidate")
        source = flat(orig, "source_temperature_prime")
        coverage = flat(orig, "model_active_overlap_fraction")[0]
        check(st.transform(absolute, "calendar"), prim, rtol=0, atol=1e-12)
    months = np.arange(180)
    edges = np.load(A / "links.npz")["edges"]
    alt = {k: st.transform(v[k], "calendar") for k in ["shallow", "coarse"]}
    alt["source"] = source
    result, diagnostics, links, noise, vertical = [], [], [], [], []

    def compare(
        period, group, method, o, m, w, labs, indices, full=False, archive=None
    ):
        for shift, labels in enumerate(labs):
            data = u.scales(o, m, w, labels, full)
            for metric, entry in data.items():
                for band, (x, y, c) in entry.items():
                    result.append(
                        dict(
                            period=period,
                            group=group,
                            method=method,
                            shift=shift,
                            cells=len(w),
                            n=len(o),
                            metric=metric,
                            band=band,
                            **u.required(x, y, c),
                        )
                    )
            if archive:
                ref = read(A / (archive + ".json"))["shift" if shift else "primary"]
                for k, metric in [
                    ("1", "local"),
                    ("2", "2"),
                    ("4", "4"),
                    ("8", "8"),
                    ("mean", "regional"),
                ]:
                    for i, name in enumerate(
                        [
                            "Argo",
                            {"B": "B0", "L": "L0", "modern": "L0"}.get(
                                period, "B_mean"
                            ),
                        ]
                    ):
                        z = ref[k]["fields"][name]
                        check(
                            data[metric]["all"][i], z["variance"][0], atol=1e-12, rtol=0
                        )
                        for band in data[metric].keys() - {"all"}:
                            check(
                                data[metric][band][i],
                                z["band"][band]["power"][0],
                                atol=2e-12,
                                rtol=2e-12,
                            )
        if method == "primary":
            op = u.temporal_response(indices, period.startswith("Q"))
            noise.extend(
                dict(period=period, group=group, **z)
                for z in u.noise_gain(op, labs[0], w)
            )

    def support(period, group, idx, w, labs, e, ix, o, m, archive):
        qcase = period.startswith("Q")
        wt = st.weights(w)
        compare(period, group, "primary", o, m, w, labs, ix, True, archive)
        for key, z in [("Argo", o), ("model", m)]:
            if archive:
                links.extend(
                    dict(period=period, group=group, field=key, **a)
                    for a in u.structure(z, base["lat"][idx], e, w)
                )
            for i, season in enumerate(["DJF", "MAM", "JJA", "SON", "all"]):
                sub = z[seasons(MONTH[ix]) == i] if i < 4 else z
                use = np.ones(len(ix), bool) if i == 4 else seasons(MONTH[ix]) == i
                a, bx = o[use], m[use]
                diagnostics.append(
                    dict(
                        period=period,
                        group=group,
                        field=key,
                        season=season,
                        cells=len(idx),
                        months=len(sub),
                        area=w.sum(),
                        H=base["H"][idx] @ wt,
                        north=wt @ (base["lat"][idx] > 0),
                        coverage=coverage[idx] @ wt,
                        instant=np.mean(((sub - (sub @ wt)[:, None]) ** 2) @ wt),
                        variance=st.moments(sub, wt)[0][0],
                        r=st.correlation(a, bx, wt),
                        rms=np.sqrt(((a - bx) ** 2).mean(0) @ wt),
                    )
                )
        for key, x in alt.items():
            value = x[np.ix_(ix, idx)]
            if qcase:
                value = st.transform(value, "calendar")
            compare(period, group, key, value, m, w, labs, ix, True)
            dif = value - o
            ab = (
                None
                if key == "source"
                else (v[key][np.ix_(ix, idx)] - absolute[np.ix_(ix, idx)])
            )
            for i, season in enumerate(["DJF", "MAM", "JJA", "SON", "all"]):
                use = seasons(MONTH[ix]) == i if i < 4 else np.ones(len(ix), bool)
                vertical.append(
                    dict(
                        period=period,
                        group=group,
                        method=key,
                        season=season,
                        n=len(idx),
                        rms=np.sqrt((dif[use] ** 2).mean(0) @ wt),
                        absolute=None
                        if ab is None
                        else np.sqrt((ab[use] ** 2).mean(0) @ wt),
                        strat=v["strat"][idx] @ wt,
                    )
                )

    def temporal(period, group, ix, o, m, w, labs):
        qcase = period.startswith("Q")
        if not qcase:
            compare(
                period,
                group,
                "refit",
                st.transform(o, "calendar"),
                st.transform(m, "calendar"),
                w,
                labs,
                ix,
                True,
            )
            ref = prim[48:].reshape(11, 12, -1).mean(0)
            compare(
                period,
                group,
                "climate08",
                prim[ix] - ref[ix % 12],
                m,
                w,
                labs,
                ix,
                True,
            )
        compare(
            period, group, "box3", u.smooth(o), u.smooth(m), w, labs, ix[1:-1], True
        )
        for k, sub in [
            ("first", slice(None, 60 if len(o) > 60 else 48)),
            ("last", slice(-60 if len(o) > 60 else -48, None)),
        ]:
            a, c = o[sub], m[sub]
            if qcase:
                a, c = [st.transform(z, "calendar") for z in (a, c)]
            compare(period, group, k, a, c, w, labs, ix[sub], True)
        for j in range(len(ix) // 12):
            keep = np.arange(len(ix)) // 12 != j
            a, c = o[keep], m[keep]
            if qcase:
                a, c = [st.transform(z, "calendar") for z in (a, c)]
            compare(period, group, "omit" + str(j), a, c, w, labs[:1], ix[keep])

    for name in ["Global", "H_lt50", "H_50_150", "H_ge150"]:
        ids = parts[name][0]
        sets = {"full": coverage[ids] >= 0.999999, "partial": coverage[ids] < 0.999999}
        if name != "Global":
            high = v["strat"][ids] >= np.median(v["strat"][ids])
            sets.update(stronger=high, weaker=~high)
        for tag, test in sets.items():
            idx = ids[test]
            e = st.subset(edges, idx, len(cells))
            labs = [
                [
                    st.partition(base["lat"][idx], base["lon"][idx], e, k, s)
                    for k in [1, 2, 4, 8]
                ]
                for s in [0, 1]
            ]
            parts[name + "_" + tag] = (idx, base["area"][idx], labs, e)
    maps = dict(
        lat=base["lat"],
        lon=base["lon"],
        H=base["H"],
        coverage=coverage,
        level_gain=v["level_gain"],
        levels=v["levels"],
    )
    for period, ix, fields, model, stem in [
        ("B", B, b, "B0", "B"),
        ("L", months, windows["Argo_full2004_2018"], "L0", "180"),
        ("modern", months[48:], windows["Argo_modern2008_2018"], "L0", "132"),
    ]:
        o, m = fields["Argo"], fields[model]
        check(o, prim[ix], rtol=0, atol=1e-12)
        for group, (idx, w, labs, e) in parts.items():
            if group == "Q90":
                continue
            archive = stem + "_" + group
            if not (A / (archive + ".json")).exists():
                archive = None
            if period == "modern" and not archive:
                continue
            support(period, group, idx, w, labs, e, ix, o[:, idx], m[:, idx], archive)
        temporal(period, "Global", ix, o, m, base["area"], parts["Global"][2])
        maps[period + "_gap"] = o.var(0) - m.var(0)
        maps[period + "_obs"] = o.var(0)
        maps[period + "_model"] = m.var(0)
        maps[period + "_coarse"] = np.sqrt(((alt["coarse"][ix] - o) ** 2).mean(0))
        print(period, flush=True)
    for name in ["Q120", "Q90"]:
        whole = name == "Q90"
        z = q.isel(cut=0)
        if whole:
            z = z.isel(cell=np.flatnonzero(q.complete.values))
        raw = a03.q.state_inputs(z, whole)
        idx = z.original_index.values
        w = z.area.values
        labs = [np.load(A / f"{name}_{s}.npz")["labels"] for s in (0, 1)]
        e = st.subset(edges, idx, len(cells))
        o, m = [st.transform(raw[k], "calendar") for k in ("Argo", "B_mean")]
        support(name, name, idx, w, labs, e, B, o, m, name)
        temporal(name, name, B, o, m, w, labs)
        for k in ["B0", "trapezoid", "E_mean", "ECCO"]:
            compare(
                name, name, k, o, st.transform(raw[k], "calendar"), w, labs, B, True
            )
        compare(
            name,
            name,
            "historical",
            z.Argo_long.values,
            raw["B_mean"],
            w,
            labs,
            B,
            True,
        )
    for name, rows in [
        ("moments", result),
        ("support", diagnostics),
        ("structure", links),
        ("gain", noise),
        ("sensitivity", vertical),
    ]:
        table(D / (name + ".csv"), rows)
    with (D / "maps.npz").open("xb") as f:
        np.savez(f, **maps)


if __name__ == "__main__":
    main()
