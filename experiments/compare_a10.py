"""Refit exact Q calendars on intact pairs and compare joint block draws."""

import sys

import numpy as np
from a10 import D, Q, em, read, save
from analyse_a04b import table
from baseline_a10 import ec, er, es, inputs

from ssta_model.analysis import ecco_pairing as ep


def detail(meta, x, j, physical, w):
    b = meta["case"] == "B0"
    labels = em.FIELDS + ["calendar"] if b else er.HEAT + ["moving_volume", "calendar"]
    if meta["case"].startswith("paired"):
        labels = labels[:8] + ["calendar"]
        labels[1] = "lower_advection"
        labels[5] = "nonshortwave_plus_top"
    mid = ep.midpoint(x)

    def mean(v):
        return w @ v.mean(0)

    den = mean(ec.DT[:, None] / 86400 * mid**2)
    ini = mean(ec.DT[:, None] / 86400 * es.centre(x[:-1]) ** 2)

    def terms(values):
        for k, v in zip(labels, np.moveaxis(values, -1, 0)):
            yield k, v
        if not b:
            yield "vertical_diffusion", values[..., 3] + values[..., 4]
        o, s, _ = ep.groups(values, b)
        yield "ocean", o
        yield "surface", s
        yield "total", values.sum(-1)

    raw = dict(terms(physical))
    for k, v in terms(j):
        a = mid * v
        start = mean(x[:-1] * v)
        own = mean(v * v) / 2
        cross = mean(v * (np.diff(x, axis=0) - v)) / 2
        es.gate(mean(a), start + own + cross, 1)
        pos = mean(a.clip(min=0))
        neg = mean(a.clip(max=0))
        cov = w @ es.cov(x[:-1], v)
        yield dict(
            **meta,
            term=k,
            physical=np.sqrt(mean(raw[k] ** 2)) if k in raw else None,
            rms=np.sqrt(mean(v * v)),
            positive=pos,
            negative=neg,
            absolute=pos - neg,
            net=mean(a),
            rate=mean(a) / den,
            positive_rate=pos / den,
            negative_rate=neg / den,
            start_cov=cov,
            start=start,
            slope=cov / ini,
            own=own,
            cross=cross,
            **{
                season: mean(a[np.isin((ec.ALL + 1) % 12 + 1, g)])
                for season, g in es.SEASONS.items()
            },
        )


def run(bench):
    native, m = inputs()
    points = []
    components = []
    draws = []
    ranges = []
    times = []
    maps = {}
    shifts = []
    old = read(Q / "process.json")
    samples = list(ep.samples())
    if bench:
        samples = samples[:6]
    for cutno, cut in enumerate(er.CUTS[:1] if bench else er.CUTS):
        z = np.load(D / (cut + ".npz"))
        for support in ["Q120"] if bench else ["native", "Q120", "Q90"]:
            nat = support == "native"
            sel = (
                np.flatnonzero(m.complete.values)
                if support == "Q90"
                else np.arange(120)
            )
            area = native.area.values if nat else m.area.values[sel]
            a = area / area.sum()
            reg = a * native.reference_h.values[cutno] if nat else a
            reg = reg / reg.sum()
            op = np.eye(195) if nat else m.ecco_map.values[cutno, sel]

            def project(v):
                return np.einsum("cn,tn...->tc...", op, v)

            cases = {} if nat else {"B0": (m.B0.values[:, sel], m.B0_I.values[:, sel])}
            for c in [0, 10]:
                for kind in ["raw", "paired"]:
                    cases[kind + str(c)] = (
                        project(z["state" + str(c)]),
                        project(z[kind + str(c)]),
                    )

            def evaluate(idx, equal, fit_idx, mode):
                rows = {}
                full = mode == "all"
                for key, (state, inc) in cases.items():
                    x, j = ep.fit(state, inc, ec.DT, fit_idx, equal)
                    if key == "raw0":
                        base = x, j
                    if key == "paired0":
                        ref = x, j
                    if key != "B0":
                        es.gate(x, base[0], 1)
                        es.gate(j[..., -1], base[1][..., -1], 1)
                    if key == "paired10":
                        error = es.gate(j, ref[1], abs(ref[1]))
                        shifts.append(error)
                    for scale, w in [("local", a), ("regional", np.ones(1))]:

                        def reduce(v):
                            return (
                                v
                                if scale == "local"
                                else np.einsum("tc...,c->t...", v, reg)[:, None]
                            )

                        y, v = reduce(x), reduce(j)
                        meta = dict(
                            cut=cut,
                            support=support,
                            equal=equal,
                            scale=scale,
                            case=key,
                            mode=mode,
                        )
                        r = ep.metrics(y, v, w, ec.DT, idx, key == "B0", full)
                        matrix = r.pop("matrix", None)
                        rows[key, scale] = r
                        if full:
                            components.extend(detail(meta, y, v, reduce(inc), w))
                            tag = "_".join(str(s) for s in meta.values())
                            maps[tag + "_cov"] = matrix
                            work = ep.midpoint(y)[..., None] * v
                            maps[tag + "_work"] = work.mean(0)
                            maps[tag + "_series"] = np.einsum("tcp,c->tp", work, w)
                            corr = (
                                ep.groups(v, key == "B0")[2] * ep.midpoint(y)[..., None]
                            )
                            for t in ec.ALL:
                                times.append(
                                    dict(
                                        **meta,
                                        index=t,
                                        year=2008 + t // 12,
                                        phase=t % 12,
                                        month=str(er.DATES[t])[:7],
                                        signed=w @ corr[t].sum(-1),
                                        bound=w @ abs(corr[t]).sum(-1),
                                        calendar=w @ corr[t, :, -1],
                                        residual=w @ corr[t, :, 0],
                                        move=w @ corr[t, :, 1]
                                        if key.startswith("raw")
                                        else 0,
                                    )
                                )
                            if (
                                not nat
                                and key in ["B0", "raw0"]
                                and (not equal or (cutno == 0 and support == "Q120"))
                            ):
                                original = old[
                                    "equal"
                                    if equal
                                    else cut + ("_whole" if support == "Q90" else "")
                                ]["B0" if key == "B0" else "ECCO"][scale]
                                es.gate(r["bound"], original["correction_bound"], 1)
                                for term in ["ocean", "surface"]:
                                    k = original["labels"].index(term)
                                    for field, name in [
                                        ("positive", "positive"),
                                        ("negative", "negative"),
                                        ("net", "signed"),
                                        ("slope", "start_rate"),
                                    ]:
                                        es.gate(
                                            r[term + "_" + field], original[name][k], 1
                                        )
                        if mode.startswith("omit") or full:
                            points.append(dict(**meta, **r))
                        if key == "paired10":
                            prev = rows["paired0", scale]
                            for name, value in r.items():
                                if np.isnan(value) and np.isnan(prev[name]):
                                    continue
                                shifts.append(
                                    es.gate(value, prev[name], abs(prev[name]))
                                )
                return rows

            for equal in [False] if bench else [False, True]:
                evaluate(ec.ALL, equal, ec.ALL, "all")
                if nat:
                    continue
                for omit in range(5):
                    idx = ec.ALL[ec.ALL // 12 != omit]
                    evaluate(idx, equal, idx, "omit" + str(omit))
                for fixed in (
                    [False, True]
                    if cutno == 0 and support == "Q120" and not equal and not bench
                    else [False]
                ):
                    sets = {}
                    for idx, n1, n2 in samples:
                        rows = evaluate(
                            idx,
                            equal,
                            ec.ALL if fixed else idx,
                            "fixed" if fixed else "refit",
                        )
                        for (key, scale), row in rows.items():
                            if key == "B0":
                                continue
                            base = rows["B0", scale]
                            diff = ep.differences(row, base)
                            record = {
                                **diff,
                                **{
                                    prefix + k: v
                                    for prefix, data in [("E_", row), ("B_", base)]
                                    for k, v in data.items()
                                },
                            }
                            sets.setdefault((key, scale), []).append(record)
                            draws.append(
                                dict(
                                    cut=cut,
                                    support=support,
                                    equal=equal,
                                    fixed=fixed,
                                    case=key,
                                    scale=scale,
                                    years="".join(map(str, idx[::12] // 12)),
                                    one=n1,
                                    two=n2,
                                    **record,
                                )
                            )
                    if bench:
                        continue
                    for (key, scale), records in sets.items():
                        for width in [1, 2]:
                            mult = [s[width] for s in samples]
                            assert sum(mult) == (3125 if width == 1 else 125)
                            vals = np.repeat(
                                [list(r.values()) for r in records], mult, axis=0
                            )
                            bounds = np.nanpercentile(vals, [2.5, 97.5], axis=0)
                            for k, metric in enumerate(records[0]):
                                lo, hi = bounds[:, k]
                                valid = np.isfinite(vals[:, k]).sum()
                                ranges.append(
                                    dict(
                                        cut=cut,
                                        support=support,
                                        equal=equal,
                                        fixed=fixed,
                                        case=key,
                                        scale=scale,
                                        width=width,
                                        metric=metric,
                                        lo=lo,
                                        hi=hi,
                                        valid=valid,
                                    )
                                )
                                if (
                                    key == "raw0"
                                    and not cutno
                                    and not equal
                                    and not fixed
                                    and metric
                                    in [
                                        "margin_ocean_positive",
                                        "margin_ocean_negative_rate",
                                        "margin_ocean_net",
                                        "margin_ocean_net_rate",
                                    ]
                                ):
                                    es.gate(
                                        bounds[:, k],
                                        original_blocks[support][str(width)][scale][
                                            metric
                                        ]["bounds"],
                                        1,
                                    )
                print(cut, support, equal, len(draws), max(shifts))
    if bench:
        return
    for name, rows in [
        ("points", points),
        ("components", components),
        ("draws", draws),
        ("ranges", ranges),
        ("corrections", times),
    ]:
        table(D / (name + ".csv"), rows)
    with (D / "distribution.npz").open("xb") as f:
        np.savez_compressed(f, **maps)
    save(
        D / "matrix.json",
        dict(
            max_scaled=max(shifts),
            checks=len(shifts),
            draw_rows=len(draws),
            distinct=len(samples),
        ),
    )


if __name__ == "__main__":
    original_blocks = {
        k: read(Q / file)
        for k, file in [("Q120", "blocks.json"), ("Q90", "whole_blocks.json")]
    }
    run(sys.argv[1] == "bench")
