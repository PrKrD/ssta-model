"""Blocked exchange, not autonomous forcing or prognostic skill."""

import csv
import sys

import numpy as np
from a07 import D, check
from analyse_a04b import table
from layer_a07 import OVER, inputs, seasons

from ssta_model.analysis import feedback_identification as f
from ssta_model.analysis.atmosphere_skill import fit
from ssta_model.analysis.atmosphere_targets import GAMMA, SCALE
from ssta_model.analysis.pressure_span import ALL, MONTH, scores
from ssta_model.analysis.spatial_temporal import aggregate


def main(bench):
    data = np.load(D / "matched.npz")
    base, _, groups, t = inputs()
    w = base["area"]
    source, results, memory, checks = [], [], [], []
    open_mask = data["open"]
    maps = {}
    scenarios = {}
    if not bench:
        with (D / "training.csv").open() as fp:
            for z in csv.DictReader(fp):
                scenarios.setdefault(int(z["fold"]), {})["lag" + z["k"]] = float(
                    z["gamma"]
                )
    for h in ["north", "south"]:
        ref = np.load(D.parent / "a05" / (h + "_pair") / (h + ".npz"))
        idx = ref["rows"]
        area = w[idx]
        labels = np.unique(base["labels"][2, idx], return_inverse=True)[1]

        def residual(x):
            return x - aggregate(x, area, labels)[0][:, labels]

        s = data["applied"][:, idx]
        q, e = ref["common"] * data["depth"][idx] / SCALE
        gram = np.load(D.parent / "a05b" / (h + ".npy"))
        for i in [0] if bench else [-1, 0, 1, 2, 3, 4]:
            tr, te = (ALL, ALL) if i < 0 else f.split(i)
            pc, _ = scores(gram, MONTH, tr, 24)
            if i < 0:
                prior = np.load(D.parent / "a05/pressure" / (h + ".npz"))["pc"][:, :24]
                check(pc * np.sign((pc * prior).sum(0)), prior, atol=1e-10, rtol=0)
            a, b, c = [f.anomaly(x, tr) for x in [s, q, e]]
            raw, ps = f.adjustment(pc, b, a, tr, GAMMA)
            ek = pc @ fit(pc, c, tr)
            if i < 0:
                for j, x in enumerate(pc.T):
                    memory.append(
                        dict(h=h, mode=j + 1, r=np.corrcoef(x[:-1], x[1:])[0, 1])
                    )
                maps[h + "_raw"] = raw.var(0)
                maps[h + "_delta"] = (GAMMA * ps).var(0)
                maps[h + "_cross"] = ((raw - raw.mean(0)) * (GAMMA * ps)).mean(0)
                maps[h + "_idx"] = idx
                for season, months in {
                    **seasons(h == "north"),
                    "early": None,
                    "late": None,
                }.items():
                    use = {"early": ALL[:344], "late": ALL[344:]}.get(
                        season,
                        ALL if months is None else ALL[np.isin(ALL % 12, months)],
                    )
                    for group in ["Global", "H_lt50", "H_50_150", "H_ge150"]:
                        take = np.flatnonzero(groups[group][idx])
                        if not len(take):
                            continue
                        values = f.source(
                            raw[np.ix_(use, take)],
                            GAMMA * ps[np.ix_(use, take)],
                            ek[np.ix_(use, take)],
                            area[take],
                        )
                        if months is not None:
                            values["lag_raw"] = values["lag_adj"] = None
                        source.append(
                            dict(
                                h=h,
                                fold=i,
                                scenario="fixed",
                                group=group,
                                window=season,
                                area=area[take].sum(),
                                n=len(use),
                                **values,
                            )
                        )
                for key, fields in [
                    ("contrast", [residual(x) for x in [raw, GAMMA * ps, ek]]),
                    ("realized", [b, GAMMA * a, c]),
                ]:
                    source.append(
                        dict(
                            h=h,
                            fold=i,
                            scenario="fixed",
                            group="Global",
                            window=key,
                            area=area.sum(),
                            n=len(te),
                            **f.source(*fields, area),
                        )
                    )
                continue
            obs_train = np.flatnonzero(np.isin(OVER, tr))
            obs_test = np.flatnonzero(np.isin(OVER, te))
            theta = f.anomaly(t[:, idx], obs_train) if len(obs_test) else None
            # Direct wet-area path avoids treating depth-scaled parent SST
            # as a surface observation when substituting measured layer theta.
            ds, dq = [f.anomaly(data[k][:, idx], tr) for k in ["s", "q"]]
            dr, dp = f.adjustment(pc, dq, ds, tr, GAMMA)
            for name, g in {"fixed": GAMMA, **scenarios.get(i, {})}.items():
                if name != "fixed":
                    check(
                        fit(pc, b + g * a, tr),
                        fit(pc, b, tr) + g * fit(pc, a, tr),
                        atol=1e-10,
                        rtol=1e-9,
                    )
                source.append(
                    dict(
                        h=h,
                        fold=i,
                        scenario=name,
                        group="Global",
                        window="held",
                        area=area.sum(),
                        n=len(te),
                        **f.source(raw[te], g * ps[te], ek[te], area),
                    )
                )
                for sample, ids in [
                    ("train", tr),
                    ("test", te),
                    ("direct_train", tr),
                    ("direct_test", te),
                    ("paired", OVER[obs_test]),
                ]:
                    if not len(ids):
                        continue
                    target, r, p, surface = (
                        (b, raw, ps, a)
                        if sample in ("train", "test")
                        else (dq, dr, dp, ds)
                    )
                    target = target[ids]
                    err = f.exchange(
                        target,
                        r[ids],
                        p[ids],
                        surface[ids],
                        g,
                        theta[obs_test] if sample == "paired" else None,
                    )
                    if sample in ("test", "paired"):
                        same_s = ((r[ids] - g * surface[ids] - target) ** 2).mean(0)
                    for key, use in [
                        ("Global", np.ones(len(idx), bool)),
                        ("open", open_mask[idx]),
                        *(
                            (k, groups[k][idx])
                            for k in ["H_lt50", "H_50_150", "H_ge150", "Q90"]
                        ),
                    ]:
                        if not use.any():
                            continue
                        u = area[use] / area[use].sum()
                        if sample in ("test", "paired"):
                            scale = (SCALE / base["H"][idx[use]]) ** 2
                            checks.append(
                                dict(
                                    h=h,
                                    fold=i,
                                    scenario=name,
                                    sample=sample,
                                    group=key,
                                    n=len(ids),
                                    area=area[use].sum(),
                                    current_s=same_s[use] @ u,
                                    **{
                                        "tendency_" + k: v[use] @ (u * scale)
                                        for k, v in dict(err, current_s=same_s).items()
                                    },
                                )
                            )
                        results.append(
                            dict(
                                h=h,
                                fold=i,
                                scenario=name,
                                gamma=g,
                                sample=sample,
                                group=key,
                                n=len(ids),
                                cells=use.sum(),
                                area=area[use].sum(),
                                baseline=(target[:, use] ** 2).mean(0) @ u,
                                **{k: v[use] @ u for k, v in err.items()},
                            )
                        )
            print(h, i, len(tr), len(te), len(obs_test), flush=True)
        if bench:
            return
    for name, rows in [("scores", results), ("source", source), ("pc", memory)]:
        path = D / (name + ".csv")
        if not path.exists():
            table(path, rows)
        else:
            with path.open() as fp:
                for old, new in zip(csv.DictReader(fp), rows, strict=True):
                    for k, v in new.items():
                        if isinstance(v, str) or v is None:
                            assert old[k] == (v or "")
                        else:
                            check(float(old[k]), v, rtol=1e-9, atol=1e-10)
    if not (D / "projection.npz").exists():
        with (D / "projection.npz").open("xb") as fp:
            np.savez(fp, **maps)
    else:
        with np.load(D / "projection.npz") as z:
            for k, v in maps.items():
                check(z[k], v, rtol=1e-9, atol=1e-10)
    table(D / "conditioning.csv", checks)


if __name__ == "__main__":
    main(sys.argv[1] == "bench")
