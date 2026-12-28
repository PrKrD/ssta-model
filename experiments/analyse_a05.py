"""A05: separate blocked pressure skill from joint heating compression."""

import argparse
import resource
import time
from pathlib import Path

import numpy as np
from a05 import BASE, audit, checksum, p, verified
from analyse_a04b import table

from ssta_model.analysis import atmosphere_skill as sk
from ssta_model.analysis import atmosphere_targets as target
from ssta_model.analysis import pressure_span as span
from ssta_model.analysis.expanded_forcing import seasons
from ssta_model.analysis.pressure_span import ALL, FOLD, MONTH, K, check
from ssta_model.analysis.spatial_temporal import subset

A = Path("runs/a03/primary")
HEMI = ["north", "south"]
MAIN = ["raw", "P24", "P72", "F72"]
REG = [
    "Global",
    "North",
    "South",
    "H_lt50",
    "H_50_150",
    "H_ge150",
    "Gulf_Stream",
    "Extension",
    "Kuroshio",
    "Agulhas",
    "fully_supported_interior",
    "Q90",
]


def partitions():
    base = np.load(A / "B_Global_0.npz")
    index = {
        (a, b): i for i, (a, b) in enumerate(zip(base["lat"], base["lon"], strict=True))
    }
    edges = np.load(A / "links.npz")["edges"]
    parts = {}
    for key in REG:
        name = key if key == "Q90" else "B_" + key
        z = [dict(np.load(A / f"{name}_{i}.npz")) for i in [0, 1]]
        ids = np.array(
            [index[pair] for pair in zip(z[0]["lat"], z[0]["lon"], strict=True)]
        )
        for a in z:
            for label in ("lat", "lon", "area"):
                check(a[label], base[label][ids], rtol=1e-12)
        parts[key] = (
            ids,
            z[0]["area"],
            [a["labels"] for a in z],
            subset(edges, ids, len(index)),
        )
    return base, parts


def diagnostics(out, ds, pc, base):
    pres = []
    native = []
    for h in HEMI:
        b = pc[h]
        z = ds[h]
        eig = b["eigen"]
        for i, k in enumerate(K, 1):
            s = b["stats"]
            for key, sel in [
                ("all", ALL),
                *[(f"season{j}", ALL[seasons(MONTH) == j]) for j in range(4)],
                *[(f"block{j}", ALL[FOLD == j]) for j in range(5)],
            ]:
                t = s[:, sel].sum(1)
                pres.append(
                    dict(
                        h=h,
                        k=k,
                        window=key,
                        cumulative=eig[:k].sum() / eig.sum(),
                        increment=eig[K[i - 2] if i > 1 else 0 : k].sum() / eig.sum(),
                        skill=1 - t[i, 2] / t[0, 0],
                        extreme=t[i, 3] / t[0, 3],
                        east=t[i, 4] / t[0, 4],
                        stability_min=b["stability"][:, i - 1].min(),
                        condition=np.sqrt(eig[0] / eig[k - 1]),
                        rank=b["rank"].item(),
                    )
                )
        maps = z["native_maps"]
        area = z["area"]
        depth = z["depth"]
        heat = z["heat"]
        for j, name in enumerate(MAIN):
            for mask, sel in [
                ("all", depth > 0),
                ("lt50", depth < 50),
                ("mid", (depth >= 50) & (depth < 150)),
                ("deep", depth >= 150),
            ]:
                w = area[sel]
                for unit, v in zip(["K/day", "W/m2"], maps[j], strict=True):
                    a, e, total = v[:, sel] @ (w / w.sum())
                    native.append(
                        dict(
                            h=h,
                            field=name,
                            group=mask,
                            unit=unit,
                            area=w.sum(),
                            A=a,
                            E=e,
                            total=total,
                            cov=(total - a - e) / 2,
                            heat_sd_W=heat[j].sum(0).std() if mask == "all" else None,
                        )
                    )
    table(out / "predictor.csv", pres)
    table(out / "native.csv", native)


def validation(out, ds, pc, parts, truth):
    rows = []
    maps = {}
    for ch in ["A", "E", "sum", "thermal"]:
        errors = np.zeros((5, 6, 6, truth.shape[-1]))
        for h, z in ds.items():
            idx = z["rows"]
            if ch == "thermal":
                for k, j in [(24, 0), (72, 1)]:
                    errors[:, K.index(k), 2, idx] = z["cv_base"]
                    errors[:, K.index(k), 3, idx] = z["cv_errors"][:, j]
                continue
            y = truth[:, :, idx]
            for i, k, sums in sk.blocked(
                y.sum(0) if ch == "sum" else y[int(ch == "E")], pc[h]["folds"]
            ):
                errors[i, K.index(k)][:, idx] = sums
        for region, (ids, w, _, _) in parts.items():
            q = errors[:, :, :, ids] @ (w / w.sum())
            for j, k in enumerate(K):
                if ch == "thermal" and k not in [24, 72]:
                    continue
                for fold, z in enumerate([*q[:, j], q[:, j].sum(0)]):
                    train, tr, test, te, power, cov = z
                    if ch != "thermal":
                        check(test, power + te + 2 * cov, atol=1e-10, rtol=1e-10)
                    rows.append(
                        dict(
                            channel=ch,
                            region=region,
                            fold=fold,
                            k=k,
                            training=1 - tr / train if train else None,
                            held=1 - te / test,
                            baseline=test,
                            error=te,
                            power=power if train else None,
                            cov=cov if train else None,
                        )
                    )
        if ch == "sum":
            z = errors.sum(0)
            maps["held"] = 1 - z[:, 3] / z[:, 2]
            maps["held_mse"] = z[:, 3] / 574
        print("CV", ch, flush=True)
    table(out / "validation.csv", rows)
    return maps


def analysis(out, ds, pc, base, parts):
    truth = np.zeros((2, 574, 22052))
    for h, z in ds.items():
        truth[:, :, z["rows"]] = z["common"]
    maps = validation(out, ds, pc, parts, truth)
    rows = []
    stats = []
    seasonal = []
    window = []
    spatial = []
    annual = sum(
        np.load(BASE.parent / f"a04b/fixed/{h}_maps.npz")["sources"] for h in HEMI
    )

    def record(name, ch, x, ref, regions, both=True):
        for key in regions:
            idx, w, labels, edges = parts[key]
            y = x[:, idx]
            r = ref[:, idx]
            score = sk.skill(r, y, w)
            spatial.append(
                dict(
                    name=name,
                    ch=ch,
                    region=key,
                    **score,
                    **sk.gradients(y, w, base["lat"][idx], edges),
                )
            )
            for shift in range(2 if both else 1):
                for scale, values in sk.hierarchy(y, w, labels[shift], not shift):
                    rows.append(
                        dict(
                            name=name,
                            ch=ch,
                            region=key,
                            shift=shift,
                            scale=scale,
                            **values,
                        )
                    )
            if ch == "sum" and name in MAIN:
                for label, ii in [
                    ("B", target.OVER),
                    (
                        "L",
                        ALL[
                            (MONTH >= np.datetime64("2004-01"))
                            & (MONTH < np.datetime64("2019-01"))
                        ],
                    ),
                ]:
                    for scale, values in sk.hierarchy(y[ii], w, labels[0], True):
                        window.append(
                            dict(
                                window=label,
                                name=name,
                                region=key,
                                scale=scale,
                                **values,
                            )
                        )

    def field(name):
        if name == "raw":
            return truth
        pred = np.zeros_like(truth)
        for h, z in ds.items():
            ids = z["rows"]
            if name == "F72":
                pred[:, :, ids] = z["fc"] @ z["fcommon"]
            else:
                x = pc[h]["pc"][:, : int(name[1:])]
                pred[:, :, ids] = x @ (x.T @ truth[:, :, ids] / 573)
        return pred

    total = truth.sum(0)
    for name in ["raw", *[f"P{k}" for k in K], "F72", "R24", "R72", "RF72", "added"]:
        if name == "added":
            y = field("P72") - field("P24")
        elif name.startswith("R"):
            y = truth - field("P" + name[1:] if name[1].isdigit() else "F72")
        else:
            y = field(name)
        if name == "P24":
            check(y[:, target.OVER].transpose(1, 0, 2), annual, atol=3e-14, rtol=2e-12)
        if name.startswith("P"):
            for h, z in ds.items():
                idx = z["rows"]
                check(
                    pc[h]["pc"][:, : int(name[1:])].T
                    @ (truth[:, :, idx] - y[:, :, idx])
                    / 573,
                    0,
                    atol=1e-10,
                )
        full = name in MAIN + ["R24", "R72", "added"]
        regions = REG if full else ["Global"]
        for key in regions:
            idx, w, _, _ = parts[key]
            pair = y[:, :, idx]
            stats.append(dict(name=name, region=key, **sk.channel_stats(pair, w)))
            for i, label in enumerate(["DJF", "MAM", "JJA", "SON"]):
                seasonal.append(
                    dict(
                        name=name,
                        region=key,
                        season=label,
                        **sk.channel_stats(pair[:, seasons(MONTH) == i], w),
                    )
                )
        del pair
        for j, ch in enumerate(["A", "E"]):
            record(name, ch, y[j], truth[j], regions, False)
        combined = y.sum(0)
        record(name, "sum", combined, total, regions)
        if name in MAIN:
            factor = base["H"] / target.SCALE
            record(
                name,
                "equivalent_flux",
                combined * factor,
                total * factor,
                ["Global", "H_lt50", "H_50_150", "H_ge150", "Q90"],
                False,
            )
        maps[name] = combined.var(0)
        if name in MAIN:
            maps[name + "_A"] = y[0].var(0)
            maps[name + "_E"] = y[1].var(0)
            maps[name + "_mse"] = ((combined - total) ** 2).mean(0)
        print("spatial", name, flush=True)
        del y, combined
    for ch in ("A", "E", "sum"):
        for region in REG:

            def power(name, ch=ch, region=region):
                return next(
                    r["power"]
                    for r in spatial
                    if (r["name"], r["region"], r["ch"]) == (name, region, ch)
                )

            check(power("R24"), power("added") + power("R72"), rtol=1e-10, atol=1e-12)
            check(power("raw"), power("P24") + power("R24"), rtol=1e-10, atol=1e-12)
    del total
    for i, name in enumerate(MAIN):
        val = np.zeros((574, 22052))
        for z in ds.values():
            val[:, z["rows"]] = z["filtered"][i]
        if not i:
            raw = val
        record(name, "thermal", val, raw, REG)
        maps[name + "_thermal"] = val.var(0)
        if i:
            record("R" + name.removeprefix("P"), "thermal", raw - val, raw, REG, False)
    for file, items in [
        ("scales", rows),
        ("channels", stats),
        ("seasonal", seasonal),
        ("windows", window),
        ("spatial", spatial),
    ]:
        table(out / (file + ".csv"), items)
    np.savez(out / "maps.npz", **maps)


if __name__ == "__main__":
    parser = argparse.ArgumentParser()
    parser.add_argument("stage")
    arg = parser.parse_args().stage
    assert arg.isidentifier() and __debug__
    start = time.perf_counter()
    verified()
    audit(BASE / "pressure", span)
    for h in HEMI:
        audit(BASE / (h + "_pair"), target)
    out = BASE / arg
    out.mkdir()
    ds = {h: np.load(BASE / (h + "_pair") / (h + ".npz")) for h in HEMI}
    pc = {h: dict(np.load(BASE / "pressure" / (h + ".npz"))) for h in HEMI}
    base, parts = partitions()
    diagnostics(out, ds, pc, base)
    analysis(out, ds, pc, base, parts)
    p.save(
        out / "receipt.json",
        dict(
            seconds=time.perf_counter() - start,
            peak=resource.getrusage(resource.RUSAGE_SELF).ru_maxrss,
            files={str(f): checksum(f) for f in out.iterdir()},
            source=checksum(Path(sk.__file__)),
            driver=checksum(Path(__file__)),
        ),
    )
