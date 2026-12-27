"""Genuine patch substep refinement and paired A04a screening tables."""

import argparse
import csv
import json
from pathlib import Path

from a04a import BASE, save

from ssta_model.analysis import attenuation as a
from ssta_model.core.advection_acceleration import load_kernel
from ssta_model.data.prepare import checksum


def changes(coarse, fine, metric):
    diff = fine[metric] - coarse[metric]
    scale = abs(fine[metric])
    for row in [coarse, fine]:
        if row.get("physical", 1) <= 1e-12 or row.get("retention", 1) <= 1e-12:
            return diff, None
        if (
            metric.startswith("final_")
            and row[metric.replace("final_", "exact_")] <= 1e-12
        ):
            return diff, None
    return diff, diff / scale if min(scale, abs(coarse[metric])) > 1e-12 else None


def screen(series, metrics, dxs, levels, common):
    for dx in dxs:
        for h1, h2 in zip(levels, levels[1:]):
            old, new = series[dx, h1], series[dx, h2]
            refined = (not old["calls"] or new["dt"] < old["dt"]) and (
                not old["solves"] or new["cn_s"] < old["cn_s"]
            )
            for metric in metrics:
                diff, rel = changes(old, new, metric)
                yield dict(
                    kind="time",
                    dx=dx,
                    h=h2,
                    metric=metric,
                    delta=diff,
                    relative=rel,
                    refined=refined,
                    passed=bool(refined and rel is not None and abs(rel) < 0.01),
                )
    for coarse, fine in zip(dxs, dxs[1:]):
        h = levels[-1]
        for metric in metrics:
            x, y = series[coarse, h], series[fine, h]
            diff, rel = changes(x, y, metric)
            good = True
            for z in [x, y]:
                other = series[z["dx"], levels[-2]]
                change = changes(other, z, metric)[1]
                good &= (
                    (not z["calls"] or z["dt"] < other["dt"])
                    and (not z["solves"] or z["cn_s"] < other["cn_s"])
                    and change is not None
                    and abs(change) < 0.01
                )
                if metric in common:
                    good &= (
                        z[
                            metric.replace("final", "exact")
                            if metric != "common"
                            else "common_exact"
                        ]
                        > 1e-12
                    )
            yield dict(
                kind="space",
                dx=coarse,
                h=h,
                metric=metric,
                delta=diff,
                relative=rel,
                refined=good,
                passed=None,
                flag=(
                    abs(rel) > 0.10
                    if good and rel is not None and metric in common
                    else None
                ),
            )


def main(output):
    root = BASE / "verified"
    for k, v in json.loads((root / "receipt.json").read_bytes())["files"].items():
        assert checksum(Path(k)) == v
    out = BASE / output
    out.mkdir()
    kernel, build = load_kernel(BASE / "build")
    assert (
        build["implementation"]
        == json.loads((BASE / "build.json").read_bytes())["implementation"]
    )
    rows = []
    for name in ["smooth", "narrow"]:
        for k in [0, 1000]:
            for dx in [40, 20, 10]:
                rows.append(a.patch(name, dx, dx, 0.08, 0.06, k, 1.5, kernel)[0])
    save(out / "extra.json", rows)
    rows.extend(
        json.loads(s) for s in (root / "patches.jsonl").read_text().splitlines()
    )
    table = []
    for name in ["smooth", "narrow"]:
        for k in [0, 1000]:
            seq = {
                (r["dx"], r["h"]): r
                for r in rows
                if r["name"] == name
                and r["kappa"] == k
                and r["dx"] == r["dy"]
                and r["u"] == 0.08
            }
            table.extend(
                dict(case=name, kappa=k, u=0.08, **r)
                for r in screen(
                    seq,
                    ["common", "variance", "gradient", "rms"],
                    [40, 20, 10],
                    [12, 6, 3, 1.5],
                    ["common"],
                )
            )
    modes = [json.loads(s) for s in (root / "modes.jsonl").read_text().splitlines()]
    # Refine short-wave failures and the finest-grid combined RMS checks;
    # keep the matched 3-hour spatial screen separate.
    further = [
        a.mode(dx, w, u, 30, k, 1.5, kernel)
        for dx in [10, 20]
        for w in [80, 160, 320, 640, 1280, 2560]
        for u, k in [(0.1, 0), (0, 1000), (0.1, 1000)]
        if (dx == 20 and w == 80) or (dx == 10 and k and (u or w == 80))
    ]
    save(out / "further.json", further)
    modes.extend(further)
    for w in [80, 160, 320, 640, 1280, 2560]:
        for u, k in [(0.1, 0), (0, 1000), (0.1, 1000)]:
            seq = {
                (r["dx"], r["h"]): r
                for r in modes
                if r["days"] == 30
                and r["wave"] == w
                and r["kappa"] == k
                and r["u"] == u
                and r["order"] == "ABA"
                and not r["stress"]
            }
            common = ["final_80", "final_160", "final_320", "final_640"]
            table.extend(
                dict(case=w, kappa=k, u=u, **r)
                for r in screen(
                    seq,
                    ["retention", "fundamental", "gradient", "rms", *common],
                    sorted({d for d, h in seq}, reverse=True),
                    [12, 6, 3],
                    common,
                )
            )
            for dx in [10, 20]:
                if (dx, 1.5) in seq:
                    table.extend(
                        dict(case=w, kappa=k, u=u, **r)
                        for r in screen(
                            seq,
                            ["retention", "fundamental", "gradient", "rms", *common],
                            [dx],
                            [3, 1.5],
                            common,
                        )
                    )
    with (out / "changes.csv").open("x") as out_file:
        writer = csv.DictWriter(out_file, fieldnames=[*table[0], "flag"])
        writer.writeheader()
        writer.writerows(table)


if __name__ == "__main__":
    parser = argparse.ArgumentParser()
    parser.add_argument("output")
    name = parser.parse_args().output
    if not name.isidentifier() or not __debug__:
        raise ValueError("Use a fresh simple name with assertions enabled")
    main(name)
