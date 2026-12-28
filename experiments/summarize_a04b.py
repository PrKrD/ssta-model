"""Aggregate linked time blocks; never infer sampling precision from face counts."""

import numpy as np
from a04b import BASE
from analyse_a04b import table

from ssta_model.analysis import connectivity_pair as p

HEMIS = ["north", "south"]
FIX = BASE / "fixed"


def main():
    out = BASE / "summary"
    out.mkdir()
    inventory = {h: p.read(FIX / f"{h}_inventory.json")["groups"] for h in HEMIS}
    monthly = {h: p.read(FIX / f"{h}_monthly.json") for h in HEMIS}
    times = np.arange(60)
    windows = {"all": times, "developed": times[12:]}
    for j in range(5):
        windows[f"year{j + 1}"] = times[times // 12 == j]
        windows[f"omit{j + 1}"] = times[times // 12 != j]
    for j, name in enumerate(["DJF", "MAM", "JJA", "SON"]):
        windows[name] = times[(times + 2) % 12 // 3 == j]
    rows = []
    for hemi in ["both", *HEMIS]:
        hs = HEMIS if hemi == "both" else [hemi]
        for k in sorted(set().union(*(inventory[h] for h in hs))):
            selected = [h for h in hs if k in inventory[h]]
            groups = [inventory[h][k] for h in selected]
            metrics = {
                key: np.sum(
                    [[r["groups"][k][key] for r in monthly[h]] for h in selected],
                    axis=0,
                )
                for key in monthly[selected[0]][0]["groups"][k]
            }
            for name, idx in windows.items():
                z = dict(hemisphere=hemi, region=k, window=name)
                for key in ["count", "eligible", "flux", "area", "volume", "cells"]:
                    if key in groups[0]:
                        z[key] = sum(g[key] for g in groups)
                for key, x in metrics.items():
                    value = x[idx].mean(0)
                    if x.ndim == 2:
                        for suffix, y in zip(
                            ["", "_pos", "_neg", "_abs"], value, strict=True
                        ):
                            z[key + suffix] = y
                    else:
                        z[key] = value
                if z["count"] and z["flux"]:
                    z.update(
                        fraction=z["limited"] / z["count"],
                        weighted=z["flux_limited"] / z["flux"],
                        trace_K=z["flux_trace"] / z["flux"],
                        grad=np.sqrt(z["gradient2"] / z["flux"]),
                    )
                if abs(z.get("diffusion", 0)) > 1e-12:
                    z["ratio"] = z["mc"] / z["diffusion"]
                if z.get("E", 0) > 1e-12:
                    z["per_day"] = 86400 * z["mc"] / z["E"]
                rows.append(z)
    table(out / "rates.csv", rows)
    dense = []
    for m in ["2008-02", "2009-02"]:
        for h in ["both", *HEMIS]:
            records = [
                p.read(BASE / "dense" / f"{j}_{m}.json")
                for j in (HEMIS if h == "both" else [h])
            ]
            all_rows = sum(records, [])
            row = dict(
                month=m, hemisphere=h, intervals=len(all_rows), days=len(records[0]) / 2
            )
            for k in all_rows[0]:
                if k not in ["dt", "offset", "relative", "linear", "cfl"]:
                    row[k] = sum(x[k] for x in all_rows)
            for k in ["relative", "linear", "cfl"]:
                row[k] = max(x[k] for x in all_rows)
            row["ratio"] = row["mc"] / row["diffusion"]
            dense.append(row)
    table(out / "dense.csv", dense)
    spatial = []
    for h in HEMIS:
        with (
            np.load(FIX / f"{h}_maps.npz") as data,
            np.load(FIX / f"{h}_geometry.npz") as geo,
        ):
            freq = data["frequency"]
            gross = data["magnitude"]
            speed = geo["speed"]
            flux = geo["abs_flux"]
            for name, mask in [
                ("all", freq >= 0),
                ("persistent", freq >= 45),
                ("intermittent", (freq > 0) & (freq < 45)),
                ("never", freq == 0),
                ("fast", speed >= 0.05),
                ("top10", gross >= np.quantile(gross, 0.9)),
                ("4to16", (geo["spacing"] >= 20000) & (geo["spacing"] <= 80000)),
                (
                    "fast4to16",
                    (geo["spacing"] >= 20000)
                    & (geo["spacing"] <= 80000)
                    & (speed >= 0.05),
                ),
            ]:
                spatial.append(
                    dict(
                        hemisphere=h,
                        mask=name,
                        count=mask.sum(),
                        flux=flux[mask].sum(),
                        limited=(freq[mask] / 60) @ flux[mask],
                        absolute=gross[mask].sum(),
                        net=data["work"][mask].sum(),
                    )
                )
    table(out / "persistence.csv", spatial)


if __name__ == "__main__":
    main()
