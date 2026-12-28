"""Saved endpoint factorial contrasts, not a new integration."""

from pathlib import Path

import numpy as np
from a09 import D, read
from analyse_a04b import table
from analyse_a08 import geometry
from baseline_a09 import fields, inputs
from observed_a09 import strata

from ssta_model.analysis import donor_work as dw
from ssta_model.analysis import spatial_temporal as st


def run():
    _, x, _, _, _, ok = inputs()
    w, v, groups, *_ = geometry()
    groups.update(strata(86400 * x["rate"], x["depth"])[0])
    groups.update(positive=ok, SouthernOcean=x["lat"] <= -45)
    p = Path("runs/a03/primary")
    edges = np.load(p / "links.npz")["edges"]
    models = {k: z.temperature_anomaly.values for k, z in fields().items()}
    models["Argo_A"] = x["layer"][49:109]
    model_rows = []
    pair_rows = []
    for group, i in groups.items():
        if i.sum() < 2:
            continue
        ww = w[i] / w[i].sum()
        idx = np.flatnonzero(i)
        e = st.subset(edges, idx, len(w))
        labels = [st.partition(x["lat"][i], x["lon"][i], e, 4, j) for j in [0, 1]]
        t = {k: y[:, i] for k, y in models.items()}
        obs = t["Argo_A"]
        t["deltaB"] = t["B1"] - t["B0"]
        t["deltaD"] = t["D1"] - t["D0"]
        t["interaction"] = t["deltaD"] - t["deltaB"]
        stats = {}
        for key, y in t.items():
            (local, regional, dep), _, deviation = st.moments(y, ww)
            sy = y.var(0)
            so = obs.var(0)
            a = sy - sy @ ww
            b = so - so @ ww
            pattern = dw.ratio((a * b) @ ww, np.sqrt((a * a @ ww) * (b * b @ ww)))
            row = dict(
                group=group,
                case=key,
                n=i.sum(),
                area=w[i].sum(),
                local=local,
                regional=regional,
                departure=dep,
                pattern=pattern,
                lag1=st.correlation(y[:-1], y[1:], ww),
                lag12=st.correlation(y[:-12], y[12:], ww),
                target=st.correlation(y, obs, ww),
                rmse=np.sqrt((y - obs).var(0) @ ww),
                **dw.bands(y, y, ww),
            )
            for j, ids in enumerate(labels):
                coarse, weight = st.aggregate(y, ww, ids)
                row["contrast" + str(j)] = (y - coarse[:, ids]).var(0) @ ww
                dw.same(row["contrast" + str(j)], local - coarse.var(0) @ weight)
            stats[key] = row
            model_rows.append(row)
        for prefix in ["B", "D"]:
            a, b = prefix + "0", prefix + "1"
            vd, c = dw.change(t[a], t[b], ww)
            row = dict(
                group=group,
                pair=prefix,
                delta_variance=vd,
                cov=c,
                interaction_variance=stats["interaction"]["local"],
                factorial_variance=stats["D1"]["local"]
                - stats["D0"]["local"]
                - stats["B1"]["local"]
                + stats["B0"]["local"],
            )
            for name in [
                "local",
                "regional",
                "departure",
                "fast",
                "middle",
                "contrast0",
                "contrast1",
                "lag1",
                "pattern",
                "target",
                "rmse",
            ]:
                y0, y1, ref = [stats[k][name] for k in [a, b, "Argo_A"]]
                row[name + "_change"] = y1 - y0
                row[name + "_remaining"] = ref - y1
                row[name + "_closure"] = dw.ratio(y1 - y0, ref - y0)
            row["relative"] = dw.ratio(row["local_change"], stats[a]["local"])
            row["structural"] = (
                min(
                    row["fast_closure"],
                    row["contrast0_closure"],
                    row["contrast1_closure"],
                )
                >= 0.2
                and row["pattern_change"] >= 0.1
                and row["lag1_change"] <= 0.02
            )
            pair_rows.append(row)
        if group == "Global":
            for key, ref in read(D / "baseline.json")["variance"].items():
                dw.same(stats[key]["local"], ref[group])
    table(D / "trajectories.csv", model_rows)
    table(D / "pairs.csv", pair_rows)
    rows = []
    for k in [0, 0.01, 1, 100]:
        for f in [0, 0.1, 1, 10, 100]:
            for label, b in [
                ("zero", 0),
                ("in_phase", 1),
                ("opposite", -1),
                ("quadrature", 1j),
            ]:
                y = dw.transfer(1, k, f, 1, b)
                cross = 2 * k * np.real(b)
                dw.same(
                    abs(y) ** 2,
                    (1 + k**2 * abs(b) ** 2 + cross) / ((1 + k) ** 2 + f**2),
                )
                rows.append(
                    dict(
                        exchange=k,
                        frequency=f,
                        donor=label,
                        power=abs(y) ** 2,
                        cross=cross,
                        phase=np.angle(y) if abs(y) > 0 else np.nan,
                    )
                )
    table(D / "transfer.csv", rows)


if __name__ == "__main__":
    run()
