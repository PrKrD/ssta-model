"""Measure reference sensitivity, correction concentration and decision margins."""

import csv

import numpy as np
from a10 import D, read, save
from analyse_a04b import table
from baseline_a10 import ec, er, es, inputs

from ssta_model.analysis import ecco_pairing as ep


def rows(file, **kw):
    with (D / (file + ".csv")).open() as f:
        return [
            r for r in csv.DictReader(f) if all(r[k] == str(v) for k, v in kw.items())
        ]


def run():
    native, m = inputs()
    records = []
    for i, cut in enumerate(er.CUTS):
        n = native.isel(cut=i)
        z = np.load(D / (cut + ".npz"))
        for c in ["0", "10"]:
            for key, inc in [
                (z["content" + c], z["heat" + c]),
                (n.h.values, z["volume" + c]),
            ]:
                for eq in [False, True]:
                    state, j = ep.fit(
                        key, inc * ec.DT[:, None, None], ec.DT, ec.ALL, eq
                    )
                    mapped = state @ m.ecco_area.values.T
                    v = np.einsum("cn,tnp->tcp", m.ecco_area.values, j)
                    es.gate(np.diff(mapped, axis=0), v.sum(-1), abs(v).sum(-1))
        for support in ["native", "Q120", "Q90"]:
            ids = (
                np.arange(120)
                if support == "Q120"
                else np.flatnonzero(m.complete.values)
            )
            op = np.eye(195) if support == "native" else m.ecco_map.values[i, ids]
            a = n.area.values if support == "native" else m.area.values[ids]
            a = a / a.sum()
            reg = a * n.reference_h.values if support == "native" else a
            reg = reg / reg.sum()

            def project(v):
                return np.einsum("cn,tn...->tc...", op, v)

            def terms(y):
                return np.concatenate(
                    [
                        y,
                        y[..., :5].sum(-1, keepdims=True),
                        y[..., 5:7].sum(-1, keepdims=True),
                        y.sum(-1, keepdims=True),
                    ],
                    -1,
                )

            raw = z["raw0"]
            assigned = z["assigned0"]
            paired = np.concatenate([z["paired0"], np.zeros_like(raw[..., :1])], -1)
            wrong = (
                -project(ep.midpoint(n.T.values))[..., None]
                * project(z["volume0"])
                * ec.DT[:, None, None]
                / project(ep.midpoint(n.h.values))[..., None]
            )
            for label, y in [
                ("shift", project(z["raw10"] - raw)),
                ("pair", project(paired - raw)),
                (
                    "map_first_error",
                    np.concatenate(
                        [
                            wrong - project(assigned),
                            np.zeros_like(project(raw[..., :1])),
                        ],
                        -1,
                    ),
                ),
            ]:
                # These are differences, not increments of a closing physical ledger.
                fit = (
                    y.reshape(5, 12, *y.shape[1:]).sum(0)
                    / ec.DT.reshape(5, 12).sum(0)[:, None, None]
                )
                anom = y - fit[ec.ALL % 12] * ec.DT[:, None, None]
                for scale, w in [("local", a), ("regional", np.ones(1))]:

                    def rms(v):
                        u = terms(v)
                        if scale == "regional":
                            u = np.einsum("tcp,c->tp", u, reg)[:, None]
                        return np.sqrt(w @ (u * u).mean(0))

                    for key, r, s in zip(
                        er.HEAT + ["move", "ocean", "surface", "total"],
                        rms(y),
                        rms(anom),
                    ):
                        records.append(
                            dict(
                                cut=cut,
                                support=support,
                                scale=scale,
                                test=label,
                                term=key,
                                physical=r,
                                anomaly=s,
                            )
                        )
    table(D / "sensitivity.csv", records)
    ranges = rows("ranges", fixed=False)
    assert all(int(r["valid"]) == [3125, 125][int(r["width"]) - 1] for r in ranges)
    points = rows("points")

    def index(r):
        return tuple(r[k] for k in ["cut", "support", "scale", "equal", "mode"])

    b = {index(r): r for r in points if r["case"] == "B0"}
    summary = []
    for case in ["raw0", "raw10", "paired0", "paired10"]:
        for scale in ["local", "regional"]:
            for metric in [
                "surface_rms",
                "ocean_rms",
                "ocean_positive",
                "ocean_negative",
                "ocean_negative_rate",
                "ocean_net",
                "margin_ocean_positive",
                "margin_ocean_negative",
                "margin_ocean_negative_rate",
                "margin_ocean_net",
                "interaction",
                "E_ocean_net",
            ]:

                def value(r):
                    if metric.startswith("E_"):
                        return float(r[metric[2:]])
                    k = metric.removeprefix("margin_")
                    v = float(r[k]) - float(b[index(r)][k])
                    if k != metric:
                        bound = "bound_rate" if k.endswith("_rate") else "bound"
                        v -= float(r[bound]) + float(b[index(r)][bound])
                    return v

                a = [
                    value(r)
                    for r in points
                    if r["case"] == case
                    and r["scale"] == scale
                    and r["support"] != "native"
                ]
                t = [
                    r
                    for r in ranges
                    if r["metric"] == metric
                    and r["case"] == case
                    and r["scale"] == scale
                ]
                assert len(a) == 72 and len(t) == 24
                summary.append(
                    dict(
                        case=case,
                        scale=scale,
                        metric=metric,
                        minimum=min(a),
                        maximum=max(a),
                        low=min(float(r["lo"]) for r in t),
                        high=max(float(r["hi"]) for r in t),
                    )
                )
    table(D / "robustness.csv", summary)
    for c in ["paired0", "paired10"]:
        for r in summary:
            if r["case"] != c:
                continue
            if r["metric"] == "surface_rms":
                assert min(r["minimum"], r["low"]) > 0
            if r["metric"] in ["margin_ocean_positive", "margin_ocean_negative_rate"]:
                assert r["low"] < 0 < r["high"]
    comp = rows(
        "components",
        cut=er.CUTS[0],
        support="Q120",
        equal=False,
        term="horizontal_advection",
    )
    for scale in ["local", "regional"]:
        rates = {r["case"]: float(r["net"]) for r in comp if r["scale"] == scale}
        for c in ["paired0", "paired10"]:
            assert abs(rates[c] - rates["raw0"]) > 0.001
            assert (rates[c] - rates["B0"]) * (rates["raw0"] - rates["B0"]) < 0
    assert read(D / "matrix.json")["max_scaled"] < 1e-10
    save(
        D / "decision.json",
        dict(
            outcome="B",
            reason="Horizontal work ranking reverses; grouped conclusions survive",
            H1="unchanged, suggestive",
            H2="unchanged, relative only",
            H3="unchanged, descriptive",
            state="unchanged",
        ),
    )


if __name__ == "__main__":
    run()
