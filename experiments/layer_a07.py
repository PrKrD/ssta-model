"""Matched thermal representativeness and response-season lag diagnostics."""

from pathlib import Path

import numpy as np
import xarray as xr
from a07 import OBS, D, check
from analyse_a04b import table
from analyse_a05 import partitions

from ssta_model import atmospheric_representation as e
from ssta_model.analysis import feedback_identification as f
from ssta_model.analysis import observation_uncertainty as u
from ssta_model.analysis.atmosphere_targets import GAMMA, SCALE
from ssta_model.analysis.pressure_span import ALL, MONTH

OVER = np.arange(300, 480)


def inputs():
    base, parts = partitions()
    _, cells, area, groups, _, _ = e.common_geometry(Path("."))
    check(area, base["area"])
    for k, item in parts.items():
        mask = np.zeros(len(area), bool)
        mask[item[0]] = True
        groups[k] = mask
    groups["Southern_45_65"] = (base["lat"] <= -45) & (base["lat"] >= -65)
    with xr.open_dataset(OBS) as ds:
        np.testing.assert_array_equal(
            ds.time.values.astype("datetime64[M]"), MONTH[OVER]
        )
        theta = ds.theta_candidate.values.reshape(180, -1)[:, cells]
    return base, parts, groups, theta


def seasons(north):
    return {
        "all": None,
        "winter": [11, 0, 1] if north else [5, 6, 7],
        "summer": [5, 6, 7] if north else [11, 0, 1],
    }


def main():
    data = np.load(D / "matched.npz")
    base, parts, groups, t = inputs()
    area = base["area"]
    check(data["depth"], base["H"], rtol=1e-12)
    masks = {"whole": np.ones(len(area), bool), "open": data["open"]}
    train = np.arange(len(t))
    s, q, t, vol = [
        f.anomaly(x, train)
        for x in [data["s"][OVER], data["q"][OVER], t, data["volume"]]
    ]
    rows, scales, lag = [], [], []
    north = base["lat"] > 0
    for name, x in [("area", s), ("volume", vol)]:
        for season in seasons(True):

            def local(a):
                if season == "all":
                    return a
                return np.where(
                    north,
                    a[np.isin(train % 12, seasons(True)[season])],
                    a[np.isin(train % 12, seasons(False)[season])],
                )

            a, b, c = map(local, [x, t, q])
            for group, mask in groups.items():
                for label, use in masks.items():
                    ii = mask & use
                    if not ii.any():
                        continue
                    w = area[ii] / area[ii].sum()
                    diff = GAMMA * (a[:, ii] - b[:, ii])
                    heat = c[:, ii]

                    def cov(y):
                        return ((diff - diff.mean(0)) * (y - y.mean(0))).mean(0) @ w

                    summary = f.pair(a[:, ii], b[:, ii], w)
                    rows.append(
                        dict(
                            group=group,
                            season=season,
                            sst=name,
                            support=label,
                            n=len(a),
                            cells=ii.sum(),
                            area=area[ii].sum(),
                            **summary,
                            flux=GAMMA * summary["rms"],
                            flux_var=cov(diff),
                            cov_Q=cov(heat),
                            cov_adjusted=cov(heat + GAMMA * a[:, ii]),
                            tendency=np.sqrt(
                                ((diff * SCALE / base["H"][ii]) ** 2).mean(0) @ w
                            ),
                        )
                    )
                    if (name, group, season, label) == ("volume", "Global", "all"):
                        check(
                            [
                                summary["correlation"],
                                summary["ratio"],
                                summary["rms"] * GAMMA,
                            ],
                            [0.5546, 1.7234, 8.465],
                            atol=0.00006,
                            rtol=0,
                        )
        for group, (idx, w, labs, _) in parts.items():
            for scale, entry in u.scales(x[:, idx], t[:, idx], w, labs[0]).items():
                for band, (v, b, c) in entry.items():
                    scales.append(
                        dict(
                            group=group,
                            sst=name,
                            scale=scale,
                            band=band,
                            S=v,
                            theta=b,
                            ratio=v / b,
                            correlation=c / np.sqrt(v * b),
                            flux=GAMMA * np.sqrt(v + b - 2 * c),
                        )
                    )
    for period, ix in [
        ("full", ALL),
        ("early", ALL[:344]),
        ("late", ALL[344:]),
        ("overlap", OVER),
        ("layer", OVER),
    ]:
        ids = np.arange(len(ix))
        a = t if period == "layer" else f.anomaly(data["s"][ix], ids)
        b = f.anomaly(data["q"][ix], ids)
        for season in seasons(True):
            val = np.empty((3, 6, len(area)))
            counts = []
            for hemi in [True, False]:
                months = seasons(hemi)[season]
                sub = north == hemi
                val[:, :, sub] = f.lagged(a[:, sub], b[:, sub], ids, season=months)
                counts.append(
                    len(ids) - 3
                    if months is None
                    else np.isin(ids[3:] % 12, months).sum()
                )
            for group, mask in groups.items():
                for label, use in masks.items():
                    eligible = use & mask
                    for k, z in enumerate(val):
                        lag.append(
                            dict(
                                period=period,
                                season=season,
                                group=group,
                                support=label,
                                k=k + 1,
                                pairsN=counts[0],
                                pairsS=counts[1],
                                eligible=area[eligible].sum(),
                                **f.summary(z, area, f.select(val, eligible)),
                            )
                        )
        print(period, flush=True)
    for name, records in [("layer", rows), ("scales", scales), ("lag", lag)]:
        table(D / (name + ".csv"), records)


if __name__ == "__main__":
    main()
