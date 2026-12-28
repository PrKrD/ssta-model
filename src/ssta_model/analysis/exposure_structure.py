"""A03 support-preserving spatial contrasts and connected separation statistics."""

import numpy as np

from . import spatial_temporal as st


def increments(fields, lat, lon, area, edges):
    """Only contiguous, straight paths of 1, 2, 4 or 8 qualified neighbours."""
    rows = []
    for axis, coord in [("east", lat), ("north", lon)]:
        i, j = edges.T
        same = coord[i] == coord[j]
        i, j = i[same], j[same]
        nxt = np.full(len(area), -1)
        nxt[i] = j
        for steps in [1, 2, 4, 8]:
            if steps > 1:
                for _ in range(steps // 2):
                    ok = nxt[j] >= 0
                    i, j = i[ok], nxt[j[ok]]
            if not len(i):
                continue
            weight = st.weights((area[i] + area[j]) / 2)
            dist = (
                6371
                * np.deg2rad(steps)
                * (np.cos(np.deg2rad(lat[i])) if axis == "east" else np.ones(len(i)))
            )
            for name, x in fields.items():
                a, b = x[:, i], x[:, j]
                cov = (a * b).mean(0) @ weight
                jump = ((b - a) ** 2).mean(0)
                st.close(jump @ weight, (a.var(0) + b.var(0)) @ weight - 2 * cov)
                rows.append(
                    dict(
                        axis=axis,
                        steps=steps,
                        pairs=len(i),
                        km=dist @ weight,
                        field=name,
                        covariance=cov,
                        increment2=jump @ weight,
                        rms_per100=np.sqrt((jump * (100 / dist) ** 2) @ weight),
                    )
                )
    return rows


def scales(fields, labels, area, baseline):
    rows = []
    for name, x in fields.items():
        prev = None
        for scale, ids in zip(st.LEVELS, labels, strict=True):
            y, a = st.aggregate(x, area, ids)
            res = st.power(y, st.weights(a))
            vals = dict(
                zip(["local", "regional", "departure"], res["variance"], strict=True)
            )
            for k, band in res["band"].items():
                if band:
                    vals[k] = band["power"][0]
            if name in baseline[str(scale)]["fields"]:
                saved = baseline[str(scale)]["fields"][name]
                st.close(res["variance"], saved["variance"])
                for k, v in res["band"].items():
                    if v:
                        st.close(v["power"], saved["band"][k]["power"])
            loss = {}
            if prev is not None:
                loss = {"loss_" + k: prev[k] - v for k, v in vals.items()}
                st.close(loss["loss_local"], loss["loss_departure"])
                assert loss["loss_local"] >= -1e-10
            rows.append(dict(field=name, scale=scale, **vals, **loss))
            prev = vals
    return rows
