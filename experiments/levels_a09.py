"""Independent coefficient reconstruction; no profile is an independent donor."""

import sys

import numpy as np
import xarray as xr
from a09 import OBS, D
from analyse_a04b import table
from analyse_a08 import geometry
from baseline_a09 import inputs
from observed_a09 import coefficients, rg

from ssta_model.analysis import donor_work as dw
from ssta_model.analysis.transport_sampling import boxes


def run(bench):
    a, x, p, _, days, ok = inputs()
    w, v = coefficients(x, p, ok)
    ids = x["cells"][ok]
    last = np.flatnonzero(((w > 0) | (v > 0)).any(1))[-1] + 1
    w = w[:last]
    v = v[:last]
    selected = (w > 0) | (v > 0)
    with (
        xr.open_dataset(rg.SOURCE_T, decode_times=False) as t,
        xr.open_dataset(rg.SOURCE_S, decode_times=False) as s,
        xr.open_dataset(OBS) as z,
    ):
        rg.aligned_historical_sources(t, s)
        lon = (t.LONGITUDE.values + 180) % 360 - 180
        cols = np.argsort(lon)[ids % 360]
        lat = t.LATITUDE.values[ids // 360]
        dw.same(lat, x["lat"][ok])
        dw.same(lon[cols], x["lon"][ok])

        def profile(y):
            return (
                y.isel(PRESSURE=slice(0, last))
                .transpose("PRESSURE", "LATITUDE", "LONGITUDE")
                .values[:, ids // 360, cols]
                .astype(float)
            )

        pressure, yy, xx = [
            np.broadcast_to(y, w.shape)[selected]
            for y in [t.PRESSURE.values[:last, None], lat, lon[cols]]
        ]
        tm, sm = profile(t.ARGO_TEMPERATURE_MEAN), profile(s.ARGO_SALINITY_MEAN)
        absolute = z.theta_candidate.values.reshape(180, -1)[:, ids]
        base = (
            a.base_incoming_anomaly.values[:, ok]
            + a.base_incoming_climatology.values[np.arange(180) % 12][:, ok]
        )
        shared = []
        for j in range(2 if bench else 180):
            temp = tm + profile(t.ARGO_TEMPERATURE_ANOMALY.isel(TIME=j))
            sal = sm + profile(s.ARGO_SALINITY_ANOMALY.isel(TIME=j))
            q, _, valid = rg.potential_temperature(
                temp[selected], sal[selected], pressure, xx, yy
            )
            assert valid.all()
            levels = np.zeros_like(w)
            levels[selected] = q
            dw.same((levels * w).sum(0), absolute[j])
            dw.same((levels * v).sum(0), base[j])
            shared.append((levels * w * (v > 0)).sum(0))
            if j % 30 == 0:
                print(j, selected.sum())
    if bench:
        return
    shared = np.array(shared)
    shared -= shared.reshape(15, 12, -1).mean(0)[np.arange(180) % 12]
    layer = x["layer"][:, ok]
    b = a.base_incoming_anomaly.values[:, ok]
    area, _, groups, wet, _, labels = geometry()
    records = []
    for group, i in groups.items():
        use = i[ok]
        if not use.any():
            continue
        for weight in ["area", "incoming"]:

            def cov(y):
                return np.average(
                    np.mean((y * b)[:, use], axis=0), weights=x[weight][ok][use]
                )

            dw.same(cov(shared) + cov(layer - shared), cov(layer))
            records.append(
                dict(
                    group=group,
                    weight=weight,
                    cov=cov(layer),
                    shared=cov(shared),
                    other=cov(layer - shared),
                )
            )
    table(D / "level_covariance.csv", records)
    records = []
    for j in [0, 1]:
        for n in [1, 2, 4, 8]:
            if n == 1 and j:
                continue
            children, op, total = boxes(
                labels[j][n.bit_length() - 1], ok if n == 1 else ok & wet, n, area
            )
            k = 86400 * x["rate"][ok]
            op = op[:, ok]
            for tag, y in [("zero", -k * layer), ("mapped", k * (b - layer))]:
                t = (op @ layer.T).T
                e = (op @ y.T).T

                def avg(q):
                    return np.average(
                        np.average(q, axis=0, weights=days), weights=total
                    )

                records.append(
                    dict(
                        scale=n,
                        shift=j,
                        n=len(total),
                        area=total.sum(),
                        source=tag,
                        rms=np.sqrt(avg(e * e)),
                        work=avg(e * t),
                        fine=avg((op @ (layer * y).T).T),
                    )
                )
    table(D / "work_scales.csv", records)


if __name__ == "__main__":
    run(sys.argv[1] == "bench")
