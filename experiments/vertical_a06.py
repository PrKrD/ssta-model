"""Benchmark then stream historical RG levels on O02 support only."""

import sys

import numpy as np
import xarray as xr
from a06 import MONTH, OBS, RAW, D, a03, check, checksum, t

from ssta_model.analysis.observation_uncertainty import alternatives
from ssta_model.data.argo_fixed_layer import apply_vertical


def run(bench):
    assert (
        checksum(D / "declaration.json")
        == "f5aaa8dccba1627cbbda024e6493fc3071cbe4a2327f55950d362ff9c9eb23f9"
    )
    d = xr.load_dataset(a03.GRID)
    cells = d.cell.values
    with (
        xr.open_dataset(t.SOURCE_T, decode_times=False) as raw,
        xr.open_dataset(t.SOURCE_S, decode_times=False) as sal,
        xr.open_dataset(OBS) as obs,
        xr.open_dataset(RAW) as orig,
    ):
        t.aligned_historical_sources(raw, sal)
        np.testing.assert_array_equal(t.monthly_coordinates(raw.TIME)[0], MONTH)
        lon = (raw.LONGITUDE.values + 180) % 360 - 180
        cols = np.argsort(lon)[cells % 360]
        lat = raw.LATITUDE.values[cells // 360]
        np.testing.assert_array_equal(lat, d.latitude)
        np.testing.assert_array_equal(lon[cols], d.longitude)
        native = xr.load_dataset(a03.OVER)
        lookup = np.full(145 * 360, -1, int)
        lookup[cells] = np.arange(len(cells))
        ids = lookup[native.argo_cell.values]
        use = ids >= 0
        ids = ids[use]
        h = native.native_H.values[use]
        area = native.overlap_area.values[use]
        depth = t.pressure_depth(raw.PRESSURE.values, lat)
        w = t.aggregate_quadrature(ids, area, h, depth)
        last = np.flatnonzero(w.any(1))[-1] + 1
        w = w[:last]
        top = np.bincount(ids, area * np.minimum(h, depth[0, ids])) / np.bincount(
            ids, area * h
        )
        shallow, coarse = alternatives(w, depth[:last], top)
        required = w > 0
        p = np.broadcast_to(raw.PRESSURE.values[:last, None], w.shape)[required]
        x = np.broadcast_to(d.longitude.values, w.shape)[required]
        y = np.broadcast_to(lat, w.shape)[required]

        def profile(a):
            return (
                a.isel(PRESSURE=slice(0, last))
                .transpose("PRESSURE", "LATITUDE", "LONGITUDE")
                .values[:, cells // 360, cols]
                .astype(float)
            )

        tm, sm = profile(raw.ARGO_TEMPERATURE_MEAN), profile(sal.ARGO_SALINITY_MEAN)
        original = orig.source_temperature_reference_relative.values.reshape(180, -1)[
            :, cells
        ]
        primary = obs.theta_candidate.values.reshape(180, -1)[:, cells]
        values = []
        for i in range(2 if bench else 180):
            ta = profile(raw.ARGO_TEMPERATURE_ANOMALY.isel(TIME=i))
            sp = sm + profile(sal.ARGO_SALINITY_ANOMALY.isel(TIME=i))
            check(apply_vertical(ta, w), original[i], atol=1e-12, rtol=0)
            q, _, valid = t.potential_temperature(
                (tm + ta)[required], sp[required], p, x, y
            )
            assert valid.all() and np.isfinite(q).all()
            theta = np.full_like(w, np.nan)
            theta[required] = q
            check(apply_vertical(theta, w), primary[i], atol=1e-12, rtol=0)
            values.append(
                [apply_vertical(theta, v) for v in (shallow, coarse)]
                + [abs(theta[0] - primary[i])]
            )
            if i % 12 == 0:
                print(i, last, required.sum(), flush=True)
        if not bench:
            a, b, c = np.array(values).transpose(1, 0, 2)
            assert np.isfinite(values).all()
            with (D / "vertical.npz").open("xb") as f:
                np.savez(
                    f,
                    shallow=a,
                    coarse=b,
                    strat=c.mean(0),
                    level_gain=(w * w).sum(0),
                    levels=required.sum(0),
                    cell=cells,
                )
        print("verified", len(values), flush=True)


if __name__ == "__main__":
    run(sys.argv[1] == "bench")
