"""Re-estimate native ERA5 feedback from M04-retained uploads."""

import sys

import numpy as np
import xarray as xr
from a07 import D, check, checksum, read, save

from ssta_model.analysis import feedback_identification as f
from ssta_model.analysis.pressure_span import ALL, RAW, aligned
from ssta_model.data.model_inputs import same_grid, spherical_cell_areas

G = D.parent / "scientific_analysis/v03g_surface_feedback"


def chunks(bench=False):
    assert (
        checksum(D / "declaration.json")
        == "cf6a86d07990a10a93855aa440b9e96909a5f7c6b22bff5cd0198a5508ee9bf3"
    )
    with (
        xr.open_dataset(RAW / "era5_sst_and_sea_ice_original.nc") as s,
        xr.open_dataset(RAW / "era5_surface_flux_and_stress_original.nc") as q,
        xr.open_dataset(RAW / "era5_land_sea_mask_original.nc") as land,
    ):
        for ds in [s, q, land]:
            aligned(ds.valid_time)
            same_grid(s, ds)
        assert [
            x.attrs["GRIB_paramId"] for x in [s.sst, s.siconc, q.avg_slhtf, q.avg_ishf]
        ] == [34, 31, 235034, 235033]
        a = spherical_cell_areas(s).values
        wet = (land.lsm[0].values < 0.5) & (abs(s.latitude.values[:, None]) >= 20)
        for j in [121] if bench else [0, 121, 242, 363, 484, 605]:
            for i in [720] if bench else range(0, 1440, 240):
                r, c = slice(j, j + 121), slice(i, i + 240)
                mask = wet[r, c]
                if not mask.any():
                    continue
                y, x = np.where(mask)
                ix = (y + j) * 1440 + x + i

                def take(v):
                    return v[:, r, c].values[:, mask].astype(float)

                yield (
                    ix,
                    a[r, c][mask],
                    take(s.sst) - 273.15,
                    take(q.avg_slhtf) + take(q.avg_ishf),
                    take(s.siconc),
                )
            print("row", j, flush=True)


def baseline(bench):
    arrays = []
    for ix, w, s, q, ice in chunks(bench):
        ok = (np.isfinite(s) & np.isfinite(q) & (ice <= 0.05) & np.isfinite(ice)).all(0)
        z = f.lagged(f.anomaly(s[:, ok], ALL), f.anomaly(q[:, ok], ALL), ALL, True)
        allz = np.full((5, 6, len(ix)), np.nan)
        allz[:, :, ok] = z
        arrays.append((ix, w, ok, allz))
    ix, w, ok, z = [np.concatenate(v, axis=-1) for v in zip(*arrays, strict=True)]
    rel = f.select(z, ok)
    pos = rel & (z[0, 4] > 0)
    result = f.summary(z[0], w, rel)
    print(len(w), w.sum(), pos.sum(), result, flush=True)
    if bench:
        return
    ref = read(G / "feedback_audit.json")["calibration"]["global"]
    assert len(w) == ref["eligible_ocean_cells"] and pos.sum() == ref["sample_cells"]
    check(
        [w.sum(), w[pos].sum(), result["positive"]],
        [ref["eligible_ocean_area_m2"], ref["sample_area_m2"], f.GAMMA],
        rtol=1e-9,
        atol=0,
    )
    check(
        np.percentile(z[0, 4, pos], [5, 50, 95]),
        [ref["unweighted_percentiles"][str(i)] for i in [5, 50, 95]],
        rtol=1e-9,
    )
    with (D / "native.npz").open("xb") as file:
        np.savez(file, ix=ix, w=w, ok=ok, z=z)
    save(
        D / "baseline.json",
        dict(
            result=result,
            eligible=w.sum(),
            open=w[ok].sum(),
            positive_cells=int(pos.sum()),
        ),
    )


if __name__ == "__main__":
    baseline(sys.argv[1] == "bench")
