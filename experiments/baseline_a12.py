"""Reconcile original V04-L and A03 estimands and labels before sensitivities."""

import numpy as np
import xarray as xr
from a12 import D, a03, read, save

from ssta_model.analysis import spatial_temporal as st


def run():
    grid, groups, b, windows, m = a03.load()
    gates = a03.gates(grid, groups, b, windows, m)
    for k in ["L0", "L_control"]:
        with xr.open_dataset(a03.L / (k + "_common.nc")) as ds:
            np.testing.assert_array_equal(
                ds.endpoint_time.values[1:].astype("datetime64[M]") - 1,
                a03.l.MONTHS[1:],
            )
            if "forcing_month" in ds.coords:
                np.testing.assert_array_equal(
                    ds.forcing_month, a03.l.MONTHS[1:].astype("datetime64[ns]")
                )
            assert not ds.temperature_anomaly.values[0].any()
    with xr.open_dataset(a03.c.OBSERVATIONS) as obs:
        np.testing.assert_array_equal(
            obs.time.values.astype("datetime64[M]"),
            np.arange("2004-01", "2019-01", dtype="datetime64[M]"),
        )
    for name in ["Global", "H_ge150", "H_50_150", "H_lt50"]:
        g = groups[name]
        w = grid.active_overlap_area.values[g]
        for label in ["Argo_full2004_2018", "Argo_modern2008_2018"]:
            fields = windows[label]
            tag = str(len(fields["L0"])) + "_" + name
            old = read(a03.BASE / "primary" / (tag + ".json"))["primary"]["1"]["fields"]
            for k, x in fields.items():
                z = st.power(x[:, g], w / w.sum())
                for band, row in z["band"].items():
                    np.testing.assert_allclose(
                        row["power"], old[k]["band"][band]["power"], atol=1e-12, rtol=0
                    )
                gates[tag + k] = z["band"]
                print(tag, k, [r["power"][0] for r in z["band"].values()])
    save(D / "baseline.json", gates)


if __name__ == "__main__":
    run()
