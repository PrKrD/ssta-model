"""Reproduce the historical conventions before comparing alternatives."""

import csv

import numpy as np
import xarray as xr
from a11 import O02, D, a03, read, save

from ssta_model.analysis import (
    ecco_comparison as ec,
)
from ssta_model.analysis import (
    ecco_pairing as ep,
)
from ssta_model.analysis import (
    spatial_temporal as st,
)
from ssta_model.analysis import (
    variability as va,
)
from ssta_model.analysis.ecco_statistics import gate


def load():
    grid = xr.load_dataset(a03.GRID)
    cells = grid.cell.values
    geo, _ = a03.c.context(a03.ROOT, "observations")
    np.testing.assert_array_equal(cells, geo[1])
    groups = a03.l.groups_with_fronts(a03.ROOT, geo[3])
    b = a03.c.resolve(a03.ROOT, "B0", geo)[0]
    months = a03.l.observed_windows()["Argo_full2004_2018"]
    rg = a03.l.observation_context(a03.ROOT, months, cells)
    with xr.open_dataset(a03.L / "L0_common.nc") as d:
        np.testing.assert_array_equal(d.cell, cells)
        ix = a03.l.chosen_indices(months)
        np.testing.assert_array_equal(
            d.endpoint_time.values[ix], (months + 1).astype("datetime64[ns]")
        )
        long = d.temperature_anomaly.values[ix]
    q = xr.load_dataset(a03.Q / "matched.nc").isel(cut=0)
    np.testing.assert_array_equal(
        q.month.values, months[49:109].astype("datetime64[ns]")
    )
    return grid, groups, b, rg, long, q


def fields(m):
    return {k: m[k].values for k in ["Argo", "B_mean", "E_mean"]} | {
        k: m[k].values[1:] for k in ["B0", "ECCO"]
    }


def process(m):
    z = np.load("runs/a10/fractional_reference.npz")
    inc = np.einsum("cn,tnp->tcp", m.ecco_map.values, z["paired0"])
    return {"B0": (m.B0.values, m.B0_I.values), "ECCO": (m.ECCO.values, inc)}


def run():
    grid, _, b, rg, long, m = load()
    result = {}
    for name, data, w in [
        ("Q120", fields(m), m.area.values),
        ("B_Global", dict(Argo=rg[49:109], B0=b), grid.active_overlap_area.values),
        ("180_Global", dict(Argo=rg, L0=long), grid.active_overlap_area.values),
    ]:
        ref = read(a03.BASE / "primary" / (name + ".json"))["primary"]["1"]["fields"]
        for k, x in data.items():
            y = ec.prime(x, ec.ALL) if name == "Q120" else x
            v = st.moments(y, w / w.sum())[0]
            np.testing.assert_allclose(v, ref[k]["variance"], atol=1e-12, rtol=0)
            result[name + k] = v
            print(name, k, v)
    w = grid.active_overlap_area.values
    basis = va.eof(rg[48:], w)
    old = read(O02 / "eof_similarity.json")["primary"]["Global"]
    a = va.eof(grid.temperature_anomaly.values, w)
    for k, x in [("Argo_A", rg[49:109]), ("Argo_B", rg[109:169])]:
        v = va.eof_similarity(a, va.eof(x, w), w)
        ref = old["model_vs_" + k]
        gate(np.abs(v["pattern_correlations"]), np.abs(ref["pattern_correlations"]), 1)
        for rank in ["1", "3", "5"]:
            gate(
                v["subspaces"][rank]["mean_squared_cosine"],
                ref["subspaces"][rank]["mean_squared_cosine"],
                1,
            )
        result[k] = v
    for k, x in [
        ("model", grid.temperature_anomaly.values),
        ("Argo_A", rg[49:109]),
        ("Argo_B", rg[109:169]),
    ]:
        v = va.project(x, basis, w)["variance_K2"]
        gate(
            np.array(v),
            read(O02 / "observed_basis_projections.json")["primary"]["Global"][k][
                "variance_K2"
            ],
            1,
        )
        result[k + "_projection"] = v
    with open("runs/a10/points.csv") as f:
        pts = list(csv.DictReader(f))
    w = m.area.values / m.area.values.sum()
    for k, (state, inc) in process(m).items():
        x, j = ep.fit(state, inc, ec.DT, ec.ALL)
        r = ep.metrics(x, j, w, ec.DT, ec.ALL, k == "B0")
        (ref,) = [
            t
            for t in pts
            if t["support"] == "Q120"
            and t["case"] == ("B0" if k == "B0" else "paired0")
            and t["scale"] == "local"
            and t["mode"] == "all"
            and t["cut"] == "fractional_reference"
            and t["equal"] == "False"
        ]
        for key, val in r.items():
            gate(val, float(ref[key]), 1)
        result[k] = r
    save(D / "baseline.json", result)


if __name__ == "__main__":
    run()
