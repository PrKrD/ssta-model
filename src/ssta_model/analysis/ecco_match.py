"""Offline Q3 input audit and conservative footprint operators."""

import json
import shutil
from pathlib import Path

import numpy as np
import xarray as xr
from scipy.sparse import load_npz

from .ecco_reconstruction import CUTS, DATES, E3, NATIVE, RECEIPT, digest, require, save
from .ecco_reconstruction import OUT as PREV
from .ecco_statistics import details, gate, ledger, regional, serial

ROOT = PREV.parent
OUT = ROOT / "v04q3"
Q = PREV / "final"
B = ROOT / "v04b_prescribed_subsurface"
L = ROOT / "v04l_long_historical_reference/analysis"
O01 = ROOT / "o01_argo_fixed_layer_observations"
GRID = ROOT / "o02_statistical_evaluation/common_grid_model.nc"
ARGO = Path(
    "data/processed/argo_fixed_layer/potential_temperature/argo_fixed_layer_potential_temperature.nc"
)
FIELDS = [
    "horizontal_advection",
    "vertical_exchange",
    "horizontal_diffusion",
    "ekman_heating",
    "atmospheric_heating",
    "surface_damping",
    "numerical_residual",
]
DT = np.diff(DATES) / np.timedelta64(1, "s")


def read(p):
    return json.loads(p.read_bytes())


def audit(out):
    require(shutil.disk_usage(out).free > 22_000_000_000, "capacity")
    require(
        digest(Q / "outputs.json")
        == "91894a3c7911552da9b174265faaf69318e975f0561a42436d08e770118815c4",
        "seal",
    )
    hashes = {}
    for group in [
        {str(Q / k): v for k, v in read(Q / "outputs.json")["files"].items()},
        read(Q / "sources.json"),
        read(Q / "inputs.json")["files"],
    ]:
        for k, v in group.items():
            require(digest(Path(k)) == v, k)
            hashes[k] = v
    earlier = RECEIPT.with_name("receipt-1129.json")
    rows = read(RECEIPT)["objects"]
    require(len(rows) == 363 and rows == read(earlier)["objects"], "receipts")
    for r in rows:
        require(
            hashes["data/raw/ecco/" + r["name"] + ".nc"] == r["verification"]["sha256"],
            r["name"],
        )
    fixed = read(B / "integrity.json") | read(L / "aggregate_complete.json")["products"]
    files = [
        earlier,
        Q / "outputs.json",
        GRID,
        ARGO,
        O01 / "model_volume_weights.npz",
        O01 / "native_overlap_geometry.nc",
        B / "response/B0_common_grid.nc",
        B / "initial_north.nc",
        B / "integrity.json",
        L / "aggregate_complete.json",
        L / "L0_common.nc",
        L / "L_control_common.nc",
        out / "declaration.md",
    ]
    files.extend(
        B / arm / "north" / str(date)[:7] / name
        for arm in ("B0", "control")
        for date in DATES[:-1]
        for name in ("states.nc", "tendencies.nc")
    )
    for p in files:
        h = digest(p)
        if str(p) in fixed or p.name in (
            "states.nc",
            "tendencies.nc",
            "L0_common.nc",
            "L_control_common.nc",
        ):
            require(h == fixed[str(p)], str(p))
        hashes[str(p)] = h
    native = xr.load_dataset(Q / "native.nc", decode_timedelta=False)
    ref = read(Q / "statistics.json")["cuts"]
    for n, key in enumerate(CUTS):
        d = native.isel(cut=n, drop=True)
        a = d.area.values / d.area.values.sum()
        v = a * d.reference_h.values
        idx = np.arange(60)
        z, _ = ledger(d, idx)
        x, j = z.T_prime.values, z.T_J.values
        rx, rj, rw = regional(x, j, v / v.sum())
        for label, state, inc, w in [("local", x, j, a), ("regional", rx, rj, rw)]:
            actual = serial(details(state, inc, DT, idx, w))
            expected = ref[key]["primary"][label]
            require(actual == expected, (key, label))
    save(
        out / "inputs.json",
        dict(files=hashes, native_reproduced=CUTS, free=shutil.disk_usage(out).free),
    )


def span(lo, hi):
    return np.maximum(0, np.sin(np.deg2rad(hi)) - np.sin(np.deg2rad(lo)))


def norm(m):
    require(np.all(m.sum(1) > 0), "empty overlap")
    return m / m.sum(1, keepdims=True)


def operators(e):
    with xr.open_dataset(GRID) as grid, xr.open_dataset(ARGO) as obs:
        y, x = grid.latitude.values.astype(float), grid.longitude.values.astype(float)
        good = grid.fully_E3.values.astype(bool) & obs.joint_support.values.ravel()[
            grid.cell.values
        ].astype(bool)
        ix = np.flatnonzero(good & (y > 48) & (y < 56) & (x > -45) & (x < -30))
        cells = grid.cell.values[ix]
        y, x = y[ix], x[ix]
        H = obs.H_effective.values.ravel()[cells]
        full = grid.active_overlap_area.values[ix]
        np.testing.assert_array_equal(obs.latitude.values[cells // 360], y)
        np.testing.assert_array_equal(obs.longitude.values[cells % 360], x)
    corners = e.corners.values.astype(float)
    require(
        np.all(np.ptp(np.sort(corners, axis=1).reshape(-1, 2, 2, 2), axis=2) == 0),
        "nonrectangular",
    )
    west, south = corners.min(1).T
    east, north = corners.max(1).T
    dx = np.maximum(
        0, np.minimum(x[:, None] + 0.5, east) - np.maximum(x[:, None] - 0.5, west)
    )
    extent = span(
        np.maximum(y[:, None] - 0.5, south), np.minimum(y[:, None] + 0.5, north)
    )
    overlap = dx * extent
    frac = overlap.sum(1) / span(y - 0.5, y + 0.5)
    complete = abs(frac - 1) < 1e-6
    require(complete.sum() > 1 and np.all((frac > 0) & (frac <= 1 + 1e-6)), "coverage")
    np.testing.assert_allclose(
        overlap.sum(0), (east - west) * span(south, north), rtol=1e-10
    )
    with (
        xr.open_dataset(O01 / "native_overlap_geometry.nc") as geo,
        xr.open_dataset(NATIVE) as orig,
    ):
        z = geo.isel(contribution=np.flatnonzero(np.isin(geo.argo_cell, cells))).load()
        require(
            np.all(z.E3_supported.values == 1) and np.all(z.hemisphere.values == 0),
            "E3",
        )
        lat = orig.latitude.values.astype(float)[
            z.native_flat_index.values // orig.sizes["longitude"]
        ]
        np.testing.assert_allclose(
            orig.H.values.ravel()[z.native_flat_index.values], z.native_H.values
        )
    r = np.searchsorted(cells, z.argo_cell.values)
    lo = np.maximum(y[r] - 0.5, lat - 0.125)
    hi = np.minimum(y[r] + 0.5, lat + 0.125)
    ratio = span(np.maximum(lo, south.min()), np.minimum(hi, north.max())) / span(
        lo, hi
    )
    nodes, col = np.unique(z.computational_flat_index.values, return_inverse=True)

    def matrix(a):
        m = np.zeros((len(ix), len(nodes)))
        np.add.at(m, (r, col), a)
        return m

    w = matrix(z.overlap_volume.values)
    frozen = load_npz(O01 / "model_volume_weights.npz")[cells][:, nodes].toarray()
    np.testing.assert_allclose(w, frozen, rtol=1e-12)
    area = matrix(z.overlap_area.values * ratio)
    vol = matrix(z.overlap_volume.values * ratio)
    a = area.sum(1)
    np.testing.assert_allclose(a / full, frac, atol=1e-6)
    require(np.allclose(vol[complete], w[complete]), "original weights")
    m = xr.Dataset(
        coords=dict(
            cell=cells,
            node=nodes,
            ecco=e.cell.values,
            boundary=DATES,
            month=DATES[:-1],
            cut=CUTS,
        )
    )
    for k, v in dict(
        latitude=y,
        longitude=x,
        area=a,
        full_area=full,
        coverage=frac,
        complete=complete.astype(int),
        argo_H=H,
        model_H=vol.sum(1) / a,
        original_index=ix,
    ).items():
        m[k] = ("cell", v)
    m["model_map"] = (("cell", "node"), norm(vol))
    m["model_area"] = (("cell", "node"), norm(area))
    m["ecco_area"] = (("cell", "ecco"), norm(overlap))
    m["ecco_map"] = (
        ("cut", "cell", "ecco"),
        np.stack([norm(overlap * h) for h in e.reference_h.values]),
    )
    m["ecco_H"] = (("cut", "cell"), e.reference_h.values @ norm(overlap).T)
    return m


def histories(m):
    nodes = m.node.values
    with xr.open_dataset(E3) as grid:
        depth = grid.H.values.ravel()[nodes]
        require(grid.active.values.ravel()[nodes].all(), "E3 active")
        # Native resolution check: do not count parts of edge nodes outside
        # the frozen intersection, even for this unpaired summary.
        m["node_area"] = ("node", m.area.values @ m.model_area.values)
        m["node_H"] = ("node", depth)
        coords = [grid[k].values for k in ("latitude", "longitude")]
    with xr.open_dataset(B / "initial_north.nc") as ds:
        initial = ds.temperature_anomaly.values.ravel()[nodes]
        require(np.all(initial == 0), "zero initial")
    for arm in ("B0", "control"):
        states = [initial]
        inc = []
        means = []
        for n, date in enumerate(DATES[:-1]):
            folder = B / arm / "north" / str(date)[:7]
            with (
                xr.open_dataset(folder / "states.nc") as ds,
                xr.open_dataset(folder / "tendencies.nc") as td,
            ):
                for k, v in zip(("latitude", "longitude"), coords):
                    for file in (ds, td):
                        np.testing.assert_array_equal(file[k].values, v)
                require(
                    ds.temperature_anomaly.units == "K"
                    and all(td[k].units == "K/day" for k in FIELDS),
                    "units",
                )
                require(
                    np.datetime64(td.interval_start) == date
                    and np.datetime64(td.interval_end) == DATES[n + 1],
                    "bounds",
                )
                times = ds.time.values
                require(times[-1] == DATES[n + 1], "endpoint")
                values = ds.temperature_anomaly.values.reshape(len(times), -1)[:, nodes]
                if arm == "B0":
                    if times[0] != date:
                        times = np.r_[date, times]
                        values = np.vstack([states[-1], values])
                    np.testing.assert_array_equal(values[0], states[-1])
                    steps = np.diff(times) / np.timedelta64(1, "s")
                    require(
                        times[0] == date and np.all(steps > 0) and steps.sum() == DT[n],
                        "steps",
                    )
                    means.append(steps @ ((values[:-1] + values[1:]) / 2) / DT[n])
                    require(
                        not np.any(
                            td.incoming_subsurface_heating.values.ravel()[nodes]
                        ),
                        "incoming",
                    )

                def days(k):
                    return td[k].values.ravel()[nodes] * DT[n] / 86400

                v = np.stack([days(k) for k in FIELDS], -1)
                gate(days("native_cap_projection"), 0, 1)
                if arm == "control":
                    require(not np.any(v[:, :2]), "control transport")
                gate(values[-1] - states[-1], days("net_tendency"), abs(v).sum(-1))
                gate(days("net_tendency"), v.sum(-1), abs(v).sum(-1))
                inc.append(v)
                states.append(values[-1])
        m[arm + "_native"] = (("boundary", "node"), np.array(states))
        m[arm] = (("boundary", "cell"), np.array(states) @ m.model_map.values.T)
        m[arm + "_I"] = (
            ("month", "cell", "b_term"),
            np.einsum("cn,tnp->tcp", m.model_map.values, inc),
        )
        m[arm + "_C_I"] = (
            ("month", "cell", "b_term"),
            np.einsum(
                "cn,tnp->tcp",
                m.model_area.values,
                np.array(inc) * depth[None, :, None] * 1025 * 3990,
            ),
        )
        m[arm + "_C"] = (
            ("boundary", "cell"),
            (np.array(states) * depth * 1025 * 3990) @ m.model_area.values.T,
        )
        if means:
            m["B_mean"] = (("month", "cell"), np.array(means) @ m.model_map.values.T)
            m["B_native_mean"] = (("month", "node"), np.array(means))
            m["B_native_I"] = (("month", "node", "b_term"), np.array(inc))
    full = m.complete.values.astype(bool)
    with xr.open_dataset(B / "response/B0_common_grid.nc") as ds:
        np.testing.assert_allclose(
            m.B0.values[1:, full],
            ds.temperature_anomaly.values[:, m.original_index.values[full]],
            atol=1e-12,
            rtol=0,
        )
    with xr.open_dataset(ARGO) as obs:
        times = obs.time.values.astype("datetime64[M]")
        ix = np.searchsorted(times, DATES[:-1].astype("datetime64[M]"))
        np.testing.assert_array_equal(
            obs.time_bounds.values[ix], np.stack([DATES[:-1], DATES[1:]], 1)
        )
        obsT = obs.theta_candidate.values.reshape(len(times), -1)[:, m.cell.values]
        require(np.isfinite(obsT).all(), "observation support")
        m["Argo"] = (("month", "cell"), obsT[ix])
        m["Argo_long"] = (
            ("month", "cell"),
            obsT[ix] - obsT.reshape(-1, 12, len(m.cell)).mean(0)[ix % 12],
        )
    m.coords["whole"] = m.cell.values[full]
    for arm in ("L0", "L_control"):
        with xr.open_dataset(L / (arm + "_common.nc")) as ds:
            ix = m.original_index.values[full]
            np.testing.assert_array_equal(ds.cell.values[ix], m.whole.values)
            np.testing.assert_array_equal(ds.endpoint_time.values[348:409], DATES)
            if arm == "L0":
                np.testing.assert_array_equal(
                    ds.forcing_month.values[348:408], DATES[:-1]
                )
                require(ds.applied_atmospheric_tendency.units == "K/day", "L units")
                np.testing.assert_allclose(
                    ds.applied_atmospheric_tendency.values[348:408, ix]
                    * DT[:, None]
                    / 86400,
                    m.B0_I.values[:, full, 4],
                    atol=1e-12,
                    rtol=0,
                )
            x = ds.temperature_anomaly.values[:, ix]
            m[arm] = (("boundary", "whole"), x[348:409])
            phases = ds.endpoint_time.values.astype("datetime64[M]").astype(int) % 12
            ref = np.stack([x[1:][phases[1:] == n].mean(0) for n in range(12)])
            m[arm + "_long"] = (("month", "whole"), x[349:409] - ref[phases[349:409]])
    return m


def match(out):
    require(read(out / "inputs.json")["native_reproduced"] == CUTS, "audit")
    e = xr.load_dataset(Q / "native.nc", decode_timedelta=False)
    m = histories(operators(e))
    np.testing.assert_allclose(
        m.B0_I.values[:, :, 3:5], m.control_I.values[:, :, 3:5], rtol=0, atol=1e-12
    )
    m["adv_top"] = (("month", "cell"), e.adv_top.values @ m.ecco_area.values.T)
    m["lower_adv"] = (
        ("cut", "month", "cell"),
        np.stack(
            [
                v @ m.ecco_area.values.T
                for v in e.lower_advection.values.transpose(1, 0, 2)
            ]
        ),
    )
    from .ecco_statistics import PROCESSES, raw

    m.coords["b_term"] = FIELDS
    m.coords["e_term"] = PROCESSES[:-1]
    m.coords["heat_term"] = PROCESSES[:-2]
    m["E_mean"] = (
        ("cut", "month", "cell"),
        np.stack(
            [e.mean_theta.values[:, n] @ w.T for n, w in enumerate(m.ecco_map.values)]
        ),
    )
    for key, label, dim in [("T", "ECCO", "e_term"), ("C", "ECCO_C", "heat_term")]:
        states = []
        inc = []
        for n, w in enumerate(m.ecco_map.values):
            ds = e.isel(cut=n)
            if key == "C":
                w = m.ecco_area.values
            states.append(ds[key].values @ w.T)
            inc.append(np.einsum("cn,tnp->tcp", w, raw(ds)[key]))
        m[label] = (("cut", "boundary", "cell"), np.stack(states))
        m[label + "_I"] = (("cut", "month", "cell", dim), np.stack(inc))
    for k in m.data_vars:
        require(np.isfinite(m[k].values).all(), k)
        m[k].attrs["units"] = (
            "J m-2"
            if "_C" in k
            else "m"
            if k.endswith("_H")
            else "m2"
            if k in ["area", "full_area", "node_area"]
            else "degrees"
            if k in ["latitude", "longitude"]
            else "1"
            if k
            in [
                "coverage",
                "complete",
                "original_index",
                "model_map",
                "model_area",
                "ecco_map",
                "ecco_area",
            ]
            else "degree_C"
            if k in ["Argo", "ECCO", "E_mean"]
            else "K"
        )
    for k in ("lower_adv", "adv_top"):
        m[k].attrs["units"] = "W m-2"
    m.to_netcdf(out / "matched.nc")
