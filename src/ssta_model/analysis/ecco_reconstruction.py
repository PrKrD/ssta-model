"""Offline LLC90 native ledgers, February 2008 through January 2013."""

import hashlib
import json
import shutil
import time
from contextlib import ExitStack
from pathlib import Path

import numpy as np
import xarray as xr

from ssta_model.data.ecco_acquisition import PIN, PLAN, RAW, verify

from .ecco_fixed_layer import (
    E3,
    NATIVE,
    RHO_CP,
    layer_weights,
    quadrature,
    region_faces,
    sample,
    weighted_column,
)

OUT = Path("runs/scientific_analysis/v04q2b")
RECEIPT = OUT.parent / "v04q2a/receipt-1519.json"
PILOT = OUT.parent / "v04p_ecco_feasibility/numerical_result.json"
DATES = np.arange("2008-02", "2013-03", dtype="datetime64[M]").astype("datetime64[ns]")
CUTS = ["fractional_reference", "shallow_staircase", "deep_staircase"]
HEAT = [
    "horizontal_advection",
    "vertical_advection",
    "lateral_diffusion",
    "explicit_vertical_diffusion",
    "implicit_vertical_diffusion",
    "nonshortwave_surface",
    "shortwave_absorbed",
    "heat_residual",
]
VOL = ["lateral_volume", "vertical_volume", "volume_residual"]


def digest(p):
    with p.open("rb") as stream:
        return hashlib.file_digest(stream, "sha256").hexdigest()


def require(ok, reason):
    if not ok:
        raise ValueError(reason)


def save(path, data):
    with path.open("x") as stream:
        json.dump(data, stream, allow_nan=False, indent=2)


def audit(out):
    start = time.monotonic()
    require(
        digest(PLAN) == PIN
        and digest(RECEIPT)
        == "5a09fdb28e4a9eaf55bd9538cae49d8bff88c7d16171250491288e5221a929ed",
        "inventory/receipt",
    )
    receipt = json.loads(RECEIPT.read_text())
    records = {r["id"]: r for r in receipt["objects"]}
    require(len(records) == 363 and receipt["verified"] == 363, "receipt count")
    inputs = {}
    for c in json.loads(PLAN.read_text())["collections"].values():
        ref = next(r for r in c["granules"] if r["reuse_sha256"])
        with xr.open_dataset(RAW / (ref["name"] + ".nc")) as ds:
            for r in c["granules"]:
                p = RAW / (r["name"] + ".nc")
                actual = verify(p, r, ds)
                old = records.pop(r["id"])
                require(
                    all(r[k] == old[k] for k in ("name", "revision", "bytes"))
                    and all(
                        actual[k] == old["verification"][k]
                        for k in ("sha256", "sha512")
                    ),
                    p,
                )
                inputs[str(p)] = actual["sha256"]
    require(not records, "object coverage")
    for p, h in json.loads(PILOT.read_text())["source_and_reference_sha256"].items():
        require(digest(Path(p)) == h, p)
        inputs[p] = h
    for p in (PILOT, PLAN, RECEIPT):
        inputs[str(p)] = digest(p)
    save(
        out / "inputs.json",
        dict(
            files=inputs,
            seconds=time.monotonic() - start,
            free=shutil.disk_usage(out).free,
        ),
    )


def geometry(g):
    y, x = g.YC.values, g.XC.values
    idx = np.where(
        (y >= 48) & (y <= 56) & (x >= -45) & (x <= -30) & (g.hFacC.values[0] > 0)
    )
    corners = np.stack([g[k].values[idx] for k in ("XC_bnds", "YC_bnds")], axis=-1)
    h = []
    with xr.open_dataset(NATIVE) as native, xr.open_dataset(E3) as e3:
        for poly in corners:
            xy, w = quadrature(poly, 16)
            values = native.H.values[sample(native, xy)]
            require(
                np.all(values > 0) and np.all(e3.active.values[sample(e3, xy)]),
                "support changed",
            )
            h.append(w @ values / w.sum())
    h = np.array(h)
    z = -g.Zp1.values.astype(float)
    wet = g.hFacC.values[(slice(None), *idx)].astype(float)
    require(
        len(h) == 195 and np.all(np.searchsorted(z, h) < (wet > 0).sum(0)), "bottom"
    )
    weights = np.stack([layer_weights(z, h), z[1:, None] <= h, z[:-1, None] < h])
    geo = xr.Dataset(coords={"cut": CUTS, "cell": np.arange(len(h))})
    for k, v in zip(
        ["tile", "j", "i", "longitude", "latitude", "area", "H", "depth"],
        [
            *idx,
            x[idx],
            y[idx],
            g.rA.values[idx].astype(float),
            h,
            g.Depth.values[idx].astype(float),
        ],
    ):
        geo[k] = ("cell", v)
    geo["corners"] = (("cell", "vertex", "xy"), corners)
    geo["fraction"] = (("cut", "level", "cell"), weights)
    geo["dz"] = (("level", "cell"), wet * g.drF.values.astype(float)[:, None])
    geo["interfaces"] = ("edge", z)
    geo["reference_h"] = (("cut", "cell"), (weights * geo.dz.values).sum(1))
    return geo


def neighbours(t, j, i):
    """Canonical face indices in P's two-tile box; -1 denotes exterior."""
    links = np.full((4, len(i)), -1)
    pending = {}
    for n, (tile, y, x) in enumerate(zip(t, j, i)):
        north = ("u", 2, 89 - x, 0) if tile == 10 and y == 89 else ("v", tile, y + 1, x)
        for side, key in enumerate(
            [("u", tile, y, x), ("u", tile, y, x + 1), ("v", tile, y, x), north]
        ):
            if key in pending:
                other, m = pending.pop(key)
                require(other % 2 != side % 2, "face orientation")
                links[side, n] = m
                links[other, m] = n
            else:
                pending[key] = (side, n)
    return links


def gather(g, geo, files, seconds):
    t, j, i = [geo[k].values for k in ("tile", "j", "i")]
    a, h, depth, z, dz, w = [
        geo[k].values for k in ("area", "H", "depth", "interfaces", "dz", "fraction")
    ]

    def cell(ds, key):
        return ds[key].values[0, ..., t, j, i].T.astype(float)

    def column(v):
        return np.stack([weighted_column(v, f) for f in w])

    seam = np.flatnonzero((t == 10) & (j == 89))
    ids = {key: n for n, key in enumerate(zip(t, j, i))}
    partner = [ids.get((2, 89 - i[n], 0)) for n in seam]
    pairs = [(n, m) for n, m in zip(seam, partner) if m is not None]
    require(len(seam) == 13 and len(pairs) > 0, "seam coverage")
    links = neighbours(t, j, i)
    parts = {}

    def vertical(v):
        return column(np.vstack([v[1:], np.zeros_like(v[:1])]) - v)

    def flux(ds, keys, volume=False):
        faces = []
        for key, mask, metric in zip(keys, ["hFacW", "hFacS"], ["dyG", "dxG"]):
            f = np.where(g[mask].values > 0, ds[key].values[0], 0).astype(float)
            if volume:
                f *= g.drF.values.astype(float)[:, None, None, None] * g[metric].values
            faces.append(f)
        cross = region_faces(*faces, t, j, i)
        require(np.isfinite(cross).all(), "wet face")
        for n, m in pairs:
            require(
                np.array_equal(-cross[3, :, n] + cross[0, :, m], np.zeros(len(dz))),
                "seam",
            )
        v = cell(ds, keys[2])
        if not volume:
            v /= a
        lateral = column((cross[0] - cross[1] + cross[2] - cross[3]) / a)
        unit = 1 if volume else RHO_CP
        prefix = {"ADVx_TH": "adv", "DFxE_TH": "diff", "UVELMASS": "volume"}[keys[0]]
        external = np.zeros_like(lateral)
        step = np.zeros_like(lateral)
        for side, nb in enumerate(links):
            signed = cross[side] * (-1) ** side / a
            external += column(signed) * (nb < 0)
            step += (np.maximum(w - w[:, :, nb], 0) * signed).sum(1) * (nb >= 0)
        shared = (lateral - external - step) * a
        require(
            np.all(abs(shared.sum(1)) <= 1e-10 * np.maximum(1, abs(shared).sum(1))),
            "shared faces",
        )
        parts[prefix + "_external"] = external * unit
        parts[prefix + "_step"] = step * unit
        parts[prefix + "_top"] = -v[0] * unit
        return lateral, vertical(v), -v[0]

    adv, vert, atop = flux(files["flux"], ["ADVx_TH", "ADVy_TH", "ADVr_TH"])
    lat, exp, _ = flux(files["flux"], ["DFxE_TH", "DFyE_TH", "DFrE_TH"])
    imp = vertical(cell(files["flux"], "DFrI_TH") / a)
    vl, vv, _ = flux(files["volume"], ["UVELMASS", "VVELMASS", "WVELMASS"], True)
    sw = cell(files["surface"], "oceQsw")
    decay = 0.62 * np.exp(-z / 0.6) + 0.38 * np.exp(-z / 20)
    decay[np.flatnonzero(g.Z.values < -200)[0] :] = 0
    q = np.stack(
        [
            adv * RHO_CP,
            vert * RHO_CP,
            lat * RHO_CP,
            exp * RHO_CP,
            imp * RHO_CP,
            w[:, 0] * (cell(files["surface"], "TFLUX") - sw),
            column(np.diff(-decay)[:, None] * sw),
        ]
    )
    states = []
    for n in (0, 1):
        eta = cell(files[f"ssh{n}"], "ETAN")
        s = 1 + eta / depth
        theta = cell(files[f"snap{n}"], "THETA")
        thick = column(dz * s)
        heat = column(dz * (s * theta)) * RHO_CP
        adj = (
            weighted_column(s * theta, dz * (layer_weights(z, (h + eta) / s) - w[0]))
            * RHO_CP
        )
        # P fixes the base at -H in the datum. Constant H below the
        # instantaneous surface is a distinct endpoint-only sensitivity.
        moving = (
            weighted_column(s * theta, dz * (layer_weights(z, h / s) - w[0])) * RHO_CP
        )
        states.append(
            dict(
                T=heat / (RHO_CP * thick),
                C=heat,
                h=thick,
                eta=eta,
                physical_delta_C=adj,
                surface_following_delta_C=moving,
            )
        )

    def rate(k):
        return (states[1][k] - states[0][k]) / seconds

    raw = rate("C") - q.sum(0)
    vr = rate("h") - vl - vv
    result = dict(zip(HEAT, [*q, raw]))
    result.update(parts)
    result["surface_following_adjustment"] = rate("surface_following_delta_C")
    result["implicit_top"] = -cell(files["flux"], "DFrI_TH")[0] * RHO_CP / a
    result.update(zip(VOL, [vl, vv, vr]))
    result.update(
        storage=rate("C"),
        volume_storage=rate("h"),
        advection=q[0] + q[1],
        vertical_diffusion=q[3] + q[4],
        surface=q[5] + q[6],
        mean_theta=column(cell(files["mean"], "THETA") * dz) / geo.reference_h.values,
        physical_adjustment=rate("physical_delta_C"),
        lower_advection=q[1] - atop * RHO_CP,
    )
    require(
        all(np.isfinite(v).all() for d in [result, *states] for v in d.values()),
        "finite support",
    )
    return states, result, len(pairs)


def gates(values, area):
    ans = {}
    for k, lim in [("heat_residual", 0.001), ("volume_residual", 1e-10)]:
        rms = np.sqrt(np.average(values[k] ** 2, axis=-1, weights=area))
        require(np.all(rms < lim), (k, rms))
        ans[k + "_rms"] = rms.tolist()
    return ans


def pilot_check(geo, values, checks):
    pilot = json.loads(PILOT.read_text())
    a = geo.area.values
    for n, key in enumerate(CUTS):
        ref = pilot[key]
        for k, v in ref["terms_W_m2"].items():
            np.testing.assert_allclose(
                np.average(values[k][n], weights=a), v, rtol=0, atol=1e-9
            )
        for k, unit in [("heat_residual", "W_m2"), ("volume_residual", "m_s")]:
            np.testing.assert_allclose(
                checks[k + "_rms"][n], ref[k + "_RMS_" + unit], rtol=1e-6, atol=1e-19
            )
        vol = a * geo.reference_h.values[n]
        np.testing.assert_allclose(
            np.average(values["mean_theta"][n], weights=vol),
            ref["mean_THETA_degC"],
            atol=1e-11,
            rtol=0,
        )
        np.testing.assert_allclose(vol.sum(), ref["region_volume_m3"], rtol=1e-12)
    np.testing.assert_allclose(
        np.average(values["physical_adjustment"], weights=a),
        pilot["physical_cut_endpoint_adjustment_W_m2"],
        atol=1e-10,
        rtol=0,
    )


def reconstruct(out):
    start = time.monotonic()
    files = json.loads((out / "inputs.json").read_text())["files"]

    def find(prefix):
        (p,) = [Path(k) for k in files if Path(k).name.startswith(prefix)]
        return p

    history = []
    monthly = []
    with (
        xr.open_dataset(find("GRID_GEOMETRY")) as g,
        (out / "monthly.jsonl").open("x") as journal,
    ):
        geo = geometry(g)
        area = geo.area.values
        durations = np.diff(DATES) / np.timedelta64(1, "s")
        for n, seconds in enumerate(durations):
            date = str(DATES[n])[:7]
            with ExitStack() as stack:

                def load(prefix):
                    return stack.enter_context(xr.open_dataset(find(prefix)))

                ds = {
                    k: load(prefix + "_mon_mean_" + date)
                    for k, prefix in zip(
                        ["mean", "surface", "flux", "volume"],
                        [
                            "OCEAN_TEMPERATURE_SALINITY",
                            "OCEAN_AND_ICE_SURFACE_HEAT_FLUX",
                            "OCEAN_3D_TEMPERATURE_FLUX",
                            "OCEAN_3D_VOLUME_FLUX",
                        ],
                    )
                }
                for offset in (0, 1):
                    for key, prefix in [
                        ("ssh", "SEA_SURFACE_HEIGHT"),
                        ("snap", "OCEAN_TEMPERATURE_SALINITY"),
                    ]:
                        ds[key + str(offset)] = load(
                            prefix + "_snap_" + str(DATES[n + offset])[:10]
                        )
                states, v, pairs = gather(g, geo, ds, seconds)
            checks = gates(v, area)
            if not n:
                pilot_check(geo, v, checks)
                history.append(states[0])
                print("Pilot passed", flush=True)
            for k, val in states[0].items():
                require(np.array_equal(history[-1][k], val), k)
            history.append(states[1])
            monthly.append(v)
            record = dict(
                month=date,
                seconds=seconds,
                seam_pairs=pairs,
                **checks,
                area_mean={
                    k: np.average(x, axis=-1, weights=area).tolist()
                    for k, x in v.items()
                },
                max_abs={k: np.abs(x).max(axis=-1).tolist() for k, x in v.items()},
            )
            journal.write(json.dumps(record, allow_nan=False) + "\n")
            journal.flush()
            if (n + 1) % 12 == 0:
                print(date, flush=True)
    geo = geo.assign_coords(boundary=DATES, month=DATES[:-1])
    geo["seconds"] = ("month", durations)
    for dim, rows in [("boundary", history), ("month", monthly)]:
        for key, x in rows[0].items():
            geo[key] = (
                (dim, "cut", "cell") if x.ndim == 2 else (dim, "cell"),
                np.stack([r[key] for r in rows]),
            )
    for key in geo.data_vars:
        geo[key].attrs["units"] = (
            "m"
            if key in ["H", "depth", "dz", "reference_h", "h", "eta", "interfaces"]
            else "m2"
            if key == "area"
            else "degree_C"
            if key in ["T", "mean_theta"]
            else "J m-2"
            if key in ["C", "physical_delta_C"]
            else "m s-1"
            if "volume" in key
            else "degrees"
            if key in ["longitude", "latitude", "corners"]
            else "s"
            if key == "seconds"
            else "1"
            if key in ["tile", "j", "i", "fraction"]
            else "W m-2"
        )
    geo.surface_following_delta_C.attrs["units"] = "J m-2"
    geo.attrs.update(
        sign="positive convergence warms; vertical upward; corners lon,lat",
        runtime_seconds=time.monotonic() - start,
    )
    geo.to_netcdf(out / "native.nc")
