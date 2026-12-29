"""Manufactured fields and independently pinned, read-only snapshot selection."""

import ctypes
import json
import tomllib
from pathlib import Path

import numpy as np
import xarray as xr

from ssta_model.analysis import dry_face as audit
from ssta_model.analysis.reference_cases import B_SEAL, BROOT, verified
from ssta_model.data.annual24 import PAIRS, load_pair
from ssta_model.expanded_annual_forcing import AnnualForcing
from ssta_model.fixed_layer_baseline import geometry_identity
from ssta_model.physics.masked_advection import MaskedMUSCL, WetFaces
from ssta_model.physics.paired_exchange import paired_exchange

from .common import PLAN


def synthetic(n, m, variant):
    y, x = np.indices((n, m))
    lat = np.linspace(90, 20, n)
    lon = np.arange(m) * 360.0 / m
    area = 1e9 * (1 + 0.2 * y / n + 0.1 * x / m)
    h = (20.0 if variant == "thin" else 50.0) + 10.0 * x / m + 5.0 * y / n
    active = np.ones_like(y, bool)
    core = (y > 0) & (y < n - 1) & (x > 0) & (x < m - 1)
    if variant == "fragment":
        core &= x % 4 != 0
    if variant == "sparse":
        active[(y > 0) & (x % 4 == 0)] = False
        core &= active
    wet = WetFaces(active)
    east = wet.east.astype(float) * (1 + 0.1 * np.sin(np.deg2rad(lon)))
    south = np.zeros_like(east)
    vol = area * h
    base = MaskedMUSCL(vol, core, east, south, connectivity=wet)
    east *= (0.7 if variant == "fast" else 0.1) / (21600 * base.absolute_rate.max())
    t = np.where(
        active,
        1 + 0.2 * np.sin(np.deg2rad(lon)) * np.cos(np.deg2rad(lat[:, None])),
        np.nan,
    )
    t[0] = 1.0
    d = dict(
        H=h,
        area=area,
        latitude=lat,
        longitude=lon,
        active=active,
        core=core,
        east=east,
        south=south,
    )
    return (
        d,
        active,
        None,
        {"synthetic": (t, t, t + 0.1, lambda: np.where(active, 10.0 + x / m, np.nan))},
        {},
    )


def verify_sum(field, scores, maps):
    # Independent ordered scalar products. NEON einsum fuses multiply-add.
    plain = sum(pc * v for pc, v in zip(scores, maps, strict=True))
    if np.array_equal(field, plain, equal_nan=True):
        return "separate"
    fma = ctypes.CDLL(None).fma
    fma.argtypes = [ctypes.c_double] * 3
    fma.restype = ctypes.c_double
    value = np.zeros(field.shape)
    for pc, v in zip(scores, maps, strict=True):
        value = np.fromiter(
            (fma(pc, x, y) for x, y in zip(v.flat, value.flat, strict=True)),
            float,
            count=v.size,
        ).reshape(field.shape)
    np.testing.assert_array_equal(field, value)
    return "fused"


def retained(h):
    files = {}

    def signed(p, digest):
        return verified(Path("."), p, digest, files)

    def read(p):
        return json.loads(p.read_bytes())

    manifest = read(signed(BROOT / "integrity.json", B_SEAL))

    def sealed(p):
        return signed(p, manifest[str(p)])

    def load(p):
        with xr.open_dataset(p) as ds:
            return {k: v.values for k, v in ds.variables.items()}

    exec_record = read(sealed(BROOT / "B0" / h / "2008-02/execution.json"))
    selection = exec_record["source_selection"]
    assert (
        selection["source"] == "cnes_cls22_supplied"
        and selection["support"] == "e3_complete_known_faces"
    )
    folder = Path("data/processed/cnes_cls22_candidate")
    signed(folder / "provenance.json", selection["candidate_manifest_sha256"])

    def source(name):
        p = folder / name
        return load(signed(p, selection["files"][str(p)]))

    native = source(f"supplied_{h}_native.nc")
    for k in ("active", "ocean", "faces", "core"):
        native[k] = native[k].astype(bool)
    saved = source(f"E3_{h}_coarse.nc")
    d = audit.aggregate(native)
    for k in ("area", "latitude", "longitude", "active", "core", "H", "east", "south"):
        np.testing.assert_array_equal(d[k], saved[k])
    wet = WetFaces(native["ocean"], d["mapping"])
    faces = audit.oracle(native, d)
    for axis, mask in enumerate((wet.east, wet.south)):
        np.testing.assert_array_equal(mask, faces[axis][1] > 0)
    g = MaskedMUSCL(
        d["area"] * d["H"], d["core"], d["east"], d["south"], connectivity=wet
    )
    ex = paired_exchange(g, d["area"], d["H"])
    for k in ("lambda", "divergence_m3_s", "up_m3_s", "down_m3_s"):
        np.testing.assert_array_equal(ex[k], saved[k])
    assert (
        geometry_identity(dict(data=d, exchange=ex)) == exec_record["geometry_identity"]
    )
    external = read(sealed(BROOT / "external_inputs.json"))
    (key,) = [p for p in external if "/preview/" in p and p.endswith("/" + h + ".npz")]
    relative = (
        Path("runs/application_cache/preview") / Path(key).parent.name / Path(key).name
    )
    from ssta_model.data.preview import projected_diffusion

    projection = projected_diffusion(native, d, 1.0)
    with np.load(signed(relative, external[key])) as cache:
        for name in (
            "active",
            "mapping",
            "area",
            "mass",
            "left",
            "right",
            "conductance",
        ):
            np.testing.assert_array_equal(
                getattr(projection, name), cache["diffusion_" + name]
            )
    d["native"] = native
    basis = tomllib.loads(
        Path("configs/v03b2_expanded_annual_forcing.toml").read_text()
    )["inputs"][h + "_basis"]
    months = np.arange("2008-02", "2009-03", dtype="datetime64[M]")
    pcs, a, e = load_pair(Path("."), h, basis, months)
    files["annual24"] = PAIRS[h]
    provider = AnnualForcing(pcs, a, e, {})
    mask = d["active"]
    assert mask.shape == (141, 720)
    np.testing.assert_array_equal(mask, np.isfinite(a[0]))

    def state(phase, m):
        initial = str(m) == "2008-01"
        p = (
            BROOT / f"initial_{h}.nc"
            if initial
            else BROOT / phase / h / str(m) / "states.nc"
        )
        with xr.open_dataset(sealed(p)) as ds:
            for k in ("latitude", "longitude"):
                np.testing.assert_array_equal(ds[k], d[k])
            t = ds.temperature_anomaly
            assert t.dtype == np.float64
            if initial:
                values = t.values
                assert not values[mask].any()
            else:
                assert ds.time.values[-1] == m + 1 and t.units == "K"
                values = t.values[-1]
            np.testing.assert_array_equal(np.isfinite(values), mask)
            return values

    cases = {}
    for month in PLAN["months"]:
        m = np.datetime64(month, "M")
        i = int(np.searchsorted(months, m))
        for field, maps in zip(provider(i), (a, e), strict=True):
            files.setdefault("arithmetic", []).append(verify_sum(field, pcs[i], maps))

        def heat(index=i):
            atm, ek = provider(index)
            return atm + ek

        cases[month] = (
            state("B0", m - 1),
            state("control", m - 1),
            state("control", m),
            heat,
        )
    return d, native["ocean"], d["mapping"], cases, files
