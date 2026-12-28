"""Load authenticated February 2009 inputs without rebuilding any parent cache."""

from pathlib import Path
from types import SimpleNamespace

import numpy as np
import xarray as xr

from ssta_model import historical_transport as ht
from ssta_model.data.prepare import checksum
from ssta_model.physics.masked_advection import MaskedMUSCL, WetFaces
from ssta_model.physics.paired_exchange import paired_exchange

from . import connectivity_pair as p
from .regional_mesh import verify


def load(inputs):
    root = Path("data/processed/cnes_cls22_candidate")
    with xr.open_dataset(root / "supplied_north_native.nc") as src:
        n = SimpleNamespace(
            lat=src.latitude.values,
            area=src.area.values.ravel(),
            active=src.active.values.ravel().astype(bool),
            ocean=src.ocean.values.ravel().astype(bool),
        )
    (cache,) = [
        Path(k).parent for k in inputs if "/preview/" in k and k.endswith("north.npz")
    ]
    data, g, _ = ht.load_cached(cache, "north")
    n.mapping = data["native_mapping"].ravel()
    wet = WetFaces(n.ocean.reshape(-1, 1440), data["native_mapping"])
    with xr.open_dataset(root / "E3_north_coarse.nc") as ds:
        for k in ["core", "east", "south"]:
            data[k] = ds[k].values.astype(bool if k == "core" else float)
        for k in ["area", "H", "active", "longitude", "latitude"]:
            np.testing.assert_array_equal(ds[k], data[k])
    args = (data["area"] * data["H"], data["core"], data["east"], data["south"])
    grid = MaskedMUSCL(*args, connectivity=wet)
    exchange = paired_exchange(grid, data["area"], data["H"])
    execution = p.read(p.B / "B0/north/2009-02/execution.json")
    provider = p.b.provider(Path("."), "north")
    assert (
        execution["index"] == 13
        and execution["month"] == "2009-02"
        and not execution["control"]
    )
    assert execution["forcing_identity"] == provider.identity and execution[
        "configuration_sha256"
    ] == checksum(p.b.CONFIG)
    assert execution["geometry_identity"] == p.b.geometry_identity(
        dict(data=data, exchange=exchange)
    )
    assert (
        execution["prescribed_source_identity"]
        == p.b.SubsurfaceSource(Path("."), "north", dict(data=data), False).identity
    )
    physics = p.read(p.B / "definition.json")["configuration"]["physics"]
    assert [physics[k] for k in ("rho", "cp", "gamma", "kappa")] == [
        1025,
        3990,
        16.072239642825945,
        1000,
    ]
    atm, ek = provider(13)
    with xr.open_dataset(p.B / "B0/north/2009-02/states.nc") as ds:
        np.testing.assert_array_equal(ds.elapsed_seconds, np.arange(57) * 43200)
        hist = ds.temperature_anomaly.values.reshape(57, -1)
    np.testing.assert_array_equal(
        hist[0], p.field(p.B / "B0/north/2009-01/states.nc").ravel()
    )
    control = np.array(
        [p.field(p.B / f"control/north/2009-0{i}/states.nc").ravel() for i in [1, 2]]
    )
    m = xr.load_dataset("runs/scientific_analysis/v04q3/final/matched.nc")
    np.testing.assert_array_equal(
        m.boundary.values[12:14],
        np.array(["2009-02-01", "2009-03-01"], dtype="datetime64[ns]"),
    )
    np.testing.assert_array_equal(
        hist[[0, -1]][:, m.node.values], m.B0_native.values[12:14]
    )
    verify(hist[[0, -1]][:, m.node.values] @ m.model_map.values.T, m.B0.values[12:14])
    _, rep = np.unique(g.mapping, return_index=True)
    left, r = g.active[rep[g.left]], g.active[rep[g.right]]
    coeff = np.zeros((2, grid.shape[0] * 720))
    for k, step in enumerate([1, 720]):
        use = abs(r - left) == step
        coeff[k, np.minimum(left, r)[use]] = 1000 * g.conductance[use]
    with np.load(p.A / "north.npz") as z:
        length = z["supported_length_m"][[1, 3]].reshape(2, -1)
    c = SimpleNamespace(
        lat=data["latitude"],
        lon=data["longitude"],
        volume=args[0].ravel(),
        area=data["area"].ravel(),
        active=data["active"].ravel(),
        core=data["core"].ravel(),
        h=data["H"].ravel(),
        div=exchange["divergence_m3_s"].ravel(),
        flux=np.array(args[2:]).reshape(2, -1),
        g=coeff,
        length=length,
        wet=np.array([wet.east, wet.south]).reshape(2, -1),
        hist=hist,
        control=control,
        atm=atm.ravel(),
        ek=np.nan_to_num(ek.ravel()),
        grids=dict(legacy=MaskedMUSCL.legacy(*args), parent=grid),
    )
    return c, n, m
