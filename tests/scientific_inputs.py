"""Array-only portable qualification input; never a historical case."""

import numpy as np

from ssta_model import b_case as b
from ssta_model.data.annual24 import AnnualForcing
from ssta_model.physics.horizontal_diffusion import build_diffusion
from ssta_model.physics.masked_advection import MaskedMUSCL, WetFaces
from ssta_model.physics.paired_exchange import paired_exchange

MONTHS = np.arange("2008-01", "2008-04", dtype="datetime64[M]")


def inputs(h, kernel):
    north = h == "north"
    y, x = np.indices((6, 12))
    area = 1e8 * (1 + (x + y) / 100)
    depth = 50.0 + x + 2 * y
    active = np.ones(area.shape, bool)
    active[5 if north else 0, 0] = False
    core = np.zeros_like(active)
    core[2:4, 3:9] = True
    lat = (90.0 if north else -85.0) - np.arange(6)
    lon = np.arange(12) * 30.0
    east = np.zeros_like(area)
    east[2:4, 2:9] = 100.0
    east[2, 5] = 200.0
    south = np.zeros_like(area)
    grid = MaskedMUSCL(
        area * depth, core, east, south, kernel=kernel, connectivity=WetFaces(active)
    )
    exchange = paired_exchange(grid, area, depth)
    np.testing.assert_array_equal(grid.divergence, [0, 0, 100, -100, 0, 0] + [0] * 6)
    d = dict(
        area=area,
        H=depth,
        latitude=lat,
        longitude=lon,
        active=active,
        core=core,
        east=east,
        south=south,
    )
    item = dict(
        data=d,
        geometry=build_diffusion(lat, lon, area, depth, active, 1.0),
        grid=grid,
        exchange=exchange,
        circulation_selection=dict(source="synthetic", support="wet-core"),
    )
    pcs = np.zeros((3, 24))
    pcs[:, 0] = [np.nan, 1.0, 2.0] if north else [np.nan, 3.0, 4.0]
    maps = np.zeros((24, 6, 12))
    ek = maps.copy()
    maps[0] = 10 + x + y
    ek[0] = 1 + y
    maps[:, ~active] = ek[:, ~active] = np.nan
    f = AnnualForcing(
        pcs,
        maps,
        ek,
        dict(
            synthetic=True,
            hemisphere=h,
            months=MONTHS.astype(str).tolist(),
            arrays=list(map(b.fingerprint, (pcs, maps, ek))),
        ),
    )
    return item, f
