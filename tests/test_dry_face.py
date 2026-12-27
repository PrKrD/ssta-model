"""Audit-only F10 regression: the oracle is independent of net transport."""

import shutil

import numpy as np
import pytest

from ssta_model.analysis import dry_face as audit
from ssta_model.core.advection_acceleration import load_kernel
from ssta_model.physics.masked_advection import MaskedMUSCL, WetFaces


def production(source, data, kernel):
    return MaskedMUSCL(
        data["area"] * data["H"],
        data["core"],
        data["east"],
        data["south"],
        connectivity=WetFaces(source["ocean"], data["mapping"]),
        kernel=kernel,
    )


@pytest.fixture(scope="module")
def kernel(tmp_path_factory):
    if shutil.which("cc"):
        return load_kernel(tmp_path_factory.mktemp("a02"))[0]
    return None


def test_legacy_wall_characterization(kernel):
    rows = audit.synthetic(kernel)
    assert [r["east_K"] for r in rows] == [0.5, 0, 0, 0]
    assert [r["after_K"] for r in rows] == pytest.approx([-0.026252, 0, 0, 0], abs=5e-7)
    for r in rows:
        assert r["closed_m3_s"] == 0 and r["open_m3_s"] > 0
        assert r["relative"] < 1e-12


def test_production_wall(kernel):
    rows = audit.synthetic(kernel, candidate=production)
    for a, b in zip(rows[2:4], rows[4:], strict=True):
        assert b == dict(a, mode="production")
        assert b["east_K"] == b["rate_K_s"] == b["after_K"] == 0
        assert not b["eligible"]


@pytest.mark.parametrize("axis,sign", [(1, 1), (1, -1), (0, 1), (0, -1)])
@pytest.mark.parametrize("kind", ["dry", "partial", "full", "zero", "cancel", "fringe"])
def test_directional_oracle(kernel, axis, sign, kind):
    lat = 45 - 0.25 * np.arange(16)
    wet = np.ones((16, 1440), bool)
    # Both zonal directions put the test interface across the periodic seam.
    donor = (4, 0 if sign == 1 else 719)
    n = 2 * donor[axis]
    behind = (n - 1 if sign == 1 else n + 2) % wet.shape[axis]
    first = 2 * donor[1 - axis]

    def points(k):
        return (slice(first, first + 2), k) if axis else (k, slice(first, first + 2))

    loc = points(behind)
    depth = np.full(wet.shape, 100.0)
    depth[loc] = 50
    vel = np.full(wet.shape, 0.1 * sign)
    if kind == "dry":
        wet[loc] = False
    if kind == "partial":
        wet[loc][0] = False
    if kind in ("zero", "cancel"):
        for k in (behind, (behind + sign) % wet.shape[axis]):
            vel[points(k)] = 0 if kind == "zero" else [0.1, -0.1]
    area = np.full(wet.shape, 1.0e8)
    u, v = (vel, np.zeros_like(vel)) if axis else (np.zeros_like(vel), -vel)
    source = dict(
        latitude=lat,
        longitude=np.arange(1440) * 0.25,
        area=area,
        H=depth,
        active=wet,
        ocean=wet,
    )
    source.update(audit.supported_geometry(lat, area, depth, u, v, wet, wet))
    data = audit.aggregate(source)
    shape = data["core"].shape

    def at(offset):
        pair = list(donor)
        pair[axis] = (pair[axis] + offset * sign) % shape[axis]
        return tuple(pair)

    if kind == "fringe":
        data["core"][at(-1)] = False
    faces = audit.oracle(source, data)
    position = at(-1 if sign == 1 else 0)
    count, water, gross = faces[1 - axis]
    assert count[position] == 2 and water[position] == {"dry": 0, "partial": 1}.get(
        kind, 2
    )
    if kind in ("zero", "cancel", "dry"):
        assert data["east" if axis else "south"][position] == 0
        assert bool(gross[position]) == (kind == "cancel")
    old, ref = audit.grids(data, faces, kernel)
    corrected = production(source, data, kernel)
    for key in ["slope_x", "slope_y", "outward", "flux", "divergence", "absolute_rate"]:
        np.testing.assert_array_equal(getattr(corrected, key), getattr(ref, key))
    np.testing.assert_array_equal(old.flux, ref.flux)
    np.testing.assert_array_equal(
        old.slope_y if axis else old.slope_x, ref.slope_y if axis else ref.slope_x
    )
    i, j = [np.ravel_multi_index(at(k), shape) for k in (0, 1)]
    f = np.flatnonzero(
        (old.native_left == min(i, j)) & (old.native_right == max(i, j))
    ).item()
    for gradient in (-2.0, -0.125, 0.25, 1.0):
        for mode in ["monotone", "extreme", "constant"]:
            field = np.zeros(shape)
            field[at(1)] = gradient
            field[at(-1)] = -gradient if mode == "monotone" else gradient
            if mode == "constant":
                field[:] = gradient
            for grid in (old, ref, corrected):
                t = field.ravel()[grid.active]
                g = (np.full(grid.open.sum(), gradient if mode == "constant" else 0.0),)
                q, r, res = audit.evaluate(grid, t, g)
                expected = (
                    gradient / 2
                    if mode == "monotone"
                    and kind != "fringe"
                    and not (kind == "dry" and grid is not old)
                    else 0.0
                )
                if mode == "constant":
                    expected = gradient
                    np.testing.assert_array_equal(r, 0)
                assert q[f] == expected
                assert abs(res) <= 1e-12 * max(1.0, abs(grid.flux * q).sum())
