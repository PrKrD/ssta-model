"""Irregular supported-core topology, not the scientific source datasets."""

import numpy as np
import pytest

from ssta_model.physics.advection import TransportGrid
from ssta_model.physics.masked_advection import MaskedMUSCL, supported_geometry


def test_packed_matches_existing_rectangular_muscl():
    rng = np.random.default_rng(3)
    shape = (8, 12)
    core = np.zeros(shape, bool)
    core[2:-2, 2:-2] = True
    volume = 100 + rng.random(shape)
    east = rng.uniform(-0.1, 0.1, shape)
    south = rng.uniform(-0.1, 0.1, shape)
    field = rng.random(shape)
    packed = MaskedMUSCL.idealized(volume, core, east, south)
    regular = TransportGrid(volume[2:-2, 2:-2], east[2:-2, 1:-2], south[1:-2, 2:-2])
    a, info = packed.step(
        field, 300, lambda seconds: (np.full(packed.open.sum(), 0.3),)
    )
    b, other = regular.advance(
        field[2:-2, 2:-2],
        300,
        lambda seconds: tuple(np.full(n, 0.3) for n in [4, 4, 8, 8]),
        "muscl",
        cfl=0.25,
    )
    np.testing.assert_allclose(a[core].reshape(4, 8), b, atol=3e-15, rtol=0)
    np.testing.assert_array_equal(a[~core], field[~core])
    assert info["relative_budget_residual"] < 1e-12
    assert other["relative_budget_residual"] < 1e-12


def test_periodic_constant_and_closed_content_variable_volume():
    rng = np.random.default_rng(4)
    shape = (6, 14)
    core = np.ones(shape, bool)
    volume = 10 + rng.random(shape)
    east = np.ones(shape) * 0.1
    south = np.zeros(shape)
    grid = MaskedMUSCL.idealized(volume, core, east, south)
    assert not grid.open.any()
    constant, _ = grid.step(np.ones(shape) * 2, 200, lambda seconds: (np.array([]),))
    np.testing.assert_array_equal(constant, 2)
    initial = np.zeros(shape)
    initial[:, -2:] = 1
    result, info = grid.step(initial, 200, lambda seconds: (np.array([]),))
    assert result[:, :2].mean() > 0  # Crossed the 0/360 seam.
    assert result.min() >= -1e-14 and result.max() <= 1 + 1e-14
    assert abs(np.sum(volume * (result - initial))) < 1e-11
    assert info["relative_budget_residual"] < 1e-12


def test_divergent_uniform_open_and_unknown_face_rejection():
    rng = np.random.default_rng(5)
    shape = (8, 12)
    core = np.zeros(shape, bool)
    core[2:-2, 2:-2] = True
    volume = 10 + rng.random(shape)
    east, south = rng.normal(size=(2, *shape)) * 0.1
    grid = MaskedMUSCL.idealized(volume, core, east, south)
    new, info = grid.step(
        np.full(shape, 3.0), 100, lambda seconds: (np.full(grid.open.sum(), 3.0),)
    )
    np.testing.assert_array_equal(new, 3.0)
    assert info["relative_budget_residual"] < 1e-12
    east[3, 3] = np.nan
    with pytest.raises(ValueError, match="Unknown face"):
        MaskedMUSCL.idealized(volume, core, east, south)


@pytest.mark.parametrize("north", [50.0, -40.0])
def test_coastline_not_missing_ocean_and_source_latitude_limits(north):
    shape = (14, 1440)
    lat = north - np.arange(shape[0]) * 0.25
    ocean = np.ones(shape, bool)
    ocean[7, 100] = False
    active = ocean.copy()
    depth = np.full(shape, 100.0)
    u, v = np.ones(shape) * 0.1, np.ones(shape) * 0.2
    u[:3] = np.nan  # Unsupported source latitudes remain ocean, not coast.
    geom = supported_geometry(lat, np.ones(shape) * 1e8, depth, u, v, ocean, active)
    assert geom["east"][7, 99] == 0
    assert np.isnan(geom["east"][1, 99])
    assert not geom["core"][:5].any()
    assert geom["core"][7, 0] and geom["core"][7, -1]
    assert geom["south"][7, 0] < 0  # v northward, latitude indices southward.
    assert not geom["core"][7, 100]
    assert not np.any(geom["core"] & geom["original_physics_only"])


def test_missing_open_boundary_temperature_is_rejected():
    shape = (5, 8)
    core = np.zeros(shape, bool)
    core[1:-1, 2:-2] = True
    grid = MaskedMUSCL.idealized(np.ones(shape), core, np.ones(shape), np.zeros(shape))
    with pytest.raises(ValueError, match="Unsupported baseline"):
        grid.step(
            np.ones(shape), 1, lambda seconds: (np.full(grid.open.sum(), np.nan),)
        )


def test_inactive_nan_does_not_propagate_into_supported_core():
    shape = (7, 12)
    core = np.zeros(shape, bool)
    core[2:-2, 2:-2] = True
    grid = MaskedMUSCL.idealized(
        np.ones(shape) * 100, core, np.ones(shape), np.zeros(shape)
    )
    field = np.where(core, 1.0, np.nan)
    result, _ = grid.step(field, 1000, lambda s: (np.ones(grid.open.sum()),))
    np.testing.assert_array_equal(result[core], 1.0)
    assert np.isnan(result[~core]).all()


def test_zero_transport_is_exact_with_irregular_core():
    shape = (6, 12)
    core = np.zeros(shape, bool)
    core[1:-1, 2:-2] = True
    core[3, 4] = False
    grid = MaskedMUSCL.idealized(
        np.ones(shape) * 100, core, np.zeros(shape), np.zeros(shape)
    )
    field = np.arange(np.prod(shape), dtype=float).reshape(shape)
    new, info = grid.step(field, 31 * 86400, lambda seconds: (np.array([]),))
    np.testing.assert_array_equal(new, field)
    assert info["substeps"] == 1 and info["content_change_K_m3"] == 0
