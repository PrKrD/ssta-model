"""Controlled verification of the S01 snapshot workflow, without integration."""

import numpy as np
import pytest
import xarray as xr

from ssta_model.analysis.transport_tendencies import (
    aligned_indices,
    independent_interior,
    snapshot,
    statistics,
)
from ssta_model.data.preview_history import BASELINE_MONTHS
from ssta_model.physics.masked_advection import MaskedMUSCL
from ssta_model.physics.paired_exchange import paired_exchange


def example(flow=1):
    shape = (7, 12)
    core = np.zeros(shape, bool)
    core[1:6, 2:10] = True
    area, depth = np.full(shape, 100.0), np.full(shape, 2.0)
    east = np.full(shape, float(flow))
    east[3, 5] *= 2
    grid = MaskedMUSCL.idealized(area * depth, core, east, np.zeros(shape))
    rate = paired_exchange(grid, area, depth)["lambda"].ravel()[grid.active]
    return grid, rate


def test_zero_flow_and_constant_matching_boundary():
    grid, rate = example(0)
    field = np.arange(84.0).reshape(grid.shape)
    values, residual = snapshot(grid, field, np.zeros(len(grid.outward)), rate)
    np.testing.assert_array_equal(values, 0)
    assert residual == 0
    grid, rate = example()
    for sign in [-1, 1]:
        field = np.full(grid.shape, 3.0 * sign)
        values, residual = snapshot(
            grid, field, np.full(len(grid.outward), 3.0 * sign), rate
        )
        np.testing.assert_allclose(values[0], 0, atol=0)
        np.testing.assert_allclose(values[1], -rate * 3 * sign)
        assert np.all(field.ravel()[grid.active] * values[1] <= 0)
        assert residual < 1e-14


def test_advection_sign_identical_fields_and_budget():
    grid, rate = example()
    field = np.broadcast_to(np.arange(12.0), grid.shape).copy()
    # Matching face average for a linear positive eastward tracer gradient.
    boundary = 0.5 * (
        field.ravel()[grid.native_left[grid.open]]
        + field.ravel()[grid.native_right[grid.open]]
    )
    a, residual = snapshot(grid, field, boundary, rate)
    b, _ = snapshot(grid, field.copy(), boundary, rate)
    np.testing.assert_array_equal(a, b)
    np.testing.assert_array_equal(a - b, 0)
    assert np.all(a[0, independent_interior(grid)] < 0)
    assert residual < 1e-14
    np.testing.assert_allclose(a[2], a[0] + a[1])


def test_missing_stencil_and_boundary_dependency_mask():
    grid, rate = example()
    field = np.ones(grid.shape)
    field[3, 5] = np.nan
    a, _ = snapshot(grid, field, np.ones(len(grid.outward)), rate)
    ids = {index: i for i, index in enumerate(grid.active)}
    assert np.isnan(a[:, ids[3 * 12 + 5]]).all()
    assert np.isnan(
        a[:, ids[3 * 12 + 6]]
    ).all()  # downstream donor slope touches missing
    assert np.isfinite(a[:, ids[1 * 12 + 8]]).all()
    interior = independent_interior(grid)
    assert interior.any() and not interior[grid.open_cell].any()
    field[:] = 1
    first, _ = snapshot(grid, field, np.ones(len(grid.outward)), rate)
    second, _ = snapshot(grid, field, np.full(len(grid.outward), 7.0), rate)
    np.testing.assert_array_equal(first[:, interior], second[:, interior])
    # A missing inflow must remain missing at its recipients, never zero tendency.
    missing, _ = snapshot(grid, field, np.full(len(grid.outward), np.nan), rate)
    assert np.isnan(missing[:, grid.open_cell[grid.outward < 0]]).all()


def test_calendar_excludes_initialization_and_rejects_shifted_months():
    model = xr.Dataset(
        coords={
            "month": ("time", BASELINE_MONTHS.astype(str)),
            "time": (BASELINE_MONTHS + 1).astype("datetime64[ns]"),
        }
    )
    obs = xr.Dataset(coords={"time": BASELINE_MONTHS.astype("datetime64[ns]")})
    mi, oi = aligned_indices(model, obs)
    np.testing.assert_array_equal(mi, np.arange(1, 61))
    np.testing.assert_array_equal(oi, np.arange(1, 61))
    with pytest.raises(ValueError, match="Missing or shifted"):
        aligned_indices(model, obs.isel(time=slice(1, None)))
    with pytest.raises(ValueError, match="interval ends"):
        aligned_indices(model.assign_coords(time=obs.time), obs)


def test_common_support_statistics_flags_and_rms_definition():
    m = np.array([[0, 1, 1], [0, 2, np.nan], [0, 3, 3.0]], float)
    o = np.array([[0, 2, 2], [0, 4, 4], [0, 6, 6.0]], float)
    s = statistics(m, o, np.ones((3, 1), bool))
    assert np.isnan(s["rms_ratio"][0]) and np.isnan(s["correlation"][0])
    assert s["rms_ratio"][1] == pytest.approx(2)
    assert s["correlation"][1] == pytest.approx(1)
    assert s["difference_rms"][1] == pytest.approx(np.sqrt(14 / 3))
    assert s["count"][2] == 2 and np.isnan(s["correlation"][2])
