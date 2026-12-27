"""Controlled shared-step refinement; no observational inputs or new physics."""

import numpy as np
import pytest
import xarray as xr

from ssta_model.core.advection import AdvectionStepper
from ssta_model.core.coupling import refined_month
from ssta_model.core.integration import backward_euler
from ssta_model.physics.masked_advection import MaskedMUSCL

PARAMETERS = {"rho_kg_m3": 1025.0, "cp_j_kg_k": 3990.0}


@pytest.mark.parametrize("days,pieces", [(31, 1), (7, 5), (3, 11)])
def test_refined_control_is_original_backward_euler_repeated_exactly(days, pieces):
    shape = (3, 8)
    valid = np.ones(shape, bool)
    area = np.ones(shape) * 1e8
    depth = np.ones(shape) * 100
    initial = np.arange(24.0).reshape(shape) / 20
    forcing = np.ones(shape) * 40
    duration = 31 * 86400
    result, _, info = refined_month(
        initial,
        forcing,
        depth,
        valid,
        area,
        duration,
        PARAMETERS,
        16.0,
        None,
        None,
        "1979-03",
        np.datetime64("1979-03-01"),
        np.datetime64("1979-04-01"),
        days,
        False,
    )
    expected = initial.copy()
    for _ in range(pieces):
        expected = backward_euler(
            expected, forcing, depth, valid, duration / pieces, 1025.0, 3990.0, 16.0
        )
    np.testing.assert_array_equal(result, expected)
    assert info["coupling_pieces"] == pieces
    assert info["coupling_dt_seconds"] * pieces == pytest.approx(duration)
    assert info["whole_step_relative_budget"] < 1e-13


def test_boundary_interpolation_uses_intermediate_offsets_and_finishes_month():
    shape = (5, 8)
    core = np.zeros(shape, bool)
    core[1:-1, 2:-2] = True
    adapter = AdvectionStepper.__new__(AdvectionStepper)
    adapter.grid = MaskedMUSCL.idealized(
        np.ones(shape) * 100, core, np.ones(shape) * 1e-6, np.zeros(shape)
    )
    adapter.core = core
    adapter.valid = np.ones(shape, bool)
    adapter.previous = np.zeros(shape)
    adapter.index = 0
    adapter._boundary_month = None
    adapter._offset = 0.0
    adapter.elapsed = 0.0
    adapter.cfl = 0.25
    adapter.held = False
    adapter.boundary_left = adapter.grid.native_left[adapter.grid.open]
    adapter.boundary_right = adapter.grid.native_right[adapter.grid.open]
    start = np.datetime64("1979-02-01", "ns")
    end = np.datetime64("1979-03-01", "ns")
    duration = 28 * 86400
    adapter.baseline = xr.Dataset(
        {
            "sst_anomaly": (("time", "y", "x"), np.full((1, *shape), 2.0)),
            "forcing_month": ("time", ["1979-02"]),
            "time_bounds": (("time", "bounds"), np.array([[start, end]])),
        },
        coords={"time": [end]},
    )
    state = np.zeros(shape)
    for k in range(4):
        state, _ = adapter.substep(
            state,
            "1979-02",
            start,
            end,
            duration / 4,
            offset=k * duration / 4,
            month_duration=duration,
            final=k == 3,
        )
    assert adapter.index == 1 and adapter._boundary_month is None
    assert state[core].min() >= 0 and state[core].max() <= 2
    assert np.all(adapter.previous == 2)
    with pytest.raises(ValueError, match="Non-contiguous"):
        adapter.substep(
            state,
            "1979-03",
            end,
            np.datetime64("1979-04-01", "ns"),
            100,
            offset=1,
            month_duration=31 * 86400,
            final=False,
        )


def test_reducing_shared_step_reduces_operator_order_difference():
    shape = (3, 16)
    valid = np.ones(shape, bool)
    area = np.ones(shape) * 1e8
    depth = np.ones(shape) * 100
    volume = area * depth

    class Transport:
        def __init__(self):
            self.grid = MaskedMUSCL.idealized(
                volume, valid, volume / (3 * 86400), np.zeros(shape)
            )

        def substep(self, state, month, start, end, duration, **kwargs):
            new, info = self.grid.step(state, duration, lambda seconds: (np.array([]),))
            return new, {"advection_" + key: value for key, value in info.items()}

    forcing = np.broadcast_to(40 * np.cos(np.arange(16) * 2 * np.pi / 16), shape)
    errors = []
    for days in [31, 7, 3]:
        states = []
        for reverse in [False, True]:
            state, _, info = refined_month(
                np.zeros(shape),
                forcing,
                depth,
                valid,
                area,
                31 * 86400,
                PARAMETERS,
                16.0,
                None,
                Transport(),
                "1979-03",
                np.datetime64("1979-03-01"),
                np.datetime64("1979-04-01"),
                days,
                reverse,
            )
            assert info["whole_step_relative_budget"] < 1e-12
            states.append(state)
        errors.append(np.sqrt(np.mean((states[0] - states[1]) ** 2)))
    assert errors[0] > errors[1] > errors[2]
