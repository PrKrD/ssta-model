"""S03 independent face signs and calendar-integrated source decomposition."""

import numpy as np

from ssta_model.analysis.historical_transport_audit import (
    duration_seconds,
    face_decomposition,
    source_statistics,
)
from ssta_model.physics.masked_advection import MaskedMUSCL


def test_open_inflow_sign_outflow_cancellation_and_face_reconstruction():
    core = np.zeros((5, 8), bool)
    core[1:4, 2:6] = True
    grid = MaskedMUSCL.idealized(
        np.full(core.shape, 100.0), core, np.ones(core.shape), np.zeros(core.shape)
    )
    tracer = np.ones(len(grid.active))
    matching, _, _ = face_decomposition(grid, tracer, np.ones(len(grid.outward)))
    np.testing.assert_array_equal(matching["total"], 0)
    warmer, q, _ = face_decomposition(grid, tracer, np.full(len(grid.outward), 2.0))
    assert np.all(warmer["open_inflow"] >= 0) and warmer["open_inflow"].max() > 0
    np.testing.assert_array_equal(warmer["open_outflow"], 0)
    np.testing.assert_array_equal(warmer["shared"], 0)
    np.testing.assert_allclose(
        warmer["total"], warmer["raw_flux"] + warmer["divergence_correction"]
    )
    other = grid.reconstructed_faces(tracer, (np.full(len(grid.outward), -4.0),))
    np.testing.assert_array_equal(q[~grid.open], other[~grid.open])


def test_equal_month_mean_and_actual_duration_integrals_are_distinct():
    seconds = duration_seconds()
    assert seconds.sum() == 1826 * 86400
    p = np.tile([0.0, 2.0], 30)[:, None]
    result = source_statistics(p, seconds)
    np.testing.assert_array_equal(result["mean"], 1.0)
    np.testing.assert_array_equal(result["std"], 1.0)
    np.testing.assert_allclose(
        result["cumulative_signed"], (p * seconds[:, None]).sum(axis=0)
    )
    np.testing.assert_allclose(
        result["cumulative_signed"],
        result["mean_component_cumulative"] + result["varying_component_cumulative"],
    )
    np.testing.assert_allclose(result["lag_one"], -1)
    constant = source_statistics(np.ones((60, 1)), seconds)
    assert np.isnan(constant["lag_one"][0]) and np.isnan(
        constant["annual_and_longer_variance_fraction"][0]
    )
