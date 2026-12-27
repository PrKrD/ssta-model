"""Actual-operator V02 cellwise diagnostics without modifying numerical states."""

import numpy as np
import pytest

from ssta_model.core.diffusion import DiffusionStepper
from ssta_model.fixed_layer_baseline import CellProbe, implicit_increments
from tests.test_horizontal_diffusion import setup
from tests.test_paired_exchange import example


@pytest.mark.parametrize("polar", [False, True])
def test_actual_cn_cellwise_increment_closure_and_polar_geometry(polar):
    valid = np.ones((3, 4), bool)
    if not polar:
        valid[1, 1] = False
    depth = np.arange(12, dtype=float).reshape(3, 4) * 10 + 20
    g, _, area, h, valid = setup(
        lat=(90, 89.75, 89.5) if polar else (40, 35, 30), depth=depth, valid=valid
    )
    s = DiffusionStepper(
        g,
        h,
        area,
        1025,
        3990,
        16,
        method="crank_nicolson",
        rtol=1e-14,
        additional_rate=np.full(valid.shape, 1e-7),
    )
    old = np.sin(np.arange(12)).reshape(3, 4)
    old[~valid] = np.nan
    atm = np.full(valid.shape, 10.0)
    ek = np.full(valid.shape, 5.0)
    new, _ = s.step(old, atm + ek, 86400.0)
    values, projection = implicit_increments(s, old, new, atm, ek, 86400.0)
    np.testing.assert_allclose(
        sum(values.values())[valid], (new - old)[valid], atol=1e-12, rtol=1e-11
    )
    scale = np.sum(abs((area * h * old)[valid]))
    assert (
        abs(np.sum((area * h * projection)[valid])) < 128 * np.finfo(float).eps * scale
    )
    assert (
        abs(np.sum((area * h * (values["horizontal_diffusion"] - projection))[valid]))
        < 0.01
    )
    np.testing.assert_allclose(
        g.expand(g.reduce(new, s.native_mass) / g.mass), new, atol=1e-15, rtol=1e-15
    )


def test_cell_probe_returns_original_advection_result_and_rk_quadrature():
    data, _, grid = example()
    core = np.zeros(grid.shape, bool)
    core.ravel()[grid.active] = True
    # Reuse the exact represented grid faces from the existing controlled case.
    east = np.full(grid.shape, 100.0)
    east[2, 5] *= 2
    probe = CellProbe.idealized(
        data["area"] * data["H"], core, east, np.zeros(grid.shape)
    )
    old = np.broadcast_to(np.linspace(-0.2, 0.2, grid.shape[1]), grid.shape).copy()

    def boundary(t):
        return (np.zeros(grid.open.sum()),)

    expected, _ = grid.step(old, 3600.0, boundary, cfl=0.25)
    actual, info = probe.step(old, 3600.0, boundary, cfl=0.25)
    np.testing.assert_array_equal(actual, expected)
    q = probe.cell_quadrature
    np.testing.assert_allclose(
        (q["flux"] + q["divergence"]) / probe.volume,
        (actual - old).ravel()[probe.active],
        atol=1e-14,
        rtol=1e-10,
    )
    assert np.sum(q["flux"]) == pytest.approx(
        np.sum(q["import"]) - np.sum(q["export"]), rel=1e-12, abs=1e-5
    )
    assert info["max_absolute_face_CFL"] <= 0.25 + 1e-12
