"""V01 conservation units, non-mutating quadrature and ocean connectivity."""

import numpy as np
import pytest

from ssta_model.analysis.transport_coverage import periodic_labels
from ssta_model.analysis.transport_gap_feasibility import face_error, harmonic_withheld
from ssta_model.analysis.transport_verification import (
    ProbeGrid,
    content,
    process_interval,
    synthetic_geometry,
)
from ssta_model.core.diffusion import DiffusionStepper
from ssta_model.physics.masked_advection import MaskedMUSCL
from ssta_model.transport_verification import RHO_CP


def test_heat_uses_native_volume_and_signed_zero_has_absolute_scale():
    data = {
        "area": np.ones((1, 2)),
        "H": np.array([[1.0, 3.0]]),
        "active": np.ones((1, 2), bool),
        "latitude": np.array([40.0]),
        "longitude": np.array([0.0, 180.0]),
    }
    t = np.array([[3.0, -1.0]])
    r = content(t, data)
    assert t.sum() != 0 and r["signed_heat_J"] == 0
    assert r["positive_heat_J"] == 3 * RHO_CP and r["negative_heat_J"] == -3 * RHO_CP
    assert r["absolute_heat_J"] == 6 * RHO_CP and r["volume_weighted_mean_K"] == 0
    assert r["volume_weighted_square_norm_K2_m3"] == 12


def test_probe_retains_original_state_and_integrated_RK_budget_bitwise():
    shape = (4, 12)
    volume = np.full(shape, 100.0)
    core = np.ones(shape, bool)
    east = np.ones(shape)
    east[:, 4] = 2.0
    south = np.zeros(shape)
    a = MaskedMUSCL.idealized(volume, core, east, south)
    b = ProbeGrid.idealized(volume, core, east, south)
    state = np.random.default_rng(5).uniform(0, 1, shape)

    def boundary(t):
        return (np.zeros(a.open.sum()),)

    expected, info = a.step(state, 1.0, boundary, cfl=0.25)
    actual, observed = b.step(state, 1.0, boundary, cfl=0.25)
    np.testing.assert_array_equal(actual, expected)
    assert info == observed
    q = b.last_quadrature
    np.testing.assert_allclose(
        q["up_A_K_m3"] - q["down_A_K_m3"],
        info["divergence_correction_K_m3"],
        rtol=1e-13,
        atol=1e-13,
    )


def test_CN_large_step_can_lose_positivity_without_losing_signed_heat():
    depth, g = synthetic_geometry([1.0, 3.0])
    s = DiffusionStepper(
        g,
        depth,
        np.ones_like(depth),
        1025,
        3990,
        0.0,
        rtol=1e-14,
        method="crank_nicolson",
    )
    initial = np.array([[1.0, 0.0]])
    new, _ = s.step(initial, np.zeros_like(initial), 10.0)
    assert new.min() < 0
    np.testing.assert_allclose(np.sum(depth * new), np.sum(depth * initial), rtol=1e-14)
    assert np.sum(depth * new**2) < np.sum(depth * initial**2)
    assert np.sum(depth * abs(new)) > np.sum(depth * abs(initial))


def test_periodic_patch_connectivity_merges_seam_not_diagonals_or_latitudes():
    mask = np.zeros((4, 8), bool)
    mask[1, 0] = mask[1, -1] = True
    mask[0, 3] = mask[1, 4] = True
    labels = periodic_labels(mask)
    assert labels[1, 0] == labels[1, -1] != 0
    assert labels[0, 3] != labels[1, 4]
    assert labels[0, 0] == 0


def test_harmonic_known_hole_recovers_affine_surface_and_rejects_unknown_or_land():
    y, x = np.indices((9, 12))
    field = 0.1 * y + 0.2 * x
    hole = np.zeros(field.shape, bool)
    hole[3:6, 4:7] = True
    result = harmonic_withheld(field, hole)
    np.testing.assert_allclose(result, field, rtol=1e-14, atol=1e-14)
    wrong = field.copy()
    wrong[3, 3] = np.nan
    with pytest.raises(ValueError, match="boundary"):
        harmonic_withheld(wrong, hole)
    wrong = field.copy()
    wrong[hole] = np.nan
    with pytest.raises(ValueError, match="known finite"):
        harmonic_withheld(wrong, hole)


def test_face_error_distinguishes_same_divergence_error_from_paired_sign_changes():
    lat = np.arange(43.0, 39.0, -1.0)
    lon = np.arange(4.0) * 0.25
    h = np.ones((4, 4)) * 50
    u = np.zeros_like(h)
    v = np.zeros_like(h)
    candidate = u.copy()
    candidate[1, 1] = 0.01
    exact = face_error(h, u, v, u, v, lat, lon)
    assert exact["face_transport_RMS_error_m3_s"] == 0
    a = face_error(h, u, v, candidate, v, lat, lon)
    base = np.tile(np.arange(4), (4, 1)) * 0.1
    b = face_error(h, base, v, base + candidate, v, lat, lon)
    np.testing.assert_allclose(
        a["horizontal_divergence_RMS_error_m3_s"],
        b["horizontal_divergence_RMS_error_m3_s"],
    )
    assert (
        a["upward_exchange_RMS_error_m3_s"] != b["upward_exchange_RMS_error_m3_s"]
        or a["downward_exchange_RMS_error_m3_s"]
        != b["downward_exchange_RMS_error_m3_s"]
    )


def test_actual_paired_process_stage_accounting_uses_two_quadratures():
    depth, g = synthetic_geometry([2.0, 2.0], 0.0)
    data = {
        "H": depth,
        "area": np.ones_like(depth),
        "active": np.ones_like(depth, bool),
    }
    grid = ProbeGrid.idealized(
        depth, np.ones_like(depth, bool), np.array([[1.0, 0.0]]), np.zeros_like(depth)
    )
    s = DiffusionStepper(
        g,
        depth,
        data["area"],
        1025,
        3990,
        0.0,
        additional_rate=np.array([[0.5, 0.0]]),
        rtol=1e-14,
        method="crank_nicolson",
    )
    new, b, stages = process_interval(
        data, grid, s, np.array([[1.0, 0.0]]), 0.1, paired=True
    )
    assert [v["operator"] for v in stages] == ["A", "B", "A"]
    np.testing.assert_allclose(
        b["heat_change_J"],
        -b["external_export_J"]
        + b["external_import_J"]
        - b["down_A_diagnostic_J"]
        + b["split_quadrature_mismatch_J"],
        rtol=1e-11,
        atol=1e-8,
    )
    assert max(v["relative_residual"] for v in stages) < 1e-10
    assert np.isfinite(new).all()
