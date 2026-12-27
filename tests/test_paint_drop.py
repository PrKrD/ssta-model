"""Controlled advection-only checks; no scientific source inputs required."""

import numpy as np
import pytest

from ssta_model.paint_drop import (
    advance,
    choose_patch,
    integrate,
    intervals,
    snapshot_times,
)
from ssta_model.physics.masked_advection import MaskedMUSCL, WetFaces


def grid(east, *, core=None):
    shape = east.shape
    if core is None:
        core = np.ones(shape, bool)
    return MaskedMUSCL.idealized(np.ones(shape) * 10, core, east, np.zeros(shape))


def test_calendar_splits_and_exact_snapshots():
    times = snapshot_times()
    assert len(times) == 262
    assert str(times[-1]) == "1984-02-01T00:00:00"
    np.testing.assert_array_equal(np.diff(times[:-1]) / np.timedelta64(1, "D"), 7)
    assert float((times[-1] - times[-2]) / np.timedelta64(1, "D")) == 6
    segments = list(intervals(times))
    assert (
        sum(float((b - a) / np.timedelta64(1, "D")) for _, a, b, _ in segments) == 1826
    )
    assert {m for _, _, _, m in segments} == set(range(1, 61))
    for _, a, b, month in segments:
        assert int(a.astype("datetime64[M]") - np.datetime64("1979-01", "M")) == month
        assert b <= (a.astype("datetime64[M]") + 1).astype("datetime64[s]")


def test_zero_translation_wrapping_bounds_and_closed_content():
    shape = (4, 24)
    initial = np.zeros(shape)
    initial[:, -3:-1] = 1
    zero, _ = advance(grid(np.zeros(shape)), initial, 100)
    np.testing.assert_array_equal(zero, initial)
    moved, info = advance(grid(np.ones(shape)), initial, 40)
    assert moved[:, :4].sum() > initial[:, :4].sum()
    assert moved.min() >= 0 and moved.max() <= 1
    assert np.sum(moved) == pytest.approx(np.sum(initial), abs=1e-12)
    assert info["relative_budget_residual"] < 1e-12
    again, _ = advance(grid(np.ones(shape)), initial, 40)
    np.testing.assert_array_equal(again, moved)


def test_divergent_constant_and_zero_incoming_boundary_budget():
    shape = (5, 10)
    core = np.zeros(shape, bool)
    core[1:-1, 2:-2] = True
    east = np.broadcast_to(np.linspace(0.1, 1, 10), shape).copy()
    g = grid(east, core=core)
    # Constant-compatible inflow for the constant-field analytical test only.
    constant, info = g.step(np.ones(shape), 30, lambda _: (np.ones(g.open.sum()),))
    np.testing.assert_array_equal(constant, 1)
    assert info["relative_budget_residual"] < 1e-12
    initial = np.zeros(shape)
    initial[core] = 1
    moved, info = advance(g, initial, 100)
    assert info["external_outward_K_m3"] > 0
    assert info["divergence_correction_K_m3"] != 0
    assert info["content_change_K_m3"] == pytest.approx(
        -info["external_outward_K_m3"] + info["divergence_correction_K_m3"], abs=1e-11
    )
    np.testing.assert_array_equal(moved[~core], initial[~core])


def test_deterministic_supported_patch_and_missing_support():
    lat = np.arange(45.125, 34, -0.5)
    lon = np.arange(310.125, 330, 0.5)
    core = np.ones((len(lat), len(lon)), bool)
    data = dict(latitude=lat, longitude=lon, core=core, area=np.ones(core.shape))
    patch, record = choose_patch(data, core)
    assert record["centre_latitude"] == 40 and record["centre_longitude"] == -40
    assert patch.sum() == 64
    np.testing.assert_array_equal(choose_patch(data, core)[0], patch)
    with pytest.raises(ValueError, match="No fully supported"):
        choose_patch(data, np.zeros(core.shape, bool))


def test_zero_pc_anomaly_same_initial_and_calendar_switch(monkeypatch):
    shape = (4, 16)
    core = np.ones(shape, bool)
    data = dict(
        core=core,
        active=core,
        area=np.ones(shape) * 10,
        H=np.ones(shape),
        east=np.ones(shape) * 1e-5,
        south=np.zeros(shape),
        pcs=np.zeros((24, 12)),
        connectivity=WetFaces(core),
    )
    patch = np.zeros(shape, bool)
    patch[:, 3:5] = True
    calls = []

    def faces(wind, pc, east, south):
        calls.append(pc[0])
        return east + pc[0] * 1e-5, south

    monkeypatch.setattr("ssta_model.paint_drop.monthly_faces", faces)
    times = np.array(["1979-02-28", "1979-03-02"], dtype="datetime64[s]")
    mean, _ = integrate(data, {"core": core}, patch, times, variable=False)
    variable, _ = integrate(data, {"core": core}, patch, times, variable=True)
    np.testing.assert_array_equal(mean, variable)
    data["pcs"][2, 0] = 1
    changed, records = integrate(data, {"core": core}, patch, times, variable=True)
    np.testing.assert_array_equal(changed[0], mean[0])
    assert not np.array_equal(changed[-1], mean[-1])
    assert [r["pc_index"] for r in records] == [1, 2]
    assert calls[-2:] == [0, 1]


def test_short_timestep_refinement():
    shape = (4, 32)
    initial = np.zeros(shape)
    initial[:, 12:16] = 1
    g = grid(np.ones(shape))
    states = [advance(g, initial, 35, cfl=c)[0] for c in [0.25, 0.125, 0.0625]]
    assert np.linalg.norm(states[1] - states[2]) < np.linalg.norm(states[0] - states[1])
