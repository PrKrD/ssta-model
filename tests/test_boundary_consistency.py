"""Controlled S05 tracer substitution, calendar, ledgers and archival protection."""

import json

import numpy as np
import pytest
import xarray as xr
from fastapi.testclient import TestClient

from ssta_model.api import create_app
from ssta_model.boundary_consistency import (
    accepts,
    corrected_snapshot,
    difference_statistics,
    gradient_magnitude,
    historical_boundary,
    write_json,
)
from ssta_model.historical_transport import integrate
from ssta_model.interactive_storage import prune_completed
from ssta_model.physics.masked_advection import MaskedMUSCL
from ssta_model.physics.paired_exchange import paired_exchange
from ssta_model.pinned_experiments import pinned_entries, verify_pinned
from tests.test_historical_transport import example
from tests.test_pinned_and_clear import completion, pinned


def test_historical_substitution_changes_only_inflow_and_preserves_geometry():
    shape = (5, 8)
    core = np.zeros(shape, bool)
    core[1:4, 2:6] = True
    grid = MaskedMUSCL.idealized(
        np.full(shape, 100.0), core, np.ones(shape), np.zeros(shape)
    )
    field = np.broadcast_to(np.arange(8.0), shape).copy()
    before = {
        name: getattr(grid, name).copy()
        for name in [
            "volume",
            "flux",
            "divergence",
            "outward",
            "absolute_rate",
        ]
    }
    old_boundary = np.full(len(grid.outward), -3.0)
    rate = np.maximum(grid.divergence, 0) / grid.volume
    actual, direct, residual = corrected_snapshot(grid, field, old_boundary, rate)
    boundary = historical_boundary(grid, field)
    expected, _ = grid.rhs(field.ravel()[grid.active], (boundary,))
    np.testing.assert_array_equal(actual, expected)
    assert residual < 1e-12 and np.isfinite(direct).all()
    q = grid.reconstructed_faces(field.ravel()[grid.active], (boundary,))
    qold = grid.reconstructed_faces(field.ravel()[grid.active], (old_boundary,))
    np.testing.assert_array_equal(q[~grid.open], qold[~grid.open])
    np.testing.assert_array_equal(
        q[grid.open][grid.outward >= 0], qold[grid.open][grid.outward >= 0]
    )
    assert np.any(q[grid.open][grid.outward < 0] != qold[grid.open][grid.outward < 0])
    for key, value in before.items():
        np.testing.assert_array_equal(getattr(grid, key), value)
    bad = field.copy()
    bad.ravel()[grid.native_left[grid.open][0]] = np.nan
    with pytest.raises(ValueError, match="Missing historical boundary:.*inflow faces"):
        historical_boundary(grid, bad)


def integration_fixture():
    data, geometry, _, grid = example()
    shape = grid.shape
    data.update(initial=np.zeros(shape), beta=np.zeros((1, *shape)))
    original = xr.Dataset(
        {
            "historical_tendency": (
                ("time", "process", "cell"),
                np.full((60, 2, len(grid.active)), 1e-8),
            )
        }
    )
    baseline = xr.Dataset(
        {
            key: (("time", "latitude", "longitude"), np.zeros((61, *shape)))
            for key in [
                "sst_anomaly",
                "control_boundary",
                "ekman_mean_gradient_forcing",
            ]
        }
    )
    context = {
        "hemispheres": {
            "north": {
                "data": data,
                "geometry": geometry,
                "grid": grid,
                "exchange": paired_exchange(grid, data["area"], data["H"]),
                "baseline": baseline,
                "original": original,
            }
        },
        "history": {"north_pcs": np.zeros((61, 1))},
    }
    p = {
        "advection_source": "blended",
        "obduction_source": "model",
        "historical_advection_weight": 0.25,
        "gamma_w_m2_k": 0.0,
        "kappa_m2_s": 0.0,
    }
    return context, p, data, grid


def test_corrected_source_weight_calendar_warm_start_and_exact_heat():
    context, p, data, grid = integration_fixture()
    corrected = np.full((60, len(grid.active)), 2e-8)
    initial = np.full(grid.shape, 2.0)
    state, budgets = integrate(
        context,
        p,
        "north",
        first=51,
        months=2,
        initial_state=initial,
        historical_advection=corrected,
    )
    np.testing.assert_array_equal(state[0], initial)
    np.testing.assert_allclose(state[-1], 2 + 0.25 * 2e-8 * 61 * 86400, rtol=1e-13)
    assert [b["month"] for b in budgets] == ["1983-04", "1983-05"]
    assert (
        max(b["prescribed_advection_independent_relative_error"] for b in budgets)
        < 1e-12
    )
    assert max(b["whole_step_relative_budget"] for b in budgets) < 1e-12
    np.testing.assert_array_equal(
        context["hemispheres"]["north"]["original"].historical_tendency, 1e-8
    )
    for kwargs, match in [
        ({"first": 51, "months": 2}, "warm start"),
        ({"months": 61}, "interval"),
        ({"historical_advection": corrected.astype("f4"), "months": 1}, "float64"),
    ]:
        with pytest.raises(ValueError, match=match):
            integrate(context, p, "north", **kwargs)
    corrected[0, 0] = np.nan
    with pytest.raises(ValueError, match="complete float64"):
        integrate(context, p, "north", months=1, historical_advection=corrected)


def test_omitted_source_option_uses_original_and_prognostic_boundaries(monkeypatch):
    import ssta_model.historical_transport as driver

    context, p, data, grid = integration_fixture()
    baseline = context["hemispheres"]["north"]["baseline"]
    baseline.control_boundary.values[:] = np.arange(61)[:, None, None]
    seen = []
    advance = driver.advance_month

    def recording(*args, **kwargs):
        seen.append((args[7].copy(), args[8].copy()))
        return advance(*args, **kwargs)

    monkeypatch.setattr(driver, "advance_month", recording)
    state, _ = integrate(context, p, "north", months=1)
    np.testing.assert_allclose(state[-1], 0.25 * 1e-8 * 28 * 86400, rtol=1e-13)
    np.testing.assert_array_equal(seen[0][0], 0)
    np.testing.assert_array_equal(seen[0][1], 1)


def test_local_maximum_can_fail_when_domain_rms_and_percentile_pass():
    values = np.r_[np.zeros(10000), 0.664456]
    stats = difference_statistics(
        values, np.ones_like(values), np.ones_like(values, bool)
    )
    criteria = {"rms_K": 0.01, "p99_K": 0.01, "maximum_K": 0.05}
    assert stats["rms_K"] < 0.01 and stats["p99_K"] == 0
    assert not accepts(stats, criteria)


def test_archived_science_is_verified_but_not_visible_or_clearable(tmp_path):
    path = pinned(tmp_path)
    config = tmp_path / "configs/pinned_experiments.toml"
    config.write_text(
        config.read_text().replace("[experiments.paint_mean]", "[archived.paint_mean]")
    )
    assert "paint_mean" in pinned_entries(tmp_path)
    assert pinned_entries(tmp_path, visible_only=True) == {}
    disposable = completion(tmp_path, 1)
    before = (path.parent / "integrity.json").read_bytes()
    for _ in range(2):
        with TestClient(create_app(tmp_path)) as client:
            catalogue = client.get("/api/experiments").json()["experiments"]
            assert all(entry["id"].startswith("preview_") for entry in catalogue)
            assert (
                client.get("/api/experiments/paint_mean/manifest.json").status_code
                == 404
            )
            plan = client.get("/api/experiments/clear-plan").json()
            assert plan["count"] == int(disposable.exists())
            assert (
                client.post(
                    "/api/experiments/clear", json={"token": plan["token"]}
                ).status_code
                == 200
            )
    prune_completed(tmp_path / "runs/interactive_damping")
    assert (path.parent / "integrity.json").read_bytes() == before
    verify_pinned(path)
    (path / "frames/0000.bin").write_bytes(b"tampered")
    with pytest.raises(ValueError, match="integrity failed"):
        verify_pinned(pinned_entries(tmp_path)["paint_mean"]["path"])


def test_execution_records_refuse_overwrites(tmp_path):
    path = tmp_path / "record.json"
    write_json(path, {"original": True})
    with pytest.raises(FileExistsError):
        write_json(path, {"original": False})
    assert json.loads(path.read_text()) == {"original": True}


def test_frontal_diagnostic_excludes_reduced_polar_cap():
    lat = np.array([90.0, 89.75, 89.25, 88.75, 88.25])
    lon = np.arange(0.0, 360.0, 45.0)
    field = np.broadcast_to(lat[:, None], (len(lat), len(lon))).copy()
    result = gradient_magnitude(
        field, {"latitude": lat, "longitude": lon, "active": np.ones_like(field, bool)}
    )
    assert np.isnan(result[0]).all()
    assert np.isfinite(result[2]).all()
