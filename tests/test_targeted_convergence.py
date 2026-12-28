"""Partial calendar integration and exact completed-state comparisons."""

import numpy as np
import pytest

from ssta_model.core.higher_order_coupling import advance_month
from ssta_model.core.preview import diffusion_stepper
from tests.test_paired_exchange import example


def run(stop=None):
    data, g, grid = example(0)
    seen = []

    class ClockGrid:
        native_left = np.array([0])
        native_right = np.array([1])
        open = np.array([True])

        def step(self, state, duration, boundary, cfl):
            seen.append((float(boundary(0)[0][0]), float(boundary(duration)[0][0])))
            return state.copy(), {
                "relative_budget_residual": 0.0,
                "external_outward_K_m3": 0.0,
                "divergence_correction_K_m3": 0.0,
                "substeps": 1,
                "max_absolute_face_CFL": 0.0,
            }

    s = diffusion_stepper(g, data, 0, 0)
    s.method = "crank_nicolson"
    zero = np.zeros(grid.shape)
    stages = []
    state, budget = advance_month(
        data,
        s,
        ClockGrid(),
        zero,
        np.ones(grid.shape),
        "1979-02",
        zero,
        np.ones(grid.shape),
        scheme="c2",
        transport="isolated",
        max_days=0.25,
        ekman=zero,
        stages=stages,
        stop_seconds=stop,
    )
    return state, budget, stages, seen


def test_partial_uses_original_month_boundary_clock_and_source_energy():
    _, b, stages, calls = run(3 * 86400)
    _, full, full_stages, full_calls = run()
    assert calls == full_calls[:24]
    assert stages == full_stages[:36]
    assert calls[-1][-1] == pytest.approx(3 / 28)
    assert b["coupling_pieces"] == 12
    assert b["calendar_coupling_pieces"] == 112
    assert b["atmospheric_forcing_J"] == pytest.approx(
        full["atmospheric_forcing_J"] * 3 / 28
    )
    assert b["whole_step_relative_budget"] < 1e-8


@pytest.mark.parametrize("stop", [0, -1, np.nan, 29 * 86400, 0.3 * 86400])
def test_nonendpoint_stop_rejected(stop):
    with pytest.raises(ValueError, match="Stop"):
        run(stop)


def test_continuation_is_bitwise_equal_to_full_month():
    data, g, grid = example()
    old = np.broadcast_to(np.linspace(-0.2, 0.2, grid.shape[1]), grid.shape).copy()

    def integrate(state, start=0.0, stop=None):
        s = diffusion_stepper(g, data, 16, 1000)
        s.method = "crank_nicolson"
        s.rtol = 1e-14
        return advance_month(
            data,
            s,
            grid,
            state,
            np.full(grid.shape, 10.0),
            "1979-02",
            old,
            old + 0.1,
            scheme="c2",
            transport="isolated",
            max_days=0.25,
            ekman=np.full(grid.shape, 5.0),
            start_seconds=start,
            stop_seconds=stop,
        )

    full, b = integrate(old)
    first, a = integrate(old, stop=3 * 86400)
    tail, c = integrate(first, start=3 * 86400)
    np.testing.assert_array_equal(full, tail)
    assert c["integrated_duration_seconds"] == 25 * 86400
    assert a["atmospheric_forcing_J"] + c["atmospheric_forcing_J"] == pytest.approx(
        b["atmospheric_forcing_J"]
    )


def test_forced_control_uses_same_g3_forcing(monkeypatch, tmp_path):
    from ssta_model import targeted_convergence as experiment

    calls = []
    monkeypatch.setenv("OPENBLAS_NUM_THREADS", "1")
    monkeypatch.setenv("OMP_NUM_THREADS", "1")
    monkeypatch.setattr(experiment, "trajectory", lambda *a, **k: calls.append((a, k)))
    experiment.run_case(
        tmp_path, {}, {"north": {}}, "control", "north", 0.25, zero=True
    )
    args, options = calls[0]
    assert args[4] == "G3"
    assert options["control"] and options["zero_initial"]


@pytest.mark.parametrize("start", [-1, np.nan, 0.3 * 86400, 28 * 86400])
def test_invalid_continuation_endpoint_rejected(start):
    data, g, grid = example()
    s = diffusion_stepper(g, data, 16, 1000)
    s.method = "crank_nicolson"
    zero = np.zeros(grid.shape)
    with pytest.raises(ValueError, match="Start"):
        advance_month(
            data,
            s,
            grid,
            zero,
            zero,
            "1979-02",
            zero,
            zero,
            scheme="c2",
            max_days=0.25,
            ekman=zero,
            start_seconds=start,
        )


def test_comparison_gates_each_exact_completed_date(monkeypatch, tmp_path):
    import xarray as xr

    from ssta_model import targeted_convergence as e

    out = tmp_path / e.DESTINATION
    out.mkdir(parents=True)
    old = tmp_path / e.OLD
    old.mkdir(parents=True)
    (old / "north_locations.json").write_text("[]")
    for name, times, values in [
        ("left", [0.0, 43200.0, 86400.0], [0.0, 0.02, 0.0]),
        (
            "right",
            [0.0, 21600.0, 43200.0, 64800.0, 86400.0],
            [0.0, 10.0, 0.0, 10.0, 0.0],
        ),
    ]:
        folder = tmp_path / name
        folder.mkdir()
        xr.Dataset(
            {
                "temperature_anomaly": (
                    ("time", "latitude", "longitude"),
                    np.broadcast_to(
                        np.array(values)[:, None, None], (len(times), 2, 2)
                    ),
                )
            },
            attrs={"accepted": 1},
            coords={
                "elapsed_seconds": ("time", times),
                "latitude": [40.0, 39.0],
                "longitude": [0.0, 1.0],
            },
        ).to_netcdf(folder / "states.nc")
    monkeypatch.setattr(e, "masks_for", lambda *a: {"risk": np.ones((2, 2), bool)})
    monkeypatch.setattr(e, "content", lambda *a: {})
    monkeypatch.setattr(e, "roughness", lambda *a: (0.0, 0.0))
    monkeypatch.setattr(e, "gradient_magnitude", lambda *a: np.full((2, 2), 1e-5))
    item = {
        "data": {
            "area": np.ones((2, 2)),
            "latitude": np.array([40.0, 39.0]),
            "longitude": np.array([0.0, 1.0]),
        }
    }
    r = e.compare(
        tmp_path, item, "north", tmp_path / "left", tmp_path / "right", "test"
    )
    assert not r["all_passed"]
    assert [x["time_seconds"] for x in r["rows"]] == [43200.0, 86400.0]
    assert r["failures"][0]["p99_K"] == 0.02
    assert r["rows"][1]["passed"]
    assert r["diagnostics"][0]["gradient_difference_rms_K_100km"] == pytest.approx(1.0)


def test_verifier_preserves_early_records_without_later_resume_field(tmp_path):
    import json

    import xarray as xr

    from ssta_model.analysis.targeted_convergence import verify
    from ssta_model.targeted_convergence import CHANGED, DESTINATION, OLD

    out = tmp_path / DESTINATION
    out.mkdir(parents=True)
    old = tmp_path / OLD
    old.mkdir(parents=True)
    (old / "provenance.json").write_text(json.dumps({"products": {}}))
    for name in CHANGED:
        path = tmp_path / name
        path.parent.mkdir(parents=True, exist_ok=True)
        path.write_text("# current source")
    (out / "preservation_before.json").write_text(
        json.dumps(dict.fromkeys(CHANGED, "old_hash_retained"))
    )
    case = out / "G3_north_0.25_early"
    case.mkdir()
    (case / "execution.json").write_text(json.dumps({"prescribed_control": None}))
    (case / "performance.json").write_text(json.dumps({"accepted": True}))
    xr.Dataset(
        {
            "temperature_anomaly": (
                ("time", "latitude", "longitude"),
                np.array([[[0.0, np.nan]]]),
            )
        },
        coords={"elapsed_seconds": ("time", [0.0])},
    ).to_netcdf(case / "states.nc")
    original = (case / "execution.json").read_bytes()
    result = verify(tmp_path)
    assert result["old_product_fingerprints_unchanged"]
    assert (case / "execution.json").read_bytes() == original
