"""Protected calendar, original predictors, precision and five-year diagnostics."""

import json

import numpy as np
import pytest
import xarray as xr
from fastapi.testclient import TestClient

from ssta_model.analysis.baseline_sst import (
    monthly_statistics,
    persistence,
    retrospective,
)
from ssta_model.api import create_app
from ssta_model.baseline_sst import run, verify_baseline
from ssta_model.data.prepare import checksum
from ssta_model.data.preview_history import BASELINE_MONTHS, historical_pcs
from ssta_model.interactive_preview import parameters, verify_result


def test_calendar_sixty_real_intervals_and_two_year_defaults_unchanged():
    assert len(BASELINE_MONTHS) == 61
    times = (BASELINE_MONTHS + 1).astype("datetime64[D]")
    assert str(times[0]) == "1979-02-01" and str(times[-1]) == "1984-02-01"
    assert int((times[-1] - times[0]) / np.timedelta64(1, "D")) == 1826
    duration = np.diff(times) / np.timedelta64(1, "D")
    assert duration.min() == 28 and duration.max() == 31 and 29 in duration
    assert (
        parameters()["end_month"] == "1980-12"
        and parameters()["max_coupling_days"] == 7
    )


def test_original_pc_calendar_prefix_modes_and_hemisphere_validation():
    pcs = np.arange(61 * 12, dtype=float).reshape(61, 12) / 30
    source = xr.Dataset(
        {"standardized_pc": (("time", "mode"), pcs)},
        coords={
            "time": BASELINE_MONTHS.astype("datetime64[ns]"),
            "mode": np.arange(1, 13),
        },
        attrs={"hemisphere": "south"},
    )
    np.testing.assert_array_equal(
        historical_pcs(source, "south", BASELINE_MONTHS, pcs[:24]), pcs
    )
    for bad in [
        source.assign_coords(time=(BASELINE_MONTHS + 1).astype("datetime64[ns]")),
        source.assign_attrs(hemisphere="north"),
        source.assign_coords(mode=np.arange(12)),
        source.isel(time=slice(0, 60)),
    ]:
        with pytest.raises(ValueError):
            historical_pcs(bad, "south", BASELINE_MONTHS, pcs[:24])
    with pytest.raises(AssertionError):
        historical_pcs(source, "south", BASELINE_MONTHS, pcs[:24] + 1)


def fixture(root):
    folder = root / "runs/pinned_experiments/baseline_sst"
    months = BASELINE_MONTHS.astype(str).tolist()
    for prefix in ["display", "display/control"]:
        dest = folder / prefix
        (dest / "frames").mkdir(parents=True)
        manifest = {
            "format": "sst-comparison-f32-v4",
            "months": months,
            "timestamps": [str(m + 1) + "-01T00:00:00Z" for m in BASELINE_MONTHS],
            "grid": {"cells": [{}]},
            "frames": [{"file": f"frames/{i:04d}.bin"} for i in range(61)],
        }
        (dest / "manifest.json").write_text(json.dumps(manifest))
        for i in range(61):
            (dest / f"frames/{i:04d}.bin").write_bytes(
                np.array([0.25, 0.0], dtype="<f4").tobytes()
            )
    (folder / "model").mkdir()
    p = parameters(
        ekman_mean_gradient=True,
        obduction=True,
        obduction_scheme="paired",
        max_coupling_days=3,
    )
    for h in ["north", "south"]:
        xr.Dataset(
            {
                "sst_anomaly": (("time", "latitude", "longitude"), np.ones((61, 1, 1))),
                "active": (("latitude", "longitude"), np.ones((1, 1), dtype="i1")),
                "core": (("latitude", "longitude"), np.ones((1, 1), dtype="i1")),
                "paired_supported": (
                    ("latitude", "longitude"),
                    np.ones((1, 1), dtype="i1"),
                ),
                "paired_lambda": (
                    ("time", "latitude", "longitude"),
                    np.r_[np.full((1, 1, 1), np.nan), np.full((60, 1, 1), 1e-8)],
                ),
            },
            attrs={"parameters_json": json.dumps(p)},
        ).to_netcdf(folder / f"model/{h}.nc")
    return folder


def seal(folder):
    records = {
        str(p.relative_to(folder)): checksum(p)
        for p in folder.rglob("*")
        if p.is_file() and p.name != "integrity.json"
    }
    (folder / "integrity.json").write_text(json.dumps(records))


def test_protected_full_precision_baseline_and_no_overwrites(tmp_path):
    folder = fixture(tmp_path)
    seal(folder)
    assert verify_baseline(folder)
    with pytest.raises(FileExistsError, match="overwrites"):
        run(tmp_path)
    manifest = folder / "display/manifest.json"
    original = json.loads(manifest.read_text())
    original["months"] = original["months"][:-1]
    manifest.write_text(json.dumps(original))
    seal(folder)
    with pytest.raises(ValueError, match="calendar"):
        verify_baseline(folder)


def test_baseline_and_original_pins_survive_clear_and_restart(tmp_path):
    from tests.test_pinned_and_clear import completion, pinned

    pinned(tmp_path)
    folder = fixture(tmp_path)
    seal(folder)
    config = tmp_path / "configs/pinned_experiments.toml"
    with config.open("a") as stream:
        stream.write(
            '\n[experiments.baseline_sst]\nname="📌 Baseline SST"\ndirectory="runs/pinned_experiments/baseline_sst/display"\nkind="sst"\n'
        )
    completion(tmp_path, 1)
    for restart in range(2):
        with TestClient(create_app(tmp_path)) as client:
            entries = client.get("/api/experiments").json()["experiments"]
            baseline = next(e for e in entries if e["id"] == "baseline_sst")
            assert (
                baseline["kind"] == "sst"
                and baseline["pinned"]
                and baseline["available"]
            )
            assert len(client.get(baseline["manifestUrl"]).json()["months"]) == 61
            assert (
                client.get("/api/experiments/baseline_sst/frames/0060.bin").status_code
                == 200
            )
            plan = client.get("/api/experiments/clear-plan").json()
            assert plan["count"] == (1 if restart == 0 else 0)
            assert (
                client.post(
                    "/api/experiments/clear", json={"token": plan["token"]}
                ).status_code
                == 200
            )
        assert verify_baseline(folder)


def test_monthly_area_statistics_and_basic_persistence_are_explicit():
    v = np.array([[[0.0, 2.0]], [[1.0, 1.0]]])
    area = np.array([[1.0, 3.0]])
    s = monthly_statistics(v, area, np.ones((1, 2), bool))
    assert s["mean_K"] == [1.5, 1.0] and s["spatial_variance_K2"] == [0.75, 0.0]
    r = retrospective(v, np.zeros_like(v), area, np.ones_like(v, bool))
    assert r["rms_error_K"] == pytest.approx(np.sqrt(2.0))
    assert persistence([1.0] * 60)["correlation"][0] is None
    assert persistence([1.0, -1.0] * 30)["correlation"][0] == pytest.approx(-1.0)
    assert persistence([1.0, -1.0] * 30)["AR1_efolding_months"] is None


def test_variable_length_result_integrity_preserves_strict_frame_count(tmp_path):
    folder = fixture(tmp_path)
    files = {
        str(p.relative_to(folder)): checksum(p)
        for p in folder.rglob("*")
        if p.is_file()
    }
    (folder / "integrity.json").write_text(
        json.dumps(
            {
                "identity": "five-year",
                "months": BASELINE_MONTHS.astype(str).tolist(),
                "files": files,
            }
        )
    )
    assert not verify_result(folder, "five-year")  # not a complete simulation
    m = folder / "display/manifest.json"
    data = json.loads(m.read_text())
    data["frames"].pop()
    m.write_text(json.dumps(data))
    files["display/manifest.json"] = checksum(m)
    (folder / "integrity.json").write_text(
        json.dumps(
            {
                "identity": "five-year",
                "months": BASELINE_MONTHS.astype(str).tolist(),
                "files": files,
            }
        )
    )
    assert not verify_result(folder, "five-year")


def test_publication_refuses_to_hide_altered_scientific_frames(tmp_path):
    from ssta_model.baseline_sst import seal_baseline

    folder = fixture(tmp_path)
    seal(folder)
    (folder / "display/frames/0000.bin").write_bytes(b"damaged science")
    with pytest.raises(ValueError, match="integrity"):
        seal_baseline(tmp_path, folder)


def test_baseline_does_not_require_unrelated_absent_paint_outputs(tmp_path):
    from ssta_model.baseline_sst import existing_evidence

    (tmp_path / "configs").mkdir()
    (tmp_path / "configs/pinned_experiments.toml").write_text(
        '[experiments.paint]\nname="Paint"\ndirectory="runs/pinned_experiments/absent/variable"\nkind="paint-drop"\n'
    )
    assert existing_evidence(tmp_path) == {}
