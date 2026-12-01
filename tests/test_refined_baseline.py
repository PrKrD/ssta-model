"""N03 orchestration uses the recomputed float64 control and never overwrites."""

import json
from pathlib import Path
from types import SimpleNamespace
from unittest.mock import patch

import numpy as np
import pytest
import xarray as xr

from ssta_model.data.prepare import checksum
from ssta_model.refined_baseline import (
    CONFIG,
    DESTINATION,
    PACKAGE,
    integrate,
    settings,
)


def fixture(root):
    (root / "configs").mkdir()
    (root / CONFIG).write_text((Path(__file__).parents[1] / CONFIG).read_text())
    out = root / DESTINATION
    out.mkdir(parents=True)
    (out / "definition.json").write_text(
        json.dumps({"configuration_sha256": checksum(root / CONFIG)})
    )
    data = {
        "initial": np.zeros((3, 4)),
        "active": np.ones((3, 4), bool),
        "core": np.ones((3, 4), bool),
        "area": np.ones((3, 4)),
        "H": np.ones((3, 4)),
        "latitude": np.array([40.0, 39.5, 39.0]),
        "longitude": np.arange(4) * 0.5,
    }
    item = {
        "data": data,
        "grid": object(),
        "baseline": xr.Dataset(
            {
                "ekman_mean_gradient_forcing": (
                    ("time", "latitude", "longitude"),
                    np.zeros((61, 3, 4)),
                )
            }
        ),
    }
    return {"engine": "test", "hemispheres": {"north": item, "south": item}}


def test_approved_configuration_rejects_method_change(tmp_path):
    fixture(tmp_path)
    assert settings(tmp_path)["numerics"]["splitting"] == "ABA"
    p = tmp_path / CONFIG
    p.write_text(p.read_text().replace('"ABA"', '"BAB"'))
    with pytest.raises(ValueError, match="definition"):
        settings(tmp_path)


def test_single_continuous_run_uses_new_control_and_refuses_repeat(
    tmp_path, monkeypatch
):
    context = fixture(tmp_path)
    calls = []
    monkeypatch.setenv("OPENBLAS_NUM_THREADS", "1")
    monkeypatch.setenv("OMP_NUM_THREADS", "1")

    def month(data, s, grid, state, f, when, previous, following, **kwargs):
        assert kwargs["scheme"] == "c2" and kwargs["max_days"] == 3
        assert s.method == "crank_nicolson"
        calls.append(grid is None)
        if grid is not None:
            index = len([c for c in calls if not c]) - 1
            i = index % 60
            np.testing.assert_allclose(
                previous, (i * 0.01) * np.ones((3, 4)), atol=1e-14
            )
            np.testing.assert_allclose(
                following, ((i + 1) * 0.01) * np.ones((3, 4)), atol=1e-14
            )
            assert following.dtype == np.dtype("f8")
        return state + (0.01 if grid is None else 0.02), {
            "whole_step_relative_budget": 0.0
        }

    with (
        patch("ssta_model.refined_baseline.load_context", return_value=context),
        patch("ssta_model.refined_baseline.configuration", return_value=({}, {})),
        patch(
            "ssta_model.refined_baseline.stepper",
            side_effect=lambda *a, **k: SimpleNamespace(
                geometry=SimpleNamespace(mass=np.ones(1))
            ),
        ),
        patch("ssta_model.refined_baseline.high_mode", return_value=np.ones(1)),
        patch("ssta_model.refined_baseline.forcing", return_value=np.zeros((3, 4))),
        patch("ssta_model.refined_baseline.roughness", return_value=(0.0, 0.0)),
        patch("ssta_model.refined_baseline.advance_month", side_effect=month),
    ):
        integrate(tmp_path)
        assert calls == [True] * 120 + [False] * 120
        for h in ["north", "south"]:
            with xr.open_dataset(tmp_path / PACKAGE / f"model/model_{h}.nc") as ds:
                assert ds.sizes["time"] == 61
                np.testing.assert_allclose(ds.sst_anomaly[-1], 1.2)
        with pytest.raises(FileExistsError):
            integrate(tmp_path)


def test_n03_registration_uses_frozen_baseline_and_survives_clear_restart(tmp_path):
    from fastapi.testclient import TestClient

    from ssta_model.api import create_app
    from ssta_model.pinned_experiments import verify_pinned

    root = tmp_path
    (root / "configs").mkdir()
    (root / "configs/pinned_experiments.toml").write_text(
        '[experiments.n03_refined_baseline]\nname="N03"\ndirectory="runs/pinned_experiments/n03_refined_baseline/display"\nkind="sst"\nbaseline_reference=true\n'
    )
    folder = root / PACKAGE
    (folder / "display/precision").mkdir(parents=True)
    (folder / "display/manifest.json").write_text("{}")
    (folder / "display/precision/0060.bin").write_bytes(b"float64 fixture")
    (folder / "integrity.json").write_text(
        json.dumps(
            {
                str(p.relative_to(folder)): checksum(p)
                for p in folder.rglob("*")
                if p.is_file()
            }
        )
    )
    for _ in range(2):
        with TestClient(create_app(root)) as client:
            entry = client.get("/api/experiments").json()["experiments"][0]
            assert entry["available"] and entry["pinned"]
            assert entry["controlUrl"] == "/api/experiments/baseline_sst/manifest.json"
            assert (
                client.get(
                    "/api/experiments/n03_refined_baseline/precision/0060.bin"
                ).content
                == b"float64 fixture"
            )
            plan = client.get("/api/experiments/clear-plan").json()
            assert plan["count"] == 0
            assert (
                client.post(
                    "/api/experiments/clear", json={"token": plan["token"]}
                ).status_code
                == 200
            )
            verify_pinned(folder / "display")


def test_three_field_descriptives_common_support_and_actual_gradient(tmp_path):
    import csv

    from ssta_model.analysis.refined_baseline import comparison_descriptives
    from ssta_model.data.preview_history import BASELINE_MONTHS

    lat, lon = np.meshgrid(
        np.r_[[-41.0, -40.5, -40.0], [40.0, 40.5, 41.0]],
        np.arange(-150.0, 151.0, 60.0),
        indexing="ij",
    )
    base = np.tile(np.deg2rad(lat.ravel()), (61, 1))
    base += np.arange(61)[:, None] * 0.001
    new = base + 1.0
    observed = 2 * base
    observed[:, 0] = np.nan
    for a in [base, new, observed]:
        a[0] = 1e5
    xr.Dataset(
        {
            "original": (("time", "tile"), base),
            "n03": (("time", "tile"), new),
            "ERA5": (("time", "tile"), observed),
            "area": ("tile", np.ones(lat.size)),
            "latitude": ("tile", lat.ravel()),
            "longitude": ("tile", lon.ravel()),
        },
        coords={"time": (BASELINE_MONTHS + 1).astype("datetime64[ns]")},
    ).to_netcdf(tmp_path / "comparison.nc")
    with patch("ssta_model.analysis.refined_baseline.REGION_NAMES", ["Global"]):
        comparison_descriptives(tmp_path)
    rows = list(csv.DictReader((tmp_path / "comparison_descriptives.csv").open()))
    assert len(rows) == 180
    old, newrow, era = rows[:3]
    assert old["month"] == "1979-02"
    assert float(era["maximum_K"]) < 2
    assert float(era["common_gradient_area_m2"]) == float(
        old["common_gradient_area_m2"]
    )
    np.testing.assert_allclose(float(era["p99_K"]), 2 * float(old["p99_K"]))
    np.testing.assert_allclose(
        float(era["gradient_rms_K_100km"]),
        2 * float(old["gradient_rms_K_100km"]),
        rtol=1e-12,
    )
    np.testing.assert_allclose(
        float(newrow["gradient_rms_K_100km"]),
        float(old["gradient_rms_K_100km"]),
        rtol=1e-12,
    )
    with pytest.raises(FileExistsError):
        comparison_descriptives(tmp_path)
