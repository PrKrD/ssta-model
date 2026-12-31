"""History reset, standalone fixed data, evidence safety and future publication."""

import json
import time
from datetime import UTC, datetime

import numpy as np
import pytest
from fastapi.testclient import TestClient
from scipy.sparse import csr_matrix

from ssta_model.analysis.experiment_reset import archive, digest, inventory, retire
from ssta_model.api import create_app
from ssta_model.core.advection import require_saved_baseline
from ssta_model.data.preview_cache import sources
from ssta_model.data.static_viewer import (
    YEAR_SECONDS,
    comparison_template,
    weighted_mean,
)
from ssta_model.experiment_history import current_history
from ssta_model.interactive_storage import prune_completed, write_state


def epoch(root):
    (root / "configs").mkdir(exist_ok=True)
    (root / "configs/viewer_experiments.toml").write_text(
        '[history]\nepoch="reset-test"\n[experiments.stale]\nname="Stale"\ndirectory="runs/old/display"\n'
    )


def test_reset_ignores_protected_old_manifests_and_scans_but_registers_new(tmp_path):
    epoch(tmp_path)
    old = tmp_path / "runs/interactive_damping" / ("a" * 32)
    (old / "display").mkdir(parents=True)
    (old / "display/manifest.json").write_text('{"name":"Old"}')
    write_state(
        old,
        status="completed",
        mode="preview",
        protected=True,
        completed_at=datetime.now(UTC).isoformat(),
    )

    def execute(root, folder, settings):
        (folder / "display/control").mkdir(parents=True)
        (folder / "display/manifest.json").write_text('{"name":"Detailed name"}')
        (folder / "display/control/manifest.json").write_text("{}")

    with TestClient(create_app(tmp_path, preview_execute=execute)) as c:
        assert c.get("/api/experiments").json()["experiments"] == []
        assert c.get(f"/api/status/{old.name}").status_code == 404
        assert c.get("/api/experiments/stale/manifest.json").status_code == 404
        result = c.post("/api/run", json={"mode": "preview", "gamma_w_m2_k": 10}).json()
        for _ in range(100):
            state = c.get(f"/api/status/{result['run_id']}").json()
            if state["status"] == "completed":
                break
            time.sleep(0.01)
        assert state["status"] == "completed"
        assert state["name"] == "1"
        assert current_history(tmp_path, state)
        listed = c.get("/api/experiments").json()["experiments"]
        assert len(listed) == 1 and listed[0]["name"] == state["name"]
        # Asset symlinks cannot escape the validated display directory.
        folder = tmp_path / "runs/interactive_damping" / result["run_id"]
        (folder / "display/depth.bin").symlink_to(
            tmp_path / "configs/viewer_experiments.toml"
        )
        assert c.get(f"/api/results/{result['run_id']}/depth.bin").status_code == 404
    (folder / "display/depth.bin").unlink()
    with TestClient(create_app(tmp_path)) as c:
        assert len(c.get("/api/experiments").json()["experiments"]) == 1


def test_archive_hashes_inventory_and_bounded_retirement(tmp_path):
    original = tmp_path / "runs/old"
    original.mkdir(parents=True)
    (original / "metrics.json").write_text('{"rms":0.1}')
    (original / "cube.nc").write_bytes(b"regenerable output")
    protected = tmp_path / "data/source.nc"
    protected.parent.mkdir()
    protected.write_bytes(b"irreplaceable input")
    # Remove the symlink itself, never its protected target.
    (original / "external").symlink_to(protected)
    entries = inventory(tmp_path, ["runs/old"])
    copies = archive(tmp_path, entries, tmp_path / "docs/archive")
    assert copies and digest(tmp_path / copies[0]["archive"]) == copies[0]["sha256"]
    with pytest.raises(ValueError, match="boundary"):
        retire(tmp_path, [{"path": "data", "files": [], "bytes": 0}], copies)
    (original / "changed.txt").write_text("unreviewed")
    with pytest.raises(ValueError, match="changed"):
        retire(tmp_path, entries, copies)
    (original / "changed.txt").unlink()
    assert retire(tmp_path, entries, copies) == entries[0]["bytes"]
    assert protected.read_bytes() == b"irreplaceable input"
    assert (tmp_path / copies[0]["archive"]).exists()


def test_static_is_outside_retention_and_current_cache_has_no_old_assets(tmp_path):
    static = tmp_path / "frontend/public/data/static"
    static.mkdir(parents=True)
    (static / "manifest.json").write_text("{}")
    prune_completed(tmp_path / "runs/interactive_damping")
    assert (static / "manifest.json").exists()
    paths = sources(tmp_path)
    assert not any("era5_comparison" in str(p) or "/runs/" in str(p) for p in paths)
    assert any(p == static / "manifest.json" for p in paths)
    assert YEAR_SECONDS == 31557600
    with pytest.raises(FileNotFoundError, match="run_historical_surface_flux.py"):
        require_saved_baseline(tmp_path / "retired.nc")


def test_static_weighting_missing_is_not_zero_and_calendar_independent(tmp_path):
    matrix = csr_matrix([[1.0, 3.0, 0], [0, 0, 1]])
    values, support = weighted_mean(
        matrix, np.array([0, 8, np.nan]), [True, True, True]
    )
    np.testing.assert_allclose(values[:1], 6)
    assert np.isnan(values[1]) and support[1] == 0
    static = tmp_path / "frontend/public/data/static"
    static.mkdir(parents=True)
    (static / "manifest.json").write_text(
        json.dumps(
            {
                "grid": {"id": "fixed", "cells": []},
                "fields": [
                    {
                        "id": "depth",
                        "sha256": "abc",
                        "description": "Fixed H",
                        "population": [1, 2],
                    }
                ],
            }
        )
    )
    template = comparison_template(tmp_path)
    assert len(template["months"]) == 24
    assert template["months"][0] == "1979-01" and template["months"][-1] == "1980-12"
    assert template["timestamps"][0] == "1979-02-01T00:00:00Z"
    assert template["timestamps"][-1] == "1981-01-01T00:00:00Z"


def test_future_preview_export_uses_static_only_and_preserves_calendar_missing(
    tmp_path,
):
    from ssta_model.interactive_preview import export_preview, parameters

    static = tmp_path / "frontend/public/data/static"
    static.mkdir(parents=True)
    cells = [
        {
            "id": f"comparison-{i}",
            "west": i * 0.5,
            "east": (i + 1) * 0.5,
            "south": 40,
            "north": 40.5,
        }
        for i in range(2)
    ]
    (static / "manifest.json").write_text(
        json.dumps(
            {
                "grid": {"id": "same", "cells": cells},
                "fields": [
                    {
                        "id": "depth",
                        "sha256": "depth",
                        "description": "Fixed H",
                        "population": [50, 50],
                    }
                ],
            }
        )
    )
    np.array([50, 50], dtype="<f4").tofile(static / "depth.bin")
    cache = tmp_path / "cache"
    cache.mkdir()
    np.save(cache / "era5.npy", np.tile([1.0, np.nan], (24, 1)))
    np.save(cache / "display_area.npy", np.array([1.0, 0]))
    state = np.tile([[1.0, np.nan]], (24, 1, 1))
    data = {
        "north": {
            "active": np.array([[True, False]]),
            "core": np.array([[True, False]]),
        }
    }
    output = tmp_path / "new-run"
    export_preview(
        tmp_path,
        output,
        cache,
        {"north": state},
        {"north": state},
        data,
        {"north": csr_matrix(np.eye(2))},
        parameters(advection=False),
        "new-identity",
    )
    manifest = json.loads((output / "display/manifest.json").read_text())
    assert len(manifest["frames"]) == 24
    assert manifest["months"][-1] == "1980-12"
    assert manifest["timestamps"][-1] == "1981-01-01T00:00:00Z"
    assert np.isnan(
        np.fromfile(output / "display/frames/0023.bin", dtype="<f4")[[1, 3]]
    ).all()
    assert (output / "display/control/manifest.json").exists()
    assert not (tmp_path / "runs/historical_surface_flux_bilinear_h").exists()


def test_identical_static_rebuild_reuses_hash_bound_cache(tmp_path, monkeypatch):
    from ssta_model.data import preview_cache
    from ssta_model.data.preview import cache_identity

    source = tmp_path / "static.json"
    source.write_text("unchanged fixed science")
    monkeypatch.setattr(preview_cache, "sources", lambda root, config: [source])
    monkeypatch.setattr(
        preview_cache,
        "load_configuration",
        lambda *args: {"initial_conditions": {"kind": "era5", "month": "1979-01"}},
    )
    fingerprints = {"static.json": digest(source)}
    identity = cache_identity(
        {
            "schema": "half-degree-wet-footprints-v3",
            "libraries": {
                k: preview_cache.version(k)
                for k in ("numpy", "scipy", "xarray", "netCDF4")
            },
            "sources": fingerprints,
        }
    )
    base = tmp_path / "runs/application_cache/preview"
    folder = base / identity
    folder.mkdir(parents=True)
    products = {}
    for name in (
        "north.npz",
        "south.npz",
        "north_overlap.npz",
        "south_overlap.npz",
        "era5.npy",
        "display_area.npy",
    ):
        (folder / name).write_bytes(b"validated cached input")
        products[name] = digest(folder / name)
    manifest = {
        "identity": identity,
        "sources": fingerprints,
        "products": products,
    }
    (folder / "manifest.json").write_text(json.dumps(manifest))
    (base / "index.json").write_text(json.dumps({"stamps": {}, "identity": identity}))
    returned, _, timing = preview_cache.prepare_cache(tmp_path)
    assert returned == folder and timing["reused"]
    assert json.loads((base / "index.json").read_text())["stamps"] == {}
    (folder / "north.npz").write_bytes(b"changed cache")
    with pytest.raises(ValueError, match="integrity"):
        preview_cache.prepare_cache(tmp_path)
