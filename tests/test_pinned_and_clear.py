"""Pinned publication and strictly scoped clearing use only disposable fixtures."""

import hashlib
import json
from datetime import UTC, datetime
from threading import Event
from unittest.mock import patch

import pytest
from fastapi.testclient import TestClient

from ssta_model.api import create_app
from ssta_model.interactive_storage import (
    prune_completed,
    remove_completed,
    write_state,
)
from ssta_model.pinned_experiments import pinned_entries, verify_pinned


def completion(root, number, **extras):
    folder = root / "runs/interactive_damping" / f"{number:032x}"
    (folder / "display").mkdir(parents=True)
    (folder / "display/manifest.json").write_text('{"name":"Fixture preview"}')
    write_state(
        folder,
        "completed",
        mode="preview",
        completed_at=datetime.now(UTC).isoformat(),
        **extras,
    )
    return folder


def pinned(root):
    config = root / "configs"
    config.mkdir(exist_ok=True)
    (config / "pinned_experiments.toml").write_text(
        '[experiments.paint_mean]\nname="Pinned mean"\ndirectory="runs/pinned_experiments/test/mean"\nkind="paint-drop"\n'
    )
    path = root / "runs/pinned_experiments/test/mean"
    (path / "frames").mkdir(parents=True)
    (path / "manifest.json").write_text('{"format":"sst-paint-drop-f32-v1"}')
    (path / "frames/0000.bin").write_bytes(b"1234")
    records = {
        str(p.relative_to(path.parent)): hashlib.sha256(p.read_bytes()).hexdigest()
        for p in path.rglob("*")
        if p.is_file()
    }
    (path.parent / "integrity.json").write_text(json.dumps(records))
    return path


def test_pinned_persists_restart_epoch_retention_and_clear(tmp_path):
    pin = pinned(tmp_path)
    static = tmp_path / "frontend/public/data/static"
    static.mkdir(parents=True)
    (static / "depth.bin").write_bytes(b"static")
    cache = tmp_path / "runs/application_cache/preview"
    cache.mkdir(parents=True)
    (cache / "required").write_text("shared input")
    folders = [completion(tmp_path, i) for i in range(8)]
    protected = completion(tmp_path, 30, protected=True)
    prune_completed(tmp_path / "runs/interactive_damping")
    for _ in range(2):
        with TestClient(create_app(tmp_path)) as client:
            catalog = client.get("/api/experiments").json()["experiments"]
            assert catalog[0]["id"] == "paint_mean" and catalog[0]["available"]
            assert client.get(catalog[0]["manifestUrl"]).status_code == 200
    with TestClient(create_app(tmp_path)) as client:
        plan = client.get("/api/experiments/clear-plan").json()
        assert plan["count"] == 5
        response = client.post("/api/experiments/clear", json={"token": plan["token"]})
        assert response.status_code == 200 and response.json()["count"] == 5
        assert client.get("/api/experiments").json()["experiments"][0]["pinned"]
        assert client.get("/api/experiments/clear-plan").json()["count"] == 0
    assert not any(p.exists() for p in folders)
    assert pin.is_dir() and protected.is_dir()
    assert (static / "depth.bin").read_bytes() == b"static"
    assert (cache / "required").read_text() == "shared input"
    (tmp_path / "configs/viewer_experiments.toml").write_text(
        '[history]\nepoch="reset-again"\n'
    )
    with TestClient(create_app(tmp_path)) as client:
        assert (
            client.get("/api/experiments").json()["experiments"][0]["id"]
            == "paint_mean"
        )


def test_clear_refuses_paths_symlinks_changed_plan_and_protected(tmp_path):
    folder = completion(tmp_path, 1)
    protected = completion(tmp_path, 2, protected=True)
    linked = completion(tmp_path, 3)
    (linked / "unsafe").symlink_to(protected, target_is_directory=True)
    outside = tmp_path / "authoritative"
    outside.mkdir()
    (tmp_path / "runs/interactive_damping" / ("a" * 32)).symlink_to(
        outside, target_is_directory=True
    )
    with TestClient(create_app(tmp_path)) as client:
        plan = client.get("/api/experiments/clear-plan").json()
        assert plan["count"] == 1
        assert (
            client.post(
                "/api/experiments/clear",
                json={"token": plan["token"], "paths": [str(outside)]},
            ).status_code
            == 422
        )
        assert (
            client.post("/api/experiments/clear", json={"token": "../"}).status_code
            == 422
        )
        completion(tmp_path, 4)
        assert (
            client.post(
                "/api/experiments/clear", json={"token": plan["token"]}
            ).status_code
            == 409
        )
    for unsafe in ["../authoritative", protected.name, linked.name, "a" * 32]:
        with pytest.raises(ValueError):
            remove_completed(folder.parent, [unsafe])
    assert all(p.exists() for p in [folder, protected, linked, outside])


def test_clear_never_removes_active_or_downloaded_run(tmp_path):
    folder = completion(tmp_path, 1)
    started, release = Event(), Event()

    def execute(root, path, settings):
        started.set()
        assert release.wait(5)
        (path / "display").mkdir()
        (path / "display/manifest.json").write_text("{}")

    with TestClient(create_app(tmp_path, preview_execute=execute)) as client:
        run = client.post(
            "/api/run", json={"mode": "preview", "gamma_w_m2_k": 10}
        ).json()
        assert started.wait(2)
        # Delay FileResponse's background release to model an in-flight download.
        pending = []
        with patch(
            "ssta_model.api.BackgroundTask",
            side_effect=lambda callback, *args: pending.append((callback, args)),
        ):
            assert (
                client.get(f"/api/results/{folder.name}/manifest.json").status_code
                == 200
            )
        plan = client.get("/api/experiments/clear-plan").json()
        assert plan["count"] == 0
        assert (
            client.post("/api/experiments/clear", json={"token": plan["token"]}).json()[
                "count"
            ]
            == 0
        )
        assert folder.exists() and (folder.parent / run["run_id"]).exists()
        for callback, args in pending:
            callback(*args)
        release.set()


def test_pinned_missing_corrupt_and_unsafe_are_explicit(tmp_path):
    pin = pinned(tmp_path)
    verify_pinned(pin)
    (pin / "frames/0000.bin").write_bytes(b"damage")
    with pytest.raises(ValueError, match="integrity"):
        verify_pinned(pin)
    with TestClient(create_app(tmp_path)) as client:
        item = client.get("/api/experiments").json()["experiments"][0]
        assert not item["available"]
        assert (
            client.get("/api/experiments/paint_mean/frames/0000.bin").status_code == 409
        )
    (tmp_path / "configs/pinned_experiments.toml").write_text(
        '[experiments.escape]\nname="unsafe"\ndirectory="runs/pinned_experiments/../../data"\n'
    )
    with pytest.raises(ValueError, match="Unsafe"):
        pinned_entries(tmp_path)


def test_clear_refuses_symlink_expiry_marker(tmp_path):
    folder = completion(tmp_path, 1)
    outside = tmp_path / "source-input"
    outside.write_text("preserve")
    expiry = folder.parent / ".expired"
    expiry.mkdir()
    (expiry / folder.name).symlink_to(outside)
    with pytest.raises(ValueError, match="linked expiry marker"):
        remove_completed(folder.parent, [folder.name])
    assert folder.is_dir() and outside.read_text() == "preserve"


@pytest.mark.parametrize("grouped", [False, True])
def test_all_regional_pins_survive_clear_pruning_and_restart(tmp_path, grouped):
    config = tmp_path / "configs"
    config.mkdir()
    definitions = []
    protected_paths = []
    for region in ["atlantic", "north_pacific", "south_atlantic", "southern_indian"]:
        path = tmp_path / f"runs/pinned_experiments/{region}_paint_drop/variable"
        path.mkdir(parents=True)
        (path / "manifest.json").write_text('{"format":"sst-paint-drop-f32-v2"}')
        records = {
            "variable/manifest.json": hashlib.sha256(
                (path / "manifest.json").read_bytes()
            ).hexdigest()
        }
        (path.parent / "integrity.json").write_text(json.dumps(records))
        protected_paths.append(path)
        definitions.append(
            f'[experiments.{region}_paint]\nname="Pinned {region}"\ndirectory="runs/pinned_experiments/{region}_paint_drop/variable"\nkind="paint-drop"\n'
        )
    (config / "pinned_experiments.toml").write_text("\n".join(definitions))
    if grouped:
        with (config / "pinned_experiments.toml").open("a") as stream:
            stream.write(
                '\n[collections.paint_drops]\nname="📌 Paint Drops"\n[collections.paint_drops.datasets]\n'
            )
            for region in [
                "atlantic",
                "north_pacific",
                "south_atlantic",
                "southern_indian",
            ]:
                stream.write(f'{region}_paint="{region.replace("_", " ").title()}"\n')
    for number in range(7):
        completion(tmp_path, number)
    prune_completed(tmp_path / "runs/interactive_damping")
    with TestClient(create_app(tmp_path)) as client:
        entries = client.get("/api/experiments").json()["experiments"]
        assert len([entry for entry in entries if entry.get("pinned")]) == (
            1 if grouped else 4
        )
        children = entries[0]["datasets"] if grouped else entries[:4]
        if grouped:
            assert entries[0]["name"] == "📌 Paint Drops"
            assert [child["name"] for child in children] == [
                "Atlantic",
                "North Pacific",
                "South Atlantic",
                "Southern Indian",
            ]
        for child in children:
            assert child["available"] and child["pinned"]
            assert client.get(child["manifestUrl"]).status_code == 200
        plan = client.get("/api/experiments/clear-plan").json()
        assert plan["count"] == 5
        assert (
            client.post("/api/experiments/clear", json={"token": plan["token"]}).json()[
                "count"
            ]
            == 5
        )
    with TestClient(create_app(tmp_path)) as client:
        entries = client.get("/api/experiments").json()["experiments"]
        assert len(entries) == (1 if grouped else 4)
        for child in entries[0]["datasets"] if grouped else entries:
            assert client.get(child["manifestUrl"]).status_code == 200
    for path in protected_paths:
        verify_pinned(path)
