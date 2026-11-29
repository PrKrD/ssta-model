"""Display numbering never replaces scientific IDs, metadata or protected evidence."""

import json

from fastapi.testclient import TestClient

from ssta_model.api import create_app
from ssta_model.experiment_history import display_slots
from ssta_model.interactive_storage import prune_completed

from .test_pinned_and_clear import completion


def test_slots_stable_restart_reuse_and_clear_reset(tmp_path):
    folders = [completion(tmp_path, i) for i in range(5)]
    original_states = [p.joinpath("state.json").read_bytes() for p in folders]
    first = display_slots(tmp_path)
    assert [first[p.name] for p in folders] == [1, 2, 3, 4, 5]
    for _ in range(2):
        with TestClient(create_app(tmp_path)) as client:
            entries = client.get("/api/experiments").json()["experiments"]
            assert [e["name"] for e in entries] == ["1", "2", "3", "4", "5"]
            assert client.get(f"/api/results/{folders[2].name}").json()["name"] == "3"
    assert [p.joinpath("state.json").read_bytes() for p in folders] == original_states
    newest = completion(tmp_path, 6)
    prune_completed(newest.parent)
    later = display_slots(tmp_path)
    assert later[newest.name] == 1 and len(set(later.values())) == 5
    assert all(later[p.name] == first[p.name] for p in folders[1:])
    with TestClient(create_app(tmp_path)) as client:
        plan = client.get("/api/experiments/clear-plan").json()
        assert plan["count"] == 5
        assert (
            client.post(
                "/api/experiments/clear", json={"token": plan["token"]}
            ).status_code
            == 200
        )
    assert display_slots(tmp_path) == {}
    next_run = completion(tmp_path, 7)
    assert display_slots(tmp_path) == {next_run.name: 1}


def test_slot_migration_recovers_invalid_duplicates_and_excludes_evidence(tmp_path):
    a, b = completion(tmp_path, 1), completion(tmp_path, 2)
    protected = completion(tmp_path, 3, protected=True)
    path = a.parent / "display-slots.json"
    path.write_text(
        json.dumps({"epoch": None, "slots": {a.name: 2, b.name: 2, protected.name: 3}})
    )
    slots = display_slots(tmp_path)
    assert slots[a.name] == 2 and slots[b.name] == 1
    assert protected.name not in slots
    assert display_slots(tmp_path) == slots


def test_one_pinned_five_year_registration_per_declared_region():
    import tomllib
    from pathlib import Path

    registry = tomllib.loads(
        (
            Path(__file__).resolve().parents[1] / "configs/pinned_experiments.toml"
        ).read_text()
    )["experiments"]
    assert [
        key for key, entry in registry.items() if entry["kind"] == "paint-drop"
    ] == [
        "atlantic_paint",
        "north_pacific_paint",
        "south_atlantic_paint",
        "southern_indian_paint",
    ]
    entry = registry["atlantic_paint"]
    assert entry["name"] == "📌 Atlantic Paint Drop"
    assert entry["directory"] == "runs/pinned_experiments/atlantic_paint_drop/variable"


def test_protected_baseline_registration_uses_ordinary_sst_loader():
    from pathlib import Path

    from ssta_model.pinned_experiments import pinned_entries

    entry = pinned_entries(Path(__file__).resolve().parents[1])["baseline_sst"]
    assert entry["name"] == "📌 Baseline SST"
    assert entry["kind"] == "sst"
    assert entry["directory"] == "runs/pinned_experiments/baseline_sst/display"
