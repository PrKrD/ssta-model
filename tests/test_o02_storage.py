"""Read-only inventories are restricted to supplied roots and verify duplicates."""

from ssta_model.analysis.storage import category, inventory


def test_inventory_duplicates_and_symlink_boundary(tmp_path):
    a, b = tmp_path / "a", tmp_path / "b"
    a.mkdir()
    b.mkdir()
    (a / "same").write_bytes(b"abc" * 20)
    (b / "same").write_bytes(b"abc" * 20)
    (b / "different").write_bytes(b"xyz" * 20)
    (a / "outside").symlink_to("/does/not/exist")
    before = {p: p.read_bytes() for p in [a / "same", b / "same", b / "different"]}
    result = inventory([a, b], minimum_duplicate_bytes=1)
    assert len(result["byte_identical_duplicate_groups"]) == 1
    assert len(result["byte_identical_duplicate_groups"][0]["paths"]) == 2
    assert result["roots"][str(a)]["regular_files"] == 1
    for p, data in before.items():
        assert p.read_bytes() == data


def test_inventory_categories():
    assert (
        category("runs/scientific_analysis/x/stage_states.nc")
        == "detailed_internal_stage_states"
    )
    assert category("data/raw/x.nc") == "raw_data"
    assert category("frontend/node_modules/foo") == "node_dependencies"
