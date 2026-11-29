"""Inventory identifies copies but never deletes scientific evidence."""

from ssta_model.analysis.storage_inventory import inventory


def test_exact_duplicate_inventory_preserves_every_file(tmp_path):
    canonical = tmp_path / "runs/advection_scheme_comparison/validated/field.nc"
    duplicate = tmp_path / "runs/advection_scheme_comparison/final/field.nc"
    canonical.parent.mkdir(parents=True)
    duplicate.parent.mkdir(parents=True)
    canonical.write_bytes(b"deterministic scientific field")
    duplicate.write_bytes(canonical.read_bytes())
    docs = tmp_path / "docs"
    docs.mkdir()
    (docs / "science.md").write_text(
        "Evidence: `runs/advection_scheme_comparison/validated/field.nc`."
    )
    output = tmp_path / "runs/inventory.json"
    result = inventory(tmp_path, output)
    assert result["deletions"] == []
    assert result["pilot_redundant_bytes"] == len(canonical.read_bytes())
    assert result["pilot_exact_duplicate_groups"][0]["canonical"].endswith(
        "validated/field.nc"
    )
    assert result["folders"][0]["reports"] == ["docs/science.md"]
    assert canonical.read_bytes() == duplicate.read_bytes()
