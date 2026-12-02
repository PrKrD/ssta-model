"""The data layout and location ledger do not depend on private scientific inputs."""

import json
from pathlib import Path

from ssta_model.data.wind_stress import EXTERNAL
from ssta_model.paths import (
    partner_root,
    project_root,
    resolve_path,
    stress_regression_root,
)


def test_data_relocation_ledger_retains_every_original_hash_and_current_location():
    root = project_root()
    ledger = json.loads((root / "docs/data_relocations.json").read_text())
    assert ledger["relocated_files"] == len(ledger["relocations"]) == 24
    assert ledger["relocated_bytes"] == 1849187370
    assert not ledger["scientific_duplicates_removed"]
    assert ledger["required_old_directories_absent"]
    for item in ledger["relocations"]:
        assert item["verified"]
        assert item["sha256_before"] == item["sha256_after"]
        assert Path(item["old_absolute_path"]).is_absolute()
        assert Path(item["new_absolute_path"]).is_absolute()
        assert resolve_path(root, item["old_path"]) == root / item["new_path"]
        assert item["new_path"].startswith("data/raw/")
    assert sum(i["bytes"] for i in ledger["relocations"]) == ledger["relocated_bytes"]
    assert resolve_path(root, EXTERNAL) == stress_regression_root(root)
    assert partner_root(root) == root / "data/raw/partner_circulation"


def test_data_root_has_only_raw_processed_and_readme():
    # Both checkout and data-less CI workspaces obey the top-level contract.
    root = Path(__file__).resolve().parents[1] / "data"
    assert not (root / "external").exists()
    assert not (root / "temp").exists()
    # Finder metadata is ignored by Git and is not a scientific data category.
    assert {p.name for p in root.iterdir() if p.name != ".DS_Store"} <= {
        "raw",
        "processed",
        "README.md",
    }
