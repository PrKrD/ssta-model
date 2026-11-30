"""The archive ledger stays verifiable without local scientific datasets."""

import hashlib
import json
from pathlib import Path


def test_report_relocations_preserve_recorded_identity_and_current_links():
    root = Path(__file__).resolve().parents[1]
    manifest = json.loads((root / "docs/architecture_relocations.json").read_text())
    assert manifest["scientific_files_relocated"] == 0
    assert manifest["scientific_bytes_relocated"] == 0
    assert len(manifest["relocations"]) == 7
    assert sum(r["bytes"] for r in manifest["relocations"]) == 227354
    for record in manifest["relocations"]:
        assert record["relocation_verified"]
        assert record["original_sha256"] == record["relocation_sha256"]
        assert not record["scientific_data"]
        assert not (root / record["old_path"]).exists()
        current = root / record["new_path"]
        assert current.is_relative_to(root / "docs/archive/investigations")
        assert (
            hashlib.sha256(current.read_bytes()).hexdigest()
            == (record["current_sha256"])
        )
        for reference in record["reference_updates"]:
            assert (root / reference).is_file()
