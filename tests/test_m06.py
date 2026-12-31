import gzip
import json

import pytest

from experiments.verify_m06 import verify
from ssta_model.file_identity import digest


def test_m06_exact_only(tmp_path):
    docs = tmp_path / "docs"
    (docs / "archive").mkdir(parents=True)
    donor = tmp_path / "donor"
    donor.write_bytes(b"abc")
    sha = digest(donor)
    ledger = docs / "archive/m06_retired.json.gz"
    seal = tmp_path / "original.json"
    seal.write_text(json.dumps({"copy": sha}))
    with gzip.open(ledger, "wt") as stream:
        json.dump(
            dict(
                repository="ssta-model",
                status="retired",
                receipts={"original.json": digest(seal)},
                entries=[
                    [
                        "copy",
                        "donor",
                        sha,
                        3,
                        4096,
                        420,
                        "EXACT_FIELD",
                        ["original.json"],
                    ]
                ],
            ),
            stream,
        )
    (docs / "m06_registry.json").write_text(
        json.dumps({"ledger_sha256": digest(ledger)})
    )
    result = verify(tmp_path, required={}, records=json.loads(seal.read_text()))
    assert result["authorized_retired_absences"] == 1
    assert not result["fully_retained"]
    for records in ({"other": sha}, {"copy": "0" * 64}):
        with pytest.raises(ValueError):
            verify(tmp_path, required={}, records=records)
    with pytest.raises((ValueError, FileNotFoundError)):
        verify(tmp_path, required={"copy": sha})
    copy = tmp_path / "copy"
    copy.mkdir()
    with pytest.raises(ValueError, match="Non-file"):
        verify(tmp_path, required={})
    copy.rmdir()
    copy.write_bytes(b"bad")
    with pytest.raises(ValueError, match="changed"):
        verify(tmp_path, required={})
    copy.write_bytes(b"abc")
    assert verify(tmp_path, required={})["restored_original_hash_files"] == 1
    donor.write_bytes(b"xyz")
    with pytest.raises(ValueError, match="donor"):
        verify(tmp_path, required={})
    donor.unlink()
    with pytest.raises(ValueError, match="donor"):
        verify(tmp_path, required={})
    donor.write_bytes(b"abc")
    seal.write_bytes(b"changed")
    with pytest.raises(ValueError, match="protected"):
        verify(tmp_path, required={})
    ledger.write_bytes(b"changed")
    with pytest.raises(ValueError, match="checksum"):
        verify(tmp_path, required={})
