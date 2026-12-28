"""Protect the external E01 snapshot and its live amendment join."""

import hashlib
import json
from collections import Counter
from pathlib import Path

AREA = Path(__file__).resolve().parents[1] / "docs/engineering"


def test_external_snapshot_and_amendments():
    expected = {
        "e01_independent_audit.md": "2028d12e02bc4ebe64e6cb3f43ce7df8403566df0e82964bacd842f90ba88cbe",
        "e01_evidence.md": "eea724d903ceacdf976f36c622ebc4387418107c6b614aaca7a336a6d3efcc25",
        "e01_original_findings.json": "790c4dcc817e5b4293893ba92aff41f60d2f735141e6e3096893fec7b96b68be",
    }
    for name, digest in expected.items():
        assert hashlib.sha256((AREA / name).read_bytes()).hexdigest() == digest
    original = json.loads((AREA / "e01_original_findings.json").read_bytes())
    register = json.loads((AREA / "engineering_findings.json").read_bytes())
    assert register["source_sha256"] == expected["e01_original_findings.json"]
    assert original["revision"] == "801b2a583727659a90fa37abe21498c1a0449222"
    ids = {f"ENG-{i:03d}" for i in [*range(1, 16), *range(21, 25), *range(31, 35)]}
    assert ids == set(register["findings"]) == {r["id"] for r in original["records"]}
    assert Counter(r["severity"] for r in original["records"]) == dict(
        High=2, Medium=17, Low=4
    )
    table = (AREA / "README.md").read_text().splitlines()
    for i, record in enumerate(original["records"]):
        key = record["id"]
        row = register["findings"][key]
        assert row["original"] == f"e01_original_findings.json#/records/{i}"
        assert (
            record["status"] == "Open at E01c" and row["severity"] == record["severity"]
        )
        assert row["history"][0]["status"] == "Open"
        assert row["history"][-1]["status"] == row["status"]
        assert all(
            row[field]
            for field in ("owner", "scope", "disposition", "outstanding", "reopen")
        )
        for fields in register["inherited"].values():
            for field in fields if isinstance(fields, list) else [fields]:
                assert record[field]
        for path in row["verification_evidence"]:
            assert (AREA / path).is_file()
        assert (
            f"| {key} | {row['severity']} | {row['owner']} | {record['title']} |"
            in table
        )


def test_e02a2_scope_and_amendment_history():
    register = json.loads((AREA / "engineering_findings.json").read_bytes())
    rows = register["findings"]
    gate = register["publication_gate"]
    assert rows[gate["id"]]["history"][1]["status"] == gate["otherwise"]
    ids = {1, 4, 5, 6, 7, 15, 31, 32, 33, 34}
    changed = {
        int(key[-3:]): amendment["status"]
        for key, row in rows.items()
        for amendment in row["history"]
        if amendment["stage"] == "E02a-2"
    }
    assert set(changed) == ids
    for i in ids:
        assert changed[i] == (
            "Partially mitigated" if i in (5, 6, 7) else gate["on_success"]
        )
