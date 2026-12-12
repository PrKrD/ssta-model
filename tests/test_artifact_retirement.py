import hashlib
import json

import pytest

from ssta_model.artifact_retirement import bounded_path, verify_records


def case(tmp_path):
    p = tmp_path / "bulk.nc"
    p.write_bytes(b"original scientific bytes")
    sha = hashlib.sha256(p.read_bytes()).hexdigest()
    return (
        p,
        sha,
        {
            "repository": "ssta-model",
            "path": "bulk.nc",
            "sha256": sha,
            "status": "retired",
        },
    )


def check(tmp_path, records, rows, required=None):
    return verify_records(
        tmp_path,
        records,
        repository="ssta-model",
        retired=rows,
        required_records=required or {},
    )


def test_exact_authorized_retirement_and_manifest_preserved(tmp_path):
    p, sha, row = case(tmp_path)
    m = tmp_path / "integrity.json"
    m.write_text(json.dumps({"bulk.nc": sha}))
    old = m.read_bytes()
    p.unlink()
    result = check(tmp_path, json.loads(m.read_text()), [row])
    assert result["authorized_retired_absences"] == 1 and not result["fully_retained"]
    assert m.read_bytes() == old


def test_unexpected_deletion_and_wrong_hash_fail(tmp_path):
    p, sha, row = case(tmp_path)
    p.unlink()
    with pytest.raises(ValueError):
        check(tmp_path, {"bulk.nc": sha}, [])
    with pytest.raises(ValueError):
        check(tmp_path, {"bulk.nc": "0" * 64}, [row])


def test_changed_and_unverified_regenerated_file_fail(tmp_path):
    p, sha, row = case(tmp_path)
    p.write_bytes(b"different regenerated container")
    with pytest.raises(ValueError):
        check(tmp_path, {"bulk.nc": sha}, [row])
    p.write_bytes(b"original scientific bytes")
    result = check(tmp_path, {"bulk.nc": sha}, [row])
    assert result["fully_retained"] and result["restored_original_hash_files"] == 1


def test_required_input_cannot_be_exempted(tmp_path):
    p, sha, row = case(tmp_path)
    p.unlink()
    with pytest.raises(ValueError, match="Required input"):
        check(tmp_path, {"bulk.nc": sha}, [row], {"bulk.nc": sha})


def test_symlinks_traversal_and_pending_rows_rejected(tmp_path):
    p, sha, row = case(tmp_path)
    (tmp_path / "link").symlink_to(p)
    with pytest.raises(ValueError):
        bounded_path(tmp_path, "../bulk.nc")
    with pytest.raises(ValueError):
        bounded_path(tmp_path, "link")
    with pytest.raises(ValueError):
        check(tmp_path, {"bulk.nc": sha}, [{**row, "status": "planned"}])


def test_noncanonical_path_cannot_alias_required_file(tmp_path):
    for name in ["sub/./file", "sub//file", "sub/file/"]:
        with pytest.raises(ValueError):
            bounded_path(tmp_path, name)


def test_published_registry_rejects_tampered_ledger(tmp_path):
    import gzip

    from ssta_model.artifact_retirement import policy

    docs = tmp_path / "docs"
    docs.mkdir()
    registry = {}
    for kind, value in [
        ("ledger", {"entries": []}),
        ("required_inputs", {}),
        ("classes", {}),
    ]:
        path = docs / (kind + (".json" if kind == "classes" else ".json.gz"))
        if kind == "classes":
            path.write_text(json.dumps(value))
        else:
            with gzip.open(path, "wt") as stream:
                json.dump(value, stream)
        registry[kind] = {
            "path": "docs/" + path.name,
            "sha256": hashlib.sha256(path.read_bytes()).hexdigest(),
        }
    (docs / "m02_retirement_registry.json").write_text(json.dumps(registry))
    assert policy(tmp_path)["ledger"]["entries"] == []
    (docs / "ledger.json.gz").write_bytes(b"tampered")
    with pytest.raises(ValueError, match="registry hash mismatch"):
        policy(tmp_path)
