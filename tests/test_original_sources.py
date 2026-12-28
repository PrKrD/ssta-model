"""Portable, exact-path source lookups must not tolerate changed bytes."""

import hashlib
import json

import pytest

from ssta_model.data.original_sources import scientific_source, verify_original_sources


def test_portable_original_sources(tmp_path, monkeypatch):
    (tmp_path / "configs").mkdir()
    (tmp_path / "data").mkdir()
    source = tmp_path / "data" / "surface.nc"
    source.write_bytes(b"fixture")
    old = "backend/data/original.nc"
    row = {
        "local": "data/surface.nc",
        "bytes": len(b"fixture"),
        "sha256": hashlib.sha256(b"fixture").hexdigest(),
    }
    registry = tmp_path / "configs" / "m04_scientific_sources.json"
    registry.write_text(json.dumps({old: row}))
    monkeypatch.setattr(
        "ssta_model.data.original_sources.REGISTRY_SHA256",
        hashlib.sha256(registry.read_bytes()).hexdigest(),
    )
    assert scientific_source(tmp_path, old) == source
    assert verify_original_sources(tmp_path) == 1
    with pytest.raises(KeyError):
        scientific_source(tmp_path, "backend/data/unregistered.nc")
    registry.write_text(json.dumps({old: dict(row, local="data/wrong.nc")}))
    with pytest.raises(ValueError, match="registry"):
        scientific_source(tmp_path, old)
    registry.write_text(json.dumps({old: row}))
    source.write_bytes(b"changed")
    with pytest.raises(ValueError, match="fingerprint"):
        verify_original_sources(tmp_path)
    source.unlink()
    with pytest.raises(FileNotFoundError):
        scientific_source(tmp_path, old)
