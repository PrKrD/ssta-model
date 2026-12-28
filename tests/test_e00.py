"""Portable documentation checks with deliberately damaged temporary copies."""

import importlib
import shutil
from pathlib import Path

import pytest


@pytest.fixture
def migration(monkeypatch):
    monkeypatch.syspath_prepend(str(Path("experiments").resolve()))
    return importlib.import_module("e00")


def test_crosswalk(migration):
    migration.verify_archive(Path.cwd())
    migration.verify_crosswalk(Path.cwd())


def test_archive_rejects_missing_or_redirect(migration, tmp_path):
    destination = tmp_path / migration.ARCHIVE
    shutil.copytree(migration.ARCHIVE, destination)
    snapshot = destination / Path(migration.ORIGINALS[1]).name
    snapshot.write_bytes(Path(migration.ORIGINALS[1]).read_bytes())
    with pytest.raises(ValueError, match="snapshot mismatch"):
        migration.verify_archive(tmp_path)
    snapshot.unlink()
    with pytest.raises(FileNotFoundError):
        migration.verify_archive(tmp_path)


def test_navigation(migration):
    for path in (
        *migration.ORIGINALS,
        "PROVENANCE.md",
        "docs/experiment_index.md",
        migration.ARCHIVE / "README.md",
        "docs/e00_documentation_migration.md",
    ):
        assert migration.check_links(Path.cwd(), path, Path(path).read_text())
    with pytest.raises(ValueError, match="missing anchor"):
        migration.check_links(
            Path.cwd(), "PROJECT_STATE.md", "[missing](PROVENANCE.md#absent)"
        )
