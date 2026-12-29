"""Compact headless histories: linear visits, pinned dependencies and full boundaries."""

import json
from collections import Counter

import pytest

from ssta_model import accepted_history as journal
from ssta_model import headless, prospective
from ssta_model.qualification import inputs
from ssta_model.verify_history import inspect


@pytest.fixture
def admission():
    return prospective.admit(headless.ROOT, "numpy", fixture=inputs, qualification=True)


def test_linear_and_read_only(tmp_path, admission, monkeypatch):
    visits = Counter()
    validate = journal.CompactHistory._validate

    def counted(self, key, receipt):
        visits[key] += 1
        return validate(self, key, receipt)

    monkeypatch.setattr(journal.CompactHistory, "_validate", counted)
    history = headless.run(tmp_path, admission)
    assert visits == dict.fromkeys(history.order, 2)
    manifest = history.out / "inputs.json"
    pin = headless.checksum(manifest)
    for key in history.order:
        receipt = headless.read(history.marker(key))
        assert receipt["version"] == 3
        assert receipt["identity"] == {"manifest_sha256": pin}

    def snapshot():
        return {
            p: (p.stat().st_mtime_ns, headless.checksum(p))
            for p in tmp_path.rglob("*")
            if p.is_file()
        }

    before = snapshot()
    with journal.exclusive_writer(history.out):
        with pytest.raises(BlockingIOError):
            inspect(tmp_path)
    assert inspect(tmp_path, pin) == (3, 8, pin)
    with pytest.raises(ValueError):
        inspect(tmp_path, "0" * 64)
    assert snapshot() == before
    manifest.write_bytes(manifest.read_bytes() + b" ")
    with pytest.raises(ValueError, match="manifest"):
        inspect(tmp_path)


@pytest.mark.parametrize("active", [True, False])
def test_changed_after_acceptance(tmp_path, admission, active):
    out = tmp_path / "output"

    def damage(event, i):
        if event.startswith("computed") and i == 0:
            path = (
                out
                / "L_control/north/2008-02"
                / ("states.nc" if active else "tendencies.nc")
            )
            data = path.read_bytes()
            path.write_bytes(data[:-1] + bytes([data[-1] ^ 1]))

    with pytest.raises(ValueError):
        headless.run(tmp_path, admission, damage)
    heads = list((out / "committed").rglob("*.json"))
    assert len(heads) == (1 if active else 8)
    with pytest.raises(ValueError):
        headless.run(tmp_path, admission)
    with pytest.raises(ValueError):
        inspect(tmp_path)


def test_v2_inspection_not_resume(tmp_path, admission):
    history = headless.run(tmp_path, admission)
    # Construct a separate legacy journal over the synthetic products.
    identity = dict(history.identity)
    del identity["journal_version"]
    records = [json.loads(history.marker(k).read_bytes()) for k in history.order]
    for key in history.order:
        history.marker(key).unlink()
        history.head(key).unlink()
    manifest = history.out / "inputs.json"
    manifest.unlink()
    journal.atomic_json(manifest, identity)
    legacy = journal.AcceptedHistory(
        tmp_path, history.out, identity, history.order, history.contract
    )
    for i, record in enumerate(records):
        legacy.accept(
            i,
            record["files"],
            record["dependencies"],
            record["verification_files"],
            record["audit"],
        )
    assert inspect(tmp_path) == (2, 8, headless.checksum(manifest))
    with pytest.raises(ValueError, match="manifest"):
        headless.run(tmp_path, admission)
    assert legacy.verified_prefix() == 8
