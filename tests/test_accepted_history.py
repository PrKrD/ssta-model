import json

import pytest

from ssta_model.accepted_history import (
    AcceptedHistory,
    ActiveWriter,
    atomic_json,
    exclusive_writer,
    recover_or_compute,
)


def test_exclusive_writer_and_atomic_no_clobber(tmp_path):
    with exclusive_writer(tmp_path):
        with pytest.raises(ActiveWriter):
            with exclusive_writer(tmp_path):
                pass
    with exclusive_writer(tmp_path):
        pass
    path = tmp_path / "receipt.json"
    atomic_json(path, {"complete": True})
    old = path.read_bytes()
    with pytest.raises(FileExistsError):
        atomic_json(path, {"complete": False})
    assert path.read_bytes() == old


def test_contiguous_history_fingerprints_and_identity(tmp_path):
    out = tmp_path / "run"
    out.mkdir()
    f = tmp_path / "state.bin"
    f.write_bytes(b"exact endpoint")
    h = AcceptedHistory(
        tmp_path,
        out,
        {"config": "a", "source": "b"},
        ["control/1", "full/1", "control/2"],
    )
    with pytest.raises(ValueError):
        h.accept(
            1,
            {"state.bin": __import__("hashlib").sha256(f.read_bytes()).hexdigest()},
            {},
            {},
            {},
        )
    records = {"state.bin": __import__("hashlib").sha256(f.read_bytes()).hexdigest()}
    h.accept(0, records, {}, {}, {"passed": True})
    assert h.verified_prefix() == 1
    with pytest.raises(ValueError):
        AcceptedHistory(tmp_path, out, {"config": "changed"}, h.order).verified_prefix()
    f.write_bytes(b"modified")
    with pytest.raises(ValueError):
        h.verified_prefix()


def test_gap_and_dependency_mutation_rejected(tmp_path):
    out = tmp_path / "run"
    out.mkdir()
    dep = tmp_path / "control.nc"
    dep.write_bytes(b"control endpoint")
    h = AcceptedHistory(tmp_path, out, {}, ["control/1", "full/1", "control/2"])
    fp = {"control.nc": __import__("hashlib").sha256(dep.read_bytes()).hexdigest()}
    h.accept(0, {}, fp, {}, {})
    h.accept(1, {}, fp, {}, {})
    h.marker("control/1").rename(out / "old.json")
    with pytest.raises(ValueError):
        h.verified_prefix()
    (out / "old.json").rename(h.marker("control/1"))
    dep.write_bytes(b"changed reservoir")
    with pytest.raises(ValueError):
        h.verified_prefix()


def test_complete_candidate_is_finalized_without_repeat(tmp_path):
    folder = tmp_path / "case"
    folder.mkdir()
    (folder / "state").write_bytes(b"done")
    calls = []
    value, mode = recover_or_compute(
        tmp_path,
        folder,
        ["state"],
        tmp_path / "incomplete",
        lambda p: calls.append(p),
        lambda p: (p / "state").read_bytes(),
    )
    assert value == b"done" and not calls and mode == "reused_complete_candidate"


def test_partial_only_preserved_and_failed_case_not_repeated(tmp_path):
    folder = tmp_path / "case"
    folder.mkdir()
    (folder / "partial").write_bytes(b"original incomplete bytes")

    def compute(p):
        p.mkdir()
        (p / "state").write_bytes(b"new completed case")

    recover_or_compute(
        tmp_path,
        folder,
        ["state"],
        tmp_path / "incomplete",
        compute,
        lambda p: (p / "state").read_bytes(),
    )
    assert (
        next((tmp_path / "incomplete").glob("*/partial")).read_bytes()
        == b"original incomplete bytes"
    )
    (folder / "failure.json").write_text("{}")
    with pytest.raises(RuntimeError):
        recover_or_compute(
            tmp_path,
            folder,
            ["state"],
            tmp_path / "incomplete",
            compute,
            lambda p: None,
        )


def test_truncated_unaccepted_output_preserved_but_physical_failure_stops(tmp_path):
    folder = tmp_path / "candidate"
    folder.mkdir()
    (folder / "result.json").write_text("{incomplete")
    calls = []

    def compute(p):
        calls.append(p)
        p.mkdir()
        (p / "result.json").write_text('{"passed": true}')

    recover_or_compute(
        tmp_path,
        folder,
        ["result.json"],
        tmp_path / "incomplete",
        compute,
        lambda p: json.loads((p / "result.json").read_text()),
    )
    assert len(calls) == 1
    assert (
        next((tmp_path / "incomplete").glob("*/result.json")).read_text()
        == "{incomplete"
    )

    def failed(p):
        raise AssertionError("original physical acceptance failed")

    with pytest.raises(AssertionError):
        recover_or_compute(
            tmp_path, folder, ["result.json"], tmp_path / "incomplete", compute, failed
        )
    assert len(calls) == 1
