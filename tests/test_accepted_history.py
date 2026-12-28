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
        lambda k, a: ({"state.bin"}, set(), set()),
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
        AcceptedHistory(
            tmp_path, out, {"config": "changed"}, h.order, h.contract
        ).verified_prefix()
    f.write_bytes(b"modified")
    with pytest.raises(ValueError):
        h.verified_prefix()


def test_gap_and_dependency_mutation_rejected(tmp_path):
    out = tmp_path / "run"
    out.mkdir()
    dep = tmp_path / "control.nc"
    dep.write_bytes(b"control endpoint")
    h = AcceptedHistory(
        tmp_path,
        out,
        {},
        ["control/1", "full/1", "control/2"],
        lambda k, a: (set(), {"control.nc"}, set()),
    )
    fp = {"control.nc": __import__("hashlib").sha256(dep.read_bytes()).hexdigest()}
    h.accept(0, {}, fp, {}, {"passed": True})
    h.accept(1, {}, fp, {}, {"passed": True})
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


@pytest.mark.parametrize("length", [1, 2])
@pytest.mark.parametrize(
    "fault",
    "empty state diagnostic dependency verification extra changed deleted audit identity time chain truncated missing head stale unknown link size".split(),
)
def test_bound_tail(tmp_path, length, fault):
    from ssta_model.data.prepare import checksum

    groups = ({"state", "diagnostic"}, {"dependency"}, {"verification"})
    order = ["first", "second"][:length]
    h = AcceptedHistory(
        tmp_path, tmp_path / "out", {"case": "tiny"}, order, lambda k, a: groups
    )
    for name in set.union(*groups):
        (tmp_path / name).write_text(name)
    for i in range(length):
        h.accept(
            i,
            *[{k: checksum(tmp_path / k) for k in group} for group in groups],
            {"passed": True},
        )
    assert h.verified_prefix() == length
    key = order[-1]
    path = h.marker(key)
    head = h.head(key)
    receipt = json.loads(path.read_bytes())
    state = tmp_path / "state"
    if fault == "changed":
        state.write_text("wrong")
    elif fault == "deleted":
        state.unlink()
    elif fault == "link":
        state.rename(tmp_path / "other")
        state.symlink_to(tmp_path / "other")
    elif fault == "unknown":
        atomic_json(h.marker("unknown"), {})
    elif fault == "missing":
        path.unlink()
    elif fault == "head":
        head.unlink()
    elif fault == "stale":
        head.write_text("{}")
    elif fault == "truncated":
        path.write_text("{")
    else:
        if fault == "empty":
            receipt["files"] = {}
        elif fault in ("state", "diagnostic"):
            del receipt["files"][fault]
        elif fault == "dependency":
            receipt["dependencies"] = {}
        elif fault == "verification":
            receipt["verification_files"] = {}
        elif fault == "extra":
            receipt["files"]["dependency"] = checksum(tmp_path / "dependency")
        elif fault == "audit":
            receipt["audit"]["passed"] = False
        elif fault == "identity":
            receipt["identity"] = {}
        elif fault == "time":
            receipt["accepted_at_UTC"] = "2000-01-01T00:00:00+00:00"
        elif fault == "size":
            receipt["sizes"]["state"] += 1
        elif fault == "chain":
            receipt["previous_global_receipt_sha256"] = "wrong"
        path.write_text(json.dumps(receipt))
        if fault != "time":
            # Even a recomputed head cannot authorize an incomplete inventory.
            binding = json.loads(head.read_bytes())
            binding["receipt_sha256"] = checksum(path)
            head.write_text(json.dumps(binding))
    with pytest.raises(ValueError):
        h.verified_prefix()


def test_no_escape_or_indirect_dependency(tmp_path):
    from ssta_model.data.prepare import checksum

    state = tmp_path / "state"
    state.write_text("state")
    (tmp_path / "alias").symlink_to(tmp_path, target_is_directory=True)
    for path in ("../state", str(state), "alias/state"):
        h = AcceptedHistory(
            tmp_path,
            tmp_path / "out",
            {},
            ["trial"],
            lambda k, a: ({path}, set(), set()),
        )
        with pytest.raises(ValueError):
            h.accept(0, {path: checksum(state)}, {}, {}, {"passed": True})
        assert not h.marker("trial").exists()


@pytest.mark.parametrize("cut", ["prepared", "committed"])
def test_crash_after_publication(tmp_path, monkeypatch, cut):
    import ssta_model.accepted_history as journal
    from ssta_model.data.prepare import checksum

    state = tmp_path / "state"
    state.write_text("endpoint")
    records = {"state": checksum(state)}

    def reopen():
        return AcceptedHistory(
            tmp_path,
            tmp_path / "out",
            {},
            ["trial"],
            lambda k, a: ({"state"}, set(), set()),
        )

    def stop(path, value):
        atomic_json(path, value)
        if path.parent.name == cut:
            raise InterruptedError

    with monkeypatch.context() as m:
        m.setattr(journal, "atomic_json", stop)
        with pytest.raises(InterruptedError):
            reopen().accept(0, records, {}, {}, {"passed": True})
    h = reopen()
    assert h.verified_prefix() == int(cut == "committed")
    if cut == "prepared":
        h.accept(0, records, {}, {}, {"passed": True})
    assert reopen().verified_prefix() == 1
    with pytest.raises(ValueError):
        reopen().accept(0, records, {}, {}, {"passed": True})


def test_missing_upstream_not_an_interruption(tmp_path):
    p = tmp_path / "candidate"
    p.mkdir()
    (p / "state").write_text("intact")
    with pytest.raises(FileNotFoundError):
        recover_or_compute(
            tmp_path,
            p,
            ["state"],
            tmp_path / "archive",
            lambda _: pytest.fail("unexpected recompute"),
            lambda _: (tmp_path / "absent_input").read_bytes(),
        )
    assert (p / "state").read_text() == "intact"
