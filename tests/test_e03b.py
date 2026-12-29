"""Exercise the package route, including the last uncommitted boundary."""

import json
import os
import shutil
import subprocess
import sys
from dataclasses import replace

import pytest

from ssta_model import accepted_history as journal
from ssta_model import headless as x
from ssta_model import prospective as p
from ssta_model.qualification import inputs


class Cut(Exception):
    pass


def portable(**kw):
    return p.admit(x.ROOT, "numpy", fixture=inputs, qualification=True, **kw)


@pytest.fixture
def admission():
    return portable()


@pytest.mark.parametrize(
    "change",
    [
        "member",
        "hemisphere",
        "phase",
        "donor",
        "activation",
        "gamma",
        "clock",
        "backend",
        "sites",
    ],
)
def test_effective(admission, change):
    rs, _ = x.runners(admission)
    r = rs["L0", "north"]
    if change == "member":
        r.context["member"] = "other"
    elif change == "hemisphere":
        r.h = "south"
    elif change == "phase":
        r.control = True
    elif change == "donor":
        r.prescribed_source_provider = None
    elif change == "activation":
        r.prescribed_source_provider.enabled = True
    elif change == "gamma":
        r.s.gamma = 16
    elif change == "clock":
        r.months[1] += 1
    elif change == "backend":
        r.case = replace(r.case, backend="native")
    else:
        r.locations.clear()
    with pytest.raises(ValueError):
        admission.check_runner(r, "B0", "north")


def test_no_launch(tmp_path, admission):
    with pytest.raises(ValueError):
        p.resolve(x.ROOT, "auto")
    with pytest.raises(ValueError, match="preflight"):
        x.run(tmp_path, replace(admission, plan=p.resolve(x.ROOT, "numpy")))
    assert not list(tmp_path.iterdir())
    wrong = replace(admission.plan, order=admission.plan.order[::-1])
    with pytest.raises(ValueError, match="schedule"):
        x.run(tmp_path, replace(admission, plan=wrong))
    with (
        journal.exclusive_writer(tmp_path / "output"),
        pytest.raises(journal.ActiveWriter),
    ):
        x.run(tmp_path, admission)


def heads(root):
    return {
        f.relative_to(root): x.checksum(f)
        for f in (root / "output/committed").rglob("*.json")
    }


def first(event, i):
    if event.startswith("computed") and i == 0:
        raise Cut


@pytest.fixture(scope="module")
def prefix(tmp_path_factory):
    root = tmp_path_factory.mktemp("prefix")
    with pytest.raises(Cut):
        x.run(root, portable(), first)
    assert len(heads(root)) == 1
    return root


@pytest.mark.parametrize(
    "damage",
    ["missing", "additional", "altered", "manifest", "gap", "identity", "control"],
)
def test_reject_restart(prefix, tmp_path, admission, damage):
    shutil.copytree(prefix, tmp_path, dirs_exist_ok=True)
    out = tmp_path / "output"
    folder = out / "L_control/north/2008-02"
    if damage == "missing":
        (folder / "monitor.json").unlink()
    elif damage == "control":
        (folder / "states.nc").unlink()
    elif damage == "additional":
        (folder / "extra").touch()
    elif damage == "altered":
        (folder / "budget.json").write_text("{}")
    elif damage == "manifest":
        (out / "inputs.json").write_text("{}")
    elif damage == "identity":
        admission = portable(member="other")
    else:
        f = next((out / "committed").rglob("*.json"))
        f.rename(f.with_name("2008-03.json"))
    before = heads(tmp_path)
    with pytest.raises((ValueError, FileNotFoundError)):
        x.run(tmp_path, admission)
    assert heads(tmp_path) == before and not (out / "L0").exists()


@pytest.mark.parametrize(
    "change",
    [
        "forcing",
        "clock",
        "endpoint",
        "mismatch",
        "configuration",
        "source",
        "candidate",
    ],
)
def test_before_acceptance(prefix, tmp_path, monkeypatch, admission, change):
    shutil.copytree(prefix, tmp_path, dirs_exist_ok=True)
    folder = tmp_path / "output/L0/north/2008-02"
    before = heads(tmp_path)

    if change == "mismatch":
        original = x.endpoint

        def misread(path):
            result = original(path)
            if path.parent.name == "2008-02":
                result[2, 5] += 1
                monkeypatch.setattr(x, "endpoint", original)
            return result

        monkeypatch.setattr(x, "endpoint", misread)

    def mutate(event, i):
        if event == "before":
            if change == "forcing":
                admission.prepared["north"][1].pcs[1, 0] += 1
            if change == "endpoint":
                (tmp_path / "output/L_control/north/2008-02/states.nc").write_bytes(
                    b"wrong"
                )
        if event == "created" and change == "clock":
            path = folder / "execution.json"
            path.write_text(json.dumps(dict(x.read(path), index=2)))
        if event == "validated":
            if change == "candidate":
                (folder / "monitor.json").write_text("[]")
            if i == 1 and change in ("configuration", "source"):
                inventory = p.inventory
                key = x.b.CONFIG if change == "configuration" else "new.py"
                monkeypatch.setattr(
                    p, "inventory", lambda *a: {**inventory(*a), key: "changed"}
                )

    with pytest.raises(ValueError):
        x.run(tmp_path, admission, mutate)
    if change in ("configuration", "source"):
        # E04b: inactive external edits block completion, not intermediate heads.
        assert before.items() <= heads(tmp_path).items()
        assert len(heads(tmp_path)) == 8
    else:
        assert heads(tmp_path) == before
        assert not (tmp_path / "output/accepted/L0").exists()


def test_last_boundary(prefix, tmp_path, monkeypatch, admission):
    shutil.copytree(prefix, tmp_path, dirs_exist_ok=True)
    original = journal.durable_files
    before = heads(tmp_path)

    def cut(root, records):
        original(root, records)
        if any(
            str(path).endswith("accepted/L0/south/2008-03.json") for path in records
        ):
            admission.prepared["south"][0]["data"]["H"][2, 5] += 1

    with monkeypatch.context() as m:
        m.setattr(journal, "durable_files", cut)
        with pytest.raises(ValueError):
            x.run(tmp_path, admission)
    assert before.items() <= heads(tmp_path).items()
    before = heads(tmp_path)
    assert len(before) == 7
    events = []
    h = x.run(tmp_path, portable(), lambda event, i: events.append((event, i)))
    assert ("reused_complete_candidate", 7) in events
    assert h.verified_prefix() == 8 and before.items() <= heads(tmp_path).items()


def test_native_drift(tmp_path):
    if not shutil.which("cc"):
        pytest.skip("C compiler unavailable")
    a = p.admit(
        x.ROOT, "native", fixture=inputs, cache=tmp_path / "private", qualification=True
    )

    def change(event, i):
        if event == "validated":
            a.kernel.implementation = dict(a.kernel.implementation, binary="0" * 64)

    with pytest.raises(ValueError, match="Changed active native implementation"):
        x.run(tmp_path, a, change)
    assert not heads(tmp_path)


def test_cli_without_external_adapters(tmp_path):
    root = tmp_path.resolve() / "checkout"
    for name in p.inventory(x.ROOT, False):
        path = root / name
        path.parent.mkdir(parents=True, exist_ok=True)
        shutil.copyfile(x.ROOT / name, path)

    def git(*args):
        subprocess.run(["git", "-C", str(root), *args], check=True)

    git("init", "-q")
    git("add", "src", "configs")
    git(
        "-c",
        "user.name=fixture",
        "-c",
        "user.email=test@example.invalid",
        "-c",
        "commit.gpgsign=false",
        "commit",
        "-qm",
        "fixture",
    )
    program = """
import sys
from ssta_model.headless import main
main()
for name in sys.modules:
    if name.split('.')[0] in ('tests','experiments','fastapi','matplotlib') or name in (
      'ssta_model.fixed_layer_baseline','ssta_model.long_historical_reference',
      'ssta_model.historical_transport','ssta_model.expanded_annual_forcing',
      'ssta_model.data.preview_cache','ssta_model.argo_observations',
      'ssta_model.targeted_convergence'):
        raise RuntimeError(name)
"""
    args = ["portable", "--backend", "numpy", "--output", str(tmp_path.resolve())]
    for _ in range(2):
        subprocess.run(
            [sys.executable, "-B", "-c", program, *args],
            cwd=tmp_path,
            env=dict(os.environ, PYTHONPATH=str(root / "src")),
            check=True,
        )
    assert len(heads(tmp_path)) == 8
    for level in ("-O", "-OO"):
        result = subprocess.run(
            [sys.executable, level, "-m", "ssta_model.headless", *args],
            cwd=tmp_path,
            env=dict(os.environ, PYTHONPATH=str(root / "src")),
            capture_output=True,
        )
        assert result.returncode and b"requires unoptimized Python" in result.stderr
