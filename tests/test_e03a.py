"""Bounded E03a identity and negative controls; no real ocean trajectories."""

import hashlib
import os
import shutil
import subprocess
import sys
from dataclasses import replace

import numpy as np
import pytest

from experiments.e03a import ROOT, run, runners
from experiments.e03a_compare import bits
from ssta_model import prospective as p
from ssta_model.data import scientific
from tests.scientific_inputs import inputs


@pytest.fixture
def admission():
    return p.admit(ROOT, "numpy", fixture=inputs, qualification=True)


def test_schedule_and_scope():
    plan = p.resolve(ROOT, "numpy")
    assert len(plan.order) == 240
    assert plan.order[:4] == (
        "control/north/2008-02",
        "B0/north/2008-02",
        "control/south/2008-02",
        "B0/south/2008-02",
    )
    assert plan.record()["bounds"] == ["2008-02-01T00:00:00", "2013-02-01T00:00:00"]
    for phase in ("B1", "L0", "D1"):
        with pytest.raises(ValueError):
            plan.case(phase, "north")
    with pytest.raises(ValueError):
        p.resolve(ROOT, "numpy", days=0.25)
    with pytest.raises(ValueError):
        p.resolve(ROOT, "fallback")
    with pytest.raises(ValueError):
        bits(np.array([0.0]), np.array([-0.0]))


@pytest.mark.parametrize(
    "key,bad",
    [
        ("gamma", 16.0),
        ("kappa", 999.0),
        ("days", 0.25),
        ("operator", "core-only-v1"),
        ("backend", "native"),
        ("phase", "synthetic-control"),
        ("circulation", "synthetic/other"),
        ("cg_rtol", 1e-8),
    ],
)
def test_request_drift(admission, key, bad):
    r = runners(admission)[0]["L0", "north"]
    r.case = replace(r.case, **{key: bad})
    with pytest.raises(ValueError):
        admission.check_runner(r, "B0", "north")


@pytest.mark.parametrize(
    "what",
    [
        "H",
        "core",
        "coordinate",
        "geometry",
        "mask",
        "sign",
        "month",
        "pair",
        "exchange",
        "graph",
    ],
)
def test_inputs(what):
    item, f = inputs("north", None)
    d = item["data"]
    if what == "H":
        d["H"][2, 3] += 1
    elif what == "core":
        d["core"][2, 3] = False
    elif what == "coordinate":
        d["latitude"] = d["latitude"][::-1]
    elif what == "geometry":
        item["geometry"].mass[0] += 1
    elif what == "mask":
        d["active"][2, 3] = False
    elif what == "sign":
        f.ekman[0] *= -1
    elif what == "month":
        f.identity["months"][1] = "2008-03"
    elif what == "pair":
        f.turbulent = inputs("south", None)[1].turbulent
    elif what == "exchange":
        item["exchange"]["lambda"][2, 3] += 1
    else:
        item["grid"].flux[0] += 1
    with pytest.raises(ValueError):
        p.input_record(item, f, "north", True)


def test_effective_and_order(admission):
    rs, _ = runners(admission)
    r = rs["L0", "north"]
    r.s.gamma = 16.0
    with pytest.raises(ValueError):
        admission.check_runner(r, "B0", "north")
    with pytest.raises(ValueError):
        admission.check_runner(rs["L_control", "north"], "B0", "north")
    plan = admission.plan
    for changed in (
        replace(plan, order=plan.order[::-1]),
        replace(plan, order=plan.order[:-1]),
        replace(plan, member="two"),
    ):
        with pytest.raises(ValueError):
            replace(admission, plan=changed).verify()


def test_products(tmp_path, monkeypatch):
    root = tmp_path.resolve() / "checkout"
    root.mkdir()
    alt = tmp_path.resolve() / "other"
    alt.mkdir()
    monkeypatch.setattr(
        scientific,
        "products",
        lambda h: {"data/input.nc": hashlib.sha256(b"ok").hexdigest()},
    )
    monkeypatch.setenv("SSTA_DATA_ROOT", str(alt))

    def checked():
        return scientific.verified_products(root, "north")

    with pytest.raises(FileNotFoundError):
        checked()
    f = alt / "input.nc"
    f.write_bytes(b"ok")
    assert checked() == {"data/input.nc": f}
    f.write_bytes(b"no")
    with pytest.raises(ValueError):
        checked()
    f.write_bytes(b"ok")
    (root / "data").mkdir()
    (root / "data/input.nc").write_bytes(b"ok")
    with pytest.raises(ValueError, match="Ambiguous"):
        checked()
    monkeypatch.setenv("SSTA_DATA_ROOT", str(alt / "globetest"))
    with pytest.raises(ValueError, match="Retired"):
        checked()


def test_native_pin(tmp_path):
    if not shutil.which("cc"):
        pytest.skip("C compiler unavailable")
    cache = tmp_path.resolve() / "new"
    a = p.admit(ROOT, "native", fixture=inputs, cache=cache, qualification=True)
    impl = a.verify()["native"]["implementation"]
    with pytest.raises(ValueError, match="Unpinned"):
        p.native(cache, None)
    # Never mutate a mapped library. Substitute same-sized bytes AND matching sidecar.
    copy = tmp_path.resolve() / "copy"
    shutil.copytree(cache, copy)
    path = next(copy.rglob("*.dylib"))
    path.write_bytes(bytes(path.stat().st_size))
    path.with_suffix(".sha256").write_text(scientific.digest(path))
    with pytest.raises(ValueError, match="Substituted"):
        p.native(copy, impl)
    a.kernel.implementation = dict(impl, binary="0" * 64)
    with pytest.raises(ValueError):
        a.verify()


def test_reentry(tmp_path, admission):
    class Cut(Exception):
        pass

    def cut(event, i):
        if i == 3 and event.startswith("computed"):
            raise Cut

    with pytest.raises(Cut):
        run(tmp_path, admission, cut)
    wrong = p.admit(ROOT, "numpy", fixture=inputs, qualification=True, member="wrong")
    with pytest.raises(AssertionError, match="Stale"):
        run(tmp_path, wrong)
    history = run(tmp_path, admission)
    assert history.verified_prefix() == 8
    first = history.marker(history.order[0])
    first.write_bytes(first.read_bytes() + b" ")
    with pytest.raises(ValueError):
        run(tmp_path, admission)


def test_isolated_checkout(tmp_path):
    # No archived data, web assets, reports or sibling. Bind Git objects separately.
    root = tmp_path.resolve() / "checkout"
    for name in p.inventory(ROOT, True):
        target = root / name
        target.parent.mkdir(parents=True, exist_ok=True)
        shutil.copyfile(ROOT / name, target)
    git_dir = subprocess.check_output(
        ["git", "-C", str(ROOT), "rev-parse", "--absolute-git-dir"], text=True
    ).strip()
    program = """
import sys
from pathlib import Path
from ssta_model.prospective import admit
from tests.scientific_inputs import inputs
root=Path(sys.argv[1])
a=admit(root,"numpy",fixture=inputs,qualification=True)
assert not any(k in sys.modules for k in ("fastapi","matplotlib","ssta_model.historical_transport","ssta_model.expanded_annual_forcing","ssta_model.fixed_layer_baseline"))
path=root/"src/ssta_model/b_case.py"
old=path.read_bytes()
extra=path.with_name("added.py")
for mutation in ("same","added","missing","config"):
    target=extra if mutation=="added" else root/"configs/v04b_prescribed_subsurface.toml" if mutation=="config" else path
    before=target.read_bytes() if target.exists() else None
    if mutation=="missing":target.unlink()
    elif mutation=="added":target.write_bytes(b"")
    else:target.write_bytes(b"!"+before[1:])
    try:a.verify()
    except (ValueError,FileNotFoundError):pass
    else:raise RuntimeError(mutation)
    if before is None:target.unlink()
    else:target.write_bytes(before)
a.verify()
"""
    subprocess.run(
        [sys.executable, "-B", "-c", program, str(root)],
        cwd=tmp_path,
        check=True,
        env={
            **os.environ,
            "GIT_DIR": git_dir,
            "GIT_WORK_TREE": str(root),
            "PYTHONPATH": os.pathsep.join(map(str, (root, root / "src"))),
        },
    )
