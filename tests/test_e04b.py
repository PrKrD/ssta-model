"""Execution-scoped trust, not a persistent verification cache."""

import hashlib
import sys
from types import SimpleNamespace

import pytest

from ssta_model import headless as x
from ssta_model import prospective as p
from ssta_model import representative
from ssta_model.data import scientific
from ssta_model.qualification import inputs


@pytest.fixture
def admission():
    return p.admit(x.ROOT, "numpy", fixture=inputs, qualification=True)


def test_no_loop_reauthentication(tmp_path, admission, monkeypatch):
    # Mark only the uninterrupted loop. Full entry and final checks must run.
    loaded = set(sys.modules)
    assert "ssta_model.core.solver_diagnostics" in loaded
    inside = False
    calls = []

    def boundary(owner, name):
        original = getattr(owner, name)

        def counted(*args, **kwargs):
            assert not inside, name
            calls.append(name)
            return original(*args, **kwargs)

        monkeypatch.setattr(owner, name, counted)

    for name in ("inventory", "input_record", "schedule", "encode"):
        boundary(p, name)
    boundary(x, "encode")
    boundary(x, "schedule")
    boundary(x.CompactHistory, "check_manifest")
    boundary(x.MonthlyRunner, "effective_case")

    def mark(event, i):
        nonlocal inside
        if event == "before" and i == 0:
            inside = True
        if event.startswith("computed") and i == 7:
            inside = False

    h = x.run(tmp_path, admission, mark)
    assert not [k for k in set(sys.modules) - loaded if k.startswith("ssta_model.")]
    assert h.count == 8 and calls.count("check_manifest") == 4
    assert calls.count("inventory") >= 2 and not inside


def test_manifest_cannot_redirect(tmp_path, admission):
    path = tmp_path / "output/inputs.json"

    def change(event, i):
        if event == "before" and i == 0:
            path.write_text("{}")

    with pytest.raises(ValueError, match="manifest"):
        x.run(tmp_path, admission, change)
    assert len(list((tmp_path / "output/committed").rglob("*.json"))) == 8
    with pytest.raises(ValueError, match="manifest"):
        x.run(tmp_path, admission)


def test_static_views_and_workspaces(admission):
    runners, _ = x.runners(admission)
    r = runners["L0", "north"]
    f = r.forcing_provider
    # A fresh view with the same values; protect both it and its ndarray owner.
    backing = f.pcs.copy()
    f.pcs = backing.view()
    guard = p.runtime_guard(admission, runners)
    guard()
    for a in (
        backing,
        f.pcs,
        f.ekman,
        r.data["H"],
        r.months,
        r.grid.flux,
        r.grid.slope_neighbours[0],
        r.item["exchange"]["lambda"],
        r.s.geometry.matrix.data,
        r.s.native_mass,
    ):
        with pytest.raises(ValueError):
            a.flat[0] = 0
    assert r.s.systems == {}
    f.pcs = f.pcs.copy()
    with pytest.raises(ValueError):
        guard()


@pytest.mark.parametrize(
    "field",
    [
        "days",
        "control",
        "h",
        "forcing_provider",
        "grid",
        "member",
        "gamma",
        "kernel",
        "months",
        "donor",
    ],
)
def test_runtime_substitution(admission, field):
    runners, _ = x.runners(admission)
    guard = p.runtime_guard(admission, runners)
    r = runners["L0", "north"]
    if field == "member":
        r.context["member"] = "other"
    elif field == "gamma":
        r.s.gamma = 16
    elif field == "kernel":
        r.grid.kernel = object()
    elif field == "donor":
        r.prescribed_source_provider.active = r.data["active"].copy()
    else:
        setattr(
            r,
            field,
            dict(
                days=0.25,
                control=True,
                h="south",
                forcing_provider=runners["L0", "south"].forcing_provider,
                grid=r.item["grid"],
                months=r.months[::-1],
            )[field],
        )
    with pytest.raises(ValueError):
        guard()


def test_preexisting_alias_fails_full_check(admission):
    item, _ = admission.prepared["north"]
    alias = item["data"]["H"].view()
    runners, _ = x.runners(admission)
    guard = p.runtime_guard(admission, runners)
    alias[2, 5] += 1
    guard()  # Other pre-existing views are not made immutable by NumPy.
    with pytest.raises(ValueError):
        admission.verify()


def test_lazy_refinement_reauthenticates(tmp_path, monkeypatch):
    monkeypatch.delenv("SSTA_DATA_ROOT", raising=False)
    name = scientific.native_name("north")
    path = tmp_path / name
    path.parent.mkdir(parents=True)
    path.write_bytes(b"ok")
    monkeypatch.setattr(
        scientific,
        "products",
        lambda h: {name: hashlib.sha256(b"ok").hexdigest(), "unused": "not read"},
    )
    assert scientific.verified_products(tmp_path, "north", native_only=True) == {
        name: path
    }
    path.write_bytes(b"no")
    with pytest.raises(ValueError, match="Unverified"):
        representative.masks_for(SimpleNamespace(root=tmp_path, h="north"))
