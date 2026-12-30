"""Small admitted grids exercise the public route, not a second solver."""

from functools import partial

import numpy as np
import pytest
from scipy.sparse import eye

from ssta_model import headless, prospective, qualification, representative
from ssta_model.core import accelerated as fast
from ssta_model.execution import Annual


@pytest.fixture
def portable(monkeypatch, tmp_path):
    monkeypatch.setattr(
        prospective, "admit", partial(prospective.admit, fixture=qualification.inputs)
    )
    monkeypatch.setattr(
        representative, "real_runners", lambda a, annual: headless.runners(a)
    )

    def make(name, **kwargs):
        return Annual(tmp_path / name, qualification=True, **kwargs)

    return make


@pytest.mark.parametrize("supported", [False, True])
def test_selection(monkeypatch, supported):
    base, stream = object(), object()
    monkeypatch.setattr(fast, "apple_simd", lambda: supported)
    monkeypatch.setattr(fast, "Stream", lambda *args: stream)
    assert fast.select("auto", base, None) == (
        ("D", stream) if supported else ("C", base)
    )
    for name in ("R", "C"):
        assert fast.select(name, base, None) == (name, base)
    if not supported:
        with pytest.raises(RuntimeError, match="NEON"):
            fast.select("D", base, None)
    with pytest.raises(ValueError):
        fast.select("SX1", base, None)


def test_build_failure_not_numerical_retry(monkeypatch):
    monkeypatch.setattr(fast, "apple_simd", lambda: True)

    def unavailable(*args):
        raise OSError

    monkeypatch.setattr(fast, "Stream", unavailable)
    assert fast.select("auto", 1, None) == ("C", 1)
    with pytest.raises(RuntimeError):
        fast.select("D", 1, None)

    def invalid(*args):
        raise RuntimeError("FP mode")

    monkeypatch.setattr(fast, "Stream", invalid)
    with pytest.raises(RuntimeError, match="FP mode"):
        fast.select("auto", 1, None)


def test_factor_identity():
    lu = fast.Direct()
    matrix = eye(4, format="csr")
    lu.prepare(matrix, None)
    with pytest.raises(ValueError):
        lu.prepare(matrix, None)
    for m, b in [(matrix.copy(), np.ones(4)), (matrix, np.ones(4, dtype="f4"))]:
        with pytest.raises(ValueError):
            lu.solve(m, b)


def test_pair_and_restart(portable):
    a = portable("science", backend="C")
    assert a.backend == "C" and a.service == "scientific"
    obs = {}

    def sample(p, h, j, x):
        obs[p, h, j] = x.copy()
        x.fill(99)

    first = a.month(observe=sample)
    assert a.factors == 4 and len(obs) == 4 * 58
    checkpoint = a.checkpoint("feb.npz")
    factors = [s.factor for s in a._solvers.values()]
    sim = portable("interactive", service="interactive")
    for j in range(1, 59):
        assert sim.advance() == 58 - j
        for h in ("north", "south"):
            np.testing.assert_array_equal(sim.snapshot("B0", h), obs["B0", h, j])
            sim.snapshot("B0", h).fill(99)
    for key in first:
        np.testing.assert_array_equal(
            sim.snapshot(*key.split("/")), a.snapshot(*key.split("/"))
        )
    second = a.month()
    assert factors == [s.factor for s in a._solvers.values()]
    resumed = portable("resume", backend="C", restart=checkpoint)
    replay = resumed.month()
    for key in second:
        assert second[key]["budget"] == replay[key]["budget"]
        np.testing.assert_array_equal(
            a.snapshot(*key.split("/")), resumed.snapshot(*key.split("/"))
        )
    a.check()
    checkpoint[0].write_bytes(b"damaged")
    with pytest.raises(ValueError, match="digest"):
        portable("damaged", restart=checkpoint)


def test_fixed_backend(portable):
    with pytest.raises(ValueError, match="verification"):
        portable("bad", backend="R")
    a = portable("old", backend="R", service="verification")
    assert a.factors == 0 and a._policy["cfl"] == 0.25
    assert all(r.s.rtol == 1e-14 and r.days == 0.5 for r in a._runners.values())
    with pytest.raises(AttributeError):
        a.backend = "D"
    a._runners["B0/north"].grid.kernel = None
    with pytest.raises(ValueError, match="Changed admitted"):
        a.month()


def test_no_native_and_no_solver_fallback(tmp_path):
    with pytest.raises(RuntimeError, match="native"):
        fast.select("auto", None, tmp_path)
    with pytest.raises(ValueError, match="auto"):
        Annual(tmp_path / "invalid", backend="SX1")
    with pytest.raises(RuntimeError):
        fast.Direct().breaches.append(("physical", 1, 0))


def test_changed_identity_or_operator_stops(portable):
    a = portable("changed")
    (a.directory / "identity.json").write_text("{}")
    with pytest.raises(ValueError, match="identity"):
        a.check()
    a._runners["control/north"].s.gamma += 1
    with pytest.raises(ValueError, match="settings"):
        a.month()


def test_unsupported_library(monkeypatch, tmp_path):
    monkeypatch.setattr(fast.scipy, "__version__", "1.13.0")
    with pytest.raises(RuntimeError, match="SciPy"):
        fast.select("C", object(), tmp_path)


def test_swapped_lu_rejected():
    lu = fast.Direct()
    matrix = eye(4, format="csr")
    lu.prepare(matrix, None)
    lu.factor = object()
    with pytest.raises(ValueError, match="Incompatible"):
        lu.solve(matrix, np.ones(4))


def test_detailed_direct_records(tmp_path):
    from ssta_model.services import configure
    from tests.portable_history import read, runners

    r = runners(tmp_path / "build")["L0", "north"]
    configure(r, "verification")
    r.grid.advance = partial(fast.advance50, r.grid)
    lu = fast.Direct()
    initial = np.where(r.data["active"], 0.0, np.nan)
    dest = tmp_path / "detail"
    r.month(1, initial, initial, initial, dest, evaluation=lu)
    records = read(dest / "solves.json")
    assert len(records) == lu.count == 58
    assert sum(not row["matrix_reused"] for row in records) == 1
    for i, row in enumerate(records):
        lu.check(row, i)
        assert row["cg_status"] is None
