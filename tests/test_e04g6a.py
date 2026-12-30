"""Execution service checks on disposable paired grids, no retained data needed."""

import importlib

import numpy as np
import pytest

from ssta_model import services as svc
from ssta_model.core import diffusion
from tests.portable_history import ROOT, read, runners


@pytest.fixture
def prepare(monkeypatch):
    monkeypatch.syspath_prepend(str(ROOT / "experiments"))
    Solver = importlib.import_module("e04g4d").Solver

    def make(service, phase="L_control", h="north"):
        r = runners()[phase, h]
        svc.configure(r, service)
        ev = Solver(r, "direct")
        ev.experimental_cfl = 0.25
        return r, ev, np.where(r.data["active"], 0.0, np.nan)

    return make


@pytest.mark.parametrize("h", ["north", "south"])
def test_same_steps_and_donors(prepare, h, tmp_path):
    donors = {}
    for phase in ("L_control", "L0"):
        paths = {}
        for service in svc.Service:
            r, ev, zero = prepare(service, phase, h)
            pair = donors.get(service, (None, None))
            if service is svc.Service.VERIFICATION:
                dest = tmp_path / phase
                end = r.month(
                    1, zero, *pair, dest, evaluation=ev, completed_states=True
                )
                budget = read(dest / "budget.json")
                assert len(read(dest / "solves.json")) == 58
            elif service is svc.Service.SCIENTIFIC:
                samples = []
                end, row = svc.scientific_month(
                    r, ev, 1, zero, *pair, observe=lambda i, x: samples.append(x)
                )
                assert row["budget"] == budget
                assert len(samples) == row["solves"] == 58
                np.testing.assert_array_equal(end, samples[-1])
                samples[-1].fill(999.0)
            else:
                sim = svc.Interactive(r, ev, zero)
                sim.begin(1, *pair)
                for x in samples[:-1]:
                    sim.advance()
                    np.testing.assert_array_equal(sim.snapshot(), x)
                sim.advance()
                end = sim.snapshot()
                assert sim.steps == budget["advection_substeps"]
                with pytest.raises(ValueError):
                    sim.advance()
            paths[service] = end
            donors[service] = (zero, end)
            np.testing.assert_array_equal(end, paths[svc.Service.VERIFICATION])


def test_explicit_and_fixed():
    r = runners()["L0", "south"]
    with pytest.raises(ValueError):
        svc.configure(r, "quick")
    svc.configure(r, "verification")
    with pytest.raises(ValueError):
        svc.configure(r, "interactive")


def test_no_debug_work(prepare, monkeypatch):
    def forbidden(*args, **kwargs):
        pytest.fail("disabled diagnostics ran")

    monkeypatch.setattr(diffusion, "solver_record", forbidden)
    for service in ("scientific", "interactive"):
        r, ev, z = prepare(service, "L0")
        monkeypatch.setattr(r.monitor, "sample", forbidden)
        if service == "scientific":
            svc.scientific_month(r, ev, 1, z, z, z)
        else:
            monkeypatch.setattr(svc, "advance_month", forbidden)
            sim = svc.Interactive(r, ev, z)
            sim.begin(1, z, z)
            sim.advance()
        assert not hasattr(r.grid, "_ledger")


@pytest.mark.parametrize("service", ["interactive", "scientific"])
def test_finite_bad_solve_between_observations(prepare, monkeypatch, service):
    r, ev, z = prepare(service)
    original = ev.solve
    calls = 0

    def corrupt(*args, **kwargs):
        nonlocal calls
        calls += 1
        x, code = original(*args, **kwargs)
        if calls == 3:
            x[0] += r.s.geometry.area[0] * 0.01
        return x, code

    monkeypatch.setattr(ev, "solve", corrupt)
    with pytest.raises(RuntimeError):
        if service == "scientific":
            svc.scientific_month(r, ev, 1, z)
        else:
            sim = svc.Interactive(r, ev, z)
            sim.begin(1)
            for _ in range(4):
                sim.advance()
    assert calls == 3


def test_snapshot_ownership_and_clock(prepare):
    r, ev, z = prepare("interactive")
    sim = svc.Interactive(r, ev, z)
    z.fill(42.0)
    sim.snapshot().fill(42.0)
    with pytest.raises(ValueError):
        sim.begin(2)
    sim.begin(1)
    sim.advance()
    with pytest.raises(ValueError):
        sim.begin(2)
    assert np.nanmax(abs(sim.snapshot())) < 10


@pytest.mark.parametrize("bad", ["donor", "state", "cfl", "gamma", "source"])
def test_invalid_inputs(prepare, bad):
    r, ev, z = prepare("interactive", "L0")
    donor = z.copy()
    if bad == "donor":
        donor.fill(np.nan)
    if bad == "state":
        z.fill(np.inf)
    if bad == "gamma":
        r.s.gamma = 0
    if bad == "cfl":
        ev.experimental_cfl = 0.51
    if bad == "source":
        r.prescribed_source_provider = lambda i: {"bad": np.ones_like(z)}
    with pytest.raises(ValueError):
        svc.Interactive(r, ev, z).begin(1, donor, donor)


def test_wrong_boundary_integral(prepare):
    r, ev, z = prepare("scientific", "L0")
    flow = svc.MonthlyInflow(r.grid, z, z)
    with pytest.raises(RuntimeError):
        svc.check_import(flow, 43200.0, r.s.rho_cp, 1.0)
