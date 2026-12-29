"""Direct SSP-RK2 replay, observer fault injection and timing boundaries."""

import json
import shutil

import numpy as np
import pytest

from ssta_model import headless, prospective
from ssta_model.core.advection_acceleration import load_kernel
from ssta_model.monthly import CellProbe
from ssta_model.monthly_diagnostics import roughness
from ssta_model.physics.masked_advection import MaskedMUSCL
from ssta_model.qualification import inputs


@pytest.fixture(scope="module", params=["numpy", "native"])
def kernel(request, tmp_path_factory):
    if request.param == "numpy":
        return None
    if not shutil.which("cc"):
        pytest.skip("Optional C compiler unavailable")
    return load_kernel(tmp_path_factory.mktemp("probe"))[0]


def channel(cls, kernel=None):
    volume = 1 + np.arange(24.0).reshape(3, 8) / 30
    core = np.ones_like(volume, bool)
    core[:, 3] = False  # open, with a wet pair across the cyclic seam
    east = np.ones_like(volume)
    east[1] *= -1
    east[2, 5] = 1e-14
    return cls.idealized(volume, core, east, np.zeros_like(volume), kernel=kernel)


def bits(actual, expected):
    np.testing.assert_array_equal(actual.view("u8"), expected.view("u8"))


@pytest.mark.parametrize("value", [0.0, -0.5, None])
def test_direct_replay(kernel, value, monkeypatch):
    probe = channel(CellProbe, kernel)
    direct = channel(MaskedMUSCL)
    state = np.sin(np.arange(24.0)).reshape(probe.shape)
    if value is not None:
        state.fill(value)
    calls = []
    observed = []
    reconstruct = probe.reconstructed_faces
    observe = probe._observe_faces

    def counted(*args):
        calls.append(1)
        return reconstruct(*args)

    def capture(t, q, info):
        observed.append((t.copy(), q.copy()))
        observe(t, q, info)

    def boundary(seconds):
        return (
            np.full(probe.outward.shape, 0.125 + seconds if value is None else value),
        )

    monkeypatch.setattr(probe, "reconstructed_faces", counted)
    monkeypatch.setattr(probe, "_observe_faces", capture)
    new, info = probe.step(state, 0.85, boundary)
    expected, ledger = direct.step(state, 0.85, boundary)
    bits(new, expected)
    assert info == ledger and info["substeps"] > 1
    assert len(observed) == 2 * info["substeps"]
    assert len(calls) == (len(observed) if kernel is None else 0)

    # Recreate BOTH Euler inputs independently of the observer, including
    # interpolated end-of-substep inflow. Accumulate in packed incidence order.
    dt = info["dt_seconds"]
    old = state.flat[direct.active]
    sums = {k: np.zeros_like(old) for k in probe.cell_quadrature}
    predicted = old
    for i, (t, q) in enumerate(observed):
        b = boundary(((i + 1) // 2) * dt)
        stage = old if i % 2 == 0 else predicted
        bits(t, stage)
        faces = direct.reconstructed_faces(stage, b)
        bits(q, faces)
        if value is None and i:
            assert not np.array_equal(q, observed[i - 1][1])
        rate, _ = direct.rhs_numpy(stage, b)
        predicted = stage + dt * rate
        if i % 2:
            old = 0.5 * old + 0.5 * predicted
        flux = np.zeros_like(t)
        for side, sign in ((direct.left, -1), (direct.right, 1)):
            keep = side >= 0
            flux += np.bincount(
                side[keep], sign * direct.flux[keep] * faces[keep], minlength=len(t)
            )
        sums["flux"] += flux
        sums["divergence"] += direct.divergence * t
        for key, sign in (("up_A", 1), ("down_A", -1)):
            sums[key] += np.maximum(sign * direct.divergence, 0) * t
        for key, sign in (("export", 1), ("import", -1)):
            sums[key] += np.bincount(
                direct.open_cell,
                np.maximum(sign * direct.outward, 0) * faces[direct.open],
                minlength=len(t),
            )
    for k, v in sums.items():
        bits(probe.cell_quadrature[k], 0.5 * dt * v)
    if kernel is not None and value is None:
        # A borrowed reference would now silently expose the final stage.
        assert not np.array_equal(probe._q, observed[0][1])
        bits(probe._q, observed[-1][1])


@pytest.mark.parametrize("fault", ["stale", "sign", "omit", "duplicate", "boundary"])
def test_cell_check_is_not_the_shared_trace(kernel, fault, monkeypatch):
    g = channel(CellProbe, kernel)
    observe = g._observe_faces
    history = []

    def damaged(t, q, info):
        history.append(q.copy())
        bad = q.copy()
        if fault == "stale":
            bad = history[0]
        if fault == "sign":
            bad *= -1
        if fault == "boundary":
            bad[g.open] += 0.1
        observe(t, bad, info)
        if fault in ("omit", "duplicate"):
            g.cell_sums["flux"] *= 0 if fault == "omit" else 2

    monkeypatch.setattr(g, "_observe_faces", damaged)
    state = np.cos(np.arange(24.0)).reshape(g.shape)
    with pytest.raises(RuntimeError, match="Cellwise"):
        g.step(state, 0.85, lambda t: (np.full(g.outward.shape, t),))


def test_fixed_support_and_exclusive_times(tmp_path):
    a = prospective.admit(headless.ROOT, "numpy", fixture=inputs, qualification=True)
    runners, _ = headless.runners(a)
    for h in ("north", "south"):
        runner = runners["L0", h]
        item = runner.item
        d = item["data"]
        state = np.where(
            d["active"], np.random.default_rng(42).normal(size=d["area"].shape), np.nan
        )
        support = runner.monitor.contrast_support
        expected = roughness(state, item)
        assert roughness(state, item, support=support) == expected
        mask, weights = support
        assert roughness(state, item, support=(mask, weights[::-1])) != expected
        assert (
            roughness(state, item, support=(d["active"], d["area"][d["active"]]))
            != expected
        )
    headless.run(tmp_path, a)
    paths = list(tmp_path.rglob("performance.json"))
    assert len(paths) == 8
    for path in paths:
        p = json.loads(path.read_text())
        parts = p["exclusive_integration_seconds"]
        assert min(parts.values()) >= 0
        assert sum(parts.values()) == pytest.approx(
            p["integration_seconds"], abs=1e-12, rel=0
        )
        assert (parts["advection_probe"] > 0) == bool(p["advection_substeps"])
        assert parts["solver_record"] == p["solver_diagnostic_seconds"]
