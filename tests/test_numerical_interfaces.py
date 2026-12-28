"""E02a-3: compact interface probes, not a historical integration."""

import shutil

import numpy as np
import pytest

from ssta_model.core.advection_acceleration import load_kernel
from ssta_model.core.diffusion import DiffusionStepper
from ssta_model.core.higher_order_coupling import advance_month
from ssta_model.core.preview import MonthlyInflow
from ssta_model.core.preview import advance_month as preview
from ssta_model.physics.advection import TransportGrid
from ssta_model.physics.horizontal_diffusion import build_diffusion
from ssta_model.physics.masked_advection import MaskedMUSCL
from ssta_model.physics.paired_exchange import paired_exchange


@pytest.fixture(scope="module", params=["numpy", "compiled"])
def backend(request, tmp_path_factory):
    if request.param == "numpy":
        return None
    if not shutil.which("cc"):
        pytest.skip("Optional C compiler unavailable")
    return load_kernel(tmp_path_factory.mktemp("numerical-kernel"))[0]


@pytest.fixture(params=["legacy", "idealized"])
def build(request, backend):
    def make(volume, core, east, south):
        return getattr(MaskedMUSCL, request.param)(
            volume, core, east, south, kernel=backend
        )

    return make


def ring(build, opened=False):
    vol = 1 + np.arange(12.0).reshape(2, 6) / 10
    core = np.ones(vol.shape, bool)
    if opened:
        core[:, 0] = False
    east = np.ones_like(vol)
    return build(vol, core, east, np.zeros_like(vol))


@pytest.mark.parametrize("layout", ["C", "F", "strided", "readonly"])
@pytest.mark.parametrize("opened", [True, False])
def test_actual_scatter_and_ledger(build, layout, opened):
    g = ring(build, opened)
    t = np.zeros(g.shape)
    t[0, 2] = 1.0
    t[1, -1] = -0.5
    if opened:
        t[:, 0] = [np.nan, 0.3]
    if layout == "strided":
        t = t.repeat(2, 1)[:, ::2]
    if layout == "F":
        t = np.asfortranarray(t)
    if layout == "readonly":
        t.flags.writeable = False

    def boundary(s):
        return (np.where(g.outward < 0, 0.25 + s, 200.0),)

    old = t.copy()
    packed = t.flat[g.active]
    expected, ledger = g.advance(packed, 0.35, boundary, "muscl", cfl=0.25)
    result, b = g.step(t, 0.35, boundary)
    assert b == ledger and b["substeps"] > 1
    assert not np.shares_memory(result, t)
    np.testing.assert_array_equal(t, old)
    np.testing.assert_array_equal(result.flat[g.active] - packed, expected - packed)
    if opened:
        np.testing.assert_array_equal(result[:, 0], old[:, 0])
    inc = g.volume * (result.flat[g.active] - packed)
    change = inc.sum()
    external = b["external_outward_K_m3"]
    correction = b["divergence_correction_K_m3"]
    assert change == b["content_change_K_m3"]
    assert change + external - correction == b["budget_residual_K_m3"]
    assert (
        abs(change + external - correction)
        / max(1, abs(inc).sum(), abs(external), abs(correction))
        == b["relative_budget_residual"]
        <= 1e-10
    )
    other, c = g.step(t, 0.35, lambda s: (np.where(g.outward < 0, 0.25 + s, -100.0),))
    np.testing.assert_array_equal(other, result)
    assert c == b


def test_invalid_before_rhs(build, monkeypatch):
    g = ring(build)
    t = np.zeros(g.shape)
    monkeypatch.setattr(g, "rhs", lambda *a: pytest.fail("entered RHS"))
    for v in [
        t.T,
        t.reshape(1, -1),
        t.ravel(),
        t + np.nan,
        t + np.inf,
        *[t.astype(d) for d in (int, bool, complex, "f4")],
    ]:
        with pytest.raises(ValueError):
            g.step(v, 0.1, lambda s: (np.empty(0),))


@pytest.mark.parametrize("sign", [-1, 1])
@pytest.mark.parametrize("stage", [1, 2])
def test_no_outflow_or_future_inflow_excuse(build, sign, stage, monkeypatch):
    g = ring(build, True)
    t = np.zeros(g.shape)
    count = 0

    def broken(x, b, order):
        nonlocal count
        count += 1
        rate = np.zeros_like(x)
        if count == stage:
            rate[:2] = sign * np.array([1.0, -1.0]) / g.volume[:2]
        return rate, dict(external_outward_K_m3_s=0.0, divergence_correction_K_m3_s=0.0)

    monkeypatch.setattr(g, "rhs", broken)

    # Opposite bound is legitimate; only the indicated side is violated.
    def face(s):
        return (
            np.where(
                g.outward < 0,
                sign * 10.0 if s and stage == 1 else -sign * 10.0,
                sign * 50.0,
            ),
        )

    with pytest.raises(RuntimeError, match="envelope"):
        g.step(t, 0.05, face)
    assert count == stage


@pytest.mark.parametrize("method", ["implicit", "explicit", "muscl"])
@pytest.mark.parametrize("direction", [1.0, -1.0])
def test_rectangular_envelopes(method, direction, monkeypatch):
    x = np.zeros((2, 4))
    e = np.zeros((2, 5))
    e[:, 0] = direction
    g = TransportGrid(x + 1, e, np.zeros((3, 4)))

    def faces(t):
        return (
            np.full(2, 5.0),
            np.full(2, 100.0),
            np.full(4, -100.0),
            np.full(4, 100.0),
        )

    y, b = g.advance(x, 0.1, faces, method, cfl=0.25)
    assert (y.max() > 0) == (direction > 0)
    assert b["relative_budget_residual"] < 1e-10

    def fault(*args):
        return x + 100, {}

    monkeypatch.setattr(g, "implicit" if method == "implicit" else "rhs", fault)
    with pytest.raises(RuntimeError, match="envelope"):
        g.advance(x, 1.0, faces, method, cfl=0.25)


def test_monthly_inflow_and_invalid_unused_control(build):
    g = ring(build, True)
    x = np.zeros(g.shape)
    inflow = MonthlyInflow(g, x, x + 10)
    y, _ = inflow.substep(
        x, None, None, None, 0.05, offset=0.25, month_duration=1, final=False
    )
    assert 0 < y.max() < 3
    with pytest.raises(ValueError):
        g.step(x, 0.1, lambda t: (np.where(g.outward > 0, np.nan, 1.0),))


def pair(build, polar=False):
    area = np.full((3, 4), 1.0e6)
    h = np.full_like(area, 100.0)
    h[0, 3] = 70.0
    active = np.ones(area.shape, bool)
    core = active.copy()
    core[2] = False
    east = np.zeros_like(h)
    east[0, 1] = 100.0
    south = np.zeros_like(h)
    lat = np.array([90.0, 60.0, 30.0]) if polar else np.array([32.0, 31.0, 30.0])
    lon = np.arange(4) * 90.0
    g = build(area * h, core, east, south)
    e = paired_exchange(g, area, h)
    geom = build_diffusion(lat, lon, area, h, active, 0.0)
    d = dict(
        area=area,
        H=h,
        active=active,
        core=core,
        east=east,
        south=south,
        latitude=lat,
        longitude=lon,
    )
    return d, g, e, geom


def solver(d, geom, rate):
    return DiffusionStepper(
        geom,
        d["H"],
        d["area"],
        1025,
        3990,
        0.0,
        additional_rate=rate,
        method="crank_nicolson",
        rtol=1e-14,
    )


def half(d, s, g, x, **kw):
    return advance_month(
        d,
        s,
        g,
        x,
        np.zeros_like(x),
        "2008-02",
        x,
        x,
        scheme="c2",
        max_days=0.5,
        ekman=np.zeros_like(x),
        stop_seconds=43200,
        **kw,
    )


@pytest.mark.parametrize("polar", [True, False])
def test_reduced_exchange_and_signed_work(build, polar):
    d, g, e, geom = pair(build, polar)
    rate = np.where(d["core"], e["lambda"], 0.0)
    s = solver(d, geom, rate)
    np.testing.assert_array_equal(g.divergence[:4], [0, 100, -100, 0])
    assert e["down_m3_s"][0, 2] == 100 and rate[0, 2] == 0
    assert s.additional_mass_rate.sum() == 100
    j = 0 if polar else 1
    assert s.additional_mass_rate[j] == 100
    x = np.ones(g.shape)
    y, b = half(d, s, g, x, exchange=e)
    dt = 43200.0
    mass = geom.mass[j]
    z = dt * 100 / mass
    theta = (1 - z / 2) / (1 + z / 2)
    assert y[0, 1] == pytest.approx(theta, rel=1e-14)
    if polar:
        np.testing.assert_array_equal(y[0], np.full(4, y[0, 1]))
    mid = (theta + 1) / 2
    assert b["obduction_damping_J"] == pytest.approx(
        -dt * 1025 * 3990 * 100 * mid, rel=1e-14
    )
    assert 0.5 * mass * (y[0, 1] ** 2 - 1) == pytest.approx(
        -dt * 100 * mid**2, rel=1e-12
    )
    assert b["whole_step_relative_budget"] < 1e-8
    matrix = s.systems[("crank_nicolson", dt)][0]
    assert matrix.diagonal()[j] == pytest.approx(
        (mass / dt + 50) / geom.area[j] ** 2, rel=1e-14
    )
    # Match the prescribed provider's transport-first calculation exactly.
    flux = 1025 * 3990 * np.where(d["core"], e["up_m3_s"], 0.0) / d["area"]
    matched, _ = half(
        d, s, g, x, exchange=e, prescribed_sources={"incoming_subsurface_heating": flux}
    )
    np.testing.assert_allclose(matched, x, rtol=0, atol=1e-12)
    control, _ = half(d, solver(d, geom, None), None, x, transport="control")
    np.testing.assert_allclose(control, x, rtol=0, atol=1e-12)


@pytest.mark.parametrize(
    "defect",
    [
        "roll",
        "down",
        "missing",
        "outside",
        "support",
        "order",
        "area",
        "H",
        "volume",
        "faces",
        "reverse",
        "divergence",
        "reduced",
        "matrix",
        "factor",
        "mapping",
        "control",
        "bypass",
        "latitude",
        "longitude",
        "declared",
        "rate",
    ],
)
def test_before_first_stage(build, defect, monkeypatch):
    d, g, e, geom = pair(build)
    rate = np.where(d["core"], e["lambda"], 0.0)
    if defect == "roll":
        rate = np.roll(rate, 1, axis=1)
    if defect == "down":
        rate = np.where(d["core"], e["down_m3_s"] / (d["area"] * d["H"]), 0)
    if defect == "outside":
        rate[-1, 0] = 1.0e-6
    s = solver(d, geom, None if defect == "missing" else rate)
    x = np.ones(g.shape)
    if defect == "support":
        d["core"][1, 1] = False
    if defect == "order":
        g.active[:2] = [1, 0]
    if defect in ("area", "H"):
        d[defect][0, 0] += 1
    if defect in ("longitude", "latitude"):
        d[defect] = d[defect][::-1]
    if defect == "volume":
        g.volume[0] += 1
    if defect == "faces":
        d["east"][0, 0] += 1
    if defect == "reverse":
        g.flux *= -1
    if defect == "divergence":
        g.divergence *= -1
    if defect == "reduced":
        s.additional_mass_rate[:] = 0
    if defect == "mapping":
        geom.mapping[:2] = [1, 0]
    if defect == "declared":
        e["up_m3_s"][0, 1] = 0
    if defect == "rate":
        s.additional_rate = np.roll(rate, 1, axis=1)
    if defect in ("matrix", "factor"):
        s.step(x, x * 0, 43200.0)
        key = ("crank_nicolson", 43200.0)
        m, _ = s.systems[key]
        if defect == "matrix":
            m.data[0] += 1
        else:
            stale = solver(d, geom, rate * 2)
            stale.step(x, x * 0, 43200.0)
            s.systems[key] = (m, stale.systems[key][1])
    monkeypatch.setattr(g, "step", lambda *a, **kw: pytest.fail("advanced A"))
    monkeypatch.setattr(s, "step", lambda *a, **kw: pytest.fail("advanced B"))
    mode = {"control": "control", "bypass": "isolated"}.get(defect, "paired")
    with pytest.raises(ValueError):
        half(d, s, g, x, exchange=None if defect == "bypass" else e, transport=mode)
    if defect in ("roll", "down"):
        s.method = "backward_euler"
        e["lambda"] = np.where(d["core"], rate, np.nan)
        with pytest.raises(ValueError):
            preview(d, s, g, x, x * 0, "2008-02", 0.0, x, x, paired_exchange=e)


def test_foreign_graph_same_divergence(build):
    d, g, e, geom = pair(build)
    rate = np.where(d["core"], e["lambda"], 0.0)
    s = solver(d, geom, rate)
    # A uniform added cyclic transport changes the graph but not divergence.
    other = build(d["area"] * d["H"], d["core"], d["east"] + 1, d["south"])
    foreign = paired_exchange(other, d["area"], d["H"])
    np.testing.assert_array_equal(e["lambda"], foreign["lambda"])
    with pytest.raises(ValueError, match="different faces"):
        half(d, s, g, np.ones(g.shape), exchange=foreign)


def test_packed_backend_parity(build, backend):
    g = ring(build, True)
    t = np.linspace(-0.8, 1.0, len(g.active))
    b = (np.linspace(-2.0, 2.0, len(g.outward)),)
    q = g.reconstructed_faces(t, b)
    numpy_rate, _ = g.rhs_numpy(t, b)
    actual, _ = g.rhs(t, b)
    if backend is not None:
        np.testing.assert_array_equal(g._q, q)
    eps = np.finfo(float).eps
    assert np.all(
        abs(actual - numpy_rate) <= 8 * eps * g.absolute_rate * (abs(q).max() + abs(t))
    )
    first, _ = g.advance(t, 0.1, lambda time: b, "muscl", cfl=0.25)
    g.kernel = None
    reference, _ = g.advance(t, 0.1, lambda time: b, "muscl", cfl=0.25)
    assert abs(first - reference).max() <= 8 * eps * max(1.0, abs(t).max())


@pytest.mark.parametrize("method", ["explicit", "muscl", "implicit"])
def test_periodic_seam_and_zero_flow_never_admit_exterior(method, monkeypatch):
    x = np.zeros((2, 4))
    g = TransportGrid(x + 1, np.ones((2, 5)), np.zeros((3, 4)), periodic_x=True)
    boundary = tuple(np.full(n, 10.0) for n in (2, 2, 4, 4))
    assert not any(v.size for v in g.incoming(boundary))
    monkeypatch.setattr(
        g, "implicit" if method == "implicit" else "rhs", lambda *a: (x + 1, {})
    )
    with pytest.raises(RuntimeError, match="envelope"):
        g.advance(x, 0.1, lambda t: boundary, method, cfl=0.25)


def test_stage_one_does_not_read_future_reused_buffer(build, monkeypatch):
    g = ring(build, True)
    values = np.zeros(len(g.outward))

    def boundary(t):
        values.fill(100 * t)
        return (values,)

    def fault(*args):
        return np.ones(len(g.active)), {}

    monkeypatch.setattr(g, "rhs", fault)
    with pytest.raises(RuntimeError, match="Forward-Euler"):
        g.step(np.zeros(g.shape), 0.1, boundary)


def test_true_incoming_extreme_at_stage_two(build):
    g = ring(build, True)
    t = np.zeros(g.shape)
    # Only the second Euler evaluation can import the new donor.
    y, _ = g.step(
        t, 0.05, lambda s: (np.where(g.outward < 0, 10.0 if s else 0.0, -50.0),)
    )
    assert y.max() > 0 and y.min() == 0
    assert y[0, 1] == pytest.approx(0.5 * 0.05 * 10 / g.volume[0], rel=1e-14)


def test_closed_pulse_analytic_and_state_contract(build):
    x = np.zeros((2, 4))
    x[0, 0] = 1.0
    g = build(
        np.ones_like(x), np.ones(x.shape, bool), np.ones_like(x), np.zeros_like(x)
    )

    def closed(_):
        return (np.empty(0),)

    y, b = g.step(x, 0.1, closed)
    np.testing.assert_array_equal(y[0], [0.905, 0.095, 0.0, 0.0])
    assert b["external_outward_K_m3"] == b["divergence_correction_K_m3"] == 0
    with pytest.raises(ValueError):
        g.rhs(x.ravel().astype("f4"), closed(0))
    with pytest.raises(ValueError):
        g.advance(x.ravel().astype(int), 0.1, closed, "muscl", cfl=0.25)


def test_open_integrals_from_independent_stage_traces(build):
    g = ring(build, True)
    x = np.linspace(-0.75, 0.8, 12).reshape(g.shape)
    dt = 0.05

    def face(t):
        return (np.where(g.outward < 0, 0.25 + t, 100.0),)

    old = x.flat[g.active]
    external = correction = 0.0
    stage = old.copy()
    for seconds in (0.0, dt):
        q = g.reconstructed_faces(stage, face(seconds))
        external += 0.5 * dt * np.dot(g.outward, q[g.open])
        correction += 0.5 * dt * np.dot(g.divergence, stage)
        rate = np.zeros_like(stage)
        for left, right, f, v in zip(g.left, g.right, g.flux, q, strict=True):
            if left >= 0:
                rate[left] -= f * (v - stage[left])
            if right >= 0:
                rate[right] += f * (v - stage[right])
        stage = stage + dt * rate / g.volume
    y, b = g.step(x, dt, face)
    eps = 8 * np.finfo(float).eps
    np.testing.assert_allclose(y.flat[g.active], (old + stage) / 2, rtol=0, atol=eps)
    assert b["external_outward_K_m3"] == pytest.approx(external, abs=eps, rel=0)
    assert b["divergence_correction_K_m3"] == pytest.approx(correction, abs=eps, rel=0)


def test_fringes_and_rate_support_before_advance(build):
    d, g, e, geom = pair(build)
    rate = np.where(d["core"], e["lambda"], 0.0)
    s = solver(d, geom, rate)
    x = np.ones(g.shape)
    x[-1, 0] = np.nan
    with pytest.raises(ValueError, match="active"):
        half(d, s, g, x, exchange=e)
    rate[0, 1] = np.nan
    with pytest.raises(ValueError, match="Additional damping"):
        solver(d, geom, rate)
    with pytest.raises(ValueError, match="float64"):
        half(d, s, g, np.ones(g.shape, dtype="f4"), exchange=e)
