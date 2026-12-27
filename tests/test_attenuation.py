"""Controlled A04a regressions, without historical states or writers."""

import numpy as np
import pytest

from ssta_model.analysis import attenuation as a


@pytest.mark.parametrize("speed", [-0.1, 0.1])
def test_periodic_native_packed_and_face_work(speed):
    shape = (3, 16)
    t = np.cos(np.arange(48).reshape(shape) * np.pi / 4 + 0.2)
    g = a.ring(shape, 40000, speed)
    native = a.TransportGrid(
        g.volume.reshape(shape), np.full((3, 17), speed), np.zeros((4, 16)), True
    )
    b = (np.zeros(3), np.zeros(3), np.zeros(16), np.zeros(16))
    faces = native.face_states(t, b, 2)[0]
    a.check(faces[:, 0], faces[:, -1])
    a.check(native.rhs(t, b, 2)[0].ravel(), g.rhs(t.ravel(), a.EMPTY)[0], 1e-14)
    f = a.face_work(g, t.ravel())
    assert f["donor"] < f["mc"] < 0
    assert a.bounded()["total"] == pytest.approx(-1.125)


def test_audit_and_refinement():
    x = np.cos(np.arange(256) * np.pi / 2 + np.arange(8)[:, None] * np.pi / 8)
    g = a.ring(x.shape, 40000, 0.1)
    t = x.copy()
    for _ in range(120):
        t, _ = g.step(t, 21600, lambda _: a.EMPTY)
    assert (t.var(1) / x.var(1)).mean() == pytest.approx(0.000205, abs=5.1e-7)
    r = [a.mode(10, 160, 0.1, 1, 0, h, None) for h in [12, 6, 3]]
    assert r[0]["dt"] == r[1]["dt"] > r[2]["dt"]
    assert r[0]["retention"] == r[1]["retention"]
    assert r[-1] == a.mode(10, 160, 0.1, 1, 0, 3, None)


def test_diffusion_and_fv():
    a.check(a.sinc(np.pi), 2 / np.pi)
    row = a.mode(5, 10, 0, 0.5, 1000, 12, None)
    assert row["gain"] < 0 and "phase" not in row
    dx, dy = 20000, 40000
    solver = a.diffusion((24, 48), dx, dy, 1000)
    x = a.patch_reference("smooth", dx, dy, 0, 0, 0, 0)
    r = 4000 * ((np.sin(2 * np.pi / 48) / dx) ** 2 + (np.sin(np.pi / 24) / dy) ** 2)
    a.check(solver.geometry.exchange(x.ravel()) / (dx * dy), r * x.ravel(), 1e-16)
    z, _ = solver.step(x, np.zeros_like(x), 43200)
    a.check(z, x * (1 - r * 21600) / (1 + r * 21600))


@pytest.mark.parametrize("name", ["constant", "narrow", "smooth", "gaussian"])
def test_oblique_common_means_and_budget(name):
    x = a.patch_reference(name, 40000, 40000, 0, 0, 0, 0)
    y = a.patch_reference(name, 80000, 80000, 0, 0, 0, 0)
    a.check(a.aggregate(x, 40000, 40000), y)
    z, row = a.evolve(x, 40000, 40000, 0.08, 0.06, 1000, 86400, 43200, None)
    a.check(row["dE"], sum(row[k] for k in ["E1", "E2", "CN", "remainder"]))
    a.check(z.mean(), x.mean())
    if name == "constant":
        a.check(z, x, 1e-12)
    else:
        assert row["CN"] < 0 and row["remainder"] > 0


def test_periodic_oblique_sum_and_phase():
    # Independently periodicise rows by embedding in a triple-height wet sheet.
    shape = (12, 24)
    u, v = 0.08, -0.06
    dx, dy = 40000, 80000
    t = a.patch_reference("smooth", dx, dy, 0, 0, 0, 0)
    tiled = np.tile(t, (3, 1))
    one = np.ones_like(tiled)
    native = a.MaskedMUSCL.idealized(
        one * dx * dy, one.astype(bool), one * u * dy, one * v * dx
    )
    middle = native.rhs(tiled.ravel(), a.EMPTY)[0].reshape(tiled.shape)[12:24]
    pair = a.Periodic(shape, dx, dy, u, v, None)
    a.check(pair.rhs(t.ravel(), a.EMPTY)[0], middle.ravel(), 1e-16)
    a.check(pair.absolute_rate, 2 * (abs(u) / dx + abs(v) / dy), 1e-16)
    a.check(a.patch_reference("smooth", dx, dy, 1.0, 1.0, 0, 960000), t)
