"""Controlled A04c geometry, open-system and observation checks."""

from types import SimpleNamespace as NS

import numpy as np
import pytest

from ssta_model.analysis import regional_mesh as rm
from ssta_model.analysis import regional_response as rr
from ssta_model.analysis import regional_step as rs


def test_spherical_restriction():
    phi = np.deg2rad([53.0, 52.75, 52.5])
    a = -np.diff(np.sin(phi)) * rm.R**2 * np.deg2rad(0.25)
    area = np.repeat(a, 2)
    assert area.sum() == pytest.approx(
        rm.R**2 * (np.sin(phi[0]) - np.sin(phi[2])) * np.deg2rad(0.5)
    )
    for sel in [[0, 1, 2, 3], [0, 2], [0, 3]]:
        v = area[sel] * 100
        z = NS(group=np.zeros(len(v), int), ids=[0], v=v, pv=np.array([v.sum()]))
        assert rs.restrict(z, np.full(len(v), 2.0))[0] == pytest.approx(2)
        assert rs.restrict(z, np.arange(len(v)))[0] == pytest.approx(
            np.average(np.arange(len(v)), weights=v)
        )
    assert rm.distance(np.array([50.0]), np.array([320.0]))[0, 0] < 0.001


def test_incidence():
    wet = np.array([[1, 1, 1, 1], [1, 1, 1, 0], [1, 0, 0, 1]], bool)
    b = np.array([[2, -2, 2, -2], [3, -2, -1, 0], [0, 0, 0, 0.0]])
    primary, rank = rm.project(wet, b, np.zeros_like(b))
    np.testing.assert_array_equal(rank, [3, 2, 0])
    np.testing.assert_allclose(
        primary, [[2, 2, 0, 0], [2, 0, 1, 0], [0, 0, 0, 0]], atol=1e-14
    )
    cycle = np.array([1, -1, -1, 1])
    alternate, _ = rm.project(wet, b, np.broadcast_to(cycle * 0.3, b.shape))
    np.testing.assert_allclose(
        alternate - primary, [cycle * 0.3, cycle * 0, cycle * 0], atol=1e-14
    )
    np.testing.assert_allclose(alternate @ rm.INC.T, b, atol=1e-14)
    with pytest.raises(ValueError):
        rm.project(wet[2:], np.array([[1, 0, 0, -1]]), b[2:])


def test_split():
    np.testing.assert_array_equal(
        rm.split_flux(np.array([-6, 2]), np.array([[1, 2], [0, 1]])), [[-2, -4], [0, 2]]
    )
    with pytest.raises(ValueError):
        rm.split_flux(np.ones(1), np.zeros((1, 2)))


def test_shear_and_exchange():
    ids = np.array([70 * 720 + 650])
    size = 141 * 720
    f = np.zeros((2, size))
    f[0, ids - 1] = 2
    f[0, ids] = 4
    f[0, ids - 720] = 2
    f[0, ids - 721] = 0
    f[0, ids + 720] = 6
    f[0, ids + 719] = 4
    c = NS(div=np.full(size, 2.0), core=np.ones(size, bool), flux=f)
    n = NS(active=np.ones(4 * size, bool), area=np.ones(4 * size))
    kids = rm.children(ids)
    flux = np.zeros((2, size * 4))
    flux[0, kids[:, [0, 2]] - 1] = 1
    flux[0, kids[:, [1, 3]]] = 2
    results = []
    for shear in (False, True):
        out = rm.internal(ids, c, n, flux, shear)
        div = out["internal"] @ rm.INC.T + [-1, 2, -1, 2]
        np.testing.assert_allclose(div, 0.5)
        assert np.maximum(div, 0).sum() == pytest.approx(2)
        results.append(out["cycle"][0])
    assert results == pytest.approx([0, -0.125])


def manufactured():
    # Single thermal cell with left artificial inflow and real outflow.
    e = NS(
        local=np.array([[-1, 0]] * 3),
        ghost=np.array([[1, 0]] * 3),
        real=np.array([False, True]),
        cut=np.array([True, False]),
        both=np.zeros(2, bool),
        i=np.array([-1, 0]),
        j=np.array([0, -1]),
        sign=np.array([-1, 1]),
        cell=np.array([0, 0]),
        pair=np.array([[0], [1]]),
        f=np.array([1.0, 1.0]),
    )
    g = NS(
        i=np.array([0]),
        j=np.array([-1]),
        cut=np.array([True]),
        both=np.array([False]),
        cell=np.array([0]),
        external=np.array([1]),
        f=np.array([2.0]),
    )
    z = NS(
        e=e,
        g=g,
        v=np.array([1e7]),
        area=np.array([1e5]),
        rate=np.array([2e-7]),
        div=np.zeros(1),
        ids=np.array([0]),
        par=np.array([0]),
        group=np.array([0]),
        scatter=lambda x, y: np.array([x[1] + y[0]]),
    )
    c = NS(
        hist=np.ones((57, 2)),
        control=np.ones((2, 2)),
        area=z.area,
        atm=np.array([rs.GAMMA]),
        ek=np.zeros(1),
    )
    return z, c


def test_cut_and_clock():
    z, c = manufactured()
    for refine in (1, 2):
        s = rs.Stepper(z, c, refine)
        x = np.ones(1)
        for j in range(refine):
            x, row = s.advance(x, j * s.dt)
            assert row["E_scaled"] < 1e-10 and row["T_scaled"] < 1e-10
        assert row["end"] == rs.HALF and s.sub * 2 * s.count == s.dt
        np.testing.assert_allclose(x, 1, atol=1e-14, rtol=0)
    c.hist[1:, 1] = 3
    s = rs.Stepper(z, c, 1)
    assert s.adv(np.ones(1), rs.HALF / 4)[0][0] == pytest.approx(0.5e-7)
    y, w, h = s.cn(np.ones(1), 0)
    assert y[0] - 1 == pytest.approx(2 / (1e7 / rs.HALF + (2 + s.damp[0]) / 2))
    assert w["diffusive_cut"] > 0
    assert h["diffusive_cut"] == pytest.approx(2 * (2 - (1 + y[0]) / 2))
    with pytest.raises(ValueError):
        rs.interpolate(c.hist, -1)


def test_partitions_and_floor():
    labels = np.array([[0, 1, 2, 3], [0, 0, 1, 1], [0, 0, 0, 0]])
    x = np.array([[1.0, 3.0, 5.0, 7.0]])
    r = rr.spatial(x, np.ones(4), labels)
    assert [r[k][0] for k in ("mean", "C12", "C24", "C")] == pytest.approx([4, 1, 4, 5])
    assert rr.ratio(1, 1e-10) is None
    assert rr.average(np.arange(57)) == 28
    assert rr.spatial(np.ones_like(x), np.arange(1, 5), labels)["C"][
        0
    ] == pytest.approx(0)


@pytest.mark.parametrize("fine,expect", [(0.7, "B"), (1.3, "A"), (1e-10, "C")])
def test_materiality(fine, expect):
    records = {
        (h, k, t): dict(C=1 if k == "parent" else fine)
        for h in (600, 900)
        for k in ("parent", "linear", "shear")
        for t in (1, 2)
    }
    assert rr.decision(records, 0.1)["outcome"] == expect
    assert rr.decision(records, 0)["outcome"] == "C"
    records[900, "shear", 1]["C"] = 2
    assert rr.decision(records, 0.1)["outcome"] == "C"


def test_identical_footprints():
    # Two pairs of child cells; unequal volume and unequal observation weights.
    z = NS(
        group=np.array([0, 0, 1, 1]),
        ids=[3, 4],
        v=np.array([1.0, 2.0, 3.0, 1.0]),
        pv=np.array([3.0, 4.0]),
    )
    parent = np.array([-2.0, 1.0])
    fine = np.repeat(parent, 2)
    op = np.array([[0.75, 0.25], [0.25, 0.75]])
    labels = np.array([[0, 1], [0, 1], [0, 0]])

    def observe(x):
        return rr.spatial((op @ x)[None, :], np.array([2.0, 5.0]), labels)

    for k, x in observe(parent).items():
        np.testing.assert_array_equal(x, observe(rs.restrict(z, fine))[k])
