"""Packed native ABI, temporary ownership and full-service weighted tails."""

import shutil

import numpy as np
import pytest

from ssta_model.core.advection_acceleration import load_kernel
from ssta_model.core.solver_diagnostics import weighted_percentiles
from ssta_model.monthly import CellProbe
from ssta_model.physics.masked_advection import MaskedMUSCL


@pytest.fixture(scope="module")
def kernel(tmp_path_factory):
    if not shutil.which("cc"):
        pytest.skip("Optional C compiler unavailable")
    return load_kernel(tmp_path_factory.mktemp("packed"))[0]


def coast(kernel, shape=(5, 9)):
    volume = np.full(shape, 4.0)
    core = np.ones(shape, bool)
    core[::2, 2] = False
    east = np.ones(shape)
    east[1::2] *= -1
    return CellProbe.idealized(volume, core, east, np.zeros(shape), kernel=kernel)


def test_wide_grid_and_open_map(kernel):
    g = coast(kernel, (200, 400))
    assert g.left.max() > 65535 and g.right.min() == -1
    for v in (g.left, g.right, g.boundary_index, *g.slope_neighbours):
        assert v.dtype == np.int32
    assert np.all(g.boundary_index[~g.open] == -1)
    t = np.ones_like(g.volume)
    rate, _ = MaskedMUSCL.rhs(g, t, (np.ones_like(g.outward),))
    assert not rate.any()
    g._open_edges[0] += 1
    with pytest.raises(ValueError, match="graph"):
        g.verify_transport({})


def test_dirty_workspace_after_exception(kernel):
    g = coast(kernel)
    state = np.arange(90.0).reshape(5, 18)[:, ::2]

    def boundary(_):
        return (np.ones_like(g.outward),)

    first, _ = g.step(state, 1.0, boundary)
    scratch = g._work
    saved = [first, *g.cell_quadrature.values(), *g.cell_sums.values()]
    before = [v.tobytes() for v in saved]
    with pytest.raises(ValueError, match="boundary"):
        g.step(state, 1.0, lambda _: (np.full_like(g.outward, np.nan),))
    assert g._bins is None
    scratch.fill(np.nan)
    new, _ = g.step(-state, 1.0, boundary)
    ref = coast(None)
    expected, _ = ref.step(-state, 1.0, boundary)
    assert scratch is g._work and g._bins is None
    assert before == [v.tobytes() for v in saved]
    np.testing.assert_array_equal(new, expected)
    for k, v in g.cell_quadrature.items():
        np.testing.assert_array_equal(v, ref.cell_quadrature[k])


@pytest.mark.parametrize("defect", ["short", "alias", "readonly", "type", "split"])
def test_scatter_guards(kernel, defect):
    g = coast(kernel)
    n = len(g.volume)
    g._bins = np.empty(2 * n)
    if defect == "short":
        g._bins = g._bins[:-1]
    elif defect == "alias":
        g._sx = g._bins[:n]
    elif defect == "readonly":
        g._bins.flags.writeable = False
    elif defect == "type":
        g._bins = g._bins.view(np.int64)
    else:
        g.east_count = len(g.flux) + 1
    with pytest.raises((ValueError, TypeError)):
        MaskedMUSCL.rhs(g, np.ones(n), (np.ones_like(g.outward),))


@pytest.mark.parametrize("first", [0.0, -0.0, -1.0, np.nextafter(0.0, 1.0)])
def test_weighted_ties_and_owned_scratch(first):
    v = np.tile([first, 1.0, 1.0, 2.0, 3.0, 5.0, 8.0], 101)
    area = np.linspace(1.0, 9.0, len(v))
    saved = (v.tobytes(), area.tobytes())
    order = np.argsort(v)
    w = area[order]
    centres = (np.cumsum(w) - 0.5 * w) / w.sum()
    expected = np.interp([0.95, 0.99], centres, v[order])
    assert weighted_percentiles(v, area).tobytes() == expected.tobytes()
    assert saved == (v.tobytes(), area.tobytes())
