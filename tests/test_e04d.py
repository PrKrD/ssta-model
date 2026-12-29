"""Native transport accounting: ordered bins, stage ownership and ABI limits."""

import ctypes
import shutil
from pathlib import Path

import numpy as np
import pytest

from ssta_model.core.advection_acceleration import load_kernel
from ssta_model.monthly import CellProbe
from ssta_model.prospective import native


@pytest.fixture(scope="module")
def kernel(tmp_path_factory):
    if not shutil.which("cc"):
        pytest.skip("Optional C compiler unavailable")
    return load_kernel(tmp_path_factory.mktemp("e04d"))[0]


def grid(kernel):
    # Several incoming and outgoing faces can meet the same coastal cell.
    core = np.ones((5, 8), bool)
    core[2, 2:5] = False
    core[1:4, 5] = False
    east = np.ones(core.shape)
    east[1::2] *= -1
    south = -0.5 * east
    south[-1] = 0
    return CellProbe.idealized(
        np.full(core.shape, 4.0), core, east, south, kernel=kernel
    )


def test_native_stage_ledger_matches_direct_bins(kernel, monkeypatch):
    g = grid(kernel)
    ref = grid(None)
    assert np.unique(g.open_cell).size < len(g.open_cell)
    observe = g._observe_faces
    calls = []

    def replay(t, q, info):
        # Independent reconstruction from the current input and physical clock,
        # not from a copy of the native face buffer.
        b = calls[-1]
        direct = ref.reconstructed_faces(t, b)
        assert direct.tobytes() == q.tobytes()
        for axis, pair, slope in (
            (g.slope_x, g.slope_neighbours[:2], g._sx),
            (g.slope_y, g.slope_neighbours[2:], g._sy),
        ):
            mc = ref.monotonized_central(t - t[pair[0]], t[pair[1]] - t)
            assert np.where(axis, mc, 0.0).tobytes() == slope.tobytes()
        observe(t, q, info)
        ref._observe_faces(t, direct, info)
        for k, v in g.cell_sums.items():
            assert v.tobytes() == ref.cell_sums[k].tobytes()
        assert np.array(g.samples).tobytes() == np.array(ref.samples).tobytes()
        assert g.native_absolute_samples == ref.native_absolute_samples

    monkeypatch.setattr(g, "_observe_faces", replay)

    def boundary(s):
        b = (np.linspace(-0.2, 0.4, len(g.open_cell)) + s / 20,)
        calls.append(b)
        return b

    for seed in (2, 5):
        ref.cell_sums = {
            k: np.zeros_like(g.volume)
            for k in ("flux", "divergence", "up_A", "down_A", "import", "export")
        }
        ref.samples, ref.signed_samples, ref.native_absolute_samples = [], [], []
        ref.observer_seconds = 0.0
        state = np.random.default_rng(seed).standard_normal(g.shape)
        state[:, 0] = -0.0
        _, info = g.step(state, 2.0, boundary)
        assert info["substeps"] > 1
        assert len(g.samples) == 2 * info["substeps"]
        assert not any(
            np.shares_memory(v, g._work) or np.shares_memory(v, g._ledger)
            for v in g.cell_quadrature.values()
        )


@pytest.mark.parametrize(
    "defect",
    [
        "short",
        "alias",
        "readonly",
        "stride",
        "dtype",
        "unaligned",
        "masked",
        "neighbour",
        "face",
        "opening",
    ],
)
def test_invalid_rhs_buffers(kernel, defect):
    g = grid(kernel)
    t = np.ones_like(g.volume)
    b = (np.ones_like(g.outward),)
    if defect == "short":
        g._q = g._q[:-1]
    elif defect == "alias":
        g._sx = t
    elif defect == "readonly":
        g._sy.flags.writeable = False
    elif defect == "stride":
        g._sx = np.zeros(2 * len(t))[::2]
    elif defect == "dtype":
        g._q = np.zeros(g._q.shape, dtype="f4")
    elif defect == "unaligned":
        g._sx = np.ndarray(
            t.shape, dtype="f8", buffer=bytearray(t.nbytes + 1), offset=1
        )
    elif defect == "masked":
        g._sy = np.ma.array(t)
    elif defect == "neighbour":
        g.slope_neighbours[0][0] = len(t)
    elif defect == "face":
        g.right[-1] = len(t)
    else:
        g.boundary_index[g.open] = len(g.outward)
    with pytest.raises((ValueError, ctypes.ArgumentError)):
        # Skip observation so any failure must be from the native call boundary.
        kernel(
            len(t),
            len(g.flux),
            t,
            g.volume,
            g.flux,
            g.left,
            g.right,
            *g.slope_neighbours,
            g.slope_x,
            g.slope_y,
            g.axis,
            g.boundary_index,
            b[0],
            g._sx,
            g._sy,
            g._q,
            np.empty_like(t),
        )


@pytest.mark.parametrize("defect", ["extent", "overlap", "cell", "face", "index_width"])
def test_accounting_rejects_bad_workspace_or_topology(kernel, defect):
    g = grid(kernel)
    n = len(g.active)
    sums = np.zeros(6 * n)
    work = np.empty(5 * n)
    if defect == "extent":
        work = work[:-1]
    elif defect == "overlap":
        work = sums[: 5 * n]
    elif defect == "cell":
        g.open_cell[-1] = -1
    elif defect == "face":
        g.left[0] = n
    else:
        g.open_cell = g.open_cell.astype("i4")
    with pytest.raises((ValueError, ctypes.ArgumentError)):
        kernel.accumulate(
            np.ones(n),
            g.divergence,
            g.flux,
            g.left,
            g.right,
            np.ones_like(g.flux),
            g.open_cell,
            g.outward,
            g.outward,
            sums,
            work,
        )


def test_incompatible_wrapper_is_not_a_valid_pin(kernel):
    root = Path(kernel.library._name).parents[1]
    with pytest.raises(ValueError, match="Incompatible"):
        native(root, dict(kernel.implementation, wrapper="0" * 64))
