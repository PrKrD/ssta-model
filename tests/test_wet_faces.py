"""Static connectivity contract and retained A02 historical regression."""

import os

import numpy as np
import pytest

from ssta_model.core.advection_acceleration import load_kernel
from ssta_model.physics.masked_advection import LEGACY, OPERATOR, MaskedMUSCL, WetFaces


def test_native_and_polar_edges():
    wet = np.ones((5, 6), bool)
    wet[0, 0] = False
    native = WetFaces(wet)
    assert not native.east[0, -1] and not native.south[0, 0]
    assert not native.south[-1].any()
    mapping = np.array([0, 1, 1, 2, 2])[:, None] * 3 + np.arange(6) // 2
    faces = WetFaces(wet, mapping)
    wet[:] = False
    assert not faces.east[0, -1] and faces.south[0, 0]
    assert faces.east[1:].all() and not faces.south[-1].any()
    with pytest.raises(ValueError):
        faces.east.flags.writeable = True


def test_missing_or_unusable_support():
    for ocean in (None, [[np.nan]], [[2]], np.ma.masked_all((3, 4))):
        with pytest.raises(ValueError, match="unknown"):
            WetFaces(ocean)
    with pytest.raises(ValueError, match="mapping"):
        WetFaces(np.ones((2, 2)), [[0, 1], [2, 2]])
    core = np.ones((3, 4), bool)
    with pytest.raises(ValueError, match="Explicit"):
        MaskedMUSCL(core, core, core, core, connectivity=None)


def test_two_walls_and_restart_dependencies():
    core = np.ones((5, 5), bool)
    zero = np.zeros(core.shape)
    args = core.astype(float), core, zero, zero
    mapping = np.arange(25).reshape(5, 5).repeat(2, 0).repeat(2, 1)
    wet = np.ones(mapping.shape, bool)
    wet[:, 3] = False
    wet[3] = False
    faces = WetFaces(wet, mapping)
    op = MaskedMUSCL(*args, connectivity=faces)
    assert not op.slope_x[12] and not op.slope_y[12]
    assert op.slope_y[17] and op.slope_x[13]
    with pytest.raises(ValueError, match="disconnected"):
        MaskedMUSCL(*args[:2], np.ones_like(zero), zero, connectivity=faces)
    identity = op.operator_identity()
    assert identity["scheme"] == OPERATOR
    op.require_compatible({"masked_advection": identity})
    old = MaskedMUSCL.legacy(*args).operator_identity()
    assert old["scheme"] == LEGACY
    wet[8, 8] = False
    other = MaskedMUSCL(*args, connectivity=WetFaces(wet, mapping)).operator_identity()
    assert other["packed"] == identity["packed"]
    for stale in (None, old, other, dict(identity, backend="unverified")):
        with pytest.raises(ValueError, match="restart"):
            op.require_compatible({"masked_advection": stale})


def test_compiled_receipt(tmp_path):
    _, build = load_kernel(tmp_path)
    assert build["compiled"] and not load_kernel(tmp_path)[1]["compiled"]
    next(tmp_path.rglob("*.sha256")).write_text("stale")
    with pytest.raises(ValueError, match="checksum"):
        load_kernel(tmp_path)


@pytest.mark.skipif(
    os.getenv("SSTA_A02B_HISTORY") != "1", reason="Requires retained A02 inputs"
)
def test_retained_e3(tmp_path, monkeypatch):
    monkeypatch.syspath_prepend("experiments")
    import verify_a02b as regression

    _, selections = regression.authenticate()
    kernel, _ = load_kernel(tmp_path)
    samples = []
    for h in regression.a02.HEMIS:
        _, item, new, _ = regression.compare_geometry(h, selections[h], kernel)
        rows = regression.fixed_states(h, item, new)["ledger"]
        samples.extend(f for row in rows for f in row["faces"])
    assert len(samples) == 36 and sum(f["delta_K"] != 0 for f in samples) == 27
