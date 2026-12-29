"""Supplementary ABI dispatch floor, cross-backend readback and guard tests."""

import sys
from pathlib import Path

import numpy as np

from ssta_model.core.advection_acceleration import load_kernel
from tests.portable_history import journal, runners
from tests.test_portable_history import compare

from .common import sample, save


def audit(root):
    for i in range(3):
        a = root / "a" / ("numpy" + str(i))
        b = root / "a" / ("c" + str(i))
        compare(
            journal(a / "plain", runners(), "one"),
            journal(b / "plain", runners(b / "kernel"), "one"),
            backend=True,
        )
    k, build = load_kernel(root / "a/c0/kernel")
    assert not build["compiled"]
    # Zero cells and faces: same typed ABI, no arithmetic or pointer access.
    f, i, b = (np.empty(0, dtype=t) for t in (float, np.int64, bool))
    args = (0, 0, f, f, f, i, i, i, i, i, i, b, b, i, i, f, f, f, f, f)

    def repeat():
        for _ in range(1000):
            k(*args)

    repeat()
    save(
        root / "dispatch.json",
        dict(cross_pairs=3, calls=1000, times=[sample(repeat)[1] for _ in range(5)]),
    )


if __name__ == "__main__":
    audit(Path(sys.argv[1]))
