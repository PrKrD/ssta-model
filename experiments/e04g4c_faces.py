"""Independent endpoint reconstruction and actual vector-lane coverage."""

import numpy as np
from e04g3_bench import REF, admit, save
from e04g4c import CACHE, Candidate, D, guard
from e04g4c_screen import timings

from ssta_model.monthly_audit import endpoint
from ssta_model.physics.masked_advection import MaskedMUSCL


def coverage(g, both):
    j = used = 0
    left, right = g.left, g.right
    while j < len(right) - 1:
        ok = right[j] >= 0 and right[j + 1] == right[j] + 1
        if both:
            ok = (
                ok
                and j + 1 != g.east_count
                and left[j] >= 0
                and left[j + 1] == left[j] + 1
            )
        if ok:
            used += 2
        j += 1 + int(ok)
    return used / len(right)


def examine(r):
    g = r.grid
    strict = guard(D / "matrix")
    base = g.kernel
    records = {}
    n, m = len(g.volume), len(g.flux)
    g._bins = np.empty(2 * n)
    for name in ("strict", "stream", "cached", "quick", "fast", "fused", "nr1", "nr2"):
        kernel = Candidate(D / "matrix", name, base, strict)
        kernel.install(g)
        rows = []
        for file in sorted((REF / "L0" / r.h).glob("*/states.nc")):
            t = endpoint(file).ravel()[g.active]
            c = endpoint(REF / "L_control" / r.h / file.parent.name / "states.nc")
            b = 0.5 * (c.flat[g.native_left[g.open]] + c.flat[g.native_right[g.open]])
            ref = g.reconstructed_faces(t, (b,))
            rate, _ = MaskedMUSCL.rhs(g, t, (b,))
            np.testing.assert_array_equal(g._q[g.open], ref[g.open])
            if name in {"strict", "stream", "cached"}:
                np.testing.assert_array_equal(g._q, ref)
            a = t[g.left[~g.open]]
            z = t[g.right[~g.open]]
            q = g._q[~g.open]
            beyond = np.maximum(q - np.maximum(a, z), np.minimum(a, z) - q)
            changes = 0
            for (lo, hi), enable, slope in zip(
                (g.slope_neighbours[:2], g.slope_neighbours[2:]),
                (g.slope_x, g.slope_y),
                (g._sx, g._sy),
                strict=True,
            ):
                expected = np.where(
                    enable, g.monotonized_central(t - t[lo], t[hi] - t), 0.0
                )
                changes += int(np.sum(np.sign(expected) != np.sign(slope)))
            rows.append(
                dict(
                    month=file.parent.name,
                    sign=changes,
                    above=int(np.sum(beyond > 0)),
                    excess_K=float(max(0, max(beyond))),
                    delta_K=float(max(abs(ref - g._q))),
                )
            )
        assert len(rows) == 12
        if name == "stream":

            def scan():
                if strict.invalid(1, n, m, g._sx, g._sy, g._q, rate, g._bins):
                    raise ValueError("Nonfinite")

            costs = timings(dict(scan=scan, reciprocal=lambda: 1.0 / g.volume), 50)
        kernel.check()
        records[name] = rows
    return dict(
        first=coverage(g, True),
        second=coverage(g, False),
        open=int(g.open.sum()),
        wet=n / np.prod(g.shape).item(),
        cost_us=costs,
        months=records,
    )


if __name__ == "__main__":
    a, rs, _ = admit(CACHE)
    result = {h: examine(rs["L0", h]) for h in ("north", "south")}
    a.verify()
    save(D / "faces.json", result)
