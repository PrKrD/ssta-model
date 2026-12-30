"""Separate full-precision verification overhead probes on authenticated geometry."""

import numpy as np
from e04g3_bench import admit, save
from e04g4a_profile import fields
from e04g4c import Candidate, guard
from e04g4c_screen import timings
from e04g4d import CACHE, MATRIX, D, Experiment, StrictTransport

from ssta_model.monthly_audit import endpoint
from ssta_model.physics.masked_advection import MaskedMUSCL


def probe(r):
    g = r.grid
    base = g.kernel
    strict = guard(MATRIX)
    state, b = fields(r)
    t = state.ravel()[g.active]
    n, m = len(t), len(g.flux)
    g._bins = np.empty(2 * n)
    kernels = {"ref": base}
    for name in ("stream", "cached"):
        for old in (True, False):
            k = (
                Candidate(MATRIX, name, base, strict)
                if old
                else StrictTransport(name, base, strict)
            )
            k.install(g)
            kernels[name + ("_scan" if old else "")] = k

    def call(k):
        g.kernel = k
        return MaskedMUSCL.rhs(g, t, (b,))[0]

    funcs = {key: lambda k=k: call(k) for key, k in kernels.items()}
    for name in ("stream", "cached"):
        assert funcs[name]().tobytes() == funcs[name + "_scan"]().tobytes()
    rate = call(kernels["stream"])

    def scan():
        if strict.invalid(1, n, m, g._sx, g._sy, g._q, rate, g._bins):
            raise ValueError("Nonfinite")

    costs = timings(dict(funcs, scan=scan, graph=lambda: g.verify_transport({})))
    # Reconstruct each actual annual endpoint under its matching control.
    results = {}
    for policy in "RABCDE":
        g.kernel = kernels[Experiment(policy).transport]
        root = D / ("y" + policy) / "output"
        excess = delta = 0.0
        count = 0
        for p in sorted((root / "L0" / r.h).glob("*/states.nc")):
            x = endpoint(p).ravel()[g.active]
            c = endpoint(root / "L_control" / r.h / p.parent.name / "states.nc")
            boundary = 0.5 * (
                c.flat[g.native_left[g.open]] + c.flat[g.native_right[g.open]]
            )
            q = g.reconstructed_faces(x, (boundary,))
            value = MaskedMUSCL.rhs(g, x, (boundary,))[0]
            assert np.isfinite(value).all()
            np.testing.assert_array_equal(q, g._q)
            left = x[g.left[~g.open]]
            right = x[g.right[~g.open]]
            trace = q[~g.open]
            excess = max(
                excess,
                float(
                    np.max(
                        np.maximum(
                            trace - np.maximum(left, right),
                            np.minimum(left, right) - trace,
                        )
                    )
                ),
            )
            delta = max(
                delta, float(np.max(abs(value - g.rhs_numpy(x, (boundary,))[0])))
            )
            count += 1
        assert count == 12
        results[policy] = dict(excess_K=excess, rhs_delta_K_s=delta)
    return dict(us=costs, endpoints=results)


if __name__ == "__main__":
    a, rs, _ = admit(CACHE)
    result = {h: probe(rs["L0", h]) for h in ("north", "south")}
    a.verify()
    save(D / "probe.json", result)
