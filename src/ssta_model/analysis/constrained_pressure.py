"""Constrained inner selection; no held outer scores enter this module."""

import numpy as np
from scipy import fft

from . import pressure_ridge as r
from .atmosphere_targets import GAMMA, SCALE
from .pressure_span import MONTH, check

ZERO = ("M1", 0)


def eligible(value, base):
    return value[1] >= base[1] - 0.01 and value[2] >= base[2] - 0.01


def choose(values, family=None):
    if not np.isfinite(list(values.values())).all():
        raise ValueError("Missing skill")
    base = values[ZERO]
    errors = {
        key: 1 - v[0]
        for key, v in values.items()
        if (key == ZERO or family is None or key[0] == family) and eligible(v, base)
    }
    return r.select(errors)


def frontier(values):
    return {
        k
        for k, v in values.items()
        if not any(np.all(u >= v) and np.any(u > v) for u in values.values())
    }


def pooled(errors, targets, n):
    if not np.all(np.isfinite(targets)) or np.any(targets / n <= 1e-12):
        raise ValueError("Undefined target")
    return 1 - errors / targets


def filter_grid(y, h, op, x, tr, te, scales):
    """Stream physical cells. Fourier transform scores once, not every candidate.
    Project only after the cell-specific transfer; return real monthly ends.
    """
    c = r.calendar_transform(MONTH, tr)
    n = len(te)
    phase = fft.rfftfreq(n)
    out = np.zeros((len(scales) + 1, len(phase), op.shape[0]), complex)
    fx = fft.rfft(x[te], axis=0)
    # Stack real and imaginary rows for real matrix multiplication.
    design = np.vstack([fx.real, fx.imag])
    for start in range(0, len(h), 1024):
        sl = slice(start, start + 1024)
        matrix = op[:, sl].tocsr()
        rows = np.flatnonzero(np.diff(matrix.indptr))
        matrix = matrix[rows]
        depth = h[sl]
        a = np.exp(-365.25 / 12 * GAMMA * SCALE / depth)
        gain = (
            (1 - a)
            / (1 - a * np.exp(-2j * np.pi * phase[:, None]))
            * (depth / (GAMMA * SCALE))
        )
        z = c @ y[:, :, sl]
        b = x[tr].T @ z[:, tr] / (len(tr) - 1)
        out[0][:, rows] += (matrix @ (fft.rfft(z[:, te].sum(0), axis=0) * gain).T).T
        for i, s in enumerate(scales, 1):
            v = design @ (s[:, :, None] * b).sum(0)
            q = (v[: len(phase)] + 1j * v[len(phase) :]) * gain
            out[i][:, rows] += (matrix @ q.T).T
    return fft.irfft(out, n=n, axis=1)


def sums(fields, w):
    """Candidate SSE, reference, power and signed moments; area weights global."""
    t = fields[0]
    return np.array(
        [
            [
                (v * v).sum(0) @ w,
                (t * t).sum(0) @ w,
                (p * p).sum(0) @ w,
                p.sum(0) @ w,
                t.sum(0) @ w,
            ]
            for p in fields[1:]
            for v in [t - p]
        ]
    )


def local(x, b, t, w, scales):
    # Evaluate directly on O02, with the same stress contribution for every fit.
    truth = t.sum(0)
    ans = []
    for s in scales:
        pred = x @ (s[:, :, None] * b).sum(0)
        ans.append(sums([truth, pred], w)[0])
    return np.array(ans)


def verify_filter(fields, y, h, op, x, tr, te, scales):
    ix = [0, len(scales) // 2, len(scales) - 1]
    direct = r.thermal_fields(y, h, op, x, tr, te, [scales[i] for i in ix])
    check(fields[[0, *[i + 1 for i in ix]]], direct, rtol=1e-10, atol=1e-10)
    return float(np.max(abs(fields[[0, *[i + 1 for i in ix]]] - direct)))


def block_metrics(t, p, w, labels, channel, season):
    """Additive monthly sums. Only contiguous folds are passed to fast()."""

    def record(y, q, pattern=False):
        result = r.moments(y, q, w)
        if pattern:
            result["patterns"], result["count"] = r.pattern(y, q, w)
        result["n"] = len(y)
        return result

    yield channel, record(t, p, True)
    if channel == "E":
        return
    for i, name in enumerate(["DJF", "MAM", "JJA", "SON"]):
        use = season == i
        yield channel + "_" + name, record(t[use], p[use])
    tf, pf = r.fast(t), r.fast(p)
    yield channel + "_fast", record(tf, pf)
    for shift, labs in enumerate(labels):
        prefix = channel + ("_shift" if shift else "")
        y, q = r.contrast(t, w, labs[2]), r.contrast(p, w, labs[2])
        yield prefix + "_14", record(y, q, True)
        yield prefix + "_fast14", record(r.fast(y), r.fast(q))
        if channel == "sum":
            y2, q2 = r.contrast(t, w, labs[1]), r.contrast(p, w, labs[1])
            yield prefix + "_12", record(y2, q2)
            yield prefix + "_24", record(y - y2, q - q2)
