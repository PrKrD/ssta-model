"""Finite-volume reference changes. Convergences are positive into a column."""

import numpy as np

from .ecco_reconstruction import HEAT, RHO_CP
from .ecco_statistics import anomalies, block_counts, cov, gate, indices


def midpoint(x):
    return (x[:-1] + x[1:]) / 2


def temperature_terms(t, h, seconds, heat, volume):
    """W/m², m/s to K. Recompute remainders independently before calling."""
    factor = seconds[:, None] / midpoint(h)
    raw = heat / RHO_CP * factor[..., None]
    move = -midpoint(t) * np.diff(h, axis=0) / midpoint(h)
    assigned = -midpoint(t)[..., None] * volume * factor[..., None]
    paired = raw + assigned
    gate(assigned.sum(-1), move, abs(assigned).sum(-1))
    gate(paired.sum(-1), np.diff(t, axis=0), abs(paired).sum(-1))
    return raw, move, paired, assigned


def native(n, c, faces):
    """Transform at boundaries and faces, with surface mass heat booked once."""
    h = n.h.values
    t = n.T.values - c
    content = n.C.values - c * RHO_CP * h
    dt = n.seconds.values
    gate(content, RHO_CP * h * t, RHO_CP * h * (abs(n.T.values) + abs(c)))
    gate(
        np.diff(content / RHO_CP, axis=0),
        midpoint(h) * np.diff(t, axis=0) + midpoint(t) * np.diff(h, axis=0),
        abs(content[:-1] / RHO_CP) + abs(content[1:] / RHO_CP),
    )
    heat = np.stack([n[k].values for k in HEAT], -1)
    vol = np.zeros_like(heat)
    vol[..., 0] = n.lateral_volume.values
    vol[..., 1] = n.vertical_volume.values - n.volume_top.values
    vol[..., 5] = n.volume_top.values
    heat[..., 0:2] = faces
    heat[..., 5] -= RHO_CP * c * vol[..., 5]
    heat[..., 7] = np.diff(content, axis=0) / dt[:, None] - heat[..., :7].sum(-1)
    vol[..., 7] = np.diff(h, axis=0) / dt[:, None] - vol[..., :7].sum(-1)
    gate(vol[..., 7], n.volume_residual.values, 1)
    gate(
        heat[..., 7],
        n.heat_residual.values - c * RHO_CP * vol[..., 7],
        abs(heat).sum(-1),
    )
    raw, move, paired, assigned = temperature_terms(t, h, dt, heat, vol)
    # Archived vertical includes top. Transfer it to the surface exactly once.
    top = n.adv_top.values / RHO_CP * dt[:, None] / midpoint(h)
    paired[..., 1] -= top
    paired[..., 5] += top
    return dict(
        state=t,
        content=content,
        heat=heat,
        volume=vol,
        assigned=assigned,
        raw=np.concatenate([raw, move[..., None]], -1),
        paired=paired,
    )


def fit(state, inc, dt, idx, equal=False):
    x, j, *_ = anomalies(state, inc, dt, idx, equal)
    gate(np.diff(x, axis=0), j.sum(-1), abs(j).sum(-1))
    return x, j


def groups(j, b):
    if b:
        return j[..., :4].sum(-1), j[..., 4:6].sum(-1), j[..., 6:]
    return j[..., :5].sum(-1), j[..., 5:7].sum(-1), j[..., 7:]


def metrics(x, j, w, dt, idx, b=False, detail=False):
    """Use original interval pairs, even for duplicated or discontinuous years."""
    start = x[:-1][idx]
    mid = midpoint(x)[idx]
    z = j[idx]
    o, s, cor = groups(z, b)
    days = dt[idx, None] / 86400

    def mean(a):
        return float(w @ a.mean(0))

    def ratio(a, d):
        return a / d if d > 1e-18 else np.nan

    den = mean(days * mid**2)
    ini = mean(days * (start - start.mean(0)) ** 2)
    work = mid[..., None] * cor
    bound = abs(work).sum(-1)
    first = (idx % 12 == 0)[:, None]
    initial = (idx == 0)[:, None]
    dx = x[1:][idx] - start
    gate(mid * z.sum(-1), np.diff(x * x / 2, axis=0)[idx], abs(mid) * abs(z).sum(-1))
    result = dict(
        exposure=den,
        initial_exposure=ini,
        bound=mean(bound),
        bound_rate=ratio(mean(bound), den),
        correction=mean(work.sum(-1)),
        feb=mean(first * bound),
        initial=mean(initial * bound),
        feb_signed=mean(first * work.sum(-1)),
        initial_signed=mean(initial * work.sum(-1)),
        interaction=w @ cov(o, s),
        increment=w @ dx.var(0),
        state=w @ x[1:][idx].var(0),
    )
    result["rest"] = result["bound"] - result["feb"]
    result["twice_cov_fraction"] = ratio(2 * result["interaction"], result["increment"])
    for name, v in [("ocean", o), ("surface", s)]:
        a = mid * v
        result[name + "_rms"] = np.sqrt(mean(v * v))
        for key, p in [
            ("positive", np.maximum(a, 0)),
            ("negative", np.minimum(a, 0)),
            ("net", a),
        ]:
            result[name + "_" + key] = mean(p)
            result[name + "_" + key + "_rate"] = ratio(mean(p), den)
        result[name + "_start"] = w @ cov(start, v)
        result[name + "_slope"] = ratio(result[name + "_start"], ini)
    if detail:
        centred = z - z.mean(0)
        matrix = np.einsum("tcp,tcq,c->pq", centred, centred, w) / len(idx)
        gate(matrix.sum(), result["increment"], abs(matrix).sum())
        gate(matrix.sum(1), w @ cov(z, dx[..., None]), abs(matrix).sum(1))
        result["matrix"] = matrix
    return result


def differences(e, b):
    diff = {k: e[k] - b[k] for k in e if k != "matrix"}
    for key in [
        "ocean_positive",
        "ocean_negative",
        "ocean_net",
        "surface_positive",
        "surface_negative",
        "surface_net",
    ]:
        for suffix in ["", "_rate"]:
            bound = "bound" + suffix
            diff["margin_" + key + suffix] = diff[key + suffix] - e[bound] - b[bound]
    return diff


def samples():
    counts = [block_counts(i) for i in [1, 2]]
    for years in sorted(set(counts[0]) | set(counts[1])):
        yield indices(years), counts[0][years], counts[1][years]
