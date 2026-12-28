"""A06 conditional error geometry and same-support observation diagnostics."""

import numpy as np

from . import spatial_temporal as st
from .long_reference import bands


def alternatives(w, z, top):
    """Redistribute quadrature coefficients; never request a new endpoint."""
    shallow = w.copy()
    delta = np.where(w[1] > 0, top, 0)
    shallow[0] -= delta
    shallow[1] += delta
    coarse = w.copy()
    for k in range(1, len(w) - 1, 2):
        take = np.where(w[k + 1] > 0, w[k], 0)
        right = take * (z[k] - z[k - 1]) / (z[k + 1] - z[k - 1])
        coarse[k] -= take
        coarse[k - 1] += take - right
        coarse[k + 1] += right
    for v in (shallow, coarse):
        assert np.all(v >= -1e-14) and not np.any((w == 0) & (v != 0))
        np.testing.assert_allclose(v.sum(0), 1, atol=1e-12, rtol=0)
    return shallow, coarse


def ratio(a, b):
    return float(a / b) if b > 1e-12 else None


def required(o, m, c):
    """Moments of already transformed fields. No negative noise substitution."""
    if min(o, m) < -1e-12 or abs(c) > np.sqrt(max(0, o * m)) + 1e-12:
        raise ValueError("Inconsistent moments")
    o, m = max(o, 0), max(m, 0)
    gap = o - m
    so, sm = np.sqrt(o), np.sqrt(m)
    out = dict(
        obs=o,
        model=m,
        cross=c,
        retained=ratio(m, o),
        gap=gap,
        lower=abs(so - sm),
        upper=so + sm,
        rms=np.sqrt(max(0, o + m - 2 * c)),
        r=ratio(c, so * sm),
    )
    for k in (25, 50, 75, 100):
        if gap < 0:
            continue
        loss = gap * k / 100
        frac = ratio(loss, o)
        implied = ratio(c, np.sqrt(m * (o - loss)))
        out.update(
            {
                f"variance{k}": loss,
                f"sd{k}": np.sqrt(loss),
                f"fraction{k}": frac,
                f"sd_fraction{k}": None if frac is None else np.sqrt(frac),
                f"implied_r{k}": implied,
                f"feasible{k}": None if implied is None else abs(implied) <= 1 + 1e-12,
            }
        )
    return out


def energies(x, y, w, spectral=True):
    """Integrated one-sided cross spectrum per diagnostic."""

    def inner(a, b):
        return (a * b).mean(0) @ w

    result = {"all": np.array([inner(x, x), inner(y, y), inner(x, y)])}
    if spectral:
        n = len(x)
        f = np.fft.rfftfreq(n, 1 / 12)
        a, b = [np.fft.rfft(v, axis=0) / n for v in (x, y)]
        mult = np.ones(len(f))
        mult[1 : (n + 1) // 2] = 2
        power = (
            np.array([abs(a) ** 2 @ w, abs(b) ** 2 @ w, (a * b.conj()).real @ w]) * mult
        )
        for key, use in bands(f).items():
            if use.any():
                result[key] = power[:, use].sum(1)
        np.testing.assert_allclose(
            power[:, 1:].sum(1), result["all"], atol=2e-12, rtol=2e-12
        )
    return result


def scales(o, m, w, labels, spectral=True):
    """Nested projections. Differencing squares is valid only on common support."""
    x, y = [st.transform(v, "mean") for v in (o, m)]
    w = st.weights(w)
    data = {"local": energies(x, y, w, spectral)}
    for k, lab in zip(["2", "4", "8"], labels[1:4], strict=True):
        a, u = st.aggregate(x, w, lab)
        b, _ = st.aggregate(y, w, lab)
        data[k] = energies(a, b, u, spectral)
    data["regional"] = energies(
        (x @ w)[:, None], (y @ w)[:, None], np.ones(1), spectral
    )
    for k, lo, hi in [
        ("departure", "local", "regional"),
        ("1-2", "local", "2"),
        ("2-4", "2", "4"),
        ("1-4", "local", "4"),
        ("4-8", "4", "8"),
    ]:
        data[k] = {band: v - data[hi][band] for band, v in data[lo].items()}
    return data


def smooth(x):
    return (x[:-2] + x[1:-1] + x[2:]) / 3


def temporal_response(indices, calendar=False):
    """Columns are unit level-integrated errors at 180 original months."""
    ids = np.asarray(indices)
    if calendar:
        return st.transform(np.eye(len(ids)), "calendar")
    eye = np.eye(180)
    return st.transform(st.transform(eye, "calendar")[ids], "mean")


def noise_gain(op, labels, w):
    """Variance multipliers per unit iid-in-time fixed-layer input variance."""
    w = st.weights(w)
    spatial = {"local": 1.0, "regional": w @ w}
    for k, lab in zip(["2", "4", "8"], labels[1:4], strict=True):
        spatial[k] = np.sum(np.bincount(lab, w * w) / np.bincount(lab, w))
    for k, lo, hi in [
        ("departure", "local", "regional"),
        ("1-2", "local", "2"),
        ("2-4", "2", "4"),
        ("1-4", "local", "4"),
        ("4-8", "4", "8"),
    ]:
        spatial[k] = spatial[lo] - spatial[hi]
    time = energies(op, op, np.ones(op.shape[1]))
    for k, v in spatial.items():
        for band, u in time.items():
            yield dict(
                metric=k,
                band=band,
                independent=v * u[0],
                common=u[0] if k in ["local", "2", "4", "8", "regional"] else 0.0,
                persistent=0.0,
            )


def structure(x, lat, edges, w):
    """Straight connected runs only; mean of endpoint areas as pair weight."""
    x = st.transform(x, "mean")
    for axis in ["east", "north"]:
        pairs = edges[(lat[edges[:, 0]] == lat[edges[:, 1]]) == (axis == "east")]
        step = np.full(len(lat), -1)
        step[pairs[:, 0]] = pairs[:, 1]
        a = np.arange(len(lat))
        b = a.copy()
        for lag in range(1, 5):
            b = step[b]
            a, b = a[b >= 0], b[b >= 0]
            if not len(a) or lag == 3:
                continue
            u = st.weights(w[a] + w[b])
            km = np.full(len(a), 6371.229 * np.deg2rad(lag))
            if axis == "east":
                km *= np.cos(np.deg2rad(lat[a]))
            left, right = x[:, a], x[:, b]
            delta = ((left - right) ** 2).mean(0)
            yield dict(
                axis=axis,
                lag=lag,
                pairs=len(a),
                km=km @ u,
                structure=delta @ u,
                rms100km=np.sqrt((delta * (100 / km) ** 2) @ u),
                correlation=st.correlation(left, right, u),
            )
