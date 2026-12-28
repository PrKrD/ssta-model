"""Offline sampling controls; rates in K/day, physical weights supplied by caller."""

import numpy as np
from scipy.sparse import csr_matrix


def moments(y, t, d, w):
    if not np.isfinite([y, t]).all() or min(d) <= 0 or min(w) <= 0:
        raise ValueError("fixed finite support required")
    p = d / d.sum()
    a = w / w.sum()
    m = p @ y
    n = p @ t

    def inner(x, z):
        return (p @ (x * z)) @ a

    yy, tt = y - m, t - n
    v, u, c = inner(yy, yy), inner(tt, tt), inner(yy, tt)
    b = c / u if u > 1e-16 else np.nan
    if u > 1e-16:
        np.testing.assert_allclose(
            b, 1 + inner(yy - tt, tt) / u, rtol=1e-10, atol=1e-10
        )
    cov = inner(y, t) - (m @ a) * (n @ a)
    vt = inner(t, t) - (n @ a) ** 2
    vy = inner(y, y) - (m @ a) ** 2
    return dict(
        samples=len(d),
        boxes=len(a),
        required=m @ a,
        evaluated=n @ a,
        varY=v,
        varT=u,
        cov=c,
        b=b,
        corr=c / np.sqrt(u * v) if min(u, v) > 1e-16 else np.nan,
        amplitude=np.sqrt(v / u) if u > 1e-16 else np.nan,
        varR=inner(yy - tt, yy - tt),
        centred=np.sqrt(inner(yy - tt, yy - tt)),
        rms=np.sqrt(inner(y - t, y - t)),
        pooled_b=cov / vt if vt > 1e-16 else np.nan,
        pooled_r=cov / np.sqrt(vt * vy) if min(vt, vy) > 1e-16 else np.nan,
        origin=inner(y, t) / inner(t, t) if inner(t, t) > 1e-16 else np.nan,
        compensation=c - u,
        minimum=abs(c - u) / np.sqrt(u) if u > 1e-16 else np.nan,
    )


def boxes(labels, eligible, n, weight):
    ids = np.flatnonzero(
        eligible
        & (np.bincount(labels, weights=eligible.astype(float))[labels] == n * n)
        & (np.bincount(labels)[labels] == n * n)
    )
    _, i = np.unique(labels[ids], return_inverse=True)
    total = np.bincount(i, weights=weight[ids])
    op = csr_matrix((weight[ids] / total[i], (i, ids)), shape=(len(total), len(labels)))
    np.testing.assert_allclose(
        total @ op, weight * np.isin(np.arange(len(weight)), ids), rtol=1e-12
    )
    return ids, op, total


def crossing(u, v, latitude, n, days):
    dy = np.pi * 6371000 / 180 * n
    return np.hypot(u / np.cos(np.deg2rad(latitude)), v) * days * 86400 / dy


def integrate(x, d, n):
    if not np.isfinite(d).all() or min(d) <= 0 or not 1 <= n <= len(d):
        raise ValueError("invalid clock")
    dt = np.convolve(d, np.ones(n), "valid")
    total = sum(x[i : i + len(dt)] * d[i : i + len(dt), None] for i in range(n))
    return total / dt[:, None], dt


def pairs(clock, lag, radius=2):
    if abs(lag) > radius:
        raise ValueError("lag outside common window")
    i = np.arange(radius, len(clock) - radius)
    i = (
        i[clock[i + radius] - clock[i - radius] == 2 * radius]
        if np.all(np.diff(clock) >= 1)
        else np.array([], int)
    )
    return i, i + lag


def spectrum(y, t, w, n=35):
    """Equal-index cycles per sample; power per bin, positive angle leads in T."""
    k = len(y) // n
    if k < 3:
        raise ValueError("too few segments")

    def fft(x):
        z = x[: k * n].reshape(k, n, -1)
        return np.fft.rfft(z - z.mean(1, keepdims=True), axis=1) / n

    u, v = fft(y), fft(t)
    f = np.full(u.shape[1], 2.0)
    f[0] = 1
    if n % 2 == 0:
        f[-1] = 1

    def cross(a, b):
        return ((a.conj() * b).mean(0) @ (w / w.sum())) * f

    c = cross(u, v)
    a, b = cross(u, u).real, cross(v, v).real
    return np.column_stack(
        (
            np.fft.rfftfreq(n) * 12,
            a,
            b,
            c.real,
            c.imag,
            np.angle(c),
            np.divide(
                abs(c) ** 2,
                a * b,
                out=np.full_like(a, np.nan),
                where=(a > 1e-16) & (b > 1e-16),
            ),
        )
    )[1:]


def wave(speed, km, days, left=0, right=0):
    """Unit wave at interval centre; widths and interval in days."""
    if days <= 0:
        raise ValueError("positive interval required")
    omega = 2 * np.pi * speed * 86.4 / km
    z = omega * days / 2
    p = np.arange(128) * 2 * np.pi / 128
    a, b = np.sinc(omega * np.array([left, right]) / (2 * np.pi))
    delta = (a + b) * np.sin(p) * np.sin(z) / days + (b - a) * np.cos(p) * np.cos(
        z
    ) / days
    direct = (b * np.cos(p - z) - a * np.cos(p + z)) / days
    trap = omega * (a * np.sin(p + z) + b * np.sin(p - z)) / 2
    np.testing.assert_allclose(delta, direct, atol=1e-12)

    def project(x):
        return (
            direct @ x / (x @ x)
            if np.linalg.norm(x) > 8 * abs(omega) * 1e-12
            else np.nan
        )

    result = project(trap)
    if left == right and np.isfinite(result):
        np.testing.assert_allclose(
            result, np.sinc(z / np.pi) / np.cos(z), rtol=1e-9, atol=1e-11
        )
    return dict(
        first=project(omega * a * np.sin(p + z)),
        last=project(omega * b * np.sin(p - z)),
        integral_error=np.max(abs(delta - direct)),
        chi=z / np.pi,
        left_gain=a,
        right_gain=b,
        trap=result,
        mid=project(omega * np.sin(p)),
        exact=project(omega * np.sin(p) * np.sinc(z / np.pi)),
        increment=np.linalg.norm(direct) / 8,
        endpoint=np.linalg.norm(trap) / 8,
        status="stationary"
        if not omega
        else "kernel zero"
        if max(abs(a), abs(b)) <= 1e-12
        else "trap zero"
        if not np.isfinite(result)
        else "increment zero"
        if np.linalg.norm(direct) <= 8 * omega * 1e-12
        else "regular",
    )


def paired(flux, face, theta, donor):
    d = sum(flux)
    conservative = -np.dot(flux, face) + max(d, 0) * donor + min(d, 0) * theta
    gradient = -np.dot(flux, face - theta) + max(d, 0) * (donor - theta)
    np.testing.assert_allclose(conservative, gradient, rtol=1e-10, atol=1e-10)
    return gradient
