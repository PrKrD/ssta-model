"""Fixed-state donor diagnostics. Daily rates; never advances a state."""

import numpy as np


def same(a, b):
    np.testing.assert_allclose(a, b, rtol=1e-10, atol=1e-13, equal_nan=False)


def ratio(x, y):
    return x / y if y > 1e-16 else np.nan


def clocks(k, h, gamma):
    atm = 86400 * gamma / (1025 * 3990 * h)
    tau = np.divide(1.0, k, out=np.full_like(k, np.inf, dtype=float), where=k > 0)
    return tau, 1 / atm, k / atm, 1 / (atm + k)


def coverage(up, covered):
    if np.any((covered < 0) | (covered > up * (1 + 1e-10))):
        raise ValueError("invalid covered transport")
    return np.select(
        [up == 0, covered == 0, covered >= up * (1 - 1e-10)],
        ["none", "absent", "full"],
        default="partial",
    )


def overlap(w, v):
    same(w.sum(0), 1)
    same(v.sum(0), 1)
    return dict(
        shared=((w > 0) & (v > 0)).sum(0),
        cosine=(w * v).sum(0) / np.sqrt((w * w).sum(0) * (v * v).sum(0)),
        layer_mass=(w * (v > 0)).sum(0),
        white_cov=(w * v).sum(0),
        white_contrast=((w - v) ** 2).sum(0),
    )


def lag(x, y, w, clock, n):
    if n < 0:
        return lag(y, x, w, clock, -n)
    i = np.arange(len(clock) - n)
    i = i[clock[i + n] - clock[i] == n]
    if len(i) < 2:
        return len(i), np.nan, np.nan
    a = x[i]
    b = y[i + n]
    a -= a.mean(0)
    b -= b.mean(0)

    def mean(z):
        return z.mean(0) @ (w / w.sum())

    c = mean(a * b)
    return len(i), c, ratio(c, np.sqrt(mean(a * a) * mean(b * b)))


def exchange(t, b, k, d, w):
    if not (
        np.isfinite(t).all()
        and np.isfinite(b).all()
        and np.isfinite(k).all()
        and (k >= 0).all()
        and (w > 0).all()
        and (d > 0).all()
    ):
        raise ValueError("incomplete support")
    p = d / d.sum()
    a = w / w.sum()

    def avg(x):
        return (p @ x) @ a

    def cov(x, y):
        return avg(x * y) - avg(x) * avg(y)

    def local(x, y):
        return avg(x * y) - ((p @ x) * (p @ y)) @ a

    z = -t * k
    u = b * k
    e = (b - t) * k
    same(e, z + u)
    same(cov(e, e), cov(z, z) + cov(u, u) + 2 * cov(z, u))
    same(cov(t, e), cov(t, z) + cov(t, u))
    same(avg(t * e), avg(t * z) + avg(t * u))
    vt, vb, c = local(t, t), local(b, b), local(t, b)
    return dict(
        receiver=vt,
        donor_variance=vb,
        covTB=c,
        corr=ratio(c, np.sqrt(max(0, vt * vb))),
        slope=ratio(c, vt),
        variance_ratio=ratio(vb, vt),
        T_rms=np.sqrt(avg(t * t)),
        B_rms=np.sqrt(avg(b * b)),
        rms0=np.sqrt(avg(z * z)),
        rmsB=np.sqrt(avg(e * e)),
        source=np.sqrt(avg(u * u)),
        var0=cov(z, z),
        varB=cov(e, e),
        var_source=cov(u, u),
        cross=cov(z, u),
        cov0=cov(t, z),
        covB=cov(t, e),
        cov_source=cov(t, u),
        work0=avg(t * z),
        workB=avg(t * e),
        gain=avg(t * u),
        reinforce=avg(t * e > 0),
        damp=avg(t * e < 0),
        effective=ratio(-local(t, e), vt),
        lag1=lag(e, e, w, np.arange(len(t)), 1)[2],
    )


def calendar_product(k, c):
    def climate(x):
        return np.tile(x.reshape(-1, 12, x.shape[1]).mean(0), (len(x) // 12, 1))

    m, h = climate(k), climate(c)
    z = (k - m) * (c - h)
    parts = [m * (c - h), (k - m) * h, z - climate(z)]
    same(sum(parts), k * c - climate(k * c))
    return parts


def bands(x, y, w):
    n = len(x)
    f = np.fft.rfftfreq(n, 1 / 12)

    def fft(a):
        return np.fft.rfft(a - a.mean(0), axis=0) / n

    q = (fft(x).conj() * fft(y)).real @ (w / w.sum())
    q[1 : (-1 if n % 2 == 0 else None)] *= 2
    same(q.sum(), np.mean((x - x.mean(0)) * (y - y.mean(0)), axis=0) @ (w / w.sum()))
    return {
        k: q[i].sum()
        for k, i in [
            ("fast", f > 1),
            ("middle", (f >= 1 / 7) & (f <= 1)),
            ("slow", (f > 0) & (f < 1 / 7)),
        ]
        if i.any()
    }


def change(x, y, w):
    def cov(a, b):
        return ((a - a.mean(0)) * (b - b.mean(0))).mean(0) @ (w / w.sum())

    delta = y - x
    same(cov(y, y) - cov(x, x), cov(delta, delta) + 2 * cov(x, delta))
    return cov(delta, delta), cov(x, delta)


def transfer(r, k, omega, forcing, donor):
    return (forcing + k * donor) / (r + k + 1j * omega)
