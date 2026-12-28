"""Offline lag identification with explicit support and training calendars."""

import numpy as np

from .atmosphere_targets import CP, GAMMA
from .pressure_span import ALL, FOLD


def split(i):
    test = ALL[FOLD == i]
    return ALL[(ALL < test[0] - 3) | (ALL > test[-1] + 3)], test


def anomaly(x, train, trend=False):
    """Residualize time against the same month dummies as the field."""
    y = np.array(x, float, copy=True)
    t = np.arange(len(y), dtype=float)
    for m in range(12):
        ids = train[train % 12 == m]
        if not len(ids):
            raise ValueError("incomplete training calendar")
        y[m::12] -= x[ids].mean(0)
        t[m::12] -= t[ids].mean()
    if trend:
        y -= np.outer(t, t[train] @ y[train] / (t[train] @ t[train]))
    return y


def responses(train):
    return train[3:][train[3:] - train[:-3] == 3]


def divide(a, b, floor=1e-14):
    return np.divide(
        a, b, out=np.full_like(a, np.nan, dtype=float), where=abs(b) > floor
    )


def lagged(s, q, train, diagnostic=False, season=None):
    """Rows: lagged SST variance, D, numerator, r, signed gamma, reliable."""
    ids = responses(train)
    if season is not None:
        ids = ids[np.isin(ids % 12, season)]
    out = []
    sd = s[train].std(0, ddof=1)
    for k in [1, 2, 3, 0, -1] if diagnostic else [1, 2, 3]:
        use = ids if k >= 0 else ids[np.isin(ids + 1, train)]
        if len(use) < 2:
            raise ValueError("too few pairs")

        def center(v):
            return v - v.mean(0)

        a, b, c = center(s[use - k]), center(s[use]), center(q[use])

        def cov(x, y):
            return np.einsum("ij,ij->j", x, y) / (len(x) - 1)

        v, d, n = cov(a, a), cov(a, b), cov(a, c)
        r = divide(d, np.sqrt(v * cov(b, b)))
        g = divide(-n, d)
        ok = (sd >= 0.1) & (d > 1e-14) & (r >= 0.2) & np.isfinite(g)
        out.append(np.array([v, d, n, r, g, ok]))
    return np.array(out)


def select(z, mask):
    return mask & z[:3, 5].astype(bool).all(0)


def summary(z, area, ok):
    v, d, n, r, g, _ = z
    use = ok & np.isfinite(g)
    pos = use & (g > 0)
    w = area[use]

    def avg(a):
        return float(np.average(a[use], weights=w)) if w.size else None

    def quant(a):
        return np.percentile(a[use], [5, 50, 95]) if w.size else [None] * 3

    lo, med, hi = quant(g)
    dl, dm, dh = quant(d)
    return dict(
        cells=int(use.sum()),
        area=w.sum(),
        positive_area=area[pos].sum(),
        negative_area=area[use & (g < 0)].sum(),
        signed=avg(g),
        positive=np.average(g[pos], weights=area[pos]) if pos.any() else None,
        ratio=-avg(n) / avg(d) if w.size and abs(avg(d)) > 1e-14 else None,
        p05=lo,
        median=med,
        p95=hi,
        variance=avg(v),
        den=avg(d),
        numerator=avg(n),
        r=avg(r),
        d05=dl,
        d50=dm,
        d95=dh,
    )


def adjustment(x, q, s, train, gamma):
    from .atmosphere_skill import fit

    b = fit(x, q, train)
    c = fit(x, s, train)
    direct = fit(x, q + gamma * s, train)
    np.testing.assert_allclose(direct, b + gamma * c, rtol=1e-9, atol=1e-10)
    return x @ b, x @ c


def coarse(h, t, w):
    w = w / w.sum()
    mean = h @ w
    return -GAMMA * ((h * t) @ w / mean - t @ w), -GAMMA * (
        (h - mean) * (t - t @ w)
    ) @ w / mean


def slab(h, tau, width, lag):
    """Time unit days. Endpoint here means previous SST endpoint vs averaged S,Q."""
    a, b = 1 / tau, 86400 * GAMMA / (CP * h)

    def average(rate):
        return -np.expm1(-rate * width) / (rate * width)

    def response(n):
        def g(r):
            return np.exp(-r * (lag - int(n > 0)) * width) * average(r) ** n

        if abs(a - b) < 1e-7 * a:
            r = (a + b) / 2
            derivative = -(lag - int(n > 0)) * width + n * (
                width / np.expm1(r * width) - 1 / r
            )
            cov = g(r) * (1 - r * derivative)
        else:
            cov = (a * g(b) - b * g(a)) / (a - b)
        return GAMMA * (1 - g(a) / cov)

    x = width / tau
    r = (
        (-np.expm1(-x)) ** 2 / (2 * (x + np.expm1(-x)))
        if x > 1e-5
        else 1 - 2 * x / 3 + 5 * x * x / 18
    )
    return dict(
        instant=response(0),
        endpoint=response(1),
        box=response(2),
        r_instant=np.exp(-x),
        r_box=r,
        dc=1 + 2 * r / (-np.expm1(-x)),
        ar_dc=(1 + r) / (1 - r),
    )


def transfer(h, freq):
    u = GAMMA * 86400 * 365.25 / (12 * CP * h)
    angle = 2 * np.pi * freq / 12
    delay = np.exp(-1j * angle)
    end = -np.expm1(-u) / (1 - np.exp(-u) * delay)
    mean = 1 + (-np.expm1(-u) / u) * (delay * end - 1)
    continuous = u / (u + 1j * angle)
    return np.array([continuous, end, mean]) / GAMMA


def pair(s, t, w):
    """Area-weighted local time moments and local regressions, not pooled fits."""
    w = w / w.sum()
    a, b = s - s.mean(0), t - t.mean(0)
    v, u, c = (a * a).mean(0), (b * b).mean(0), (a * b).mean(0)
    return dict(
        S=v @ w,
        theta=u @ w,
        ratio=(v @ w) / (u @ w),
        correlation=divide(c, np.sqrt(v * u)) @ w,
        slope=divide(c, u) @ w,
        rms=np.sqrt(((s - t) ** 2).mean(0) @ w),
    )


def source(raw, change, ek, w):
    w = w / w.sum()

    def cov(x, y):
        return ((x - x.mean(0)) * (y - y.mean(0))).mean(0) @ w

    def var(x):
        return cov(x, x)

    def memory(x):
        return cov(x[:-1], x[1:]) / np.sqrt(var(x[:-1]) * var(x[1:]))

    v, u, c = var(raw), var(change), cov(raw, change)
    adjusted = raw + change
    np.testing.assert_allclose(var(adjusted), v + u + 2 * c, rtol=1e-9, atol=1e-10)
    return dict(
        raw=v,
        adjusted=var(adjusted),
        delta=u,
        cross=c,
        ek=var(ek),
        raw_ek=cov(raw, ek),
        delta_ek=cov(change, ek),
        combined=var(raw + ek),
        combined_adj=var(adjusted + ek),
        lag_raw=memory(raw),
        lag_adj=memory(adjusted),
    )


def exchange(target, raw, projected, s, gamma, t=None):
    change = gamma * projected
    rows = dict(raw=raw, restore_s=raw + change - gamma * s)
    if t is not None:
        rows.update(current_t=raw - gamma * t, restore_t=raw + change - gamma * t)
    return {k: ((x - target) ** 2).mean(0) for k, x in rows.items()}
