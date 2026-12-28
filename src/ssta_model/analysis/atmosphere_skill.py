"""A05 blocked response assessment and support-preserving reductions."""

import numpy as np
from scipy import fft

from . import spatial_temporal as st
from .forcing_representation import calendar_transform
from .pressure_span import ALL, FOLD, MONTH, K, check


def ratio(x, y):
    return x / y if y >= 1e-12 else None


def fit(x, y, train):
    if not np.isfinite(y).all():
        raise ValueError("Missing target")
    check(
        x[train].T @ x[train] / (len(train) - 1), np.eye(x.shape[1]), atol=2e-11, rtol=0
    )
    return x[train].T @ y[train] / (len(train) - 1)


def blocked(y, designs):
    """One hemisphere. Keep error sums by cell; never FFT stitched test blocks."""
    for i, x in enumerate(designs):
        tr = ALL[FOLD != i]
        te = ALL[FOLD == i]
        c = calendar_transform(MONTH, tr)
        target = c @ y
        b = fit(x, target, tr)
        yt = target[te]
        norm = np.sum(target[tr] ** 2, axis=0)
        test = np.sum(yt**2, axis=0)
        for k in K:
            err = yt - x[te, :k] @ b[:k]
            pred = yt - err
            train = norm - (len(tr) - 1) * np.sum(b[:k] ** 2, axis=0)
            yield (
                i,
                k,
                np.stack(
                    [
                        norm,
                        train,
                        test,
                        np.sum(err**2, 0),
                        np.sum(pred**2, 0),
                        np.sum(pred * err, 0),
                    ]
                ),
            )


def spectrum(x):
    n = len(x)
    freq = fft.rfftfreq(n, 1 / 12)
    f = fft.rfft(x, axis=0) / n
    f[0] = 0
    power = abs(f) ** 2
    power[1 : (n + 1) // 2] *= 2
    check(power.sum(0), x.var(0), atol=1e-12, rtol=1e-10)
    return {
        k: power[b].sum(0)
        for k, b in [
            ("slow", (freq > 0) & (freq < 1 / 7)),
            ("inter", (freq >= 1 / 7) & (freq <= 1)),
            ("fast", freq > 1),
        ]
        if b.any()
    }


def skill(x, y, w):
    w = w / w.sum()
    s = x.var(0)
    v = y.var(0)
    r = (x - y).var(0)
    cov = np.mean((x - y) * y, 0) - (x - y).mean(0) * y.mean(0)
    check(s, v + r + 2 * cov, atol=1e-12, rtol=1e-10)
    return dict(
        target=s @ w,
        power=v @ w,
        residual=r @ w,
        cov=cov @ w,
        mse=np.mean((x - y) ** 2, 0) @ w,
    )


def describe(x, w, spectral):
    w = w / w.sum()
    local = x.var(0) @ w
    mu = x @ w
    regional = mu.var()
    inst = np.mean(x * x, 0) @ w - np.mean(mu * mu)
    check(local - regional, (x - mu[:, None]).var(0) @ w, atol=1e-12, rtol=1e-10)
    a = x - x.mean(0)
    out = dict(
        local=local,
        regional=regional,
        departure=local - regional,
        instant=inst,
        lag1=ratio((a[1:] * a[:-1]).mean(0) @ w, local),
    )
    if spectral:
        out.update({k: v @ w for k, v in spectrum(x).items()})
    return out


def hierarchy(x, w, labels, spectral):
    prev = {}
    for i, level in enumerate([1, 2, 4, 8, "mean"]):
        y, a = (x, w) if i == 0 else st.aggregate(x, w, labels[i])
        r = describe(y, a, spectral)
        if i:
            for key in ("local", "fast", "inter", "slow", "instant"):
                if key in r:
                    r["loss_" + key] = prev[key] - r[key]
            check(r["regional"], prev["regional"], atol=1e-12, rtol=1e-10)
        prev = r
        yield level, r


def channel_stats(y, a):
    """Rows are matched time x cell fields in order A,E."""
    w = a / a.sum()
    u, v = y
    av = u.var(0) @ w
    ev = v.var(0) @ w
    cov = ((u * v).mean(0) - u.mean(0) * v.mean(0)) @ w
    total = (u + v).var(0) @ w
    check(total, av + ev + 2 * cov, rtol=1e-10, atol=1e-12)
    return dict(A=av, E=ev, cov=cov, corr=ratio(cov, np.sqrt(av * ev)), total=total)


def gradients(x, area, lat, edges):
    i, j = edges.T
    result = {}
    for label, mask in [("east", lat[i] == lat[j]), ("north", lat[i] != lat[j])]:
        lft, rgt = i[mask], j[mask]
        if not len(lft):
            continue
        weight = area[lft] + area[rgt]
        d = (
            6371
            * np.deg2rad(1)
            * (np.cos(np.deg2rad(lat[lft])) if label == "east" else 1)
        )
        jump = np.mean((x[:, lft] - x[:, rgt]) ** 2, 0)
        result[label + "_increment"] = np.sqrt(np.average(jump, weights=weight))
        result[label + "_per100km"] = np.sqrt(
            np.average(jump * (100 / d) ** 2, weights=weight)
        )
    return result
