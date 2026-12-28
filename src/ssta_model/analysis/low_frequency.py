"""Finite monthly records. Time last; never concatenate members or missing dates."""

import numpy as np
from scipy.signal import lfilter
from scipy.signal.windows import dpss, hann

from .ecco_statistics import gate

BANDS = {
    "fast": (1, 6),
    "inter": (1 / 7, 1),
    "slow": (0, 1 / 7),
    "one3": (1 / 3, 1),
    "three7": (1 / 7, 1 / 3),
    "seven15": (1 / 15, 1 / 7),
    "fifteen30": (1 / 30, 1 / 15),
    "thirty": (0, 1 / 30),
}


def dates(labels):
    t = np.asarray(labels).astype("datetime64[M]").astype(int)
    if not np.all(np.diff(t) == 1):
        raise ValueError("non-contiguous monthly history")


def bins(n):
    k = np.arange(n // 2 + 1)
    f = 12 * k / n
    masks = {key: (f > lo) & (f <= hi) for key, (lo, hi) in BANDS.items()}
    masks["inter"] = (84 * k >= n) & (12 * k <= n)
    masks["three7"] = (84 * k >= n) & (36 * k <= n)
    masks["slow"] = (k > 0) & (84 * k < n)
    masks["seven15"] = (180 * k > n) & (84 * k < n)
    return f, masks


def residual(x, fit):
    """Project the last axis; joint uses the trend residualized on phase."""
    y = x - x.mean(-1, keepdims=True)
    t = np.arange(x.shape[-1], dtype=float) / 12
    t -= t.mean()
    if fit == "harmonic":
        q = np.linalg.qr(
            np.stack([np.ones_like(t), np.sin(2 * np.pi * t), np.cos(2 * np.pi * t)], 1)
        )[0]
        return y - (y @ q) @ q.T
    if fit in ("calendar", "joint", "sequential"):
        for j in range(12):
            z = y[..., j::12]
            z -= z.mean(-1, keepdims=True)
            if fit == "joint":
                t[j::12] -= t[j::12].mean()
    if fit in ("linear", "joint", "sequential"):
        y -= (y @ t / (t @ t))[..., None] * t
    elif fit not in ("mean", "calendar"):
        raise ValueError(fit)
    return y


def transform(x):
    """Complex amplitudes whose squared moduli sum to the mean square."""
    n = x.shape[-1]
    m = np.full(n // 2 + 1, 2.0)
    m[0] = 1
    if not n % 2:
        m[-1] = 1
    return np.fft.rfft(x, axis=-1) * (np.sqrt(m) / n)


def spectrum(x, w, method="box"):
    """Local, regional and departure bin masses; input is already projected."""
    n = x.shape[-1]
    tapers = {
        "box": lambda: [np.ones(n)],
        "hann": lambda: [hann(n, sym=False)],
        "dpss": lambda: dpss(n, 2, 3),
    }[method]()
    p = 0
    for h in tapers:
        z = x * (h / np.sqrt(np.mean(h * h)))
        u = transform(z)
        r = w @ u
        v = np.stack([w @ (abs(u) ** 2), abs(r) ** 2, w @ (abs(u - r) ** 2)])
        gate(v[0], v[1] + v[2], v[0])
        gate(v[0].sum(), w @ (z * z).mean(1), v[0].sum())
        p = p + v / len(tapers)
    return p


def ratio(a, b):
    return np.divide(
        a,
        b,
        out=np.full(np.broadcast_shapes(np.shape(a), np.shape(b)), np.nan),
        where=abs(np.asarray(b)) > 1e-16,
    )


def acf(x, k):
    a = x[..., :-k]
    b = x[..., k:]
    a = a - a.mean(-1, keepdims=True)
    b = b - b.mean(-1, keepdims=True)
    return ratio((a * b).mean(-1), np.sqrt((a * a).mean(-1) * (b * b).mean(-1)))


def persistence(x, w, maximum=36):
    """Pairwise Pearson correlations and truncated sums, never wrap a lag."""
    r = w @ x

    def pooled(z):
        g = (z.T * w) @ z
        out = []
        for k in range(1, min(maximum, len(g) - 24) + 1):
            a = g[:-k, :-k]
            b = g[k:, k:]
            c = g[:-k, k:]

            def ss(h):
                return np.trace(h) - h.sum() / len(h)

            out.append(float(ratio(ss(c), np.sqrt(max(0, ss(a) * ss(b))))))
        return np.array(out)

    result = {}
    for key, z in [
        ("pooled", x),
        ("region", r[None, :]),
        ("departure", x - r),
    ]:
        v = (
            pooled(z)
            if key != "region"
            else np.array([acf(r, k) for k in range(1, min(maximum, len(r) - 24) + 1)])
        )
        for k in [1, 3, 6, 12, 24, 36]:
            if k <= len(v):
                result[key + str(k)] = v[k - 1]
                if k >= 6:
                    result[key + "_iat" + str(k)] = 1 + 2 * v[:k].sum()
                if key == "pooled":
                    u = acf(x, k)
                    ok = np.isfinite(u)
                    result["local" + str(k)] = float(ratio(w[ok] @ u[ok], w[ok].sum()))
                    result["pairs" + str(k)] = len(r) - k
                    result["valid_area" + str(k)] = w[ok].sum()
    return result


def ar(rng, shape, phi):
    z = rng.standard_normal(shape)
    z[..., 1:] *= np.sqrt(1 - phi**2)
    return lfilter([1], [1, -phi], z, axis=-1)


def population(phi):
    def cdf(f):
        return (
            2
            / np.pi
            * np.arctan2(
                (1 + phi) * np.sin(np.pi * f / 12), (1 - phi) * np.cos(np.pi * f / 12)
            )
        )

    return {k: cdf(b) - cdf(a) for k, (a, b) in BANDS.items()}
