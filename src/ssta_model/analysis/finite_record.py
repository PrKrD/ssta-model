"""Finite-record diagnostics. Time first, fixed physical area, no synthetic joins."""

from itertools import product

import numpy as np
from scipy.optimize import linear_sum_assignment

from .ecco_statistics import gate


def calendar(n, train=None):
    """Residual maker; train may repeat labels or omit whole years."""
    eye = np.eye(n)
    idx = np.arange(n) if train is None else np.asarray(train)
    if not np.all(np.bincount(idx % 12, minlength=12)):
        raise ValueError("unobserved phase")
    return (
        eye
        - np.stack([eye[idx[idx % 12 == m]].mean(0) for m in range(12)])[
            np.arange(n) % 12
        ]
    )


def ordered(n, width, starts=None):
    if starts is None:
        starts = np.array(list(product(range(n), repeat=(n + width - 1) // width)))
    return ((starts[..., None] + np.arange(width)) % n).reshape(len(starts), -1)[:, :n]


def design(width):
    raw = ordered(5, width)
    counts = (raw[..., None] == np.arange(5)).sum(1)
    vectors, mult = np.unique(counts, axis=0, return_counts=True)
    return raw, vectors, mult


def quadratic(p):
    """diag(p)-pp' for each population variance of empirical phase measures."""
    return p[:, :, None] * (np.eye(p.shape[1]) - p[:, None, :])


def year_gram(x, w):
    a = x.reshape(-1, 12, len(w)) * np.sqrt(w)
    return a.reshape(len(a), -1) @ a.reshape(len(a), -1).T / 12


def corr(x, y):
    a = x - x.mean(0)
    b = y - y.mean(0)
    den = np.sqrt((a * a).mean(0) * (b * b).mean(0))
    return np.divide(
        (a * b).mean(0), den, out=np.full_like(den, np.nan), where=den > 1e-16
    )


def pair_indices(index, lag, n, both):
    i = index[index + lag < n]
    if both:
        i = i[np.isin(i + lag, index)]
    return i, i + lag


def ess(x, k):
    """Conditional Bartlett long-run variance using biased autocovariances."""
    y = x - x.mean()
    n = len(x)
    v = y @ y / n
    lr = v + 2 * sum((1 - j / (k + 1)) * (y[j:] @ y[:-j]) / n for j in range(1, k + 1))
    return n * v / lr if min(v, lr) > 1e-16 else np.nan


def basis(x, w, k=10):
    """Orthonormal rows in sqrt-area coordinates; unstandardized covariance."""
    z = (x - x.mean(0)) * np.sqrt(w)
    lam, u = np.linalg.eigh(z @ z.T / len(z))
    lam = lam[::-1]
    rank = min(k, int((lam > max(1e-14, lam[0] * 1e-11)).sum()))
    directions = (u[:, ::-1][:, :rank].T @ z) / np.sqrt(len(z) * lam[:rank, None])
    if rank:
        gate(directions @ directions.T, np.eye(rank), 1)
    return directions, lam[:rank], lam.sum()


def compare(u, v, w):
    if not len(u) or u.shape != v.shape:
        raise ValueError("common nonzero rank required")
    s = np.linalg.svd(u @ v.T, compute_uv=False).clip(0, 1)

    def centred(a):
        b = a - (a @ np.sqrt(w))[:, None] * np.sqrt(w)
        d = np.linalg.norm(b, axis=1)
        if min(d) < 1e-12:
            raise ValueError("constant spatial pattern")
        return b / d[:, None]

    r = abs(centred(u) @ centred(v).T)
    i, j = linear_sum_assignment(-r)
    return dict(
        matched=r[i, j].mean(),
        ordered=np.diag(r).mean(),
        overlap=np.mean(s * s),
        distance=np.sqrt(np.sum(1 - s * s)),
        angles=np.degrees(np.arccos(s)),
        canonical=s * s,
    )


def project(x, w, u):
    z = x * np.sqrt(w)
    scores = z @ u.T
    total = (z * z).sum(1).mean()
    capture = (scores * scores).sum(1).mean()
    return (
        capture,
        np.sqrt(max(total - capture, 0)),
        capture / total if total > 1e-16 else np.nan,
    )


def ar(rng, n, phi, size):
    # Stationary, unit marginal variance. Last axis is time.
    x = rng.normal(size=(*size, n))
    x[..., 1:] *= np.sqrt(1 - phi**2)
    for i in range(1, n):
        x[..., i] += phi * x[..., i - 1]
    return x
