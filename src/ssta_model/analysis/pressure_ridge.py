"""Blocked turbulent-only shrinkage on standardized pressure scores."""

import numpy as np
from scipy import fft

from .atmosphere_skill import fit
from .forcing_representation import calendar_transform
from .pressure_span import ALL, FOLD, MONTH, check, scores
from .spatial_temporal import aggregate

FAMILIES = ("M2", "M3", "M4", "M5")
CONTROLS = {
    "M0": (24, 24),
    "M1": (72, 72),
    "T24": (24, 72),
    "T36": (36, 72),
    "T48": (48, 72),
    "E24": (72, 24),
}
K = np.arange(1, 73)


def penalties(eig):
    if (
        len(eig) != 72
        or not np.isfinite(eig).all()
        or np.any(np.diff(eig) > 0)
        or eig[-1] <= 1e-12 * sum(eig)
    ):
        raise ValueError("Invalid training eigenvalues")
    return dict(
        M2=np.ones(72),
        M3=(K / 24) ** 2,
        M4=eig[23] / eig,
        M5=(np.maximum(K - 24, 0) / 48) ** 2,
    )


def factors(eig, method, strength):
    if strength < 0 or not np.isfinite(strength):
        raise ValueError("Invalid lambda")
    if method in CONTROLS:
        return np.array([K <= k for k in CONTROLS[method]], float)
    return np.array([1 / (1 + strength * penalties(eig)[method]), np.ones(72)])


def split(outer, inner=None):
    if outer == inner:
        raise ValueError("outer in tuning")
    tr = ALL[(FOLD != outer) & (FOLD != inner)]
    te = ALL[FOLD == (outer if inner is None else inner)]
    return tr, te


def model(g, y, tr, te):
    x, eig = scores(g, MONTH, tr, 72)
    c = calendar_transform(MONTH, tr)
    z = c @ y
    b = np.array([fit(x, t, tr) for t in z])
    return x, eig, b, z[:, te]


def select(errors):
    lo = min(errors.values())
    if not np.isfinite(list(errors.values())).all():
        raise ValueError("invalid objective")
    return min(
        (key for key, v in errors.items() if v <= lo + 1e-12),
        key=lambda k: (k[1], k[0]),
    )


def contrast(x, w, ids):
    q, _ = aggregate(x, w, ids)
    return x - q[:, ids]


def objectives(x, b, y, w, ids, s):
    """Within-4° errors; evaluate all shrinkage vectors via a quadratic."""
    a = contrast(b[0], w, ids)
    r = contrast(y.sum(0) - x @ b[1], w, ids)
    t = contrast(y.sum(0), w, ids)
    gram = (x.T @ x) * ((a * w) @ a.T)
    linear = ((x.T @ r) * a) @ w
    errs = (r * r).sum(0) @ w - 2 * (s @ linear) + ((s @ gram) * s).sum(1)
    for i in [0, len(s) // 2, -1]:
        direct = contrast(y.sum(0) - x @ (s[i, :, None] * b[0] + b[1]), w, ids)
        check(errs[i], (direct**2).sum(0) @ w, rtol=1e-10, atol=1e-12)
    return errs, (t * t).sum(0) @ w


def fast(x):
    z = fft.rfft(x, axis=0)
    z[fft.rfftfreq(len(x), 1 / 12) <= 1] = 0
    return fft.irfft(z, n=len(x), axis=0)


def ratio(a, b):
    return a / b if b > 1e-12 else np.nan


def moments(y, p, w):
    """Sums over months of area means. Residual sign: target minus predicted."""

    def dot(x, z):
        return (x * z).sum(0) @ w

    r = y - p
    return dict(
        target=dot(y, y),
        power=dot(p, p),
        error=dot(r, r),
        cross=dot(p, r),
        truth=y.sum(0) @ w,
        pred=p.sum(0) @ w,
    )


def summary(m, n):
    t, p, e, c, u, v = [
        m[k] / n for k in ("target", "power", "error", "cross", "truth", "pred")
    ]
    check(t, p + e + 2 * c, atol=1e-12, rtol=1e-10)
    if min(t, p, e) < -1e-12:
        raise ValueError("negative power")
    vt = t - u * u
    vp = p - v * v
    cov = p + c - u * v
    return dict(
        skill=1 - ratio(e, t),
        mse=e,
        bias=v - u,
        variance=vp,
        target_var=vt,
        error_var=e - (u - v) ** 2,
        covariance=c - v * (u - v),
        retention=ratio(vp, vt),
        sd_ratio=np.sqrt(max(ratio(vp, vt), 0)),
        correlation=ratio(cov, np.sqrt(max(vp * vt, 0))),
        slope=ratio(cov, vp),
    )


def pattern(y, p, w):
    a = y - (y @ w)[:, None]
    b = p - (p @ w)[:, None]
    d = np.sqrt(((a * a) @ w) * ((b * b) @ w))
    ok = d > 1e-12
    return ((a * b) @ w)[ok].dot(1 / d[ok]), int(ok.sum())


def metrics(y, p, w, labels, channel):
    """Additive block totals; both origins keep the original connected support."""
    yield channel, moments(y, p, w)
    if channel == "E":
        return
    yf, pf = fast(y), fast(p)
    yield channel + "_fast", moments(yf, pf, w)
    for shift, labs in enumerate(labels):
        prefix = channel + ("_shift" if shift else "")
        y4, p4 = contrast(y, w, labs[2]), contrast(p, w, labs[2])
        yield prefix + "_14", moments(y4, p4, w)
        yield prefix + "_fast14", moments(fast(y4), fast(p4), w)
        if channel == "sum":
            y2, p2 = contrast(y, w, labs[1]), contrast(p, w, labs[1])
            yield prefix + "_12", moments(y2, p2, w)
            yield prefix + "_24", moments(y4 - y2, p4 - p2, w)


def thermal_fields(y, depth, op, x, tr, te, scales):
    """Filter held tendencies at applied depths, then O01 project in chunks."""
    from .atmosphere_targets import thermal

    c = calendar_transform(MONTH, tr)
    out = np.zeros((1 + len(scales), len(te), op.shape[0]))
    for start in range(0, len(depth), 2048):
        sl = slice(start, start + 2048)
        m = op[:, sl].tocsr()
        if not m.nnz:
            continue
        z = c @ y[:, :, sl]
        b = x[tr].T @ z[:, tr] / (len(tr) - 1)

        def project(q):
            return (m @ thermal(q, depth[sl]).T).T

        out[0] += project(z[:, te].sum(0))
        for i, s in enumerate(scales, 1):
            out[i] += project(x[te] @ (b * s[:, :, None]).sum(0))
    return out
