"""Small deterministic closure and fold-safe averaging calculations."""

import numpy as np

from ssta_model.analysis.expanded_forcing import seasons


def local_groups(months, latitude, depth):
    season = (seasons(months)[:, None] + 2 * (np.asarray(latitude)[None] < 0)) % 4
    return season * 3 + np.digitize(depth, [50.0, 150.0])[None]


def pooled_relationship(s, t, area, train, group=None):
    """Fit through origin to training residuals; area, never volume, weights.

    Group is time-by-cell local season/H. Unsupported groups remain NaN.
    """
    s, t = np.asarray(s, float), np.asarray(t, float)
    if s.shape != t.shape or s.ndim != 2 or area.shape != (s.shape[1],):
        raise ValueError("Aligned time/cell residuals and physical area required")
    if not np.isfinite(s).all() or not np.isfinite(t).all() or np.any(area <= 0):
        raise ValueError("Finite symmetric residuals and positive area required")
    counts = 1 if group is None else 12
    coefficients, diagnostics = [], []
    for k in range(counts):
        use = np.ones_like(s[train], bool) if group is None else group[train] == k
        weight = area[None] * use
        numerator = float(np.sum(weight * s[train] * t[train]))
        denominator = float(np.sum(weight * t[train] ** 2))
        a = numerator / denominator if denominator > 0 else np.nan
        coefficients.append(a)
        diagnostics.append(
            {
                "group": k,
                "coefficient": a,
                "numerator_K2_m2": numerator,
                "denominator_K2_m2": denominator,
                "cell_months": int(use.sum()),
                "area_months_m2": float(weight.sum()),
            }
        )
    return np.array(coefficients), diagnostics


def closure_fields(s, t, q_pc, s_pc, t_pc, gamma, constant, grouped, group):
    """Same S/Q targets; observed T is diagnostic conditioning, not forecasting."""
    a = grouped[group]
    temperature = {
        "A_identity": t,
        "B_constant": s_pc + constant * (t - t_pc),
        "C_season_H": s_pc + a * (t - t_pc),
    }
    adjusted = q_pc + gamma * s_pc
    exchange = {
        "direct_raw": q_pc,
        "current_raw_minus_gamma_T": q_pc - gamma * t,
        "adjusted_identity": adjusted - gamma * t,
        "B_constant": q_pc - gamma * constant * (t - t_pc),
        "C_season_H": q_pc - gamma * a * (t - t_pc),
    }
    for name in ["B_constant", "C_season_H"]:
        np.testing.assert_allclose(
            exchange[name], adjusted - gamma * temperature[name], rtol=2e-12, atol=2e-12
        )
    return temperature, exchange


def averaging_windows(months, kind, north=True):
    """Complete nonoverlapping windows; caller passes one contiguous held-out block."""
    months = np.asarray(months).astype("datetime64[M]")
    if np.any(np.diff(months.astype(int)) != 1):
        raise ValueError(
            "One contiguous block required; never concatenate training segments"
        )
    length = {"monthly": 1, "seasonal": 3, "annual": 12, "local_winter": 3}[kind]
    ids = months.astype(int) % 12
    starts = {
        "monthly": set(range(12)),
        "seasonal": {11, 2, 5, 8},
        "annual": {0},
        "local_winter": {11} if north else {5},
    }[kind]
    return [
        np.arange(i, i + length)
        for i in range(len(months))
        if ids[i] in starts and i + length <= len(months)
    ]


def paired_metrics(s, t, gamma):
    """Correlation/variance centre each record; RMS retains its mean discrepancy."""
    ss, tt = s - s.mean(0), t - t.mean(0)
    vs, vt = np.mean(ss**2, 0), np.mean(tt**2, 0)
    covariance = np.mean(ss * tt, 0)
    corr = np.divide(
        covariance, np.sqrt(vs * vt), out=np.full_like(vs, np.nan), where=vs * vt > 0
    )
    mse = np.mean((s - t) ** 2, 0)
    return {
        "correlation": corr,
        "SST_variance_K2": vs,
        "layer_variance_K2": vt,
        "difference_MSE_K2": mse,
        "gamma_difference_MSE_W2_m4": gamma**2 * mse,
    }
