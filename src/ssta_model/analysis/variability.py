"""Array-only area-weighted variability statistics for independent time records."""

import numpy as np
from scipy.linalg import eigh, subspace_angles
from scipy.optimize import linear_sum_assignment
from scipy.spatial import cKDTree

from ssta_model.analysis.modern_circulation import quantiles


def aggregate_model(weights, values, active):
    """NaN-safe physical-volume mean, rejecting weights on inactive cells."""
    if weights.shape[1] != values.shape[-1] or active.shape != (weights.shape[1],):
        raise ValueError("Model ordering mismatch")
    if weights[:, ~active].nnz or not np.isfinite(values[..., active]).all():
        raise ValueError("Invalid active model/weight support")
    volume = np.asarray(weights.sum(axis=1)).ravel()
    if not np.all(volume > 0):
        raise ValueError("Positive retained row volumes required")
    return (weights @ np.where(active, values, 0).T).T / volume


def calendar_window(months, start, length):
    desired = np.datetime64(start, "M") + np.arange(length)
    if len(np.unique(months)) != len(months) or np.any(
        np.diff(months.astype(int)) != 1
    ):
        raise ValueError("Invalid monthly record")
    index = np.searchsorted(months, desired)
    if np.any(index >= len(months)) or not np.array_equal(months[index], desired):
        raise ValueError("Incomplete comparison window")
    return index


def centre(values, months=None, seasonal=False):
    x = np.asarray(values, float)
    if seasonal:
        if months is None or len(months) != len(x):
            raise ValueError("Calendar labels required")
        x = x.copy()
        ids = months.astype(int) % 12
        for m in range(12):
            use = ids == m
            if not use.any():
                raise ValueError("Incomplete calendar for seasonal treatment")
            x[use] -= x[use].mean(axis=0)
    return x - x.mean(axis=0)


def acf(values, maximum_lag=12):
    """Pairwise Pearson; each lag segment has its own mean; no AR1 inference."""
    x = np.asarray(values, float)
    if x.ndim == 1:
        x = x[:, None]
    result = []
    counts = []
    for lag in range(1, maximum_lag + 1):
        a, b = x[:-lag], x[lag:]
        good = np.isfinite(a) & np.isfinite(b)
        n = good.sum(axis=0)
        ma = np.divide(
            np.where(good, a, 0).sum(axis=0), n, out=np.zeros(x.shape[1]), where=n > 0
        )
        mb = np.divide(
            np.where(good, b, 0).sum(axis=0), n, out=np.zeros(x.shape[1]), where=n > 0
        )
        aa = np.where(good, a - ma, 0)
        bb = np.where(good, b - mb, 0)
        den = np.sqrt((aa * aa).sum(axis=0) * (bb * bb).sum(axis=0))
        r = np.full(x.shape[1], np.nan)
        np.divide((aa * bb).sum(axis=0), den, out=r, where=(n >= 3) & (den > 0))
        result.append(r)
        counts.append(n)
    return np.array(result), np.array(counts)


def distribution(values, area):
    w = np.broadcast_to(area / area.sum(), values.shape)
    v = np.asarray(values, float)
    mean = np.average(v, weights=w)
    q = quantiles(v, w, [0.01, 0.05, 0.25, 0.5, 0.75, 0.95, 0.99])
    edges = np.linspace(-4, 4, 161)
    hist = np.histogram(v, bins=edges, weights=w)[0] / w.sum()
    return {
        "mean_K": float(mean),
        "std_K": float(np.sqrt(np.average((v - mean) ** 2, weights=w))),
        "p01_p05_p25_p50_p75_p95_p99_K": q,
        "interquartile_range_K": q[4] - q[2],
        "minimum_K": float(v.min()),
        "maximum_K": float(v.max()),
        "warm_cold_tail_fractions": {
            str(t): {
                "warm": float(np.sum(w * (v > t)) / w.sum()),
                "cold": float(np.sum(w * (v < -t)) / w.sum()),
            }
            for t in [0.5, 1, 2]
        },
        "fraction_abs_above": {
            str(t): float(np.sum(w * (abs(v) > t)) / w.sum()) for t in [0.5, 1, 2]
        },
        "histogram_edges_K": edges.tolist(),
        "histogram_probability_mass": hist.tolist(),
        "fraction_outside_histogram": float(np.sum(w * (abs(v) > 4)) / w.sum()),
    }


def amplitude(values, area, months=None, seasonal=False):
    x = centre(values, months, seasonal)
    w = area / area.sum()
    variance = np.mean(x * x, axis=0)
    regional = x @ w
    raw_mean = float(np.average(values, weights=np.broadcast_to(w, values.shape)))
    pooled = float(
        np.average((values - raw_mean) ** 2, weights=np.broadcast_to(w, values.shape))
    )
    r, count = acf(x)
    return {
        "local_variance": variance,
        "local_std": np.sqrt(variance),
        "local_acf": r,
        "summary": {
            "area_mean_local_variance_K2": float(w @ variance),
            "area_mean_local_std_K": float(w @ np.sqrt(variance)),
            "pooled_raw_space_time_variance_K2": pooled,
            "regional_mean_temporal_variance_K2": float(np.var(regional)),
            "area_time_spatial_RMS_raw_K": float(
                np.sqrt(np.average(values**2, weights=np.broadcast_to(w, values.shape)))
            ),
            "regional_acf": acf(regional)[0][:, 0].tolist(),
            "regional_acf_pair_counts": acf(regional)[1][:, 0].tolist(),
            "area_mean_local_acf": [
                float(np.average(a[np.isfinite(a)], weights=w[np.isfinite(a)]))
                if np.isfinite(a).any()
                else None
                for a in r
            ],
            "local_acf_pair_counts_per_lag": count[:, 0].tolist(),
            "raw_distribution": distribution(values, area),
            "centred_distribution": distribution(x, area),
        },
    }


def pattern_correlation(a, b, area):
    w = area / area.sum()
    aa = a - w @ a
    bb = b - w @ b
    den = np.sqrt(w @ (aa * aa) * (w @ (bb * bb)))
    return float(w @ (aa * bb) / den) if den > 0 else np.nan


def variance_comparison(model, observed, area):
    w = area / area.sum()
    ratio = np.full_like(model, np.nan)
    np.divide(model, observed, out=ratio, where=observed > 0)
    return {
        "variance_ratio_area_means": float((w @ model) / (w @ observed)),
        "std_ratio_sqrt_area_mean_variances": float(
            np.sqrt((w @ model) / (w @ observed))
        ),
        "variance_pattern_correlation": pattern_correlation(model, observed, area),
        "variance_pattern_RMS_difference_K2": float(
            np.sqrt(w @ ((model - observed) ** 2))
        ),
        "fraction_area_model_lower": float(w @ (model < observed)),
        "fraction_area_model_higher": float(w @ (model > observed)),
        "zero_observed_variance_area_m2": float(area[observed == 0].sum()),
        "ratio_min_positive_observed_variance_K2": float(observed[observed > 0].min())
        if np.any(observed > 0)
        else None,
        "local_ratio": ratio,
    }


def eof(values, area, modes=5):
    x = centre(values)
    w = area / area.sum()
    weighted = x * np.sqrt(w)
    eigen, u = eigh(weighted @ weighted.T / len(x))
    order = np.argsort(eigen)[::-1]
    eigen, u = eigen[order], u[:, order]
    tolerance = max(x.shape) * np.finfo(float).eps * max(float(eigen[0]), 1e-300)
    if eigen.min() < -tolerance:
        raise ValueError("Material negative covariance eigenvalue")
    rank = int(np.sum(eigen > tolerance))
    lam = eigen[:rank]
    u = u[:, :rank]
    k = min(modes, rank)
    pattern = (u[:, :k].T @ x) / np.sqrt(len(x))
    pc = u[:, :k] * np.sqrt(len(x))
    unit = pattern / np.sqrt(lam[:k, None])
    gram = (unit * w) @ unit.T
    np.testing.assert_allclose(gram, np.eye(k), atol=2e-11)
    reconstruction = u @ (u.T @ weighted)
    error = float(
        np.linalg.norm(weighted - reconstruction)
        / max(np.linalg.norm(weighted), 1e-300)
    )
    closure = float(abs(lam.sum() - np.mean(weighted**2, axis=0).sum()))
    assert error < 1e-10 and closure < 1e-11 * max(lam.sum(), 1)
    return {
        "eigenvalues": lam,
        "fractions": lam / lam.sum(),
        "pattern_K": pattern,
        "unit_pattern": unit,
        "pc_sigma": pc,
        "pc_physical_K": pc * np.sqrt(lam[:k]),
        "rank": rank,
        "rank_tolerance_K2": tolerance,
        "reconstruction_relative_error": error,
        "variance_closure_error_K2": closure,
    }


def eof_similarity(a, b, area):
    w = area / area.sum()
    pa, pb = a["pattern_K"], b["pattern_K"]
    correlations = np.array([[pattern_correlation(x, y, area) for y in pb] for x in pa])
    row, col = linear_sum_assignment(-abs(correlations))
    angles = {}
    for k in [1, 3, 5]:
        if min(len(pa), len(pb)) < k:
            continue
        rad = subspace_angles(
            (a["unit_pattern"][:k] * np.sqrt(w)).T,
            (b["unit_pattern"][:k] * np.sqrt(w)).T,
        )
        angles[str(k)] = {
            "principal_angles_degrees": np.rad2deg(rad).tolist(),
            "mean_squared_cosine": float(np.mean(np.cos(rad) ** 2)),
        }
    return {
        "pattern_correlations": correlations.tolist(),
        "one_to_one_matching": [
            {
                "left_mode": int(i + 1),
                "right_mode": int(j + 1),
                "correlation": float(correlations[i, j]),
                "display_sign": 1 if correlations[i, j] >= 0 else -1,
            }
            for i, j in zip(row, col)
        ],
        "subspaces": angles,
    }


def project(values, basis, area):
    x = centre(values)
    w = area / area.sum()
    scores = (x * w) @ basis["unit_pattern"].T
    variance = np.var(scores, axis=0)
    total = float(w @ np.var(x, axis=0))
    return {
        "variance_K2": variance.tolist(),
        "score_std_K": np.std(scores, axis=0).tolist(),
        "captured_fraction": {
            str(k): float(variance[:k].sum() / total) for k in [1, 3, 5]
        },
        "acf": acf(scores)[0].T.tolist(),
        "pair_counts": acf(scores)[1].T.tolist(),
        "scores_K": scores,
    }


def xyz(lat, lon):
    la, lo = np.deg2rad(lat), np.deg2rad(lon)
    return np.stack(
        [np.cos(la) * np.cos(lo), np.cos(la) * np.sin(lo), np.sin(la)], axis=-1
    )


def sampled_pairs(lat, lon, basin_mask, full_mask, target_lat, target_lon, seed=2602):
    """Stratified anchors, distance strata and a coarse great-circle land screen."""
    ids = np.flatnonzero(basin_mask)
    points = xyz(lat[ids], lon[ids])
    tree = cKDTree(points)
    rng = np.random.default_rng(seed)
    strata = np.stack([np.floor(lat[ids] / 10), np.floor(lon[ids] / 10)], axis=1)
    anchors = []
    for group in np.unique(strata, axis=0):
        use = np.flatnonzero(np.all(strata == group, axis=1))
        anchors.extend(rng.choice(use, min(3, len(use)), replace=False).tolist())
    bins = np.array([0, 100, 200, 400, 800, 1600, 3200.0])
    pairs = set()
    for anchor in anchors:
        candidate = np.asarray(
            tree.query_ball_point(points[anchor], 2 * np.sin(3200 / 6371.229 / 2)), int
        )
        distance = (
            2
            * 6371.229
            * np.arcsin(
                np.minimum(
                    1, np.linalg.norm(points[candidate] - points[anchor], axis=1) / 2
                )
            )
        )
        for low, high in zip(bins[:-1], bins[1:]):
            choices = candidate[
                (distance > low) & (distance <= high) & (candidate != anchor)
            ]
            for j in rng.choice(choices, min(25, len(choices)), replace=False):
                pairs.add(tuple(sorted((int(ids[anchor]), int(ids[j])))))
    pair = np.array(sorted(pairs), dtype="i4").reshape(-1, 2)
    a, b = xyz(lat[pair[:, 0]], lon[pair[:, 0]]), xyz(lat[pair[:, 1]], lon[pair[:, 1]])
    valid = np.ones(len(pair), bool)
    for fraction in [0.15, 0.3, 0.5, 0.7, 0.85]:
        v = (1 - fraction) * a + fraction * b
        v /= np.linalg.norm(v, axis=1)[:, None]
        yy = np.rad2deg(np.arcsin(v[:, 2]))
        xx = np.rad2deg(np.arctan2(v[:, 1], v[:, 0]))
        iy = np.floor(yy - (target_lat[0] - 0.5)).astype(int)
        ix = np.floor(xx + 180).astype(int) % len(target_lon)
        inside = (iy >= 0) & (iy < len(target_lat))
        valid &= inside & full_mask[np.clip(iy, 0, len(target_lat) - 1), ix]
    pair = pair[valid]
    a, b = xyz(lat[pair[:, 0]], lon[pair[:, 0]]), xyz(lat[pair[:, 1]], lon[pair[:, 1]])
    distances = (
        2 * 6371.229 * np.arcsin(np.minimum(1, np.linalg.norm(a - b, axis=1) / 2))
    )
    dlon = np.deg2rad(lon[pair[:, 1]] - lon[pair[:, 0]])
    la = np.deg2rad(lat[pair[:, 0]])
    lb = np.deg2rad(lat[pair[:, 1]])
    bearing = np.arctan2(
        np.sin(dlon) * np.cos(lb),
        np.cos(la) * np.sin(lb) - np.sin(la) * np.cos(lb) * np.cos(dlon),
    )
    direction = np.where(
        abs(np.sin(bearing)) >= np.cos(np.pi / 8),
        1,
        np.where(abs(np.cos(bearing)) >= np.cos(np.pi / 8), 2, 0),
    )
    return pair, distances, direction, bins


def coherence(values, area, pairs, distance, direction, bins):
    x = centre(values)
    r = np.full(len(pairs), np.nan)
    for start in range(0, len(pairs), 4000):
        sl = slice(start, start + 4000)
        a = x[:, pairs[sl, 0]]
        b = x[:, pairs[sl, 1]]
        den = np.sqrt(np.sum(a * a, axis=0) * np.sum(b * b, axis=0))
        np.divide(np.sum(a * b, axis=0), den, out=r[sl], where=den > 0)
    weight = area[pairs[:, 0]] * area[pairs[:, 1]]
    results = {}
    for label, mask in [
        ("all", np.ones(len(pairs), bool)),
        ("zonal", direction == 1),
        ("meridional", direction == 2),
    ]:
        rows = []
        for low, high in zip(bins[:-1], bins[1:]):
            use = mask & (distance > low) & (distance <= high) & np.isfinite(r)
            rows.append(
                {
                    "low_km": float(low),
                    "high_km": float(high),
                    "pair_count": int(use.sum()),
                    "correlation": float(np.average(r[use], weights=weight[use]))
                    if use.any()
                    else None,
                }
            )
        results[label] = rows
    return results
