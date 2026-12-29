"""Array-only V04-B comparison definitions, shared without driver imports."""

import numpy as np

from ssta_model.monthly_diagnostics import domains


def percentile(values, weights, quantiles):
    use = np.isfinite(values) & np.isfinite(weights) & (weights > 0)
    a, w = values[use], weights[use]
    if not len(a):
        return np.full(len(quantiles), np.nan)
    order = np.argsort(a)
    a, w = a[order], w[order]
    return np.interp(np.asarray(quantiles) / 100, (np.cumsum(w) - 0.5 * w) / w.sum(), a)


def face_validity(grid, finite, boundary_finite):
    """Conservative stencil support, including donor slope and prescribed opens."""
    donor = grid.donor
    valid = finite[donor].copy()
    for axis, enabled, first, second in [
        (0, grid.slope_x, grid.slope_neighbours[0], grid.slope_neighbours[1]),
        (1, grid.slope_y, grid.slope_neighbours[2], grid.slope_neighbours[3]),
    ]:
        use = (grid.axis == axis) & enabled[donor]
        valid[use] &= finite[first[donor[use]]] & finite[second[donor[use]]]
    valid[grid.open] = np.where(
        grid.outward >= 0, finite[grid.open_cell], boundary_finite
    )
    return valid


def independent_interior(grid):
    """Exclude open cells and recipients of reconstructions using those cells.

    Conservative exclusion even if an MC limiter happens to suppress the slope.
    This isolates direct instantaneous reconstruction dependence, not accumulated
    boundary influence already present in saved model states.
    """
    finite = np.ones(len(grid.active), bool)
    finite[grid.open_cell] = False
    face_ok = face_validity(grid, finite, np.zeros(len(grid.outward), bool))
    interior = finite.copy()
    interior[grid.left[grid.has_left & ~face_ok]] = False
    interior[grid.right[grid.has_right & ~face_ok]] = False
    return interior


def scopes(item, initial, locations):
    data = item["data"]
    grid = item["grid"]
    active = data["active"]
    interior = np.zeros(active.shape, bool)
    interior.ravel()[grid.active] = independent_interior(grid)
    # Area-weighted native total-velocity components define this diagnostic
    # speed on unchanged coarse footprints; actual transport faces are untouched.
    rate = data["diagnostic_speed_m_s"].ravel()[grid.active]
    area = data["area"].ravel()[grid.active]
    strong = np.zeros_like(active)
    strong.ravel()[grid.active] = rate >= percentile(rate, area, [90])[0]
    result = {
        "full_active": active,
        "E3_support": data["core"],
        "safe_interior": interior,
        "artificial_boundary_neighbourhood": data["core"] & ~interior,
        "strong_current_top_decile": strong,
        **{
            k: v & active
            for k, v in domains(data["latitude"], data["longitude"]).items()
        },
    }
    yy, xx = np.indices(active.shape)
    for loc in locations:
        dx = np.minimum(
            abs(xx - loc["column"]), active.shape[1] - abs(xx - loc["column"])
        )
        result[loc["name"]] = active & ((yy - loc["row"]) ** 2 + dx**2 <= 25)
    return result


def comparison(a, b, data, masks, times, criteria):
    rows = []
    diff = a - b
    for name, mask in masks.items():
        use = np.broadcast_to(mask, diff.shape)
        area = np.broadcast_to(data["area"], diff.shape)
        stats = difference_statistics(diff, area, use)
        if stats is None:
            continue
        valid = use & np.isfinite(diff)
        stats["mean_absolute_K"] = float(
            np.average(abs(diff[valid]), weights=area[valid])
        )
        stats["signed_mean_K"] = float(np.average(diff[valid], weights=area[valid]))
        t, y, x = np.unravel_index(
            np.argmax(np.where(valid, abs(diff), -np.inf)), diff.shape
        )
        stats.update(
            scope=name,
            time_seconds=float(times[t]),
            row=int(y),
            column=int(x),
            latitude=float(data["latitude"][y]),
            longitude=float((data["longitude"][x] + 180) % 360 - 180),
            signed_local_difference_K=float(diff[t, y, x]),
            passed=all(
                stats[k] <= criteria[k] for k in ["rms_K", "p99_K", "maximum_K"]
            ),
        )
        rows.append(stats)
    return rows


def difference_statistics(difference, area, mask):
    use = mask & np.isfinite(difference)
    if not use.any():
        return None
    d, w = np.abs(difference[use]), area[use]
    return {
        "rms_K": float(np.sqrt(np.average(d * d, weights=w))),
        "p95_K": float(percentile(d, w, [95])[0]),
        "p99_K": float(percentile(d, w, [99])[0]),
        "maximum_K": float(d.max()),
    }
