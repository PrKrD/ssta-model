"""Matched-service frontier with explicit eligibility and timing sensitivity."""

from math import isfinite
from statistics import median


def timing(seconds, reference):
    if not seconds or any(not isfinite(t) or t <= 0 for t in [*seconds, reference]):
        raise ValueError("Need positive matched times")
    mid = median(seconds)
    return dict(
        runtime=mid,
        mad=median(abs(t - mid) for t in seconds),
        speedup=reference / mid,
        speed_range=[reference / max(seconds), reference / min(seconds)],
        n=len(seconds),
    )


def frontier(rows, workload, scope, *, minimize=(), maximize=()):
    """Rows keyed by identity. Caller supplies scientific status after external gates."""
    keys = (*minimize, *maximize)
    if not keys or len(set(keys)) != len(keys):
        raise ValueError("Require distinct objectives")
    result = {}
    vectors = {}
    for name, row in rows.items():
        status = row.get("status", "insufficient")
        if (row.get("workload"), row.get("scope")) != (workload, scope):
            status = "incomparable"
        elif status in ("exact", "evaluable"):
            if any(
                row.get(k) is None
                or not isfinite(row[k])
                or row[k] < 0
                or (k in ("runtime", "speedup", "memory") and not row[k])
                for k in keys
            ):
                status = "insufficient"
            else:
                vectors[name] = [row[k] if k in minimize else -row[k] for k in keys]
        elif status not in ("failed", "invalid", "unstable", "insufficient"):
            raise ValueError("Unknown feasibility status")
        result[name] = status
    for name, v in vectors.items():
        result[name] = (
            "dominated"
            if any(
                u != v and all(a <= b for a, b in zip(u, v)) for u in vectors.values()
            )
            else "frontier"
        )
    return result


def views(rows, workload, scope):
    """Report separate error trade-offs and resource and joint screens."""
    metrics = ("volume", "area", "maximum", "contrast")
    return {
        **{
            k: frontier(rows, workload, scope, minimize=[k], maximize=["speedup"])
            for k in metrics
        },
        "resources": frontier(rows, workload, scope, minimize=["runtime", "memory"]),
        "joint": frontier(
            rows, workload, scope, minimize=[*metrics, "memory"], maximize=["speedup"]
        ),
    }
