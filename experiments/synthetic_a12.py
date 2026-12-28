"""Stationary statistical benchmarks, not prognostic ocean integrations."""

import sys

import numpy as np
from a12 import PLAN, D, read
from analyse_a04b import table

from ssta_model.analysis import low_frequency as lf
from ssta_model.analysis.atmosphere_targets import CP, GAMMA

PHI = dict(
    white=0,
    weak=0.35,
    strong=0.85,
    matched=0.478,
    mix=0.478,
    thermal=np.exp(-GAMMA * 86400 * 365.25 / (12 * CP * 150)),
    trend=0.85,
    sine=0.85,
)


def truth(key):
    phi = PHI[key]
    p = lf.population(phi)
    if key == "mix":
        a, b = lf.population(0.35), lf.population(0.99)
        p = {k: 0.8 * a[k] + 0.2 * b[k] for k in a}
    if key == "sine":
        p["slow"] += 0.245
        p["fifteen30"] += 0.245
        phi = (phi + 0.245 * np.cos(2 * np.pi / 240)) / 1.245
    return p | dict(
        lag=phi, ratio=p["slow"] / p["fast"], total=1 + 0.245 * (key == "sine")
    )


def generate(rng, key, shape):
    if key == "mix":
        return np.sqrt(0.8) * lf.ar(rng, shape, 0.35) + np.sqrt(0.2) * lf.ar(
            rng, shape, 0.99
        )
    return lf.ar(rng, shape, PHI[key])


def summary(x, fit):
    n = x.shape[-1]
    y = lf.residual(x, fit)
    p = abs(lf.transform(y)) ** 2
    f, m = lf.bins(n)
    v = {k: p[..., mask].sum(-1).mean(1) for k, mask in m.items() if mask.any()}
    v["total"] = p.sum(-1).mean(1)
    v["lag"] = lf.acf(y, 1).mean(1)
    if "slow" in v:
        v["ratio"] = v["slow"] / v["fast"]
    if x.shape[1] == 1:
        v["peak"] = f[np.argmax(p[:, 0, 1:], axis=-1) + 1]
    return v


def run(bench):
    read(D / "baseline.json")
    rows = []
    ranks = []
    trends = []
    N = 20 if bench else PLAN["replicates"]
    for n in [180, 1200, 12000] if bench else PLAN["months"]:
        configs = [(1, False)]
        if n in [1200, 3000, 6000]:
            configs.extend([(12000 // n, s) for s in [False, True]])
        for members, shared in configs:
            cache = {}
            for j, key in enumerate(PHI):
                if key in ("trend", "sine") and n > 479:
                    continue
                rng = np.random.default_rng([PLAN["seed"], n, members, int(shared), j])
                meta = dict(months=n, members=members, shared=shared, case=key, N=N)
                series = {}
                for start in range(0, 2 * N, 50):
                    size = min(50, 2 * N - start)
                    x = generate(rng, key, (size, members, n))
                    if shared:
                        x = (x + generate(rng, key, (size, 1, n))) / np.sqrt(2)
                    t = (np.arange(n) - (n - 1) / 2) / 12
                    if key == "trend":
                        x += 0.02 * t
                    if key == "sine":
                        x += 0.7 * np.sin(
                            2 * np.pi * t / 20 + rng.uniform(0, 2 * np.pi, (size, 1, 1))
                        )
                    for fit in (
                        ["mean", "calendar", "linear", "joint"]
                        if members == 1
                        else ["mean"]
                    ):
                        z = summary(x, fit)
                        if fit == "mean" and members == 1:
                            z["slope"] = x[:, 0] @ t / (t @ t)
                        for k, v in z.items():
                            series.setdefault((fit, k), []).append(v)
                for (fit, k), parts in series.items():
                    both = np.concatenate(parts)
                    a = both[:N]
                    if k == "slope":
                        trends.append(
                            dict(
                                **meta,
                                mean=a.mean(),
                                sd=a.std(),
                                exceed=(abs(a) >= 0.02).mean(),
                                positive=(a > 0).mean(),
                            )
                        )
                        continue
                    if k == "peak":
                        if key == "sine":
                            trends.append(
                                dict(
                                    **meta,
                                    fit=fit,
                                    peak_hit=(abs(a - 0.05) <= 6 / n).mean(),
                                    median_peak=np.median(a),
                                )
                            )
                        continue
                    target = truth(key)[k]
                    # Trend is compared against its stochastic component alone.
                    err = abs(a - target)
                    tol = (
                        0.05 if k == "lag" else (0.2 if k == "inter" else 0.3) * target
                    )
                    success = (err <= tol).mean()
                    lo, mid, hi = np.percentile(a, [2.5, 50, 97.5])
                    rows.append(
                        dict(
                            **meta,
                            fit=fit,
                            metric=k,
                            target=target,
                            mean=a.mean(),
                            bias=a.mean() - target,
                            sd=a.std(),
                            se=a.std() / np.sqrt(N),
                            lo=lo,
                            median=mid,
                            hi=hi,
                            relative_bias=a.mean() / target - 1 if target else np.nan,
                            success=success,
                            prob_se=np.sqrt(success * (1 - success) / N),
                        )
                    )
                    if k in ["inter", "slow", "seven15", "fifteen30", "ratio", "lag"]:
                        cache[key, fit, k] = both
            for (key, fit, k), v in cache.items():
                if key in ("trend", "sine"):
                    continue
                if k not in ("lag", "ratio"):
                    # Independent pairs, not both orientations of one pair.
                    ranks.append(
                        dict(
                            months=n,
                            members=members,
                            shared=shared,
                            case=key,
                            fit=fit,
                            metric=k,
                            contrast="quarter",
                            N=N,
                            correct=(v[:N] > 0.25 * v[N:]).mean(),
                        )
                    )
                if key == "mix" and k != "lag":
                    sign = np.sign(truth(key)[k] - truth("matched")[k])
                    ranks.append(
                        dict(
                            months=n,
                            members=members,
                            shared=shared,
                            case=key,
                            fit=fit,
                            metric=k,
                            contrast="matched",
                            N=N,
                            correct=(
                                (v[:N] - cache["matched", fit, k][:N]) * sign > 0
                            ).mean(),
                        )
                    )
            print(n, members, shared, len(rows))
    for row in ranks:
        p = row["correct"]
        row["se"] = np.sqrt(p * (1 - p) / row["N"])
    if not bench:
        for name, records in [
            ("recovery", rows),
            ("ranking", ranks),
            ("trends", trends),
        ]:
            table(D / (name + ".csv"), records)


if __name__ == "__main__":
    run(sys.argv[1] == "bench")
