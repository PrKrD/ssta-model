"""Constrained inner selection only. No outer scores are inputs."""

import numpy as np
from a05c import GRID, HEMI, B, D, read, table

from ssta_model.analysis import constrained_pressure as cp
from ssta_model.analysis import pressure_ridge as r
from ssta_model.analysis.pressure_span import MONTH, scores


def select():
    trade = []
    chosen = []
    for j in range(5):
        rows = read(f"inner{j}", D)
        values = {}
        details = {}
        for key in GRID:
            subset = [z for z in rows if (z["family"], float(z["strength"])) == key]
            assert {int(z["inner"]) for z in subset} == set(range(5)) - {j} and len(
                subset
            ) == 4

            def total(k):
                return sum(float(z[k]) for z in subset)

            n = total("n")

            def retention(k):
                return (total(k + "p") - total(k + "u") ** 2 / n) / (
                    total(k + "t") - total(k + "v") ** 2 / n
                )

            values[key] = cp.pooled(
                np.array([total(k + "e") for k in "clt"]),
                np.array([total(k + "t") for k in "clt"]),
                n,
            )
            details[key] = dict(
                local_ret=retention("l"),
                thermal_ret=retention("t"),
                df=(total("north") + total("south")) / 8,
            )
        base = values[cp.ZERO]
        pareto = cp.frontier(values)
        eig = [
            scores(np.load(B / f"{h}.npy"), MONTH, r.split(j)[0], 72)[1] for h in HEMI
        ]
        for key, v in values.items():
            trade.append(
                dict(
                    outer=j,
                    family=key[0],
                    strength=key[1],
                    contrast=v[0],
                    local=v[1],
                    thermal=v[2],
                    dc=v[0] - base[0],
                    dl=v[1] - base[1],
                    dt=v[2] - base[2],
                    eligible=cp.eligible(v, base),
                    frontier=key in pareto,
                    **details[key],
                )
            )
        for family in [*r.FAMILIES, None]:
            key = cp.choose(values, family)
            v = values[key]
            allowed = [
                u
                for k, u in values.items()
                if family is None or k[0] == family or k == cp.ZERO
            ]
            counts = {}
            for i, label in [(1, "local"), (2, "thermal")]:
                counts[label + "_rejected"] = sum(
                    u[i] < base[i] - 0.01 for u in allowed
                )
                counts[label + "_binding"] = abs(v[i] - base[i] + 0.01) <= 1e-12
                counts[label + "_blocks_better"] = sum(
                    u[i] < base[i] - 0.01 and u[0] > v[0] + 1e-12 for u in allowed
                )
            chosen.append(
                dict(
                    outer=j,
                    method=family or "Joint",
                    family=key[0],
                    strength=key[1],
                    fallback=key == cp.ZERO,
                    eligible=sum(cp.eligible(u, base) for u in allowed),
                    contrast=v[0],
                    local=v[1],
                    thermal=v[2],
                    dc=v[0] - base[0],
                    dl=v[1] - base[1],
                    dt=v[2] - base[2],
                    **counts,
                    **{
                        h: r.factors(e, *key)[0].sum()
                        for h, e in zip(HEMI, eig, strict=True)
                    },
                )
            )
    table(D / "trade.csv", trade)
    table(D / "selected.csv", chosen)


if __name__ == "__main__":
    select()
