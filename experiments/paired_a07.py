"""Lag comparison on intersected SST and layer reliability."""

import numpy as np
from a07 import D
from analyse_a04b import table
from layer_a07 import OVER, inputs

from ssta_model.analysis import feedback_identification as f


def main():
    data = np.load(D / "matched.npz")
    base, _, groups, t = inputs()
    tr = np.arange(len(t))
    s, q, t = [f.anomaly(x, tr) for x in [data["s"][OVER], data["q"][OVER], t]]
    x, y = [f.lagged(a, q, tr) for a in [s, t]]
    use = f.select(x, f.select(y, data["open"]))
    rows = []
    for group, mask in groups.items():
        for name, field in [("S", x), ("theta", y)]:
            for i, z in enumerate(field):
                rows.append(
                    dict(
                        group=group,
                        predictor=name,
                        k=i + 1,
                        **f.summary(z, base["area"], mask & use),
                    )
                )
    table(D / "paired.csv", rows)


if __name__ == "__main__":
    main()
