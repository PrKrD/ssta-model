"""Area-time aggregation of identical exchange targets; no ocean skill test."""

import csv

import numpy as np
from a07 import D, read, save
from analyse_a04b import table


def records(key):
    with (D / (key + ".csv")).open() as fp:
        return list(csv.DictReader(fp))


def mean(rows, k):
    return float(
        np.average(
            [float(r[k]) for r in rows],
            weights=[float(r["area"]) * int(r.get("n", 1)) for r in rows],
        )
    )


def main():
    rows = records("scores")
    scores = []

    def unique(k):
        return sorted({z[k] for z in rows})

    for name in unique("scenario"):
        for sample in unique("sample"):
            for group in unique("group") + ["North", "South"]:
                subset = [
                    z
                    for z in rows
                    if z["sample"] == sample
                    and z["scenario"] == name
                    and z["group"]
                    == ("Global" if group in ["North", "South"] else group)
                    and (group not in ["North", "South"] or z["h"] == group.lower())
                ]
                for fold in ["all", "0", "1", "2", "3", "4"]:
                    x = [z for z in subset if fold == "all" or z["fold"] == fold]
                    if not x:
                        continue
                    y = {
                        k: mean(x, k)
                        for k in [
                            "baseline",
                            "raw",
                            "restore_s",
                            "current_t",
                            "restore_t",
                        ]
                        if x[0][k]
                    }
                    y["gain_s"] = 100 * (1 - y["restore_s"] / y["raw"])
                    if sample == "paired":
                        y["gain_t"] = 100 * (1 - y["restore_t"] / y["current_t"])
                    scores.append(
                        dict(scenario=name, sample=sample, group=group, fold=fold, **y)
                    )
    table(D / "aggregate.csv", scores)
    source = records("source")
    for z in source:
        for a, b in [("raw", "combined"), ("adjusted", "combined_adj")]:
            np.testing.assert_allclose(
                float(z[b]),
                float(z[a])
                + float(z["ek"])
                + 2
                * (
                    float(z["raw_ek"])
                    + (float(z["delta_ek"]) if a == "adjusted" else 0)
                ),
                rtol=1e-9,
                atol=1e-10,
            )
    effects = {}
    for window in ["all", "contrast", "realized", "early", "late", "winter", "summer"]:
        x = [r for r in source if r["window"] == window and r["group"] == "Global"]
        effects[window] = {
            k: mean(x, k)
            for k in ["raw", "adjusted", "cross", "delta", "combined", "combined_adj"]
        }
    gains = {}
    for scenario in unique("scenario"):
        x = [
            r["gain_s"]
            for r in scores
            if r["group"] == "Global"
            and r["scenario"] == scenario
            and r["sample"] == "test"
        ]
        assert len(x) == 6
        gains[scenario] = dict(
            percent=x,
            passes=bool(x[0] >= 1 and sum(v > 0 for v in x[1:]) >= 4 and x[-1] > 0),
        )
    assert read(D / "baseline.json")["positive_cells"] == 303211
    assert effects["all"]["combined_adj"] / effects["all"]["combined"] > 1.10
    save(
        D / "decision.json",
        dict(
            outcome="B",
            effects=effects,
            conditional_exchange=gains,
            autonomous_identified=False,
            production_change=False,
        ),
    )


if __name__ == "__main__":
    main()
