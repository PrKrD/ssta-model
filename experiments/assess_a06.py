"""Apply the registered screen only after baseline and analysis gates."""

import csv

from a06 import PLAN, D, read, save


def index():
    with (D / "moments.csv").open() as f:
        return {
            (
                z["period"],
                z["group"],
                z["method"],
                z["shift"],
                z["metric"],
                z["band"],
            ): z
            for z in csv.DictReader(f)
        }


def get(
    data, p, k="local", method="primary", g=None, band="all", shift=0, field="retained"
):
    return float(
        data[
            p, g or (p if p.startswith("Q") else "Global"), method, str(shift), k, band
        ][field]
    )


def main():
    assert read(D / "baseline.json") and read(D / "declaration.json")["plan"] == PLAN
    data = index()
    tests = []
    for p in ["B", "L", "modern", "Q120"]:
        for metric in ["local", "departure", "1-4", "subannual"]:
            band = "subannual" if metric == "subannual" else "all"
            k = "local" if band != "all" else metric
            ref = get(data, p, k, band=band)
            for m in ["shallow", "coarse", "Q90" if p == "Q120" else "refit"]:
                v = get(
                    data,
                    "Q90" if m == "Q90" else p,
                    k,
                    "primary" if m == "Q90" else m,
                    band=band,
                )
                tests.append(
                    dict(
                        period=p,
                        metric=metric,
                        method=m,
                        reference=ref,
                        value=v,
                        change=abs(v - ref),
                    )
                )
    peak = max(max(z["reference"], z["value"]) for z in tests)
    delta = max(z["change"] for z in tests)
    if peak >= 0.5 or delta >= 0.10:
        raise ValueError("A not established: assess B/C")
    save(D / "decision.json", dict(outcome="A", peak=peak, delta=delta, tests=tests))
    print(len(tests), peak, delta)


if __name__ == "__main__":
    main()
