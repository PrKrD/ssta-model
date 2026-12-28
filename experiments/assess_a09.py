"""Cross-product verification and frozen A09 decision gates."""

import csv

from a09 import D, save

from ssta_model.analysis.donor_work import same


def rows(name, **keys):
    with (D / (name + ".csv")).open() as f:
        return [
            r for r in csv.DictReader(f) if all(r[k] == str(v) for k, v in keys.items())
        ]


def verify():
    passes = {}
    for weight in ["area", "incoming"]:
        tests = {}
        for q in rows("work", group="Global", weight=weight, donor="base"):
            reduction = 1 - float(q["rmsB"]) / float(q["rms0"])
            relief = 1 - min(float(q["workB"]), 0) / float(q["work0"])
            tests[q["period"]] = dict(
                reduction=reduction,
                relief=relief,
                passed=reduction >= 0.25 and relief >= 0.5,
            )
        assert (
            tests["all"]["passed"]
            and sum(tests["block" + str(j)]["passed"] for j in range(3)) >= 2
        )
        passes[weight] = tests
    cycles = rows("cycles")
    for group, weight in {(q["group"], q["weight"]) for q in cycles}:
        for band in ["fast", "middle", "slow"]:
            terms = {
                q["term"]: float(q[band])
                for q in cycles
                if q["group"] == group and q["weight"] == weight
            }
            same(terms["mapped"], terms["zero"] + terms["source"] + 2 * terms["cross"])
            same(terms["Tmapped"], terms["Tzero"] + terms["Tsource"])
    for z in rows("variable"):
        same(
            float(z["full"]) ** 2,
            sum(float(z[k]) ** 2 for k in ["mean_rate", "rate_anomaly", "product"])
            + 2 * sum(float(z[k]) for k in ["cross01", "cross02", "cross12"]),
        )
    for z in rows("coverage"):
        same(float(z["Sv"]), float(z["observed"]) + float(z["fallback"]))
    tests = []
    for z in rows("budget", group="Global", source="zero"):
        (m,) = rows(
            "budget",
            group="Global",
            source="applied",
            scale=z["scale"],
            shift=z["shift"],
        )
        same(float(m["varY"]), float(z["varY"]))
        db = float(m["b"]) - float(z["b"])
        dr = float(m["corr"]) - float(z["corr"])
        tests.append(
            dict(
                scale=z["scale"],
                shift=z["shift"],
                db=db,
                dr=dr,
                passed=db >= 0.2 and dr >= 0.1,
            )
        )
    assert not any(i["passed"] for i in tests)
    assert len(rows("pairs", group="Global", structural=False)) == 2
    save(
        D / "decision.json",
        dict(
            outcome="B",
            matched=passes,
            A08=tests,
            independent=False,
            structural=False,
            reason="Material fixed-rate sensitivity; donor and target share RG columns, no transferable closure.",
        ),
    )


if __name__ == "__main__":
    verify()
