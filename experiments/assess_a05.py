"""A05 frozen decision and covariance reconstructions from signed ledgers."""

import csv

from a05 import BASE, a03, p
from analyse_a04b import table


def read(name, root=BASE / "analysis"):
    with (root / (name + ".csv")).open() as f:
        return list(csv.DictReader(f))


def assessment(out):
    root = BASE / "analysis"
    a03.verify(p.read(root / "receipt.json")["files"])
    scale = {
        (z["name"], z["region"], z["ch"], int(z["shift"]), z["scale"]): z
        for z in read("scales")
    }
    cv = {
        (z["region"], z["channel"], int(z["k"]), int(z["fold"])): z
        for z in read("validation")
    }

    def held(k, region="Global", fold=5, ch="sum"):
        return float(cv[region, ch, k, fold]["held"])

    def benefit(region="Global", fold=5, ch="sum"):
        return held(72, region, fold, ch) - held(24, region, fold, ch)

    def retention(name, key, reg="Global", shift=0, ch="sum"):
        def val(n):
            z = scale[n, reg, ch, shift, "1"]
            if key == "contrast":
                return float(z["local"]) - float(scale[n, reg, ch, shift, "4"]["local"])
            return float(z[key])

        assert val("raw") >= 1e-12
        return val(name) / val("raw")

    def gain(*args, **kwargs):
        return retention("P72", *args, **kwargs) - retention("P24", *args, **kwargs)

    gains = dict(
        held=benefit(),
        blocks=[benefit(fold=i) for i in range(5)],
        hemispheres=[benefit(h) for h in ("North", "South")],
        contrast=gain("contrast"),
        fast=gain("fast"),
        thermal=gain("local", ch="thermal"),
        thermal_held=benefit(ch="thermal"),
        shift=gain("contrast", shift=1),
        deep=gain("contrast", "H_ge150"),
        q=gain("contrast", "Q90"),
    )
    gates = dict(
        skill=gains["held"] >= 0.05,
        robust=sum(x > 0 for x in gains["blocks"]) >= 4
        and min(gains["hemispheres"]) > 0,
        contrast=gains["contrast"] >= 0.10,
        fast=gains["fast"] >= 0.05,
        thermal=gains["thermal"] >= 0.05 and gains["thermal_held"] > 0,
        spatial=min(gains["shift"], gains["deep"], gains["q"]) > 0,
    )
    missing = dict(
        power=1 - retention("P72", "local"),
        contrast=1 - retention("P72", "contrast"),
        thermal=1 - retention("P72", "local", ch="thermal"),
        held=1 - held(72),
    )
    if all(gates.values()):
        decision = "A"
    elif (
        missing["power"] >= 0.2
        and missing["contrast"] >= 0.25
        and missing["thermal"] >= 0.1
        and missing["held"] >= 0.2
    ):
        decision = "B"
    elif missing["thermal"] < 0.1 and missing["contrast"] < 0.25:
        decision = "C"
    else:
        decision = "D"
    out.mkdir()
    p.save(
        out / "decision.json",
        dict(gains=gains, gates=gates, missing=missing, outcome=decision),
    )
    cross = []
    for (n, r, ch, shift, level), z in scale.items():
        if shift or ch != "sum":
            continue
        for key in [
            "local",
            "regional",
            "departure",
            "fast",
            "inter",
            "slow",
            "loss_local",
            "loss_fast",
        ]:
            if not z.get(key):
                continue
            a, b = [float(scale[n, r, c, 0, level][key]) for c in ("A", "E")]
            total = float(z[key])
            cross.append(
                dict(
                    field=n,
                    region=r,
                    scale=level,
                    metric=key,
                    A=a,
                    E=b,
                    total=total,
                    cov=(total - a - b) / 2,
                )
            )
    table(out / "covariance.csv", cross)
    print(decision, gains, missing)


if __name__ == "__main__":
    assessment(BASE / "assessment")
