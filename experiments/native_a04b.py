"""Native connected-gradient check and reproducible decision gates."""

import csv

import a03
from a04b import BASE, DEC
from analyse_a04b import table

from ssta_model.analysis import connectivity_pair as p
from ssta_model.analysis.exposure_native import diagnostics
from ssta_model.data.prepare import checksum


def main():
    assert (
        checksum(DEC)
        == "8a29606b222a5d6fe52fb393984f0b08ef38d8303de76912d0a19412ca0f2596"
    )
    a03.verify(p.read(DEC)["inputs"])
    a03.verify(p.read(BASE / "fixed/receipt.json")["files"])
    table(
        BASE / "native.csv",
        [r for h in ["north", "south"] for r in diagnostics(h, BASE / "fixed")],
    )

    def rows(name):
        with (BASE / name).open() as f:
            return list(csv.DictReader(f))

    rates = {
        (r["region"], r["window"]): r
        for r in rows("summary/rates.csv")
        if r["hemisphere"] == "both"
    }
    powers = {
        (r["key"], r["field"], r["shift"], r["scale"]): float(r["local"])
        for r in rows("structure/scales.csv")
    }
    losses = {}
    for key, field in [("Q120", "B0"), ("Q90", "B0"), ("Q90", "Sum")]:
        losses[key + field] = [
            1 - powers[key, field, s, "4"] / powers[key, field, s, "1"]
            for s in ["0", "1"]
        ]
    gates = dict(
        synthetic=any(
            r["dx"] == "40" and r["flag"] == "True"
            for r in p.read(BASE / "structure/synthetic.json")
        ),
        structure=any(min(v) >= 0.05 for v in losses.values()),
        persistent=sum(
            float(rates["Q120", "year" + str(i)]["mc"]) < 0 for i in range(1, 6)
        )
        >= 4,
        ratio=float(rates["Q120", "all"]["ratio"]) >= 0.01,
        overlap=float(rates["Q120_fast", "all"]["mc_abs"]) > 0,
    )
    p.save(BASE / "screen.json", dict(losses=losses, gates=gates))


if __name__ == "__main__":
    main()
