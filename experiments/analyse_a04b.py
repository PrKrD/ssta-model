"""Reproduce A03 and A04a screens, summarize matched endpoint exposures."""

import csv
import json
from pathlib import Path

import a03
import numpy as np
from a04b import BASE, DEC

from ssta_model.analysis import connectivity_pair as p
from ssta_model.analysis import exposure_structure as es
from ssta_model.analysis import spatial_temporal as st
from ssta_model.data.prepare import checksum


def table(path, rows):
    with path.open("x") as out:
        w = csv.DictWriter(
            out, fieldnames=list(dict.fromkeys(k for row in rows for k in row))
        )
        w.writeheader()
        w.writerows(rows)


def structure(out):
    data, groups, b, windows, m = a03.load()
    a03.gates(data, groups, b, windows, m)
    primary = Path("runs/a03/primary")
    edges = np.load(primary / "links.npz")["edges"]
    heat = sum(
        np.load(BASE / "fixed" / (h + "_maps.npz"))["sources"]
        for h in ["north", "south"]
    )
    b.update(Atmos=heat[:, 0], Ekman=heat[:, 1], Sum=heat.sum(1))
    rows = []
    pairs = []

    def evaluate(key, fields, index, mode):
        ref = p.read(primary / (key + ".json"))
        fields = {k: st.transform(v, mode) for k, v in fields.items()}
        for shift in range(2):
            with np.load(primary / (key + f"_{shift}.npz")) as z:
                np.testing.assert_array_equal(z["lat"], data.latitude.values[index])
                np.testing.assert_array_equal(z["lon"], data.longitude.values[index])
                area = z["area"]
                links = st.subset(edges, index, len(data.cell))
                for scale, ids in zip(st.LEVELS, z["labels"], strict=True):
                    np.testing.assert_array_equal(
                        st.partition(z["lat"], z["lon"], links, scale, shift), ids
                    )
                rows.extend(
                    dict(key=key, shift=shift, **r)
                    for r in es.scales(
                        fields, z["labels"], area, ref["shift" if shift else "primary"]
                    )
                )
                if not shift:
                    pairs.extend(
                        dict(key=key, **r)
                        for r in es.increments(fields, z["lat"], z["lon"], area, links)
                    )

    for whole in [False, True]:
        z = m.isel(cell=np.flatnonzero(m.complete.values)) if whole else m
        idx = z.original_index.values
        fields = {
            k: v
            for k, v in a03.q.state_inputs(z.isel(cut=0), whole).items()
            if not k.endswith("_long")
        }
        # The complete Q90 cells share the uncut O01 operator. Do not assign
        # whole-footprint sources to the 30 clipped matches.
        if whole:
            for k in ["Atmos", "Ekman", "Sum"]:
                fields[k] = b[k][:, idx]
        evaluate("Q90" if whole else "Q120", fields, idx, "calendar")
    for name, mask in groups.items():
        if mask.any():
            for rec in [b, *windows.values()]:
                prefix = "B" if rec is b else str(len(rec["L0"]))
                evaluate(
                    prefix + "_" + name.replace(" ", "_"),
                    {k: v[:, mask] for k, v in rec.items()},
                    np.flatnonzero(mask),
                    "mean",
                )
    table(out / "scales.csv", rows)
    table(out / "increments.csv", pairs)


def main():
    assert (
        checksum(DEC)
        == "8a29606b222a5d6fe52fb393984f0b08ef38d8303de76912d0a19412ca0f2596"
    )
    a03.verify(p.read(DEC)["inputs"])
    for k in ["fixed", "dense"]:
        a03.verify(p.read(BASE / k / "receipt.json")["files"])
    out = BASE / "structure"
    out.mkdir()
    with Path("runs/a04a/final/changes.csv").open() as f:
        rows = [
            r
            for r in csv.DictReader(f)
            if r["case"] == "320"
            and r["metric"] == "final_80"
            and r["kappa"] == "1000"
            and r["u"] == "0.1"
            and r["h"] == "3"
        ]
    with Path("runs/a04a/verified/modes.jsonl").open() as f:
        modes = [json.loads(line) for line in f]
    matches = {
        (r["dx"], r["h"]): r
        for r in modes
        if r["wave"] == 320
        and r["u"] == 0.1
        and r["days"] == 30
        and r["kappa"] == 1000
        and r["order"] == "ABA"
    }
    for row in rows:
        dx = int(row["dx"])
        old = matches[dx, 6 if row["kind"] == "time" else 3]
        new = matches[dx if row["kind"] == "time" else dx // 2, 3]
        st.close(float(row["relative"]), 1 - old["final_80"] / new["final_80"])
    assert any(r["flag"] == "True" and r["dx"] == "40" for r in rows)
    assert sum(r["passed"] == "True" and r["dx"] in ["40", "20"] for r in rows) == 2
    p.save(out / "synthetic.json", rows)
    structure(out)


if __name__ == "__main__":
    main()
