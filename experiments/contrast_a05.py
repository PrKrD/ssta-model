"""Supplement, not a selection gate: honest held contrast and fast-band skill."""

import numpy as np
from a05 import BASE, audit
from analyse_a05 import ALL, FOLD, HEMI, MONTH, partitions, sk, span, table, target

from ssta_model.analysis.forcing_representation import calendar_transform
from ssta_model.analysis.spatial_temporal import aggregate


def main():
    audit(BASE / "pressure", span)
    base, parts = partitions()
    fields = []
    for h in HEMI:
        folder = BASE / (h + "_pair")
        audit(folder, target)
        with np.load(folder / (h + ".npz")) as file:
            fields.append(
                (
                    file["rows"],
                    file["common"].sum(0),
                    np.load(BASE / "pressure" / (h + ".npz"))["folds"],
                )
            )
    rows = []
    for j in range(5):
        tr = ALL[FOLD != j]
        test = ALL[FOLD == j]
        a = calendar_transform(MONTH, tr)
        matched = np.zeros((3, len(test), len(base["area"])))
        for ids, y, x in fields:
            truth = a @ y
            b = sk.fit(x[j], truth, tr)
            matched[0][:, ids] = truth[test]
            for i, k in enumerate([24, 72], 1):
                matched[i][:, ids] = truth[test] - x[j, test, :k] @ b[:k]
        for region, (ids, w, labels, _) in parts.items():
            for name, f in zip(
                ["target", "P24_error", "P72_error"], matched, strict=True
            ):
                val = f[:, ids]
                out = dict(region=region, field=name, fold=j, n=len(test))
                for scale, level in enumerate([1, 2, 4, 8]):
                    q, area = aggregate(val, w, labels[0][scale])
                    out[f"ms{level}"] = np.average(np.mean(q * q, 0), weights=area)
                    out[f"fast{level}"] = np.average(
                        sk.spectrum(q)["fast"], weights=area
                    )
                rows.append(out)
    table(BASE / "held_scale.csv", rows)


if __name__ == "__main__":
    main()
