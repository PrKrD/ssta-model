"""Cross-check scales, co-support, Appendix 3 and frozen decision criteria."""

import csv
from pathlib import Path

import numpy as np
import xarray as xr
from a08 import G2, D, G, check, read, save
from analyse_a04b import table
from analyse_a08 import geometry

from ssta_model.analysis import transport_sampling as s
from ssta_model.analysis.unreconstructed_response import common_geometry


def rows(name):
    with (D / (name + ".csv")).open() as f:
        return list(csv.DictReader(f))


def main():
    w, vol, groups, wet, _, labels = geometry()
    z = xr.open_dataset(G / "residual_products.nc")
    ok = z.primary_support.values.astype(bool)
    d = z.interval_days.values
    r, a, e = [z[k].values for k in ["B", "term_advection", "term_exchange"]]
    results = rows("observed_metrics")
    index = {
        (
            i["kind"],
            int(i["scale"]),
            int(i["shift"]),
            i["region"],
            i["period"],
            int(i["span"]),
            i["term"],
        ): i
        for i in results
        if i["lag"] == "base"
    }

    def get(kind="native", n=1, j=0, region="Global", period="all", span=1, term="AE"):
        return {
            k: float(v)
            for k, v in index[kind, n, j, region, period, span, term].items()
            if k
            in [
                "b",
                "corr",
                "centred",
                "fraction",
                "varT",
                "boxes",
                "samples",
                "minimum",
                "cov",
            ]
        }

    audit = []
    for region, ba, lo, hi in zip(
        ["Global", "H_lt50", "H_50_150", "H_ge150"],
        [-0.028, -0.275, -0.039, -0.004],
        [-0.049, -0.334, -0.059, -0.028],
        [-0.031, -0.312, -0.040, -0.009],
        strict=True,
    ):
        c = np.array(
            read(G2 / "observed_covariance_diagnosis.json")["budgets"]["B"][region][
                "signed_covariance_K2_day2"
            ]
        )
        x = get(region=region, term="A")
        y = get(region=region)
        check(x["b"], 1 + c[4, 1] / c[1, 1], atol=1e-10)
        num = c[4, 1] + c[4, 2]
        den = c[1, 1] + 2 * c[1, 2]
        check(y["b"], 1 + num / (den + c[2, 2]), atol=1e-10)
        upper = read(G / "term_statistics.json")["exchange"][region]["RMS_K_day"] ** 2
        check(
            [x["b"], 1 + num / den, 1 + num / (den + upper)], [ba, lo, hi], atol=0.001
        )
        audit.append(
            dict(
                region=region,
                horizontal=x["b"],
                lower=1 + num / den,
                upper=1 + num / (den + upper),
                paired=y["b"],
                varianceE=c[2, 2],
            )
        )
    table(D / "appendix.csv", audit)
    tests = []
    for period in ["all", "block0", "block1", "block2"]:
        for kind, n, j, span in [
            ("box", n, j, 1) for n in [2, 4, 8] for j in [0, 1]
        ] + [("native", 1, 0, span) for span in [2, 3, 6]]:
            b = get(kind, n, j, period=period, span=span)
            f = get(
                "matched" if n > 1 else "matched_time", n, j, period=period, span=span
            )
            gain = abs(1 - f["b"]) - abs(1 - b["b"])
            dr = b["corr"] - f["corr"]
            reduction = 1 - b["centred"] / f["centred"]
            tests.append(
                dict(
                    period=period,
                    n=n,
                    j=j,
                    span=span,
                    b=b["b"],
                    gain=gain,
                    dr=dr,
                    reduction=reduction,
                    area=b["fraction"],
                    passed=gain >= 0.2
                    and b["b"] >= 0.2
                    and dr >= 0.1
                    and reduction >= 0.1
                    and b["fraction"] >= 0.25
                    and b["boxes"] >= 10
                    and b["samples"] >= 24,
                )
            )
    assert not any(i["passed"] for i in tests)
    table(D / "criteria.csv", tests)
    # Independent aggregation from archived labels and weights.
    masks = []
    for j in [0, 1]:
        ids, _, _ = s.boxes(labels[j][3], ok & wet, 8, w)
        masks.append(np.isin(np.arange(len(w)), ids))
        for n in [2, 4, 8]:
            ids, op, total = s.boxes(labels[j][n.bit_length() - 1], masks[j], n, w)
            assert len(ids) == masks[j].sum()
            check(vol[ids].sum(), (op @ (vol / w)) @ total)
            for k, t in [("A", a), ("AE", a + e)]:
                q = s.moments((op @ (r + t).T).T, (op @ t.T).T, d, total)
                for key, val in get("nested", n, j, term=k).items():
                    if key != "fraction":
                        check(q[key], val, atol=1e-12)
    both = masks[0] & masks[1]
    extra = []
    for k, t in [("A", a), ("AE", a + e)]:
        extra.append(
            dict(
                method="intersection fine",
                term=k,
                area=w[both].sum(),
                **s.moments((r + t)[:, both], t[:, both], d, w[both]),
            )
        )
    # Same E3 face graph, four supported wet directions; local H not parcel depth.
    _, _, _, _, _, op = common_geometry(Path("."))
    face = []
    for h in ["north", "south"]:
        p = f"runs/a02/sealed/{h}.npz"
        assert p in read(D / "declaration.json")["inputs"]
        z = np.load(p)
        length = z["supported_length_m"].reshape(4, -1)
        flux = z["outward"].reshape(4, -1)
        area = length * z["depth"].ravel()
        u = np.divide(abs(flux), area, out=np.full_like(flux, np.nan), where=area > 0)
        face.append(
            s.crossing(u[:2].mean(0), u[2:].mean(0), z["latitude"].ravel(), 1, d.mean())
        )
    proxy = op @ np.concatenate(face)
    for n in [1, 2, 4, 8]:
        _, m, total = s.boxes(
            labels[0][n.bit_length() - 1], ok if n == 1 else ok & wet, n, w
        )
        chi = (m @ (proxy * vol / w)) / (m @ (vol / w)) / n
        t = a + e
        for c in range(4):
            keep = np.isfinite(chi) & (np.digitize(chi, [0.25, 0.5, 1]) == c)
            if keep.any():
                extra.append(
                    dict(
                        method=f"face {n} chi{c}",
                        term="AE",
                        area=total[keep].sum(),
                        **s.moments(
                            (m[keep] @ (r + t).T).T, (m[keep] @ t.T).T, d, total[keep]
                        ),
                    )
                )
    table(D / "support.csv", extra)
    save(
        D / "decision.json",
        dict(
            outcome="B",
            comparisons=len(tests),
            passed=0,
            intersection=both.sum(),
            area=w[both].sum(),
            interpretation="Persistent diagnostic mismatch, not identified circulation error",
        ),
    )


if __name__ == "__main__":
    main()
