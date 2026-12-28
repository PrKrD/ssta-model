"""Cross-check historical spectra and known-law finite expectations."""

import numpy as np
import pandas as pd
from a12 import D, a03, read, save

from ssta_model.analysis import low_frequency as lf


def data(name):
    return pd.read_csv(D / (name + ".csv"))


def check():
    b = data("bands")
    assert b.query("n<=60").slow.isna().all()
    assert b.query("n>=120").slow.notna().all()
    np.testing.assert_allclose(
        b.total, b.fast + b.inter + b.slow.fillna(0) + b.dc, rtol=0, atol=1e-12
    )
    np.testing.assert_allclose(b.inter, b.one3 + b.three7, atol=1e-12, rtol=0)
    np.testing.assert_allclose(
        b.slow.fillna(0),
        b.seven15.fillna(0) + b.fifteen30.fillna(0) + b.thirty.fillna(0),
        atol=1e-12,
        rtol=0,
    )
    checked = 0
    for tag, label in [
        ("full", "full479"),
        ("matched", "Argo_full2004_2018"),
        ("modern", "Argo_modern2008_2018"),
    ]:
        for fit, mode in [
            ("mean", "primary_mean_removed"),
            ("linear", "linear_detrended"),
        ]:
            for x in b.query(
                "window==@tag and method=='box' and fit==@fit and scale==1 and domain in ['Global','H_ge150'] and stat!='departure'"
            ).itertuples():
                raw = read(
                    a03.L / "spectra" / label / (x.field + "_" + mode + ".json")
                )["result"]["results"][x.domain]["bands"]
                for key, band in zip(
                    ["slow", "inter", "fast"],
                    ["longer_than7yr", "1to7yr", "subannual"],
                    strict=True,
                ):
                    np.testing.assert_allclose(
                        getattr(x, key),
                        raw[band][x.stat + "_band_variance_K2"],
                        rtol=0,
                        atol=1e-12,
                    )
                    checked += 1
    assert checked == 192
    z = data("expectation").merge(
        data("recovery").query("members==1"),
        on=["months", "case", "fit", "metric"],
        validate="one_to_one",
    )
    score = abs(z.expected - z["mean"]) / z.se
    assert len(z) == 1152 and score.max() < 5
    a = (
        b.query("window=='A' and domain=='H_ge150' and fit=='mean' and stat=='local'")
        .set_index("field")
        .total
    )
    closure = (a.L0 - a.B0) / (a.Argo - a.B0)
    assert round(100 * closure, 3) == 0.852
    w = data("windows")
    assert len(w) == 8 * (35 + 30 + 25 + 20 + 10 + 1)
    for row in w.itertuples():
        assert (
            int(
                (np.datetime64(row.end, "M") - np.datetime64(row.start, "M")).astype(
                    int
                )
            )
            + 1
            == row.n
        )
    # Compare joint projection against an independent least-squares design.
    x = lf.ar(np.random.default_rng(1209), (6, 479), 0.85)
    u = np.arange(479)
    zdesign = np.column_stack([np.eye(12)[u % 12], u])
    lf.gate(
        lf.residual(x, "joint"),
        x - (zdesign @ np.linalg.lstsq(zdesign, x.T, rcond=None)[0]).T,
        1,
    )
    save(
        D / "checks.json",
        dict(
            historical=checked,
            closure=closure,
            expectations=len(z),
            max_se=score.max(),
            windows=len(w),
        ),
    )


if __name__ == "__main__":
    check()
