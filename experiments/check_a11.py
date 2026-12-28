"""Cross-check archived outputs after rendering; do not rewrite any stage."""

import numpy as np
import pandas as pd
from a11 import D, read, save

from ssta_model.analysis.ecco_statistics import gate
from ssta_model.analysis.finite_record import design


def check():
    def data(name):
        return pd.read_csv(D / (name + ".csv"))

    t = data("draws")
    p = data("patterns")
    assert len(t) == 504 and len(p) > 0
    assert np.isfinite(p[["overlap", "error", "matched"]]).all().all()
    assert len(read(D.parents[1] / "configs/a11_evidence.json")["cases"]) == 21
    assert len(read(D / "decision.json")["claims"]) == 14
    for name in ["history", "structure", "calibration", "inference"]:
        for ext in [".pdf", ".png", "_preview.png"]:
            assert (D / "figures" / (name + ext)).stat().st_size > 1000
    effects = {}
    for domain in ["Q120", "Q90"]:
        full = data("influence").query("domain==@domain and fit=='full'").iloc[0]
        effects[domain] = {}
        for fit in ["refit", "fixed"]:
            a = t.query("domain==@domain and fit==@fit")
            assert a.one.sum() == 3125 and a.two.sum() == 125
            for key in ["B_mean", "E_mean", "B0", "ECCO"]:
                for scale in ["local", "region", "departure"]:
                    metric = key + "_gap_" + scale
                    if fit == "refit":
                        gate(
                            np.average(a[metric], weights=a.one), 0.8 * full[metric], 1
                        )
            for width in ["one", "two"]:
                valid = a[(a[width] > 0) & a.B_mean_ratio_local.notna()]
                effects[domain][fit + "_" + width] = dict(
                    minimum_share=valid.B_mean_share.min(),
                    regional_better=np.average(
                        valid.B_mean_ratio_region > valid.B_mean_ratio_local,
                        weights=valid[width],
                    ),
                    closer_to_unity=np.average(
                        abs(valid.B_mean_ratio_region - 1)
                        < abs(valid.B_mean_ratio_local - 1),
                        weights=valid[width],
                    ),
                    valid_mass=int(valid[width].sum()),
                    positive_net_margin=np.average(
                        a.local_margin_ocean_net > 0, weights=a[width]
                    ),
                )
    # Absolute gaps need not commute with averaging when signed gaps switch.
    x = np.array([0.0, 0, 0, 1, 2])
    raw = design(1)[0]
    gap = x[raw].var(1) - x[::-1][raw].var(1)
    gate(gap.mean(), 0, 1)
    assert abs(gap).mean() > 0.1
    s = data("spatial_null").query("kind=='unrelated' and months==60 and rank==5")
    uplift = s.matched - s.ordered
    assert uplift.mean() > 5 * uplift.sem()
    z = data("selection").query("months==60")
    assert (z.best - z.fresh).mean() > 5 * (z.best - z.fresh).sem()
    save(
        D / "checks.json",
        dict(
            effects=effects,
            absolute_counterexample=abs(gap).mean(),
            matching_uplift=uplift.mean(),
            se=uplift.sem(),
            fresh_mean=z.fresh.mean(),
            fresh_se=z.fresh.sem(),
        ),
    )


if __name__ == "__main__":
    check()
