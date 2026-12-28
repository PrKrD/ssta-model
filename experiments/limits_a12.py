"""Finite expectations independent of Monte Carlo; record and support checks."""

import numpy as np
from a12 import PLAN, D, read
from analyse_a04b import table
from synthetic_a12 import PHI, truth

from ssta_model.analysis import low_frequency as lf


def expected():
    from scipy.linalg import toeplitz

    rows = []
    for n in PLAN["months"][:5]:
        t = (np.arange(n) - (n - 1) / 2) / 12
        for key, phi in PHI.items():
            r = phi ** np.arange(n)
            if key == "mix":
                r = 0.8 * 0.35 ** np.arange(n) + 0.2 * 0.99 ** np.arange(n)
            if key == "sine":
                r += 0.245 * np.cos(2 * np.pi * np.arange(n) / 240)
            basis = np.linalg.cholesky(toeplitz(r)).T
            for fit in ["mean", "calendar", "linear", "joint"]:
                p = (abs(lf.transform(lf.residual(basis, fit))) ** 2).sum(0)
                drift = (
                    abs(lf.transform(lf.residual(0.02 * t, fit))) ** 2
                    if key == "trend"
                    else np.zeros_like(p)
                )
                masks = lf.bins(n)[1] | {"total": np.ones(len(p), bool)}
                for k, v in masks.items():
                    if v.any():
                        rows.append(
                            dict(
                                months=n,
                                case=key,
                                fit=fit,
                                metric=k,
                                population=truth(key)[k],
                                random=p[v].sum(),
                                trend=drift[v].sum(),
                                expected=(p + drift)[v].sum(),
                            )
                        )
    table(D / "expectation.csv", rows)


def inventory():
    rows = []
    for key, start, n, origin, ref, state, source in [
        (
            "B0/B1/D0/D1",
            "2008-02",
            60,
            "2008-02",
            "ERA; donors RG",
            "endpoint",
            "compact common; retained ledgers",
        ),
        (
            "L0/L_control",
            "1979-02",
            479,
            "1979-02",
            "ERA",
            "endpoint",
            "compact only for full history",
        ),
        ("matched", "2004-01", 180, "1979-02", "ERA/RG", "endpoint", "common"),
        ("modern", "2008-01", 132, "1979-02", "ERA/RG", "endpoint", "common"),
        ("RG", "2004-01", 180, None, "RG", "calendar midpoint", "mapped O01-T"),
        (
            "Q3 ECCO",
            "2008-02",
            60,
            None,
            "A",
            "mean and boundaries",
            "195 native and matched",
        ),
        (
            "Annual24 and pressure/response",
            "1979-01",
            574,
            None,
            "ERA",
            "month",
            "A05 training products; not 574 ocean months",
        ),
    ]:
        t = np.datetime64(start, "M") + np.arange(n)
        lf.dates(t)
        y, c = np.unique(t.astype("datetime64[Y]"), return_counts=True)
        end = state in ["endpoint", "mean and boundaries"]
        rows.append(
            dict(
                record=key,
                first=str(t[0]),
                last=str(t[-1]),
                n=n,
                complete_years=int((c == 12).sum()),
                init=origin,
                prior_months=int(
                    t[0].astype(int) - np.datetime64(origin, "M").astype(int)
                )
                if origin
                else None,
                reference=ref,
                sampling=state,
                first_completed=str(t[0] + 1) if end else None,
                last_completed=str(t[-1] + 1) if end else None,
                missing=0,
                source=source,
            )
        )
    table(D / "inventory.csv", rows)


if __name__ == "__main__":
    read(D / "baseline.json")
    expected()
    inventory()
