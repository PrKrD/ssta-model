"""Independent generated records versus repeated draws of each fitted record."""

import sys

import numpy as np
from a11 import PLAN, D, read
from analyse_a04b import table

from ssta_model.analysis import finite_record as fr


def run(bench):
    read(D / "baseline.json")
    rng = np.random.default_rng(PLAN["seed"])
    records = []
    N = 40 if bench else PLAN["replicates"]
    for months in PLAN["records"]:
        n = months // 12
        c = fr.calendar(months)
        for phi in [0, 0.35, 0.85]:
            sigma = phi ** abs(np.subtract.outer(np.arange(months), np.arange(months)))
            expected = np.trace(c @ sigma @ c.T) / months
            a, b = fr.ar(rng, months, phi, (2, N))
            for rho, scale in [(0, 1), (0.65, 1), (0.65, 0.5)]:
                x = scale * (rho * a + np.sqrt(1 - rho * rho) * b)
                y = np.stack([a, x], 1) @ c.T
                fit = y.reshape(N, 2, n, 12)
                emp = y.var(-1)
                for width in [1, 2]:
                    if n == 5:
                        _, vectors, mult = fr.design(width)
                        p = vectors / n
                    else:
                        mult = np.ones(499, int)
                    gram = (fit @ fit.swapaxes(-1, -2)) / 12

                    def calc(mat):
                        return (
                            mat.reshape(-1, n * n)
                            @ fr.quadratic(p).reshape(len(p), -1).T
                        ).reshape(N, 2, -1)

                    if n == 5:
                        refit = calc(gram)
                        fixed = (
                            np.diagonal(gram, axis1=-2, axis2=-1) @ p.T
                            - (fit.mean(-1) @ p.T) ** 2
                        )
                    else:
                        fixed = np.empty((N, 2, 499))
                        refit = np.empty_like(fixed)
                        for start in range(0, N, 50):
                            ix = slice(start, start + 50)
                            length = len(gram[ix])
                            starts = rng.integers(
                                n, size=(length * 499, (n + width - 1) // width)
                            )
                            p = (
                                (
                                    fr.ordered(n, width, starts)[..., None]
                                    == np.arange(n)
                                )
                                .mean(1)
                                .reshape(length, 499, n)
                            )
                            second = np.diagonal(
                                gram[ix], axis1=-2, axis2=-1
                            ) @ p.swapaxes(1, 2)
                            refit[ix] = second - np.einsum(
                                "abij,aki,akj->abk", gram[ix], p, p, optimize=True
                            )
                            fixed[ix] = (
                                second - (fit[ix].mean(-1) @ p.swapaxes(1, 2)) ** 2
                            )
                    for method, res in [("fixed", fixed), ("refit", refit)]:
                        for target, z, truth, point in [
                            ("variance", res[:, 0], 1, emp[:, 0]),
                            (
                                "gap",
                                res[:, 1] - res[:, 0],
                                scale**2 - 1,
                                emp[:, 1] - emp[:, 0],
                            ),
                        ]:
                            lo, hi = np.percentile(
                                np.repeat(z, mult, axis=1), [2.5, 97.5], axis=1
                            )
                            covered = (lo <= truth) & (truth <= hi)
                            row = dict(
                                months=months,
                                phi=phi,
                                shared=rho,
                                scale=scale,
                                width=width,
                                fit=method,
                                target=target,
                                N=N,
                                truth=truth,
                                trace=expected,
                                estimate=point.mean(),
                                estimate_se=point.std() / np.sqrt(N),
                                centre=np.average(z, axis=1, weights=mult).mean(),
                                mean_width=(hi - lo).mean(),
                                mean_corr=np.mean(fr.corr(y[:, 0].T, y[:, 1].T)),
                                ratio_sd=np.std(emp[:, 1] / emp[:, 0]),
                            )
                            for k, flag in [
                                ("coverage", covered),
                                ("below", hi < 0),
                                ("above", lo > 0),
                                ("positive_point", point > 0),
                            ]:
                                row[k] = flag.mean()
                                row[k + "_se"] = flag.std() / np.sqrt(N)
                            records.append(row)
        print(months, len(records))
    if not bench:
        table(D / "coverage.csv", records)


def spatial(bench):
    rng = np.random.default_rng(PLAN["seed"] + 1)
    rows = []
    w = np.ones(24) / 24
    for n in PLAN["records"]:
        c = fr.calendar(n)
        for i in range(5 if bench else PLAN["spatial_replicates"]):

            def axes():
                return np.linalg.qr(rng.normal(size=(24, 2)))[0].T

            u = axes()

            def draw(v):
                a = fr.ar(rng, n, 0.35, (26,)).T
                noise = (
                    a[:, 2:]
                    @ np.linalg.cholesky(
                        0.5 ** abs(np.subtract.outer(np.arange(24), np.arange(24)))
                    ).T
                )
                return fr.basis(
                    c @ ((a[:, :2] * np.sqrt([2, 1.95])) @ v + 0.3 * noise), w, 5
                )

            first, lam, total = draw(u)
            for tag, v in [
                ("truth", u),
                ("shared", draw(u)[0]),
                ("unrelated", draw(axes())[0]),
            ]:
                for k in [1, 2, 5]:
                    if k > len(v):
                        continue
                    r = fr.compare(first[:k], v[:k], w)
                    rows.append(
                        dict(
                            months=n,
                            trial=i,
                            kind=tag,
                            rank=k,
                            lambda1=lam[0],
                            lambda2=lam[1],
                            fraction=lam[:k].sum() / total,
                            **{j: r[j] for j in ["matched", "ordered", "overlap"]},
                        )
                    )
    if not bench:
        table(D / "spatial_null.csv", rows)
    rng = np.random.default_rng(PLAN["seed"] + 2)
    choices = []
    for n in PLAN["records"]:
        for _ in range(1 if bench else 20):

            def scores():
                y = fr.ar(rng, n, 0.35, (100, 9)) @ fr.calendar(n).T
                return fr.corr(y[:, 0:1].T, y[:, 1:].T).T

            a, b = scores(), scores()
            for u, v in zip(a, b):
                choices.append(
                    dict(months=n, first=u[0], best=u.max(), fresh=v[u.argmax()])
                )
    if not bench:
        table(D / "selection.csv", choices)


if __name__ == "__main__":
    bench = sys.argv[1] == "bench"
    run(bench)
    spatial(bench)
