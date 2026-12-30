"""Compact, reproducible publication projection; raw reductions stay local."""

import numpy as np
from e04g6b import HEMS, D, digest, read, save
from e04g6b_compare import DAY, GULF, REF

from ssta_model.analysis.pareto import frontier


def envelope(rows):
    def peak(key):
        return np.max(abs(np.array([x[key] for x in rows])), axis=0).tolist()

    return dict(
        min_corr=min(x["corr"] for x in rows),
        variance_range=[f(x["variance"] for x in rows) for f in (min, max)],
        peak_percentiles=peak("percentiles"),
        peak_heat=peak("heat"),
        last_heat=rows[-1]["heat"],
        peak_fraction=peak("fraction"),
        peak_sign=peak("sign"),
        peak_modes=peak("mode"),
        peak_gradient=max(x["jumps"][2] for x in rows),
        extrema=peak("extrema"),
    )


def condense(record):
    out = {p: record[p] for p in ("B0", "contrast", "control")}
    for k, item in record.items():
        if "/" not in k:
            continue
        regions = item["regions"]
        out[k] = dict(
            envelope(item["rows"]),
            regions={
                name: [x["rms"], x["peak"], x["sd_rms"], x["bias"], x["sd_change"]]
                for name, x in regions.items()
            },
        )
        for name in (GULF, "Kuroshio", "Agulhas", "full_active", "limiting"):
            if name in regions and "reference" in regions[name]:
                v = regions[name]
                out[k][name] = [v[p]["lag"][0] for p in ("reference", "candidate")]
    return out


def decomposition(scopes):
    out = {}
    for scope, methods in scopes.items():
        out[scope] = {}
        for method, regions in methods.items():
            out[scope][method] = {}
            for name, x in regions.items():
                a = np.asarray(x)
                assert a.shape == ({"annual": 12, "sustained": 60}[scope], 6)
                np.testing.assert_allclose(
                    a[:, 3] ** 2, a[:, 0] ** 2 + a[:, 2] ** 2 + a[:, 5], atol=1e-24
                )
                out[scope][method][name] = [
                    len(a),
                    *np.sqrt(np.mean(a[:, :5] ** 2, axis=0)).tolist(),
                    int((a[:, 5] > 0).sum()),
                    float(a[:, 5].mean()),
                ]
    return out


def main():
    data = read(D / "measurements.json")
    raw = data["sustained"]
    vectors = {}
    for k, r in raw.items():
        t = data["trials"]["l" + k]
        vectors[k] = dict(
            workload="paired",
            scope="60",
            status="exact" if k == REF else "evaluable",
            runtime=t["wall"],
            memory=t["rss"],
            latency=t["latency"]["L0/south"]["advance"][1],
            area=r["B0"]["total"]["area"]["percent"],
            volume=r["B0"]["total"]["volume"]["percent"],
            maximum=r["B0"]["total"]["max_K"],
            contrast=r["contrast"]["total"]["area"]["percent"],
            gulf=data["gates"][k]["north/" + GULF]["p99_K"],
            peak=t["peak"],
            variability=max(
                r[h + "/B0"]["regions"]["full_active"]["sd_rms"] for h in HEMS
            ),
        )
    keys = [
        "area",
        "volume",
        "maximum",
        "contrast",
        "gulf",
        "peak",
        "variability",
        "latency",
        "memory",
    ]
    projections = {
        k: frontier(vectors, "paired", "60", minimize=["runtime", k]) for k in keys
    }
    projections["joint"] = frontier(
        vectors, "paired", "60", minimize=["runtime", *keys]
    )
    out = {
        k: data[k]
        for k in (
            "rows",
            "views",
            "historical_pin",
            "trials",
            "screens",
            "evidence",
            "gates",
        )
    }
    out.update(
        sustained_views=projections,
        sustained_vectors=vectors,
        full_digest=digest(D / "measurements.json"),
        machine=data["identity"]["a" + REF]["precision"],
        artifacts=data["identity"]["a" + REF]["artifacts"],
        trial_drivers={
            k: v["artifacts"]["e04g6b.py"] for k, v in data["identity"].items()
        },
        calendar=dict(
            start="2008-02",
            annual_end="2009-01",
            sustained_end="2013-01",
            stress_endpoint="2010-03-01",
        ),
        policy="Strict Stream float64 ABA, CFL 0.50; suffix hours; S scientific LU64-12; yH historical native CG64 12h/0.25",
        base=read(D / "declaration.json")["base"],
        decisions={
            REF: "Exact interactive and scientific D50",
            DAY: "Daily control for splitting error only",
            "SX1-12": "Carry to sharp-input testing: high fidelity",
            "SX1-24": "Carry to sharp-input testing: exploratory speed only",
            "other": "No additional mode; see report for comparisons and noise",
        },
    )
    out["evidence"]["measurements.json"] = out["full_digest"]
    for k in ("annual", "sustained"):
        out[k] = {n: condense(v) for n, v in data[k].items()}
    out["interaction"] = decomposition(data["interaction"])
    save(D / "results.json", out)


if __name__ == "__main__":
    main()
