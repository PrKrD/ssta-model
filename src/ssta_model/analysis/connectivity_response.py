"""Fixed-support, offline diagnostics for the A02c pair. No solver entry points."""

from pathlib import Path

import numpy as np
import xarray as xr
from scipy.sparse import csr_matrix
from scipy.sparse.csgraph import dijkstra

from . import connectivity_pair as p
from . import ecco_comparison as q
from . import variability as stat

PAIR = p.OUT / "pair"
MODES = ["legacy", "corrected"]


def distances(meta):
    """Minimum great-circle separation and cardinal wet-pair graph distances."""
    lat, lon = [np.deg2rad(meta[k].ravel()) for k in ["latitude", "longitude"]]
    active = meta["all"].ravel()
    seeds = np.flatnonzero(meta["donors"] | meta["receivers"])

    def km(i, j):
        a = (
            np.sin((lat[i] - lat[j]) / 2) ** 2
            + np.cos(lat[i]) * np.cos(lat[j]) * np.sin((lon[i] - lon[j]) / 2) ** 2
        )
        return 12742 * np.arcsin(np.sqrt(np.clip(a, 0, 1)))

    geo = np.min([km(i, slice(None)) for i in seeds], axis=0)
    nb = meta["neighbour"].reshape(4, -1)
    use = (nb >= 0) & (meta["wet"].reshape(nb.shape) > 0) & active & active[nb]
    i = np.where(use)[1]
    j = nb[use]
    graph = csr_matrix((km(i, j), (i, j)), shape=(len(lat),) * 2)
    assert (graph != graph.T).nnz == 0

    def shortest(unweighted):
        return dijkstra(graph, indices=seeds, min_only=True, unweighted=unweighted)

    return geo[active], shortest(False)[active], shortest(True)[active]


def distribution(x, a, v):
    """Equal dates, area-weighted absolute quantiles; x time by cell."""
    w = np.broadcast_to(a, x.shape).ravel()
    z = abs(x.ravel())
    order = np.argsort(z)
    c = np.cumsum(w[order])
    quant = z[
        order[np.searchsorted(c, c[-1] * np.array([0.5, 0.9, 0.95, 0.99, 0.999]))]
    ]
    return dict(
        mean=x.mean(),
        mae=z.mean(),
        signed_area=x.mean(0) @ a / a.sum(),
        mae_area=abs(x).mean(0) @ a / a.sum(),
        area_rms=np.sqrt((x * x).mean(0) @ a / a.sum()),
        volume_rms=np.sqrt((x * x).mean(0) @ v / v.sum()),
        peak=z.max(),
        p50_90_95_99_999=quant.tolist(),
    )


def extent(x, a, geo, graph, steps, thresholds):
    result = {}
    for t in thresholds:
        m = x > t
        reach = m & np.isfinite(steps)
        result[str(t)] = dict(
            count=m.sum(),
            area=a[m].sum(),
            geo_km=geo[m].max(initial=0),
            wet_km=graph[reach].max(initial=0),
            edges=steps[reach].max(initial=0),
            unreachable=(m & ~reach).sum(),
        )
    return result


def spatial(meta, x, y, paths, out):
    active = meta["all"]
    a, v = [meta[k][active] for k in ["area", "volume"]]
    geo, graph, steps = distances(meta)
    groups = {
        k: meta[k][active]
        for k in [
            "all",
            "donors",
            "receivers",
            "rapid",
            "O02",
            "Q120",
            "Q90",
            "lt50",
            "mid",
            "ge150",
            "outside_boxes",
            "North Atlantic",
            "North Pacific",
        ]
    }
    groups.update(
        core=meta["cell_class"][active] == 2,
        union=steps == 0,
        coastal=meta["coast_km"][active] < 100,
        interior=meta["coast_km"][active] >= 100,
    )
    for low, high in [(0, 1), (1, 2), (2, 5), (5, 10), (10, np.inf)]:
        groups[f"edges_{low}_to_{high}"] = (
            (steps > low) & (steps <= high) & np.isfinite(steps)
        )
    for row in paths:
        for role in ["donor", "receiver"]:
            groups[str(row[role])] = np.flatnonzero(active) == row[role]
    d = y - x
    peak = abs(d).max(0)
    thresholds = p.read(PAIR / "declaration.json")["plan"]["thresholds_K"]
    result = {}
    for name, m in groups.items():
        if not m.any():
            continue

        def stats(z):
            return distribution(z, a[m], v[m])

        rms = np.sqrt((d[:, m] ** 2).mean(0))
        sd = x[:, m].std(0)
        result[name] = dict(
            cells=m.sum(),
            area=a[m].sum(),
            volume=v[m].sum(),
            pooled=stats(d[:, m]),
            legacy_sd=np.sqrt(np.average(sd**2, weights=a[m])),
            relative_flags=(rms >= 0.1 * sd).sum(),
            variance_change=np.average(y[:, m].var(0) - x[:, m].var(0), weights=a[m]),
            monthly=[stats(z[None, m]) for z in d],
            ever=extent(peak[m], a[m], geo[m], graph[m], steps[m], thresholds),
        )
    result["monthly_extent"] = [
        extent(abs(z), a, geo, graph, steps, thresholds) for z in d
    ]
    result["seasonal_rms"] = {
        k: distribution(d[np.isin((np.arange(60) + 1) % 12 + 1, g)], a, v)["area_rms"]
        for k, g in q.SEASONS.items()
    }
    result["pathways"] = [row.copy() for row in paths]
    for row in result["pathways"]:
        for role in ["donor", "receiver"]:
            idx = np.flatnonzero(active) == row[role]
            row[role + "_series"] = d[:, idx].ravel().tolist()
            row[role + "_legacy"] = x[:, idx].ravel().tolist()
    np.savez_compressed(
        out / "propagation.npz",
        index=np.flatnonzero(active),
        months=p.MONTHS,
        delta_K=d,
        peak_K=peak,
        geo_km=geo,
        wet_km=graph,
        edges=steps,
        first=np.where(peak > 1e-8, (abs(d) > 1e-8).argmax(0) + 1, 0),
    )
    return result


def moments(x, obs, w):
    """Population moments. Regional and local series use the same fixed weights."""
    w = w / w.sum()
    result = {}
    for key, (v, weights) in q.scales(x, w).items():
        ref = q.scales(obs, w)[key][0]
        var = weights @ v.var(0)
        result[key] = dict(
            variance=var,
            sd=np.sqrt(var),
            correlation=weights @ q.corr(v, ref),
            crmse=np.sqrt(weights @ (v - ref).var(0)),
            season=[
                weights @ v[np.isin((q.ALL + 1) % 12 + 1, g)].var(0)
                for g in q.SEASONS.values()
            ],
            **{f"r{k}": weights @ q.corr(v[:-k], v[k:]) for k in q.LAGS},
        )
    local, regional = [result[k]["variance"] for k in ["local", "regional"]]
    departure = (x - (x @ w)[:, None]).var(0) @ w
    np.testing.assert_allclose(local, regional + departure, atol=2e-15, rtol=2e-14)
    return dict(
        **result,
        departure=departure,
        coherence=regional / local,
        closure=local - regional - departure,
    )


def comparison(x, y, obs, a, v):
    data = {
        name: moments(t, obs, a)
        for name, t in zip([*MODES, "Argo"], [x, y, obs], strict=True)
    }
    xx, yy, oo = [data[k]["local"]["variance"] for k in [*MODES, "Argo"]]
    return dict(
        **data,
        cells=len(a),
        area=a.sum(),
        volume=v.sum(),
        gap_fraction=(yy - xx) / (oo - xx) if abs(oo - xx) > 1e-15 else None,
        delta=distribution(y - x, a, v),
        regional_delta=data["corrected"]["regional"]["variance"]
        - data["legacy"]["regional"]["variance"],
        local_delta=yy - xx,
    )


def observations(active, x, y, out):
    geometry, _ = p.cases.context(Path("."), "observations")
    geom, cells, a, groups, weights, _ = geometry
    v = weights.sum(1).A1
    original, _, (full, _) = p.cases.resolve(Path("."), "B0", geometry, native=True)
    control, _, _ = p.cases.resolve(Path("."), "B_control", geometry, native=True)
    split = active.size
    np.testing.assert_array_equal(full[1:, :split][:, active.ravel()], x)
    full[1:, :split][:, active.ravel()] = y
    corrected = stat.aggregate_model(weights, full, geom["active"])[1:]
    with xr.open_dataset(p.cases.OBSERVATIONS) as ds:
        ii = stat.calendar_window(ds.time.values.astype("datetime64[M]"), "2008-02", 60)
        obs = ds.theta_prime_candidate.values.reshape(180, -1)[ii][:, cells]
    saved = p.B / "response/statistics.json"
    assert p.checksum(saved) == p.read(p.B / "integrity.json")[str(saved)]
    historical = p.read(saved)
    results = {}
    for key, m in groups.items():
        # Replay the original amplitude route before comparing the two branches.
        for values, old in [(original, "B0"), (obs, "Argo_A")]:
            replay = stat.amplitude(values[:, m], a[m])["summary"]
            for metric in [
                "area_mean_local_variance_K2",
                "regional_mean_temporal_variance_K2",
                "regional_acf",
                "area_mean_local_acf",
            ]:
                np.testing.assert_allclose(
                    replay[metric], historical[old][key][metric], atol=2e-15, rtol=1e-13
                )
        res = comparison(original[:, m], corrected[:, m], obs[:, m], a[m], v[m])
        res["control"] = moments(control[:, m], obs[:, m], a[m])
        res["pattern_r"] = {
            name: stat.pattern_correlation(data[:, m].var(0), obs[:, m].var(0), a[m])
            for name, data in zip(MODES, [original, corrected], strict=True)
        }
        results[key] = res
    np.savez_compressed(
        out / "O02.npz",
        cell=cells,
        delta_K=corrected - original,
        delta_variance=corrected.var(0) - original.var(0),
    )
    return results


def matched(active, means, states, out):
    d = xr.load_dataset(p.Q)
    nodes = np.searchsorted(np.flatnonzero(active), d.node.values)
    np.testing.assert_array_equal(np.flatnonzero(active)[nodes], d.node)
    np.testing.assert_array_equal(states[0][:, nodes], d.B0_native.values[1:])
    # Repeat Q3's exact contraction order on the original selected nodes.
    series = []
    for mode, mean, state in zip(MODES, means, states, strict=True):
        prior = np.vstack([np.zeros(len(nodes)), state[:, nodes]])
        t = ((prior[1:] + prior[:-1]) / 2) * q.DT[:, None] / q.DT[:, None]
        for i in [0, 12]:
            with np.load(PAIR / mode / (p.MONTHS[i] + ".npz")) as z:
                dense = z["dense"][:, nodes]
                seconds = np.full(len(dense) - 1, 43200.0)
                assert seconds.sum() == q.DT[i]
                t[i] = seconds @ ((dense[:-1] + dense[1:]) / 2) / q.DT[i]
        np.testing.assert_allclose(t, mean[:, nodes], atol=2e-14, rtol=0)
        if mode == "legacy":
            np.testing.assert_array_equal(t, d.B_native_mean.values)
        series.append(t @ d.model_map.values.T)
    np.testing.assert_array_equal(series[0], d.B_mean.values)
    saved = p.read(p.Q.parent / "states.json")
    results = {}
    for key, m in [
        ("fractional_reference", np.ones(120, bool)),
        ("fractional_reference_whole", d.complete.values.astype(bool)),
    ]:
        a = d.area.values[m]
        replay = q.states(d.isel(cut=0, cell=np.flatnonzero(m)))
        for scale in ["local", "regional"]:
            for name in ["B_mean", "Argo"]:
                np.testing.assert_equal(
                    replay[scale]["states"][name]["variance"],
                    saved[key][scale]["states"][name]["variance"],
                )
        x, y, obs = [q.prime(z[:, m], q.ALL) for z in [*series, d.Argo.values]]
        res = comparison(x, y, obs, a, a * d.model_H.values[m])
        for scale in ["local", "regional"]:
            prior = saved[key][scale]
            for metric in ["variance", "sd", "r1", "r3", "r6", "r12", "season"]:
                np.testing.assert_allclose(
                    res["legacy"][scale][metric],
                    prior["states"]["B_mean"][metric],
                    atol=2e-15,
                    rtol=1e-13,
                )
            for metric in ["correlation", "crmse"]:
                np.testing.assert_allclose(
                    res["legacy"][scale][metric],
                    prior["pairs"]["B_mean-Argo"][metric],
                    atol=2e-15,
                    rtol=1e-13,
                )
        results[key] = res
    np.savez_compressed(
        out / "Q3.npz", cell=d.cell.values, delta_K=series[1] - series[0]
    )
    return results


def analyse(out):
    for k, v in p.read(PAIR / "receipt.json").items():
        assert p.checksum(k) == v, k
    inputs = p.read(PAIR / "declaration.json")["inputs"]
    for k in [
        p.Q,
        p.Q.parent / "states.json",
        p.A / "north.npz",
        p.A / "geometry.json",
    ]:
        assert p.checksum(k) == inputs[str(k)]
    out.mkdir()
    with np.load(p.A / "north.npz") as f:
        meta = dict(f)
    active = meta["all"]
    paths = p.read(p.A / "geometry.json")["paths"]
    states, means = [], []
    for name in MODES:
        endpoints = []
        sampled = []
        for month in p.MONTHS:
            with np.load(PAIR / name / (month + ".npz")) as data:
                endpoints.append(data["endpoint"])
                sampled.append(data["mean"])
        states.append(np.array(endpoints))
        means.append(np.array(sampled))
    p.save(out / "spatial.json", spatial(meta, *states, paths, out))
    p.save(out / "O02.json", observations(active, *states, out))
    p.save(out / "Q3.json", matched(active, means, states, out))


def audit_pair(out):
    rows = [p.read(PAIR / (m + ".json")) for m in p.MONTHS]
    assert [r["month"] for r in rows] == list(p.MONTHS)
    fixed = p.read(Path("runs/a02b/sealed/fixed_states.json"))["north"]["ledger"]
    for snapshot in fixed:
        row = rows[list(p.MONTHS).index(snapshot["month"])]
        for key, source in [
            ("direct_trace_K", "delta_K"),
            ("direct_work", "delta_half_square_K2_m3_s"),
        ]:
            np.testing.assert_array_equal(
                row["common"][key], [face[source] for face in snapshot["faces"]]
            )
    for i, r in enumerate(rows):
        check = r["reproduction"]
        assert np.datetime64(check["date"]) == p.cases.DATES[i + 1]
        assert check["samples"] == {0: 59, 12: 57}.get(i, 1)
        assert all(not any(e.values()) for e in check.values() if isinstance(e, dict))
        assert not r["process_K_day"]["incoming_subsurface_heating"]["maximum"]
        for k in ["atmospheric_heating", "ekman_heating"]:
            assert not r["process_K_day"][k]["maximum"]
        for k in [
            "coupling_pieces",
            "coupling_dt_seconds",
            "advection_substeps",
            "advection_max_absolute_face_CFL",
        ]:
            assert r["legacy"]["budget"][k] == r["corrected"]["budget"][k]
        assert (
            r["legacy"]["exchange"]["import_J"]
            == r["corrected"]["exchange"]["import_J"]
        )
    p.save(out / "legacy.json", {r["month"]: r["reproduction"] for r in rows})
    result = {}
    for mode in MODES:
        cases = [r[mode] for r in rows]
        peaks = {
            k: max(c[k] for c in cases) for k in cases[0] if k.startswith("maximum_")
        }
        peaks["minimum_K"] = min(c["minimum_K"] for c in cases)
        peaks["monthly_relative"] = max(
            c["budget"]["whole_step_relative_budget"] for c in cases
        )
        peaks["closure_ratio"] = max(
            c["performance"]["maximum_cell_closure_tolerance_ratio"] for c in cases
        )
        for group in ["budget", "exchange"]:
            peaks[group] = {
                k: sum(c[group][k] for c in cases)
                for k in cases[0][group]
                if k.endswith("_J")
            }
        result[mode] = peaks
    work = np.array([r["common"]["direct_work"] for r in rows])
    result.update(
        direct_work_mean=work.mean(0).tolist(),
        direct_work_min=work.min(0).tolist(),
        direct_work_max=work.max(0).tolist(),
        direct_count=(work != 0).sum(0).tolist(),
        delta_half_square=[
            r["corrected"]["half_square"] - r["legacy"]["half_square"] for r in rows
        ],
    )
    p.save(out / "budgets.json", result)


def saved_times(active, out):
    summary = []
    for i, m in enumerate(p.MONTHS):
        dense = i in (0, 12)
        x, y = [
            np.load(PAIR / name / (m + ".npz"))[
                "dense" if dense else "endpoint"
            ].reshape(-1, active.sum())
            for name in MODES
        ]
        for j, z in enumerate(y - x):
            date = (
                (p.cases.DATES[i] + np.timedelta64(12 * j, "h"))
                if dense
                else p.cases.DATES[i + 1]
            )
            summary.append(
                dict(
                    date=str(date),
                    maximum=abs(z).max(),
                    index=np.flatnonzero(active)[np.argmax(abs(z))],
                    count=(abs(z) > 1e-8).sum(),
                )
            )
    p.save(out / "saved_times.json", summary)
