"""Offline scale decomposition on fixed wet support. No fitted model parameters."""

import numpy as np
import xarray as xr
from scipy.ndimage import label
from scipy.sparse import csr_matrix
from scipy.sparse.csgraph import connected_components

from . import ecco_comparison as q
from . import long_reference as l

FLOOR = 1e-12
LEVELS = (1, 2, 4, 8, "mean")


def close(a, b):
    np.testing.assert_allclose(a, b, rtol=0, atol=1e-10, equal_nan=False)


def ratio(a, b):
    return float(a / b) if abs(b) > FLOOR else None


def transform(x, mode):
    x = np.asarray(x, float)
    if x.ndim != 2 or len(x) < 2 or not x.shape[1] or not np.isfinite(x).all():
        raise ValueError("Complete time by footprint matrix required")
    t = np.arange(len(x))
    if mode == "calendar":
        if len(x) % 12:
            raise ValueError("Whole years required")
        return x - x.reshape(-1, 12, x.shape[1]).mean(0)[t % 12]
    if mode == "mean":
        return x - x.mean(0)
    a = 2 * np.pi * t / 12
    design = {"harmonic": [np.sin(a), np.cos(a)], "linear": [t]}[mode]
    basis = np.linalg.qr(np.column_stack([np.ones(len(t)), *design]))[0]
    return x - basis @ (basis.T @ x)


def weights(area):
    a = np.asarray(area, float)
    if a.ndim != 1 or not a.size or not np.isfinite(a).all() or np.any(a <= 0):
        raise ValueError("Positive fixed area required")
    return a / a.sum()


def moments(x, w):
    x = x - x.mean(0)
    r = x @ w
    d = x - r[:, None]
    local = (x * x).mean(0) @ w
    regional = r @ r / len(r)
    departure = (d * d).mean(0) @ w
    close(local, regional + departure)
    return np.array([local, regional, departure]), r, d


def correlation(x, y, w):
    r = q.corr(x, y)
    m = np.isfinite(r)
    return ratio(w[m] @ r[m], w[m].sum())


def contrast(x, y, w, full=True):
    """Model x vs reference y. Never square a mean of cell RMSEs."""
    a, r, d = moments(x, w)
    b, s, e = moments(y, w)
    gap = b - a
    close(gap[0], gap[1] + gap[2])
    error = ((d - e) ** 2).mean(0) @ w
    el = (x - y).var(0) @ w
    er = (r - s).var()
    close(error, el - er)
    cov = (a[2] + b[2] - error) / 2
    close(cov, (d * e).mean(0) @ w)
    result = dict(
        model=a,
        reference=b,
        gap=gap,
        shares=[ratio(z, gap[0]) for z in gap[1:]],
        retention=[ratio(i, j) for i, j in zip(a, b, strict=True)],
        sd_ratio=[
            ratio(np.sqrt(i), np.sqrt(j)) if j > FLOOR else None
            for i, j in zip(a, b, strict=True)
        ],
        error=error,
        covariance=cov,
        r=ratio(cov, np.sqrt(a[2] * b[2])) if min(a[2], b[2]) > FLOOR else None,
        skill=ratio(b[2] - error, b[2]),
        amplitude=np.sqrt(b[2] / a[2]) if a[2] > FLOOR else None,
        least_squares=ratio(cov, a[2]),
        crmse=np.sqrt([el, er]),
    )
    if full:
        norm = np.sqrt(((d * d) @ w) * ((e * e) @ w))
        ok = norm > FLOOR
        result.update(
            cell_r=correlation(x, y, w),
            departure_cell_r=correlation(d, e, w),
            regional_r=correlation(r[:, None], s[:, None], np.ones(1)),
            pattern_r=(((d * e) @ w)[ok] / norm[ok]).mean() if ok.any() else None,
            pattern_n=ok.sum(),
        )
    return result


def power(x, w):
    f, z, density, _, mult = l.spectral_arrays(x)
    n = len(x)
    local = density @ w * 12 / n
    zr = z @ w
    regional = abs(zr) ** 2 * mult / n**2
    departure = (abs(z - zr[:, None]) ** 2 @ w) * mult / n**2
    close(local, regional + departure)
    p = np.column_stack([local, regional, departure])
    v, r, _ = moments(x, w)
    close(p.sum(0), v)
    band = {}
    for name, use in l.bands(f).items():
        if use.any():
            a = p[use].sum(0)
            close(a[0], a[1] + a[2])
            band[name] = dict(
                bins=np.flatnonzero(use),
                power=a,
                fraction=[ratio(j, k) for j, k in zip(a, v, strict=True)],
            )
        else:
            band[name] = None
    return dict(
        variance=v,
        coherence=ratio(v[1], v[0]),
        departure_fraction=ratio(v[2], v[0]),
        band=band,
        lag={
            k: [
                correlation(x[:-k], x[k:], w),
                correlation(r[:-k, None], r[k:, None], np.ones(1)),
            ]
            for k in (1, 12)
            if len(x) > k + 1
        },
    )


def assess(fields, area):
    w = weights(area)
    summary = {k: power(v, w) for k, v in fields.items()}
    comparisons = {}
    for k in fields:
        if k == "Argo":
            continue
        for ref in (
            ["Argo", "E_mean"] if k == "B_mean" and "E_mean" in fields else ["Argo"]
        ):
            record = contrast(fields[k], fields[ref], w)
            band = {}
            for name, v in summary[k]["band"].items():
                if v is None:
                    band[name] = None
                    continue
                x, y = v["power"], summary[ref]["band"][name]["power"]
                gap = y - x
                close(gap[0], gap[1] + gap[2])
                band[name] = dict(
                    gap=gap,
                    retention=[ratio(i, j) for i, j in zip(x, y, strict=True)],
                    total_gap_share=ratio(gap[0], record["gap"][0]),
                    contrast_share=ratio(gap[2], gap[0]),
                )
            close(sum(v["gap"] for v in band.values() if v), record["gap"])
            comparisons[k + "-" + ref] = dict(**record, band=band)
    controls = {}
    for k, c in [("B0", "B_control"), ("B0", "control"), ("L0", "L_control")]:
        if c in fields:
            delta = summary[c]["variance"] - summary[k]["variance"]
            controls[k] = dict(change=delta, regional_share=ratio(delta[1], delta[0]))
    return dict(fields=summary, pairs=comparisons, controls=controls)


def links(grid, path):
    """Shared 0.25 degree native cells on 1 degree edges. Split mixed islands."""
    cells = grid.cell.values
    lat, lon = grid.latitude.values, grid.longitude.values
    with xr.open_dataset(path) as d:
        use = np.isin(d.argo_cell.values, cells) & (d.overlap_area.values > 0)
        i = np.searchsorted(cells, d.argo_cell.values[use])
        hemi = d.hemisphere.values[use]
        row, col = np.divmod(d.native_flat_index.values[use], 1440)
        np.testing.assert_allclose(
            np.bincount(i, d.overlap_area.values[use]),
            grid.active_overlap_area.values,
            rtol=1e-12,
        )
    # Native rows descend from 90 N or 20 S. Each footprint includes half
    # tiles centred on its borders. Leave a blank separator between patches.
    y = np.rint((np.where(hemi == 0, 90, -20) - row / 4 - lat[i]) * 4 + 2).astype(int)
    x = np.rint(((col / 4 - lon[i] + 180) % 360 - 180) * 4 + 2).astype(int)
    assert np.isin([x, y], np.arange(5)).all()
    mask = np.zeros((len(cells), 6, 5), bool)
    mask[i, y, x] = True
    labels, count = label(mask.reshape(-1, 5))
    ids = labels.reshape(mask.shape)
    mixed = ids.max((1, 2)) != np.where(mask, ids, count + 1).min((1, 2))
    index = {
        (int(y), int(x)): i
        for i, (y, x) in enumerate(zip(np.floor(lat), np.floor(lon), strict=True))
    }
    pairs = []
    for (yy, xx), a in index.items():
        for direction, key in enumerate([(yy, xx + 1), (yy + 1, xx)]):
            b = index.get(key)
            if b is None or mixed[a] or mixed[b]:
                continue
            edge = (
                mask[a, :5, 4] & mask[b, :5, 0]
                if not direction
                else mask[a, 4] & mask[b, 0]
            )
            if edge.any():
                pairs.append((a, b))
    return np.array(pairs), mixed


def partition(lat, lon, edges, scale, shift=0):
    if scale == "mean":
        return np.zeros(len(lat), int)
    bins = np.column_stack(
        [np.floor((lat + 90 - shift) / scale), np.floor((lon + 180 - shift) / scale)]
    )
    i, j = edges.T
    keep = np.all(bins[i] == bins[j], axis=1)
    graph = csr_matrix((np.ones(keep.sum()), (i[keep], j[keep])), shape=(len(lat),) * 2)
    return connected_components(graph, directed=False)[1]


def aggregate(x, a, ids):
    area = np.bincount(ids, a)
    op = csr_matrix((a / area[ids], (ids, np.arange(len(a)))))
    y = (op @ x.T).T
    close(y @ weights(area), x @ weights(a))
    return y, area


def hierarchy(fields, a, lat, lon, edges, shift):
    result = {}
    labels = []
    before = None
    for scale in LEVELS:
        ids = partition(lat, lon, edges, scale, shift)
        values = {}
        losses = {}
        for k, x in fields.items():
            y, area = aggregate(x, a, ids)
            values[k] = y
            if before is not None:
                z, old, idx = before
                _, first = np.unique(idx, return_index=True)
                parent = ids[first]
                np.testing.assert_array_equal(parent[idx], ids)
                loss = (z[k] - y[:, parent]).var(0) @ weights(old)
                close(loss, z[k].var(0) @ weights(old) - y.var(0) @ weights(area))
                losses[k] = loss
        result[str(scale)] = dict(
            **assess(values, area),
            removed=losses,
            count=len(area),
            effective=1 / np.sum(weights(area) ** 2),
            km=np.percentile(np.sqrt(area) / 1000, [0, 10, 50, 90, 100]),
        )
        labels.append(ids)
        before = values, area, ids
    return result, np.array(labels)


def subset(edges, index, size):
    lookup = np.full(size, -1)
    lookup[index] = np.arange(len(index))
    pairs = lookup[edges]
    return pairs[(pairs >= 0).all(1)]


def aligned(fields, w, idx, refit):
    data = {}
    for k, x in fields.items():
        data[k] = (
            transform(x[idx], "calendar") if refit else transform(x, "calendar")[idx]
        )
    return {
        k: contrast(v, data["Argo"], w, False) for k, v in data.items() if k != "Argo"
    } | {"B_E": contrast(data["B_mean"], data["E_mean"], w, False)}


def uncertainty(fields, a):
    w = weights(a)
    out = {}
    for refit in (True, False):
        cache = {}
        result = {}
        for width in (1, 2):
            counts = q.block_counts(width)
            for years in counts:
                if years not in cache:
                    cache[years] = aligned(fields, w, q.indices(years), refit)
            summaries = {}
            for name in next(iter(cache.values())):
                records = [cache[y][name] for y in counts]
                table = {}
                for key, fn in [
                    ("share", lambda z: z["shares"][1]),
                    ("skill", lambda z: z["skill"]),
                    ("r", lambda z: z["r"]),
                    ("retention", lambda z: z["retention"][2]),
                    ("local_gap", lambda z: z["gap"][0]),
                    ("contrast_gap", lambda z: z["gap"][2]),
                    ("regional_gap", lambda z: z["gap"][1]),
                ]:
                    values = np.repeat(
                        np.array([fn(z) for z in records], float), list(counts.values())
                    )
                    ok = np.isfinite(values)
                    table[key] = dict(
                        excluded=(~ok).sum(),
                        range=np.percentile(values[ok], [0, 2.5, 50, 97.5, 100])
                        if ok.any()
                        else None,
                    )
                summaries[name] = table
            result[str(width)] = summaries
        result["omit"] = [
            aligned(fields, w, q.ALL[q.ALL // 12 != j], refit) for j in range(5)
        ]
        out["refit" if refit else "fixed"] = result
    return out


def evaluate(raw, meta, edges, primary, out, key, save, full=True):
    lat, lon, a, h = meta
    area = weights(a)
    nominal = (
        6371229.0**2
        * np.deg2rad(1)
        * (np.sin(np.deg2rad(lat + 0.5)) - np.sin(np.deg2rad(lat - 0.5)))
    )
    result = dict(
        area=a.sum(),
        cells=len(a),
        depth=np.percentile(h, [0, 25, 50, 75, 100]),
        coverage=a.sum() / nominal.sum(),
        minimum_fraction=(a / nominal).min(),
        east_km=np.percentile(
            6371.229 * np.deg2rad(1) * np.cos(np.deg2rad(lat)), [0, 50, 100]
        ),
    )
    fields = {k: transform(v, primary) for k, v in raw.items()}
    for shift in (0, 1):
        result["shift" if shift else "primary"], ids = hierarchy(
            fields, a, lat, lon, edges, shift
        )
        np.savez_compressed(
            out / (key + f"_{shift}.npz"), labels=ids, lat=lat, lon=lon, area=a, H=h
        )
    result["filters"] = {
        mode: assess({k: transform(v, mode) for k, v in raw.items()}, a)
        for mode in ["mean", "calendar", "linear", "harmonic"]
        if mode != primary
    }
    n = len(fields["Argo"])
    length = {60: 48, 180: 120, 132: 96}[n]
    starts = [0, 12] if n == 60 else range(0, n - length + 1, 12)
    result["blocks"] = {}
    for i in starts:
        block = {k: transform(v[i : i + length], primary) for k, v in raw.items()}
        result["blocks"][str(i)] = hierarchy(block, a, lat, lon, edges, 0)[0]
    if n > 60:
        # Omissions never enter a Fourier transform.
        result["omissions"] = []
        for i in range(n // 12):
            use = np.arange(n) // 12 != i
            result["omissions"].append(
                {
                    k: contrast(v[use], fields["Argo"][use], area, False)
                    for k, v in fields.items()
                    if k != "Argo"
                }
            )
    if full:
        result["spectrum"] = {}
        for k, v in fields.items():
            f, z, p, _, mult = l.spectral_arrays(v)
            local = p @ area * 12 / n
            regional = abs(z @ area) ** 2 * mult / n**2
            result["spectrum"][k] = dict(
                f=f, local=local, regional=regional, departure=local - regional
            )
    save(out / (key + ".json"), result)


def analyse(grid, groups, b, windows, m, over, out, save):
    edges, mixed = links(grid, over)
    np.savez_compressed(
        out / "links.npz", cell=grid.cell.values, edges=edges, mixed=mixed
    )
    for whole in (False, True):
        z = m.isel(cell=np.flatnonzero(m.complete.values)) if whole else m
        key = "Q90" if whole else "Q120"
        ids = z.original_index.values
        e = subset(edges, ids, len(grid.cell))
        meta = [z[k].values for k in ["latitude", "longitude", "area", "argo_H"]]
        for j in range(3):
            raw = q.state_inputs(z.isel(cut=j), whole)
            raw = {k: v for k, v in raw.items() if not k.endswith("_long")}
            if j:
                save(
                    out / (key + f"_cut{j}.json"),
                    assess(
                        {k: transform(v, "calendar") for k, v in raw.items()}, meta[2]
                    ),
                )
                continue
            evaluate(raw, meta, e, "calendar", out, key, save)
            save(out / (key + "_draws.json"), uncertainty(raw, meta[2]))
            # Historical references, not a calendar fit on the evaluation period.
            refs = {k: raw[k] for k in ["B0", "B_mean", "control", "trapezoid"]}
            refs["Argo"] = z.Argo_long.values
            if whole:
                refs.update(L0=z.L0_long.values, L_control=z.L_control_long.values)
            save(
                out / (key + "_historical.json"),
                assess({k: transform(v, "mean") for k, v in refs.items()}, meta[2]),
            )
        print(key, flush=True)
    windows = {"B": b, **{str(len(v["Argo"])): v for v in windows.values()}}
    for name, g in groups.items():
        if not g.any():
            continue
        idx = np.flatnonzero(g)
        e = subset(edges, idx, len(grid.cell))
        meta = [
            grid[k].values[g]
            for k in ["latitude", "longitude", "active_overlap_area", "H_m"]
        ]
        for window, fields in windows.items():
            key = window + "_" + name.replace(" ", "_")
            evaluate(
                {k: x[:, g] for k, x in fields.items()},
                meta,
                e,
                "mean",
                out,
                key,
                save,
                name == "Global",
            )
        print(name, flush=True)
    x = np.random.default_rng(3103).standard_normal((180, 5000))
    null = {}
    for n in (60, 132, 180):
        null[n] = {}
        for mode in ["mean", "calendar", "harmonic", "linear"]:
            v = transform(x[:n], mode)
            r = q.corr(v[:-12], v[12:])
            null[n][mode] = [r.mean(), *np.percentile(r, [2.5, 97.5])]
    save(out / "null.json", null)
