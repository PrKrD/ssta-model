"""A02 only: independent native-face oracle and isolated packed-grid comparison."""

import numpy as np
import xarray as xr

from ssta_model.analysis.modern_circulation import boundary_distance, complete_children
from ssta_model.data.model_inputs import spherical_cell_areas
from ssta_model.data.preview import preview_inputs
from ssta_model.fixed_layer_baseline import RHO_CP
from ssta_model.physics.masked_advection import MaskedMUSCL, supported_geometry


def aggregate(source):
    zero = np.zeros_like(source["area"])
    data = preview_inputs(
        dict(source, initial=zero, following=zero, beta=zero[None], pc=np.zeros(1)), 2
    )
    east, south = data["east"], data["south"]
    north = np.vstack([np.full_like(south[:1], np.nan), south[:-1]])
    outer = np.isfinite([east, np.roll(east, 1, 1), north, south]).all(0)
    data["core"] = complete_children(source, data, source["faces"]) & outer
    return data


def oracle(source, data):
    """Count block-crossing wet pairs, including seam but not polar wrap."""
    m = data["mapping"]
    wet = source["ocean"].astype(bool)
    shape = data["core"].shape
    result = []
    for axis, name in [(1, "east"), (0, "south")]:
        cross = m != np.roll(m, -1, axis)
        if axis == 0:
            cross[-1] = False
        ids = m[cross]
        pair = (wet & np.roll(wet, -1, axis))[cross]
        f = source[name][cross]
        np.testing.assert_array_equal(f[~pair], 0)

        def total(x):
            return np.bincount(ids, weights=x, minlength=np.prod(shape)).reshape(shape)

        count = total(np.ones_like(ids))
        connected = total(pair)
        signed = total(f)
        signed[count == 0] = np.nan
        np.testing.assert_array_equal(signed, data[name])
        result.append((count, connected, total(abs(f))))
    return result


def coast_distance(source, data):
    """Block centre to nearest native wet/land face midpoint, not support edge."""
    wet = source["ocean"]
    y, x = np.meshgrid(source["latitude"], source["longitude"], indexing="ij")
    east = wet != np.roll(wet, -1, 1)
    south = wet[:-1] != wet[1:]
    return boundary_distance(
        data["latitude"],
        data["longitude"],
        data["active"],
        np.r_[y[east], (y[:-1][south] + y[1:][south]) / 2],
        np.r_[x[east] + 0.125, x[:-1][south]],
    )


def grids(data, faces, kernel):
    core = data["core"]
    args = (data["area"] * data["H"], core, data["east"], data["south"])
    old, new = (MaskedMUSCL.legacy(*args, kernel=kernel) for _ in range(2))
    for axis, mask, (_, wet, _) in zip(
        (1, 0), (new.slope_x, new.slope_y), faces, strict=True
    ):
        both = (wet > 0) & (np.roll(wet, 1, axis) > 0)
        mask &= both[core]
    return old, new


def evaluate(grid, t, g):
    """Use actual NumPy and (if supplied) actual C on identical arrays."""
    q = grid.reconstructed_faces(t, g)
    rate, b = grid.rhs_numpy(t, g)
    if grid.kernel is not None:
        c, _ = grid.rhs(t, g)
        np.testing.assert_array_equal(grid._q, q)
        # C adds each right contribution to the accumulated left sum;
        # NumPy adds two separately reduced bins. Check C's exact order.
        ordered = np.zeros_like(t)
        for cell, edge, flux in [
            (grid.left_cell, grid.left_edge, grid.left_flux),
            (grid.right_cell, grid.right_edge, grid.right_flux),
        ]:
            np.add.at(ordered, cell, flux * (q[edge] - t[cell]))
        np.testing.assert_array_equal(c, ordered / grid.volume)
        grid.backend_difference = float(abs(c - rate).max())
        bound = (
            8
            * np.finfo(float).eps
            * grid.absolute_rate
            * (abs(q).max(initial=0) + abs(t))
        )
        assert np.all(abs(c - rate) <= bound)
        rate = c
    residual = (
        rate @ grid.volume
        + b["external_outward_K_m3_s"]
        - b["divergence_correction_K_m3_s"]
    )
    return q, rate, float(residual)


def synthetic(kernel=None, *, candidate=None):
    lat = 45 - 0.25 * np.arange(8)
    lon = np.arange(1440) * 0.25
    area = spherical_cell_areas(
        xr.Dataset(coords=dict(latitude=lat, longitude=lon))
    ).values
    wet = np.ones_like(area, bool)
    wet[:, 5] = False
    depth = np.full_like(area, 100.0)
    source = dict(
        latitude=lat, longitude=lon, area=area, H=depth, active=wet, ocean=wet
    )
    source.update(
        supported_geometry(
            lat, area, depth, np.full_like(area, 0.1), np.zeros_like(area), wet, wet
        )
    )
    data = aggregate(source)
    rows = []
    original, reference = grids(data, oracle(source, data), kernel)
    operators = {"original": original, "reference": reference}
    if candidate is not None:
        operators["production"] = candidate(source, data, kernel)
    for mode, grid in operators.items():
        i = np.ravel_multi_index((1, 3), grid.shape)
        k = np.flatnonzero(grid.active == i).item()
        face = np.flatnonzero((grid.native_left == i) & (grid.axis == 0)).item()
        g = (np.zeros(grid.open.sum()),)
        for west in [-1.0, 1.0]:
            field = np.zeros(grid.shape)
            field[:, 2] = west
            field[:, 4] = 1
            t = field.ravel()[grid.active]
            q, rate, residual = evaluate(grid, t, g)
            new, info = grid.step(field, 21600, lambda _: g)
            if kernel is not None:
                grid.kernel = None
                check, _ = grid.step(field, 21600, lambda _: g)
                grid.kernel = kernel
                np.testing.assert_array_equal(check, new)
            rows.append(
                dict(
                    mode=mode,
                    west_K=west,
                    eligible=bool(grid.slope_x[k]),
                    differences_K=[-west, 1.0],
                    slope_K=2 * q[face],
                    east_K=q[face],
                    closed_m3_s=data["east"][1, 2],
                    open_m3_s=grid.flux[face],
                    rate_K_s=rate[k],
                    after_K=new[1, 3],
                    instant_residual_K_m3_s=residual,
                    signed_K_m3=info["budget_residual_K_m3"],
                    relative=info["relative_budget_residual"],
                )
            )
    return rows


def inventory(h, data, faces, kernel, geometry, ids, out):
    """Directional rows W,E,N,S: C means the opposite outgoing flux uses this stencil."""
    from ssta_model.analysis.era5_comparison import REGIONS
    from ssta_model.analysis.historical_transport import region_cells

    grid, ref = grids(data, faces, kernel)
    active, core = data["active"], data["core"]
    classes = active.astype(int) + core
    cell = np.arange(core.size).reshape(core.shape)
    lat, lon = np.meshgrid(data["latitude"], data["longitude"], indexing="ij")
    geom, cells, _, _, w, _ = geometry
    start = 0 if h == "north" else core.size
    part = slice(start, start + core.size)
    np.testing.assert_array_equal(geom["active"][part], active.ravel())
    groups = {"all": active, "rapid": data["rapid"] & core}
    for name, rows in zip(("O02", "Q120", "Q90"), (cells, *ids), strict=True):
        sub = w[np.isin(cells, rows), part]
        groups[name] = (sub.sum(0).A1 > 0).reshape(core.shape)
    depth = data["H"]
    groups.update(
        lt50=depth < 50, mid=(depth >= 50) & (depth < 150), ge150=depth >= 150
    )
    for name in REGIONS:
        groups[name] = region_cells(lat, lon, name)
    groups["outside_boxes"] = ~np.logical_or.reduce([groups[n] for n in REGIONS])
    rows = []
    for axis, name, slope, measures in zip(
        (1, 0), ("east", "south"), (grid.slope_x, grid.slope_y), faces, strict=True
    ):
        eligible = np.zeros_like(core)
        eligible[core] = slope
        for sign in (-1, 1):
            other = np.roll(cell, -sign, axis)
            if axis == 0:
                other[-1 if sign == 1 else 0] = -1

            def oriented(a):
                return np.roll(a, 1, axis) if sign < 0 else a

            possible, wet, gross = map(oriented, measures)
            flux = sign * oriented(data[name])
            dry = (possible > 0) & (wet == 0)
            adjacent = np.where(other < 0, -1, classes.ravel()[other])
            rows.append(
                dict(
                    neighbour=other,
                    neighbour_class=adjacent,
                    potential=possible,
                    wet=wet,
                    supported_length_m=oriented(data["known_length"][1 - axis]),
                    gross_child=gross,
                    outward=flux,
                    absolute=abs(flux),
                    eligible=eligible,
                    dry=dry,
                    A=dry & core & (adjacent == 2),
                    B=dry & eligible,
                )
            )
    a = {k: np.stack([r[k] for r in rows]) for k in rows[0]}
    opposite = [1, 0, 3, 2]
    a["C"] = a["B"] & (a["outward"][opposite] > 0)
    a["receiver"] = np.where(a["C"], a["neighbour"][opposite], -1)
    donors = a["C"].any(0)
    receivers = np.zeros_like(core)
    receivers.ravel()[a["receiver"][a["C"]]] = True
    donor = np.where(grid.flux > 0, grid.native_left, grid.native_right)
    receiver = np.where(grid.flux > 0, grid.native_right, grid.native_left)
    back = grid.axis * 2 + (grid.flux < 0)
    exposed = a["C"].reshape(4, -1)[back, donor] & ~grid.open
    assert exposed.sum() == a["C"].sum()
    assert np.all(
        a["receiver"].reshape(4, -1)[back[exposed], donor[exposed]] == receiver[exposed]
    )
    affected = donors | receivers
    volume = data["area"] * depth
    np.savez_compressed(
        out / (h + ".npz"),
        **a,
        cell_class=classes,
        latitude=lat,
        longitude=lon,
        area=data["area"],
        volume=volume,
        depth=depth,
        coast_km=data["coast_km"],
        donors=donors,
        receivers=receivers,
        **groups,
    )
    groups.update(affected=affected, donors=donors, receivers=receivers)
    summary = {}
    for name, mask in groups.items():
        use = mask & active
        paths = exposed & use.ravel()[donor]
        summary[name] = dict(
            active=use.sum(),
            core=(core & use).sum(),
            area=data["area"][use].sum(),
            volume=volume[use].sum(),
            A=a["A"][:, use].sum(),
            B=a["B"][:, use].sum(),
            C=paths.sum(),
            eligible=a["eligible"][:, use].sum(),
            donors=(donors & use).sum(),
            receivers=(receivers & use).sum(),
            union=(affected & use).sum(),
            exposed_area=data["area"][affected & use].sum(),
            exposed_volume=volume[affected & use].sum(),
            exposed_m3_s=abs(grid.flux[paths]).sum(),
            maximum_m3_s=abs(grid.flux[paths]).max(initial=0),
            internal_m3_s=abs(grid.flux[~grid.open & use.ravel()[donor]]).sum(),
        )
    paths = []
    for f in np.flatnonzero(exposed):
        i, j = donor[f], receiver[f]
        direction = back[f] ^ 1
        paths.append(
            dict(
                h=h,
                face=int(f),
                donor=i,
                receiver=j,
                lat=lat.flat[i],
                lon=lon.flat[i],
                to_lat=lat.flat[j],
                to_lon=lon.flat[j],
                direction="WENS"[direction],
                depth=depth.flat[i],
                coast_km=data["coast_km"].flat[i],
                receiver_coast_km=data["coast_km"].flat[j],
                m3_s=grid.flux[f],
                wet=a["wet"][direction].flat[i],
                possible=a["potential"][direction].flat[i],
                behind_wet=a["wet"][back[f]].flat[i],
                behind_possible=a["potential"][back[f]].flat[i],
                groups=[n for n, m in groups.items() if m.flat[i]],
            )
        )
    touched = {}
    for key in ["donors", "receivers", "affected"]:
        hit = w[:, part][:, groups[key].ravel()].sum(1).A1 > 0
        touched[key] = cells[hit].tolist()
    return dict(
        h=h,
        data=data,
        grid=grid,
        ref=ref,
        summary=summary,
        paths=paths,
        exposed=exposed,
        groups=groups,
        lat=lat,
        lon=lon,
        touched=touched,
    )


def metrics(x, weight=None, original=None):
    if not x.size:
        return None

    def avg(v):
        return np.average(v, weights=weight)

    rms = np.sqrt(avg(x * x))
    result = dict(
        n=x.size,
        changed=np.count_nonzero(x),
        mean=avg(x),
        absolute=avg(abs(x)),
        rms=rms,
        maximum=abs(x).max(),
        minimum_signed=x.min(),
        maximum_signed=x.max(),
    )
    if original is not None:
        norm = np.sqrt(avg(original**2))
        result.update(original_rms=norm, ratio=rms / norm if norm else None)
    return result


def snapshot(item, month):
    from ssta_model.analysis.reference_cases import BROOT
    from ssta_model.core.preview import MonthlyInflow

    grid, ref = item["grid"], item["ref"]
    data = item["data"]

    def state(phase):
        with xr.open_dataset(BROOT / phase / item["h"] / month / "states.nc") as d:
            assert d.attrs["accepted"] == 1 and d.attrs["month"] == month
            assert d.time.values[-1] == np.datetime64(month) + 1
            for k in ("latitude", "longitude"):
                np.testing.assert_array_equal(d[k], data[k])
            assert d.temperature_anomaly.dims == ("time", "latitude", "longitude")
            v = d.temperature_anomaly.values[-1].copy()
            assert np.isfinite(v[data["active"]]).all()
            return v

    control = state("control")
    g = (MonthlyInflow(grid, control, control).after,)
    t = state("B0").ravel()[grid.active]
    q, r, res = evaluate(grid, t, g)
    qq, rr, res2 = evaluate(ref, t, g)
    dq = qq - q
    slope_counts = []
    for axis, (before, after) in enumerate(
        [(grid.slope_x, ref.slope_x), (grid.slope_y, ref.slope_y)]
    ):
        left, right = grid.slope_neighbours[2 * axis : 2 * axis + 2]
        mc = grid.monotonized_central(t - t[left], t[right] - t)
        slope_counts.append(int(np.count_nonzero(before & ~after & (mc != 0))))
    use = item["exposed"]
    assert not np.any(dq[~use])
    assert not np.any((rr - r)[~item["groups"]["affected"][data["core"]]])
    dt = 0.25 / grid.absolute_rate.max()

    def step(operator):
        v, b = operator.advance(t.copy(), dt, lambda _: g, "muscl", cfl=0.25)
        assert b["substeps"] == 1
        kernel = operator.kernel
        try:
            operator.kernel = None
            check, _ = operator.advance(t.copy(), dt, lambda _: g, "muscl", cfl=0.25)
        finally:
            operator.kernel = kernel
        return v, b["relative_budget_residual"], abs(check - v).max()

    v, b, error = step(grid)
    vv, bb, error2 = step(ref)
    heat = RHO_CP * grid.flux * dq
    traces = []
    for f in np.flatnonzero(use):
        k = grid.donor[f]
        pair = grid.slope_neighbours[2 * grid.axis[f] : 2 * grid.axis[f] + 2]
        traces.append(
            dict(
                face=f,
                old_K=q[f],
                new_K=qq[f],
                delta_K=dq[f],
                delta_W=heat[f],
                delta_half_square_K2_m3_s=grid.flux[f]
                * dq[f]
                * (t[grid.right[f]] - t[grid.left[f]]),
                left_K=t[k] - t[pair[0][k]],
                right_K=t[pair[1][k]] - t[k],
                donor_K=t[k],
                receiver_K=t[grid.right[f] if grid.flux[f] > 0 else grid.left[f]],
            )
        )
    return dict(
        t=t,
        original=r,
        rate=rr - r,
        step=vv - v,
        trace=dq[use],
        heat=heat[use],
        record=dict(
            month=month,
            hemisphere=item["h"],
            dt_s=dt,
            faces=traces,
            backend_step_max_K=[error, error2],
            nonzero_suppressed_slopes_xy=slope_counts,
            backend_max_K_s=[grid.backend_difference, ref.backend_difference],
            residual_K_m3_s=[res, res2],
            step_relative_residual=[b, bb],
            signed_delta_K_m3_s=(rr - r) @ grid.volume,
            absolute_delta_K_m3_s=abs(rr - r) @ grid.volume,
        ),
    )


def compare(items, months, out):
    import json

    def save(name, obj):
        with (out / name).open("x") as f:
            json.dump(obj, f, allow_nan=False, default=lambda v: v.item(), indent=2)

    summary = {i["h"]: i["summary"] for i in items}
    summary["combined"] = {
        name: {
            k: (max if k == "maximum_m3_s" else sum)(
                i["summary"][name][k] for i in items
            )
            for k in row
        }
        for name, row in items[0]["summary"].items()
    }
    save(
        "geometry.json",
        dict(
            summary=summary,
            paths=[p for i in items for p in i["paths"]],
            footprints={i["h"]: i["touched"] for i in items},
        ),
    )
    results = {}
    for i in items:
        grid = i["grid"]
        core = i["data"]["core"]
        samples = [snapshot(i, m) for m in months]
        fields = {
            k: np.stack([s[k] for s in samples])
            for k in ["t", "original", "rate", "step", "trace", "heat"]
        }
        i["peak"] = abs(fields["rate"]).max(0) * 86400
        i["samples"] = samples
        i["arrays"] = dict(**fields, area=i["data"]["area"][core], volume=grid.volume)
        i["masks"] = {k: a[core] for k, a in i["groups"].items()}
        np.savez_compressed(
            out / (i["h"] + "_effects.npz"),
            active_index=grid.active,
            **{k: fields[k] for k in ["rate", "step", "trace", "heat"]},
        )
    for name, subset in [
        ("north", items[:1]),
        ("south", items[1:]),
        ("combined", items),
    ]:
        a = {
            k: np.concatenate([i["arrays"][k] for i in subset], axis=-1)
            for k in items[0]["arrays"]
        }
        groups = {
            k: np.concatenate([i["masks"][k] for i in subset])
            for k in items[0]["masks"]
        }
        std = a["t"].std(0)

        def describe(ix):
            report = {k: metrics(a[k][ix]) for k in ["trace", "heat"]}
            for k, use in groups.items():
                if not use.any():
                    continue
                rate = a["rate"][ix][..., use]
                orig = a["original"][ix][..., use]
                change = a["step"][ix][..., use]
                report[k] = dict(
                    rate_K_s=metrics(rate, None, orig),
                    step_K=metrics(change),
                    relative_to_local_sd=metrics(
                        change[..., std[use] > 0] / std[use][std[use] > 0]
                    ),
                )
                for weight in ["area", "volume"]:
                    w = np.broadcast_to(a[weight][use], rate.shape)
                    report[k][weight] = dict(
                        rate_K_s=metrics(rate, w, orig), step_K=metrics(change, w)
                    )
            return report

        results[name] = dict(
            pooled=describe(slice(None)),
            months={m: describe(j) for j, m in enumerate(months)},
        )
    save(
        "sensitivity.json",
        dict(
            results=results, ledger=[s["record"] for i in items for s in i["samples"]]
        ),
    )


def plot(items, rows, out):
    import matplotlib

    matplotlib.use("Agg")
    import matplotlib.pyplot as plt
    from matplotlib.colors import ListedColormap

    fig, axes = plt.subplots(1, 2, figsize=(9, 3.8), layout="constrained")
    for ax, key, title in zip(
        axes,
        ["east_K", "after_K"],
        ["Eastern trace (K)", "Donor after six hours (K)"],
        strict=True,
    ):
        for j, label in enumerate(["Original", "Connected"]):
            x = np.arange(2) + 0.32 * (j - 0.5)
            v = [r[key] for r in rows[2 * j : 2 * j + 2]]
            bars = ax.bar(x, v, 0.31, color=["#ab492b", "#147671"][j], label=label)
            ax.bar_label(bars, fmt="%.5g", padding=4)
        ax.set_xticks([0, 1], ["West −1 K", "West +1 K"])
        ax.set_title(title)
        ax.axhline(0, color="#314457", lw=0.8)
        ax.set_ylim((-0.1, 0.65) if key == "east_K" else (-0.034, 0.007))
    axes[0].legend(loc="upper right")
    fig.savefig(out / "wall.png", dpi=180)
    plt.close(fig)
    fig, axes = plt.subplots(2, 1, figsize=(11, 6), layout="constrained")
    for ax, i in zip(axes, items, strict=True):
        d = i["data"]
        lon = (d["longitude"] + 180) % 360 - 180
        mask = d["active"].astype(int) + d["core"]
        ax.pcolormesh(
            np.sort(lon),
            d["latitude"],
            mask[:, np.argsort(lon)],
            cmap=ListedColormap(["#faf8f3", "#b2b7bd", "#7bb7cc"]),
            shading="nearest",
        )
        for j, p in enumerate(i["paths"]):
            x = (p["lon"] + 180) % 360 - 180
            ax.scatter(
                x, p["lat"], s=45, facecolors="none", edgecolors="#a52b11", lw=1.6
            )
            ax.annotate(
                str(j + 1),
                (x, p["lat"]),
                xytext=(10 if j != 2 else -16, 2),
                textcoords="offset points",
            )
        ax.set_title(
            i["h"].title() + f"  ·  {len(i['paths'])} exposed donor paths", loc="left"
        )
        ax.set_ylabel("Latitude (°N)")
    axes[1].set_xlabel(
        "Longitude (°E)   •   blue: E3 core    grey: active fringe    rings: exposed donors"
    )
    fig.savefig(out / "domain.png", dpi=180)
    plt.close(fig)
    n = items[0]
    paths = n["paths"]
    if paths:
        fig, axes = plt.subplots(
            1,
            len(paths),
            figsize=(4 * len(paths), 4),
            layout="constrained",
            squeeze=False,
        )
        peak = np.zeros_like(n["lat"])
        peak[n["data"]["core"]] = n["peak"]
        for j, (ax, p) in enumerate(zip(axes[0], paths, strict=True)):
            x, y = n["lon"], n["lat"]
            use = (
                (abs(x - p["lon"]) <= 2)
                & (abs(y - p["lat"]) <= 2)
                & n["data"]["active"]
            )
            ax.scatter(x[use], y[use], s=90, c="#c0d9e3", marker="s")
            for label, k in [("D", "donor"), ("R", "receiver")]:
                idx = p[k]
                ax.scatter(
                    x.flat[idx],
                    y.flat[idx],
                    s=195,
                    c="#a63e23" if label == "D" else "#166a62",
                    marker="s",
                )
                ax.text(
                    x.flat[idx],
                    y.flat[idx],
                    label,
                    color="white",
                    ha="center",
                    va="center",
                    fontsize=8,
                )
            ax.set_title(f"{j + 1}   {p['direction']}  ·  {abs(p['m3_s']):,.0f} m³/s")
            ax.set_xlabel(
                f"°E   ·   peak |Δrate| {max(peak.flat[p[k]] for k in ['donor', 'receiver']):.3g} K/day"
            )
        axes[0, 0].set_ylabel("Latitude (°N)")
        fig.suptitle(
            "E3 coastal pathways   /   D donor → R receiver   /   active cell centres"
        )
        fig.savefig(out / "paths.png", dpi=180)
        plt.close(fig)
