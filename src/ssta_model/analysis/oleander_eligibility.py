"""Offline geographical and vertical eligibility; never read current magnitudes for comparison."""

import csv
import json
import tomllib
from collections import Counter
from pathlib import Path
from time import perf_counter

import matplotlib

matplotlib.use("Agg")

import matplotlib.pyplot as plt
import numpy as np
import xarray as xr
from scipy.spatial import cKDTree

from ssta_model.analysis.historical_transport import region_cells
from ssta_model.analysis.variability import xyz
from ssta_model.data.prepare import checksum

BASE = Path("data/processed/cnes_cls22_candidate")
OUT = Path("runs/scientific_analysis/v04o1_oleander_eligibility")
CONFIG = Path("configs/v04o1_oleander_eligibility.toml")


def edges(centres):
    step = np.diff(centres)
    return np.r_[
        centres[0] - step[0] / 2, centres[:-1] + step / 2, centres[-1] + step[-1] / 2
    ]


def locate(points, bounds):
    return np.searchsorted(bounds, points, side="right") - 1


def write_json(path, value):
    with path.open("x") as stream:
        json.dump(
            value, stream, indent=2, allow_nan=False, default=lambda x: x.tolist()
        )
        stream.write("\n")


def populations(root, out, cfg):
    f = BASE / "E3_north_coarse.nc"
    n = BASE / "supplied_north_native.nc"
    diag = Path(
        "runs/scientific_analysis/v04o_vertical_exchange_adequacy/E3_north_exchange.nc"
    )
    seal = json.loads((root / BASE / "provenance.json").read_text())
    receipt = json.loads((root / diag.parent / "completion_receipt.json").read_text())
    hashes = {str(p): checksum(root / p) for p in (f, n, diag)}
    for p in (f, n):
        assert hashes[str(p)] == seal["products"][p.name]
    assert hashes[str(diag)] == receipt["evidence_sha256"][diag.name]
    with xr.open_dataset(root / f) as d, xr.open_dataset(root / diag) as saved:
        lat = np.argsort(d.latitude.values)
        lon = np.argsort((d.longitude.values + 180) % 360 - 180)
        d = d.isel(latitude=lat, longitude=lon).load()
        for key in ("H", "lambda", "up_m3_s"):
            other = {"H": "H_m", "lambda": "lambda_s_1", "up_m3_s": "upward_m3_s"}[key]
            np.testing.assert_array_equal(
                d[key].values[d.core.values == 1],
                saved[other]
                .isel(latitude=lat, longitude=lon)
                .values[d.core.values == 1],
            )
    y = d.latitude.values
    x = (d.longitude.values + 180) % 360 - 180
    yy, xx = np.meshgrid(y, x, indexing="ij")
    h, lam = d.H.values, d["lambda"].values
    tau = np.divide(1, lam * 86400, out=np.full_like(lam, np.inf), where=lam > 0)
    deep = (
        (d.core.values == 1)
        & (h >= cfg["deep_m"])
        & region_cells(yy, xx, "North Atlantic")
    )
    primary = deep & (tau < cfg["rapid_days"])
    secondary = deep & (tau < cfg["secondary_days"])
    slow = deep & (tau >= cfg["secondary_days"]) & np.isfinite(tau)
    near = cKDTree(xyz(yy[primary], xx[primary])).query(xyz(yy[slow], xx[slow]))[0]
    reference = slow.copy()
    reference[slow] = (
        2 * 6371 * np.arcsin(np.minimum(1, near / 2)) <= cfg["reference_distance_km"]
    )
    masks = {
        "deep": deep,
        "rapid_7d": primary,
        "rapid_30d": secondary,
        "nearby_slower": reference,
    }
    ey, ex = edges(y), edges(x)
    with (out / "frozen_cells.csv").open("x", newline="") as stream:
        w = csv.writer(stream)
        w.writerow(
            [
                "row",
                "col",
                "latitude",
                "longitude",
                "south",
                "north",
                "west",
                "east",
                "H_m",
                "lambda_s_1",
                "tau_days",
                "up_m3_s",
                *masks,
            ]
        )
        for i, j in zip(*np.nonzero(deep)):
            w.writerow(
                [
                    i,
                    j,
                    y[i],
                    x[j],
                    ey[i],
                    ey[i + 1],
                    ex[j],
                    ex[j + 1],
                    h[i, j],
                    lam[i, j],
                    tau[i, j],
                    d.up_m3_s.values[i, j],
                    *[int(v[i, j]) for v in masks.values()],
                ]
            )
    with xr.open_dataset(root / n) as native:
        ny = np.argsort(native.latitude.values)
        nx = np.argsort((native.longitude.values + 180) % 360 - 180)
        native = native.isel(latitude=ny, longitude=nx).load()
    return d, native, masks, hashes, ey, ex, x, y


def depth_metrics(depth, good, h, gap_ratio, below):
    # Missing centres cannot define a vertical interval. They remain in the
    # source QC inventory, not as measured zero-depth or repeated bins.
    known = np.isfinite(depth)
    depth, good = depth[known], good[known]
    order = np.argsort(depth)
    z, good = depth[order], good[order]
    steps = np.diff(z)
    nominal = np.median(steps) if steps.size else np.nan
    assert np.all(steps > 0)
    zg = z[good]
    usable = good[:-1] & good[1:] & (steps <= gap_ratio * nominal)
    intervals = np.maximum(0, np.minimum(z[1:], h) - z[:-1])
    span = float(intervals[usable].sum() / h) if np.isfinite(h) and h > 0 else None
    brackets = bool(np.any(usable & (z[:-1] <= h) & (z[1:] >= h)))
    # An isolated deep bin counts as depth reach, not as continuous transport coverage.
    return {
        "good_bins": len(zg),
        "shallowest_m": float(zg[0]) if len(zg) else None,
        "deepest_m": float(zg[-1]) if len(zg) else None,
        "nominal_spacing_m": float(nominal) if steps.size else None,
        "paired_internal_missing_bins": int((~good & (z > zg[0]) & (z < zg[-1])).sum())
        if len(zg)
        else 0,
        "largest_gap_between_good_bins_m": float(np.diff(zg).max())
        if len(zg) > 1
        else None,
        "sampled_fraction_H": span,
        "brackets_H": brackets,
        "reaches_H_plus_50": bool(len(zg) and zg[-1] >= h + below),
        "continuous_sampled_span": bool(
            len(zg) > 1 and np.all(np.diff(zg) <= gap_ratio * nominal)
        ),
    }


def coverage(profiles, mask, cfg):
    selected = [p for p in profiles if mask[p["row"], p["col"]]]
    window = [
        p
        for p in selected
        if cfg["window_start"] <= p["date"] < cfg["window_end_exclusive"]
    ]
    cells = {}
    for p in selected:
        k = f"{p['row']},{p['col']}"
        visits = cells.setdefault(k, {})
        visits.setdefault(p["trajectory"], []).append(p)
    visits_out = {}
    qualified = []
    for key, visits in cells.items():
        visits_out[key] = {}
        for trajectory, rows in visits.items():
            n = sum(p["pilot_profile"] for p in rows)
            dates = sorted({p["date"][:10] for p in rows})
            visits_out[key][trajectory] = {
                "profiles": len(rows),
                "dates": dates,
                "usable_profiles": n,
            }
            if n >= cfg["min_profiles_per_cell_visit"]:
                qualified.append((trajectory, dates[0]))
    unique = sorted({t for t, _ in qualified})
    return {
        "cells": len(cells),
        "profiles": len(selected),
        "transects": sorted({p["trajectory"] for p in selected}),
        "window_profiles": len(window),
        "window_transects": sorted({p["trajectory"] for p in window}),
        "dates": sorted({p["date"][:10] for p in selected}),
        "profile_counts_by_month": dict(Counter(p["date"][:7] for p in selected)),
        "profile_counts_by_year": dict(Counter(p["date"][:4] for p in selected)),
        "profile_counts_by_season": dict(Counter(season(p["date"]) for p in selected)),
        "any_paired_QC_profiles": sum(p["good_bins"] > 0 for p in selected),
        "base_bracketing_profiles": sum(p["brackets_H"] for p in selected),
        "adequate_layer_and_bracket_profiles": sum(
            p["pilot_profile"] for p in selected
        ),
        "H_plus_50_profiles": sum(p["reaches_H_plus_50"] for p in selected),
        "continuous_candidate_profiles": sum(
            p["transport_candidate"] for p in selected
        ),
        "usable_transects": unique,
        "usable_visit_years": sorted({d[:4] for _, d in qualified}),
        "usable_visit_seasons": sorted({season(d) for _, d in qualified}),
        "visits_by_cell": visits_out,
    }


def season(date):
    return ("DJF", "MAM", "JJA", "SON")[(int(date[5:7]) % 12) // 3]


def run(root):
    started = perf_counter()
    out = root / OUT
    cfg_all = tomllib.loads((root / CONFIG).read_text())
    cfg = cfg_all["design"]
    source = root / cfg_all["source"]["file"]
    digest = checksum(source)
    d, native, masks, geom_sha, ey, ex, x, y = populations(root, out, cfg)
    write_json(
        out / "predeclaration.json",
        {
            "config": cfg_all,
            "source_sha256": digest,
            "geometry_sha256": geom_sha,
            "frozen_cells_sha256": checksum(out / "frozen_cells.csv"),
            "basis": "E3 North Atlantic original bounds; slower positive obduction >=30 d within 150 km of any original rapid centre; no use of ADCP positions or velocities",
        },
    )
    with xr.open_dataset(source, decode_cf=False) as raw:
        write_json(
            out / "schema.json",
            {
                "dimensions": dict(raw.sizes),
                "attributes": raw.attrs,
                "variables": {
                    k: {"dims": v.dims, "dtype": str(v.dtype), "attributes": v.attrs}
                    for k, v in raw.variables.items()
                },
            },
        )
    with xr.open_dataset(source) as ds:
        data = {
            k: ds[k].values
            for k in (
                "trajectory",
                "profile_id",
                "profile_number",
                "cruise_num",
                "time",
                "latitude",
                "longitude",
                "depth",
                "u",
                "v",
                "qcflag",
                "pg",
                "num_pings",
            )
        }
    pid, first, count = np.unique(
        data["profile_id"], return_index=True, return_counts=True
    )
    order = np.argsort(data["profile_id"], kind="stable")
    yi = locate(data["latitude"][first], ey)
    xi = locate(data["longitude"][first], ex)
    ny = locate(data["latitude"][first], edges(native.latitude.values))
    nx = locate(
        data["longitude"][first], edges((native.longitude.values + 180) % 360 - 180)
    )
    both = np.isfinite(data["u"]) & np.isfinite(data["v"])
    quality = both & (data["qcflag"] == cfg["qc_good"]) & np.isfinite(data["depth"])
    tracks, profiles = [], []
    good_min, good_max = [], []
    for i, index in enumerate(np.split(order, np.cumsum(count)[:-1])):
        for field in (
            "trajectory",
            "profile_number",
            "cruise_num",
            "time",
            "latitude",
            "longitude",
        ):
            assert np.all(data[field][index] == data[field][first[i]])
        t = str(data["time"][first[i]].astype("datetime64[s]"))
        label = str(data["trajectory"][first[i]])
        tracks.append(
            (
                label,
                t,
                float(data["longitude"][first[i]]),
                float(data["latitude"][first[i]]),
            )
        )
        z = data["depth"][index]
        good = quality[index]
        if good.any():
            good_min.append(float(z[good].min()))
            good_max.append(float(z[good].max()))
        j, k = int(yi[i]), int(xi[i])
        if not (0 <= j < len(y) and 0 <= k < len(x) and masks["deep"][j, k]):
            continue
        r, c = int(ny[i]), int(nx[i])
        h = (
            float(native.H.values[r, c])
            if 0 <= r < native.sizes["latitude"]
            and 0 <= c < native.sizes["longitude"]
            and native.active.values[r, c] == 1
            else np.nan
        )
        m = depth_metrics(
            z, good, h, cfg["max_bin_gap_ratio"], cfg["minimum_below_base_m"]
        )
        pilot = m["brackets_H"] and m["sampled_fraction_H"] >= cfg["min_layer_fraction"]
        profiles.append(
            {
                **m,
                "profile_id": str(pid[i]),
                "trajectory": label,
                "date": t,
                "row": j,
                "col": k,
                "latitude": tracks[-1][3],
                "longitude": tracks[-1][2],
                "native_H_m": h if np.isfinite(h) else None,
                "E3_H_m": float(d.H.values[j, k]),
                "pilot_profile": pilot,
                "transport_candidate": pilot
                and m["continuous_sampled_span"]
                and m["reaches_H_plus_50"],
            }
        )
    summaries = {key: coverage(profiles, mask, cfg) for key, mask in masks.items()}
    for key, s in summaries.items():
        s["frozen_population_cells"] = int(masks[key].sum())
        s["repeat_gate"] = (
            len(s["usable_transects"]) >= cfg["min_transects"]
            and len(s["usable_visit_years"]) >= cfg["min_years"]
            and len(s["usable_visit_seasons"]) >= cfg["min_seasons"]
        )
    write_json(out / "matched_profiles.json", profiles)
    write_json(out / "tracks.json", tracks)
    plot(out, x, y, d.H.values, masks, tracks, profiles)
    assert checksum(source) == digest
    report = {
        "input": {
            "relative_path": str(source.relative_to(root)),
            "bytes": source.stat().st_size,
            "sha256": digest,
        },
        "rows": len(both),
        "profiles": len(pid),
        "trajectories": dict(Counter(t[0] for t in tracks)),
        "cruise_map": {
            str(t): sorted(
                {int(v) for v in data["cruise_num"][data["trajectory"] == t]}
            )
            for t in np.unique(data["trajectory"])
        },
        "profile_first_last_UTC": [
            min(t[1] for t in tracks),
            max(t[1] for t in tracks),
        ],
        "profile_dates_UTC": sorted({t[1][:10] for t in tracks}),
        "profile_counts_by_month": dict(Counter(t[1][:7] for t in tracks)),
        "profile_counts_by_season": dict(Counter(season(t[1]) for t in tracks)),
        "profile_counts_by_year": dict(Counter(t[1][:4] for t in tracks)),
        "coordinate_bounds": [
            float(np.min(data["longitude"])),
            float(np.max(data["longitude"])),
            float(np.min(data["latitude"])),
            float(np.max(data["latitude"])),
        ],
        "depth_bin_centres_m": [
            float(np.nanmin(data["depth"])),
            float(np.nanmax(data["depth"])),
        ],
        "paired_QC_depth_m": [min(good_min), max(good_max)],
        "profiles_with_good_bins": len(good_min),
        "missing_u_rows": int((~np.isfinite(data["u"])).sum()),
        "missing_v_rows": int((~np.isfinite(data["v"])).sum()),
        "paired_valid_rows": int(quality.sum()),
        "QC_counts": {
            str(int(k)): int(v)
            for k, v in zip(*np.unique(data["qcflag"], return_counts=True))
        },
        "populations": summaries,
        "elapsed_seconds": perf_counter() - started,
        "retained_bytes_excluding_summary": sum(
            f.stat().st_size for f in out.iterdir()
        ),
    }
    write_json(out / "coverage_summary.json", report)


def plot(out, x, y, depth, masks, tracks, profiles):
    fig, ax = plt.subplots(figsize=(8, 5.6), layout="constrained")
    selection = (x >= -80) & (x < 0)
    rows = (y >= 20) & (y <= 65)
    c = ax.pcolormesh(
        x[selection],
        y[rows],
        np.minimum(depth[np.ix_(rows, selection)], 350),
        cmap="Blues",
        shading="nearest",
    )
    fig.colorbar(
        c,
        ax=ax,
        label="Original E3 effective H (m; display capped at 350)",
        extend="max",
    )
    yy, xx = np.meshgrid(y, x, indexing="ij")
    for key, label, color, marker in [
        ("nearby_slower", "Frozen slower references", "#53498c", "."),
        ("rapid_30d", "Deep, <30 d", "#e6a14c", "s"),
        ("rapid_7d", "Deep, <7 d", "#bd382d", "s"),
    ]:
        use = masks[key] & rows[:, None] & selection[None, :]
        ax.scatter(xx[use], yy[use], c=color, s=12, marker=marker, label=label)
    track_array = np.array([[lon, lat] for _, _, lon, lat in tracks])
    ax.scatter(*track_array.T, color="#20252c", s=3, label="Actual ADCP positions")
    matches = [p for p in profiles if p["good_bins"]]
    ax.scatter(
        [p["longitude"] for p in matches],
        [p["latitude"] for p in matches],
        s=12,
        facecolors="none",
        edgecolors="#19ad9b",
        label="Deep matches with paired QC",
    )
    ax.set(
        xlabel="Longitude (°E)",
        ylabel="Latitude (°N)",
        xlim=(-80, 0),
        ylim=(20, 65),
        title="Oleander positions and original North Atlantic exchange populations",
    )
    ax.legend(loc="upper right", fontsize=8)
    fig.savefig(out / "geographical_coverage.png", dpi=220)
    plt.close(fig)
    fig, axes = plt.subplots(2, 1, figsize=(8, 6), layout="constrained")
    good = [
        p
        for p in profiles
        if p["deepest_m"] is not None and p["native_H_m"] is not None
    ]
    axes[0].scatter(
        [p["native_H_m"] for p in good], [p["deepest_m"] for p in good], s=9, alpha=0.55
    )
    limit = max(
        [200, *[p["native_H_m"] for p in good], *[p["deepest_m"] for p in good]]
    )
    axes[0].plot([0, limit], [0, limit], label="Reaches H", color="#444")
    axes[0].plot(
        [0, limit], [50, limit + 50], label="Reaches H + 50 m", color="#498976", ls="--"
    )
    axes[0].set(
        xlabel="Original native H (m)",
        ylabel="Deepest paired QC bin (m)",
        title="Profiles in deep E3 cells",
    )
    axes[0].legend()
    counts = Counter(t[1][:10] for t in tracks)
    dates = sorted(counts)
    axes[1].bar(np.arange(len(dates)), [counts[t] for t in dates], color="#305e7a")
    axes[1].set(
        xticks=np.arange(len(dates)),
        xticklabels=dates,
        ylabel="Profiles (not independent visits)",
        title="Actual dates • no profiles in February 2008–January 2013",
    )
    axes[1].tick_params(axis="x", labelrotation=25)
    fig.savefig(out / "vertical_temporal_coverage.png", dpi=220)
    plt.close(fig)
