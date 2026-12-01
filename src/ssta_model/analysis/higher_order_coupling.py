"""N02 screened comparisons on frozen N01 geometry and finite references."""

import json
from pathlib import Path

import numpy as np
import xarray as xr

from ssta_model.analysis.numerical_convergence import compare_case
from ssta_model.analysis.transport_tendencies import write_csv
from ssta_model.boundary_consistency import (
    difference_statistics,
    gradient_magnitude,
    write_json,
)
from ssta_model.data.prepare import checksum
from ssta_model.higher_order_coupling import DESTINATION, N01, settings
from ssta_model.historical_transport import load_context, verify_records


def read(path):
    if not path.exists():
        return None
    with xr.open_dataset(path) as ds:
        return ds.sst_anomaly.values


def roughness(state, item):
    """Four-neighbour temperature contrast, K; diagnostic, not the flux operator."""
    data = item["data"]
    active = data["active"]
    use = active.copy()
    for dy, dx in [(1, 0), (-1, 0), (0, 1), (0, -1)]:
        use &= np.roll(active, (dy, dx), (0, 1))
    use[[0, -1]] = False
    lat = data["latitude"]
    for i in range(1, len(lat) - 1):
        if not np.isclose(lat[i - 1] - lat[i], lat[i] - lat[i + 1]):
            use[i] = False
    values = state - 0.25 * (
        np.roll(state, 1, 0)
        + np.roll(state, -1, 0)
        + np.roll(state, 1, 1)
        + np.roll(state, -1, 1)
    )
    w = data["area"][use]
    return float(np.sqrt(np.average(values[use] ** 2, weights=w))), float(
        abs(values[use]).max()
    )


def phase_metrics(root, phase, destination):
    output = root / DESTINATION
    folder = output / phase
    verify_records(
        folder, json.loads((folder / "provenance.json").read_text())["products"]
    )
    context = load_context(root)
    rows = []
    monthly = []
    locations = []
    spatial = []
    textures = []
    models = {}
    for path in sorted(folder.glob("*.nc")):
        with xr.open_dataset(path) as ds:
            p = json.loads(ds.attrs["parameters_json"])
            h = ds.attrs["hemisphere"]
            first = int(ds.attrs["first_index"])
            state = ds.sst_anomaly.values
            scheme = p["scheme"]
            days = p["max_coupling_days"]
        item = context["hemispheres"][h]
        baseline = read(root / N01 / f"trajectories/main_{h}_{first}_0.25.nc")
        label = f"{scheme}_{days}_minus_be_0.25"
        previous = len(rows)
        previous_loc = len(locations)
        previous_month = len(monthly)
        compare_case(
            root,
            folder,
            item,
            h,
            first,
            state,
            baseline,
            label,
            rows,
            monthly,
            locations,
            spatial,
        )
        for collection, index in [
            (rows, previous),
            (locations, previous_loc),
            (monthly, previous_month),
        ]:
            for row in collection[index:]:
                row.update(scheme=scheme, days=days, phase=phase)
        use = item["data"]["active"]
        for i in [1, 2]:
            r, m = roughness(state[i], item)
            br, bm = roughness(baseline[i], item)
            grad = gradient_magnitude(state[i], item["data"])
            g0 = gradient_magnitude(baseline[i], item["data"])
            textures.append(
                dict(
                    scheme=scheme,
                    days=days,
                    hemisphere=h,
                    first=first,
                    month_index=i,
                    contrast_rms_K=r,
                    reference_contrast_rms_K=br,
                    contrast_max_K=m,
                    reference_contrast_max_K=bm,
                    contrast_rms_ratio=r / br if br else None,
                    minimum_K=float(state[i, use].min()),
                    maximum_K=float(state[i, use].max()),
                    reference_minimum_K=float(baseline[i, use].min()),
                    reference_maximum_K=float(baseline[i, use].max()),
                    gradient_max_K_100km=float(np.nanmax(grad) * 1e5),
                    reference_gradient_max_K_100km=float(np.nanmax(g0) * 1e5),
                )
            )
        models[scheme, days, h, first] = (state, baseline)
    for scheme, days, first in sorted({(k[0], k[1], k[3]) for k in models}):
        chunks = []
        weights = []
        for h, item in context["hemispheres"].items():
            if (scheme, days, h, first) not in models:
                continue
            a, b = models[scheme, days, h, first]
            use = item["data"]["active"]
            chunks.append((a[1:] - b[1:])[:, use].ravel())
            weights.append(
                np.broadcast_to(item["data"]["area"][use], (2, int(use.sum()))).ravel()
            )
        if len(chunks) == 2:
            v = np.concatenate(chunks)
            w = np.concatenate(weights)
            stats = difference_statistics(v, w, np.ones(len(v), bool))
            rows.append(
                {
                    **rows[0],
                    "hemisphere": "global",
                    "first": first,
                    "window": str(np.datetime64("1979-01", "M") + first),
                    "comparison": f"{scheme}_{days}_minus_be_0.25",
                    "scope": "full_active",
                    **stats,
                    "mean_absolute_K": float(np.average(abs(v), weights=w)),
                    "signed_mean_K": float(np.average(v, weights=w)),
                    "gradient_magnitude_difference_rms_K_100km": None,
                    "scheme": scheme,
                    "days": days,
                    "phase": phase,
                }
            )
    write_csv(destination / "convergence.csv", rows)
    write_csv(destination / "monthly_differences.csv", monthly)
    write_csv(destination / "maximum_locations.csv", locations)
    write_csv(destination / "texture_extremes.csv", textures)
    return context, rows, monthly, locations, spatial, textures


def screen_assessment(root):
    root = Path(root)
    out = root / DESTINATION
    destination = out / "screen_assessment"
    destination.mkdir(exist_ok=False)
    context, rows, monthly, locations, spatial, textures = phase_metrics(
        root, "screen", destination
    )
    cfg = settings(root)
    scores = []
    perfs = [
        json.loads(p.read_text()) for p in (out / "screen").glob("*_performance.json")
    ]
    for scheme in cfg["screen"]["schemes"]:
        for days in [3.0, 1.0]:
            selected = [r for r in rows if r["scheme"] == scheme and r["days"] == days]
            perf = [
                r for r in perfs if r.get("scheme") == scheme and r.get("days") == days
            ]
            complete = len(perf) == 6 and all(r["accepted"] for r in perf)
            scores.append(
                {
                    "scheme": scheme,
                    "days": days,
                    "complete": complete,
                    "wall_seconds": sum(r["wall_seconds"] for r in perf),
                    "worst_rms_K": max((r["rms_K"] for r in selected), default=None),
                    "worst_p99_K": max((r["p99_K"] for r in selected), default=None),
                    "worst_maximum_K": max(
                        (r["maximum_K"] for r in selected), default=None
                    ),
                    "criteria_pass": complete
                    and all(
                        r[k] <= cfg["acceptance"][k]
                        for r in selected
                        for k in ["rms_K", "p99_K", "maximum_K"]
                    ),
                }
            )
    eligible = [
        r
        for r in scores
        if r["days"] == 1.0
        and r["complete"]
        and r["worst_maximum_K"] <= cfg["screen"]["maximum_one_day_error_to_refine_K"]
    ]
    frontier = [
        r
        for r in eligible
        if not any(
            o["worst_maximum_K"] <= r["worst_maximum_K"]
            and o["wall_seconds"] <= r["wall_seconds"]
            and (
                o["worst_maximum_K"] < r["worst_maximum_K"]
                or o["wall_seconds"] < r["wall_seconds"]
            )
            for o in eligible
        )
    ]
    frontier.sort(key=lambda r: r["worst_maximum_K"] * r["wall_seconds"])
    chosen = [r["scheme"] for r in frontier[: cfg["screen"]["maximum_refined_schemes"]]]
    write_json(
        destination / "selection.json",
        {
            "scores": scores,
            "refined_schemes": chosen,
            "rule": cfg["screen"]["selection"],
            "routing_threshold_K": cfg["screen"]["maximum_one_day_error_to_refine_K"],
            "reference": "Finite N01 quarter-day BE/Lie; uncertainty assessed separately; no true-solution claim",
            "texture_interpretation": "Neighbour contrast and extrema are descriptive. Sign change alone is not instability; isolated dissipative tests assess stiff modes.",
        },
    )
    write_json(
        destination / "provenance.json",
        {
            "code_sha256": {
                str(Path(__file__).resolve().relative_to(root)): checksum(
                    Path(__file__)
                )
            },
            "products": {
                p.name: checksum(p) for p in destination.iterdir() if p.is_file()
            },
        },
    )
    print(
        json.dumps({"scores": scores, "refined_schemes": chosen}, indent=2), flush=True
    )
