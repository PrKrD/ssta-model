"""V03-E: bounded offline support/reservoir diagnosis, no ocean runner calls."""

import ast
import shutil
import subprocess
from time import perf_counter

import numpy as np
import xarray as xr
from scipy.sparse import load_npz

from ssta_model.analysis import variability as stat
from ssta_model.analysis.historical_transport import REGION_NAMES, region_cells
from ssta_model.analysis.transport_boundary import (
    DISTANCE_BINS_KM,
    FACE_NAMES,
    THRESHOLDS_K,
    cells_touching,
    classify_faces,
    footprint_interfaces,
    linear_absolute_integral,
    pair_moments,
    pair_summary,
    reservoir_endpoints,
)
from ssta_model.analysis.transport_coverage import wet_face_lengths
from ssta_model.analysis.zero_diffusion_response import adjacent_pairs, load_trajectory
from ssta_model.analysis.zero_diffusion_response import verify as verify_d
from ssta_model.argo_observations import write_dataset
from ssta_model.atmospheric_forcing_characterization import read, save
from ssta_model.boundary_consistency import code_records
from ssta_model.data.prepare import checksum
from ssta_model.data.preview_history import BASELINE_MONTHS
from ssta_model.expanded_annual_forcing import config as b2_config
from ssta_model.historical_transport import verify_records
from ssta_model.physics.masked_advection import MaskedMUSCL, WetFaces
from ssta_model.temperature_variability_budget import COMPONENTS
from ssta_model.zero_diffusion_experiment import DESTINATION as D

DESTINATION = "runs/scientific_analysis/v03e_transport_boundary_diagnosis"
SOURCES = [
    "src/ssta_model/analysis/transport_boundary.py",
    "src/ssta_model/transport_boundary_diagnosis.py",
    "experiments/diagnose_v03e_transport_boundaries.py",
    "tests/test_transport_boundary_diagnosis.py",
]
REPORT = "docs/v03e_transport_boundary_diagnosis.md"
LABELS = ["B2_model", "B2_control", "D_model", "D_control"]
RHO_CP = 1025.0 * 3990.0
CELL_NAMES = {
    1: "unsupported_nonadjacent",
    2: "unsupported_interface_adjacent",
    3: "supported_open_adjacent",
    4: "supported_closed_adjacency_only",
    5: "supported_nonadjacent_within100km",
    6: "supported_interior_ge100km",
}


def archive(root, phase):
    out = root / DESTINATION / "sources" / phase
    if out.exists():
        raise FileExistsError(out)
    records = code_records(root) | {p: checksum(root / p) for p in SOURCES}
    for name in records:
        p = out / name
        p.parent.mkdir(parents=True, exist_ok=True)
        shutil.copyfile(root / name, p)
    save(out / "manifest.json", records)


def prepare(root, log):
    out = root / DESTINATION
    if out.exists():
        raise FileExistsError("Preserve earlier V03-E evidence")
    assert ast.literal_eval(log.read_text().strip())["verified"]
    out.mkdir()
    save(
        out / "preflight.json",
        {
            "output_upper_estimate_bytes": 85_000_000,
            "estimated_analysis_seconds": [120, 480],
            "estimated_peak_memory_bytes": 2_500_000_000,
            "free_bytes_before": shutil.disk_usage(root).free,
            "base_commit": subprocess.check_output(
                ["git", "rev-parse", "HEAD"], cwd=root, text=True
            ).strip(),
            "protocol": {
                "pair_weights": "Product of physical areas; identical face/footprint selections for all members",
                "distance_bins_km": DISTANCE_BINS_KM,
                "contrast_thresholds_K": THRESHOLDS_K,
                "persistent_definition": "Above1K for at least30of60 completed months; descriptive only",
                "interior_definition": "Supported, not geographically support-adjacent, saved great-circle open-face distance >=100km",
                "cases": "Fixed Gulf Stream plus highest D-model RMS interface in each of four O02 basins, >=500km from prior cases; optional highest zero-flux support adjacency, same separation; at most5additional",
                "primary_mask_unchanged": True,
                "new_integrations": 0,
            },
        },
    )
    with (out / "prior_verification.log").open("x") as f:
        f.write(log.read_text())
    prior = root / D
    before = read(prior / "preservation_before.json")
    before.update(read(prior / "integrity.json"))
    before.update(
        {
            str(p.relative_to(root)): checksum(p)
            for p in prior.rglob("*")
            if p.is_file() and p.name != ".DS_Store"
        }
    )
    verify_records(root, before)
    save(out / "preservation_before.json", before)
    archive(root, "preparation")
    return {"preserved_records": len(before), "output_estimate_bytes": 85_000_000}


def geometry(root):
    arrays = {
        k: [] for k in ["active", "core", "area", "depth", "lat", "lon", "distance"]
    }
    faces = {k: [] for k in ["a", "b", "axis", "code", "flux", "length", "wet_length"]}
    opens = {
        k: []
        for k in [
            "supported",
            "unsupported",
            "outward",
            "length",
            "wet_length",
            "hemisphere",
        ]
    }
    shapes = []
    inventory = []
    offset = 0
    for hi, h in enumerate(["north", "south"]):
        with xr.open_dataset(
            root / f"data/processed/cnes_cls22_candidate/E3_{h}_coarse.nc"
        ) as ds:
            data = {k: v.values for k, v in ds.variables.items()}
        with xr.open_dataset(
            root
            / f"runs/scientific_analysis/v02r_fixed_layer_baseline/{h}_geometry_initial.nc"
        ) as g:
            for k in ["active", "area", "H", "latitude", "longitude"]:
                np.testing.assert_array_equal(g[k], data[k])
        active, core = data["active"] == 1, data["core"] == 1
        ocean = data["ocean_fraction"] > 0
        assert np.all(~active | ocean) and np.all(~core | active)
        shape = active.shape
        shapes.append(shape)
        yy, xx = np.meshgrid(data["latitude"], data["longitude"], indexing="ij")
        for k, v in [
            ("active", active),
            ("core", core),
            ("area", data["area"]),
            ("depth", data["H"]),
            ("lat", yy),
            ("lon", xx),
            ("distance", data["distance_to_open_face_km"]),
        ]:
            arrays[k].append(v.ravel())
        a, b, f, axis, code = classify_faces(
            active, core, ocean, data["east"], data["south"]
        )
        # Exact shared pole has no independent zonal temperature faces.
        keep = ~((axis == 0) & (abs(yy.ravel()[a]) == 90))
        a, b, f, axis, code = [v[keep] for v in [a, b, f, axis, code]]
        lat = data["latitude"]
        edges = np.clip(
            np.r_[
                lat[0] + (lat[0] - lat[1]) / 2,
                (lat[:-1] + lat[1:]) / 2,
                lat[-1] - (lat[-2] - lat[-1]) / 2,
            ],
            -90,
            90,
        )
        row = a // shape[1]
        length = np.where(
            axis == 0,
            6371000 * np.deg2rad(abs(np.diff(edges)))[row],
            6371000
            * np.cos(np.deg2rad((yy.ravel()[a] + yy.ravel()[b]) / 2))
            * np.deg2rad(0.5),
        )
        with xr.open_dataset(
            root / f"data/processed/cnes_cls22_candidate/supplied_{h}_native.nc"
        ) as n:
            native = {
                k: n[k].values for k in ["ocean", "active", "east", "south", "latitude"]
            }
        native["ocean"] = native["ocean"] == 1
        with np.load(
            root / b2_config(root)["inputs"]["preview_cache"] / f"{h}.npz"
        ) as cache:
            mapping = cache["native_mapping"]
        wet = wet_face_lengths(native, {**data, "native_mapping": mapping})
        wetlen = np.where(axis == 0, wet[0].ravel()[a], wet[1].ravel()[a])
        grid = MaskedMUSCL(
            data["area"] * data["H"],
            core,
            data["east"],
            data["south"],
            connectivity=WetFaces(native["ocean"], mapping),
        )
        op = code == 4
        assert op.sum() == grid.open.sum()
        assert np.array_equal(
            np.sort(a[op] * active.size + b[op]),
            np.sort(
                grid.native_left[grid.open] * active.size + grid.native_right[grid.open]
            ),
        )
        assert np.all(active.ravel()[a[op]] & active.ravel()[b[op]])
        supported = np.where(core.ravel()[a[op]], a[op], b[op])
        unsupported = np.where(core.ravel()[a[op]], b[op], a[op])
        outward = np.where(core.ravel()[a[op]], f[op], -f[op])
        assert np.all(wetlen[op] > 0)
        for k, v in [
            ("a", a + offset),
            ("b", b + offset),
            ("axis", axis),
            ("code", code),
            ("flux", f),
            ("length", length),
            ("wet_length", wetlen),
        ]:
            faces[k].append(v)
        for k, v in [
            ("supported", supported + offset),
            ("unsupported", unsupported + offset),
            ("outward", outward),
            ("length", length[op]),
            ("wet_length", wetlen[op]),
            ("hemisphere", np.full(op.sum(), hi, dtype="i1")),
        ]:
            opens[k].append(v)
        for category, name in FACE_NAMES.items():
            use = code == category
            inventory.append(
                {
                    "hemisphere": h,
                    "category": name,
                    "faces": int(use.sum()),
                    "geometric_length_km": float(length[use].sum() / 1000),
                    "known_native_wet_length_km": float(wetlen[use].sum() / 1000),
                }
            )
        # Native ERA5 land mask is the coastline source, not missing CNES velocity.
        o = native["ocean"]
        ac = native["active"] == 1
        coast_e = (o != np.roll(o, -1, 1)) & (ac | np.roll(ac, -1, 1))
        coast_s = (o[:-1] != o[1:]) & (ac[:-1] | ac[1:])
        np.testing.assert_array_equal(native["east"][coast_e], 0)
        np.testing.assert_array_equal(native["south"][:-1][coast_s], 0)
        length_e = 6371000 * np.deg2rad(0.25)
        length_s = np.broadcast_to(
            6371000
            * np.cos(
                np.deg2rad((native["latitude"][:-1] + native["latitude"][1:]) / 2)
            )[:, None]
            * np.deg2rad(0.25),
            coast_s.shape,
        )
        inventory.append(
            {
                "hemisphere": h,
                "category": "native_ERA5_land_edges_touching_active",
                "faces": int(coast_e.sum() + coast_s.sum()),
                "geometric_length_km": float(
                    (coast_e.sum() * length_e + length_s[coast_s].sum()) / 1000
                ),
            }
        )
        for row, latitude_edge in [(0, edges[0]), (-1, edges[-1])]:
            polar = abs(latitude_edge) == 90
            inventory.append(
                {
                    "hemisphere": h,
                    "category": "shared_pole_no_open_face"
                    if polar
                    else "temperature_domain_outer_edge",
                    "temperature_cells": int(active[row].sum()),
                    "faces": 0 if polar else int(active[row].sum()),
                    "geometric_length_km": 0.0
                    if polar
                    else float(
                        active[row].sum()
                        * 6371000
                        * np.cos(np.deg2rad(latitude_edge))
                        * np.deg2rad(0.5)
                        / 1000
                    ),
                    "transport": "No across-array face supplied; this is separate from the interior support graph",
                }
            )
        offset += active.size
    g = {k: np.concatenate(v) for k, v in arrays.items()}
    face = {k: np.concatenate(v) for k, v in faces.items()}
    op = {k: np.concatenate(v) for k, v in opens.items()}
    pair = np.column_stack([face["a"], face["b"]])
    touch = cells_touching(pair, np.isin(face["code"], [3, 4]), len(g["active"]))
    open_touch = cells_touching(pair, face["code"] == 4, len(g["active"]))
    cell = np.zeros(len(touch), dtype="i1")
    active, core = g["active"], g["core"]
    cell[active & ~core & ~touch] = 1
    cell[active & ~core & touch] = 2
    cell[core & open_touch] = 3
    cell[core & touch & ~open_touch] = 4
    cell[core & ~touch] = 5
    cell[core & ~touch & (g["distance"] >= 100)] = 6
    assert np.all(cell[active] > 0)
    return g, face, op, cell, touch, open_touch, shapes, inventory


def summary_groups(difference, pairs, g, classes, distance):
    weights = g["area"][pairs[:, 0]] * g["area"][pairs[:, 1]]
    midpoint = stat.xyz(g["lat"][pairs[:, 0]], g["lon"][pairs[:, 0]]) + stat.xyz(
        g["lat"][pairs[:, 1]], g["lon"][pairs[:, 1]]
    )
    midpoint /= np.linalg.norm(midpoint, axis=1)[:, None]
    lat = np.rad2deg(np.arcsin(midpoint[:, 2]))
    lon = np.rad2deg(np.arctan2(midpoint[:, 1], midpoint[:, 0]))
    depth = 0.5 * (g["depth"][pairs[:, 0]] + g["depth"][pairs[:, 1]])
    region = {n: region_cells(lat, lon, n) for n in REGION_NAMES}
    region |= {
        "H_lt50": depth < 50,
        "H_50_150": (depth >= 50) & (depth < 150),
        "H_ge150": depth >= 150,
    }
    total = float(np.mean(difference * difference, axis=0) @ weights)
    result = {}
    for name, use in classes.items():
        d, w = difference[:, use], weights[use]
        result[name] = {
            "overall": pair_summary(d, w, quantile=True),
            "distance": {},
            "regions_H": {},
        }
        if not use.any():
            continue
        result[name]["fraction_all_pair_mean_square"] = float(
            np.mean(d * d, axis=0) @ w / total
        )
        for lo, hi in zip(DISTANCE_BINS_KM[:-1], DISTANCE_BINS_KM[1:]):
            mask = use & (distance > lo) & (distance <= hi)
            result[name]["distance"][f"{lo:g}_{hi:g}"] = pair_summary(
                difference[:, mask], weights[mask]
            )
        for r, mask in region.items():
            mask = mask & use
            result[name]["regions_H"][r] = pair_summary(
                difference[:, mask], weights[mask]
            )
    return result


def affected(difference, pairs, g, interface):
    result = {}
    maps = {}
    area = g["area"]
    active = g["active"]
    total = area[active].sum()
    for name, select in [
        ("all_adjacencies", np.ones(len(pairs), bool)),
        ("support_interfaces", interface),
    ]:
        result[name] = {}
        for threshold in THRESHOLDS_K:
            count = np.zeros(len(active), dtype="i2")
            monthly = []
            for row in abs(difference):
                hit = cells_touching(pairs, select & (row > threshold), len(active))
                count += hit
                monthly.append(float(area[hit].sum() / total))
            result[name][str(threshold)] = {
                "monthly_area_fraction": monthly,
                "mean_monthly_area_fraction": float(np.mean(monthly)),
                "ever_area_fraction": float(area[count > 0].sum() / total),
                "at_least30months_area_fraction": float(
                    area[count >= 30].sum() / total
                ),
            }
            if threshold == 1:
                maps[name] = count[active]
    maximum = np.zeros(len(active))
    m = abs(difference).max(0)
    np.maximum.at(maximum, pairs[:, 0], m)
    np.maximum.at(maximum, pairs[:, 1], m)
    maps["maximum_adjacent_difference_K"] = maximum[active]
    return result, maps


def select_cases(score, pairs, g, classes):
    xyz = stat.xyz(g["lat"], g["lon"])
    mid = xyz[pairs[:, 0]] + xyz[pairs[:, 1]]
    mid /= np.linalg.norm(mid, axis=1)[:, None]
    gulf = stat.xyz(np.array([35.625]), np.array([-75.375]))[0]
    chosen = []
    anchors = [gulf]
    order = np.argsort(-score, kind="stable")
    lat = np.rad2deg(np.arcsin(mid[:, 2]))
    lon = np.rad2deg(np.arctan2(mid[:, 1], mid[:, 0]))
    requests = [
        (n, classes["interface"] & region_cells(lat, lon, n)) for n in REGION_NAMES[3:]
    ] + [("zero_flux_adjacency", classes["zero_flux_interface"])]
    for name, eligible in requests:
        for index in order:
            if not eligible[index]:
                continue
            distances = [
                2 * 6371.229 * np.arcsin(min(1.0, np.linalg.norm(mid[index] - p) / 2))
                for p in anchors
            ]
            if min(distances) < 500:
                continue
            chosen.append(
                {
                    "id": name,
                    "pair_index": int(index),
                    "cells": pairs[index].tolist(),
                    "D_model_RMS_K": float(np.sqrt(score[index])),
                }
            )
            anchors.append(mid[index])
            break
    assert len(chosen) <= 5
    return chosen


def analyze(root):
    started = perf_counter()
    out = root / DESTINATION
    assert (out / "preflight.json").exists()
    if (out / "analysis_complete.json").exists() or (
        out / "native_pair_statistics.json"
    ).exists():
        raise FileExistsError("Preserve completed/partial analysis")
    archive(root, "analysis")
    g, face, op, cell, touch, open_touch, shapes, inventory = geometry(root)
    assert len(op["supported"]) == 9077
    regions = {n: region_cells(g["lat"], g["lon"], n) for n in REGION_NAMES}
    regions |= {
        "H_lt50": g["depth"] < 50,
        "H_50_150": (g["depth"] >= 50) & (g["depth"] < 150),
        "H_ge150": g["depth"] >= 150,
    }
    xyz = stat.xyz(g["lat"], g["lon"])
    middle = xyz[face["a"]] + xyz[face["b"]]
    middle /= np.linalg.norm(middle, axis=1)[:, None]
    fy = np.rad2deg(np.arcsin(middle[:, 2]))
    fx = np.rad2deg(np.arctan2(middle[:, 1], middle[:, 0]))
    ha, hb = g["depth"][face["a"]], g["depth"][face["b"]]
    fh = np.where(
        np.isfinite(ha) & np.isfinite(hb),
        0.5 * (ha + hb),
        np.where(np.isfinite(ha), ha, hb),
    )
    fregions = {n: region_cells(fy, fx, n) for n in REGION_NAMES}
    fregions |= {
        "H_lt50": fh < 50,
        "H_50_150": (fh >= 50) & (fh < 150),
        "H_ge150": fh >= 150,
    }
    save(
        out / "geometry_inventory.json",
        {
            "faces": inventory,
            "cell_codes": CELL_NAMES,
            "face_codes": FACE_NAMES,
            "model_shapes": shapes,
            "coordinates_geometry_reference": "runs/scientific_analysis/v02r_fixed_layer_baseline",
            "cells": {
                str(k): {
                    "cells": int((cell == k).sum()),
                    "area_m2": float(g["area"][cell == k].sum()),
                    "volume_m3": float((g["area"] * g["depth"])[cell == k].sum()),
                }
                for k in CELL_NAMES
            },
            "regional_H_cells": {
                n: {
                    str(k): {
                        "cells": int((mask & (cell == k)).sum()),
                        "area_m2": float(g["area"][mask & (cell == k)].sum()),
                        "volume_m3": float(
                            (g["area"] * g["depth"])[mask & (cell == k)].sum()
                        ),
                    }
                    for k in CELL_NAMES
                }
                for n, mask in regions.items()
            },
            "regional_H_faces": {
                n: {
                    FACE_NAMES[k]: {
                        "faces": int((mask & (face["code"] == k)).sum()),
                        "geometric_length_km": float(
                            face["length"][mask & (face["code"] == k)].sum() / 1000
                        ),
                        "known_wet_length_km": float(
                            face["wet_length"][mask & (face["code"] == k)].sum() / 1000
                        ),
                    }
                    for k in FACE_NAMES
                }
                for n, mask in fregions.items()
            },
        },
    )
    use = (
        np.isin(face["code"], [1, 2, 3, 4])
        & (abs(g["lat"][face["a"]]) < 89.999)
        & (abs(g["lat"][face["b"]]) < 89.999)
    )
    p = np.column_stack([face["a"][use], face["b"][use]])
    code = face["code"][use]
    interface = np.isin(code, [3, 4])
    flip = interface & ~g["core"][p[:, 0]]
    p[flip] = p[
        flip, ::-1
    ]  # Positive interface difference means unsupported minus supported.
    xyz = stat.xyz(g["lat"], g["lon"])
    distance = (
        2
        * 6371.229
        * np.arcsin(
            np.minimum(1.0, np.linalg.norm(xyz[p[:, 0]] - xyz[p[:, 1]], axis=1) / 2)
        )
    )
    classes = {
        "supported_supported": code == 1,
        "unsupported_unsupported": code == 2,
        "interface": interface,
        "actual_open_interface": code == 4,
        "zero_flux_interface": code == 3,
    }
    active = g["active"]
    values = {}
    paths = {}
    pair_stats = {}
    area_stats = {}
    map_data = {}
    cellstats = {}
    for label in LABELS:
        values[label], paths[label] = load_trajectory(root, label, active)
        difference, mu, var, square = pair_moments(values[label][1:], p)
        pair_stats[label] = summary_groups(difference, p, g, classes, distance)
        area_stats[label], maps = affected(difference, p, g, interface)
        for n, v in maps.items():
            map_data[label + "_" + n] = ("physical_cell", v)
        local = np.var(values[label][1:, active], axis=0)
        weights = g["area"][active]
        total = local @ weights
        cellstats[label] = {
            str(k): {
                "area_mean_local_variance_K2": float(
                    np.average(
                        local[cell[active] == k], weights=weights[cell[active] == k]
                    )
                ),
                "fraction_area_weighted_variance_sum": float(
                    local[cell[active] == k] @ weights[cell[active] == k] / total
                ),
            }
            for k in CELL_NAMES
            if np.any(cell[active] == k)
        }
        if label == "D_model":
            selected = select_cases(square, p, g, classes)
        print("V03-E native statistics", label, flush=True)
    save(out / "native_pair_statistics.json", pair_stats)
    save(out / "affected_area.json", area_stats)
    save(out / "variance_contributions.json", cellstats)
    write_dataset(
        xr.Dataset(
            {"support_class": ("physical_cell", cell[active]), **map_data},
            coords={"physical_cell": np.flatnonzero(active)},
            attrs={
                "geometry_reference": "V02-R original north then south; maps are classifications/diagnostics, not new geometry",
                "count_units": "months out of60; descriptive1K threshold",
                "temperature_units": "K",
            },
        ),
        out / "support_contrast_maps.nc",
    )
    write_dataset(
        xr.Dataset(
            {
                k: ("face", face[k])
                for k in ["a", "b", "axis", "code", "length", "wet_length"]
            },
            attrs={
                "length_units": "m; R_face6371000m; native known wet apertures from original masks/face availability",
                "indices": "Original physical flattened index; inactive/wet/land edges retained explicitly",
            },
        ),
        out / "face_classification.nc",
    )
    case_histories(root, out, g, face, op, selected, values, paths, shapes)
    reservoir = reservoir_diagnosis(root, out, g, op, values, paths)
    observations = observational_context(
        root, out, g, p, classes, values, touch, open_touch, cell
    )
    figures(out, g, cell, pair_stats, area_stats, observations, reservoir)
    save(
        out / "analysis_complete.json",
        {
            "complete": True,
            "seconds": perf_counter() - started,
            "additional_cases": len(selected),
            "new_integrations": 0,
            "apparent_bytes_before_finalization": sum(
                p.stat().st_size for p in out.rglob("*") if p.is_file()
            ),
        },
    )
    return {"complete": True, "additional_cases": len(selected)}


def case_histories(root, out, g, face, op, selected, values, paths, shapes):
    # Fixed Gulf Stream centre plus up to five predeclared representative pairs.
    gulf = np.flatnonzero(
        np.isclose(g["lat"], 35.625) & np.isclose((g["lon"] + 180) % 360 - 180, -75.375)
    )
    assert len(gulf) == 1
    cases = [{"id": "Gulf_Stream_fixed", "cells": [int(gulf[0])]}] + selected
    indices = []
    spec = []
    offsets = np.r_[0, np.cumsum([np.prod(s) for s in shapes])]
    for item in cases:
        ids = set()
        for index in item["cells"]:
            hi = int(np.searchsorted(offsets[1:], index, side="right"))
            local = index - offsets[hi]
            row, col = divmod(local, shapes[hi][1])
            for y in range(max(0, row - 1), min(shapes[hi][0], row + 2)):
                ids.update(
                    (offsets[hi] + y * shapes[hi][1] + (col + dx) % shapes[hi][1])
                    for dx in [-1, 0, 1]
                )
        ids = np.array(sorted(ids), int)
        indices.extend(ids.tolist())
        spec.append((item, ids))
    allids = np.array(sorted(set(indices)), int)
    means = np.full((4, 60, 8, len(allids)), np.nan)
    for j, label in enumerate(LABELS):
        for hi, h in enumerate(["north", "south"]):
            use = (allids >= offsets[hi]) & (allids < offsets[hi + 1])
            local = allids[use] - offsets[hi]
            for i, path in enumerate(paths[label][h]):
                with xr.open_dataset(root / path / "tendencies.nc") as d:
                    for k, n in enumerate([*COMPONENTS, "native_cap_projection"]):
                        means[j, i, k, use] = d[n].values.ravel()[local]
    days = np.array(
        [
            float(
                ((m + 1).astype("datetime64[D]") - m.astype("datetime64[D]"))
                / np.timedelta64(1, "D")
            )
            for m in BASELINE_MONTHS[1:]
        ]
    )
    for item, ids in spec:
        keep = np.searchsorted(allids, ids)
        touching = np.isin(op["supported"], ids) | np.isin(op["unsupported"], ids)
        oo = {k: v[touching] for k, v in op.items()}
        write_dataset(
            xr.Dataset(
                {
                    "temperature_anomaly": (
                        ("trajectory", "state", "cell"),
                        np.stack([values[n][:, ids] for n in LABELS]),
                    ),
                    "actual_increment_K": (
                        ("trajectory", "interval", "process", "cell"),
                        means[:, :, :, keep] * days[None, :, None, None],
                    ),
                    "H_m": ("cell", g["depth"][ids]),
                    "supported": ("cell", g["core"][ids].astype("i1")),
                    "temperature_active": ("cell", g["active"][ids].astype("i1")),
                    "open_supported_cell": ("open_face", oo["supported"]),
                    "open_unsupported_cell": ("open_face", oo["unsupported"]),
                    "outward_volume_flux_m3_s": ("open_face", oo["outward"]),
                    "reservoir_face_endpoints": (
                        ("diffusivity", "state", "open_face"),
                        np.stack(
                            [
                                reservoir_endpoints(
                                    values[n], oo["supported"], oo["unsupported"]
                                )
                                for n in ["B2_control", "D_control"]
                            ]
                        ),
                    ),
                },
                coords={
                    "trajectory": LABELS,
                    "state": np.r_[
                        BASELINE_MONTHS[1].astype("datetime64[ns]"),
                        (BASELINE_MONTHS[1:] + 1).astype("datetime64[ns]"),
                    ],
                    "interval": BASELINE_MONTHS[1:].astype(str),
                    "process": [*COMPONENTS, "native_cap_projection"],
                    "cell": ids,
                    "latitude": ("cell", g["lat"][ids]),
                    "longitude": ("cell", (g["lon"][ids] + 180) % 360 - 180),
                    "diffusivity": [1000, 0],
                },
                attrs={
                    "meaning": "Actual endpoints/increments only; reservoir endpoint curve is prescribed control-face average, applied only on inflow; no face outflow history inferred",
                    "projection": "Included in horizontal_diffusion already, do not add twice",
                },
            ),
            out / f"case_{item['id'].replace(' ', '_')}.nc",
        )
    save(
        out / "selected_cases.json",
        {"rule": read(out / "preflight.json")["protocol"]["cases"], "cases": cases},
    )


def reservoir_diagnosis(root, out, g, op, values, paths):
    result = {}
    face_maps = {}
    u, s = op["unsupported"], op["supported"]
    for prefix in ["B2", "D"]:
        model, control = values[prefix + "_model"], values[prefix + "_control"]
        reservoir = reservoir_endpoints(control, s, u)
        weight = abs(op["outward"])
        inflow = op["outward"] < 0
        mismatch = {
            "reservoir_minus_supported": reservoir[1:] - model[1:, s],
            "reservoir_minus_unsupported": reservoir[1:] - model[1:, u],
            "control_minus_unsupported": control[1:, u] - model[1:, u],
        }
        result[prefix] = {
            "endpoint_mismatch": {
                name: {
                    direction: pair_summary(d[:, mask], weight[mask], quantile=True)
                    for direction, mask in [("inflow", inflow), ("outflow", ~inflow)]
                }
                for name, d in mismatch.items()
            },
            "monthly_heat": [],
        }
        signed_total = absolute_total = continuous_total = export_total = 0.0
        signed_per_face = np.zeros(len(u))
        absolute_per_face = np.zeros(len(u))
        for i, month in enumerate(BASELINE_MONTHS[1:]):
            duration = float(
                ((month + 1).astype("datetime64[s]") - month.astype("datetime64[s]"))
                / np.timedelta64(1, "s")
            )
            signed = np.zeros(len(u))
            absolute = np.zeros(len(u))
            continuous = np.zeros(len(u))
            saved_in = saved_out = 0.0
            for hi, h in enumerate(["north", "south"]):
                path = root / paths[prefix + "_model"][h][i]
                stages = read(path / "advection.json")
                dt = stages[0]["dt_seconds"]
                ends = np.array(
                    [r["offset_seconds"] + r["coupling_dt_seconds"] for r in stages]
                )
                starts = np.array([r["offset_seconds"] for r in stages])
                np.testing.assert_allclose(
                    starts, np.r_[0, ends[:-1]], atol=1e-7, rtol=0
                )
                np.testing.assert_allclose(ends[-1], duration, atol=1e-7, rtol=0)
                assert all(
                    np.isclose(r["dt_seconds"], dt)
                    and np.isclose(r["substeps"] * dt, r["coupling_dt_seconds"])
                    for r in stages
                )
                mask = (op["hemisphere"] == hi) & inflow
                a, b = reservoir[i, mask], reservoir[i + 1, mask]
                signed[mask] = RHO_CP * weight[mask] * duration * 0.5 * (a + b)
                absolute[mask] = (
                    RHO_CP
                    * weight[mask]
                    * linear_absolute_integral(a, b, duration, rk_dt=dt)
                )
                continuous[mask] = (
                    RHO_CP * weight[mask] * linear_absolute_integral(a, b, duration)
                )
                ledger = read(path / "physical_exchange.json")
                np.testing.assert_allclose(
                    signed[mask].sum(), ledger["import_J"], rtol=1e-11, atol=1e5
                )
                saved_in += ledger["import_J"]
                saved_out += ledger["export_J"]
            signed_total += signed.sum()
            absolute_total += absolute.sum()
            continuous_total += continuous.sum()
            export_total += saved_out
            signed_per_face += signed
            absolute_per_face += absolute
            result[prefix]["monthly_heat"].append(
                {
                    "month": str(month),
                    "signed_inflow_J": float(signed.sum()),
                    "absolute_RK_inflow_J": float(absolute.sum()),
                    "absolute_continuous_prescribed_inflow_J": float(continuous.sum()),
                    "saved_signed_inflow_J": saved_in,
                    "saved_signed_export_J": saved_out,
                }
            )
        result[prefix] |= {
            "signed_inflow_J": float(signed_total),
            "absolute_RK_inflow_J": float(absolute_total),
            "absolute_continuous_prescribed_inflow_J": float(continuous_total),
            "saved_signed_export_J": float(export_total),
            "absolute_export_lower_bound_J": abs(float(export_total)),
            "unsupported_model_control_maximum_difference_K": float(
                abs(
                    model[:, g["active"] & ~g["core"]]
                    - control[:, g["active"] & ~g["core"]]
                ).max()
            ),
            "limitations": "Exact signed outflow only from retained ledgers; no face-level absolute outflow or exact prognostic within-month histories inferred",
        }
        face_maps[prefix + "_signed_inflow_J"] = ("open_face", signed_per_face)
        face_maps[prefix + "_absolute_inflow_J"] = ("open_face", absolute_per_face)
        for n, d in mismatch.items():
            face_maps[prefix + "_" + n + "_RMS_K"] = (
                "open_face",
                np.sqrt(np.mean(d * d, axis=0)),
            )
    write_dataset(
        xr.Dataset(
            face_maps
            | {
                "supported_cell": ("open_face", s),
                "unsupported_cell": ("open_face", u),
            },
            attrs={
                "reservoir": "G=.5(C_supported+C_unsupported), linear in physical time between saved endpoints",
                "heat": "Exact prescribed inflow with saved uniform SSPRK quadrature verified against signed import; absolute outflow unavailable",
            },
        ),
        out / "reservoir_face_diagnostics.nc",
    )
    save(out / "reservoir_diagnosis.json", result)
    return result


def observational_context(
    root, out, g, native_pairs, classes, values, touch, open_touch, cell
):
    old = root / "runs/scientific_analysis/o02_statistical_evaluation"
    with xr.open_dataset(old / "common_grid_model.nc") as d:
        cells, area, depth, lat, lon = (
            d.cell.values,
            d.active_overlap_area.values,
            d.H_m.values,
            d.latitude.values,
            d.longitude.values,
        )
    operator = load_npz(
        root
        / "runs/scientific_analysis/o01_argo_fixed_layer_observations/model_volume_weights.npz"
    )[cells].tocsr()
    chosen = np.zeros(145 * 360, bool)
    chosen[cells] = True
    original_pairs = adjacent_pairs([(145, 360)], chosen)
    lookup = np.full(len(chosen), -1)
    lookup[cells] = np.arange(len(cells))
    pairs = lookup[original_pairs]
    crossing, inside = footprint_interfaces(
        operator, native_pairs, classes["interface"], pairs
    )
    boundary = np.asarray(operator[:, touch].sum(axis=1)).ravel() > 0
    open_boundary = np.asarray(operator[:, open_touch].sum(axis=1)).ravel() > 0
    far = np.asarray(operator[:, cell != 6].sum(axis=1)).ravel() == 0
    full = np.asarray(operator[:, ~g["core"]].sum(axis=1)).ravel() == 0
    unsupported = np.asarray(operator[:, g["core"]].sum(axis=1)).ravel() == 0
    cclasses = {
        "resolved_native_interface_crossing": crossing,
        "boundary_touching_other": (boundary[pairs[:, 0]] | boundary[pairs[:, 1]])
        & ~crossing,
        "supported_away": full[pairs[:, 0]]
        & full[pairs[:, 1]]
        & ~boundary[pairs[:, 0]]
        & ~boundary[pairs[:, 1]],
        "unsupported_away": unsupported[pairs[:, 0]]
        & unsupported[pairs[:, 1]]
        & ~boundary[pairs[:, 0]]
        & ~boundary[pairs[:, 1]],
    }
    cclasses["other_mixed_or_land_separated"] = ~np.logical_or.reduce(
        list(cclasses.values())
    )
    assert np.all(np.sum(np.stack(list(cclasses.values())), axis=0) == 1)
    common = {
        k: stat.aggregate_model(operator, v, g["active"])[1:] for k, v in values.items()
    }
    with xr.open_dataset(
        root
        / "data/processed/argo_fixed_layer/potential_temperature/argo_fixed_layer_potential_temperature.nc"
    ) as d:
        mask = d.joint_support.values == 1
        np.testing.assert_array_equal(np.flatnonzero(mask), cells)
        om = d.time.values.astype("datetime64[M]")
        obs = d.theta_prime_candidate.values[:, mask]
    for n, m in [("Argo_A", "2008-02"), ("Argo_B", "2013-02")]:
        common[n] = obs[stat.calendar_window(om, m, 60)]
    xyz = stat.xyz(lat, lon)
    distance = (
        2
        * 6371.229
        * np.arcsin(
            np.minimum(
                1.0, np.linalg.norm(xyz[pairs[:, 0]] - xyz[pairs[:, 1]], axis=1) / 2
            )
        )
    )
    cg = {"area": area, "depth": depth, "lat": lat, "lon": lon}
    pair_results = {}
    sensitivity = {}
    retention = {
        "primary": np.ones(len(cells), bool),
        "exclude_support_adjacent": ~boundary,
        "fully_supported_ge100km": far,
    }
    for label, v in common.items():
        difference, _, _, _ = pair_moments(v, pairs)
        pair_results[label] = summary_groups(difference, pairs, cg, cclasses, distance)
        sensitivity[label] = {}
        for name, keep in retention.items():
            a = area[keep]
            x = v[:, keep]
            w = a / a.sum()
            centred = stat.centre(x)
            local = np.var(centred, axis=0)
            acf = stat.acf(centred)[0][0]
            finite = np.isfinite(acf)
            eof = stat.eof(x, a)
            row = {
                "cells": int(keep.sum()),
                "area_m2": float(a.sum()),
                "area_mean_local_variance_K2": float(w @ local),
                "mean_local_lag1": float(np.average(acf[finite], weights=a[finite])),
                "regional_lag1": float(stat.acf(x @ w)[0][0, 0]),
                "EOF5_fraction": float(eof["fractions"][:5].sum()),
            }
            row["coherence"] = {}
            for basin in REGION_NAMES[3:]:
                with np.load(old / f"pairs_{basin.replace(' ', '_')}.npz") as p:
                    use = keep[p["pairs"][:, 0]] & keep[p["pairs"][:, 1]]
                    row["coherence"][basin] = stat.coherence(
                        v,
                        area,
                        p["pairs"][use],
                        p["distance_km"][use],
                        p["direction"][use],
                        p["bin_edges_km"],
                    )["all"]
            row["regional_H_variance"] = {}
            for r, mask in {
                **{n: region_cells(lat, lon, n) for n in REGION_NAMES},
                "H_lt50": depth < 50,
                "H_50_150": (depth >= 50) & (depth < 150),
                "H_ge150": depth >= 150,
            }.items():
                use = keep & mask
                if use.any():
                    row["regional_H_variance"][r] = float(
                        np.average(np.var(v[:, use], axis=0), weights=area[use])
                    )
            sensitivity[label][name] = row
        print("V03-E common statistics", label, flush=True)
    write_dataset(
        xr.Dataset(
            {
                "touches_support_interface": ("cell", boundary.astype("i1")),
                "touches_actual_open": ("cell", open_boundary.astype("i1")),
                "contains_native_interface": ("cell", inside.astype("i1")),
                "fully_supported_ge100km": ("cell", far.astype("i1")),
            },
            coords={"cell": cells},
            attrs={
                "operator": "Original O01 volume weights; both endpoints retained symmetrically, no observation interpolation; primary mask unchanged"
            },
        ),
        out / "common_support_classification.nc",
    )
    save(out / "common_pair_statistics.json", pair_results)
    save(out / "evaluation_sensitivity.json", sensitivity)
    save(
        out / "common_selection.json",
        {
            "mask_source_sha256": checksum(old / "common_grid_model.nc"),
            "cells": len(cells),
            "pairs": len(pairs),
            "resolved_interface_pairs": int(crossing.sum()),
            "boundary_touching_footprints": int(boundary.sum()),
            "actual_open_touching_footprints": int(open_boundary.sum()),
            "native_interface_internal_to_footprint": int(inside.sum()),
            "sampling_windows_reference": str(
                (old / "sampling_windows.json").relative_to(root)
            ),
            "primary_mask_unchanged": True,
        },
    )
    return sensitivity


def figures(out, g, cell, pairs, affected_area, sensitivity, reservoir):
    import matplotlib

    matplotlib.use("Agg")
    import matplotlib.pyplot as plt
    from matplotlib.lines import Line2D

    fig, axes = plt.subplots(1, 2, figsize=(13, 4))
    use = g["active"]
    axes[0].scatter(
        (g["lon"][use] + 180) % 360 - 180,
        g["lat"][use],
        c=cell[use],
        s=0.2,
        cmap="tab10",
        vmin=0,
        vmax=9,
    )
    axes[0].set(
        xlabel="Longitude degrees",
        ylabel="Latitude degrees",
        title="Original support classifications",
    )
    axes[0].legend(
        handles=[
            Line2D(
                [],
                [],
                linestyle="none",
                marker="o",
                markersize=3,
                color=plt.get_cmap("tab10")(k / 9),
                label=n.replace("_", " "),
            )
            for k, n in CELL_NAMES.items()
        ],
        loc="center",
        ncol=2,
        fontsize=5,
    )
    for label in LABELS:
        axes[1].bar(
            np.arange(3) + (LABELS.index(label) - 1.5) * 0.18,
            [
                pairs[label][k]["overall"]["RMS_K"]
                for k in ["interface", "supported_supported", "unsupported_unsupported"]
            ],
            0.18,
            label=label,
        )
    axes[1].set_xticks(
        range(3),
        ["Support interface", "Supported pairs", "Unsupported pairs"],
        rotation=15,
    )
    axes[1].set_ylabel("Adjacent difference RMS K")
    axes[1].legend(fontsize=7)
    family = [fig]
    fig, axes = plt.subplots(1, 2, figsize=(12, 4))
    with xr.open_dataset(out / "case_Gulf_Stream_fixed.nc") as d:
        centre = np.flatnonzero(
            np.isclose(d.latitude, 35.625) & np.isclose(d.longitude, -75.375)
        )[0]
        for label in LABELS:
            axes[0].plot(
                d.state.values,
                d.temperature_anomaly.sel(trajectory=label).values[:, centre],
                label=label,
            )
    axes[0].set(ylabel="Gulf Stream centre anomaly K")
    axes[0].legend(fontsize=7)
    for n, d in reservoir.items():
        axes[1].plot(
            range(1, 61),
            [r["signed_inflow_J"] / 1e21 for r in d["monthly_heat"]],
            label=n + " signed inflow",
        )
    axes[1].set(xlabel="Completed month", ylabel="10²¹ J")
    axes[1].legend(fontsize=8)
    family.append(fig)
    fig, axes = plt.subplots(1, 2, figsize=(12, 4))
    labels = [*LABELS, "Argo_A", "Argo_B"]
    for n in labels:
        axes[0].plot(
            [0, 1, 2],
            [
                sensitivity[n][k]["area_mean_local_variance_K2"]
                for k in [
                    "primary",
                    "exclude_support_adjacent",
                    "fully_supported_ge100km",
                ]
            ],
            "o-",
            label=n,
        )
        axes[1].plot(
            [0, 1, 2],
            [
                sensitivity[n][k]["mean_local_lag1"]
                for k in [
                    "primary",
                    "exclude_support_adjacent",
                    "fully_supported_ge100km",
                ]
            ],
            "o-",
            label=n,
        )
    for a in axes:
        a.set_xticks(
            range(3), ["Primary", "Exclude adjacent", "Supported ≥100km"], rotation=15
        )
    axes[0].set_ylabel("Local temporal variance K²")
    axes[1].set_ylabel("Mean local lag1")
    axes[0].legend(fontsize=7)
    family.append(fig)
    for i, fig in enumerate(family, 1):
        fig.tight_layout()
        fig.savefig(out / f"figure_{i}.png", dpi=150)
        fig.savefig(out / f"figure_{i}.pdf")
        plt.close(fig)


def finalize(root):
    out = root / DESTINATION
    if (out / "integrity.json").exists():
        raise FileExistsError("Use read-only verify")
    assert (
        read(out / "analysis_complete.json")["complete"]
        and read(out / "software_verification.json")["passed"]
    )
    archive(root, "publication")
    with (out / "publication_report.md").open("x") as f:
        f.write((root / REPORT).read_text())
    save(
        out / "acceptance.json",
        {
            "bounded_offline_diagnosis_complete": True,
            "new_integrations": 0,
            "primary_mask_unchanged": True,
            "annual24_kappa1000_retained": True,
        },
    )
    assert sum(p.stat().st_size for p in out.rglob("*") if p.is_file()) < 100_000_000
    save(
        out / "integrity.json",
        {
            str(p.relative_to(root)): checksum(p)
            for p in out.rglob("*")
            if p.is_file() and p.name != ".DS_Store"
        }
        | {n: checksum(root / n) for n in SOURCES + [REPORT]},
    )
    return verify(root)


def verify(root):
    out = root / DESTINATION
    verify_records(root, read(out / "preservation_before.json"))
    sealed = read(out / "integrity.json")
    verify_records(root, sealed)
    for p in (out / "sources").glob("*/manifest.json"):
        verify_records(p.parent, read(p))
    assert read(out / "acceptance.json")["new_integrations"] == 0
    prior = verify_d(root)
    return {
        "verified": True,
        "sealed_records": len(sealed),
        "preserved_records": len(read(out / "preservation_before.json")),
        "prior": prior,
        "incremental_bytes": sum(
            p.stat().st_size for p in out.rglob("*") if p.is_file()
        ),
    }
