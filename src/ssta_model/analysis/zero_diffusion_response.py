"""O02/V03-C-matched response to the one zero-diffusion sensitivity."""

import hashlib
from time import perf_counter

import numpy as np
import xarray as xr
from scipy.sparse import load_npz

from ssta_model.analysis import variability as stat
from ssta_model.analysis.expanded_annual_response import saved_basis
from ssta_model.analysis.forcing_characterization import shared_polar_tendency
from ssta_model.analysis.modern_circulation import domains
from ssta_model.analysis.quadratic_temperature import quadratic_allocation
from ssta_model.analysis.recovered_baseline import case_summary
from ssta_model.argo_observations import write_dataset
from ssta_model.atmospheric_forcing_characterization import read, save
from ssta_model.data.prepare import checksum
from ssta_model.data.preview_history import BASELINE_MONTHS
from ssta_model.expanded_annual_forcing import DESTINATION as B2
from ssta_model.expanded_annual_forcing import accepted_path, provider
from ssta_model.fixed_layer_baseline import PROCESSES
from ssta_model.historical_transport import verify_records
from ssta_model.statistical_evaluation import small_metrics
from ssta_model.temperature_variability_budget import (
    COMPONENTS,
    GROUPS,
    HBINS,
    REGION_NAMES,
    geometry,
    masks,
    statistics,
)
from ssta_model.temperature_variability_budget import PRODUCTS as C
from ssta_model.temperature_variability_budget import verify as verify_c
from ssta_model.zero_diffusion_experiment import (
    CONFIG,
    DESTINATION,
    REPORT,
    SOURCES,
    archive,
    case_path,
    config,
)

LABELS = ["B2_model", "B2_control", "D_model", "D_control"]


def adjacent_pairs(shapes, active):
    """All cardinal neighbours, cyclic longitude only; never cross hemispheres."""
    pairs = []
    offset = 0
    for shape in shapes:
        ids = np.arange(np.prod(shape)).reshape(shape) + offset
        for a, b in [(ids, np.roll(ids, -1, axis=1)), (ids[:-1], ids[1:])]:
            aa, bb = a.ravel(), b.ravel()
            keep = active[aa] & active[bb]
            pairs.append(np.column_stack([aa[keep], bb[keep]]))
        offset += np.prod(shape)
    assert offset == len(active)
    return np.concatenate(pairs)


def pair_diagnostics(value, area, pairs):
    """Raw/centred neighbouring differences and pair-product-weighted coherence."""
    centred = stat.centre(value)
    weight = area[pairs[:, 0]] * area[pairs[:, 1]]
    weight = weight / weight.sum()
    raw = np.zeros(len(value))
    fluctuation = raw.copy()
    maximum = raw.copy()
    worst = np.zeros(len(value), dtype=int)
    correlation = 0.0
    finite_weight = 0.0
    for first in range(0, len(pairs), 4000):
        p = pairs[first : first + 4000]
        w = weight[first : first + 4000]
        d = value[:, p[:, 0]] - value[:, p[:, 1]]
        c = centred[:, p[:, 0]] - centred[:, p[:, 1]]
        raw += (d * d) @ w
        fluctuation += (c * c) @ w
        where = np.argmax(abs(d), axis=1)
        candidate = abs(d)[np.arange(len(value)), where]
        take = candidate > maximum
        worst[take] = first + where[take]
        maximum = np.maximum(maximum, candidate)
        a, b = centred[:, p[:, 0]], centred[:, p[:, 1]]
        denominator = np.sqrt((a * a).sum(0) * (b * b).sum(0))
        r = np.divide(
            (a * b).sum(0),
            denominator,
            out=np.full(len(p), np.nan),
            where=denominator > 0,
        )
        good = np.isfinite(r)
        correlation += float(w[good] @ r[good])
        finite_weight += float(w[good].sum())
    return {
        "raw_RMS_K": float(np.sqrt(raw.mean())),
        "centred_RMS_K": float(np.sqrt(fluctuation.mean())),
        "mean_temporal_correlation": correlation / finite_weight
        if finite_weight
        else np.nan,
        "monthly_RMS_K": np.sqrt(raw),
        "monthly_maximum_K": maximum,
        "monthly_worst_pair_indices": pairs[worst],
        "pairs": len(pairs),
        "pair_weight": "Product of original physical areas, normalized over retained cardinal pairs",
    }


def grid_diagnostics(value, geom, shapes):
    # Pole is one thermal DOF; exclude its longitude copies from texture statistics.
    active = geom["active"] & (abs(geom["lat"]) < 89.999)
    pairs = adjacent_pairs(shapes, active)
    result = pair_diagnostics(value, geom["area"], pairs)
    variance = float(
        np.average(np.var(value[:, active], axis=0), weights=geom["area"][active])
    )
    result["area_mean_local_temporal_variance_K2"] = variance
    result["centred_neighbour_RMS_over_sqrt_twice_local_variance"] = (
        result["centred_RMS_K"] / np.sqrt(2 * variance) if variance else None
    )
    xyz = stat.xyz(geom["lat"], geom["lon"])
    distance = (
        2
        * 6371.229
        * np.arcsin(
            np.minimum(
                1.0, np.linalg.norm(xyz[pairs[:, 0]] - xyz[pairs[:, 1]], axis=1) / 2
            )
        )
    )
    result["distance_bins"] = stat.coherence(
        value,
        geom["area"],
        pairs,
        distance,
        np.zeros(len(pairs)),
        np.array([0, 25, 50, 75, 100.0]),
    )["all"]
    result["pairs_sha256_arrays"] = hashlib.sha256(pairs.tobytes()).hexdigest()
    worst = result["monthly_worst_pair_indices"]
    result["monthly_worst_pair_latitude"] = geom["lat"][worst]
    result["monthly_worst_pair_longitude"] = geom["lon"][worst]
    checker = np.zeros(len(value))
    weight = 0.0
    max_checker = np.zeros(len(value))
    offset = 0
    worst_checker = np.zeros(len(value), dtype=int)
    for shape in shapes:
        ids = np.arange(np.prod(shape)).reshape(shape) + offset
        aa, bb, cc, dd = (
            ids[:-1],
            np.roll(ids, -1, 1)[:-1],
            ids[1:],
            np.roll(ids, -1, 1)[1:],
        )
        valid = active[aa] & active[bb] & active[cc] & active[dd]
        ids4 = [a[valid] for a in [aa, bb, cc, dd]]
        w = np.mean([geom["area"][p] for p in ids4], axis=0)
        contrast = (
            value[:, ids4[0]]
            - value[:, ids4[1]]
            - value[:, ids4[2]]
            + value[:, ids4[3]]
        ) / 4
        checker += (contrast * contrast) @ w
        where = np.argmax(abs(contrast), axis=1)
        candidate = abs(contrast)[np.arange(len(value)), where]
        take = candidate > max_checker
        worst_checker[take] = ids4[0][where[take]]
        max_checker = np.maximum(max_checker, candidate)
        weight += w.sum()
        offset += np.prod(shape)
    result["checker_2x2_RMS_K"] = np.sqrt(checker / weight)
    result["checker_2x2_maximum_K"] = max_checker
    result["checker_maximum_upper_left_latitude"] = geom["lat"][worst_checker]
    result["checker_maximum_upper_left_longitude"] = geom["lon"][worst_checker]
    result["checker_definition"] = (
        "(T00-T01-T10+T11)/4, complete active 2x2 stencils, area mean; poles excluded. Frontal curvature also contributes; not a ringing acceptance threshold."
    )
    return result


def load_trajectory(root, label, active):
    source, phase = label.split("_")
    path = accepted_path if source == "B2" else case_path
    native = []
    paths = {}
    for h in ["north", "south"]:
        vv = []
        paths[h] = []
        for m in BASELINE_MONTHS[1:]:
            p = path(root, phase, h, m)
            assert not (p / "failure.json").exists()
            with xr.open_dataset(p / "states.nc") as d:
                assert d.temperature_anomaly.dtype == np.dtype("f8")
                assert d.time.values[-1] == (m + 1).astype("datetime64[ns]")
                vv.append(d.temperature_anomaly.values[-1].ravel())
            paths[h].append(str(p.relative_to(root)))
        native.append(np.stack(vv))
    result = np.concatenate(native, axis=1)
    result = np.concatenate([np.where(active, 0.0, np.nan)[None], result])
    assert np.isfinite(result[:, active]).all()
    return result, paths


def quadratic_budgets(
    root, out, label, value, common, paths, operator, geom, area, cells, groups
):
    active = geom["active"]
    weights = [
        (geom["area"][active], (geom["area"] * geom["depth"])[active]),
        (area, np.asarray(operator.sum(axis=1)).ravel()),
    ]
    values = [value[:, active], common]
    refs = [v[1:].mean(0) for v in values]
    # support, reference, weight, group, month, process, sign
    budget = np.empty((2, 2, 2, len(GROUPS), 60, 7, 3))
    endpoint = np.empty((2, 2, 2, len(GROUPS), 61))
    norm = np.array(
        [
            [[w[m].sum() for m in gr.values()] for w in ww]
            for gr, ww in zip(groups, weights)
        ]
    )
    maps = np.zeros((2, 7, len(area)))
    state_error = quadratic_error = 0.0
    for s, v in enumerate(values):
        for r, ref in enumerate([0.0, refs[s]]):
            for w, ww in enumerate(weights[s]):
                for g, mask in enumerate(groups[s].values()):
                    endpoint[s, r, w, g] = (
                        0.5
                        * ((v[:, mask] - np.broadcast_to(ref, v.shape[1])[mask]) ** 2)
                        @ (ww[mask] / ww[mask].sum())
                    )
    for i, m in enumerate(BASELINE_MONTHS[1:]):
        days = float(
            ((m + 1).astype("datetime64[D]") - m.astype("datetime64[D]"))
            / np.timedelta64(1, "D")
        )
        increments = []
        for h in ["north", "south"]:
            with xr.open_dataset(root / paths[h][i] / "tendencies.nc") as d:
                increments.append(
                    np.stack([d[k].values.ravel() for k in COMPONENTS]) * days
                )
        delta = np.concatenate(increments, axis=1)
        state_error = max(
            state_error,
            float(abs((value[i + 1] - value[i] - delta.sum(0))[active]).max()),
        )
        observed = stat.aggregate_model(operator, delta, active)
        for s, inc in enumerate([delta[:, active], observed]):
            for r, ref in enumerate([0.0, refs[s]]):
                allocation, change, error = quadratic_allocation(
                    values[s][i], values[s][i + 1], inc[:-1], inc[-1], ref
                )
                quadratic_error = max(quadratic_error, float(abs(error).max()))
                if s == 1:
                    maps[r] += allocation
                for w, ww in enumerate(weights[s]):
                    for g, mask in enumerate(groups[s].values()):
                        a = allocation[:, mask]
                        wt = ww[mask] / ww[mask].sum()
                        budget[s, r, w, g, i] = np.stack(
                            [a @ wt, np.maximum(a, 0) @ wt, np.minimum(a, 0) @ wt],
                            axis=-1,
                        )
    np.testing.assert_allclose(
        budget[..., 0].sum(-1).sum(-1),
        endpoint[..., -1] - endpoint[..., 0],
        atol=2e-11,
        rtol=1e-10,
    )
    write_dataset(
        xr.Dataset(
            {"allocation": (("reference", "process", "cell"), maps)},
            coords={
                "reference": ["zero", "temporal_mean"],
                "process": COMPONENTS,
                "cell": cells,
            },
            attrs={
                "units": "K2",
                "operator": "States/increments aggregated before quadratic products; cell ordering is original common_grid_model.nc",
            },
        ),
        out / f"{label}_quadratic_maps.nc",
    )
    return (
        budget,
        endpoint,
        norm,
        {
            "maximum_state_identity_error_K": state_error,
            "maximum_quadratic_identity_error_K2": quadratic_error,
        },
    )


def analyze(root):
    start = perf_counter()
    base = root / DESTINATION
    out = base / "response"
    assert read(base / "production_runtime.json")["complete"]
    assert read(base / "numerical_acceptance.json")["all_passed"]
    if out.exists():
        raise FileExistsError("Preserve completed/partial response")
    out.mkdir()
    archive(root, "analysis")
    geom, regions = geometry(root)
    active = geom["active"]
    old = root / "runs/scientific_analysis/o02_statistical_evaluation"
    with xr.open_dataset(old / "common_grid_model.nc") as d:
        cells, area, depth = d.cell.values, d.active_overlap_area.values, d.H_m.values
        lat, lon = d.latitude.values, d.longitude.values
        months = d.integration_month.values.astype("datetime64[M]")
        fully_e3 = d.fully_E3.values.astype(bool)
    op = load_npz(
        root
        / "runs/scientific_analysis/o01_argo_fixed_layer_observations/model_volume_weights.npz"
    )[cells].tocsr()
    shapes = []
    core, edge = [], []
    for h in ["north", "south"]:
        with xr.open_dataset(
            root
            / f"runs/scientific_analysis/v02r_fixed_layer_baseline/{h}_geometry_initial.nc"
        ) as d:
            shapes.append(d.active.shape)
        with xr.open_dataset(
            root / f"data/processed/cnes_cls22_candidate/E3_{h}_coarse.nc"
        ) as d:
            core.append(d.core.values.ravel() == 1)
            edge.append(d.boundary_adjacent.values.ravel() == 1)
    core, edge = np.concatenate(core), np.concatenate(edge)
    target_domains = domains(np.arange(-64.5, 80), np.arange(-179.5, 180))
    groups = [
        masks({k: v[active] for k, v in regions.items()}, geom["depth"][active]),
        masks({k: v.ravel()[cells] for k, v in target_domains.items()}, depth),
    ]
    selected = np.zeros(145 * 360, bool)
    selected[cells] = True
    fullpairs = adjacent_pairs([(145, 360)], selected)
    lookup = np.full(len(selected), -1)
    lookup[cells] = np.arange(len(cells))
    commonpairs = lookup[fullpairs]
    cached = read(root / C / "statistics.json")
    statistics_all = {}
    grid = {}
    common_grid = {}
    sources = {}
    records = {}
    maps = {}
    comparisons = {}
    closures = {}
    budgets = []
    endpoints = []
    support_context = {}
    contrast_case = None
    for label in LABELS:
        full, paths = load_trajectory(root, label, active)
        common = stat.aggregate_model(op, full, active)
        records[label] = (common[1:], months)
        sources[label] = {
            "paths": paths,
            "initial_state_reference": {
                h: str((root / B2 / "response" / f"initial_{h}.nc").relative_to(root))
                for h in ["north", "south"]
            },
            "initialization": "Fresh exactly zero state; shared immutable zero fields by reference, no boundary history reused",
            "states": 61,
        }
        grid[label] = grid_diagnostics(full[1:], geom, shapes)
        common_grid[label] = pair_diagnostics(common[1:], area, commonpairs)
        native_variance = np.var(full[1:], axis=0)
        support_context[label] = {"physical": {}, "common": {}}
        for name, use in {
            "E3_core": core,
            "E3_nonadjacent_core": core & ~edge,
            "E3_open_adjacent_core": core & edge,
            "unsupported_active_fringe": active & ~core,
        }.items():
            support_context[label]["physical"][name] = {
                "area_mean_local_variance_K2": float(
                    np.average(native_variance[use], weights=geom["area"][use])
                ),
                "area_m2": float(geom["area"][use].sum()),
                "cells": int(use.sum()),
            }
        for name, use in {
            "fully_E3": fully_e3,
            "partially_supported": ~fully_e3,
        }.items():
            support_context[label]["common"][name] = small_metrics(
                common[1:, use], area[use], months
            )
        if label == "D_model":
            contrast_case = contrast_diagnosis(root, full[1:], geom, shapes)
        if label.startswith("D"):
            statistics_all[label], amp = statistics(common, area, groups[1], cells, old)
            maps[label + "_variance_K2"] = ("cell", amp["local_variance"])
            maps[label + "_lag1"] = ("cell", amp["local_acf"][0])
            b, e, n, c = quadratic_budgets(
                root, out, label, full, common, paths, op, geom, area, cells, groups
            )
            budgets.append(b)
            endpoints.append(e)
            closures[label] = c
            write_dataset(
                xr.Dataset(
                    {
                        "local_temporal_variance_K2": (
                            "physical_cell",
                            np.var(full[1:, active], axis=0),
                        ),
                        "minimum_K": ("physical_cell", full[1:, active].min(axis=0)),
                        "maximum_K": ("physical_cell", full[1:, active].max(axis=0)),
                    },
                    coords={"physical_cell": np.flatnonzero(active)},
                    attrs={
                        "geometry": "Unchanged V02-R north then south; no copied geometry; initialization excluded"
                    },
                ),
                out / f"{label}_native_maps.nc",
            )
        else:
            statistics_all[label] = cached["annual24_" + label.split("_")[1]]
            with xr.open_dataset(root / C / "common_diagnostic_maps.nc") as d:
                np.testing.assert_allclose(
                    np.var(common[1:], axis=0),
                    d["annual24_" + label.split("_")[1] + "_variance"].values,
                    atol=2e-14,
                    rtol=2e-13,
                )
        print("V03-D analysis", label, flush=True)
    # Read existing observations only; preserve their original convention/windows.
    with xr.open_dataset(
        root
        / "data/processed/argo_fixed_layer/potential_temperature/argo_fixed_layer_potential_temperature.nc"
    ) as d:
        mask = d.joint_support.values == 1
        np.testing.assert_array_equal(np.flatnonzero(mask), cells)
        om = d.time.values.astype("datetime64[M]")
        obs = d.theta_prime_candidate.values[:, mask]
    for name, first in [("Argo_A", "2008-02"), ("Argo_B", "2013-02")]:
        ix = stat.calendar_window(om, first, 60)
        records[name] = (obs[ix], om[ix])
        common_grid[name] = pair_diagnostics(obs[ix], area, commonpairs)
        support_context[name] = {
            "common": {
                name: small_metrics(obs[ix][:, use], area[use], om[ix])
                for name, use in {
                    "fully_E3": fully_e3,
                    "partially_supported": ~fully_e3,
                }.items()
            }
        }
    for label in ["D_model", "D_control"]:
        comparisons[label] = {}
        for name, (x, mm) in records.items():
            comp = stat.variance_comparison(
                np.var(records[label][0], axis=0), np.var(x, axis=0), area
            )
            comp.pop("local_ratio")
            comparisons[label][name] = comp
    sensitivity = {}
    seasonal = {}
    old_season_summary = read(old / "regional_statistics.json")["calendar_removed"]
    old_season_eof = read(old / "eof_statistics.json")["calendar_removed"]
    old_season_projection = read(old / "observed_basis_projections.json")[
        "calendar_removed"
    ]
    b2_season_summary = read(root / B2 / "response/regional_statistics.json")[
        "calendar_removed"
    ]
    b2_season_eof = read(root / B2 / "response/eof_statistics.json")["calendar_removed"]
    b2_season_projection = read(root / B2 / "response/observed_basis_projections.json")[
        "calendar_removed"
    ]
    for region in REGION_NAMES:
        use = groups[1][region]
        a = area[use]
        sensitivity[region] = {}
        seasonal[region] = {}
        for name, (x, mm) in records.items():
            sensitivity[region][name] = {
                "calendar_removed": small_metrics(x[:, use], a, mm, True),
                "exclude_first12": small_metrics(x[12:, use], a, mm[12:]),
                "calendar_removed_exclude_first12": small_metrics(
                    x[12:, use], a, mm[12:], True
                ),
            }
            if name.startswith("Argo") or name == "B2_model":
                key = name if name.startswith("Argo") else "V03B2"
                ss, ee, pp = (
                    (old_season_summary, old_season_eof, old_season_projection)
                    if name.startswith("Argo")
                    else (b2_season_summary, b2_season_eof, b2_season_projection)
                )
                seasonal[region][name] = {
                    "eigenvalues": ee[region][key]["eigenvalues"],
                    "fractions": ee[region][key]["fractions"],
                    "observed_basis": pp[region][key],
                    "mean_local_lag1": ss[region][key]["area_mean_local_acf"][0],
                    "reused": True,
                }
                continue
            # Limited seasonal EOF/projection/persistence with original seasonal basis.
            y = stat.centre(x[:, use], mm, True)
            e = stat.eof(y, a)
            basis = saved_basis(
                old, "calendar_removed", region, "observed_basis", cells[use]
            )
            p = stat.project(y, basis, a)
            p.pop("scores_K")
            acf = stat.acf(y)[0][0]
            finite = np.isfinite(acf)
            seasonal[region][name] = {
                "eigenvalues": e["eigenvalues"],
                "fractions": e["fractions"],
                "observed_basis": p,
                "mean_local_lag1": float(np.average(acf[finite], weights=a[finite])),
            }
    # Same original spatial pairs, now also expose the shortest existing bins.
    seasonal_coherence = {}
    original_coherence = read(old / "spatial_coherence.json")
    b2_coherence = read(root / B2 / "response/spatial_coherence.json")[
        "calendar_removed"
    ]
    for basin in REGION_NAMES[3:]:
        with np.load(old / f"pairs_{basin.replace(' ', '_')}.npz") as p:
            seasonal_coherence[basin] = {
                name: (
                    original_coherence[basin]["calendar_removed"][name]
                    if name.startswith("Argo")
                    else b2_coherence[basin]["V03B2"]
                    if name == "B2_model"
                    else stat.coherence(
                        stat.centre(x, mm, True),
                        area,
                        p["pairs"],
                        p["distance_km"],
                        p["direction"],
                        p["bin_edges_km"],
                    )
                )
                for name, (x, mm) in records.items()
            }
    coordinates = {
        "trajectory": ["D_model", "D_control"],
        "support": ["physical", "common"],
        "reference": ["zero", "temporal_mean"],
        "weight": ["area", "volume"],
        "group": GROUPS,
        "interval": months.astype(str),
        "process": COMPONENTS,
        "sign": ["net", "positive", "negative"],
        "state": np.arange(61),
    }
    dims = (
        "trajectory",
        "support",
        "reference",
        "weight",
        "group",
        "interval",
        "process",
        "sign",
    )
    ds = xr.Dataset(
        {
            "allocation": (dims, np.stack(budgets)),
            "endpoint_quadratic": (dims[:5] + ("state",), np.stack(endpoints)),
            "normalization": (("support", "weight", "group"), n),
        },
        coords=coordinates,
        attrs={
            "units": "K2 normalized by area or physical volume; multiply normalization for K2 m2 or K2 m3; not heat J",
            "method": "V03-C endpoint midpoint allocation; constant own60endpoint temporal mean; process increments in K from exact calendar days",
            "diffusion_channel": "Retained polar representation projection; physical diffusive exchange is exactly zero",
            "reference_budget_path": str(root / C / "monthly_quadratic_budgets.nc"),
        },
    )
    write_dataset(ds, out / "quadratic_budgets.nc")
    write_dataset(
        xr.Dataset(
            maps,
            coords={
                "cell": cells,
                "latitude": ("cell", lat),
                "longitude": ("cell", lon),
            },
        ),
        out / "statistical_maps.nc",
    )
    for name, value in [
        ("statistics", statistics_all),
        ("grid_diagnostics", grid),
        ("common_neighbours", common_grid),
        ("variance_patterns", comparisons),
        ("sensitivities", sensitivity),
        ("seasonal_statistics", seasonal),
        ("seasonal_coherence", seasonal_coherence),
        ("closure", closures),
        ("accepted_source_index", sources),
        ("support_context", support_context),
        ("contrast_case", contrast_case),
    ]:
        save(out / f"{name}.json", value)
    checkpoints = checkpoint_diagnostics(root, geom, shapes)
    save(out / "checkpoint_grid_comparisons.json", checkpoints)
    phys, num = verify_science(root)
    original_heat = read(root / B2 / "response/physical_budgets.json")["V03B2"]
    source_heat_comparison = {}
    for phase in ["model", "control"]:
        source_heat_comparison[phase] = {}
        for name in ["atmospheric_forcing_J", "ekman_mean_gradient_J"]:
            key = "budget / " + name
            new, original = (
                phys[phase]["integrated_J"][key],
                original_heat[phase]["integrated_J"][key],
            )
            np.testing.assert_allclose(new, original, rtol=1e-12, atol=1e5)
            source_heat_comparison[phase][name] = {
                "new_J": new,
                "reference_J": original,
                "difference_J": new - original,
            }
    save(out / "prescribed_source_energy_comparison.json", source_heat_comparison)
    save(out / "physical_budgets.json", phys)
    save(out / "numerical_verification.json", num)
    save(
        out / "reference_advection_norm_changes.json",
        reference_advection_norm_changes(root),
    )
    save(
        out / "reused_reference_statistics.json",
        {
            n: {"path": str((old / n).relative_to(root)), "sha256": checksum(old / n)}
            for n in [
                "regional_statistics.json",
                "eof_statistics.json",
                "observed_basis_projections.json",
                "spatial_coherence.json",
                "sampling_windows.json",
                "physical_context.json",
            ]
        },
    )
    figures(root, out, statistics_all, grid, np.stack(budgets), contrast_case)
    save(
        out / "analysis_runtime.json",
        {
            "complete": True,
            "seconds": perf_counter() - start,
            "three_figure_families": True,
        },
    )
    return closures


def reference_advection_norm_changes(root):
    """Net actual A-stage changes from existing norms; no invented RHS evidence."""
    result = {}
    for name, path in [("B2", accepted_path), ("D", case_path)]:
        total = 0.0
        for h in ["north", "south"]:
            previous = 0.0
            for month in BASELINE_MONTHS[1:]:
                for row in read(path(root, "model", h, month) / "monitor.json"):
                    current = 0.5 * row["volume_weighted_square_norm_K2_m3"]
                    if row["operator"] == "A":
                        total += current - previous
                    previous = current
        result[name] = {
            "net_A_stage_quadratic_change_K2_m3": total,
            "interpretation": "Net physical advection, boundary/divergence and numerical effects together; no isolated B2 spatial/RK defect was saved",
        }
    return result


def contrast_diagnosis(root, value, geom, shapes):
    """Locate the largest endpoint four-neighbour contrast without changing masks."""
    best = (-1.0, None)
    offset = 0
    for h, shape in zip(["north", "south"], shapes):
        active = geom["active"][offset : offset + np.prod(shape)].reshape(shape)
        latitude = geom["lat"][offset : offset + np.prod(shape)].reshape(shape)[:, 0]
        use = active.copy()
        for dy, dx in [(1, 0), (-1, 0), (0, 1), (0, -1)]:
            use &= np.roll(active, (dy, dx), (0, 1))
        use[[0, -1]] = False
        for row in range(1, len(latitude) - 1):
            if not np.isclose(
                latitude[row - 1] - latitude[row], latitude[row] - latitude[row + 1]
            ):
                use[row] = False
        t = value[:, offset : offset + np.prod(shape)].reshape((60, *shape))
        contrast = t - 0.25 * (
            np.roll(t, 1, 1) + np.roll(t, -1, 1) + np.roll(t, 1, 2) + np.roll(t, -1, 2)
        )
        absolute = np.where(use[None], abs(contrast), -1.0)
        index = np.unravel_index(np.argmax(absolute), absolute.shape)
        if absolute[index] > best[0]:
            best = (float(absolute[index]), (h, *index))
        offset += np.prod(shape)
    magnitude, (h, interval, row, col) = best
    month = BASELINE_MONTHS[interval + 1]
    # Preserve cyclic longitude for a rare edge-case location.
    xx = np.arange(col - 1, col + 2) % shapes[0][1]
    result = {
        "maximum_endpoint_four_neighbour_contrast_K": magnitude,
        "hemisphere": h,
        "month": str(month),
        "row": int(row),
        "column": int(col),
        "stencils": {},
    }
    with xr.open_dataset(
        root / f"data/processed/cnes_cls22_candidate/E3_{h}_coarse.nc"
    ) as g:
        result["latitude"] = float(g.latitude.values[row])
        result["longitude"] = float((g.longitude.values[col] + 180) % 360 - 180)
        result["latitude_rows"] = g.latitude.values[row - 1 : row + 2]
        result["longitude_columns"] = (g.longitude.values[xx] + 180) % 360 - 180
        result["geometry"] = {
            k: g[k].values[row - 1 : row + 2][:, xx]
            for k in ["H", "active", "core", "boundary_adjacent", "lambda"]
        }
    for label in LABELS:
        source, phase = label.split("_")
        path = (accepted_path if source == "B2" else case_path)(root, phase, h, month)
        with xr.open_dataset(path / "states.nc") as d:
            result["stencils"][label] = d.temperature_anomaly.values[
                -1, row - 1 : row + 2
            ][:, xx]
        if label in ["D_model", "D_control"]:
            with xr.open_dataset(path / "tendencies.nc") as d:
                result[label + "_centre_K_day"] = {
                    k: float(d[k].values[row, col]) for k in COMPONENTS
                }
    result["interpretation"] = (
        "Endpoint diagnostic, not an extra integration. Compare original transport support, control-only source response and active neighbours before labelling a sharp cell as numerical ringing. Primary support is not altered."
    )
    return result


def checkpoint_diagnostics(root, geom, shapes):
    result = []
    for index in [1, 13]:
        states = {}
        for side in ["half", "quarter"]:
            values = []
            for h in ["north", "south"]:
                p = (
                    case_path(root, "model", h, BASELINE_MONTHS[index])
                    if side == "half"
                    else root
                    / DESTINATION
                    / "numerical_verification"
                    / h
                    / str(BASELINE_MONTHS[index])
                )
                with xr.open_dataset(p / "states.nc") as d:
                    values.append(d.temperature_anomaly.values[-1].ravel())
            states[side] = np.concatenate(values)[None]
        # One snapshot has no temporal correlation. Reuse only spatial texture.
        for side, v in states.items():
            diagnostic = grid_diagnostics(v, geom, shapes)
            result.append(
                {
                    "index": index,
                    "side": side,
                    "neighbour_RMS_K": diagnostic["raw_RMS_K"],
                    "checker_2x2_RMS_K": diagnostic["checker_2x2_RMS_K"][0],
                    "checker_2x2_maximum_K": diagnostic["checker_2x2_maximum_K"][0],
                }
            )
    return result


def verify_science(root):
    base = root / DESTINATION
    config(root)
    assert read(base / "production_runtime.json")["complete"]
    assert read(base / "numerical_acceptance.json")["all_passed"]
    physical = {}
    numerical = {}
    snapshots = [read(p) for p in (base / "sources").glob("*/manifest.json")]
    for phase in ["model", "control"]:
        sums = {}
        checks = []
        runtime = 0.0
        q = {}
        projection = 0.0
        identity = 0.0
        source_error = 0.0
        for h in ["north", "south"]:
            with xr.open_dataset(
                root
                / f"runs/scientific_analysis/v02r_fixed_layer_baseline/{h}_geometry_initial.nc"
            ) as g:
                active = g.active.values.astype(bool)
                previous = np.where(active, 0.0, np.nan)
                area, depth, lat = g.area.values, g.H.values, g.latitude.values
            forcing = provider(root, h)
            for i, m in enumerate(BASELINE_MONTHS[1:], 1):
                p = case_path(root, phase, h, m)
                ex = read(p / "execution.json")
                assert ex["configuration_sha256"] == checksum(root / CONFIG)
                assert (
                    ex["index"] == i
                    and ex["days"] == 0.5
                    and ex["control"] == (phase == "control")
                )
                assert ex["forcing_identity"] == forcing.identity
                assert any(
                    all(s.get(k) == v for k, v in ex["code_sha256"].items())
                    for s in snapshots
                )
                check = case_summary(p)
                checks.append(
                    {
                        k: v
                        for k, v in check.items()
                        if k not in ["budget", "performance"]
                    }
                )
                runtime += check["performance"]["integration_seconds"]
                proof = read(p / "zero_diffusion.json")
                assert proof["physical_diffusive_flux_exactly_zero"]
                projection = max(projection, proof["maximum_projection_K_day"])
                for record in proof["advection_quadratic"]:
                    for k, v in record.items():
                        q[k] = q.get(k, 0.0) + v
                with (
                    xr.open_dataset(p / "states.nc") as d,
                    xr.open_dataset(p / "tendencies.nc") as t,
                ):
                    final = d.temperature_anomaly.values[-1]
                    assert (
                        final.dtype == np.dtype("f8")
                        and np.isfinite(final[active]).all()
                    )
                    assert d.time.values[-1] == (m + 1).astype("datetime64[ns]")
                    if d.sizes["time"] > 1:
                        np.testing.assert_array_equal(
                            d.temperature_anomaly.values[0], previous
                        )
                    days = float(
                        ((m + 1).astype("datetime64[D]") - m.astype("datetime64[D]"))
                        / np.timedelta64(1, "D")
                    )
                    residual = (
                        final
                        - previous
                        - sum(t[k].values for k in PROCESSES) * days
                        - t.numerical_residual.values * days
                    )
                    np.testing.assert_allclose(residual[active], 0, atol=2e-13)
                    identity = max(identity, float(abs(residual[active]).max()))
                    np.testing.assert_array_equal(
                        t.horizontal_diffusion.values[active],
                        t.native_cap_projection.values[active],
                    )
                    if phase == "control":
                        np.testing.assert_array_equal(
                            t.horizontal_advection.values[active], 0
                        )
                        np.testing.assert_array_equal(
                            t.vertical_exchange.values[active], 0
                        )
                    if i in [1, 13, 60]:
                        for field, name in zip(
                            forcing(i), ["atmospheric_heating", "ekman_heating"]
                        ):
                            expected = shared_polar_tendency(
                                field * 86400 / (1025 * 3990 * depth), area, depth, lat
                            )
                            np.testing.assert_allclose(
                                t[name].values[active],
                                expected[active],
                                atol=2e-14,
                                rtol=2e-12,
                            )
                            source_error = max(
                                source_error,
                                float(
                                    abs(t[name].values[active] - expected[active]).max()
                                ),
                            )
                    previous = final.copy()
                for category, filename in [
                    ("budget", "budget.json"),
                    ("boundary", "physical_exchange.json"),
                ]:
                    for k, v in read(p / filename).items():
                        if k.endswith("_J") and isinstance(v, (int, float)):
                            sums[category + " / " + k] = (
                                sums.get(category + " / " + k, 0.0) + v
                            )
        physical[phase] = {
            "integrated_J": sums,
            "integration_loop_seconds": runtime,
            "advection_quadratic_K2_m3": q,
        }
        numerical[phase] = {
            "cases": checks,
            "max_polar_projection_K_day": projection,
            "maximum_state_identity_error_K": identity,
            "maximum_runtime_source_error_K_day": source_error,
            "physical_horizontal_diffusion_exactly_zero": True,
        }
    for h in ["north", "south"]:
        for i, count in [(1, 56), (13, 58)]:
            result = read(base / f"half_quarter_{h}_{i}.json")
            assert result["all_passed"] and not result["failures"]
            assert {r["time_seconds"] for r in result["rows"]} == {
                j * 43200.0 for j in range(1, count + 1)
            }
            for row in result["rows"]:
                assert (
                    row["rms_K"] <= 0.005
                    and row["p99_K"] <= 0.01
                    and row["maximum_K"] <= 0.05
                )
            for side in ["left", "right"]:
                assert (
                    checksum(root / result[side] / "states.nc")
                    == result[side + "_sha256"]
                )
            case_summary(base / "numerical_verification" / h / str(BASELINE_MONTHS[i]))
    return physical, numerical


def figures(root, out, summary, grid, budget, contrast_case):
    import matplotlib

    matplotlib.use("Agg")
    import matplotlib.pyplot as plt

    old = root / "runs/scientific_analysis/o02_statistical_evaluation"
    obs = read(old / "regional_statistics.json")["primary"]["Global"]
    labels = LABELS + ["Argo_A", "Argo_B"]
    fig, ax = plt.subplots(1, 2, figsize=(12, 4))
    ax[0].bar(
        labels,
        [
            summary[n]["regional"]["Global"]["area_mean_local_variance_K2"]
            if n in summary
            else obs[n]["area_mean_local_variance_K2"]
            for n in labels
        ],
    )
    ax[0].tick_params(axis="x", rotation=30)
    ax[0].set_ylabel("Local temporal variance K²")
    for n in LABELS:
        ax[1].plot(
            HBINS,
            [summary[n]["regional"][b]["area_mean_local_variance_K2"] for b in HBINS],
            "o-",
            label=n,
        )
    ax[1].set_ylabel("Local temporal variance K²")
    ax[1].legend(fontsize=8)
    family = [fig]
    fig, ax = plt.subplots(1, 3, figsize=(15, 4))
    for n in LABELS:
        ax[0].plot(
            np.arange(1, 6),
            np.cumsum(summary[n]["eofs"]["Global"]["fractions"][:5]),
            "o-",
            label=n,
        )
        bins = summary[n]["coherence"]["North Atlantic"]["all"]
        ax[1].plot(
            [(b["low_km"] + b["high_km"]) / 2 for b in bins],
            [b["correlation"] for b in bins],
            "o-",
            label=n,
        )
        ax[2].plot(
            np.arange(1, 13),
            summary[n]["regional"]["Global"]["area_mean_local_acf"],
            label=n,
        )
    ax[0].set(xlabel="EOF count", ylabel="Cumulative variance fraction")
    ax[0].legend(fontsize=8)
    ax[1].set(xlabel="Distance km", ylabel="North Atlantic correlation")
    ax[2].set(xlabel="Lag months", ylabel="Mean local correlation")
    family.append(fig)
    fig, axes = plt.subplots(2, 3, figsize=(16, 9))
    ax = axes[0]
    with xr.open_dataset(root / C / "monthly_quadratic_budgets.nc") as d:
        oldbudget = (
            d.allocation.sel(
                trajectory="annual24_model",
                support="common",
                reference="zero",
                weight="area",
                group="Global",
                sign="net",
            )
            .sum("interval")
            .values
        )
    newbudget = budget[0, 1, 0, 0, 0, :, :, 0].sum(0)
    ax[0].bar(np.arange(7) - 0.18, oldbudget, 0.36, label="B2_model")
    ax[0].bar(np.arange(7) + 0.18, newbudget, 0.36, label="D_model")
    ax[0].set_xticks(
        np.arange(7),
        ["Turb", "Ekman", "Damp", "Adv", "Exchange", "Diff/proj", "Residual"],
        rotation=55,
    )
    ax[0].set_ylabel("Cumulative endpoint allocation K²")
    ax[0].legend(fontsize=8)
    for n in LABELS:
        ax[1].plot(np.arange(1, 61), grid[n]["monthly_RMS_K"], label=n)
        ax[2].plot(np.arange(1, 61), grid[n]["checker_2x2_RMS_K"], label=n)
    ax[1].set(xlabel="Completed month", ylabel="Native cardinal contrast RMS K")
    ax[2].set(xlabel="Completed month", ylabel="Native 2×2 alternating contrast RMS K")
    ax[1].legend(fontsize=8)
    limit = max(
        np.max(abs(contrast_case["stencils"][n]))
        for n in ["B2_model", "D_model", "D_control"]
    )
    for a, name in zip(axes[1], ["B2_model", "D_model", "D_control"]):
        picture = a.imshow(
            contrast_case["stencils"][name], cmap="RdBu_r", vmin=-limit, vmax=limit
        )
        a.set(
            title=f"{name} · {contrast_case['month']}", xticks=range(3), yticks=range(3)
        )
        a.set_xticklabels([f"{v:.3f}°" for v in contrast_case["longitude_columns"]])
        a.set_yticklabels([f"{v:.3f}°" for v in contrast_case["latitude_rows"]])
        a.plot(1, 1, "o", markerfacecolor="none", markeredgecolor="black")
        fig.colorbar(picture, ax=a, label="K", shrink=0.7)
    fig.suptitle(
        "Largest endpoint contrast; circle identifies the centre cell, original E3 support retained"
    )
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
    assert read(out / "response/analysis_runtime.json")["complete"]
    assert read(out / "software_verification.json")["passed"]
    archive(root, "publication")
    p = out / "publication_report.md"
    with p.open("x") as f:
        f.write((root / REPORT).read_text())
    save(
        out / "acceptance.json",
        {
            "single_zero_diffusion_case_complete": True,
            "numerical_and_physical_acceptance": True,
            "observational_validation_claimed": False,
            "default_promoted": False,
        },
    )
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
    assert read(out / "acceptance.json")["single_zero_diffusion_case_complete"]
    with xr.open_dataset(out / "response/quadratic_budgets.nc") as d:
        np.testing.assert_allclose(
            d.allocation.sel(sign="net").sum(["interval", "process"]),
            d.endpoint_quadratic.isel(state=-1) - d.endpoint_quadratic.isel(state=0),
            atol=2e-11,
            rtol=1e-10,
        )
    prior = verify_c(root)
    return {
        "verified": True,
        "sealed_records": len(sealed),
        "preserved_records": len(read(out / "preservation_before.json")),
        "prior": prior,
        "incremental_bytes": sum(
            p.stat().st_size for p in out.rglob("*") if p.is_file()
        ),
    }
