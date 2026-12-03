"""O02 offline evaluation of preserved V02-R and conditional O01-T products."""

import importlib.metadata
import json
import shutil
import subprocess
import tomllib
from pathlib import Path
from time import perf_counter

import numpy as np
import xarray as xr
from scipy.sparse import coo_matrix, load_npz

from ssta_model.analysis import variability as stat
from ssta_model.analysis.historical_transport import REGION_NAMES
from ssta_model.analysis.modern_circulation import domains
from ssta_model.argo_observations import plain, write_dataset
from ssta_model.argo_potential_temperature import CONVENTION
from ssta_model.argo_potential_temperature import verify as verify_o01t
from ssta_model.boundary_consistency import write_json
from ssta_model.data.prepare import checksum
from ssta_model.historical_transport import verify_records

DESTINATION = "runs/scientific_analysis/o02_statistical_evaluation"
CONFIG = "configs/o02_statistical_evaluation.toml"
SOURCES = [
    CONFIG,
    "src/ssta_model/statistical_evaluation.py",
    "src/ssta_model/analysis/variability.py",
    "experiments/evaluate_o02_variability.py",
    "tests/test_variability.py",
]


def read(path):
    return json.loads(Path(path).read_text())


def save(path, value):
    write_json(path, plain(value))


def load_inputs(root, config):
    """Verify immutable sparse geometry and calendar labels before statistics."""
    paths = config["inputs"]
    model_root = root / paths["model"]
    operator = load_npz(root / paths["operator"]).tocsr()
    geometry = xr.load_dataset(root / paths["geometry"])
    old = read(root / Path(paths["geometry"]).parent / "geometry_verification.json")
    verify_records(root, old["source_hashes"])
    observation = xr.open_dataset(root / paths["observations"])
    mask = observation.joint_support.values == 1
    yy, xx = np.meshgrid(
        observation.latitude.values, observation.longitude.values, indexing="ij"
    )
    assert np.all(np.diff(observation.latitude.values) > 0)
    assert np.all(np.diff(observation.longitude.values) > 0)
    rows = np.flatnonzero(mask.ravel())
    w = operator[rows]
    # Reconstruct ONLY the sparse matrix from original immutable contributions.
    reconstructed = coo_matrix(
        (
            geometry.overlap_volume.values,
            (geometry.argo_cell.values, geometry.computational_flat_index.values),
        ),
        shape=operator.shape,
    ).tocsr()
    delta = operator - reconstructed
    assert delta.nnz == 0 or abs(delta.data).max() < 1e-5
    model, active, dates, labels, rates = [], [], [], [], []
    for h in ["north", "south"]:
        g = xr.load_dataset(model_root / f"{h}_geometry_initial.nc")
        with xr.open_dataset(model_root / f"model_{h}_monthly.nc") as d:
            np.testing.assert_array_equal(g.latitude, d.latitude)
            np.testing.assert_array_equal(g.longitude, d.longitude)
            a = g.active.values.astype(bool).ravel()
            assert list(g.active.shape) == old["native"][h]["coarse_shape"]
            assert sum(len(v) for v in active) == old["native"][h]["coarse_flat_offset"]
            model.append(d.temperature_anomaly.values[1:].reshape(60, -1))
            active.append(a)
            dates.append(d.time.values[1:])
            labels.append(d.playback_month.values[1:].astype("datetime64[M]"))
        with xr.open_dataset(
            root / f"data/processed/cnes_cls22_candidate/E3_{h}_coarse.nc"
        ) as e:
            np.testing.assert_allclose(
                e.H.values[a.reshape(g.active.shape)],
                g.H.values[a.reshape(g.active.shape)],
            )
            # Actual applied coarse paired rate is zero outside its support.
            rates.append(
                np.where(e.supported.values == 1, e["lambda"].values, 0).ravel()
            )
    np.testing.assert_array_equal(dates[0], dates[1])
    np.testing.assert_array_equal(labels[0], labels[1])
    months = dates[0].astype("datetime64[M]") - 1
    np.testing.assert_array_equal(months, labels[0])
    np.testing.assert_array_equal(
        months, np.arange("1979-02", "1984-02", dtype="datetime64[M]")
    )
    native = np.concatenate(model, axis=1)
    active = np.concatenate(active)
    value = stat.aggregate_model(w, native, active)
    volume = np.asarray(w.sum(axis=1)).ravel()
    np.testing.assert_allclose(
        volume, observation.effective_layer_volume.values[mask], rtol=3e-15
    )
    const = stat.aggregate_model(w, np.where(active, 7.0, np.nan)[None, :], active)
    np.testing.assert_allclose(const, 7, atol=5e-15)
    lhs = value @ volume
    rhs = np.where(active, native, 0) @ np.asarray(w.sum(axis=0)).ravel()
    integral_error = abs(lhs - rhs).max() / np.sum(abs(value) * volume, axis=1).max()
    assert integral_error < 1e-14
    obs = observation.theta_prime_candidate.values[:, mask]
    source = observation.source_temperature_prime_joint.values[:, mask]
    om = observation.time.values.astype("datetime64[M]")
    stat.calendar_window(om, "2004-01", 180)
    area = observation.active_overlap_area.values[mask]
    assert np.all(area > 0) and np.isfinite(value).all() and np.isfinite(obs).all()
    # Retained native-volume current speed; missing vectors remain unknown.
    speed_num = np.zeros(mask.size)
    speed_vol = np.zeros(mask.size)
    for i, h in enumerate(["north", "south"]):
        with xr.open_dataset(
            root / f"data/processed/cnes_cls22_candidate/supplied_{h}_native.nc"
        ) as d:
            speed = np.hypot(d.M_total_x.values, d.M_total_y.values) / d.H.values
        use = geometry.hemisphere.values == i
        ids = geometry.native_flat_index.values[use]
        v = geometry.overlap_volume.values[use]
        argo = geometry.argo_cell.values[use]
        s = speed.ravel()[ids]
        good = np.isfinite(s)
        speed_num += np.bincount(
            argo[good], weights=v[good] * s[good], minlength=mask.size
        )
        speed_vol += np.bincount(argo[good], weights=v[good], minlength=mask.size)
    speed = np.full(len(rows), np.nan)
    known = speed_vol[rows] >= volume * (1 - 1e-12)
    speed[known] = speed_num[rows][known] / speed_vol[rows][known]
    rate = stat.aggregate_model(w, np.concatenate(rates)[None, :], active)[0]
    e3 = observation.E3_overlap_area.values[mask] >= area * (
        1 - config["statistics"]["fully_E3_relative_area_tolerance"]
    )
    context = {
        "H_m": observation.H_effective.values[mask],
        "speed_m_s": speed,
        "speed_known_volume_fraction": speed_vol[rows] / volume,
        "applied_coarse_obduction_rate_s-1": rate,
        "fully_E3": e3.astype("i1"),
    }
    selection = {
        name: selection[mask]
        for name, selection in domains(
            observation.latitude.values, observation.longitude.values
        ).items()
    }
    coverage = {
        name: {"cells": int(s.sum()), "area_m2": float(area[s].sum())}
        for name, s in selection.items()
    }
    verification = {
        "sparse_shape": operator.shape,
        "selected_cells": len(rows),
        "coverage": coverage,
        "fraction_original_active_area": area.sum() / old["original_active_area"],
        "fully_E3_cells": int(e3.sum()),
        "fully_E3_area_m2": area[e3].sum(),
        "constant_max_error_K": float(abs(const - 7).max()),
        "weighted_integral_relative_error": integral_error,
        "original_sparse_contributions_match": True,
        "original_source_hashes_verified": old["source_hashes"],
        "model_physical_endpoints": dates[0].astype(str).tolist(),
        "completed_integration_months": months.astype(str).tolist(),
        "observation_months": om.astype(str).tolist(),
        "source_convention": CONVENTION,
    }
    coords = {
        "cell": rows,
        "latitude": ("cell", yy[mask]),
        "longitude": ("cell", xx[mask]),
    }
    observation.close()
    return (
        value,
        obs,
        source,
        months,
        om,
        area,
        context,
        selection,
        mask,
        coords,
        dates[0],
        verification,
    )


def small_metrics(x, area, months, seasonal=False):
    """Subset diagnostics without repeated sorting of large distributions."""
    c = stat.centre(x, months, seasonal)
    w = area / area.sum()
    return {
        "area_mean_local_variance_K2": float(w @ np.var(c, axis=0)),
        "area_mean_local_std_K": float(w @ np.std(c, axis=0)),
        "regional_acf": stat.acf(c @ w)[0][:, 0].tolist(),
        "regional_pair_counts": stat.acf(c @ w)[1][:, 0].tolist(),
    }


def compute(root):
    """One statistical evaluation; never executes a model or rewrites products."""
    started = perf_counter()
    out = root / DESTINATION
    if out.exists():
        raise FileExistsError(
            "O02 destination exists: inspect existing evidence; use verify"
        )
    config = tomllib.loads((root / CONFIG).read_text())
    preserved = verify_o01t(root)
    out.mkdir(parents=True)
    before_root = root / "runs/scientific_analysis/o01t_argo_potential_temperature"
    before = read(before_root / "preservation_before.json")
    for name, change in read(before_root / "declared_source_changes.json").items():
        before[name] = change["final_sha256"]
    before.update(read(before_root / "integrity.json"))
    before.update(
        {
            str(p.relative_to(root)): checksum(p)
            for p in before_root.rglob("*")
            if p.is_file() and p.name != ".DS_Store"
        }
    )
    save(out / "preservation_before.json", before)
    save(out / "initial_preservation_verification.json", preserved)
    archive = out / "execution_sources"
    for name in SOURCES:
        target = archive / name
        target.parent.mkdir(parents=True, exist_ok=True)
        shutil.copyfile(root / name, target)
    save(archive / "manifest.json", {k: checksum(root / k) for k in SOURCES})
    inputs = config["inputs"]
    input_paths = [inputs["observations"], inputs["operator"], inputs["geometry"]]
    for h in ["north", "south"]:
        input_paths += [
            f"{inputs['model']}/model_{h}_monthly.nc",
            f"{inputs['model']}/{h}_geometry_initial.nc",
            f"data/processed/cnes_cls22_candidate/E3_{h}_coarse.nc",
            f"data/processed/cnes_cls22_candidate/supplied_{h}_native.nc",
        ]
    save(
        out / "execution.json",
        {
            "base_commit": subprocess.check_output(
                ["git", "rev-parse", "HEAD"], cwd=root, text=True
            ).strip(),
            "input_sha256": {p: checksum(root / p) for p in input_paths},
            "source_sha256": {p: checksum(root / p) for p in SOURCES},
            "versions": {
                p: importlib.metadata.version(p)
                for p in ["numpy", "scipy", "xarray", "netCDF4"]
            },
            "convention": CONVENTION,
            "configuration": config,
        },
    )
    (
        model,
        obs,
        source,
        mm,
        om,
        area,
        context,
        regions,
        mask,
        coords,
        endpoints,
        verification,
    ) = load_inputs(root, config)
    save(out / "aggregation_verification.json", verification)
    print("Aggregation verified", verification["selected_cells"], flush=True)
    ds = xr.Dataset(
        {
            "temperature_anomaly": (("time", "cell"), model),
            "active_overlap_area": ("cell", area),
            **{k: ("cell", v) for k, v in context.items()},
        },
        coords={
            **coords,
            "time": endpoints,
            "integration_month": ("time", mm.astype(str)),
        },
        attrs={
            "observation_operator": inputs["operator"],
            "temperature_units": "K",
            "physical_time": "Completed monthly endpoints, not monthly means",
            "convention": CONVENTION,
        },
    )
    write_dataset(ds, out / "common_grid_model.nc")
    windows = {
        "model": (model, mm),
        "Argo_A": (
            obs[stat.calendar_window(om, "2008-02", 60)],
            om[stat.calendar_window(om, "2008-02", 60)],
        ),
        "Argo_B": (
            obs[stat.calendar_window(om, "2013-02", 60)],
            om[stat.calendar_window(om, "2013-02", 60)],
        ),
    }
    maps, summary, comparisons, eofs, projections, similarities = {}, {}, {}, {}, {}, {}
    for treatment in ["primary", "calendar_removed"]:
        seasonal = treatment != "primary"
        summary[treatment], comparisons[treatment] = {}, {}
        eofs[treatment], projections[treatment], similarities[treatment] = {}, {}, {}
        for region in REGION_NAMES:
            use = regions[region]
            aa = area[use]
            (
                summary[treatment][region],
                eofs[treatment][region],
                projections[treatment][region],
            ) = {}, {}, {}
            es = {}
            for name, (x, months) in windows.items():
                result = stat.amplitude(x[:, use], aa, months, seasonal)
                summary[treatment][region][name] = result["summary"]
                if region == "Global":
                    for variable in ["local_variance", "local_std"]:
                        maps[f"{treatment}_{name}_{variable}"] = (
                            "cell",
                            result[variable],
                        )
                    maps[f"{treatment}_{name}_local_acf"] = (
                        ("lag", "cell"),
                        result["local_acf"][[0, 2, 5]],
                    )
                es[name] = stat.eof(stat.centre(x[:, use], months, seasonal), aa)
                eofs[treatment][region][name] = save_eof(
                    out, treatment, region, name, es[name], coords, use, months
                )
            modern = stat.calendar_window(om, "2008-01", 132)
            es["observed_basis"] = stat.eof(
                stat.centre(obs[modern][:, use], om[modern], seasonal), aa
            )
            eofs[treatment][region]["observed_basis"] = save_eof(
                out,
                treatment,
                region,
                "observed_basis",
                es["observed_basis"],
                coords,
                use,
                om[modern],
            )
            for name, (x, months) in windows.items():
                p = stat.project(
                    stat.centre(x[:, use], months, seasonal), es["observed_basis"], aa
                )
                scores = p.pop("scores_K")
                write_dataset(
                    xr.Dataset(
                        {"projected_score_K": (("sample", "mode"), scores)},
                        coords={
                            "sample": months.astype("datetime64[ns]"),
                            "mode": np.arange(1, 6),
                        },
                    ),
                    out
                    / f"projection_{treatment}_{region.replace(' ', '_')}_{name}.nc",
                )
                projections[treatment][region][name] = p
            for name in ["Argo_A", "Argo_B"]:
                projections[treatment][region][f"model_to_{name}_variance_ratio"] = (
                    np.array(projections[treatment][region]["model"]["variance_K2"])
                    / np.array(projections[treatment][region][name]["variance_K2"])
                )
            similarities[treatment][region] = {
                f"{a}_vs_{b}": stat.eof_similarity(es[a], es[b], aa)
                for a, b in [
                    ("model", "Argo_A"),
                    ("model", "Argo_B"),
                    ("Argo_A", "Argo_B"),
                ]
            }
            vm = np.var(stat.centre(model[:, use], mm, seasonal), axis=0)
            comparisons[treatment][region] = {}
            for name in ["Argo_A", "Argo_B"]:
                x, months = windows[name]
                vo = np.var(stat.centre(x[:, use], months, seasonal), axis=0)
                c = stat.variance_comparison(vm, vo, aa)
                ratio = c.pop("local_ratio")
                comparisons[treatment][region][name] = c
                if region == "Global":
                    maps[f"{treatment}_{name}_variance_ratio"] = ("cell", ratio)
                    maps[f"{treatment}_{name}_variance_difference_K2"] = (
                        "cell",
                        vm - vo,
                    )
            print(treatment, region, "complete", flush=True)
    write_dataset(
        xr.Dataset(
            maps,
            coords={**coords, "lag": [1, 3, 6]},
            attrs={
                "variance_units": "K2",
                "std_units": "K",
                "ratio_units": "1",
                "normalization": "population N; local temporal centring; no spatial recentering",
            },
        ),
        out / "statistical_maps.nc",
    )
    write_dataset(
        xr.Dataset(
            {
                f"{t}_{n}_std_ratio": (
                    "cell",
                    np.sqrt(maps[f"{t}_{n}_variance_ratio"][1]),
                )
                for t in ["primary", "calendar_removed"]
                for n in ["Argo_A", "Argo_B"]
            },
            coords=coords,
            attrs={"units": "1", "zero_denominator": "undefined; no floor"},
        ),
        out / "standard_deviation_ratio_maps.nc",
    )
    export_series(root)
    save(out / "regional_statistics.json", summary)
    save(out / "variance_comparisons.json", comparisons)
    save(out / "eof_statistics.json", eofs)
    save(out / "eof_similarity.json", similarities)
    save(out / "observed_basis_projections.json", projections)
    # Compact annual windows, long contexts and bounded robustness comparisons.
    sampling, sensitivities = {}, {}
    for region in REGION_NAMES:
        use = regions[region]
        sampling[region] = {}
        for start, length, label in [
            (f"{y}-02", 60, f"{y}-02") for y in range(2008, 2014)
        ] + [("2004-01", 180, "full_2004_2018"), ("2008-01", 132, "modern_2008_2018")]:
            ids = stat.calendar_window(om, start, length)
            sampling[region][label] = {
                "months": om[ids].astype(str).tolist(),
                **{
                    t: small_metrics(
                        obs[ids][:, use], area[use], om[ids], t == "calendar_removed"
                    )
                    for t in ["primary", "calendar_removed"]
                },
            }
        flagged_arctic = (coords["latitude"][1] == 79.5) & (
            coords["longitude"][1] == -3.5
        )
        flagged_fronts = (
            (coords["latitude"][1] == 40.5) & (coords["longitude"][1] == -48.5)
        ) | ((coords["latitude"][1] == 41.5) & (coords["longitude"][1] == -61.5))
        sensitivities[region] = {}
        for label, selection, skip in [
            ("exclude_first_12", use, 12),
            ("fully_E3", use & context["fully_E3"].astype(bool), 0),
            ("exclude_Arctic_flag", use & ~flagged_arctic, 0),
            ("exclude_frontal_locations", use & ~flagged_fronts, 0),
        ]:
            sensitivities[region][label] = {
                "cells": int(selection.sum()),
                "area_m2": float(area[selection].sum()),
            }
            if not selection.any():
                continue
            for name, (x, months) in windows.items():
                sensitivities[region][label][name] = small_metrics(
                    x[skip:, selection], area[selection], months[skip:]
                )
                if label.startswith("exclude_") and label != "exclude_first_12":
                    sensitivities[region][label][name]["raw_distribution"] = (
                        stat.distribution(x[:, selection], area[selection])
                    )
        sensitivities[region]["source_temperature_reference"] = {}
        for name, start in [("Argo_A", "2008-02"), ("Argo_B", "2013-02")]:
            ids = stat.calendar_window(om, start, 60)
            sensitivities[region]["source_temperature_reference"][name] = small_metrics(
                source[ids][:, use], area[use], om[ids]
            )
    save(out / "sampling_windows.json", sampling)
    save(out / "sensitivities.json", sensitivities)
    context_result = {}
    groups = {name: use for name, use in regions.items() if name not in REGION_NAMES}
    groups.update(
        {
            "H_lt50": context["H_m"] < 50,
            "H_50_150": (context["H_m"] >= 50) & (context["H_m"] < 150),
            "H_ge150": context["H_m"] >= 150,
            "speed_lt005": context["speed_m_s"] < 0.05,
            "speed_005_02": (context["speed_m_s"] >= 0.05)
            & (context["speed_m_s"] < 0.2),
            "speed_ge02": context["speed_m_s"] >= 0.2,
            "rapid_applied_obduction_lt30day": context[
                "applied_coarse_obduction_rate_s-1"
            ]
            > 1 / (30 * 86400),
            "fully_E3": context["fully_E3"].astype(bool),
            "partial_E3": ~context["fully_E3"].astype(bool),
        }
    )
    for name, use in groups.items():
        context_result[name] = {
            "cells": int(use.sum()),
            "area_m2": float(area[use].sum()),
        }
        if use.any():
            for dataset, (x, months) in windows.items():
                context_result[name][dataset] = small_metrics(
                    x[:, use], area[use], months
                )
    save(out / "physical_context.json", context_result)
    correlations = {}
    for basin in REGION_NAMES[3:]:
        full = np.zeros(mask.shape, bool)
        full[mask] = regions[basin]
        with xr.open_dataset(root / inputs["observations"]) as d:
            pairs, distance, direction, bins = stat.sampled_pairs(
                coords["latitude"][1],
                coords["longitude"][1],
                regions[basin],
                full,
                d.latitude.values,
                d.longitude.values,
                config["coherence"]["seed"],
            )
        np.savez_compressed(
            out / f"pairs_{basin.replace(' ', '_')}.npz",
            pairs=pairs,
            distance_km=distance,
            direction=direction,
            bin_edges_km=bins,
        )
        correlations[basin] = {
            "pair_count": len(pairs),
            "seed": config["coherence"]["seed"],
            "direction_codes": {
                "0": "oblique",
                "1": "zonal within22.5deg",
                "2": "meridional within22.5deg",
            },
            **{
                t: {
                    name: stat.coherence(
                        stat.centre(x, months, t == "calendar_removed"),
                        area,
                        pairs,
                        distance,
                        direction,
                        bins,
                    )
                    for name, (x, months) in windows.items()
                }
                for t in ["primary", "calendar_removed"]
            },
        }
    save(out / "spatial_coherence.json", correlations)
    figures(
        out,
        coords,
        summary,
        comparisons,
        sampling,
        sensitivities,
        similarities,
        projections,
        correlations,
        context_result,
    )
    save(
        out / "analysis_runtime.json",
        {
            "seconds_including_initial_preservation": perf_counter() - started,
            "incremental_product_bytes_at_analysis_end": sum(
                p.stat().st_size for p in out.rglob("*") if p.is_file()
            ),
            "no_simulation_or_observational_conversion_executed": True,
        },
    )
    return {"directory": str(out), "analysis_completed": True}


def save_eof(out, treatment, region, name, e, coords, use, months):
    slug = region.replace(" ", "_")
    pattern = e["pattern_K"]
    r, count = stat.acf(e["pc_sigma"])
    ds = xr.Dataset(
        {
            "amplitude_pattern_K": (("mode", "cell"), pattern),
            "area_unit_pattern": (("mode", "cell"), e["unit_pattern"]),
            "pc_sigma": (("sample", "mode"), e["pc_sigma"]),
            "pc_physical_K": (("sample", "mode"), e["pc_physical_K"]),
        },
        coords={
            "mode": np.arange(1, len(pattern) + 1),
            "cell": coords["cell"][use],
            "latitude": ("cell", coords["latitude"][1][use]),
            "longitude": ("cell", coords["longitude"][1][use]),
            "sample": months.astype("datetime64[ns]"),
        },
        attrs={
            "normalization": "domain area fractions sum1; unit patterns area orthonormal; amplitude patterns represent one population-standard-deviation PC; signs arbitrary",
            "sample_coordinate": "integration month for model; mapped calendar month for observations",
        },
    )
    write_dataset(ds, out / f"eof_{treatment}_{slug}_{name}.nc")
    return {
        k: v
        for k, v in e.items()
        if k not in ["pattern_K", "unit_pattern", "pc_sigma", "pc_physical_K"]
    } | {
        "pc_acf": r.T,
        "pc_acf_pair_counts": count.T,
        "cumulative_explained_variance": np.cumsum(e["fractions"]),
    }


def verify(root):
    out = root / DESTINATION
    verify_records(root, read(out / "preservation_before.json"))
    execution = read(out / "execution.json")
    verify_records(root, execution["input_sha256"])
    verify_records(
        out / "execution_sources", read(out / "execution_sources/manifest.json")
    )
    if (out / "integrity.json").exists():
        verify_records(root, read(out / "integrity.json"))
    else:
        raise FileNotFoundError("O02 has not been finalized")
    verify_records(out / "final_sources", read(out / "final_sources/manifest.json"))
    aggregation = read(out / "aggregation_verification.json")
    with xr.open_dataset(out / "common_grid_model.nc") as d:
        assert (
            d.sizes["time"] == 60 and d.sizes["cell"] == aggregation["selected_cells"]
        )
        assert d.temperature_anomaly.dtype == np.dtype("f8")
        assert np.isfinite(d.temperature_anomaly.values).all()
    for treatments in read(out / "eof_statistics.json").values():
        for region in treatments.values():
            for result in region.values():
                assert result["reconstruction_relative_error"] < 1e-10
                assert abs(sum(result["fractions"]) - 1) < 1e-12
    return {
        "verified": True,
        "preserved_files": len(read(out / "preservation_before.json")),
        "sealed_files": len(read(out / "integrity.json")),
        "original_evidence_unchanged": True,
    }


def finalize(root):
    out = root / DESTINATION
    verify_records(root, read(out / "preservation_before.json"))
    save(
        out / "acceptance.json",
        {
            "statistical_methodology_accepted": True,
            "minimum_agreement_threshold": None,
            "conditional_observational_convention": CONVENTION,
            "preservation_passed": True,
            "numerical_verification_is_not_independent_observational_validation": True,
        },
    )
    final_sources = SOURCES + [
        "src/ssta_model/analysis/storage.py",
        "experiments/inventory_o02_storage.py",
        "tests/test_o02_storage.py",
        "docs/o02_statistical_evaluation.md",
    ]
    original = read(out / "execution.json")["source_sha256"]
    for name in final_sources:
        target = out / "final_sources" / name
        target.parent.mkdir(parents=True, exist_ok=True)
        shutil.copyfile(root / name, target)
    save(
        out / "final_sources/manifest.json",
        {p: checksum(root / p) for p in final_sources},
    )
    save(
        out / "finalization.json",
        {
            "final_source_sha256": {p: checksum(root / p) for p in final_sources},
            "execution_to_final_source_changes": {
                p: {"execution": h, "final": checksum(root / p)}
                for p, h in original.items()
                if checksum(root / p) != h
            },
            "change_reason": "Finalization/storage inventory added; explicit std-ratio and compact monthly regional-series exports completed from saved fields after analysis. Original execution sources preserved unchanged.",
            "incremental_product_bytes_before_seal": sum(
                p.stat().st_size for p in out.rglob("*") if p.is_file()
            ),
            "original_execution_evidence_rewritten": False,
        },
    )
    files = [p for p in out.rglob("*") if p.is_file() and p.name != ".DS_Store"]
    files += [root / p for p in final_sources]
    save(
        out / "integrity.json",
        {str(p.relative_to(root)): checksum(p) for p in sorted(files)},
    )
    return verify(root)


def figures(
    out,
    coords,
    summary,
    comparisons,
    sampling,
    sensitivities,
    similarities,
    projections,
    correlations,
    context,
):
    """Six compact figure families; common physical scales in comparison panels."""
    import matplotlib

    matplotlib.use("Agg")
    import matplotlib.pyplot as plt
    from matplotlib.colors import LogNorm

    plt.rcParams.update({"font.size": 8})
    names = ["model", "Argo_A", "Argo_B"]
    colors = ["#2f4b7c", "#e07b39", "#278c77"]
    lat, lon = coords["latitude"][1], coords["longitude"][1]
    maps = xr.load_dataset(out / "statistical_maps.nc")

    def finish(fig, number, title):
        fig.suptitle(title, fontsize=12)
        fig.tight_layout(rect=(0, 0, 1, 0.97))
        for ext in ["png", "pdf"]:
            fig.savefig(out / f"figure_{number}.{ext}", dpi=150)
        plt.close(fig)

    def field(ax, x, title, **kwargs):
        s = ax.scatter(lon, lat, c=x, s=1, rasterized=True, **kwargs)
        ax.set(
            xlim=(-180, 180),
            ylim=(-65, 81),
            title=title,
            xlabel="Longitude °E",
            ylabel="Latitude °N",
        )
        plt.colorbar(s, ax=ax, shrink=0.8)

    fig, axes = plt.subplots(3, 3, figsize=(14, 10))
    field(axes[0, 0], np.ones(len(lat)), "Common support (1)", vmin=0, vmax=1)
    vmax = max(float(maps[f"primary_{n}_local_variance"].quantile(0.99)) for n in names)
    for ax, n in zip(axes.flat[1:4], names):
        field(
            ax,
            maps[f"primary_{n}_local_variance"],
            f"{n} local variance K²",
            vmin=0,
            vmax=vmax,
            cmap="magma",
        )
    for i, n in enumerate(names[1:]):
        field(
            axes.flat[4 + i],
            maps[f"primary_{n}_variance_ratio"],
            f"Model / {n} variance (log)",
            norm=LogNorm(0.01, 100),
            cmap="RdBu_r",
        )
        diff = maps[f"primary_{n}_variance_difference_K2"]
        field(
            axes.flat[6 + i],
            diff,
            f"Model − {n} variance K²",
            vmin=-vmax,
            vmax=vmax,
            cmap="RdBu_r",
        )
    ax = axes.flat[8]
    x = np.arange(7)
    for i, n in enumerate(names):
        ax.bar(
            x + (i - 1) * 0.25,
            [
                summary["primary"][r][n]["area_mean_local_variance_K2"]
                for r in REGION_NAMES
            ],
            width=0.25,
            color=colors[i],
            label=n,
        )
    ax.set_xticks(x, REGION_NAMES, rotation=50, ha="right")
    ax.set_ylabel("Area mean local variance K²")
    ax.legend()
    finish(
        fig,
        1,
        "Common extratropical footprints and population temporal variance; colour limits shared",
    )

    fig, axes = plt.subplots(2, 2, figsize=(13, 8))
    for i, r in enumerate(REGION_NAMES):
        vals = [
            sampling[r][f"{y}-02"]["primary"]["area_mean_local_variance_K2"]
            for y in range(2008, 2014)
        ]
        axes[0, 0].plot(range(2008, 2014), vals, "o-", label=r)
        axes[0, 1].plot(
            i, summary["primary"][r]["model"]["area_mean_local_variance_K2"], "kx"
        )
        axes[0, 1].vlines(i, min(vals), max(vals), color="#278c77")
    axes[0, 0].set(xlabel="February start year", ylabel="Argo local variance K²")
    axes[0, 0].legend(ncol=2)
    axes[0, 1].set_xticks(range(7), REGION_NAMES, rotation=45, ha="right")
    axes[0, 1].set(title="Argo descriptive range; model ×", ylabel="K²")
    for i, n in enumerate(["Argo_A", "Argo_B"]):
        axes[1, 0].plot(
            range(7),
            [
                comparisons["primary"][r][n]["variance_ratio_area_means"]
                for r in REGION_NAMES
            ],
            "o-",
            color=colors[i + 1],
            label=n + " primary",
        )
        axes[1, 0].plot(
            range(7),
            [
                comparisons["calendar_removed"][r][n]["variance_ratio_area_means"]
                for r in REGION_NAMES
            ],
            "--",
            color=colors[i + 1],
            label=n + " calendar removed",
        )
    axes[1, 0].set_xticks(range(7), REGION_NAMES, rotation=45, ha="right")
    axes[1, 0].set_ylabel("Model / Argo variance")
    axes[1, 0].legend()
    labels = [
        "exclude_first_12",
        "fully_E3",
        "exclude_Arctic_flag",
        "exclude_frontal_locations",
    ]
    for i, n in enumerate(["Argo_A", "Argo_B"]):
        axes[1, 1].plot(
            range(4),
            [
                sensitivities["Global"][s]["model"]["area_mean_local_variance_K2"]
                / sensitivities["Global"][s][n]["area_mean_local_variance_K2"]
                for s in labels
            ],
            "o-",
            label=n,
        )
    axes[1, 1].set_xticks(range(4), labels, rotation=25, ha="right")
    axes[1, 1].set_ylabel("Combined model / Argo variance")
    axes[1, 1].legend()
    finish(
        fig,
        2,
        "Sampling and bounded sensitivities; ranges are dependent samples, not confidence intervals",
    )

    fig, axes = plt.subplots(4, 4, figsize=(16, 12))
    eof_stats = read(out / "eof_statistics.json")["primary"]
    for row, r in enumerate(["North", "South", "North Atlantic", "North Pacific"]):
        patterns = []
        for n in names:
            with xr.open_dataset(
                out / f"eof_primary_{r.replace(' ', '_')}_{n}.nc"
            ) as d:
                patterns.append(d.load())
        limit = max(
            float(abs(d.amplitude_pattern_K.isel(mode=0)).max()) for d in patterns
        )
        for col, (n, d) in enumerate(zip(names, patterns)):
            # Signs aligned only for display against model; source decomposition unchanged.
            sign = 1
            if col:
                sign = (
                    1
                    if stat.pattern_correlation(
                        patterns[0].amplitude_pattern_K.values[0],
                        d.amplitude_pattern_K.values[0],
                        xr.load_dataset(out / "common_grid_model.nc")
                        .active_overlap_area.sel(cell=d.cell)
                        .values,
                    )
                    >= 0
                    else -1
                )
            s = axes[row, col].scatter(
                d.longitude,
                d.latitude,
                c=sign * d.amplitude_pattern_K.values[0],
                s=3,
                vmin=-limit,
                vmax=limit,
                cmap="RdBu_r",
                rasterized=True,
            )
            axes[row, col].set_title(f"{r} {n} EOF1, one PC σ (K)")
            plt.colorbar(s, ax=axes[row, col], shrink=0.8)
        for i, n in enumerate(names):
            axes[row, 3].plot(
                range(1, 11),
                100 * np.array(eof_stats[r][n]["fractions"][:10]),
                "o-",
                label=n,
                color=colors[i],
            )
        axes[row, 3].set(xlabel="Mode", ylabel="Explained variance %")
        axes[row, 3].legend()
    finish(
        fig,
        3,
        "Dominant physical EOF amplitudes; row scales shared; all leading five patterns retained in NetCDF",
    )

    fig, axes = plt.subplots(2, 3, figsize=(13, 8))
    for col, key in enumerate(
        ["model_vs_Argo_A", "model_vs_Argo_B", "Argo_A_vs_Argo_B"]
    ):
        s = axes[0, col].imshow(
            similarities["primary"]["Global"][key]["pattern_correlations"],
            vmin=-1,
            vmax=1,
            cmap="RdBu_r",
        )
        axes[0, col].set(title=key, xlabel="Right mode", ylabel="Left mode")
        plt.colorbar(s, ax=axes[0, col])
        axes[1, 0].plot(
            [1, 3, 5],
            [
                similarities["primary"]["Global"][key]["subspaces"][str(k)][
                    "mean_squared_cosine"
                ]
                for k in [1, 3, 5]
            ],
            "o-",
            label=key,
        )
    axes[1, 0].set(
        xlabel="Leading subspace dimension",
        ylabel="Mean cos² principal angle",
        ylim=(0, 1),
    )
    axes[1, 0].legend()
    for i, n in enumerate(names):
        axes[1, 1].plot(
            range(1, 6),
            projections["primary"]["Global"][n]["variance_K2"],
            "o-",
            label=n,
            color=colors[i],
        )
        axes[1, 2].plot(
            [1, 3, 5],
            [
                projections["primary"]["Global"][n]["captured_fraction"][str(k)]
                for k in [1, 3, 5]
            ],
            "o-",
            label=n,
            color=colors[i],
        )
    axes[1, 1].set(xlabel="Fixed observed mode", ylabel="Projected variance K²")
    axes[1, 1].legend()
    axes[1, 2].set(
        xlabel="Number observed modes", ylabel="Fraction captured", ylim=(0, 1)
    )
    axes[1, 2].legend()
    finish(
        fig,
        4,
        "Combined extratropical EOF similarities and projections; observed basis includes A and B",
    )

    fig, axes = plt.subplots(3, 3, figsize=(14, 10))
    for ax, r in zip(axes[0], ["Global", "North Atlantic", "North Pacific"]):
        for i, n in enumerate(names):
            ax.plot(
                range(1, 13),
                summary["primary"][r][n]["regional_acf"],
                "o-",
                label=n,
                color=colors[i],
            )
        ax.set(
            title=r + " regional mean",
            xlabel="Monthly lag",
            ylabel="Pairwise Pearson r",
            ylim=(-1, 1),
        )
        ax.legend()
    for ax, n in zip(axes[1], names):
        field(
            ax,
            maps[f"primary_{n}_local_acf"].sel(lag=1),
            n + " local lag1",
            vmin=-1,
            vmax=1,
            cmap="RdBu_r",
        )
    for ax, t in zip(axes[2, :2], ["raw_distribution", "centred_distribution"]):
        for i, n in enumerate(names):
            d = summary["primary"]["Global"][n][t]
            edges = np.array(d["histogram_edges_K"])
            ax.plot(
                (edges[1:] + edges[:-1]) / 2,
                d["histogram_probability_mass"],
                label=n,
                color=colors[i],
            )
        ax.set(
            title=t,
            xlabel="Temperature anomaly K",
            ylabel="Area-time probability / bin",
            yscale="log",
            ylim=(1e-6, 1),
        )
        ax.legend()
    for i, n in enumerate(names):
        q = summary["primary"]["Global"][n]["raw_distribution"][
            "p01_p05_p25_p50_p75_p95_p99_K"
        ]
        axes[2, 2].plot([1, 5, 25, 50, 75, 95, 99], q, "o-", label=n, color=colors[i])
    axes[2, 2].set(xlabel="Percentile", ylabel="Uncentred anomaly K")
    axes[2, 2].legend()
    finish(
        fig,
        5,
        "Persistence and physical amplitude distributions; endpoints versus monthly mapped observations",
    )

    fig, axes = plt.subplots(2, 3, figsize=(14, 8))
    for ax, basin in zip(axes.flat[:4], REGION_NAMES[3:]):
        for i, n in enumerate(names):
            rows = correlations[basin]["primary"][n]["all"]
            ax.plot(
                [(d["low_km"] + d["high_km"]) / 2 for d in rows],
                [d["correlation"] for d in rows],
                "o-",
                label=n,
                color=colors[i],
            )
        ax.set(
            title=basin,
            xlabel="Great-circle distance km",
            ylabel="Area-product-weighted spatial r",
            ylim=(-0.3, 1),
        )
        ax.legend()
    for ax, labels, title in [
        (axes.flat[4], ["H_lt50", "H_50_150", "H_ge150"], "Fixed H bins"),
        (
            axes.flat[5],
            [
                "speed_lt005",
                "speed_005_02",
                "speed_ge02",
                "rapid_applied_obduction_lt30day",
            ],
            "Static circulation / applied obduction",
        ),
    ]:
        for i, n in enumerate(names):
            ax.plot(
                range(len(labels)),
                [
                    context[s].get(n, {}).get("area_mean_local_variance_K2", np.nan)
                    for s in labels
                ],
                "o-",
                label=n,
                color=colors[i],
            )
        ax.set_xticks(range(len(labels)), labels, rotation=30, ha="right")
        ax.set(title=title, ylabel="Area mean local variance K²")
        ax.legend()
    finish(
        fig,
        6,
        "Sampled within-basin coherence and descriptive physical context; no causal attribution",
    )


def export_series(root):
    """Finish compact monthly diagnostics from saved fields, without a new run."""
    out = root / DESTINATION
    config = tomllib.loads((root / CONFIG).read_text())
    model = xr.load_dataset(out / "common_grid_model.nc")
    area = model.active_overlap_area.values
    with xr.open_dataset(root / config["inputs"]["observations"]) as obs:
        mask = obs.joint_support.values == 1
        om = obs.time.values.astype("datetime64[M]")
        data = [model.temperature_anomaly.values]
        physical_time = [model.time.values]
        labels = [model.integration_month.values.astype("datetime64[M]")]
        for start in ["2008-02", "2013-02"]:
            ids = stat.calendar_window(om, start, 60)
            data.append(obs.theta_prime_candidate.isel(time=ids).values[:, mask])
            physical_time.append(obs.time.values[ids])
            labels.append(om[ids])
        selections = domains(obs.latitude.values, obs.longitude.values)
    means, rms, calendar = [], [], []
    for x, months in zip(data, labels):
        ds_mean, ds_rms, ds_calendar = [], [], []
        for region in REGION_NAMES:
            use = selections[region][mask]
            w = area[use] / area[use].sum()
            ds_mean.append(x[:, use] @ w)
            ds_rms.append(np.sqrt(x[:, use] ** 2 @ w))
            ds_calendar.append(stat.centre(x[:, use], months, True) @ w)
        means.append(ds_mean)
        rms.append(ds_rms)
        calendar.append(ds_calendar)
    write_dataset(
        xr.Dataset(
            {
                "raw_regional_mean_K": (
                    ("dataset", "region", "sample"),
                    np.array(means),
                ),
                "monthly_spatial_RMS_raw_K": (
                    ("dataset", "region", "sample"),
                    np.array(rms),
                ),
                "calendar_removed_regional_mean_K": (
                    ("dataset", "region", "sample"),
                    np.array(calendar),
                ),
                "physical_time": (("dataset", "sample"), np.array(physical_time)),
                "calendar_month": (("dataset", "sample"), np.array(labels).astype(str)),
            },
            coords={
                "dataset": ["model", "Argo_A", "Argo_B"],
                "region": REGION_NAMES,
                "sample": np.arange(60),
            },
            attrs={
                "units": "K",
                "time_convention": "Model completed integration endpoints; Argo original mapped interval midpoints; calendar_month labels completed model integration month",
            },
        ),
        out / "regional_monthly_series.nc",
    )
