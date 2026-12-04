"""V04-A bounded offline Argo base extraction; no dynamical entry point."""

import ast
import resource
import shutil
import subprocess
import tomllib
from time import perf_counter

import numpy as np
import xarray as xr
from scipy.sparse import load_npz

from ssta_model.analysis import variability as stat
from ssta_model.analysis.effective_surface_exchange import averaging_windows
from ssta_model.analysis.subsurface_anomaly import (
    aggregate_supported,
    brackets,
    covariance,
    exchange_terms,
    extract_samples,
    local_correlation,
    overlap_operator,
)
from ssta_model.argo_observations import write_dataset
from ssta_model.argo_potential_temperature import CONVENTION, SOURCE_S, SOURCE_T
from ssta_model.atmospheric_forcing_characterization import read, save
from ssta_model.data.argo_fixed_layer import (
    climatology,
    monthly_coordinates,
    normalise_source,
    pressure_depth,
)
from ssta_model.data.argo_thermodynamics import (
    aligned_historical_sources,
    potential_temperature,
)
from ssta_model.data.prepare import checksum
from ssta_model.effective_surface_exchange import masks_for
from ssta_model.expanded_annual_forcing import config as annual_config
from ssta_model.expanded_seasonal_forcing import snapshot
from ssta_model.temperature_variability_budget import geometry

CONFIG = "configs/v04a_subsurface_anomaly_diagnosis.toml"
DESTINATION = "runs/scientific_analysis/v04a_subsurface_anomaly_diagnosis"
REPORT = "docs/v04a_subsurface_anomaly_diagnosis.md"
PREVIOUS = "runs/scientific_analysis/v03h_effective_surface_exchange"
O01 = "runs/scientific_analysis/o01_argo_fixed_layer_observations"
O02 = "runs/scientific_analysis/o02_statistical_evaluation"
OBSERVATIONS = "data/processed/argo_fixed_layer/potential_temperature/argo_fixed_layer_potential_temperature.nc"
SOURCES = [
    CONFIG,
    "src/ssta_model/subsurface_anomaly_diagnosis.py",
    "src/ssta_model/analysis/subsurface_anomaly.py",
    "src/ssta_model/analysis/subsurface_publication.py",
    "experiments/diagnose_v04a_subsurface.py",
    "tests/test_subsurface_anomaly.py",
]


def config(root):
    return tomllib.loads((root / CONFIG).read_text())


def prepare(root, prior_log):
    out = root / DESTINATION
    if out.exists():
        raise FileExistsError("Preserve prior V04-A execution evidence")
    prior = ast.literal_eval(prior_log.read_text())
    assert prior["verified"]
    before = read(root / PREVIOUS / "preservation_before.json") | read(
        root / PREVIOUS / "integrity.json"
    )
    before.update(
        {
            str(p.relative_to(root)): checksum(p)
            for p in (root / PREVIOUS).rglob("*")
            if p.is_file() and p.name != ".DS_Store"
        }
    )
    out.mkdir()
    cfg = config(root)
    other = root.parent / "globetest"
    save(out / "preservation_before.json", before)
    save(
        out / "preflight.json",
        {
            "configuration": cfg,
            "prior_readonly_verification": prior,
            "runtime_estimate_seconds": cfg["output"]["estimated_runtime_seconds"],
            "peak_memory_estimate_bytes": cfg["output"]["estimated_peak_memory_bytes"],
            "incremental_storage_limit_bytes": cfg["output"][
                "maximum_incremental_bytes"
            ],
            "free_bytes_before": shutil.disk_usage(root).free,
            "base_commit": subprocess.check_output(
                ["git", "rev-parse", "HEAD"], cwd=root, text=True
            ).strip(),
            "sibling_head": subprocess.check_output(
                ["git", "rev-parse", "HEAD"], cwd=other, text=True
            ).strip(),
            "sibling_status": subprocess.check_output(
                ["git", "status", "--short"], cwd=other, text=True
            ),
            "sibling_ignore_sha256": checksum(other / ".gitignore"),
            "source_convention": CONVENTION,
            "below_base_rule_predeclared": cfg["analysis"]["below_base"],
            "incoming_approximation_predeclared": cfg["analysis"][
                "incoming_allocation"
            ],
        },
    )
    assert shutil.disk_usage(root).free > 2 * cfg["output"]["maximum_incremental_bytes"]
    snapshot(root, out / "execution_sources", SOURCES)
    return {"prepared": True, "preserved_records": len(before)}


def load_geometry(root):
    geom, _ = geometry(root)
    with xr.open_dataset(root / OBSERVATIONS) as d:
        cells = np.flatnonzero(d.joint_support.values.ravel() == 1)
        data = {
            n: d[k].values.ravel()[cells]
            for n, k in [
                ("area", "active_overlap_area"),
                ("volume", "effective_layer_volume"),
                ("depth", "H_effective"),
            ]
        }
        data["layer"] = d.theta_prime_candidate.values.reshape(180, -1)[:, cells]
        yy, xx = np.meshgrid(d.latitude.values, d.longitude.values, indexing="ij")
        data.update(cells=cells, lat=yy.ravel()[cells], lon=xx.ravel()[cells])
    with xr.open_dataset(root / O01 / "native_overlap_geometry.nc") as d:
        use = np.isin(d.argo_cell.values, cells)
        pieces = {
            n: d[n].values[use]
            for n in [
                "argo_cell",
                "computational_flat_index",
                "overlap_area",
                "native_H",
                "overlap_volume",
            ]
        }
    pieces["row"] = np.searchsorted(cells, pieces["argo_cell"])
    coarse = pieces["computational_flat_index"]
    assert np.all(geom["active"][coarse])
    # There is no retained native partition of the coarse net incoming flux.
    # Uniform coarse physical-area allocation is an explicit approximation.
    pieces["incoming"] = (
        pieces["overlap_area"] * geom["depth"][coarse] * geom["exchange"][coarse]
    )
    n = len(cells)
    area = np.bincount(pieces["row"], weights=pieces["overlap_area"], minlength=n)
    volume = np.bincount(pieces["row"], weights=pieces["overlap_volume"], minlength=n)
    np.testing.assert_allclose(area, data["area"], rtol=2e-13, atol=1e-4)
    np.testing.assert_allclose(volume, data["volume"], rtol=2e-13, atol=1e-2)
    data["incoming"] = np.bincount(
        pieces["row"], weights=pieces["incoming"], minlength=n
    )
    data["rate"] = data["incoming"] / volume
    for name in ["overlap_area", "overlap_volume"]:
        data["obduction_" + name] = np.bincount(
            pieces["row"], weights=pieces[name] * (pieces["incoming"] > 0), minlength=n
        )
    # Total applied obduction geography, independent of observational selection.
    supported, up, distance, open_adjacent = [], [], [], []
    for h in ["north", "south"]:
        with xr.open_dataset(
            root / f"data/processed/cnes_cls22_candidate/E3_{h}_coarse.nc"
        ) as d:
            s = d.supported.values.astype(bool).ravel()
            supported.append(s)
            up.append(np.where(s, d.up_m3_s.values.ravel(), 0))
            distance.append(d.distance_to_open_face_km.values.ravel())
            open_adjacent.append(d.boundary_adjacent.values.astype(bool).ravel())
    geom.update(
        supported=np.concatenate(supported),
        incoming=np.concatenate(up),
        distance=np.concatenate(distance),
        open_adjacent=np.concatenate(open_adjacent),
    )
    np.testing.assert_allclose(
        geom["incoming"][geom["active"]],
        (geom["exchange"] * geom["area"] * geom["depth"])[geom["active"]],
        rtol=3e-15,
        atol=1e-9,
    )
    with xr.open_dataset(
        root
        / "runs/scientific_analysis/v03e_transport_boundary_diagnosis/common_support_classification.nc"
    ) as d:
        np.testing.assert_array_equal(d.cell.values, cells)
        data["interior"] = d.fully_supported_ge100km.values.astype(bool)
        data["boundary"] = d.touches_support_interface.values.astype(bool)
    return data, pieces, geom


def extract(root, data, pieces):
    """One monthly source slice; convert only unique required level/profile pairs."""
    with (
        xr.open_dataset(root / SOURCE_T, decode_times=False) as raw_t,
        xr.open_dataset(root / SOURCE_S, decode_times=False) as raw_s,
    ):
        aligned_historical_sources(raw_t, raw_s)
        t = normalise_source(raw_t)
        s = raw_s.assign_coords(
            LONGITUDE=(raw_s.LONGITUDE.values.astype(float) + 180) % 360 - 180
        ).sortby(["LATITUDE", "LONGITUDE", "PRESSURE"])
        months, times, bounds = monthly_coordinates(raw_t.TIME)
        np.testing.assert_array_equal(
            months, np.datetime64("2004-01", "M") + np.arange(180)
        )
        data.update(months=months, times=times, bounds=bounds)
        p = t.PRESSURE.values
        depths = pressure_depth(p, t.LATITUDE.values)
        rows = pieces["argo_cell"]
        latitude = rows // 360
        parts = []
        for start in range(0, len(rows), 50000):
            sl = slice(start, start + 50000)
            parts.append(brackets(depths[:, latitude[sl]], pieces["native_H"][sl]))
        lo, hi, f, below, valid = [
            np.concatenate([b[i] for b in parts]) for i in range(5)
        ]
        keys = np.stack([lo, hi, np.minimum(below, len(p) - 1)]) * 52200 + rows
        unique, inverse = np.unique(keys, return_inverse=True)
        index = inverse.reshape(keys.shape)
        level, cell = unique // 52200, unique % 52200
        lat = t.LATITUDE.values[cell // 360]
        lon = t.LONGITUDE.values[cell % 360]
        operators = [
            overlap_operator(pieces["row"], pieces[k], len(data["cells"]))
            for k in ["overlap_area", "incoming"]
        ]
        outputs = np.full((3, 180, len(data["cells"])), np.nan)

        def field(d, name, month=None):
            v = d[name]
            if month is not None:
                v = v.isel(TIME=month)
            return (
                v.transpose("PRESSURE", "LATITUDE", "LONGITUDE")
                .values.astype(float)
                .reshape(-1)[unique]
            )

        tm, sm = field(t, "ARGO_TEMPERATURE_MEAN"), field(s, "ARGO_SALINITY_MEAN")
        invalid = 0
        for i in range(180):
            theta, _, good = potential_temperature(
                tm + field(t, "ARGO_TEMPERATURE_ANOMALY", i),
                sm + field(s, "ARGO_SALINITY_ANOMALY", i),
                p[level],
                lon,
                lat,
            )
            invalid += int((~good | ~np.isfinite(theta)).sum())
            a, b, d = theta[index]
            base, deeper = extract_samples(a, b, d, f, below < len(p), valid)
            outputs[0, i] = aggregate_supported(operators[0], base, data["area"])
            outputs[1, i] = aggregate_supported(operators[1], base, data["incoming"])
            outputs[2, i] = aggregate_supported(operators[1], deeper, data["incoming"])
            if i in [0, 179]:
                direct = np.bincount(
                    pieces["row"],
                    weights=pieces["incoming"] * np.where(np.isfinite(base), base, 0),
                    minlength=len(data["cells"]),
                )
                good_rows = np.isfinite(outputs[1, i])
                np.testing.assert_allclose(
                    direct[good_rows],
                    (outputs[1, i] * data["incoming"])[good_rows],
                    rtol=3e-15,
                    atol=1e-7,
                )
            if (i + 1) % 12 == 0:
                print("V04-A converted base months", i + 1, flush=True)
        coverage = {
            "pressure_dbar": p,
            "unique_level_profile_pairs_per_month": len(unique),
            "required_conversion_invalid_samples": invalid,
            "native_contributions": len(rows),
            "geometrically_unbracketed_contributions": int((~valid).sum()),
            "base_bracket_depth_gap_m": {
                "minimum": float(
                    np.min((depths[hi, latitude] - depths[lo, latitude])[valid])
                ),
                "maximum": float(
                    np.max((depths[hi, latitude] - depths[lo, latitude])[valid])
                ),
            },
            "below_minus_H_m": {
                "minimum": float(
                    np.min(
                        (
                            depths[np.minimum(below, len(p) - 1), latitude]
                            - pieces["native_H"]
                        )[valid]
                    )
                ),
                "maximum": float(
                    np.max(
                        (
                            depths[np.minimum(below, len(p) - 1), latitude]
                            - pieces["native_H"]
                        )[valid]
                    )
                ),
            },
        }
    climates, anomalies, masks = [], [], []
    for values in outputs:
        support = np.isfinite(values).all(0)
        values[:, ~support] = np.nan
        c, count, anomaly = climatology(values, months, np.ones(180, bool), 15)
        assert np.all(count[:, support] == 15)
        assert (
            np.nanmax(abs(np.stack([anomaly[m::12].mean(0) for m in range(12)])))
            < 2e-12
        )
        climates.append(c)
        anomalies.append(anomaly)
        masks.append(support)
    return np.array(anomalies), np.array(climates), np.array(masks), coverage


def atmospheric(root, data, geom):
    """Existing annual24 maps/PCs, physical-volume operator; no refit or cubes."""
    acfg = annual_config(root)
    w = load_npz(root / O01 / "model_volume_weights.npz")[data["cells"]].tocsr()
    np.testing.assert_allclose(np.asarray(w.sum(1)).ravel(), data["volume"], rtol=2e-13)
    op = w.multiply(1 / data["volume"][:, None]).tocsr()
    result = np.zeros((2, 180, len(data["cells"])))
    zero_error = 0.0
    for h, off in [("north", 0), ("south", 101520)]:
        with xr.open_dataset(root / acfg["inputs"][f"{h}_basis"]) as d:
            ii = stat.calendar_window(
                d.time.values.astype("datetime64[M]"), "2004-01", 180
            )
            pc = d.standardized_pc.values[ii]
        with xr.open_dataset(
            root
            / f"runs/scientific_analysis/v03b2_expanded_annual_forcing/coefficients/{h}_runtime.nc"
        ) as d:
            active = geom["active"][off : off + 101520]
            depth = geom["depth"][off : off + 101520]
            for j, name in enumerate(["turbulent", "ekman"]):
                beta = d[name].values.reshape(24, -1)
                tendency = np.zeros_like(beta)
                tendency[:, active] = (
                    beta[:, active] * 86400 / (1025 * 3990 * depth[active])
                )
                assert np.isfinite(tendency).all()
                # All retained Argo footprints are south of the shared polar cap;
                # prove that its projection has exactly zero observation weight.
                polar = np.zeros(101520, bool)
                if h == "north":
                    polar[:720] = True
                assert op[:, off : off + 101520][:, polar].nnz == 0
                b = (op[:, off : off + 101520] @ tendency.T).T
                result[j] += pc @ b
                zero_error = max(zero_error, float(np.max(abs(np.zeros(24) @ b))))
    assert zero_error == 0
    return result


def coverage_summary(data, geom, support):
    groups = masks_for(data["lat"], data["lon"], data["depth"]) | {
        "fully_supported_interior": data["interior"],
        "support_boundary_adjacent": data["boundary"],
    }
    modelgroups = masks_for(geom["lat"], geom["lon"], geom["depth"]) | {
        "fully_supported_interior": geom["supported"] & (geom["distance"] >= 100),
        "support_boundary_adjacent": geom["open_adjacent"],
    }
    result = {}
    for name, mask in groups.items():
        m = modelgroups[name] & geom["active"]
        use = mask & support
        incoming = geom["incoming"][m] > 0
        result[name] = {
            "retained_footprints": int(use.sum()),
            "covered_area_m2": float(data["area"][use].sum()),
            "covered_volume_m3": float(data["volume"][use].sum()),
            "covered_incoming_m3_s": float(data["incoming"][use].sum()),
            "covered_obduction_overlap_area_m2": float(
                data["obduction_overlap_area"][use].sum()
            ),
            "covered_obduction_overlap_volume_m3": float(
                data["obduction_overlap_volume"][use].sum()
            ),
            "original_common_area_m2": float(data["area"][mask].sum()),
            "original_common_volume_m3": float(data["volume"][mask].sum()),
            "original_common_incoming_m3_s": float(data["incoming"][mask].sum()),
            "model_active_area_m2": float(geom["area"][m].sum()),
            "model_active_volume_m3": float((geom["area"] * geom["depth"])[m].sum()),
            "model_obduction_area_m2": float(geom["area"][m][incoming].sum()),
            "model_incoming_m3_s": float(geom["incoming"][m].sum()),
        }
    return result


def weighted_mean(x, a):
    good = np.isfinite(x)
    return float(np.average(x[good], weights=a[good])) if good.any() else None


def relationship(base, layer, area):
    rows = {}
    for lag in [-12, -6, -3, -1, 0, 1, 3, 6, 12]:
        # Positive lag: base at t versus layer at t+lag. No pathway inference.
        b, t = (
            (base[:-lag], layer[lag:])
            if lag > 0
            else ((base[-lag:], layer[:lag]) if lag < 0 else (base, layer))
        )
        rows[str(lag)] = {
            "base_leads_layer_months": lag,
            "pairs_per_cell": len(b),
            "mean_local_correlation": weighted_mean(local_correlation(b, t), area),
            "regional_mean_correlation": float(
                local_correlation(
                    (b @ (area / area.sum()))[:, None],
                    (t @ (area / area.sum()))[:, None],
                )[0]
            ),
        }
    return rows


def summarize(root, data, anomalies, support, atm):
    groups = masks_for(data["lat"], data["lon"], data["depth"]) | {
        "fully_supported_interior": data["interior"],
        "support_boundary_adjacent": data["boundary"],
    }
    valid = support[0] & support[1] & (data["incoming"] > 0)
    b, t = anomalies[1], data["layer"]
    terms = exchange_terms(b, t, data["rate"], volume=data["volume"])
    # Independent per-footprint energy/tendency dimensional identity.
    np.testing.assert_allclose(
        terms["incoming_heat_W"][:, valid],
        terms["incoming"][:, valid] * data["volume"][valid] * 1025 * 3990 / 86400,
        rtol=4e-15,
        atol=1e-5,
    )
    fields = {
        "base": b,
        "layer": t,
        "incoming": terms["incoming"],
        "zero_exchange": terms["zero"],
        "nonzero_exchange": terms["nonzero"],
        "turbulent": atm[0],
        "ekman": atm[1],
        "atmospheric_sum": atm.sum(0),
    }
    summary, times, relations, covariances, series = {}, {}, {}, {}, {}
    for name, mask in groups.items():
        use = mask & valid
        if use.sum() < 3:
            continue
        a = data["area"][use]
        w = a / a.sum()
        rows = {}
        for label, x in fields.items():
            xx = x[:, use]
            row = stat.amplitude(xx, a)["summary"]
            row["units"] = "K" if label in ["base", "layer"] else "K/day"
            # Existing generic estimator names retain K; dimensional meaning is
            # explicitly attached above (tendency variances are K²/day²).
            rows[label] = row
            series[f"{name} / {label}"] = xx @ w
        e = stat.eof(b[:, use], a)
        rows["base_EOF"] = {k: e[k] for k in ["eigenvalues", "fractions", "rank"]}
        summary[name] = rows
        relations[name] = relationship(b[:, use], t[:, use], a)
        covariances[name] = {}
        for left, right in [
            ("incoming", "zero_exchange"),
            ("incoming", "turbulent"),
            ("incoming", "ekman"),
            ("turbulent", "ekman"),
            ("incoming", "atmospheric_sum"),
        ]:
            covariances[name][f"{left} / {right}"] = weighted_mean(
                covariance(fields[left][:, use], fields[right][:, use]), a
            )
        variance_error = (
            covariance(terms["nonzero"][:, use], terms["nonzero"][:, use])
            - covariance(terms["incoming"][:, use], terms["incoming"][:, use])
            - covariance(terms["zero"][:, use], terms["zero"][:, use])
            - 2 * covariance(terms["incoming"][:, use], terms["zero"][:, use])
        )
        assert np.max(abs(variance_error)) < 1e-14
        for label in ["zero", "nonzero", "incoming"]:
            q = t[:, use] * terms[label][:, use]
            covariances[name][f"sampled_layer_times_{label}_K2_day"] = float(
                np.mean(q @ w)
            )
            covariances[name][f"positive_{label}_quadratic_K2_day"] = float(
                np.mean(np.maximum(q, 0) @ w)
            )
            covariances[name][f"negative_{label}_quadratic_K2_day"] = float(
                np.mean(np.minimum(q, 0) @ w)
            )
            covariances[name][f"warm_reinforcement_{label}_area_time_fraction"] = float(
                np.mean(((t[:, use] > 0) & (terms[label][:, use] > 0)) @ w)
            )
            covariances[name][f"cold_reinforcement_{label}_area_time_fraction"] = float(
                np.mean(((t[:, use] < 0) & (terms[label][:, use] < 0)) @ w)
            )
        for kind in ["monthly", "seasonal", "annual", "local_winter"]:
            local = {}
            for north in [True, False]:
                u = use & ((data["lat"] >= 0) == north)
                if not u.any():
                    continue
                windows = averaging_windows(data["months"], kind, north)
                bb, tt = [
                    np.stack([v[w][:, u].mean(0) for w in windows]) for v in [b, t]
                ]
                aa = data["area"][u]
                local["north" if north else "south"] = {
                    "samples": len(windows),
                    "mean_local_variance_K2": float(
                        np.average(np.var(bb, axis=0), weights=aa)
                    ),
                    "mean_local_correlation_with_layer": weighted_mean(
                        local_correlation(bb, tt), aa
                    ),
                    "mean_local_lag1": weighted_mean(stat.acf(bb, 1)[0][0], aa),
                    "layer_mean_local_variance_K2": float(
                        np.average(np.var(tt, axis=0), weights=aa)
                    ),
                    "regional_mean_variance_K2": float(np.var(bb @ (aa / aa.sum()))),
                    "regional_mean_lag1": float(
                        stat.acf(bb @ (aa / aa.sum()), 1)[0][0, 0]
                    ),
                }
            times[f"{name} / {kind}"] = local
    coherence = {}
    for basin in [
        "North Atlantic",
        "North Pacific",
        "South Atlantic",
        "Southern Indian Ocean",
    ]:
        with np.load(root / O02 / f"pairs_{basin.replace(' ', '_')}.npz") as d:
            pair = d["pairs"]
            for selection, mask in [
                ("primary", valid),
                ("interior", valid & data["interior"]),
            ]:
                good = mask[pair].all(1)
                for label in ["base", "layer", "atmospheric_sum"]:
                    coherence[f"{selection} / {basin} / {label}"] = stat.coherence(
                        fields[label],
                        data["area"],
                        pair[good],
                        d["distance_km"][good],
                        d["direction"][good],
                        d["bin_edges_km"],
                    )
    sensitivity = {}
    u = valid & support[2]
    for name, mask in groups.items():
        use = mask & u
        if not use.any():
            continue
        a = data["area"][use]
        d = anomalies[2][:, use] - b[:, use]
        sensitivity[name] = {
            "cells": int(use.sum()),
            "base_variance_K2": float(np.average(np.var(b[:, use], axis=0), weights=a)),
            "below_variance_K2": float(
                np.average(np.var(anomalies[2][:, use], axis=0), weights=a)
            ),
            "RMS_difference_K": float(
                np.sqrt(np.average(np.mean(d * d, 0), weights=a))
            ),
            "mean_local_correlation": weighted_mean(
                local_correlation(anomalies[2][:, use], b[:, use]), a
            ),
        }
    out = root / DESTINATION
    for filename, values in [
        ("statistics", summary),
        ("timescales", times),
        ("layer_relationship", relations),
        ("signed_covariances_and_quadratics", covariances),
        ("spatial_coherence", coherence),
        ("below_base_sensitivity", sensitivity),
        ("regional_series", series),
    ]:
        save(out / f"{filename}.json", values)
    return fields, valid


def process(root):
    started = perf_counter()
    out = root / DESTINATION
    if (out / "processing_started.json").exists():
        raise FileExistsError("Preserve attempts; diagnose before any recovery")
    save(out / "processing_started.json", {"started": True})
    data, pieces, geom = load_geometry(root)
    anomaly, climate, support, source = extract(root, data, pieces)
    atm = atmospheric(root, data, geom)
    fields, valid = summarize(root, data, anomaly, support, atm)
    save(
        out / "coverage.json",
        {
            "base_area": coverage_summary(data, geom, support[0]),
            "incoming_common": coverage_summary(data, geom, valid),
        },
    )
    save(out / "source_and_bracketing.json", source | {"convention": CONVENTION})
    ds = xr.Dataset(
        coords={
            "time": data["times"],
            "cell": data["cells"],
            "calendar_month": np.arange(1, 13),
        }
    )
    for j, label in enumerate(["base_area", "base_incoming", "below_incoming"]):
        ds[label + "_anomaly"] = (("time", "cell"), anomaly[j], {"units": "K"})
        ds[label + "_climatology"] = (
            ("calendar_month", "cell"),
            climate[j],
            {"units": "degree_Celsius", "reference_pressure_dbar": 0},
        )
        ds[label + "_support"] = (("cell",), support[j].astype("i1"))
    for key, units in [
        ("area", "m2"),
        ("volume", "m3"),
        ("incoming", "m3 s-1"),
        ("rate", "s-1"),
        ("depth", "m"),
        ("lat", "degrees_north"),
        ("lon", "degrees_east"),
    ]:
        ds[key] = (("cell",), data[key], {"units": units})
    ds["diagnostic_support"] = (("cell",), valid.astype("i1"))
    ds["fully_supported_interior"] = (("cell",), data["interior"].astype("i1"))
    for name in ["base", "incoming", "zero_exchange", "nonzero_exchange"]:
        x = fields[name]
        ds[name + "_local_variance"] = (
            ("cell",),
            np.where(valid, np.var(x, axis=0), np.nan),
            {"units": "K2" if name == "base" else "K2 day-2"},
        )
    ds["base_layer_correlation"] = (
        ("cell",),
        local_correlation(anomaly[1], data["layer"]),
    )
    ds.attrs.update(
        source_convention=CONVENTION,
        incoming_allocation=config(root)["analysis"]["incoming_allocation"],
        layer_source=OBSERVATIONS,
        statistical_reference="2004-2018 calendar anomalies; population1/N; no integrated ocean increments",
        support="Missing observations stay missing; incoming=0 denotes known absent applied coarse incoming transport only",
    )
    write_dataset(ds, out / "subsurface_anomalies.nc")
    elapsed = perf_counter() - started
    save(
        out / "analysis_complete.json",
        {
            "complete": True,
            "new_integrations": 0,
            "elapsed_seconds": elapsed,
            "peak_rss_bytes": resource.getrusage(resource.RUSAGE_SELF).ru_maxrss,
            "diagnostic_footprints": int(valid.sum()),
            "output_bytes": sum(
                p.stat().st_size for p in out.rglob("*") if p.is_file()
            ),
        },
    )
    return read(out / "analysis_complete.json")
