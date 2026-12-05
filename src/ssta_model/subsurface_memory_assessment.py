"""V04-C: one offline blocked formulation study; no integration entry point."""

import ast
import resource
import shutil
import subprocess
import tomllib
from time import perf_counter

import numpy as np
import xarray as xr
from scipy.linalg import solve_triangular

from ssta_model.analysis import variability as stat
from ssta_model.analysis.effective_surface_exchange import (
    averaging_windows,
    local_groups,
)
from ssta_model.analysis.expanded_forcing import anomalies
from ssta_model.analysis.historical_transport import REGION_NAMES
from ssta_model.analysis.subsurface_anomaly import covariance, local_correlation
from ssta_model.analysis.subsurface_memory import (
    eligible_history,
    history_values,
    pooled_fit,
    predict,
    weighted_errors,
)
from ssta_model.argo_observations import write_dataset
from ssta_model.atmospheric_forcing_characterization import read, save
from ssta_model.data.prepare import checksum
from ssta_model.effective_surface_exchange import masks_for
from ssta_model.expanded_annual_forcing import config as annual_config
from ssta_model.expanded_seasonal_forcing import snapshot
from ssta_model.subsurface_anomaly_diagnosis import DESTINATION as BASE
from ssta_model.subsurface_anomaly_diagnosis import (
    O02,
    OBSERVATIONS,
    atmospheric,
    load_geometry,
)

CONFIG = "configs/v04c_statistical_subsurface_memory.toml"
DESTINATION = "runs/scientific_analysis/v04c_statistical_subsurface_memory"
REPORT = "docs/v04c_statistical_subsurface_memory.md"
PREVIOUS = "runs/scientific_analysis/v04b_prescribed_subsurface"
NAMES = [
    "Z",
    "A",
    "M_unconstrained",
    "M_constrained",
    "AM_unconstrained",
    "AM_constrained",
]
SOURCES = [
    CONFIG,
    "src/ssta_model/subsurface_memory_assessment.py",
    "src/ssta_model/analysis/subsurface_memory.py",
    "src/ssta_model/analysis/subsurface_memory_publication.py",
    "experiments/assess_v04c_subsurface_memory.py",
    "tests/test_subsurface_memory.py",
]


def config(root):
    return tomllib.loads((root / CONFIG).read_text())


def prepare(root, prior_log):
    out = root / DESTINATION
    if out.exists():
        raise FileExistsError("Preserve prior attempts and scientific evidence")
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
    save(out / "external_inputs.json", read(root / PREVIOUS / "external_inputs.json"))
    save(
        out / "preflight.json",
        {
            "configuration": cfg,
            "decision_criteria_before_processing": cfg["decision"]["criteria"],
            "prior_readonly_verification": prior,
            "processing_estimate_seconds": cfg["output"][
                "estimated_processing_seconds"
            ],
            "peak_memory_estimate_bytes": cfg["output"]["estimated_peak_memory_bytes"],
            "output_budget_bytes": cfg["output"]["maximum_incremental_bytes"],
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
            "fitting_and_reference_qualification": "Only new target/temperature climates and closure coefficients are training-only. Fixed annual24 pressure representation includes held-out atmospheric dates. Observed historical T provides conditional reconstruction; not independent EOF-pipeline validation or closed-loop forecasting.",
        },
    )
    assert shutil.disk_usage(root).free > cfg["output"]["maximum_incremental_bytes"] * 2
    snapshot(root, out / "execution_sources", SOURCES)
    return {"prepared": True, "preserved_records": len(before)}


def load_inputs(root):
    data, _, geom = load_geometry(root)
    with xr.open_dataset(root / BASE / "subsurface_anomalies.nc") as d:
        np.testing.assert_array_equal(d.cell.values, data["cells"])
        u = d.diagnostic_support.values.astype(bool)
        months = d.time.values.astype("datetime64[M]")
        ids = months.astype(int) % 12
        base = d.base_incoming_anomaly.values + d.base_incoming_climatology.values[ids]
        area_base = d.base_area_anomaly.values + d.base_area_climatology.values[ids]
    with xr.open_dataset(root / OBSERVATIONS) as d:
        layer_absolute = d.theta_candidate.values.reshape(180, -1)[:, data["cells"]]
        layer_original = d.theta_prime_candidate.values.reshape(180, -1)[
            :, data["cells"]
        ]
        original_climate = d.theta_climatology_candidate.values.reshape(12, -1)[
            :, data["cells"]
        ]
    data["months"] = months
    tendencies = atmospheric(root, data, geom)
    models = {}
    for label in ["B0", "B1"]:
        with xr.open_dataset(
            root / PREVIOUS / "response" / f"{label}_common_grid.nc"
        ) as d:
            np.testing.assert_array_equal(d.cell.values, data["cells"])
            model_months = d.time.values.astype("datetime64[M]") - 1
            np.testing.assert_array_equal(
                model_months, np.datetime64("2008-02", "M") + np.arange(60)
            )
            models[label] = d.temperature_anomaly.values[:, u]
    pairs = {}
    lookup = np.full(len(u), -1, int)
    lookup[u] = np.arange(u.sum())
    for basin in REGION_NAMES[3:]:
        with np.load(root / O02 / f"pairs_{basin.replace(' ', '_')}.npz") as d:
            keep = u[d["pairs"]].all(1)
            pairs[basin] = (
                lookup[d["pairs"][keep]],
                d["distance_km"][keep],
                d["direction"][keep],
                d["bin_edges_km"],
            )
    acfg = annual_config(root)
    pcs = {}
    for hemi, label in [(True, "north"), (False, "south")]:
        with xr.open_dataset(root / acfg["inputs"][label + "_basis"]) as d:
            ii = stat.calendar_window(
                d.time.values.astype("datetime64[M]"), "2004-01", 180
            )
            pcs[hemi] = d.standardized_pc.values[ii]
    result = {
        k: data[k][u]
        for k in ["area", "volume", "depth", "lat", "lon", "rate", "incoming", "cells"]
    }
    result.update(
        months=months,
        base=base[:, u],
        area_base=area_base[:, u],
        layer=layer_absolute[:, u],
        layer_original=layer_original[:, u],
        layer_original_climate=original_climate[:, u],
        atmosphere=tendencies[:, :, u],
        models=models,
        model_months=model_months,
        pc=pcs,
        pairs=pairs,
    )
    for name in ["base", "area_base", "layer", "layer_original", "atmosphere"]:
        assert np.isfinite(result[name]).all()
    assert np.all(result["rate"] > 0) and np.all(result["incoming"] > 0)
    return result


def mean(values, area):
    values = np.asarray(values)
    good = np.isfinite(values)
    return float(np.average(values[good], weights=area[good])) if good.any() else None


def pc_fit(pc, target, rows, north):
    beta = np.empty((24, target.shape[1]))
    for hemi in [True, False]:
        use = north == hemi
        x = pc[hemi][rows]
        assert np.linalg.matrix_rank(x) == 24
        q, r = np.linalg.qr(x, mode="reduced")
        beta[:, use] = solve_triangular(r, q.T @ target[rows][:, use])
    return beta


def pc_field(pc, beta, north):
    result = np.empty((len(pc[True]), len(north)))
    for hemi in [True, False]:
        use = north == hemi
        result[:, use] = pc[hemi] @ beta[:, use]
    return result


def pc_relationship(field, pc, north, area, groups):
    rows = {}
    for hemi in [True, False]:
        p = pc[hemi] - pc[hemi].mean(0)
        for name, mask in groups.items():
            u = mask & (north == hemi)
            if not u.any():
                continue
            x = field[:, u] - field[:, u].mean(0)
            denominator = np.sqrt(np.sum(p * p, 0)[:, None] * np.sum(x * x, 0)[None])
            corr = np.divide(
                p.T @ x,
                denominator,
                out=np.full((24, u.sum()), np.nan),
                where=denominator > 0,
            )
            regional = x @ (area[u] / area[u].sum())
            regcorr = np.array(
                [
                    local_correlation(p[:, i, None], regional[:, None])[0]
                    for i in range(24)
                ]
            )
            rows[f"{'north' if hemi else 'south'} / {name}"] = {
                "area_mean_signed_local_r": [mean(c, area[u]) for c in corr],
                "area_mean_absolute_local_r": [mean(abs(c), area[u]) for c in corr],
                "regional_mean_r": regcorr,
                "samples": len(field),
            }
    return rows


def diagnostic_relationships(data):
    """First stage: training-only PC removal; no closure selection or fitting."""
    months = data["months"]
    year = months.astype("datetime64[Y]").astype(int) + 1970
    north = data["lat"] > 0
    groups = masks_for(data["lat"], data["lon"], data["depth"])
    result = {}
    for fold, (lo, hi) in enumerate([(2004, 2009), (2009, 2014), (2014, 2019)]):
        test = (year >= lo) & (year < hi)
        train = np.flatnonzero(~test)
        held = np.flatnonzero(test)
        s, _ = anomalies(data["base"], months, train)
        t, _ = anomalies(data["layer"], months, train)
        sb = pc_fit(data["pc"], s, train, north)
        tb = pc_fit(data["pc"], t, train, north)
        residual_s = s - pc_field(data["pc"], sb, north)
        residual_t = t - pc_field(data["pc"], tb, north)
        for kind, a, b in [
            ("raw", s[held], t[held]),
            ("current_PC_removed", residual_s[held], residual_t[held]),
        ]:
            lagged = {}
            for lag in [0, 1, 3, 6, 12]:
                for direction in ["layer_leads_base", "base_leads_layer"]:
                    first, second = (
                        (b, a) if direction == "layer_leads_base" else (a, b)
                    )
                    aa, bb = (first[:-lag], second[lag:]) if lag else (first, second)
                    corr = local_correlation(aa, bb)
                    lagged[f"{direction} / {lag}"] = {
                        name: {
                            "mean_local_r": mean(corr[u], data["area"][u]),
                            "regional_mean_r": float(
                                local_correlation(
                                    (
                                        aa[:, u]
                                        @ (data["area"][u] / data["area"][u].sum())
                                    )[:, None],
                                    (
                                        bb[:, u]
                                        @ (data["area"][u] / data["area"][u].sum())
                                    )[:, None],
                                )[0]
                            ),
                            "pairs_per_cell": len(aa),
                        }
                        for name, u in groups.items()
                        if u.any()
                    }
            result[f"{fold} / {kind}"] = {
                "lagged_temperature_relationships": lagged,
                "base_local_lag1": {
                    name: mean(stat.acf(a[:, u], 1)[0][0], data["area"][u])
                    for name, u in groups.items()
                    if u.any()
                },
            }
            for lag in [0, 1, 6, 12]:
                target = a[lag:]
                pp = {h: data["pc"][h][held[: len(held) - lag]] for h in [True, False]}
                result[f"{fold} / {kind} / PC_lag{lag}"] = pc_relationship(
                    target, pp, north, data["area"], groups
                )
    return result


def moments(field, area):
    r, _ = stat.acf(field, 1)
    regional = field @ (area / area.sum())
    return {
        "area_mean_local_variance": float(np.average(np.var(field, 0), weights=area)),
        "mean_local_lag1": mean(r[0], area),
        "regional_mean_variance": float(np.var(regional)),
        "regional_lag1": float(stat.acf(regional, 1)[0][0, 0])
        if np.var(regional) > 0
        else None,
    }


def eigen(field, area):
    if not np.any(np.var(field, 0) > 0):
        return {"eigenvalues": [], "fractions": [], "rank": 0}
    e = stat.eof(field, area)
    return {k: e[k] for k in ["eigenvalues", "fractions", "rank"]}


def evaluate(data, target, temperature, prediction, rows, history):
    area, rate = data["area"], data["rate"]
    groups = masks_for(data["lat"], data["lon"], data["depth"])
    error = target - prediction
    source = prediction * rate * 86400
    relax = -temperature * rate * 86400
    observed_source = target * rate * 86400
    observed_exchange = observed_source + relax
    exchange = source + relax
    atmosphere = data["atmosphere"][:, rows]
    metrics, structure, relationships = {}, {}, {}
    for name, u in groups.items():
        if not u.any():
            continue
        a = area[u]
        row = weighted_errors(
            prediction[:, u],
            target[:, u],
            a,
            rate[u],
            data["volume"][u],
            data["incoming"][u],
        )
        row["source_structure_K"] = moments(prediction[:, u], a)
        row["residual_structure_K"] = moments(error[:, u], a)
        row["exchange_structure_K_day"] = moments(exchange[:, u], a)
        row["observed_exchange_structure_K_day"] = moments(observed_exchange[:, u], a)
        row["zero_exchange_structure_K_day"] = moments(relax[:, u], a)
        np.testing.assert_allclose(
            np.mean((exchange[:, u] - observed_exchange[:, u]) ** 2, 0),
            np.mean(((prediction - target)[:, u] * rate[u] * 86400) ** 2, 0),
            atol=1e-17,
            rtol=1e-12,
        )
        row["signed_covariances"] = {}
        for left, x in [
            ("incoming", source),
            ("generalized", exchange),
            ("observed_generalized", observed_exchange),
            ("zero_generalized", relax),
        ]:
            row["signed_covariances"][left] = {
                partner: mean(covariance(x[:, u], field[:, u]), a)
                for partner, field in [
                    ("layer_K", temperature),
                    ("turbulent_K_day", atmosphere[0]),
                    ("Ekman_K_day", atmosphere[1]),
                    ("relaxation_K_day", relax),
                ]
            }
        metrics[name] = row
        if name in REGION_NAMES:
            structure[name] = {
                label: eigen(x[:, u], a)
                for label, x in [
                    ("predicted", prediction),
                    ("target", target),
                    ("residual", error),
                ]
            }
        relationships[name] = {
            label: {
                "signed_mean_local_r": mean(local_correlation(error[:, u], x[:, u]), a),
                "absolute_mean_local_r": mean(
                    abs(local_correlation(error[:, u], x[:, u])), a
                ),
                "signed_covariance_K2": mean(covariance(error[:, u], x[:, u]), a),
            }
            for label, x in [
                ("current_layer", temperature),
                ("recent_history", history[:, :, 0]),
                ("long_history", history[:, :, 1]),
            ]
        }
    coherence = {}
    for basin, (pairs, distance, direction, bins) in data["pairs"].items():
        coherence[basin] = {
            name: stat.coherence(field, area, pairs, distance, direction, bins)
            for name, field in [
                ("predicted", prediction),
                ("target", target),
                ("residual", error),
            ]
        }
    scale = {}
    for kind in ["seasonal", "annual"]:
        windows = averaging_windows(data["months"][rows], kind)
        scale[kind] = {"samples": len(windows), "groups": {}}
        for name, u in groups.items():
            if not u.any():
                continue
            scale[kind]["groups"][name] = {
                label: moments(np.stack([x[w][:, u].mean(0) for w in windows]), area[u])
                for label, x in [
                    ("predicted", prediction),
                    ("target", target),
                    ("residual", error),
                ]
            }
    seasons = local_groups(data["months"][rows], data["lat"], data["depth"]) // 3
    seasonal = {}
    for season in range(4):
        seasonal[str(season)] = {}
        for name, u in groups.items():
            if not u.any():
                continue
            selected = seasons[:, u] == season
            counts = selected.sum(0)
            assert np.all(counts == 12)
            mse = np.sum((prediction[:, u] - target[:, u]) ** 2 * selected, 0) / counts
            bias = np.sum((prediction[:, u] - target[:, u]) * selected, 0) / counts
            seasonal[str(season)][name] = {
                "temperature_MSE_K2": mean(mse, area[u]),
                "tendency_MSE_K2_day2": mean(mse * (rate[u] * 86400) ** 2, area[u]),
                "bias_K": mean(bias, area[u]),
                "months_per_cell": 12,
            }
            for label, x in [
                ("target", target),
                ("predicted", prediction),
                ("residual", error),
            ]:
                local_mean = np.sum(x[:, u] * selected, 0) / counts
                variance = np.sum((x[:, u] - local_mean) ** 2 * selected, 0) / counts
                seasonal[str(season)][name][label + "_local_variance_K2"] = mean(
                    variance, area[u]
                )
    return {
        "metrics": metrics,
        "EOFs": structure,
        "coherence": coherence,
        "scales": scale,
        "seasonal": seasonal,
        "residual_relationships": relationships,
    }, error


def substitution(
    data, fold, test_design, climate_shift, coefficients, beta, prediction_observed
):
    months = data["months"]
    lookup = {m: i for i, m in enumerate(data["model_months"].astype(int))}
    target, recent, long = test_design
    keep = []
    history_indices = []
    for k, t in enumerate(target):
        needed = np.r_[recent[k], long[k]]
        if (
            all(int(months[i].astype(int)) in lookup for i in needed)
            and int(months[t].astype(int)) in lookup
        ):
            keep.append(k)
            history_indices.append(needed)
    if not keep:
        return {
            "samples": 0,
            "reason": "No complete model-history window on this fold eligible dates",
        }, {}
    keep = np.array(keep)
    needed = np.array(history_indices)
    labels = months.astype(int) % 12
    north = data["lat"] > 0
    bins = np.digitize(data["depth"], [50, 150])
    pc = {h: data["pc"][h][target[keep]] for h in [True, False]}
    output = {}
    fields = {}
    for model, values in data["models"].items():
        positions = np.array(
            [[lookup[int(months[j].astype(int))] for j in row] for row in needed]
        )
        shifted = values[positions] - climate_shift[labels[needed]]
        history = np.stack([shifted[:, 0], shifted[:, 1:].mean(1)], axis=-1)
        source = predict(pc, history, bins, north, coefficients, beta)
        observed = prediction_observed[keep]
        output[model] = {
            "source": moments(source, data["area"]),
            "observed_history_prediction": moments(observed, data["area"]),
            "incoming_tendency_RMS_K_day": float(
                np.sqrt(
                    np.average(
                        np.mean((source * data["rate"] * 86400) ** 2, 0),
                        weights=data["area"],
                    )
                )
            ),
            "covariance_with_model_layer_K2_day": mean(
                covariance(
                    source * data["rate"] * 86400,
                    values[[lookup[int(months[t].astype(int))] for t in target[keep]]]
                    - climate_shift[labels[target[keep]]],
                ),
                data["area"],
            ),
        }
        model_current = (
            values[[lookup[int(months[j].astype(int))] for j in target[keep]]]
            - climate_shift[labels[target[keep]]]
        )
        observed_current = (
            data["layer"][target[keep]]
            - (data["layer_original_climate"] + climate_shift)[labels[target[keep]]]
        )
        counterparts = {
            "model_layer_K": model_current,
            "observed_layer_K": observed_current,
            "turbulent_K_day": data["atmosphere"][0, target[keep]],
            "Ekman_K_day": data["atmosphere"][1, target[keep]],
            "model_relaxation_K_day": -model_current * data["rate"] * 86400,
        }
        output[model]["same_counterpart_signed_covariances"] = {
            label: {
                partner: mean(covariance(x * data["rate"] * 86400, field), data["area"])
                for partner, field in counterparts.items()
            }
            for label, x in [("model_history", source), ("observed_history", observed)]
        }
        fields[model] = source
    return {
        "samples": len(keep),
        "target_dates": months[target[keep]].astype(str),
        "reference": "Identical training-only observational climate shift applied; no model-period mean, amplitude scaling, native inversion or refit. Nominal anomaly alignment is qualified; not closed-loop validation.",
        "models": output,
    }, fields


def process(root):
    started = perf_counter()
    out = root / DESTINATION
    if (out / "processing_started.json").exists():
        raise FileExistsError("Preserve previous processing; diagnose before recovery")
    save(out / "processing_started.json", {"started": True})
    data = load_inputs(root)
    save(out / "prefit_relationships.json", diagnostic_relationships(data))
    months = data["months"]
    year = months.astype("datetime64[Y]").astype(int) + 1970
    north = data["lat"] > 0
    bins = np.digitize(data["depth"], [50, 150])
    area = data["area"]
    summaries = {}
    all_beta = []
    all_coef = []
    all_maps = []
    fold_dates = {}
    pcresiduals = {}
    substitutions = {}
    coeff_diagnostics = {}
    temperature_sensitivity = {}
    response_checks = {}
    for fold, (lo, hi) in enumerate([(2004, 2009), (2009, 2014), (2014, 2019)]):
        test = (year >= lo) & (year < hi)
        train = ~test
        raw_train = np.flatnonzero(train)
        training = eligible_history(months, train)
        testing = eligible_history(months, test)
        ti, vi = training[0], testing[0]
        y, _ = anomalies(data["base"], months, raw_train)
        t, climate_t = anomalies(data["layer"], months, raw_train)
        area_y, _ = anomalies(data["area_base"], months, raw_train)
        train_hist = history_values(t, training)
        test_hist = history_values(t, testing)
        pc_train = {h: data["pc"][h][ti] for h in [True, False]}
        pc_test = {h: data["pc"][h][vi] for h in [True, False]}
        beta_a = pc_fit(data["pc"], y, ti, north)
        fold_beta = []
        fold_coef = []
        maps = []
        coeff_diagnostics[str(fold)] = {}
        fold_dates[str(fold)] = {
            "training_raw_months": months[raw_train].astype(str),
            "training_targets": months[ti].astype(str),
            "heldout_raw_months": months[test].astype(str),
            "heldout_targets": months[vi].astype(str),
            "recent_history_dates": months[testing[1]].astype(str),
            "long_history_dates": months[testing[2]].astype(str),
            "training_lost_months": int(train.sum() - len(ti)),
            "heldout_lost_months": int(test.sum() - len(vi)),
        }
        # Full-reference offset is removed identically from observed and model
        # anomalies in the limited substitution; never estimate model test means.
        climate_shift = climate_t - data["layer_original_climate"]
        temperature_sensitivity[str(fold)] = {
            "mean_local_r": mean(local_correlation(y[vi], area_y[vi]), area),
            "incoming_variance_K2": float(np.average(np.var(y[vi], 0), weights=area)),
            "area_base_variance_K2": float(
                np.average(np.var(area_y[vi], 0), weights=area)
            ),
            "RMS_difference_K": float(
                np.sqrt(np.average(np.mean((y[vi] - area_y[vi]) ** 2, 0), weights=area))
            ),
        }
        for name in NAMES:
            coef = beta = None
            if name == "A":
                beta = beta_a
            elif name.startswith(("M_", "AM_")):
                combined = name.startswith("AM_")
                coef, beta, diag = pooled_fit(
                    y[ti],
                    train_hist,
                    area,
                    bins,
                    pc=pc_train if combined else None,
                    north=north,
                    constrained=name.endswith("_constrained")
                    and not name.endswith("_unconstrained"),
                )
                coeff_diagnostics[str(fold)][name] = diag
            prediction = predict(pc_test, test_hist, bins, north, coef, beta)
            evaluated, residual = evaluate(
                data, y[vi], t[vi], prediction, vi, test_hist
            )
            zero = predict(
                {h: np.zeros_like(pc_test[h]) for h in [True, False]},
                np.zeros_like(test_hist),
                bins,
                north,
                coef,
                beta,
            )
            assert np.array_equal(zero, np.zeros_like(zero))
            sums = np.zeros(3) if coef is None else coef.sum(1)
            response_checks[f"{fold} / {name}"] = {
                "zero_state_exact": True,
                "constant_positive_history_incoming_K": sums,
                "constant_negative_history_incoming_K": -sums,
                "positive_history_net_exchange_over_lambda_K": sums - 1,
                "negative_history_net_exchange_over_lambda_K": 1 - sums,
                "negative_memory_coefficients": bool(
                    coef is not None and np.any(coef < 0)
                ),
                "sum_above_one": bool(np.any(sums > 1)),
                "stability_proof": False,
            }
            summaries[f"{fold} / {name}"] = evaluated
            pcresiduals[f"{fold} / {name}"] = pc_relationship(
                residual,
                pc_test,
                north,
                area,
                masks_for(data["lat"], data["lon"], data["depth"]),
            )
            substitutions[f"{fold} / {name}"], _ = substitution(
                data, fold, testing, climate_shift, coef, beta, prediction
            )
            fold_beta.append(np.zeros_like(beta_a) if beta is None else beta)
            fold_coef.append(np.zeros((3, 2)) if coef is None else coef)
            maps.append(
                np.stack(
                    [
                        np.mean((prediction - y[vi]) ** 2, 0),
                        np.var(prediction, 0),
                        np.var(residual, 0),
                        stat.acf(prediction, 1)[0][0],
                        stat.acf(residual, 1)[0][0],
                    ]
                )
            )
        all_beta.append(np.array(fold_beta))
        all_coef.append(np.array(fold_coef))
        all_maps.append(np.array(maps))
        print(
            "V04-C completed fold",
            fold,
            "train",
            len(ti),
            "heldout",
            len(vi),
            flush=True,
        )
    ds = xr.Dataset(
        {
            "local_PC_slopes": (
                ("fold", "closure", "mode", "cell"),
                np.array(all_beta),
            ),
            "pooled_memory": (
                ("fold", "closure", "H_bin", "history"),
                np.array(all_coef),
            ),
            "diagnostic_maps": (
                ("fold", "closure", "metric", "cell"),
                np.array(all_maps),
            ),
        },
        coords={
            "fold": np.arange(3),
            "closure": NAMES,
            "mode": np.arange(1, 25),
            "cell": data["cells"],
            "H_bin": ["H_lt50", "H_50_150", "H_ge150"],
            "history": ["T_lag1", "T_lag6to12_mean"],
            "metric": [
                "MSE_K2",
                "prediction_variance_K2",
                "residual_variance_K2",
                "prediction_lag1",
                "residual_lag1",
            ],
            "latitude": ("cell", data["lat"]),
            "longitude": ("cell", data["lon"]),
        },
        attrs={
            "fit_weighting": config(root)["analysis"]["fit_weighting"],
            "heldout_assessment": "Conditional on observed temperature history and fixed wider-record pressure basis; not ocean integration or independent forecasting",
            "zero_placeholders": "Absent PC/memory components stored exactly zero; Z/A undefined prediction correlations remain NaN, not zero skill",
            "runtime_mapping": "No inversion of observation aggregation; native implementation not authorized or established",
        },
    )
    write_dataset(ds, out / "coefficients_and_diagnostic_maps.nc")
    for filename, record in [
        ("heldout_statistics", summaries),
        ("coefficient_diagnostics", coeff_diagnostics),
        ("fold_dates_and_lags", fold_dates),
        ("residual_PC_relationships", pcresiduals),
        ("model_predictor_substitution", substitutions),
        ("area_base_sensitivity", temperature_sensitivity),
        ("zero_state_and_feedback_checks", response_checks),
    ]:
        save(out / (filename + ".json"), record)
    save(
        out / "analysis_complete.json",
        {
            "complete": True,
            "seconds": perf_counter() - started,
            "peak_rss_bytes": resource.getrusage(resource.RUSAGE_SELF).ru_maxrss,
            "positive_incoming_footprints": len(area),
            "heldout_targets_per_fold": [48, 48, 48],
            "new_integrations": 0,
            "incremental_bytes_before_summary": sum(
                p.stat().st_size for p in out.rglob("*") if p.is_file()
            ),
        },
    )
    return read(out / "analysis_complete.json")
