"""O02 and V03-C diagnostics for the one observation-conditioned V04-B test."""

import subprocess
from time import perf_counter

import numpy as np
import xarray as xr
from scipy.sparse import load_npz

from ssta_model.analysis import variability as stat
from ssta_model.analysis.expanded_annual_response import saved_basis
from ssta_model.analysis.forcing_characterization import shared_polar_tendency
from ssta_model.analysis.historical_transport import REGION_NAMES
from ssta_model.analysis.quadratic_temperature import quadratic_allocation
from ssta_model.analysis.recovered_baseline import case_summary
from ssta_model.analysis.subsurface_anomaly import covariance
from ssta_model.analysis.zero_diffusion_response import grid_diagnostics
from ssta_model.argo_observations import write_dataset
from ssta_model.atmospheric_forcing_characterization import read, save
from ssta_model.data.prepare import checksum
from ssta_model.effective_surface_exchange import masks_for
from ssta_model.fixed_layer_baseline import PROCESSES
from ssta_model.historical_transport import verify_records
from ssta_model.prescribed_subsurface_experiment import (
    CHANGED,
    CONFIG,
    DESTINATION,
    MONTHS,
    REPORT,
    SOURCE_NAME,
    SOURCES,
    archive,
    config,
    provider,
)
from ssta_model.statistical_evaluation import small_metrics
from ssta_model.subsurface_anomaly_diagnosis import O01, O02, OBSERVATIONS, geometry

COMPONENTS = [*PROCESSES, SOURCE_NAME, "numerical_residual"]


def load_states(root, phase, geom):
    values = []
    paths = {}
    for h, off in [("north", 0), ("south", 101520)]:
        active = geom["active"][off : off + 101520]
        states = [np.where(active, 0.0, np.nan)]
        paths[h] = []
        for month in MONTHS[1:]:
            path = root / DESTINATION / phase / h / str(month)
            with xr.open_dataset(path / "states.nc") as d:
                np.testing.assert_equal(
                    d.time.values[-1], (month + 1).astype("datetime64[ns]")
                )
                states.append(d.temperature_anomaly.values[-1].ravel())
            paths[h].append(str(path.relative_to(root)))
        values.append(np.array(states))
    return np.concatenate(values, axis=1), paths


def rate_covariance(source, sink, area):
    vs, vr, cov = (
        covariance(source, source),
        covariance(sink, sink),
        covariance(source, sink),
    )
    combined = covariance(source + sink, source + sink)
    np.testing.assert_allclose(combined, vs + vr + 2 * cov, atol=1e-16, rtol=2e-12)
    return {
        "source_variance_K2_day2": float(np.average(vs, weights=area)),
        "relaxation_variance_K2_day2": float(np.average(vr, weights=area)),
        "signed_covariance_K2_day2": float(np.average(cov, weights=area)),
        "combined_variance_K2_day2": float(np.average(combined, weights=area)),
        "source_mean_K_day": float(np.average(source.mean(0), weights=area)),
        "relaxation_mean_K_day": float(np.average(sink.mean(0), weights=area)),
    }


def quadratic(root, phase, full, common, paths, operator, geom, area, groups, observed):
    totals = {}
    series = {}
    maximum_error = 0.0
    maximum_state_error = 0.0
    source_rates, sink_rates = [], []
    common_volume = np.asarray(operator.sum(1)).ravel()
    normal = operator.multiply(1 / common_volume[:, None]).tocsr()
    valid = geom["active"]
    native_area = geom["area"][valid]
    native_volume = (geom["area"] * geom["depth"])[valid]
    references = [
        ("zero", 0.0, 0.0),
        ("temporal_mean", full[1:, valid].mean(0), common[1:].mean(0)),
    ]
    for i, month in enumerate(MONTHS[1:]):
        duration = float(
            ((month + 1).astype("datetime64[D]") - month.astype("datetime64[D]"))
            / np.timedelta64(1, "D")
        )
        pieces = []
        for h in ["north", "south"]:
            with xr.open_dataset(root / paths[h][i] / "tendencies.nc") as d:
                pieces.append(
                    np.stack([d[k].values.ravel() for k in COMPONENTS]) * duration
                )
        increments = np.concatenate(pieces, axis=1)
        native = increments[:, valid]
        mapped = (normal @ np.where(valid, increments, 0).T).T
        source_rates.append(mapped[COMPONENTS.index(SOURCE_NAME)] / duration)
        sink_rates.append(mapped[COMPONENTS.index("vertical_exchange")] / duration)
        maximum_state_error = max(
            maximum_state_error,
            float(np.max(abs(full[i + 1, valid] - full[i, valid] - native.sum(0)))),
        )
        for ref, nref, cref in references:
            for scope, start, end, inc, res, weights, subgroups, reference in [
                (
                    "native",
                    full[i, valid],
                    full[i + 1, valid],
                    native[:-1],
                    native[-1],
                    [("area", native_area), ("volume", native_volume)],
                    {"Global": np.ones(valid.sum(), bool)},
                    nref,
                ),
                (
                    "common",
                    common[i],
                    common[i + 1],
                    mapped[:-1],
                    mapped[-1],
                    [("area", area), ("volume", common_volume)],
                    groups,
                    cref,
                ),
            ]:
                allocation, change, error = quadratic_allocation(
                    start, end, inc, res, reference
                )
                maximum_error = max(maximum_error, float(np.max(abs(error))))
                for weighting, w in weights:
                    for region, use in subgroups.items():
                        if not use.any():
                            continue
                        key = f"{scope} / {ref} / {weighting} / {region}"
                        v = allocation[:, use] @ (w[use] / w[use].sum())
                        if key not in totals:
                            totals[key] = np.zeros(len(COMPONENTS))
                        totals[key] += v
                        series.setdefault(key, []).append(v)
    source_rates, sink_rates = np.array(source_rates), np.array(sink_rates)
    with xr.open_dataset(
        root
        / "runs/scientific_analysis/v04a_subsurface_anomaly_diagnosis/subsurface_anomalies.nc"
    ) as d:
        ii = stat.calendar_window(d.time.values.astype("datetime64[M]"), "2008-02", 60)
        mask = d.diagnostic_support.values.astype(bool)
        sampled_source = d.base_incoming_anomaly.values[ii] * d.rate.values * 86400
        sampled_sink = -observed * d.rate.values * 86400
    covariances = {}
    for region, use in groups.items():
        if not use.any():
            continue
        covariances[region] = {
            "all_common_simulated": rate_covariance(
                source_rates[:, use], sink_rates[:, use], area[use]
            )
        }
        matched = use & mask
        if matched.any():
            covariances[region]["V04A_support_simulated"] = rate_covariance(
                source_rates[:, matched], sink_rates[:, matched], area[matched]
            )
            covariances[region]["V04A_support_observed_diagnostic"] = rate_covariance(
                sampled_source[:, matched], sampled_sink[:, matched], area[matched]
            )
    # Actual monthly mean increments divided by durations, compared on the
    # simulated endpoint trajectory; no substitution for within-stage covariance.
    return {
        "cumulative_K2": {k: dict(zip(COMPONENTS, v)) for k, v in totals.items()},
        "monthly_K2": series,
        "monthly_mean_tendency_covariances": covariances,
        "covariance_qualification": "Population covariances of actual integrated monthly increments divided by exact calendar days, not unresolved within-month covariance. Observed V04-A diagnostic uses the same60 dates and original positive-incoming support. Coarse and footprint source operators do not commute.",
        "maximum_discrete_quadratic_closure_K2": maximum_error,
        "maximum_state_update_closure_K": maximum_state_error,
        "qualification": "Endpoint-based allocations after linear observation mapping; not time-mean variance decomposition, instantaneous production, or V04-A sampled observational products",
    }


def source_coverage(root, geom):
    with xr.open_dataset(root / DESTINATION / "model_grid_subsurface_source.nc") as d:
        b, obs = d.applied_incoming.values, d.observed_incoming.values
        fraction = d.coverage_fraction.values
    groups = masks_for(geom["lat"], geom["lon"], geom["depth"])
    rows = {}
    for name, use in groups.items():
        use &= geom["active"]
        positive = use & (b > 0)
        full = positive & (fraction >= 1 - 2e-12)
        partial = positive & (fraction > 0) & ~full
        rows[name] = {
            "applied_incoming_Sv": float(b[positive].sum() / 1e6),
            "observed_incoming_Sv": float(obs[positive].sum() / 1e6),
            "covered_fraction": float(obs[positive].sum() / b[positive].sum())
            if positive.any()
            else None,
            "fully_covered_cells": int(full.sum()),
            "partially_covered_cells": int(partial.sum()),
            "uncovered_cells": int((positive & (fraction == 0)).sum()),
            "any_covered_obduction_area_m2": float(
                geom["area"][positive & (fraction > 0)].sum()
            ),
            "observed_area_equivalent_m2": float(
                np.sum(geom["area"][positive] * fraction[positive])
            ),
        }
    return rows


def analyze(root):
    started = perf_counter()
    base = root / DESTINATION
    out = base / "response"
    assert (
        read(base / "production_runtime.json")["complete"]
        and read(base / "numerical_acceptance.json")["all_passed"]
    )
    if out.exists():
        raise FileExistsError("Retain completed/partial response analysis")
    out.mkdir()
    archive(root, "analysis")
    geom, _ = geometry(root)
    active = geom["active"]
    shapes = [(141, 720)] * 2
    with xr.open_dataset(root / O02 / "common_grid_model.nc") as d:
        cells, area, depth, lat, lon = [
            d[k].values
            for k in ["cell", "active_overlap_area", "H_m", "latitude", "longitude"]
        ]
    operator = load_npz(root / O01 / "model_volume_weights.npz")[cells].tocsr()
    with xr.open_dataset(root / OBSERVATIONS) as d:
        months = d.time.values.astype("datetime64[M]")
        ii = stat.calendar_window(months, "2008-02", 60)
        observed = d.theta_prime_candidate.values.reshape(180, -1)[ii][:, cells]
    groups = masks_for(lat, lon, depth)
    with xr.open_dataset(
        root
        / "runs/scientific_analysis/v03e_transport_boundary_diagnosis/common_support_classification.nc"
    ) as d:
        np.testing.assert_array_equal(d.cell.values, cells)
        groups["fully_supported_interior"] = d.fully_supported_ge100km.values.astype(
            bool
        )
        groups["support_boundary_adjacent"] = d.touches_support_interface.values.astype(
            bool
        )
    records = {"Argo_A": observed}
    native = {}
    paths = {}
    grid = {}
    budgets = {}
    physical = {}
    exchange = {}
    extremes = {}
    with xr.open_dataset(base / "model_grid_subsurface_source.nc") as source_product:
        coverage_fraction = source_product.coverage_fraction.values
    for phase in ["B0", "B1"]:
        full, p = load_states(root, phase, geom)
        common = stat.aggregate_model(operator, full, active)
        native[phase] = full
        paths[phase] = p
        records[phase] = common[1:]
        grid[phase] = grid_diagnostics(full[1:], geom, shapes)
        locations = []
        ids = np.flatnonzero(active)
        for label, reducer in [("minimum", np.argmin), ("maximum", np.argmax)]:
            time_index, local_index = np.unravel_index(
                reducer(full[1:, active]), full[1:, active].shape
            )
            cell = ids[local_index]
            locations.append(
                {
                    "kind": label,
                    "temperature_K": float(full[time_index + 1, cell]),
                    "integration_month": str(MONTHS[time_index + 1]),
                    "endpoint": str(
                        (MONTHS[time_index + 1] + 1).astype("datetime64[s]")
                    ),
                    "latitude": float(geom["lat"][cell]),
                    "longitude": float(geom["lon"][cell]),
                    "H_m": float(geom["depth"][cell]),
                    "observed_incoming_fraction": float(coverage_fraction[cell])
                    if np.isfinite(coverage_fraction[cell])
                    else None,
                }
            )
        grid[phase]["monthly_state_native_extrema"] = locations
        budgets[phase] = quadratic(
            root, phase, full, common, p, operator, geom, area, groups, observed
        )
        physical[phase] = {}
        exchange[phase] = {}
        for h in ["north", "south"]:
            for case in p[h]:
                b = read(root / case / "budget.json")
                for key, value in b.items():
                    if key.endswith("_J"):
                        physical[phase][key] = physical[phase].get(key, 0.0) + value
                for key, value in read(root / case / "physical_exchange.json").items():
                    if key.endswith("_J"):
                        exchange[phase][key] = exchange[phase].get(key, 0.0) + value
        write_dataset(
            xr.Dataset(
                {"temperature_anomaly": (("time", "cell"), common[1:])},
                coords={
                    "time": (MONTHS[1:] + 1).astype("datetime64[ns]"),
                    "cell": cells,
                },
                attrs={
                    "units": "K",
                    "comparison": "Month-end states; observed mapped monthly estimates have different temporal meaning",
                },
            ),
            out / f"{phase}_common_grid.nc",
        )
    statistics = {}
    eofs = {}
    projections = {}
    similarity = {}
    comparison = {}
    sensitivity = {}
    coherence = {}
    maps = {}
    months = MONTHS[1:]
    for name, x in records.items():
        extremes[name] = {"minimum_K": x.min(1), "maximum_K": x.max(1)}
        statistics[name] = {}
        eofs[name] = {}
        projections[name] = {}
        similarity[name] = {}
        sensitivity[name] = {}
        amp = stat.amplitude(x, area)
        maps[name + "_variance"] = (("cell",), amp["local_variance"])
        maps[name + "_lag1"] = (("cell",), amp["local_acf"][0])
        for region, use in groups.items():
            if not use.any():
                continue
            statistics[name][region] = stat.amplitude(x[:, use], area[use])["summary"]
            sensitivity[name][region] = {
                "calendar_removed": small_metrics(x[:, use], area[use], months, True),
                "first_year_excluded": small_metrics(
                    x[12:, use], area[use], months[12:]
                ),
                "first_year_excluded_calendar_removed": small_metrics(
                    x[12:, use], area[use], months[12:], True
                ),
            }
            if region in REGION_NAMES:
                e = stat.eof(x[:, use], area[use])
                eofs[name][region] = {
                    k: e[k] for k in ["eigenvalues", "fractions", "rank"]
                }
                basis = saved_basis(
                    root / O02, "primary", region, "observed_basis", cells[use]
                )
                p = stat.project(x[:, use], basis, area[use])
                p.pop("scores_K")
                projections[name][region] = p
                observed_basis = saved_basis(
                    root / O02, "primary", region, "Argo_A", cells[use]
                )
                similarity[name][region] = stat.eof_similarity(
                    e, observed_basis, area[use]
                )
        comparison[name] = {}
        for other, y in records.items():
            c = stat.variance_comparison(np.var(x, 0), np.var(y, 0), area)
            c.pop("local_ratio")
            comparison[name][other] = c
        for basin in REGION_NAMES[3:]:
            with np.load(root / O02 / f"pairs_{basin.replace(' ', '_')}.npz") as d:
                pair = d["pairs"]
                for scope, use in [
                    ("primary", np.ones(len(cells), bool)),
                    ("interior", groups["fully_supported_interior"]),
                    ("boundary", groups["support_boundary_adjacent"]),
                ]:
                    valid = use[pair].all(1)
                    coherence[f"{name} / {basin} / {scope}"] = stat.coherence(
                        x,
                        area,
                        pair[valid],
                        d["distance_km"][valid],
                        d["direction"][valid],
                        d["bin_edges_km"],
                    )
    # Direct response differences, including signed changes and extremes.
    delta = records["B1"] - records["B0"]
    effect = {
        "RMS_K": float(np.sqrt(np.average(np.mean(delta**2, 0), weights=area))),
        "signed_mean_K": float(np.average(delta.mean(0), weights=area)),
        "max_abs_K": float(abs(delta).max()),
        "variance_change_fraction": statistics["B1"]["Global"][
            "area_mean_local_variance_K2"
        ]
        / statistics["B0"]["Global"]["area_mean_local_variance_K2"]
        - 1,
    }
    write_dataset(
        xr.Dataset(
            maps,
            coords={
                "cell": cells,
                "latitude": ("cell", lat),
                "longitude": ("cell", lon),
            },
            attrs={
                "normalization": "Area-weighted population local temporal variance,60 endpoints excluding initialization"
            },
        ),
        out / "comparison_maps.nc",
    )
    for file, value in [
        ("statistics", statistics),
        ("EOFs", eofs),
        ("observed_basis_projections", projections),
        ("EOF_subspace_similarity", similarity),
        ("variance_pattern_comparisons", comparison),
        ("sensitivities", sensitivity),
        ("spatial_coherence", coherence),
        ("grid_diagnostics", grid),
        ("quadratic_budgets", budgets),
        ("integrated_physical_budgets", physical),
        ("direct_response", effect),
        ("source_coverage", source_coverage(root, geom)),
    ]:
        save(out / (file + ".json"), value)
    save(out / "directional_boundary_exchange_J.json", exchange)
    save(out / "common_footprint_extreme_series.json", extremes)
    # Quantify the noncommuting footprint diagnostic versus model-grid source.
    with xr.open_dataset(base / "model_grid_subsurface_source.nc") as d:
        mapped = stat.aggregate_model(
            operator, d.prescribed_tendency.values * 86400, active
        )
    with xr.open_dataset(
        root
        / "runs/scientific_analysis/v04a_subsurface_anomaly_diagnosis/subsurface_anomalies.nc"
    ) as d:
        original = d.base_incoming_anomaly.values[ii] * d.rate.values * 86400
        u = d.diagnostic_support.values.astype(bool)
    diff = mapped[:, u] - original[:, u]
    save(
        out / "noncommuting_source_mapping.json",
        {
            "RMS_difference_K_day": float(
                np.sqrt(np.average(np.mean(diff**2, 0), weights=area[u]))
            ),
            "maximum_absolute_difference_K_day": float(abs(diff).max()),
            "reason": "V04-A samples/weights local native H before footprint reduction. Applying a conservative coarse source and the O01 volume operator spreads it over the original coarse thermal cell; these operations need not commute. Total allocated anomaly heat transport is independently conserved.",
        },
    )
    save(
        base / "analysis_complete.json",
        {
            "complete": True,
            "seconds": perf_counter() - started,
            "observation_conditioning": "Source and evaluated layer share Argo profiles; diagnostic agreement is not independent predictive validation. Month-end model states versus mapped monthly observations.",
        },
    )
    figures(root)
    return effect


def audit(root):
    out = root / DESTINATION
    geom, _ = geometry(root)
    cases = []
    source_error = 0.0
    closure_error = 0.0
    source_energy_relative = 0.0
    archived = [read(p) for p in (out / "execution_sources").glob("*/manifest.json")]
    definition = read(out / "definition.json")
    index_record = read(out / "monthly_state_index.json")
    with xr.open_dataset(out / "model_grid_subsurface_source.nc") as d:
        source = d.incoming_anomaly_transport.values
        observed = d.observed_incoming.values
        up = d.applied_incoming.values
        np.testing.assert_array_equal(source[:, np.nan_to_num(up) == 0], 0)
        assert np.all(
            observed[np.isfinite(observed)]
            <= up[np.isfinite(observed)] * (1 + 2e-12) + 1e-8
        )
    for h, off in [("north", 0), ("south", 101520)]:
        atmospheric_provider = provider(root, h)
        with xr.open_dataset(out / f"initial_{h}.nc") as zero:
            np.testing.assert_array_equal(
                zero.temperature_anomaly.values.ravel()[
                    geom["active"][off : off + 101520]
                ],
                0.0,
            )
        active = geom["active"][off : off + 101520].reshape(141, 720)
        area = geom["area"][off : off + 101520].reshape(141, 720)
        depth = geom["depth"][off : off + 101520].reshape(141, 720)
        lat = geom["lat"][off : off + 101520].reshape(141, 720)[:, 0]
        for phase in ["control", "B0", "B1"]:
            previous = np.where(active, 0.0, np.nan)
            for index in range(1, 61):
                folder = out / phase / h / str(MONTHS[index])
                execution = read(folder / "execution.json")
                assert execution["index"] == index and execution["month"] == str(
                    MONTHS[index]
                )
                assert execution["configuration_sha256"] == checksum(root / CONFIG)
                assert execution["forcing_identity"] == atmospheric_provider.identity
                assert (
                    execution["geometry_identity"] == definition["geometry_identity"][h]
                )
                assert (
                    execution["control"] == (phase == "control")
                    and execution["days"] == 0.5
                )
                assert any(
                    all(s.get(k) == v for k, v in execution["code_sha256"].items())
                    for s in archived
                )
                assert len(index_record[f"{phase}_{h}"]) == 61
                r = case_summary(folder)
                cases.append(
                    {
                        "phase": phase,
                        "hemisphere": h,
                        "month": str(MONTHS[index]),
                        **{
                            k: v
                            for k, v in r.items()
                            if k not in ["budget", "performance", "path"]
                        },
                        "maximum_cell_closure_tolerance_ratio": r["performance"][
                            "maximum_cell_closure_tolerance_ratio"
                        ],
                    }
                )
                with (
                    xr.open_dataset(folder / "states.nc") as s,
                    xr.open_dataset(folder / "tendencies.nc") as d,
                ):
                    final = s.temperature_anomaly.values[-1]
                    assert (
                        final.dtype == np.dtype("f8")
                        and np.isfinite(final[active]).all()
                        and np.isnan(final[~active]).all()
                    )
                    assert s.time.values[-1] == (MONTHS[index] + 1).astype(
                        "datetime64[ns]"
                    )
                    days = float(
                        (
                            (MONTHS[index] + 1).astype("datetime64[D]")
                            - MONTHS[index].astype("datetime64[D]")
                        )
                        / np.timedelta64(1, "D")
                    )
                    components = PROCESSES + (
                        [] if phase == "control" else [SOURCE_NAME]
                    )
                    error = (
                        final - previous - sum(d[k].values for k in components) * days
                    ) - d.numerical_residual.values * days
                    closure_error = max(closure_error, float(abs(error[active]).max()))
                    assert closure_error < 3e-13
                    for field, component in zip(
                        atmospheric_provider(index),
                        ["atmospheric_heating", "ekman_heating"],
                    ):
                        expected = shared_polar_tendency(
                            field * 86400 / (1025 * 3990 * depth), area, depth, lat
                        )
                        np.testing.assert_allclose(
                            d[component].values[active],
                            expected[active],
                            atol=3e-14,
                            rtol=2e-12,
                        )
                    if phase != "control":
                        target = (
                            (
                                source[index - 1, off : off + 101520].reshape(141, 720)
                                / (area * depth)
                                * 86400
                            )
                            if phase == "B1"
                            else np.where(active, 0.0, np.nan)
                        )
                        target = shared_polar_tendency(target, area, depth, lat)
                        err = float(
                            abs(d[SOURCE_NAME].values[active] - target[active]).max()
                        )
                        source_error = max(source_error, err)
                        assert err < 3e-14
                        exact = (
                            days
                            * 86400
                            * 1025
                            * 3990
                            * float(
                                source[index - 1, off : off + 101520][
                                    active.ravel()
                                ].sum()
                            )
                            if phase == "B1"
                            else 0.0
                        )
                        actual = r["budget"][SOURCE_NAME + "_J"]
                        scale = (
                            days
                            * 86400
                            * 1025
                            * 3990
                            * float(
                                abs(
                                    source[index - 1, off : off + 101520][
                                        active.ravel()
                                    ]
                                ).sum()
                            )
                            if phase == "B1"
                            else 1.0
                        )
                        assert abs(actual - exact) / max(scale, 1) < 1e-12
                        source_energy_relative = max(
                            source_energy_relative, abs(actual - exact) / max(scale, 1)
                        )
                    previous = final
    gate = read(out / "numerical_acceptance.json")
    assert gate["all_passed"] and len(gate["checks"]) == 8
    for name, row in gate["checks"].items():
        assert (
            row["passed"]
            and row["largest"]["rms_K"] <= 0.005
            and row["largest"]["p99_K"] <= 0.01
            and row["largest"]["maximum_K"] <= 0.05
        )
        report = read(out / f"{name}.json")
        assert report["all_passed"] and not report["failures"]
        count = 58 if name.endswith("_1") else 56
        assert {v["time_seconds"] for v in report["rows"]} == {
            k * 43200.0 for k in range(1, count + 1)
        }
        assert all(
            v["rms_K"] <= 0.005 and v["p99_K"] <= 0.01 and v["maximum_K"] <= 0.05
            for v in report["rows"]
        )
        for side in ["left", "right"]:
            assert (
                checksum(root / report[side] / "states.nc") == report[side + "_sha256"]
            )
    result = {
        "passed": True,
        "accepted_monthly_cases": len(cases),
        "all_eight_accuracy_comparisons_pass": True,
        "maximum_source_increment_error_K_day": source_error,
        "maximum_saved_state_update_identity_error_K": closure_error,
        "maximum_independent_source_energy_relative_error": source_energy_relative,
        "cases": cases,
    }
    save(out / "scientific_verification.json", result)
    return {
        "passed": True,
        "cases": len(cases),
        "maximum_source_error_K_day": source_error,
        "maximum_state_identity_error_K": closure_error,
    }


def figures(root):
    import matplotlib

    matplotlib.use("Agg")
    import matplotlib.pyplot as plt

    out = root / DESTINATION / "response"
    s = read(out / "statistics.json")
    e = read(out / "EOFs.json")
    q = read(out / "quadratic_budgets.json")
    names = ["B0", "B1", "Argo_A"]
    bins = ["H_lt50", "H_50_150", "H_ge150"]
    labels = ["H<50m", "50–150m", "H≥150m"]
    fig, ax = plt.subplots(1, 2, figsize=(11, 4))
    for name in names:
        ax[0].plot(
            np.arange(3),
            [s[name][b]["area_mean_local_variance_K2"] for b in bins],
            "o-",
            label=name,
        )
    ax[0].set(
        xticks=np.arange(3), xticklabels=labels, ylabel="Local temporal variance, K²"
    )
    ax[0].legend()
    with xr.open_dataset(out / "comparison_maps.nc") as d:
        im = ax[1].scatter(
            d.longitude, d.latitude, c=d.B1_variance - d.B0_variance, s=2, cmap="RdBu_r"
        )
        fig.colorbar(im, ax=ax[1], label="B1−B0 local variance, K²")
        ax[1].set(xlabel="Longitude, °E", ylabel="Latitude, °N")
    fig.tight_layout()
    for ext in ["png", "pdf"]:
        fig.savefig(out / f"figure_1.{ext}", dpi=150)
    plt.close(fig)
    fig, ax = plt.subplots(1, 3, figsize=(16, 4))
    for name in names:
        ax[0].plot(
            np.arange(1, 13), s[name]["Global"]["area_mean_local_acf"], "o-", label=name
        )
        ax[1].plot(
            np.arange(1, 6),
            np.array(e[name]["Global"]["fractions"][:5]) * 100,
            "o-",
            label=name,
        )
    ax[0].set(xlabel="Lag, months", ylabel="Area-mean local correlation")
    ax[1].set(xlabel="EOF mode", ylabel="Explained variance, %")
    coherence = read(out / "spatial_coherence.json")
    basins = REGION_NAMES[3:]
    for name in names:
        ax[2].plot(
            np.arange(4),
            [
                coherence[f"{name} / {basin} / primary"]["all"][3]["correlation"]
                for basin in basins
            ],
            "o-",
            label=name,
        )
    ax[2].set(
        xticks=np.arange(4),
        xticklabels=["N Atlantic", "N Pacific", "S Atlantic", "S Indian"],
        ylabel="Spatial correlation,400–800km",
    )
    ax[2].tick_params(axis="x", labelrotation=25)
    for a in ax:
        a.legend()
    fig.tight_layout()
    for ext in ["png", "pdf"]:
        fig.savefig(out / f"figure_2.{ext}", dpi=150)
    plt.close(fig)
    fig, ax = plt.subplots(1, 3, figsize=(18, 4))
    keys = [
        "vertical_exchange",
        SOURCE_NAME,
        "atmospheric_heating",
        "ekman_heating",
        "surface_damping",
        "horizontal_advection",
        "horizontal_diffusion",
    ]
    for j, name in enumerate(["B0", "B1"]):
        row = q[name]["cumulative_K2"]["common / zero / area / Global"]
        ax[0].bar(
            np.arange(len(keys)) + (j - 0.5) * 0.35,
            [row[k] for k in keys],
            width=0.35,
            label=name,
        )
    ax[0].set(
        xticks=np.arange(len(keys)),
        xticklabels=[k.replace("_", " ") for k in keys],
        ylabel="Cumulative endpoint allocation, K²",
    )
    ax[0].tick_params(axis="x", labelrotation=50)
    ax[0].legend()
    with xr.open_dataset(root / DESTINATION / "model_grid_subsurface_source.nc") as d:
        g, _ = geometry(root)
        u = np.isfinite(d.coverage_fraction.values)
        im = ax[1].scatter(
            g["lon"][u],
            g["lat"][u],
            c=d.coverage_fraction.values[u],
            vmin=0,
            vmax=1,
            s=2,
            cmap="viridis",
        )
        fig.colorbar(
            im, ax=ax[1], label="Observed fraction of applied incoming transport"
        )
        ax[1].set(xlabel="Longitude, °E", ylabel="Latitude, °N")
    extremes = read(out / "common_footprint_extreme_series.json")
    x = np.arange(1, 61)
    ax[2].fill_between(
        x,
        extremes["Argo_A"]["minimum_K"],
        extremes["Argo_A"]["maximum_K"],
        color="grey",
        alpha=0.25,
        label="Argo A range",
    )
    for name in ["B0", "B1"]:
        line = ax[2].plot(x, extremes[name]["maximum_K"], label=name)[0]
        ax[2].plot(
            x, extremes[name]["minimum_K"], color=line.get_color(), linestyle="--"
        )
    ax[2].set(
        xlabel="Integration month,Feb2008–Jan2013",
        ylabel="Common-footprint anomaly extrema,K",
    )
    ax[2].legend(fontsize=8)
    fig.tight_layout()
    for ext in ["png", "pdf"]:
        fig.savefig(out / f"figure_3.{ext}", dpi=150)
    plt.close(fig)


def preserved(root):
    out = root / DESTINATION
    before = read(out / "preservation_before.json")
    verify_records(root, {p: s for p, s in before.items() if p not in CHANGED})
    original = read(out / "original_sources/manifest.json")
    verify_records(out / "original_sources", original)
    assert all(before[p] == s for p, s in original.items())
    verify_records(root, read(out / "external_inputs.json"))
    return {
        "preserved_records": len(before),
        "declared_live_source_extensions": CHANGED,
        "original_source_bytes_verified": True,
    }


def finalize(root):
    out = root / DESTINATION
    assert (
        read(out / "scientific_verification.json")["passed"]
        and read(out / "software_verification.json")["passed"]
    )
    assert (
        sum(p.stat().st_size for p in out.rglob("*") if p.is_file())
        < config(root)["output"]["maximum_incremental_bytes"]
    )
    archive(root, "publication")
    preserved(root)
    with (out / "publication_report.md").open("x") as f:
        f.write((root / REPORT).read_text())
    save(
        out / "acceptance.json",
        {
            "accepted": True,
            "controlled_sensitivity_complete": True,
            "new_source_externally_prescribed": True,
            "independent_predictive_validation": False,
            "candidate_promoted": False,
            "additional_experiments_run": False,
        },
    )
    save(
        out / "integrity.json",
        {
            str(p.relative_to(root)): checksum(p)
            for p in out.rglob("*")
            if p.is_file() and p.name != ".DS_Store"
        }
        | {p: checksum(root / p) for p in [*SOURCES, *CHANGED, REPORT]},
    )
    return {"sealed": True}


def verify(root):
    out = root / DESTINATION
    result = preserved(root)
    verify_records(root, read(out / "integrity.json"))
    for p in (out / "execution_sources").glob("*/manifest.json"):
        verify_records(p.parent, read(p))
    other = root.parent / "globetest"
    before = read(out / "preflight.json")
    assert (
        subprocess.check_output(
            ["git", "rev-parse", "HEAD"], cwd=other, text=True
        ).strip()
        == before["sibling_head"]
    )
    assert (
        subprocess.check_output(["git", "status", "--short"], cwd=other, text=True)
        == before["sibling_status"]
    )
    assert checksum(other / ".gitignore") == before["sibling_ignore_sha256"]
    return {
        "verified": True,
        **result,
        "sealed_records": len(read(out / "integrity.json")),
        "globetest_unchanged": True,
        "incremental_bytes": sum(
            p.stat().st_size for p in out.rglob("*") if p.is_file()
        ),
    }
