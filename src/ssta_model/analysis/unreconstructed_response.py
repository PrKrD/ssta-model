"""V04-D O02 evaluation and original physical-budget audits (no new solver)."""

import subprocess
from time import perf_counter

import numpy as np
import xarray as xr
from scipy.sparse import load_npz

from ssta_model.analysis import variability as stat
from ssta_model.analysis.effective_surface_exchange import averaging_windows
from ssta_model.analysis.expanded_annual_response import saved_basis
from ssta_model.analysis.forcing_characterization import moments, shared_polar_tendency
from ssta_model.analysis.historical_transport import REGION_NAMES
from ssta_model.analysis.prescribed_subsurface_response import quadratic
from ssta_model.analysis.recovered_baseline import case_summary
from ssta_model.analysis.subsurface_anomaly import covariance
from ssta_model.analysis.unreconstructed_forcing import contrasts
from ssta_model.analysis.zero_diffusion_response import grid_diagnostics
from ssta_model.argo_observations import write_dataset
from ssta_model.atmospheric_forcing_characterization import read, save
from ssta_model.data.prepare import checksum
from ssta_model.effective_surface_exchange import masks_for
from ssta_model.fixed_layer_baseline import PROCESSES
from ssta_model.historical_transport import verify_records
from ssta_model.prescribed_subsurface_experiment import SOURCE_NAME
from ssta_model.statistical_evaluation import small_metrics
from ssta_model.subsurface_anomaly_diagnosis import O01, O02, OBSERVATIONS, geometry
from ssta_model.unreconstructed_atmospheric_forcing import (
    B_REFERENCE,
    CONFIG,
    DESTINATION,
    MONTHS,
    REPORT,
    SOURCES,
    annual_provider,
    archive,
    config,
    provider,
)


def common_geometry(root):
    geom, _ = geometry(root)
    with xr.open_dataset(root / O02 / "common_grid_model.nc") as d:
        data = {
            k: d[k].values
            for k in ["cell", "active_overlap_area", "H_m", "latitude", "longitude"]
        }
    cells, area, depth, lat, lon = [
        data[k] for k in ["cell", "active_overlap_area", "H_m", "latitude", "longitude"]
    ]
    weights = load_npz(root / O01 / "model_volume_weights.npz")[cells].tocsr()
    volume = np.asarray(weights.sum(1)).ravel()
    op = weights.multiply(1 / volume[:, None]).tocsr()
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
    return geom, cells, area, groups, weights, op


def coherence(root, values, area, groups):
    result = {}
    for basin in REGION_NAMES[3:]:
        with np.load(root / O02 / f"pairs_{basin.replace(' ', '_')}.npz") as d:
            pair = d["pairs"]
            for scope, use in [
                ("primary", np.ones(len(area), bool)),
                ("interior", groups["fully_supported_interior"]),
                ("boundary", groups["support_boundary_adjacent"]),
            ]:
                good = use[pair].all(1)
                result[f"{basin} / {scope}"] = stat.coherence(
                    values,
                    area,
                    pair[good],
                    d["distance_km"][good],
                    d["direction"][good],
                    d["bin_edges_km"],
                )
    return result


def forcing_diagnostics(root):
    out = root / DESTINATION
    if (out / "forcing_diagnostics.json").exists():
        raise FileExistsError("Preserve completed source diagnostics")
    started = perf_counter()
    archive(root, "forcing_diagnostics")
    geom, cells, area, groups, _, op = common_geometry(root)
    common = {rep: np.zeros((2, 60, len(cells))) for rep in ["target", "reconstructed"]}
    native_stats = {}
    for h, off in [("north", 0), ("south", 101520)]:
        raw = provider(root, h)
        annual = annual_provider(root, h)
        q = np.stack([np.array(raw(i)) for i in range(1, 61)], axis=1)
        p = np.stack([np.array(annual(i)) for i in range(1, 61)], axis=1)
        a = geom["active"][off : off + 101520].reshape(141, 720)
        ar = geom["area"][off : off + 101520].reshape(141, 720)
        depth = geom["depth"][off : off + 101520].reshape(141, 720)
        lat = geom["lat"][off : off + 101520].reshape(141, 720)[:, 0]
        for rep, values in [("target", q), ("reconstructed", p)]:
            for component in range(2):
                tendency = np.stack(
                    [
                        shared_polar_tendency(
                            v * 86400 / (1025 * 3990 * depth), ar, depth, lat
                        )
                        for v in values[component]
                    ]
                )
                common[rep][component] += (
                    op[:, off : off + 101520]
                    @ np.where(a, tendency, 0).reshape(60, -1).T
                ).T
        for component, label in [(0, "turbulent"), (1, "Ekman"), (None, "combined")]:
            target = q.sum(0) if component is None else q[component]
            reconstruction = p.sum(0) if component is None else p[component]
            m = moments(target[:, a], reconstruction[:, a])
            native_stats[f"{h} / {label}"] = {
                k: float(np.average(v, weights=ar[a])) for k, v in m.items()
            }
        del q, p
    common["residual"] = common["target"] - common["reconstructed"]
    with xr.open_dataset(root / B_REFERENCE / "model_grid_subsurface_source.nc") as d:
        m = d.incoming_anomaly_transport.values
    native_volume = geom["area"] * geom["depth"]
    source = (op @ np.where(geom["active"], m / native_volume * 86400, 0).T).T
    results, identities, covs, maps = {}, {}, {}, {}
    for rep, values in common.items():
        for component, label in [(0, "turbulent"), (1, "Ekman"), (None, "combined")]:
            x = values.sum(0) if component is None else values[component]
            key = f"{rep} / {label}"
            results[key] = {
                "units": "K/day; variance and covariance K2/day2; reused amplitude keys ending K/K2 denote those tendency units",
                "regions": {},
                "EOFs": {},
                "scales": {},
            }
            for group, u in groups.items():
                if u.any():
                    results[key]["regions"][group] = stat.amplitude(x[:, u], area[u])[
                        "summary"
                    ]
                    if group in REGION_NAMES:
                        e = stat.eof(x[:, u], area[u])
                        results[key]["EOFs"][group] = {
                            k: e[k] for k in ["eigenvalues", "fractions", "rank"]
                        }
            for kind in ["seasonal", "annual"]:
                windows = averaging_windows(MONTHS[1:], kind)
                scale = np.stack([x[w].mean(0) for w in windows])
                results[key]["scales"][kind] = {
                    "samples": len(windows),
                    "regions": {
                        g: stat.amplitude(scale[:, u], area[u])["summary"]
                        for g, u in groups.items()
                        if u.any()
                    },
                }
            results[key]["coherence"] = coherence(root, x, area, groups)
            results[key]["subsurface_source_signed_covariance_K2_day2"] = {
                g: float(np.average(covariance(x[:, u], source[:, u]), weights=area[u]))
                for g, u in groups.items()
                if u.any()
            }
            maps[key.replace(" / ", "_") + "_variance_K2_day2"] = (
                ("cell",),
                np.var(x, 0),
            )
    for component, label in [(0, "turbulent"), (1, "Ekman"), (None, "combined")]:
        target = (
            common["target"].sum(0)
            if component is None
            else common["target"][component]
        )
        pred = (
            common["reconstructed"].sum(0)
            if component is None
            else common["reconstructed"][component]
        )
        row = moments(target, pred)
        identities[label] = {
            g: {k: float(np.average(v[u], weights=area[u])) for k, v in row.items()}
            for g, u in groups.items()
            if u.any()
        }
    for rep, x in common.items():
        covs[rep] = {
            g: float(np.average(covariance(x[0][:, u], x[1][:, u]), weights=area[u]))
            for g, u in groups.items()
            if u.any()
        }
    save(
        out / "forcing_diagnostics.json",
        {
            "representations": results,
            "target_reconstruction_residual_identity": identities,
            "turbulent_Ekman_signed_covariance_K2_day2": covs,
            "native_flux_moments_W_m2": native_stats,
            "subsurface_source_sha256": checksum(
                root / B_REFERENCE / "model_grid_subsurface_source.nc"
            ),
            "seconds": perf_counter() - started,
            "note": "Population local temporal centring; actual signed covariance retained. Forcing months2008-02 through2013-01; no1979-period statistics substituted.",
        },
    )
    write_dataset(
        xr.Dataset(maps, coords={"cell": cells}), out / "forcing_variance_maps.nc"
    )
    return {"forcing_diagnostics_complete": True, "seconds": perf_counter() - started}


def load_states(root, base, phase, geom):
    fields, paths = [], {}
    for h, off in [("north", 0), ("south", 101520)]:
        active = geom["active"][off : off + 101520]
        series = [np.where(active, 0.0, np.nan)]
        paths[h] = []
        for month in MONTHS[1:]:
            path = root / base / phase / h / str(month)
            with xr.open_dataset(path / "states.nc") as d:
                assert d.time.values[-1] == (month + 1).astype("datetime64[ns]")
                series.append(d.temperature_anomaly.values[-1].ravel())
            paths[h].append(str(path.relative_to(root)))
        fields.append(np.array(series))
    return np.concatenate(fields, axis=1), paths


def physical_ledgers(root, paths):
    integrated, exchange, monthly = {}, {}, []
    for i in range(60):
        row = {"month": str(MONTHS[i + 1]), "budgets": {}, "exchange": {}}
        for h in ["north", "south"]:
            folder = root / paths[h][i]
            for file, record, total in [
                ("budget.json", row["budgets"], integrated),
                ("physical_exchange.json", row["exchange"], exchange),
            ]:
                for key, value in read(folder / file).items():
                    if key.endswith("_J"):
                        record[key] = record.get(key, 0.0) + value
                        total[key] = total.get(key, 0.0) + value
        monthly.append(row)
    return {
        "signed_heat_budgets_J": integrated,
        "signed_exchange_J": exchange,
        "monthly": monthly,
        "absolute_monthly_signed_exchange_J": {
            k: sum(abs(row["exchange"].get(k, 0.0)) for row in monthly)
            for k in exchange
        },
        "qualification": "Absolute sums of monthly signed hemispherically combined exchanges are not unavailable within-face absolute transport histories. Units J; distinct from quadratic K2.",
    }


def analyze(root):
    started = perf_counter()
    base = root / DESTINATION
    assert (
        read(base / "production_runtime.json")["complete"]
        and read(base / "numerical_acceptance.json")["all_passed"]
    )
    out = base / "response"
    if out.exists():
        raise FileExistsError("Preserve completed/partial response products")
    out.mkdir()
    archive(root, "analysis")
    geom, cells, area, groups, weights, _ = common_geometry(root)
    with xr.open_dataset(root / OBSERVATIONS) as d:
        ii = stat.calendar_window(d.time.values.astype("datetime64[M]"), "2008-02", 60)
        observed = d.theta_prime_candidate.values.reshape(180, -1)[ii][:, cells]
    records = {"Argo_A": observed}
    budgets = read(root / B_REFERENCE / "response/quadratic_budgets.json")
    grids = read(root / B_REFERENCE / "response/grid_diagnostics.json")
    ledgers = {}
    for phase in ["B0", "B1"]:
        with xr.open_dataset(
            root / B_REFERENCE / "response" / f"{phase}_common_grid.nc"
        ) as d:
            np.testing.assert_array_equal(d.cell.values, cells)
            records[phase] = d.temperature_anomaly.values
    for label, source, phase in [
        ("B_control", B_REFERENCE, "control"),
        ("D_control", DESTINATION, "control"),
        ("D0", DESTINATION, "D0"),
        ("D1", DESTINATION, "D1"),
    ]:
        full, paths = load_states(root, source, phase, geom)
        common = stat.aggregate_model(weights, full, geom["active"])
        records[label] = common[1:]
        ledgers[label] = physical_ledgers(root, paths)
        if phase != "control":
            grids[label] = grid_diagnostics(full[1:], geom, [(141, 720)] * 2)
            active_ids = np.flatnonzero(geom["active"])
            valid_values = full[1:, active_ids]
            grids[label]["monthly_native_minimum_K"] = valid_values.min(1)
            grids[label]["monthly_native_maximum_K"] = valid_values.max(1)
            extrema = []
            for kind, reducer in [("minimum", np.argmin), ("maximum", np.argmax)]:
                it, local = np.unravel_index(reducer(valid_values), valid_values.shape)
                cell = active_ids[local]
                extrema.append(
                    {
                        "kind": kind,
                        "temperature_K": float(valid_values[it, local]),
                        "integration_month": str(MONTHS[it + 1]),
                        "endpoint": str((MONTHS[it + 1] + 1).astype("datetime64[s]")),
                        "latitude": float(geom["lat"][cell]),
                        "longitude": float(geom["lon"][cell]),
                        "H_m": float(geom["depth"][cell]),
                    }
                )
            grids[label]["monthly_state_native_extrema"] = extrema
            del valid_values
            budgets[label] = quadratic(
                root, label, full, common, paths, weights, geom, area, groups, observed
            )
        if source == DESTINATION:
            write_dataset(
                xr.Dataset(
                    {"temperature_anomaly": (("time", "cell"), common[1:])},
                    coords={
                        "time": (MONTHS[1:] + 1).astype("datetime64[ns]"),
                        "cell": cells,
                    },
                    attrs={
                        "units": "K",
                        "meaning": "Monthly interval endpoint; initialization stored separately. Mapped Argo monthly estimates are not identical temporal averages.",
                    },
                ),
                out / f"{label}_common_grid.nc",
            )
        del full, common
    # Earlier full-trajectory physical ledgers are read by reference, not rerun.
    for phase in ["B0", "B1"]:
        paths = {
            h: [
                str((root / B_REFERENCE / phase / h / str(m)).relative_to(root))
                for m in MONTHS[1:]
            ]
            for h in ["north", "south"]
        }
        ledgers[phase] = physical_ledgers(root, paths)
    stats, eofs, projected, similarity, sensitivity, pairs, maps, pattern = (
        {},
        {},
        {},
        {},
        {},
        {},
        {},
        {},
    )
    for name, x in records.items():
        (
            stats[name],
            eofs[name],
            projected[name],
            similarity[name],
            sensitivity[name],
        ) = {}, {}, {}, {}, {}
        maps[name + "_local_variance_K2"] = (("cell",), np.var(x, 0))
        for group, u in groups.items():
            if not u.any():
                continue
            row = stat.amplitude(x[:, u], area[u])["summary"]
            row["RMS_local_variability_K"] = float(
                np.sqrt(row["area_mean_local_variance_K2"])
            )
            stats[name][group] = row
            sensitivity[name][group] = {
                "calendar_removed": small_metrics(x[:, u], area[u], MONTHS[1:], True),
                "first_year_excluded": small_metrics(x[12:, u], area[u], MONTHS[13:]),
                "first_year_excluded_calendar_removed": small_metrics(
                    x[12:, u], area[u], MONTHS[13:], True
                ),
            }
            if group in REGION_NAMES:
                e = stat.eof(x[:, u], area[u])
                eofs[name][group] = {
                    k: e[k] for k in ["eigenvalues", "fractions", "rank"]
                }
                basis = saved_basis(
                    root / O02, "primary", group, "observed_basis", cells[u]
                )
                projection = stat.project(x[:, u], basis, area[u])
                projection.pop("scores_K")
                projected[name][group] = projection
                ob = saved_basis(root / O02, "primary", group, "Argo_A", cells[u])
                similarity[name][group] = stat.eof_similarity(e, ob, area[u])
        pairs[name] = coherence(root, x, area, groups)
        c = stat.variance_comparison(np.var(x, 0), np.var(observed, 0), area)
        c.pop("local_ratio")
        pattern[name] = c
    geography = {}
    observed_var = np.var(observed, 0)
    for d, b in [("D0", "B0"), ("D1", "B1")]:
        vd, vb = np.var(records[d], 0), np.var(records[b], 0)
        maps[d + "_minus_" + b + "_variance_K2"] = (("cell",), vd - vb)
        geography[d + " vs " + b] = {
            group: {
                "fraction_area_variance_increased": float(
                    np.average((vd > vb)[u], weights=area[u])
                ),
                "fraction_area_variance_closer_to_Argo_A": float(
                    np.average(
                        (abs(vd - observed_var) < abs(vb - observed_var))[u],
                        weights=area[u],
                    )
                ),
                "area_mean_variance_change_K2": float(
                    np.average((vd - vb)[u], weights=area[u])
                ),
            }
            for group, u in groups.items()
            if u.any()
        }
    # Verify unchanged contemporaneous reference statistics directly.
    original = read(root / B_REFERENCE / "response/statistics.json")
    for name in ["Argo_A", "B0", "B1"]:
        for group in groups:
            if group in original[name]:
                np.testing.assert_allclose(
                    stats[name][group]["area_mean_local_variance_K2"],
                    original[name][group]["area_mean_local_variance_K2"],
                    atol=2e-15,
                    rtol=2e-13,
                )
    factorial = {}
    ratios = {}
    for group in stats["D0"]:
        factorial[group] = {
            metric: contrasts(
                *(stats[n][group][metric] for n in ["B0", "B1", "D0", "D1"])
            )
            for metric in [
                "area_mean_local_variance_K2",
                "area_mean_local_std_K",
                "RMS_local_variability_K",
                "regional_mean_temporal_variance_K2",
            ]
        }
        factorial[group]["local_ACF"] = contrasts(
            *(
                np.array(stats[n][group]["area_mean_local_acf"])
                for n in ["B0", "B1", "D0", "D1"]
            )
        )
        factorial[group]["regional_ACF"] = contrasts(
            *(
                np.array(stats[n][group]["regional_acf"])
                for n in ["B0", "B1", "D0", "D1"]
            )
        )
        ratios[group] = {
            n: {
                metric: stats[n][group][metric] / stats["Argo_A"][group][metric]
                for metric in [
                    "area_mean_local_variance_K2",
                    "area_mean_local_std_K",
                    "RMS_local_variability_K",
                    "regional_mean_temporal_variance_K2",
                ]
            }
            for n in records
        }
        if group in REGION_NAMES:
            factorial[group]["EOF_eigenvalues_K2"] = contrasts(
                *(
                    np.array(eofs[n][group]["eigenvalues"][:5])
                    for n in ["B0", "B1", "D0", "D1"]
                )
            )
            factorial[group]["EOF_fractions"] = contrasts(
                *(
                    np.array(eofs[n][group]["fractions"][:5])
                    for n in ["B0", "B1", "D0", "D1"]
                )
            )
            factorial[group]["observed_basis_projected_variance_K2"] = contrasts(
                *(
                    np.sum(projected[n][group]["variance_K2"])
                    for n in ["B0", "B1", "D0", "D1"]
                )
            )
            for n in records:
                ratios[group][n]["EOF1_energy"] = (
                    eofs[n][group]["eigenvalues"][0]
                    / eofs["Argo_A"][group]["eigenvalues"][0]
                )
                ratios[group][n]["observed_basis_projected_variance"] = np.sum(
                    projected[n][group]["variance_K2"]
                ) / np.sum(projected["Argo_A"][group]["variance_K2"])
        for metric in ["minimum_K", "maximum_K", "mean_K"]:
            factorial[group]["distribution_" + metric] = contrasts(
                *(
                    stats[n][group]["raw_distribution"][metric]
                    for n in ["B0", "B1", "D0", "D1"]
                )
            )
    factorial["variance_pattern_correlation"] = contrasts(
        *(pattern[n]["variance_pattern_correlation"] for n in ["B0", "B1", "D0", "D1"])
    )
    factorial["native_roughness"] = {
        metric: contrasts(*(grids[n][metric] for n in ["B0", "B1", "D0", "D1"]))
        for metric in ["raw_RMS_K", "centred_RMS_K", "mean_temporal_correlation"]
    }
    factorial["physical_budget_J"] = {
        key: contrasts(
            *(
                ledgers[n]["signed_heat_budgets_J"].get(key, 0.0)
                for n in ["B0", "B1", "D0", "D1"]
            )
        )
        for key in ledgers["D1"]["signed_heat_budgets_J"]
    }
    factorial["quadratic_common_zero_area_Global_K2"] = {
        key: contrasts(
            *(
                budgets[n]["cumulative_K2"]["common / zero / area / Global"][key]
                for n in ["B0", "B1", "D0", "D1"]
            )
        )
        for key in budgets["D1"]["cumulative_K2"]["common / zero / area / Global"]
    }
    spatial_contrasts = {}
    for key in pairs["D0"]:
        spatial_contrasts[key] = {}
        for direction in ["all", "zonal", "meridional"]:
            spatial_contrasts[key][direction] = []
            for i, binrow in enumerate(pairs["D0"][key][direction]):
                values = [
                    pairs[n][key][direction][i]["correlation"]
                    for n in ["B0", "B1", "D0", "D1"]
                ]
                spatial_contrasts[key][direction].append(
                    {
                        "low_km": binrow["low_km"],
                        "high_km": binrow["high_km"],
                        "contrasts": contrasts(*values)
                        if all(v is not None for v in values)
                        else None,
                    }
                )
    with xr.open_dataset(root / O02 / "common_grid_model.nc") as d:
        coordinates = {
            "cell": cells,
            "latitude": ("cell", d.latitude.values),
            "longitude": ("cell", d.longitude.values),
        }
    write_dataset(xr.Dataset(maps, coords=coordinates), out / "comparison_maps.nc")
    for name, value in [
        ("statistics", stats),
        ("EOFs", eofs),
        ("observed_basis_projections", projected),
        ("EOF_subspace_similarity", similarity),
        ("sensitivities", sensitivity),
        ("spatial_coherence", pairs),
        ("variance_pattern_comparisons", pattern),
        ("quadratic_budgets", budgets),
        ("integrated_physical_ledgers", ledgers),
        ("grid_diagnostics", grids),
        ("factorial_contrasts", factorial),
        ("spatial_factorial_contrasts", spatial_contrasts),
        ("ratios_to_Argo_A", ratios),
        ("geographical_response", geography),
    ]:
        save(out / (name + ".json"), value)
    save(
        base / "analysis_complete.json",
        {
            "complete": True,
            "seconds": perf_counter() - started,
            "same_B_reference_statistics_verified": True,
            "primary_support": len(cells),
            "interpretation": "Finite experimental contrasts, including changed boundary control; not unique additive causal variance decomposition. Source is raw turbulent exchange, with unresolved overlap with explicit damping.",
        },
    )
    return read(base / "analysis_complete.json")


def audit(root):
    out = root / DESTINATION
    if (out / "scientific_verification.json").exists():
        raise FileExistsError("Use read-only verify")
    archive(root, "scientific_audit")
    geom, _ = geometry(root)
    definition = read(out / "definition.json")
    source_path = root / B_REFERENCE / "model_grid_subsurface_source.nc"
    assert (
        checksum(source_path)
        == definition["B1_source_sha256"]
        == read(out / "source_verification.json")["B1_source_sha256"]
    )
    with xr.open_dataset(source_path) as d:
        m = d.incoming_anomaly_transport.values
    cases = []
    max_closure = max_increment = max_energy = 0.0
    archives = [read(p) for p in (out / "execution_sources").glob("*/manifest.json")]
    indices = read(out / "monthly_state_index.json")
    for h, off in [("north", 0), ("south", 101520)]:
        raw = provider(root, h)
        active = geom["active"][off : off + 101520].reshape(141, 720)
        area = geom["area"][off : off + 101520].reshape(141, 720)
        depth = geom["depth"][off : off + 101520].reshape(141, 720)
        latitude = geom["lat"][off : off + 101520].reshape(141, 720)[:, 0]
        with xr.open_dataset(out / f"initial_{h}.nc") as d:
            np.testing.assert_array_equal(d.temperature_anomaly.values[active], 0)
        for phase in ["control", "D0", "D1"]:
            assert len(indices[f"{phase}_{h}"]) == 61
            previous = np.where(active, 0.0, np.nan)
            for index in range(1, 61):
                folder = out / phase / h / str(MONTHS[index])
                execution = read(folder / "execution.json")
                assert (
                    execution["month"] == str(MONTHS[index])
                    and execution["index"] == index
                )
                assert execution["configuration_sha256"] == checksum(root / CONFIG)
                assert (
                    execution["geometry_identity"] == definition["geometry_identity"][h]
                )
                assert execution["forcing_identity"] == raw.identity
                assert execution["days"] == 0.5 and execution["control"] == (
                    phase == "control"
                )
                assert any(
                    all(a.get(k) == v for k, v in execution["code_sha256"].items())
                    for a in archives
                )
                r = case_summary(folder)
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
                    components = [*PROCESSES] + (
                        [] if phase == "control" else [SOURCE_NAME]
                    )
                    residual = (
                        final
                        - previous
                        - days
                        * (
                            sum(d[k].values for k in components)
                            + d.numerical_residual.values
                        )
                    )
                    max_closure = max(max_closure, float(abs(residual[active]).max()))
                    assert max_closure < 3e-13
                    fluxes = list(raw(index))
                    names = ["atmospheric_heating", "ekman_heating"]
                    energy_names = ["atmospheric_forcing_J", "ekman_mean_gradient_J"]
                    if phase != "control":
                        source = (
                            m[index - 1, off : off + 101520].reshape(141, 720)
                            if phase == "D1"
                            else np.zeros((141, 720))
                        )
                        fluxes.append(
                            np.where(active, 1025 * 3990 * source / area, np.nan)
                        )
                        names.append(SOURCE_NAME)
                        energy_names.append(SOURCE_NAME + "_J")
                    for flux, name, energy_name in zip(fluxes, names, energy_names):
                        expected = shared_polar_tendency(
                            flux * 86400 / (1025 * 3990 * depth), area, depth, latitude
                        )
                        error = float(
                            abs(d[name].values[active] - expected[active]).max()
                        )
                        max_increment = max(max_increment, error)
                        np.testing.assert_allclose(
                            d[name].values[active],
                            expected[active],
                            atol=3e-14,
                            rtol=2e-12,
                        )
                        energy = days * 86400 * np.sum(flux[active] * area[active])
                        scale = days * 86400 * np.sum(abs(flux[active]) * area[active])
                        relative = abs(r["budget"][energy_name] - energy) / max(
                            float(scale), 1.0
                        )
                        max_energy = max(max_energy, relative)
                        assert relative < 1e-12
                    previous = final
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
    gate = read(out / "numerical_acceptance.json")
    assert gate["all_passed"] and len(gate["checks"]) == 8
    for name, row in gate["checks"].items():
        assert (
            row["passed"]
            and row["largest"]["rms_K"] <= 0.005
            and row["largest"]["p99_K"] <= 0.01
            and row["largest"]["maximum_K"] <= 0.05
        )
        report = read(out / (name + ".json"))
        assert report["all_passed"] and not report["failures"]
        count = 58 if name.endswith("_1") else 56
        assert {v["time_seconds"] for v in report["rows"]} == {
            i * 43200.0 for i in range(1, count + 1)
        }
        for side in ["left", "right"]:
            assert (
                checksum(root / report[side] / "states.nc") == report[side + "_sha256"]
            )
    save(
        out / "scientific_verification.json",
        {
            "passed": True,
            "accepted_monthly_cases": len(cases),
            "all_eight_accuracy_comparisons_pass": True,
            "maximum_source_increment_error_K_day": max_increment,
            "maximum_state_update_identity_error_K": max_closure,
            "maximum_independent_source_energy_relative_error": max_energy,
            "B1_D1_identical_authoritative_source": True,
            "cases": cases,
        },
    )
    return {
        "passed": True,
        "cases": len(cases),
        "maximum_source_error_K_day": max_increment,
        "maximum_state_identity_error_K": max_closure,
        "maximum_source_energy_relative_error": max_energy,
    }


def figures(root):
    import matplotlib

    matplotlib.use("Agg")
    import matplotlib.pyplot as plt

    base = root / DESTINATION
    if (base / "figure_1.png").exists():
        raise FileExistsError("Retain completed figures")
    source = read(base / "forcing_diagnostics.json")
    fig, axes = plt.subplots(1, 2, figsize=(12, 4))
    reps = ["target", "reconstructed", "residual"]
    for rep in reps:
        axes[0].plot(
            np.arange(3),
            [
                source["representations"][f"{rep} / {c}"]["regions"]["Global"][
                    "area_mean_local_variance_K2"
                ]
                for c in ["turbulent", "Ekman", "combined"]
            ],
            "o-",
            label=rep,
        )
        rows = source["representations"][f"{rep} / combined"]["coherence"][
            "North Atlantic / primary"
        ]["all"]
        axes[1].plot(
            [(r["low_km"] + r["high_km"]) / 2 for r in rows],
            [r["correlation"] for r in rows],
            "o-",
            label=rep,
        )
    axes[0].set(
        xticks=np.arange(3),
        xticklabels=["Turbulent", "Ekman", "Combined"],
        ylabel="Area-mean local variance, K²/day²",
        title="Contemporary forcing:2008–2013",
    )
    axes[1].set(
        xlabel="Pair distance, km",
        ylabel="Correlation",
        title="North Atlantic combined tendency",
    )
    for ax in axes:
        ax.legend()
    fig.tight_layout()
    for ext in ["png", "pdf"]:
        fig.savefig(base / f"figure_1.{ext}", dpi=150)
    plt.close(fig)
    out = base / "response"
    s, e, q = [
        read(out / (n + ".json")) for n in ["statistics", "EOFs", "quadratic_budgets"]
    ]
    names = ["B0", "B1", "D0", "D1", "Argo_A"]
    fig, axes = plt.subplots(1, 3, figsize=(15, 4))
    for name in names:
        axes[0].plot(
            np.arange(3),
            [
                s[name][h]["area_mean_local_variance_K2"]
                for h in ["H_lt50", "H_50_150", "H_ge150"]
            ],
            "o-",
            label=name,
        )
        axes[1].plot(
            np.arange(1, 13), s[name]["Global"]["area_mean_local_acf"], "o-", label=name
        )
        rows = read(out / "spatial_coherence.json")[name]["North Atlantic / primary"][
            "all"
        ]
        axes[2].plot(
            [(r["low_km"] + r["high_km"]) / 2 for r in rows],
            [r["correlation"] for r in rows],
            "o-",
            label=name,
        )
    axes[0].set(
        xticks=np.arange(3),
        xticklabels=["H<50m", "50–150m", "H≥150m"],
        ylabel="Local temperature variance, K²",
        title="Fixed-layer amplitude",
    )
    axes[1].set(
        xlabel="Lag, months",
        ylabel="Mean local correlation",
        title="Temporal persistence",
    )
    axes[2].set(
        xlabel="Pair distance, km",
        ylabel="Correlation",
        title="North Atlantic spatial structure",
    )
    for ax in axes:
        ax.legend(fontsize=7)
    fig.tight_layout()
    for ext in ["png", "pdf"]:
        fig.savefig(base / f"figure_2.{ext}", dpi=150)
    plt.close(fig)
    fig, axes = plt.subplots(1, 3, figsize=(15, 4))
    key = "common / zero / area / Global"
    processes = list(q["D1"]["cumulative_K2"][key])
    x = np.arange(len(processes))
    for j, name in enumerate(names[:-1]):
        axes[0].bar(
            x + j * 0.18,
            [q[name]["cumulative_K2"][key][p] for p in processes],
            width=0.18,
            label=name,
        )
        axes[1].plot(
            np.arange(1, 6), e[name]["Global"]["fractions"][:5], "o-", label=name
        )
    axes[0].set(
        xticks=x + 0.27,
        xticklabels=processes,
        ylabel="Cumulative endpoint allocation, K²",
        title="Actual integrated process budgets",
    )
    axes[0].tick_params(axis="x", rotation=75, labelsize=6)
    axes[1].plot(
        np.arange(1, 6), e["Argo_A"]["Global"]["fractions"][:5], "o-", label="Argo_A"
    )
    axes[1].set(
        xlabel="EOF mode",
        ylabel="Explained variance fraction",
        title="EOF concentration",
    )
    f = read(out / "factorial_contrasts.json")
    for contrast in [
        "atmosphere_without_subsurface",
        "atmosphere_with_subsurface",
        "interaction",
    ]:
        axes[2].plot(
            np.arange(3),
            [
                f[h]["area_mean_local_variance_K2"][contrast]
                for h in ["H_lt50", "H_50_150", "H_ge150"]
            ],
            "o-",
            label=contrast,
        )
    axes[2].axhline(0, color="black", linewidth=0.5)
    axes[2].set(
        xticks=np.arange(3),
        xticklabels=["H<50m", "50–150m", "H≥150m"],
        ylabel="Finite variance contrast, K²",
        title="Depth-dependent effects",
    )
    for ax in axes:
        ax.legend(fontsize=6)
    fig.tight_layout()
    for ext in ["png", "pdf"]:
        fig.savefig(base / f"figure_3.{ext}", dpi=150)
    plt.close(fig)
    return {"figure_families": 3}


def finalize(root):
    out = root / DESTINATION
    if (out / "integrity.json").exists():
        raise FileExistsError("Use read-only verification")
    assert (
        read(out / "scientific_verification.json")["passed"]
        and read(out / "software_verification.json")["passed"]
        and read(out / "analysis_complete.json")["complete"]
    )
    assert (root / REPORT).exists()
    archive(root, "publication")
    with (out / "publication_report.md").open("x") as f:
        f.write((root / REPORT).read_text())
    save(
        out / "acceptance.json",
        {
            "accepted_controlled_sensitivity": True,
            "new_full_trajectories": ["D0", "D1"],
            "fresh_control": True,
            "existing_B0_B1_not_rerun": True,
            "no_default_promotion": True,
            "stochastic_generation_started": False,
            "decision": read(out / "scientific_decision.json"),
        },
    )
    size = sum(p.stat().st_size for p in out.rglob("*") if p.is_file())
    assert size < config(root)["output"]["maximum_incremental_bytes"]
    save(
        out / "integrity.json",
        {
            str(p.relative_to(root)): checksum(p)
            for p in out.rglob("*")
            if p.is_file() and p.name != ".DS_Store"
        }
        | {p: checksum(root / p) for p in [*SOURCES, REPORT]},
    )
    return {"sealed": True, "bytes_before_seal": size}


def verify(root):
    out = root / DESTINATION
    verify_records(root, read(out / "preservation_before.json"))
    verify_records(root, read(out / "integrity.json"))
    verify_records(root, read(out / "forcing_inputs.json"))
    verify_records(root, read(out / "external_inputs.json"))
    for path in (out / "execution_sources").glob("*/manifest.json"):
        verify_records(path.parent, read(path))
    before = read(out / "preflight.json")
    other = root.parent / "globetest"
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
    assert read(out / "scientific_verification.json")["passed"]
    return {
        "verified": True,
        "accepted_prior_chain_receipt": before["prior_readonly_verification"],
        "prior_policy": "Reuse accepted prior operator verification; freshly hash every inherited source/product record in the flattened chain. Do not rerun prior scientific analyses.",
        "preserved_records": len(read(out / "preservation_before.json")),
        "sealed_records": len(read(out / "integrity.json")),
        "globetest_unchanged": True,
        "incremental_bytes": sum(
            p.stat().st_size for p in out.rglob("*") if p.is_file()
        ),
    }
