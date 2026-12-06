"""V04-F common-support response, finite contrasts and physical ledgers."""

from time import perf_counter

import numpy as np
import xarray as xr

from ssta_model.analysis import variability as stat
from ssta_model.analysis.expanded_annual_response import saved_basis
from ssta_model.analysis.forcing_representation import band_masks, monthly_spectra
from ssta_model.analysis.forcing_representation_diagnostics import average
from ssta_model.analysis.historical_transport import REGION_NAMES
from ssta_model.analysis.prescribed_subsurface_response import quadratic
from ssta_model.analysis.subsurface_anomaly import covariance
from ssta_model.analysis.unreconstructed_response import (
    coherence,
    common_geometry,
    load_states,
    physical_ledgers,
)
from ssta_model.analysis.zero_diffusion_response import grid_diagnostics
from ssta_model.argo_observations import write_dataset
from ssta_model.atmospheric_forcing_characterization import read, save
from ssta_model.f72_historical_forcing import (
    B_REFERENCE,
    D_REFERENCE,
    DESTINATION,
    MONTHS,
    archive,
    provider,
)
from ssta_model.statistical_evaluation import small_metrics
from ssta_model.subsurface_anomaly_diagnosis import O02, OBSERVATIONS


def response_identity(reference, delta, area, groups):
    result = {}
    for group, u in groups.items():
        if not u.any():
            continue
        a = area[u] / area[u].sum()
        x, v = reference[:, u], delta[:, u]
        vx, vv, cv = [
            float(z @ a) for z in [np.var(x, 0), np.var(v, 0), covariance(x, v)]
        ]
        total = float(np.var(x + v, 0) @ a)
        np.testing.assert_allclose(total, vx + vv + 2 * cv, atol=1e-14, rtol=3e-12)
        result[group] = {
            "reference_variance_K2": vx,
            "increment_variance_K2": vv,
            "twice_signed_covariance_K2": 2 * cv,
            "resulting_variance_K2": total,
            "RMS_increment_K": float(np.sqrt(np.mean(v * v, 0) @ a)),
            "signed_increment_mean_K": float(np.mean(v, 0) @ a),
            "regional_increment_variance_K2": float(np.var(v @ a)),
            "local_increment_ACF": [average(r, area[u]) for r in stat.acf(v)[0]],
            "regional_increment_ACF": stat.acf(v @ a)[0][:, 0],
        }
    return result


def analyze(root):
    started = perf_counter()
    base = root / DESTINATION
    assert read(base / "production_runtime.json")["complete"]
    assert read(base / "numerical_acceptance.json")["all_passed"]
    out = base / "response"
    if out.exists():
        raise FileExistsError("Preserve completed or partial response analysis")
    out.mkdir()
    archive(root, "analysis")
    geom, cells, area, groups, weights, op = common_geometry(root)
    with xr.open_dataset(root / OBSERVATIONS) as d:
        ii = stat.calendar_window(d.time.values.astype("datetime64[M]"), "2008-02", 60)
        observed = d.theta_prime_candidate.values.reshape(180, -1)[ii][:, cells]
    records = {"Argo_A": observed}
    for name, source in [
        ("B0", B_REFERENCE),
        ("D0", D_REFERENCE),
        ("D_control", D_REFERENCE),
    ]:
        with xr.open_dataset(
            root / source / "response" / f"{name}_common_grid.nc"
        ) as d:
            np.testing.assert_array_equal(d.cell.values, cells)
            records[name] = d.temperature_anomaly.values
    old = root / D_REFERENCE / "response"
    (
        stats,
        eofs,
        projected,
        similarity,
        sensitivity,
        pairs,
        pattern,
        grids,
        budgets,
        ledgers,
    ) = [dict() for _ in range(10)]
    products = [
        (stats, "statistics"),
        (eofs, "EOFs"),
        (projected, "observed_basis_projections"),
        (similarity, "EOF_subspace_similarity"),
        (sensitivity, "sensitivities"),
        (pairs, "spatial_coherence"),
        (pattern, "variance_pattern_comparisons"),
        (grids, "grid_diagnostics"),
        (budgets, "quadratic_budgets"),
        (ledgers, "integrated_physical_ledgers"),
    ]
    for target, stem in products:
        saved = read(old / (stem + ".json"))
        for name in ["Argo_A", "B0", "D0", "B_control", "D_control"]:
            if name in saved:
                target[name] = saved[name]
    for label, source, phase in [
        ("B_control", B_REFERENCE, "control"),
        ("F_control", DESTINATION, "control"),
        ("F0", DESTINATION, "F0"),
    ]:
        full, paths = load_states(root, source, phase, geom)
        common = stat.aggregate_model(weights, full, geom["active"])
        records[label] = common[1:]
        if source == DESTINATION:
            ledgers[label] = physical_ledgers(root, paths)
            write_dataset(
                xr.Dataset(
                    {"temperature_anomaly": (("time", "cell"), common[1:])},
                    coords={
                        "time": (MONTHS[1:] + 1).astype("datetime64[ns]"),
                        "cell": cells,
                    },
                    attrs={
                        "units": "K",
                        "meaning": "Month-end states, not mapped monthly Argo estimates",
                    },
                ),
                out / f"{label}_common_grid.nc",
            )
            grids[label] = grid_diagnostics(full[1:], geom, [(141, 720)] * 2)
        if phase == "F0":
            budgets[label] = quadratic(
                root, label, full, common, paths, weights, geom, area, groups, observed
            )
            np.testing.assert_array_equal(full[0, geom["active"]], 0)
            active_ids = np.flatnonzero(geom["active"])
            v = full[1:, active_ids]
            grids[label]["monthly_native_minimum_K"] = v.min(1)
            grids[label]["monthly_native_maximum_K"] = v.max(1)
            grids[label]["native_extrema"] = {}
            for key, reducer in [("minimum", np.argmin), ("maximum", np.argmax)]:
                t, j = np.unravel_index(reducer(v), v.shape)
                cell = active_ids[j]
                grids[label]["native_extrema"][key] = {
                    "K": float(v[t, j]),
                    "month": str(MONTHS[t + 1]),
                    "latitude": float(geom["lat"][cell]),
                    "longitude": float(geom["lon"][cell]),
                    "H_m": float(geom["depth"][cell]),
                }
        del full, common
    # Evaluate only new records; prior B/D/Argo metrics remain references.
    for name in ["F0", "F_control"]:
        x = records[name]
        (
            stats[name],
            eofs[name],
            projected[name],
            similarity[name],
            sensitivity[name],
        ) = [dict() for _ in range(5)]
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
        pattern[name] = stat.variance_comparison(
            np.var(x, 0), np.var(observed, 0), area
        )
        pattern[name].pop("local_ratio")
    # Preserve actual finite fields and signed covariance identities, not superposition.
    deltas = {
        "F0_minus_B0": records["F0"] - records["B0"],
        "D0_minus_B0": records["D0"] - records["B0"],
        "D0_minus_F0": records["D0"] - records["F0"],
    }
    identities = {
        key: response_identity(
            records["F0" if key == "D0_minus_F0" else "B0"], delta, area, groups
        )
        for key, delta in deltas.items()
    }
    delta_stats, delta_pairs = {}, {}
    maps = {
        name + "_local_variance_K2": (("cell",), np.var(x, 0))
        for name, x in records.items()
    }
    for name, x in deltas.items():
        delta_stats[name] = {
            g: stat.amplitude(x[:, u], area[u])["summary"]
            for g, u in groups.items()
            if u.any()
        }
        delta_pairs[name] = coherence(root, x, area, groups)
        maps[name + "_mean_K"] = (("cell",), x.mean(0))
        maps[name + "_variance_K2"] = (("cell",), x.var(0))
    write_dataset(
        xr.Dataset(
            {k: (("time", "cell"), v) for k, v in deltas.items()},
            coords={"time": (MONTHS[1:] + 1).astype("datetime64[ns]"), "cell": cells},
            attrs={
                "units": "K",
                "qualification": "Finite contrasts; nonlinear limiter, no superposition assumed",
            },
        ),
        out / "finite_response_fields.nc",
    )
    write_dataset(xr.Dataset(maps, coords={"cell": cells}), out / "comparison_maps.nc")
    ratios, recovered, geography = {}, {}, {}
    metrics = [
        "area_mean_local_variance_K2",
        "area_mean_local_std_K",
        "RMS_local_variability_K",
        "regional_mean_temporal_variance_K2",
    ]
    for group in stats["F0"]:
        ratios[group] = {
            name: {
                k: stats[name][group][k] / stats["Argo_A"][group][k] for k in metrics
            }
            for name in stats
            if group in stats[name]
        }
        vb, vf, vd = [stats[n][group][metrics[0]] for n in ["B0", "F0", "D0"]]
        recovered[group] = {
            "B0_K2": vb,
            "F0_K2": vf,
            "D0_K2": vd,
            "D0_minus_B0_K2": vd - vb,
            "F0_minus_B0_K2": vf - vb,
            "fraction_D0_minus_B0_recovered": (vf - vb) / (vd - vb)
            if vd != vb
            else None,
            "qualification": "Descriptive finite ratio; small denominator can be unstable; D0 not an upper bound",
        }
        if group in REGION_NAMES:
            for name in ratios[group]:
                ratios[group][name]["EOF1_energy"] = (
                    eofs[name][group]["eigenvalues"][0]
                    / eofs["Argo_A"][group]["eigenvalues"][0]
                )
                ratios[group][name]["observed_basis_projected_variance"] = np.sum(
                    projected[name][group]["variance_K2"]
                ) / np.sum(projected["Argo_A"][group]["variance_K2"])
        u = groups[group]
        vf_map, vb_map, vo_map = [np.var(records[n], 0) for n in ["F0", "B0", "Argo_A"]]
        geography[group] = {
            "area_fraction_variance_increases": float(
                np.average((vf_map > vb_map)[u], weights=area[u])
            ),
            "area_fraction_variance_closer_to_Argo": float(
                np.average(
                    (abs(vf_map - vo_map) < abs(vb_map - vo_map))[u], weights=area[u]
                )
            ),
        }
    # Pair bins conditioned on the original effective-H bins, without resampling.
    depth_coherence = {}
    for basin in REGION_NAMES[3:]:
        with np.load(root / O02 / f"pairs_{basin.replace(' ', '_')}.npz") as d:
            pair = d["pairs"]
            for group in ["H_lt50", "H_50_150", "H_ge150"]:
                good = groups[group][pair].all(1)
                depth_coherence[basin + " / " + group] = {
                    name: stat.coherence(
                        x,
                        area,
                        pair[good],
                        d["distance_km"][good],
                        d["direction"][good],
                        d["bin_edges_km"],
                    )
                    for name, x in records.items()
                    if name in ["B0", "F0", "D0", "Argo_A"]
                }
    spectra = {}
    for name, x in {**records, **deltas}.items():
        f, psd, fft, mult = monthly_spectra(np.stack([x, np.zeros_like(x)]))
        spectra[name] = {}
        for group, u in groups.items():
            if not u.any():
                continue
            a = area[u] / area[u].sum()
            local = psd[0, :, u].T @ a
            regional = abs(fft[0, :, u].T @ a) ** 2 * mult
            spectra[name][group] = {
                "frequency_cycles_year": f,
                "local_PSD_K2_per_cycles_year": local,
                "regional_PSD_K2_per_cycles_year": regional,
                "bands": {
                    band: {
                        "bins": int(use.sum()),
                        "local_variance_K2": float(local[use].sum() * 12 / 60)
                        if use.any()
                        else None,
                    }
                    for band, use in band_masks(f).items()
                },
                "qualification": "Five years cannot resolve >7yr variability; no long-period ocean validation",
            }
    # Signed physical process heat on the original common footprint volumes.
    # These are J, distinct from area-normalized quadratic K² allocations.
    from ssta_model.fixed_layer_baseline import PROCESSES
    from ssta_model.prescribed_subsurface_experiment import SOURCE_NAME

    process_heat = {}
    group_volumes = {
        g: np.asarray(weights[u].sum(0)).ravel() for g, u in groups.items() if u.any()
    }
    names = [*PROCESSES, SOURCE_NAME, "numerical_residual"]
    for label, source, phase in [
        ("B0", B_REFERENCE, "B0"),
        ("D0", D_REFERENCE, "D0"),
        ("F0", DESTINATION, "F0"),
        ("B_control", B_REFERENCE, "control"),
        ("D_control", D_REFERENCE, "control"),
        ("F_control", DESTINATION, "control"),
    ]:
        totals = {g: {k: 0.0 for k in names} for g in group_volumes}
        monthly = []
        for month in MONTHS[1:]:
            days = float(
                ((month + 1).astype("datetime64[D]") - month.astype("datetime64[D]"))
                / np.timedelta64(1, "D")
            )
            row = {g: {k: 0.0 for k in names} for g in group_volumes}
            for h, off in [("north", 0), ("south", 101520)]:
                with xr.open_dataset(
                    root / source / phase / h / str(month) / "tendencies.nc"
                ) as d:
                    for name in names:
                        if name not in d:
                            assert name == SOURCE_NAME and phase == "control"
                            continue
                        inc = np.nan_to_num(d[name].values.ravel(), nan=0.0) * days
                        for g, volume in group_volumes.items():
                            value = float(
                                1025 * 3990 * np.dot(inc, volume[off : off + 101520])
                            )
                            row[g][name] += value
                            totals[g][name] += value
            monthly.append({"month": str(month), "physical_process_heat_J": row})
        process_heat[label] = {
            "cumulative_J": totals,
            "monthly": monthly,
            "qualification": "Signed actual increments on common footprint overlap volumes; H bins use original footprint-effective H. Not full-native heat content or quadratic variance. Advection includes local redistribution/divergence, not uniquely artificial boundary exchange.",
        }
    save(out / "common_volume_physical_process_heat.json", process_heat)

    # Source covariance computed through the same volume observation operator.
    from ssta_model.prescribed_subsurface_experiment import provider as annual_provider
    from ssta_model.unreconstructed_atmospheric_forcing import provider as raw_provider

    forcing = {name: np.zeros((2, 60, len(area))) for name in ["B0", "F0", "D0"]}
    for h, off in [("north", 0), ("south", 101520)]:
        ids = np.flatnonzero(geom["active"][off : off + 101520])
        for name, p in [
            ("B0", annual_provider(root, h)),
            ("F0", provider(root, h, geom)),
            ("D0", raw_provider(root, h)),
        ]:
            for i in range(60):
                flux = np.stack([v.ravel()[ids] for v in p(i + 1)])
                tendency = flux * 86400 / (1025 * 3990 * geom["depth"][off + ids])
                # Annual/raw fields require the original shared-polar thermal representation.
                from ssta_model.analysis.forcing_characterization import (
                    shared_polar_tendency,
                )

                for c in range(2):
                    field = np.full((141, 720), np.nan)
                    field.ravel()[ids] = tendency[c]
                    field = shared_polar_tendency(
                        field,
                        geom["area"][off : off + 101520].reshape(141, 720),
                        geom["depth"][off : off + 101520].reshape(141, 720),
                        geom["lat"][off : off + 101520].reshape(141, 720)[:, 0],
                    )
                    forcing[name][c, i] += op[:, off + ids] @ field.ravel()[ids]
    forcing_moments, forcing_identities = {}, {}
    from ssta_model.analysis.forcing_representation_diagnostics import compact_stats

    for name, x in forcing.items():
        forcing_moments[name] = {
            label: compact_stats(x.sum(0) if c == 2 else x[c], area, groups)
            for c, label in enumerate(["turbulent", "Ekman", "combined"])
        }
    forcing_cross = {
        name: {
            group: float(
                np.average(covariance(x[0][:, u], x[1][:, u]), weights=area[u])
            )
            for group, u in groups.items()
            if u.any()
        }
        for name, x in forcing.items()
    }
    save(out / "forcing_turbulent_Ekman_covariance_K2_day2.json", forcing_cross)
    for name, ref in [
        ("F0_minus_B0", "B0"),
        ("D0_minus_B0", "B0"),
        ("D0_minus_F0", "F0"),
    ]:
        end = name.split("_minus_")[0]
        forcing_identities[name] = response_identity(
            forcing[ref].sum(0), forcing[end].sum(0) - forcing[ref].sum(0), area, groups
        )
    forcing_identities = {
        label: {
            group: {
                (
                    key[:-3] + "_K2_day2"
                    if key.endswith("_K2")
                    else key[:-2] + "_K_day"
                    if key.endswith("_K")
                    else key
                ): value
                for key, value in row.items()
            }
            for group, row in entry.items()
        }
        for label, entry in forcing_identities.items()
    }
    pattern_by_group = {
        name: {
            group: {
                k: v
                for k, v in stat.variance_comparison(
                    np.var(x[:, u], 0), np.var(observed[:, u], 0), area[u]
                ).items()
                if k != "local_ratio"
            }
            for group, u in groups.items()
            if u.any()
        }
        for name, x in records.items()
        if name in ["B0", "F0", "D0", "Argo_A"]
    }
    save(out / "variance_pattern_by_group.json", pattern_by_group)
    source_mean_check = read(base / "source_verification.json")[
        "reproduced_V04E_overlap"
    ]["combined"]["Global"]
    for key in ["area_mean_local_variance", "signed_mean"]:
        np.testing.assert_allclose(
            forcing_moments["F0"]["combined"]["Global"][key],
            source_mean_check[key],
            rtol=2e-11,
            atol=1e-16,
        )
    for target, stem in products:
        save(out / (stem + ".json"), target)
    for stem, data in [
        ("ratios_to_Argo_A", ratios),
        ("variance_gain_recovered", recovered),
        ("geographical_response", geography),
        ("finite_response_identities", identities),
        ("finite_response_statistics", delta_stats),
        ("finite_response_coherence", delta_pairs),
        ("depth_conditioned_coherence", depth_coherence),
        ("short_record_spectra", spectra),
        ("forcing_moments", forcing_moments),
        ("source_covariance_identities", forcing_identities),
    ]:
        save(out / (stem + ".json"), data)
    save(
        base / "analysis_complete.json",
        {
            "complete": True,
            "seconds": perf_counter() - started,
            "common_footprints": len(cells),
            "original_spatial_pairs": True,
            "prior_metrics_reused": True,
            "incremental_bytes": sum(
                p.stat().st_size for p in base.rglob("*") if p.is_file()
            ),
        },
    )
    return read(base / "analysis_complete.json")


def figures(root):
    import matplotlib

    matplotlib.use("Agg")
    import matplotlib.pyplot as plt

    out = root / DESTINATION / "response"
    dest = root / DESTINATION / "figures"
    dest.mkdir()
    stats = read(out / "statistics.json")
    eofs = read(out / "EOFs.json")
    pairs = read(out / "spatial_coherence.json")
    budgets = read(out / "quadratic_budgets.json")
    identity = read(out / "finite_response_identities.json")
    colors = {"B0": "#777777", "F0": "#d17b16", "D0": "#2475a9", "Argo_A": "#2a915c"}
    groups = ["Global", "H_lt50", "H_50_150", "H_ge150"]
    fig, layout = plt.subplots(2, 2, figsize=(12, 8.5))
    axes = layout[0]
    for j, name in enumerate(colors):
        axes[0].bar(
            np.arange(4) + (j - 1.5) * 0.19,
            [stats[name][g]["area_mean_local_variance_K2"] for g in groups],
            0.19,
            label=name,
            color=colors[name],
        )
        axes[1].plot(
            groups,
            [
                stats[name][g]["RMS_local_variability_K"]
                / stats["Argo_A"][g]["RMS_local_variability_K"]
                for g in groups
            ],
            "o-",
            label=name,
            color=colors[name],
        )
    axes[0].set_xticks(range(4), ["Common", "H<50m", "50–150m", "H≥150m"])
    axes[0].set_ylabel("Area-mean local temperature variance (K²)")
    axes[1].set_ylabel("RMS variability / Argo A")
    axes[1].axhline(1, color="black", lw=0.6)
    axes[0].legend()
    with xr.open_dataset(out / "comparison_maps.nc") as d:
        ratio = d.F0_local_variance_K2.values / d.Argo_A_local_variance_K2.values
        change = d.F0_local_variance_K2.values - d.B0_local_variance_K2.values
    with xr.open_dataset(root / O02 / "common_grid_model.nc") as d:
        lat, lon = d.latitude.values, d.longitude.values
    from matplotlib.colors import LogNorm, TwoSlopeNorm

    lon = (lon + 180) % 360 - 180
    positive = ratio > 0
    a = layout[1, 0].scatter(
        lon[positive],
        lat[positive],
        c=ratio[positive],
        s=2,
        cmap="viridis",
        norm=LogNorm(),
    )
    fig.colorbar(a, ax=layout[1, 0], label="F0 / Argo A local variance")
    b = layout[1, 1].scatter(
        lon, lat, c=change, s=2, cmap="RdBu_r", norm=TwoSlopeNorm(vcenter=0)
    )
    fig.colorbar(b, ax=layout[1, 1], label="F0 − B0 local variance (K²)")
    for ax in layout[1]:
        ax.set(
            xlabel="Longitude (degrees east)",
            ylabel="Latitude (degrees north)",
            xlim=(-180, 180),
            ylim=(-90, 90),
        )
    fig.suptitle("V04-F: temperature variance and fixed-layer depth")
    fig.tight_layout()
    for ext in ["png", "pdf"]:
        fig.savefig(dest / f"figure_1.{ext}", dpi=160)
    plt.close(fig)
    fig, axes = plt.subplots(1, 3, figsize=(15, 4.5))
    for name in colors:
        axes[0].plot(
            range(1, 13),
            stats[name]["Global"]["area_mean_local_acf"],
            label=name,
            color=colors[name],
        )
        row = pairs[name]["North Atlantic / primary"]["all"]
        axes[1].plot(
            [r["high_km"] for r in row],
            [r["correlation"] for r in row],
            "o-",
            color=colors[name],
        )
        axes[2].plot(
            range(1, 11),
            np.array(eofs[name]["Global"]["eigenvalues"][:10]),
            "o-",
            color=colors[name],
        )
    axes[0].set(xlabel="Lag (months)", ylabel="Mean local ACF")
    axes[0].legend()
    axes[1].set(
        xlabel="Pair-bin upper bound (km)",
        ylabel="North Atlantic correlation",
        xscale="log",
    )
    axes[2].set(xlabel="EOF rank", ylabel="Absolute EOF energy (K²)")
    fig.suptitle("V04-F: persistence, spatial coherence and absolute EOF energies")
    fig.tight_layout()
    for ext in ["png", "pdf"]:
        fig.savefig(dest / f"figure_2.{ext}", dpi=160)
    plt.close(fig)
    fig, axes = plt.subplots(1, 2, figsize=(13, 5))
    key = "common / zero / area / H_ge150"
    components = list(budgets["F0"]["cumulative_K2"][key])
    for j, name in enumerate(["B0", "F0", "D0"]):
        axes[0].barh(
            np.arange(len(components)) + (j - 1) * 0.23,
            [budgets[name]["cumulative_K2"][key][c] for c in components],
            0.23,
            label=name,
            color=colors[name],
        )
    axes[0].set_yticks(
        range(len(components)), [c.replace("_", " ") for c in components], fontsize=8
    )
    axes[0].set_xlabel("Deep-H cumulative endpoint quadratic allocation (K²)")
    axes[0].legend()
    labels = list(identity)
    for j, metric in enumerate(
        ["reference_variance_K2", "increment_variance_K2", "twice_signed_covariance_K2"]
    ):
        axes[1].bar(
            np.arange(3) + (j - 1) * 0.23,
            [identity[k]["H_ge150"][metric] for k in labels],
            0.23,
            label=metric.replace("_", " "),
        )
    axes[1].set_xticks(range(3), labels, rotation=12, fontsize=8)
    axes[1].set_ylabel("Deep-H exact variance identity terms (K²)")
    axes[1].legend(fontsize=7)
    fig.suptitle(
        "Actual increments and signed response covariance; not a causal time-mean variance budget"
    )
    fig.tight_layout()
    for ext in ["png", "pdf"]:
        fig.savefig(dest / f"figure_3.{ext}", dpi=160)
    plt.close(fig)
    return {"figure_families": 3}
