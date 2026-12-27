"""V04-J O02 response and actual signed process accounting, no integrations."""

import numpy as np
import xarray as xr

from ssta_model.analysis import variability as stat
from ssta_model.analysis.expanded_annual_response import saved_basis
from ssta_model.analysis.f72_response import response_identity
from ssta_model.analysis.historical_transport import REGION_NAMES
from ssta_model.analysis.prescribed_subsurface_response import quadratic
from ssta_model.analysis.unreconstructed_response import (
    coherence,
    common_geometry,
    load_states,
    physical_ledgers,
)
from ssta_model.analysis.zero_diffusion_response import grid_diagnostics
from ssta_model.argo_observations import write_dataset
from ssta_model.atmospheric_forcing_characterization import read, save
from ssta_model.complete_flux_replay import DROOT, OUT
from ssta_model.prescribed_subsurface_experiment import MONTHS
from ssta_model.statistical_evaluation import small_metrics


def analyze(root):
    out = root / OUT / "response"
    out.mkdir(exist_ok=False)
    assert read(root / OUT / "production_runtime.json")["complete"]
    assert read(root / OUT / "numerical_acceptance.json")["all_passed"]
    geom, cells, area, groups, W, R = common_geometry(root)
    with xr.open_dataset(
        root
        / "data/processed/argo_fixed_layer/potential_temperature/argo_fixed_layer_potential_temperature.nc"
    ) as d:
        idx = np.searchsorted(d.time.values.astype("datetime64[M]"), MONTHS[1:])
        observed = d.theta_prime_candidate.values.reshape(180, -1)[idx][:, cells]
    with xr.open_dataset(
        root
        / "runs/scientific_analysis/o02_statistical_evaluation/common_grid_model.nc"
    ) as common_grid:
        latitude = common_grid.latitude.values
        longitude = (common_grid.longitude.values + 180) % 360 - 180
    groups.update(
        {
            "Gulf_Stream": (latitude >= 30)
            & (latitude <= 40)
            & (longitude >= -80)
            & (longitude <= -60),
            "Extension": (latitude >= 35)
            & (latitude <= 45)
            & (longitude >= -60)
            & (longitude <= -40),
            "Kuroshio": (latitude >= 30)
            & (latitude <= 45)
            & (longitude >= 130)
            & (longitude <= 180),
            "Agulhas": (latitude >= -50)
            & (latitude <= -30)
            & (longitude >= 10)
            & (longitude <= 60),
        }
    )
    records = {"Argo_A": observed}
    stats = {}
    eofs = {}
    projections = {}
    similarity = {}
    sensitivities = {}
    pairs = {}
    patterns = {}
    native = {}
    budgets = {}
    ledgers = {}
    for case, base in [
        ("B0", "v04b_prescribed_subsurface"),
        ("B1", "v04b_prescribed_subsurface"),
        ("D0", "v04d_unreconstructed_atmospheric_forcing"),
        ("D1", "v04d_unreconstructed_atmospheric_forcing"),
        ("F0", "v04f_f72_historical_forcing"),
        ("B_control", "v04b_prescribed_subsurface"),
        ("D_control", "v04d_unreconstructed_atmospheric_forcing"),
        ("F_control", "v04f_f72_historical_forcing"),
    ]:
        path = (
            root
            / "runs/scientific_analysis"
            / base
            / "response"
            / f"{case}_common_grid.nc"
        )
        if path.exists():
            with xr.open_dataset(path) as d:
                np.testing.assert_array_equal(d.cell.values, cells)
                records[case] = d.temperature_anomaly.values
        else:
            phase = "control" if case.endswith("control") else case
            full, _ = load_states(root, "runs/scientific_analysis/" + base, phase, geom)
            records[case] = stat.aggregate_model(W, full, geom["active"])[1:]
    for case, phase in [("J_control", "control"), ("J1", "J1")]:
        full, paths = load_states(root, OUT, phase, geom)
        common = stat.aggregate_model(W, full, geom["active"])
        records[case] = common[1:]
        write_dataset(
            xr.Dataset(
                {"temperature_anomaly": (("time", "cell"), common[1:])},
                coords={
                    "time": (MONTHS[1:] + 1).astype("datetime64[ns]"),
                    "cell": cells,
                },
                attrs={
                    "units": "K",
                    "meaning": "Actual month-end model states, not Argo monthly means",
                },
            ),
            out / f"{case}_common_grid.nc",
        )
        native[case] = grid_diagnostics(full[1:], geom, [(141, 720)] * 2)
        ledgers[case] = physical_ledgers(root, paths)
        active = full[1:, geom["active"]]
        native[case]["minimum_K"] = float(active.min())
        native[case]["maximum_K"] = float(active.max())
        native[case]["monthly_signed_native_mean_K"] = np.average(
            active, axis=1, weights=geom["area"][geom["active"]]
        )
        if phase == "J1":
            budgets[case] = quadratic(
                root, case, full, common, paths, W, geom, area, groups, observed
            )
    for folder in [
        "v04b_prescribed_subsurface",
        "v04d_unreconstructed_atmospheric_forcing",
        "v04f_f72_historical_forcing",
    ]:
        path = (
            root
            / "runs/scientific_analysis"
            / folder
            / "response/grid_diagnostics.json"
        )
        if path.exists():
            for key, value in read(path).items():
                if key not in native:
                    native[key] = value
    for name, x in records.items():
        stats[name] = {}
        eofs[name] = {}
        projections[name] = {}
        similarity[name] = {}
        sensitivities[name] = {}
        for group, use in groups.items():
            if not use.any():
                continue
            row = stat.amplitude(x[:, use], area[use])["summary"]
            row["RMS_local_variability_K"] = float(
                np.sqrt(row["area_mean_local_variance_K2"])
            )
            row["signed_temperature_distribution"] = stat.distribution(
                x[:, use], area[use]
            )
            stats[name][group] = row
            inside = use & groups["fully_supported_interior"]
            sensitivities[name][group] = {
                "calendar_removed": small_metrics(
                    x[:, use], area[use], MONTHS[1:], True
                ),
                "first_year_excluded": small_metrics(
                    x[12:, use], area[use], MONTHS[13:]
                ),
                "first_year_excluded_calendar_removed": small_metrics(
                    x[12:, use], area[use], MONTHS[13:], True
                ),
                "interior": small_metrics(x[:, inside], area[inside], MONTHS[1:])
                if inside.any()
                else None,
            }
            if group in REGION_NAMES:
                e = stat.eof(x[:, use], area[use])
                eofs[name][group] = {
                    k: e[k] for k in ["eigenvalues", "fractions", "rank"]
                }
                basis = saved_basis(
                    root / "runs/scientific_analysis/o02_statistical_evaluation",
                    "primary",
                    group,
                    "observed_basis",
                    cells[use],
                )
                p = stat.project(x[:, use], basis, area[use])
                p.pop("scores_K")
                projections[name][group] = p
                ob = saved_basis(
                    root / "runs/scientific_analysis/o02_statistical_evaluation",
                    "primary",
                    group,
                    "Argo_A",
                    cells[use],
                )
                similarity[name][group] = stat.eof_similarity(e, ob, area[use])
        pairs[name] = coherence(root, x, area, groups)
        p = stat.variance_comparison(x.var(0), observed.var(0), area)
        p.pop("local_ratio")
        patterns[name] = p
    delta = records["J1"] - records["D1"]
    control_delta = records["J_control"] - records["D_control"]
    identities = {
        "J1_minus_D1": response_identity(records["D1"], delta, area, groups),
        "Jcontrol_minus_Dcontrol": response_identity(
            records["D_control"], control_delta, area, groups
        ),
        "J1_minus_Jcontrol": response_identity(
            records["J_control"], records["J1"] - records["J_control"], area, groups
        ),
    }
    maps = {n + "_local_variance_K2": (("cell",), x.var(0)) for n, x in records.items()}
    maps.update(
        {
            "J1_minus_D1_mean_K": (("cell",), delta.mean(0)),
            "J1_minus_D1_variance_K2": (("cell",), delta.var(0)),
        }
    )
    write_dataset(xr.Dataset(maps, coords={"cell": cells}), out / "comparison_maps.nc")
    write_dataset(
        xr.Dataset(
            {
                "J1_minus_D1": (("time", "cell"), delta),
                "control_difference": (("time", "cell"), control_delta),
            },
            coords={"time": (MONTHS[1:] + 1).astype("datetime64[ns]"), "cell": cells},
            attrs={
                "units": "K",
                "interpretation": "Actual finite response to linked radiation/damping change, state and fresh boundary also respond; not factorial causal separation",
            },
        ),
        out / "finite_response_fields.nc",
    )
    for name, value in [
        ("statistics", stats),
        ("EOFs", eofs),
        ("observed_basis_projections", projections),
        ("EOF_subspace_similarity", similarity),
        ("sensitivities", sensitivities),
        ("spatial_coherence", pairs),
        ("variance_pattern_comparisons", patterns),
        ("grid_diagnostics", native),
        ("quadratic_budgets", budgets),
        ("integrated_physical_ledgers", ledgers),
        ("finite_response_identities", identities),
    ]:
        save(out / (name + ".json"), value)
    return {
        "response_complete": True,
        "models_compared": list(records),
        "no_previous_model_reruns": True,
    }


def figures(root):
    import matplotlib

    matplotlib.use("Agg")
    import matplotlib.pyplot as plt

    out = root / OUT
    dest = out / "figures"
    dest.mkdir(exist_ok=False)
    stats = read(out / "response/statistics.json")
    geom, cells, area, groups, _, _ = common_geometry(root)

    def finish(fig, name):
        fig.tight_layout()
        for ext in ["png", "pdf"]:
            fig.savefig(dest / (name + "." + ext), dpi=150)
        plt.close(fig)

    with xr.open_dataset(out / "source_comparison.nc") as s:
        fig, ax = plt.subplots(1, 2, figsize=(12, 4))
        w = area / area.sum()
        for n in [
            "D1_turbulent",
            "shortwave",
            "longwave",
            "J1_atmosphere",
            "omitted_damping_on_D1",
        ]:
            ax[0].plot(s.time.values, s[n].values @ w, label=n)
        ax[0].set(
            ylabel="Regional-mean K/day", title="Original signed finite-window sources"
        )
        ax[0].legend(fontsize=7)
        budget = read(out / "response/integrated_physical_ledgers.json")["J1"][
            "signed_heat_budgets_J"
        ]
        names = list(budget)
        ax[1].bar(np.arange(len(names)), list(budget.values()))
        ax[1].set(
            xticks=np.arange(len(names)),
            xticklabels=[
                {
                    "atmospheric_forcing_J": "Net surface",
                    "ekman_mean_gradient_J": "Anom.Ekman",
                    "air_sea_damping_J": "Explicit gamma",
                    "horizontal_diffusion_J": "Diffusion",
                    "obduction_damping_J": "Paired relaxation",
                    "horizontal_advective_flux_J": "Horiz.flux",
                    "advection_divergence_correction_J": "Div.correction",
                    "incoming_subsurface_heating_J": "Incoming base",
                    "heat_content_change_J": "Heat change",
                    "heat_budget_residual_J": "Residual",
                }.get(n, n)
                for n in names
            ],
            ylabel="Signed integrated J",
            title="Actual process ledgers",
        )
        ax[1].tick_params(axis="x", labelrotation=45)
        finish(fig, "figure_1_flux_and_heat_budgets")
    with xr.open_dataset(out / "response/comparison_maps.nc") as d:
        fig, ax = plt.subplots(1, 2, figsize=(12, 4))
        x = geom["lon"][np.argmax(np.zeros((1, 1)))] if False else None
        with xr.open_dataset(
            root
            / "runs/scientific_analysis/o02_statistical_evaluation/common_grid_model.nc"
        ) as o:
            x = o.longitude.values
            y = o.latitude.values
        from matplotlib.colors import LogNorm

        variance = d.J1_local_variance_K2.values
        im = ax[0].scatter(
            x,
            y,
            c=variance,
            s=2,
            norm=LogNorm(
                vmin=float(variance[variance > 0].min()), vmax=float(variance.max())
            ),
        )
        fig.colorbar(im, ax=ax[0])
        ax[0].set(
            title="J1 local variance K² (full-range log scale)",
            xlabel="Longitude",
            ylabel="Latitude",
        )
        labels = ["H_lt50", "H_50_150", "H_ge150"]
        for j, n in enumerate(["Argo_A", "D1", "J1", "J_control"]):
            ax[1].bar(
                np.arange(3) + (j - 1.5) * 0.18,
                [stats[n][g]["area_mean_local_variance_K2"] for g in labels],
                width=0.18,
                label=n,
            )
        ax[1].set(
            xticks=np.arange(3),
            xticklabels=labels,
            ylabel="Area-mean local variance K²",
        )
        ax[1].legend()
        finish(fig, "figure_2_variance_and_depth")
    fig, ax = plt.subplots(1, 3, figsize=(16, 4))
    eof = read(out / "response/EOFs.json")
    for n in ["Argo_A", "B0", "D1", "J1", "J_control"]:
        ax[0].plot(np.arange(1, 13), stats[n]["Global"]["area_mean_local_acf"], label=n)
        ax[1].plot(eof[n]["Global"]["fractions"], "o-", label=n)
    ax[0].set(
        xlabel="Lag months", ylabel="Local ACF", title="Persistence, not variance alone"
    )
    ax[1].set(
        xlabel="EOF index",
        ylabel="Explained fraction",
        title="Absolute energies retained in statistics",
    )
    ax[0].legend()
    ax[1].legend()
    pairs = read(out / "response/spatial_coherence.json")
    for name in ["Argo_A", "D1", "J1", "J_control"]:
        bins = pairs[name]["North Atlantic / primary"]["all"]
        ax[2].plot(
            [0.5 * (b["low_km"] + b["high_km"]) for b in bins],
            [b["correlation"] for b in bins],
            "o-",
            label=name,
        )
    ax[2].set(
        xlabel="Pair distance km",
        ylabel="Correlation",
        title="Original North Atlantic pair definitions",
    )
    ax[2].legend(fontsize=7)
    finish(fig, "figure_3_persistence_and_EOF")
    return {"figure_families": 3}


def component_and_boundary_ledgers(root):
    from ssta_model.analysis.forcing_characterization import shared_polar_tendency
    from ssta_model.physics.masked_advection import MaskedMUSCL
    from ssta_model.unreconstructed_atmospheric_forcing import provider as raw_provider

    out = root / OUT
    geom, cells, area, groups, W, R = common_geometry(root)
    fields = {
        n: np.zeros((60, len(cells))) for n in ["turbulent", "shortwave", "longwave"]
    }
    energies = {}
    boundary = {}
    maximum_tendency_error = 0.0
    maximum_boundary_error = 0.0
    for h, offset in [("north", 0), ("south", 101520)]:
        raw = raw_provider(root, h)
        with xr.open_dataset(root / OUT / f"{h}_radiation.nc") as rad:
            sw = rad.shortwave.values
            lw = rad.longwave.values
        with xr.open_dataset(
            root / f"data/processed/cnes_cls22_candidate/E3_{h}_coarse.nc"
        ) as g:
            A = g.area.values
            H = g.H.values
            active = g.active.values.astype(bool)
            latitude = g.latitude.values
            from ssta_model.data.circulation_selection import supplied_faces

            grid = MaskedMUSCL(
                A * H,
                g.core.values.astype(bool),
                g.east.values,
                g.south.values,
                connectivity=supplied_faces(root, h),
            )
        qfields = {"turbulent": raw.fields[0], "shortwave": sw, "longwave": lw}
        for t, month in enumerate(MONTHS[1:]):
            days = float(
                ((month + 1).astype("datetime64[D]") - month.astype("datetime64[D]"))
                / np.timedelta64(1, "D")
            )
            seconds = days * 86400
            rates = {
                n: shared_polar_tendency(
                    v[t] * 86400 / (1025 * 3990 * H), A, H, latitude
                )
                for n, v in qfields.items()
            }
            for n, rate in rates.items():
                fields[n][t] += (
                    R[:, offset : offset + 101520]
                    @ np.where(np.isfinite(rate), rate, 0).ravel()
                )
            for phase in ["control", "J1"]:
                folder = out / phase / h / str(month)
                with xr.open_dataset(folder / "tendencies.nc") as d:
                    error = float(
                        abs(
                            (sum(rates.values()) - d.atmospheric_heating.values)[active]
                        ).max()
                    )
                    assert error < 3e-14
                    maximum_tendency_error = max(maximum_tendency_error, error)
                signed = {
                    n: float(seconds * np.sum(q[t][active] * A[active]))
                    for n, q in qfields.items()
                }
                actual = read(folder / "budget.json")["atmospheric_forcing_J"]
                scale = seconds * np.sum(
                    sum(abs(v[t][active]) for v in qfields.values()) * A[active]
                )
                assert (
                    abs(sum(signed.values()) - actual) / max(float(scale), 1.0) < 1e-12
                )
                energies[f"{phase}/{h}/{month}"] = {
                    "signed_J": signed,
                    "actual_combined_atmospheric_J": actual,
                    "combined_energy_identity_verified": True,
                }
            boundary[str(month) + "/" + h] = {}
            for case, base, control in [
                ("D1", DROOT, "control"),
                ("J1", OUT, "control"),
            ]:
                if t == 0:
                    previous = np.where(active, 0.0, np.nan)
                else:
                    with xr.open_dataset(
                        root / base / control / h / str(MONTHS[t]) / "states.nc"
                    ) as d:
                        previous = d.temperature_anomaly.values[-1]
                with xr.open_dataset(
                    root / base / control / h / str(month) / "states.nc"
                ) as d:
                    following = d.temperature_anomaly.values[-1]
                left, right = grid.native_left[grid.open], grid.native_right[grid.open]
                before = 0.5 * (previous.ravel()[left] + previous.ravel()[right])
                after = 0.5 * (following.ravel()[left] + following.ravel()[right])
                inflow = grid.outward < 0
                predicted = float(
                    1025
                    * 3990
                    * seconds
                    * np.sum(
                        (-grid.outward[inflow]) * 0.5 * (before[inflow] + after[inflow])
                    )
                )
                actual = read(
                    root / base / case / h / str(month) / "physical_exchange.json"
                )["import_J"]
                scale = (
                    1025
                    * 3990
                    * seconds
                    * np.sum(
                        abs(grid.outward[inflow])
                        * 0.5
                        * (abs(before[inflow]) + abs(after[inflow]))
                    )
                )
                error = abs(predicted - actual) / max(float(scale), 1.0)
                assert error < 1e-12
                maximum_boundary_error = max(maximum_boundary_error, error)
                boundary[str(month) + "/" + h][case] = {
                    "predicted_from_actual_matched_control_J": predicted,
                    "actual_import_J": actual,
                    "relative_error": error,
                }
            boundary[str(month) + "/" + h]["J1_minus_D1_import_J"] = (
                boundary[str(month) + "/" + h]["J1"]["actual_import_J"]
                - boundary[str(month) + "/" + h]["D1"]["actual_import_J"]
            )
    with xr.open_dataset(out / "response/J1_common_grid.nc") as d:
        current = d.temperature_anomaly.values
    previous = np.concatenate([np.zeros((1, len(cells))), current[:-1]])
    allocation = {}
    days = (
        (MONTHS[1:] + 1).astype("datetime64[D]") - MONTHS[1:].astype("datetime64[D]")
    ).astype(float)
    for name, x in fields.items():
        for reference, ref in [("zero", 0.0), ("temporal_mean", current.mean(0))]:
            allocated = (0.5 * (previous + current) - ref) * x * days[:, None]
            allocation[name + "/" + reference] = {
                g: float(allocated[:, u].sum(0) @ (area[u] / area[u].sum()))
                for g, u in groups.items()
                if u.any()
            }
    save(
        out / "separate_surface_source_energies.json",
        {
            "monthly": energies,
            "source_rates_sum_to_actual_integrated_net_surface_tendency": True,
            "maximum_source_tendency_error_K_day": maximum_tendency_error,
            "qualification": "Separate direct integrated source energies verified against actual combined forcing; not factorial causal temperature effects",
        },
    )
    save(
        out / "boundary_control_transmission.json",
        {
            "monthly": boundary,
            "maximum_independent_import_relative_error": maximum_boundary_error,
            "interpretation": "Incoming artificial-boundary heat differs only through the fresh control for identical mean faces; outgoing heat and model temperature also respond. This is not an isolated boundary-only temperature integration.",
        },
    )
    save(
        out / "separate_surface_quadratic_allocations.json",
        {
            "cumulative_common_area_K2_half_square": allocation,
            "definition": "Same finite-interval endpoint-midpoint framework; allocations sum to combined net-surface contribution. Not independent variance gains or within-month production.",
        },
    )
    write_dataset(
        xr.Dataset(
            {n: (("time", "cell"), x) for n, x in fields.items()},
            coords={"time": MONTHS[1:].astype("datetime64[ns]"), "cell": cells},
            attrs={
                "units": "K/day actual constant monthly source rates, linear shared-polar scaling verified"
            },
        ),
        out / "surface_components_common.nc",
    )
    return {"surface_components_and_fresh_boundary_imports_verified": True}


def robustness_and_extrema(root):
    out = root / OUT
    geom, cells, area, groups, _, _ = common_geometry(root)
    with (
        xr.open_dataset(out / "response/J1_common_grid.nc") as j,
        xr.open_dataset(root / DROOT / "response/D1_common_grid.nc") as old,
        xr.open_dataset(
            root
            / "data/processed/argo_fixed_layer/potential_temperature/argo_fixed_layer_potential_temperature.nc"
        ) as obs,
    ):
        idx = np.searchsorted(obs.time.values.astype("datetime64[M]"), MONTHS[1:])
        truth = obs.theta_prime_candidate.values.reshape(180, -1)[idx][:, cells]
        records = {
            "Argo_A": truth,
            "D1": old.temperature_anomaly.values,
            "J1": j.temperature_anomaly.values,
        }
        comparison = {}
        for name, x in records.items():
            comparison[name] = {}
            for group, use in groups.items():
                if not use.any():
                    continue
                p = stat.variance_comparison(
                    x[:, use].var(0), truth[:, use].var(0), area[use]
                )
                p.pop("local_ratio")
                comparison[name][group] = p
    extrema = {"minimum": {"K": float("inf")}, "maximum": {"K": float("-inf")}}
    for h, offset in [("north", 0), ("south", 101520)]:
        with xr.open_dataset(
            root / f"data/processed/cnes_cls22_candidate/E3_{h}_coarse.nc"
        ) as d:
            core = d.core.values.astype(bool).ravel()
        for month in MONTHS[1:]:
            with xr.open_dataset(out / "J1" / h / str(month) / "states.nc") as d:
                field = d.temperature_anomaly.values[-1].ravel()
            active = geom["active"][offset : offset + 101520]
            ids = np.flatnonzero(active)
            for key, reducer, better in [
                ("minimum", np.argmin, lambda a, b: a < b),
                ("maximum", np.argmax, lambda a, b: a > b),
            ]:
                cell = ids[reducer(field[ids])]
                value = float(field[cell])
                if better(value, extrema[key]["K"]):
                    extrema[key] = {
                        "K": value,
                        "month": str(month),
                        "hemisphere": h,
                        "native_flat_index": int(cell),
                        "latitude": float(geom["lat"][offset + cell]),
                        "longitude": float(geom["lon"][offset + cell]),
                        "H_m": float(geom["depth"][offset + cell]),
                        "E3_transport_core": bool(core[cell]),
                        "unsupported_active_fringe": bool(not core[cell]),
                    }
    q = read(out / "response/quadratic_budgets.json")["J1"]["cumulative_K2"]
    split = read(out / "separate_surface_quadratic_allocations.json")[
        "cumulative_common_area_K2_half_square"
    ]
    errors = {}
    for reference in ["zero", "temporal_mean"]:
        expected = q[f"common / {reference} / area / Global"]["atmospheric_heating"]
        actual = sum(
            split[n + "/" + reference]["Global"]
            for n in ["turbulent", "shortwave", "longwave"]
        )
        np.testing.assert_allclose(actual, expected, atol=1e-12, rtol=3e-12)
        errors[reference] = float(abs(actual - expected))
    save(
        out / "robustness_and_native_extrema.json",
        {
            "variance_patterns_by_original_support": comparison,
            "J1_native_extrema": extrema,
            "no_extremes_clipped_or_primary_support_changed": True,
            "separate_source_quadratic_sum_matches_actual_combined_allocation": True,
            "source_quadratic_sum_errors_K2": errors,
        },
    )
    return extrema


def forcing_covariance(root):
    from ssta_model.analysis.observed_heat_budget import weighted_moments
    from ssta_model.analysis.transport_representativeness import covariance_matrix

    out = root / OUT
    geom, cells, area, groups, W, R = common_geometry(root)
    H = np.asarray(W.sum(1)).ravel() / area
    with xr.open_dataset(out / "source_comparison.nc") as d:
        names = list(d.data_vars)
        values = np.stack([d[n].values for n in names])
    days = (
        (MONTHS[1:] + 1).astype("datetime64[D]") - MONTHS[1:].astype("datetime64[D]")
    ).astype(float)
    results = {}
    for group, use in groups.items():
        if not use.any():
            continue
        matrix = covariance_matrix(values[:, :, use], days, area[use])
        old = names.index("D1_atmosphere")
        rad = names.index("added_radiation")
        new = names.index("J1_atmosphere")
        error = abs(
            matrix[new, new]
            - (matrix[old, old] + matrix[rad, rad] + 2 * matrix[old, rad])
        )
        assert error < 1e-14
        results[group] = {
            "labels": names,
            "signed_covariance_K2_day2": matrix,
            "D1_plus_radiation_variance_identity_error": float(error),
            "equivalent_flux_statistics_W_m2": {
                n: {
                    "signed_mean": (
                        stats := weighted_moments(
                            values[j][:, use] * 1025 * 3990 * H[use] / 86400,
                            days,
                            area[use],
                        )
                    )["signed_mean_K_day"],
                    "RMS": stats["RMS_K_day"],
                    "area_mean_local_variance": stats[
                        "area_mean_local_variance_K2_day2"
                    ],
                    "regional_mean_variance": stats["regional_mean_variance_K2_day2"],
                }
                for j, n in enumerate(names)
            },
        }
    save(
        out / "source_covariance_and_equivalent_flux.json",
        {
            "groups": results,
            "finite_window_source_means_preserved": True,
            "covariance_centring_is_statistical_not_source_recentering": True,
            "units": "Covariances (K/day)^2; equivalent flux means/RMS W/m2 and variances (W/m2)^2",
        },
    )
    return {"source_covariance_reassembly_verified": True}
