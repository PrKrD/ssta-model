"""O02 and actual process accounting for a fixed positive-gamma bracket."""

from pathlib import Path

import numpy as np
import xarray as xr

from ssta_model.analysis import reference_cache as cache
from ssta_model.analysis import reference_cases as cases
from ssta_model.analysis import variability as stat
from ssta_model.analysis.expanded_annual_response import saved_basis
from ssta_model.analysis.f72_response import response_identity
from ssta_model.analysis.historical_transport import REGION_NAMES
from ssta_model.analysis.prescribed_subsurface_response import quadratic
from ssta_model.analysis.unreconstructed_response import (
    coherence,
    load_states,
    physical_ledgers,
)
from ssta_model.analysis.zero_diffusion_response import grid_diagnostics
from ssta_model.argo_observations import write_dataset
from ssta_model.atmospheric_forcing_characterization import read, save
from ssta_model.damping_sensitivity import CASES, CONFIG, OUT
from ssta_model.data.prepare import checksum
from ssta_model.prescribed_subsurface_experiment import MONTHS
from ssta_model.statistical_evaluation import small_metrics

V2 = cache.BASE / "v04j2"


def analyze(root, *, verify_only=False):
    geometry, files = cases.context(root, "damping")
    baseline = {k: cases.resolve(root, k, geometry) for k in cases.PHASE}
    manifest = read(
        cases.verified(root, Path(OUT) / "integrity.json", cases.J_SEAL, files)
    )
    cases.verified(
        root,
        CONFIG,
        manifest[str(Path(OUT) / "execution_sources/analysis" / CONFIG)],
        files,
    )
    for name, flag in (
        ("production_runtime.json", "complete"),
        ("numerical_acceptance.json", "all_passed"),
    ):
        path = Path(OUT) / name
        status = read(cases.verified(root, path, manifest.get(str(path)), files))
        cases.require(status.get(flag) is True, f"Incomplete J2 input {path}")
    for case in CASES:
        for phase in ("model", "control"):
            for h in ("north", "south"):
                for month in MONTHS[1:]:
                    folder = Path(OUT) / case / phase / h / str(month)
                    for name in [
                        "states.nc",
                        "budget.json",
                        "physical_exchange.json",
                    ] + (["tendencies.nc"] if phase == "model" else []):
                        path = folder / name
                        cases.verified(root, path, manifest.get(str(path)), files)
    options = {"cases": CASES, "months": MONTHS[1:].astype(str).tolist()}
    dependencies = cache.identity(
        "V04-J2", "damping", files, options, {k: v[1] for k, v in baseline.items()}
    )
    expected = {
        name + ".json"
        for name in (
            "statistics",
            "EOFs",
            "observed_basis_projections",
            "EOF_subspace_similarity",
            "sensitivities",
            "spatial_coherence",
            "variance_pattern_comparisons",
            "grid_diagnostics",
            "quadratic_budgets",
            "integrated_physical_ledgers",
            "finite_response_identities",
        )
    }
    expected.add("comparison_maps.nc")
    expected.update(
        case + suffix + "_common_grid.nc"
        for case in CASES
        for suffix in ("", "_control")
    )

    def build(out, key):
        _response(root, out, geometry, baseline)

    return cache.stage_cache(
        root / V2 / "response", dependencies, expected, None if verify_only else build
    )


def _response(root, out, geometry, baseline):
    geom, cells, area, groups, W, R = geometry
    with xr.open_dataset(
        root
        / "data/processed/argo_fixed_layer/potential_temperature/argo_fixed_layer_potential_temperature.nc"
    ) as d:
        idx = np.searchsorted(d.time.values.astype("datetime64[M]"), MONTHS[1:])
        observed = d.theta_prime_candidate.values.reshape(180, -1)[idx][:, cells]
    records = {"Argo_A": observed}
    records.update({k: v[0] for k, v in baseline.items()})
    with xr.open_dataset(
        root
        / "runs/scientific_analysis/o02_statistical_evaluation/common_grid_model.nc"
    ) as d:
        lat = d.latitude.values
        lon = (d.longitude.values + 180) % 360 - 180
    groups.update(
        {
            "Gulf_Stream": (lat >= 30) & (lat <= 40) & (lon >= -80) & (lon <= -60),
            "Extension": (lat >= 35) & (lat <= 45) & (lon >= -60) & (lon <= -40),
            "Kuroshio": (lat >= 30) & (lat <= 45) & (lon >= 130) & (lon <= 180),
            "Agulhas": (lat >= -50) & (lat <= -30) & (lon >= 10) & (lon <= 60),
        }
    )
    native = {}
    ledgers = {}
    budgets = {}
    for case in CASES:
        for phase in ["control", "model"]:
            name = case if phase == "model" else case + "_control"
            full, paths = load_states(root, OUT + "/" + case, phase, geom)
            common = stat.aggregate_model(W, full, geom["active"])
            records[name] = common[1:]
            write_dataset(
                xr.Dataset(
                    {"temperature_anomaly": (("time", "cell"), common[1:])},
                    coords={
                        "time": (MONTHS[1:] + 1).astype("datetime64[ns]"),
                        "cell": cells,
                    },
                    attrs={
                        "meaning": "Actual month-end states, not monthly means",
                        "units": "K",
                    },
                ),
                out / f"{name}_common_grid.nc",
            )
            native[name] = grid_diagnostics(full[1:], geom, [(141, 720)] * 2)
            valid = full[1:, geom["active"]]
            native[name]["minimum_K"] = float(valid.min())
            native[name]["maximum_K"] = float(valid.max())
            native[name]["monthly_native_area_mean_K"] = np.average(
                valid, axis=1, weights=geom["area"][geom["active"]]
            )
            ledgers[name] = physical_ledgers(root, paths)
            if phase == "model":
                budgets[name] = quadratic(
                    root, name, full, common, paths, W, geom, area, groups, observed
                )
    stats = {}
    eofs = {}
    projections = {}
    similarity = {}
    sensitivities = {}
    pairs = {}
    patterns = {}
    identities = {}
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
    for case in CASES:
        identities[case + "_minus_B0"] = response_identity(
            records["B0"], records[case] - records["B0"], area, groups
        )
        identities[case + "_control_minus_Bcontrol"] = response_identity(
            records["B_control"],
            records[case + "_control"] - records["B_control"],
            area,
            groups,
        )
        identities[case + "_minus_own_control"] = response_identity(
            records[case + "_control"],
            records[case] - records[case + "_control"],
            area,
            groups,
        )
    write_dataset(
        xr.Dataset(
            {
                name + "_local_variance_K2": (("cell",), x.var(0))
                for name, x in records.items()
            },
            coords={"cell": cells},
        ),
        out / "comparison_maps.nc",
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


def physical_audit(root):
    """Independent read-only source, damping and calendar audit of completed J2."""

    import numpy as np
    import xarray as xr

    from ssta_model.atmospheric_forcing_characterization import read, save
    from ssta_model.damping_sensitivity import CASES, CONFIG, OUT
    from ssta_model.prescribed_subsurface_experiment import MONTHS

    r = root
    out = r / OUT
    manifest = read(out / "execution_sources/production/manifest.json")
    maximum = 0.0
    cases = 0
    damping_errors = []
    for case, gamma in CASES.items():
        for phase in ["control", "model"]:
            for h in ["north", "south"]:
                with xr.open_dataset(out / case / f"initial_{h}.nc") as ds:
                    zero = ds.temperature_anomaly.values
                    assert np.all(zero[np.isfinite(zero)] == 0)
                    assert np.datetime64(ds.attrs["time"]) == np.datetime64(
                        "2008-02-01"
                    )
                with xr.open_dataset(
                    r / f"data/processed/cnes_cls22_candidate/E3_{h}_coarse.nc"
                ) as ds:
                    area = ds.area.values
                    H = ds.H.values
                    active = ds.active.values.astype(bool)
                for i, month in enumerate(MONTHS[1:], 1):
                    f = out / case / phase / h / str(month)
                    ex = read(f / "execution.json")
                    assert ex["configuration_sha256"] == manifest[CONFIG]
                    for name, digest in ex["code_sha256"].items():
                        assert manifest[name] == digest
                    days = float(
                        (
                            (month + 1).astype("datetime64[D]")
                            - month.astype("datetime64[D]")
                        )
                        / np.timedelta64(1, "D")
                    )
                    budget = read(f / "budget.json")
                    with xr.open_dataset(f / "states.nc") as ds:
                        assert ds.temperature_anomaly.dtype == np.dtype("float64")
                        assert ds.time.values[-1] == (month + 1).astype(
                            "datetime64[ns]"
                        )
                    with xr.open_dataset(f / "tendencies.nc") as ds:
                        # Independent physical integral of the actually accumulated damping increment.
                        energy = float(
                            np.sum(
                                ds.surface_damping.values[active]
                                * area[active]
                                * H[active]
                            )
                            * days
                            * 1025
                            * 3990
                        )
                        ledger = budget["air_sea_damping_J"]
                        scale = max(abs(energy), abs(ledger), 1.0)
                        error = abs(energy - ledger) / scale
                        damping_errors.append(error)
                        assert error < 1e-10
                        if phase == "model":
                            assert not np.any(
                                ds.incoming_subsurface_heating.values[active]
                            )
                    audit = read(out / case / f"monthly_audit_{h}_{i}.json")[phase]
                    maximum = max(maximum, audit["cellwise_closure_K"])
                    assert maximum < 3e-13
                    assert all(
                        x["relative_error"] < 1e-12
                        for x in audit["independent_source_energies"].values()
                    )
                    cases += 1
    assert cases == 480
    assert read(out / "numerical_acceptance.json")["all_passed"]
    save(
        out / "final_physical_verification.json",
        {
            "passed": True,
            "hemisphere_month_cases": cases,
            "maximum_cellwise_closure_K": maximum,
            "maximum_damping_integral_relative_error": max(damping_errors),
            "exact_execution_source_versions_verified": True,
            "zero_initialization_and_incoming_source": True,
            "actual_month_end_states_and_float64_verified": True,
            "numerical_checks": 16,
            "no_tolerance_relaxation": True,
        },
    )
    print("Final physical verification passed.")
    from ssta_model.expanded_annual_forcing import setup

    _, items = setup(r)
    boundary = {}
    maximum_error = 0.0
    for h, item in items.items():
        grid = item["grid"]
        active = item["data"]["active"]
        left, right = grid.native_left[grid.open], grid.native_right[grid.open]
        inflow = grid.outward < 0
        for case in CASES:
            old = np.where(active, 0.0, np.nan)
            for month in MONTHS[1:]:
                folder = out / case / "control" / h / str(month)
                with xr.open_dataset(folder / "states.nc") as ds:
                    new = ds.temperature_anomaly.values[-1]
                before = 0.5 * (old.ravel()[left] + old.ravel()[right])
                after = 0.5 * (new.ravel()[left] + new.ravel()[right])
                seconds = float(
                    (
                        (month + 1).astype("datetime64[D]")
                        - month.astype("datetime64[D]")
                    )
                    / np.timedelta64(1, "s")
                )
                predicted = float(
                    1025
                    * 3990
                    * seconds
                    * np.sum(
                        -grid.outward[inflow] * 0.5 * (before[inflow] + after[inflow])
                    )
                )
                actual = read(
                    out / case / "model" / h / str(month) / "physical_exchange.json"
                )["import_J"]
                scale = float(
                    1025
                    * 3990
                    * seconds
                    * np.sum(
                        abs(grid.outward[inflow])
                        * 0.5
                        * (abs(before[inflow]) + abs(after[inflow]))
                    )
                )
                error = abs(predicted - actual) / max(scale, 1.0)
                assert error < 1e-12
                maximum_error = max(maximum_error, error)
                boundary[f"{case}/{h}/{month}"] = {
                    "independent_control_predicted_import_J": predicted,
                    "actual_import_J": actual,
                    "relative_error": error,
                }
                old = new
    save(
        out / "boundary_control_verification.json",
        {
            "passed": True,
            "maximum_independent_import_relative_error": maximum_error,
            "records": boundary,
            "fresh_gamma_matched_controls": True,
            "signed_anomaly_heat_not_absolute_water_heat": True,
        },
    )


def feasibility(root):
    """Bounded feasibility assessment; no spatial feedback applied to model."""
    import numpy as np
    import xarray as xr

    from ssta_model.analysis.modern_circulation import quantiles
    from ssta_model.atmospheric_forcing_characterization import read, save
    from ssta_model.data.model_inputs import selected_damping
    from ssta_model.expanded_annual_forcing import config
    from ssta_model.surface_feedback_diagnosis import groups

    r = root
    o = r / "runs/scientific_analysis/v04j2_damping_sensitivity"
    p = read(r / "runs/scientific_analysis/v03g_surface_feedback/feedback_audit.json")[
        "actual_source_path"
    ]
    rows = {}
    with xr.open_dataset(p) as source:
        selected = selected_damping(source)
        for h in ["north", "south"]:
            with xr.open_dataset(
                r / f"data/processed/cnes_cls22_candidate/supplied_{h}_native.nc"
            ) as n:
                field = selected.sel(latitude=n.latitude, longitude=n.longitude)
                gamma = field.gamma.values
                active = n.active.values.astype(bool)
                area = n.area.values
                good = (
                    active
                    & (field.reliable.values == 1)
                    & np.isfinite(gamma)
                    & (gamma > 0)
                )
                masks = groups(
                    n.latitude.values, n.longitude.values, n.H.values.ravel()
                )
                masks["all"] = np.ones(active.size, bool)
                for name, use in masks.items():
                    use = use.reshape(active.shape) & active
                    if not use.any():
                        continue
                    supported = use & good
                    rows[h + "/" + name] = {
                        "native_cells": int(use.sum()),
                        "reliable_positive_cells": int(supported.sum()),
                        "reliable_positive_area_fraction": float(
                            area[supported].sum() / area[use].sum()
                        ),
                        "missing_or_unreliable_area_fraction": float(
                            area[use & ~good].sum() / area[use].sum()
                        ),
                        "gamma_area_mean": float(
                            np.average(gamma[supported], weights=area[supported])
                        )
                        if supported.any()
                        else None,
                        "gamma_weighted_p05_p50_p95": quantiles(
                            gamma[supported], area[supported], [0.05, 0.5, 0.95]
                        ),
                    }
                # Exact original native membership, never interpolate/fill missing gamma.
                with np.load(
                    r / config(r)["inputs"]["preview_cache"] / f"{h}.npz"
                ) as m:
                    mapping = m["native_mapping"]
                ids = mapping[active]
                a = area[active]
                valid = good[active]
                total = np.bincount(ids, weights=a)
                covered = np.bincount(ids, weights=a * valid, minlength=len(total))
                supported = total > 0
                ratio = covered[supported] / total[supported]
                rows[h + "/computational_aggregation"] = {
                    "supported_blocks": int(supported.sum()),
                    "fully_reliable_positive_blocks": int(np.sum(ratio > 1 - 1e-12)),
                    "coverage_fraction_distribution": quantiles(
                        ratio, total[supported], [0, 0.05, 0.5, 0.95, 1]
                    ),
                    "warning": "Partial reliability cannot be renormalized into a complete prescribed map; no fill, fallback, spatial gamma or H-adapted calibration implemented",
                }
    save(
        o / "spatial_damping_feasibility.json",
        {
            "complete": True,
            "native_original_H_support": True,
            "results": rows,
            "lag_and_target_sensitivities": "Existing V03G authoritative audit and source report retained; primary turbulent lag1 selected only for descriptive support",
            "physical_caveat": "SST-derived feedback is not necessarily effective fixed-layer feedback; spatial spread is not uncertainty of global mean",
            "spatial_map_implemented": False,
        },
    )
    print("Spatial feasibility complete.")


def feedback_sensitivities(root):
    """Descriptive saved estimator contrasts on identical reliable native support."""
    import numpy as np
    import xarray as xr

    from ssta_model.analysis.modern_circulation import quantiles
    from ssta_model.atmospheric_forcing_characterization import read, save
    from ssta_model.data.model_inputs import selected_damping
    from ssta_model.surface_feedback_diagnosis import groups

    r = root
    o = r / "runs/scientific_analysis/v04j2_damping_sensitivity"
    p = read(r / "runs/scientific_analysis/v03g_surface_feedback/feedback_audit.json")[
        "actual_source_path"
    ]
    rows = {}
    with xr.open_dataset(p) as d:
        for hemi in ["north", "south"]:
            with xr.open_dataset(
                r / f"data/processed/cnes_cls22_candidate/supplied_{hemi}_native.nc"
            ) as n:
                data = d.sel(latitude=n.latitude, longitude=n.longitude)
                s = selected_damping(data)
                reference = s.gamma.values
                a = n.area.values
                active = n.active.values.astype(bool)
                good = (
                    active
                    & (s.reliable.values == 1)
                    & np.isfinite(reference)
                    & (reference > 0)
                )
                masks = groups(
                    n.latitude.values, n.longitude.values, n.H.values.ravel()
                )
                masks["all"] = np.ones(active.size, bool)
                for case in range(4):
                    for target in range(3):
                        for lag in [1, 2, 3]:
                            v = data.gamma.sel(case=case, target=target, lag=lag).values
                            for name, mask in masks.items():
                                use = good & mask.reshape(good.shape) & np.isfinite(v)
                                if not use.any():
                                    continue
                                rows[f"{hemi}/{case}/{target}/{lag}/{name}"] = {
                                    "same_support_cells": int(use.sum()),
                                    "primary_mean": float(
                                        np.average(reference[use], weights=a[use])
                                    ),
                                    "alternative_mean": float(
                                        np.average(v[use], weights=a[use])
                                    ),
                                    "signed_difference_mean": float(
                                        np.average(
                                            v[use] - reference[use], weights=a[use]
                                        )
                                    ),
                                    "absolute_difference_mean": float(
                                        np.average(
                                            abs(v[use] - reference[use]), weights=a[use]
                                        )
                                    ),
                                    "alternative_nonpositive_area_fraction": float(
                                        a[use & (v <= 0)].sum() / a[use].sum()
                                    ),
                                    "alternative_weighted_p05_p50_p95": quantiles(
                                        v[use], a[use], [0.05, 0.5, 0.95]
                                    ),
                                }
    save(
        o / "feedback_lag_target_sensitivities.json",
        {
            "complete": True,
            "labels": {
                "case": "0primary,1detrended,2enso_control,3enso_removed",
                "target": "0turbulent,1net,2radiation",
            },
            "definition": "Each contrast holds primary positive reliable support fixed and requires finite alternative; alternative negatives retained, not clipped. Alternative estimates not treated as independently reliable. Original case record lengths differ per V03G.",
            "results": rows,
            "no_new_feedback_estimation": True,
        },
    )


def frequency_curves(root):
    """Compact frequency-resolved local gains from retained analytical rates."""
    import numpy as np
    import xarray as xr

    from ssta_model.atmospheric_forcing_characterization import save
    from ssta_model.surface_feedback_diagnosis import groups

    r = root
    out = r / "runs/scientific_analysis/v04j2_damping_sensitivity"
    period_months = np.array([2, 3, 6, 12, 24, 60, 120, 240, 574], float)
    seconds = period_months * 365.2425 / 12 * 86400
    rows = {}
    for h in ["north", "south"]:
        with (
            xr.open_dataset(
                r / f"data/processed/cnes_cls22_candidate/E3_{h}_coarse.nc"
            ) as d,
            xr.open_dataset(out / f"analytical_{h}.nc") as diag,
        ):
            active = d.active.values.astype(bool)
            area = d.area.values[active]
            masks = {
                k: v.reshape(active.shape)[active]
                for k, v in groups(
                    d.latitude.values, d.longitude.values, d.H.values.ravel()
                ).items()
            }
            masks["all"] = np.ones(active.sum(), bool)
            for gamma in [8.0, 16.072239642825945, 24.0]:
                for label in ["surface", "surface_plus_obduction"]:
                    rate = 1 / (diag[f"tau_{label}_{gamma}"].values * 86400)
                    amplitude = 1 / np.sqrt(
                        rate[None, :] ** 2 + (2 * np.pi / seconds[:, None]) ** 2
                    )
                    phase = -np.arctan2(2 * np.pi / seconds[:, None], rate[None, :])
                    for name, use in masks.items():
                        if use.any():
                            rows[f"{h}/{gamma}/{label}/{name}"] = {
                                "area_mean_gain_seconds": np.average(
                                    amplitude[:, use], weights=area[use], axis=1
                                ),
                                "area_mean_phase_radians": np.average(
                                    phase[:, use], weights=area[use], axis=1
                                ),
                            }
    save(
        out / "local_frequency_response_curves.json",
        {
            "complete": True,
            "period_months": period_months,
            "frequency_convention": "Monthly-index spectral approximation; gain units seconds per unit K/s forcing; phase radians. Nyquist2months, longest period equals finite574-month record, not robust decadal skill.",
            "results": rows,
        },
    )


def figures(root):
    """Three compact scientific figure families, full numeric results retained."""

    import matplotlib
    import numpy as np
    import xarray as xr

    matplotlib.use("Agg")
    import matplotlib.pyplot as plt

    from ssta_model.atmospheric_forcing_characterization import read

    analyze(root, verify_only=True)
    seal = cases.JROOT / "integrity.json"
    manifest = read(cases.verified(root, seal, cases.J_SEAL, {}))
    path = cases.JROOT / "analytical_diagnostics.json"
    anal = read(cases.verified(root, path, manifest.get(str(path)), {}))["results"]
    f = root / V2 / "figures"
    f.mkdir()
    stats = read(root / V2 / "response/statistics.json")
    phys = read(root / V2 / "response/integrated_physical_ledgers.json")
    names = ["Argo_A", "J2-L", "B0", "J2-H"]
    colors = ["black", "tab:blue", "tab:gray", "tab:red"]
    groups = ["Global", "H_lt50", "H_50_150", "H_ge150"]
    # Exact existing H labels are inspected, no assumed key silently substituted.
    print("Groups:", list(stats["B0"]))
    groups = ["Global"] + [k for k in stats["B0"] if k.startswith("H")]
    fig, axs = plt.subplots(1, 2, figsize=(11, 4))
    for h, style in [("north", "-"), ("south", "--")]:
        for label in ["surface", "surface_plus_obduction"]:
            vals = [
                anal[f"{h}/{g}"][label]["Global"]["tau_days_area_mean"]
                for g in [8.0, 16.072239642825945, 24.0]
            ]
            axs[0].plot(
                [8, 16.072239642825945, 24],
                vals,
                style,
                marker="o",
                label=h + "/" + label,
            )
            vals = [
                anal[f"{h}/{g}"][label]["Global"][
                    "stationary_periodogram_response_variance_K2"
                ]
                for g in [8.0, 16.072239642825945, 24.0]
            ]
            axs[1].plot(
                [8, 16.072239642825945, 24],
                vals,
                style,
                marker="o",
                label=h + "/" + label,
            )
    axs[0].set_ylabel("Area-mean local relaxation time (days)")
    axs[1].set_ylabel("Local spectral slab response variance (K²)")
    for ax in axs:
        ax.set_xlabel("Prescribed gamma (W m⁻² K⁻¹)")
        ax.legend(fontsize=6)
    fig.suptitle("Local diagnostics only: not coupled-model forecasts")
    fig.tight_layout()
    fig.savefig(f / "family1_timescales_transfer.png", dpi=150)
    fig.savefig(f / "family1_timescales_transfer.pdf")
    plt.close(fig)
    fig, axs = plt.subplots(1, 2, figsize=(11, 4))
    for i, (name, col) in enumerate(zip(names, colors)):
        axs[0].bar(
            np.arange(len(groups)) + 0.18 * (i - 1.5),
            [stats[name][k]["area_mean_local_variance_K2"] for k in groups],
            width=0.18,
            label=name,
            color=col,
        )
        with xr.open_dataset(root / V2 / "response/comparison_maps.nc") as d:
            v = d[name + "_local_variance_K2"].values
        if name != "Argo_A":
            with xr.open_dataset(root / V2 / "response/comparison_maps.nc") as d:
                obs = d.Argo_A_local_variance_K2.values
            axs[1].scatter(obs, v, s=1, alpha=0.12, label=name, color=col)
    axs[0].set_xticks(range(len(groups)), groups, rotation=20)
    axs[0].set_ylabel("Area-mean local variance (K²)")
    axs[0].legend()
    axs[1].set_xlabel("Argo local variance (K²)")
    axs[1].set_ylabel("Model local variance (K²)")
    axs[1].legend()
    fig.tight_layout()
    fig.savefig(f / "family2_variance_structure.png", dpi=150)
    fig.savefig(f / "family2_variance_structure.pdf")
    plt.close(fig)
    fig, axs = plt.subplots(1, 2, figsize=(11, 4))
    for name, col in zip(names, colors):
        row = stats[name]["Global"]
        print(name, row.keys())
        acf = row["area_mean_local_acf"]
        axs[0].plot(np.arange(1, len(acf) + 1), acf, label=name, color=col)
    for i, name in enumerate(["J2-L", "J2-H"]):
        ledger = phys[name]["signed_heat_budgets_J"]
        keys = ["atmospheric_forcing_J", "ekman_mean_gradient_J", "air_sea_damping_J"]
        axs[1].bar(
            np.arange(3) + 0.3 * (i - 0.5),
            [ledger[k] / 1e22 for k in keys],
            width=0.3,
            label=name,
        )
    axs[0].set_xlabel("Lag (months)")
    axs[0].set_ylabel("Area-mean local autocorrelation")
    axs[0].legend()
    axs[1].set_xticks(range(3), ["Turbulent", "Ekman", "Damping"])
    axs[1].set_ylabel("Actual signed heat contribution (10²² J)")
    axs[1].legend()
    fig.tight_layout()
    fig.savefig(f / "family3_memory_budgets.png", dpi=150)
    fig.savefig(f / "family3_memory_budgets.pdf")
    plt.close(fig)


def verify(root):
    """Read-only exact historical-version and final product verification."""
    import hashlib
    import subprocess

    from ssta_model.atmospheric_forcing_characterization import read
    from ssta_model.historical_transport import verify_records

    r = root
    out = r / "runs/scientific_analysis/v04j2_damping_sensitivity"
    versions = read(out / "authorized_document_versions_final.json")

    def protected(records):
        for name, expected in records.items():
            actual = checksum(r / name)
            if actual == expected:
                continue
            assert name in versions and actual == versions[name]["current_sha256"], name
            prior = [
                p
                for p in versions[name]["exact_predecessors"]
                if p["sha256"] == expected
            ]
            assert prior, name
            p = prior[0]
            raw = (
                (r / p["archive"]).read_bytes()
                if "archive" in p
                else subprocess.check_output(
                    ["git", "show", p["revision"] + ":" + name]
                )
            )
            assert hashlib.sha256(raw).hexdigest() == expected, name

    parents = {}
    for folder in [
        "v04g2_transport_representativeness",
        "v04h_depth_dependent_circulation",
        "v04h2_coeval_surface_reference/resumed_daily",
        "v04i_anomalous_geostrophic_transport",
        "v04i2_anomalous_transport_representativeness",
        "v04j_complete_flux_replay",
    ]:
        base = r / "runs/scientific_analysis" / folder
        c = read(base / "completion_receipt.json")
        assert c["complete"]
        assert checksum(base / "integrity.json") == c["final_integrity_sha256"]
        assert (
            checksum(base / "final_readonly_verification.log")
            == c["final_readonly_log_sha256"]
        )
        records = read(base / "integrity.json")
        protected(records)
        parents[folder] = len(records)
    protected(read(out / "preservation_before.json"))
    protected(
        read(
            r
            / "runs/scientific_analysis/v04j_complete_flux_replay/scientific_input_fingerprints.json"
        )
    )
    verify_records(r, read(out / "integrity.json"))
    for m in out.glob("**/manifest.json"):
        verify_records(m.parent, read(m))
    assert read(out / "production_runtime.json")["complete"]
    assert read(out / "numerical_acceptance.json")["all_passed"]
    assert read(out / "final_physical_verification.json")["passed"]
    assert read(out / "boundary_control_verification.json")["passed"]
    assert read(out / "software_verification.json")["passed"]
    old = read(
        r / "runs/scientific_analysis/v04f_f72_historical_forcing/preflight.json"
    )
    other = r.parent / "globetest"
    assert (
        subprocess.check_output(
            ["git", "rev-parse", "HEAD"], cwd=other, text=True
        ).strip()
        == old["sibling_head"]
    )
    assert (
        subprocess.check_output(["git", "status", "--short"], cwd=other, text=True)
        == old["sibling_status"]
    )
    assert checksum(other / ".gitignore") == old["sibling_ignore_sha256"]
    subprocess.check_call(
        [
            "git",
            "merge-base",
            "--is-ancestor",
            "b9d524b7c6f32843f91e04e3fd819bb75845bfaf",
            "HEAD",
        ]
    )
    print(
        {
            "verified": True,
            "parent_sealed_records": parents,
            "new_sealed_records": len(read(out / "integrity.json")),
            "exact_historical_documents_verified": True,
            "globetest_unchanged": True,
            "full_trajectories": 2,
            "fresh_matched_controls": 2,
            "endpoints_each": 61,
            "numerical_checks": 16,
            "physical_cases": 480,
            "no_reference_promotion": True,
            "no_next_experiment_or_V05": True,
        }
    )
