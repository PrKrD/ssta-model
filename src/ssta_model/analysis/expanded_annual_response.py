"""O02-matched comparison of the one annual24 ocean trajectory."""

from time import perf_counter

import numpy as np
import xarray as xr
from scipy.sparse import load_npz

from ssta_model.analysis import variability as stat
from ssta_model.analysis.historical_transport import REGION_NAMES
from ssta_model.analysis.modern_circulation import domains
from ssta_model.analysis.recovered_baseline import case_summary
from ssta_model.argo_observations import write_dataset
from ssta_model.atmospheric_forcing_characterization import read, save
from ssta_model.data.prepare import checksum
from ssta_model.data.preview_history import BASELINE_MONTHS
from ssta_model.expanded_annual_forcing import (
    DESTINATION,
    accepted_path,
    archive,
    config,
)
from ssta_model.recovered_baseline import production_path
from ssta_model.statistical_evaluation import save_eof, small_metrics


def saved_basis(folder, treatment, region, name, cells):
    path = folder / f"eof_{treatment}_{region.replace(' ', '_')}_{name}.nc"
    with xr.open_dataset(path) as d:
        np.testing.assert_array_equal(d.cell.values, cells)
        return {
            "unit_pattern": d.area_unit_pattern.values,
            "pattern_K": d.amplitude_pattern_K.values,
        }


def analyze(root):
    started = perf_counter()
    base = root / DESTINATION
    assert read(base / "production_runtime.json")["complete"]
    assert read(base / "numerical_acceptance.json")["all_completed_checks_pass"]
    out = base / "response"
    if out.exists():
        raise FileExistsError("Preserve completed/partial response analysis")
    out.mkdir()
    archive(root, "response_analysis")
    old = root / "runs/scientific_analysis/o02_statistical_evaluation"
    with xr.open_dataset(old / "common_grid_model.nc") as d:
        original = d.temperature_anomaly.values
        area, cells = d.active_overlap_area.values, d.cell.values
        depth = d.H_m.values
        coords = {
            "cell": cells,
            "latitude": ("cell", d.latitude.values),
            "longitude": ("cell", d.longitude.values),
        }
        months = d.integration_month.values.astype("datetime64[M]")
        endpoints = d.time.values
    operator = load_npz(
        root
        / "runs/scientific_analysis/o01_argo_fixed_layer_observations/model_volume_weights.npz"
    )[cells].tocsr()
    active, native = [], []
    index = {}
    for h in ["north", "south"]:
        with xr.open_dataset(
            root / config(root)["inputs"]["reference"] / f"{h}_geometry_initial.nc"
        ) as g:
            aa = g.active.values.astype(bool)
            active.append(aa.ravel())
            initial = np.where(aa, 0.0, np.nan)
            write_dataset(
                xr.Dataset(
                    {"temperature_anomaly": (("latitude", "longitude"), initial)},
                    coords={"latitude": g.latitude, "longitude": g.longitude},
                    attrs={
                        "time": "1979-02-01T00:00:00",
                        "shared_initial_condition_for_model_and_control": "Exactly zero; subsequent model/control states evolve independently",
                    },
                ),
                out / f"initial_{h}.nc",
            )
        values = []
        for phase in ["model", "control"]:
            index[f"{phase}_{h}"] = [
                {
                    "time": "1979-02-01T00:00:00",
                    "path": str((out / f"initial_{h}.nc").relative_to(root)),
                    "selection": "temperature_anomaly",
                }
            ]
            for i in range(1, 61):
                p = accepted_path(root, phase, h, BASELINE_MONTHS[i]) / "states.nc"
                with xr.open_dataset(p) as d:
                    state = d.temperature_anomaly.values[-1]
                    assert (
                        state.dtype == np.dtype("f8")
                        and np.isfinite(state[aa]).all()
                        and np.isnan(state[~aa]).all()
                    )
                    assert d.time.values[-1] == (BASELINE_MONTHS[i] + 1).astype(
                        "datetime64[ns]"
                    )
                    if phase == "model":
                        values.append(state.ravel())
                index[f"{phase}_{h}"].append(
                    {
                        "time": str((BASELINE_MONTHS[i] + 1).astype("datetime64[s]")),
                        "path": str(p.relative_to(root)),
                        "selection": "last completed state",
                    }
                )
        native.append(np.asarray(values))
    value = stat.aggregate_model(
        operator, np.concatenate(native, axis=1), np.concatenate(active)
    )
    assert value.shape == original.shape == (60, 22052)
    save(
        base / "monthly_state_index.json",
        {
            "states_per_hemisphere_and_phase": 61,
            "initial_state_is_explicit_float64_zero": True,
            "no_duplicate_full_monthly_trajectory_cube": True,
            "index": index,
        },
    )
    write_dataset(
        xr.Dataset(
            {"temperature_anomaly": (("time", "cell"), value)},
            coords={
                **coords,
                "time": endpoints,
                "integration_month": ("time", months.astype(str)),
            },
            attrs={
                "units": "K",
                "operator": "Unchanged O01 sparse physical overlap volumes; all60completed endpoints; initialization excluded",
            },
        ),
        out / "common_grid_model.nc",
    )
    with xr.open_dataset(
        root
        / "data/processed/argo_fixed_layer/potential_temperature/argo_fixed_layer_potential_temperature.nc"
    ) as d:
        mask = d.joint_support.values == 1
        np.testing.assert_array_equal(np.flatnonzero(mask), cells)
        om = d.time.values.astype("datetime64[M]")
        obs = d.theta_prime_candidate.values[:, mask]
    records = {
        "V02R": (original, months),
        "V03B2": (value, months),
        "Argo_A": (
            obs[stat.calendar_window(om, "2008-02", 60)],
            om[stat.calendar_window(om, "2008-02", 60)],
        ),
        "Argo_B": (
            obs[stat.calendar_window(om, "2013-02", 60)],
            om[stat.calendar_window(om, "2013-02", 60)],
        ),
    }
    regions = {
        k: v.ravel()[cells]
        for k, v in domains(np.arange(-64.5, 80), np.arange(-179.5, 180)).items()
    }
    oldsummary, oldeofs = (
        read(old / "regional_statistics.json"),
        read(old / "eof_statistics.json"),
    )
    oldproj, oldcoherence = (
        read(old / "observed_basis_projections.json"),
        read(old / "spatial_coherence.json"),
    )
    summary, eofs, similarity, projections, comparisons, sensitivity, coherence = (
        {},
        {},
        {},
        {},
        {},
        {},
        {},
    )
    maps = {}
    for treatment in ["primary", "calendar_removed"]:
        seasonal = treatment == "calendar_removed"
        (
            summary[treatment],
            eofs[treatment],
            similarity[treatment],
            projections[treatment],
            comparisons[treatment],
        ) = {}, {}, {}, {}, {}
        for region in REGION_NAMES:
            use = regions[region]
            aa = area[use]
            summary[treatment][region] = {
                "V02R": oldsummary[treatment][region]["model"],
                "Argo_A": oldsummary[treatment][region]["Argo_A"],
                "Argo_B": oldsummary[treatment][region]["Argo_B"],
            }
            result = stat.amplitude(value[:, use], aa, months, seasonal)
            summary[treatment][region]["V03B2"] = result["summary"]
            y = stat.centre(value[:, use], months, seasonal)
            eigen = stat.eof(y, aa)
            eofs[treatment][region] = {
                "V03B2": save_eof(
                    out, treatment, region, "V03B2", eigen, coords, use, months
                ),
                "V02R": oldeofs[treatment][region]["model"],
                "Argo_A": oldeofs[treatment][region]["Argo_A"],
                "Argo_B": oldeofs[treatment][region]["Argo_B"],
            }
            similarity[treatment][region] = {
                name: stat.eof_similarity(
                    eigen,
                    saved_basis(
                        old,
                        treatment,
                        region,
                        "model" if name == "V02R" else name,
                        cells[use],
                    ),
                    aa,
                )
                for name in ["V02R", "Argo_A", "Argo_B"]
            }
            observed = saved_basis(old, treatment, region, "observed_basis", cells[use])
            projection = stat.project(y, observed, aa)
            projection.pop("scores_K")
            projections[treatment][region] = {
                "V03B2": projection,
                "V02R": oldproj[treatment][region]["model"],
                "Argo_A": oldproj[treatment][region]["Argo_A"],
                "Argo_B": oldproj[treatment][region]["Argo_B"],
            }
            comparisons[treatment][region] = {}
            for name in ["V02R", "Argo_A", "Argo_B"]:
                x, mm = records[name]
                vo = np.var(stat.centre(x[:, use], mm, seasonal), axis=0)
                comparison = stat.variance_comparison(result["local_variance"], vo, aa)
                ratio = comparison.pop("local_ratio")
                comparisons[treatment][region][name] = comparison
                if region == "Global":
                    maps[f"{treatment}_ratio_to_{name}"] = ("cell", ratio)
            if region == "Global":
                maps[f"{treatment}_local_variance_K2"] = (
                    "cell",
                    result["local_variance"],
                )
                maps[f"{treatment}_local_acf"] = (
                    ("lag", "cell"),
                    result["local_acf"][[0, 2, 5]],
                )
            sensitivity[f"{treatment} / {region} / exclude_first12"] = {
                name: small_metrics(x[12:, use], aa, mm[12:], seasonal)
                for name, (x, mm) in records.items()
            }
        coherence[treatment] = {}
        for basin in REGION_NAMES[3:]:
            with np.load(old / f"pairs_{basin.replace(' ', '_')}.npz") as p:
                new = stat.coherence(
                    stat.centre(value, months, seasonal),
                    area,
                    p["pairs"],
                    p["distance_km"],
                    p["direction"],
                    p["bin_edges_km"],
                )
            coherence[treatment][basin] = {
                "V03B2": new,
                "V02R": oldcoherence[basin][treatment]["model"],
                "Argo_A": oldcoherence[basin][treatment]["Argo_A"],
                "Argo_B": oldcoherence[basin][treatment]["Argo_B"],
            }
    context = {
        name: {
            key: small_metrics(x[:, use], area[use], mm)
            for key, (x, mm) in records.items()
        }
        for name, use in {
            "H_lt50": depth < 50,
            "H_50_150": (depth >= 50) & (depth < 150),
            "H_ge150": depth >= 150,
        }.items()
    }
    for name, obj in [
        ("regional_statistics", summary),
        ("eof_statistics", eofs),
        ("eof_similarity", similarity),
        ("observed_basis_projections", projections),
        ("variance_comparisons", comparisons),
        ("sensitivities", sensitivity),
        ("spatial_coherence", coherence),
        ("H_context", context),
    ]:
        save(out / f"{name}.json", obj)
    write_dataset(
        xr.Dataset(
            maps,
            coords={**coords, "lag": [1, 3, 6]},
            attrs={
                "units": "K2 for variance; dimensionless correlation and ratio",
                "normalization": "UnchangedO02population1/N;local temporal mean; optional own-window calendar removal",
            },
        ),
        out / "statistical_maps.nc",
    )
    budgets, numerical = physical_budgets(root)
    save(out / "physical_budgets.json", budgets)
    save(out / "numerical_verification.json", numerical)
    save(
        out / "reused_observational_evidence.json",
        {
            "O02_source": str(old.relative_to(root)),
            "Argo_record_copied": False,
            "observed_basis_reestimated": False,
            "spatial_pairs_resampled": False,
            "sampling_ranges": read(old / "sampling_windows.json"),
            "O02_integrity_sha256": checksum(old / "integrity.json"),
        },
    )
    figures(
        out, summary, eofs, similarity, projections, coherence, budgets, records, area
    )
    save(
        out / "analysis_runtime.json",
        {
            "seconds": perf_counter() - started,
            "complete": True,
            "four_figure_families": True,
        },
    )
    return summary["primary"]["Global"]


def physical_budgets(root):
    budgets, numerical = {}, []
    for name in ["V02R", "V03B2"]:
        budgets[name] = {}
        for phase in ["model", "control"]:
            total = {}
            runtime = 0.0
            for h in ["north", "south"]:
                for i in range(1, 61):
                    p = (
                        production_path(root, phase, h, BASELINE_MONTHS[i])
                        if name == "V02R"
                        else accepted_path(root, phase, h, BASELINE_MONTHS[i])
                    )
                    checked = case_summary(p)
                    if name == "V03B2":
                        numerical.append(
                            {
                                k: v
                                for k, v in checked.items()
                                if k not in ["budget", "performance"]
                            }
                            | {"performance": checked["performance"]}
                        )
                    runtime += checked["performance"]["integration_seconds"]
                    for label, obj in [
                        ("budget", read(p / "budget.json")),
                        ("boundary", read(p / "physical_exchange.json")),
                    ]:
                        for key, value in obj.items():
                            if key.endswith("_J") and isinstance(value, (int, float)):
                                total[label + " / " + key] = (
                                    total.get(label + " / " + key, 0.0) + value
                                )
            budgets[name][phase] = {
                "integrated_J": total,
                "integration_loop_seconds": runtime,
            }
    return budgets, numerical


def figures(
    out, summary, eofs, similarity, projections, coherence, budgets, records, area
):
    import matplotlib

    matplotlib.use("Agg")
    import matplotlib.pyplot as plt

    labels = ["V02R", "V03B2", "Argo_A", "Argo_B"]
    colors = ["#547590", "#c36c34", "#4b8b63", "#9c73a6"]
    fig, axes = plt.subplots(1, 2, figsize=(11, 4))
    for j, key in enumerate(["area_mean_local_variance_K2", "area_mean_local_std_K"]):
        axes[j].bar(
            labels, [summary["primary"]["Global"][n][key] for n in labels], color=colors
        )
        axes[j].set_ylabel("K²" if j == 0 else "K")
        axes[j].set_title(
            "Local temporal variance"
            if j == 0
            else "Mean local temporal standard deviation"
        )
    families = [fig]
    fig, axes = plt.subplots(1, 2, figsize=(11, 4))
    for n, c in zip(labels, colors):
        e = eofs["primary"]["Global"][n]
        axes[0].plot(np.arange(1, 6), e["eigenvalues"][:5], "o-", label=n, color=c)
        axes[1].plot(
            np.arange(1, 6), np.cumsum(e["fractions"][:5]), "o-", label=n, color=c
        )
    axes[0].set_ylabel("Covariance eigenvalue K²")
    axes[1].set_ylabel("Cumulative variance fraction")
    axes[0].legend()
    families.append(fig)
    fig, axes = plt.subplots(1, 2, figsize=(11, 4))
    for n, c in zip(labels, colors):
        axes[0].plot(
            np.arange(1, 13),
            summary["primary"]["Global"][n]["area_mean_local_acf"],
            label=n,
            color=c,
        )
        bins = coherence["primary"]["North Atlantic"][n]["all"]
        axes[1].plot(
            [(b["low_km"] + b["high_km"]) / 2 for b in bins],
            [b["correlation"] for b in bins],
            "o-",
            label=n,
            color=c,
        )
    axes[0].set(xlabel="Lag months", ylabel="Mean local temperature correlation")
    axes[1].set(xlabel="Distance km", ylabel="North Atlantic temperature correlation")
    axes[0].legend()
    families.append(fig)
    fig, axes = plt.subplots(1, 2, figsize=(11, 4))
    for n, c in zip(labels[:2], colors):
        x = records[n][0]
        axes[0].plot(np.arange(1, 61), x @ (area / area.sum()), label=n, color=c)
    keys = [
        "atmospheric_forcing_J",
        "ekman_mean_gradient_J",
        "air_sea_damping_J",
        "horizontal_advective_flux_J",
        "advection_divergence_correction_J",
        "obduction_damping_J",
    ]
    for j, n in enumerate(labels[:2]):
        b = budgets[n]["model"]["integrated_J"]
        axes[1].bar(
            np.arange(len(keys)) + (j - 0.5) * 0.35,
            [b.get("budget / " + k, 0) / 1e21 for k in keys],
            width=0.35,
            label=n,
        )
    axes[0].set(
        xlabel="Completed integration month", ylabel="Combined-domain regional mean K"
    )
    axes[0].legend()
    axes[1].set_xticks(
        np.arange(len(keys)),
        ["Atmos", "Ekman", "Damping", "Adv flux", "Div corr", "Vertical"],
        rotation=30,
    )
    axes[1].set_ylabel("Integrated 10²¹ J")
    axes[1].legend()
    families.append(fig)
    for i, fig in enumerate(families, 1):
        fig.suptitle("V03-B2 annual24 sensitivity · unchanged O02 support")
        fig.tight_layout()
        fig.savefig(out / f"figure_{i}.png", dpi=160)
        fig.savefig(out / f"figure_{i}.pdf")
        plt.close(fig)
