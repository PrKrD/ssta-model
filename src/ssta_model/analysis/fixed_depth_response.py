"""Paired V04-N contrasts and exact process allocation on observed footprints."""

import tomllib
from time import perf_counter

import matplotlib

matplotlib.use("Agg")

import matplotlib.pyplot as plt
import numpy as np
import xarray as xr
from scipy.sparse import load_npz

from ssta_model.accepted_history import atomic_json
from ssta_model.analysis import variability as stat
from ssta_model.analysis.fixed_depth_observations import O01
from ssta_model.analysis.historical_transport import REGION_NAMES, region_cells
from ssta_model.analysis.long_reference import json_finite, spectral_summary, stable_eof
from ssta_model.analysis.modern_circulation import quantiles
from ssta_model.argo_observations import write_dataset
from ssta_model.atmospheric_forcing_characterization import read
from ssta_model.fixed_depth_sensitivity import CONFIG, HEMISPHERES, OUT
from ssta_model.fixed_layer_baseline import PROCESSES
from ssta_model.prescribed_subsurface_experiment import DESTINATION, MONTHS, SOURCE_NAME


def projection(root, out, cells, active, original_operator, alt_operator):
    """Read one case at a time; save compact footprints and actual increments."""
    names = {
        "B0": (root / DESTINATION, "B0", original_operator),
        "B_control": (root / DESTINATION, "control", original_operator),
        "N0": (out, "L0", alt_operator),
        "N_control": (out, "L_control", alt_operator),
    }
    terms = [*PROCESSES, SOURCE_NAME, "numerical_residual"]
    history, increments = {}, {}
    for label, (base, phase, operator) in names.items():
        w = operator[cells].tocsr()
        norm = np.asarray(w.sum(axis=1)).ravel()
        assert (norm > 0).all() and w[:, ~active].nnz == 0
        means = np.zeros((60, len(cells)))
        changes = np.zeros((len(terms), *means.shape))
        for index, month in enumerate(MONTHS[1:]):
            seconds = (
                (month + 1).astype("datetime64[s]") - month.astype("datetime64[s]")
            ) / np.timedelta64(1, "s")
            offset = 0
            for h in HEMISPHERES:
                folder = base / phase / h / str(month)
                with xr.open_dataset(folder / "states.nc") as d:
                    np.testing.assert_equal(
                        d.time.values[-1], (month + 1).astype("datetime64[ns]")
                    )
                    values = d.temperature_anomaly.values[-1].ravel()
                    n = len(values)
                    use = active[offset : offset + n]
                    np.testing.assert_array_equal(np.isfinite(values), use)
                    part = w[:, offset : offset + n]
                    means[index] += (part @ np.where(use, values, 0)) / norm
                with xr.open_dataset(folder / "tendencies.nc") as d:
                    for k, term in enumerate(terms):
                        if term == SOURCE_NAME and term not in d:
                            assert label.endswith("control")
                            continue
                        flux = d[term].values.ravel()
                        assert np.isfinite(flux[use]).all()
                        changes[k, index] += (
                            (part @ np.where(use, flux, 0)) / norm * seconds / 86400
                        )
                offset += n
            assert offset == len(active)
        residual = float(np.max(abs(np.cumsum(changes.sum(axis=0), axis=0) - means)))
        assert residual < 60 * 3e-13, (label, residual)
        history[label] = means
        increments[label] = changes
        print(
            "V04-N projection:",
            label,
            "maximum reconstructed endpoint error",
            residual,
            flush=True,
        )
    return history, increments, terms


def original_classes(root, cells, area, lat, lon, depths, active):
    labels = ("shallow", "intermediate", "deep")
    groups = {
        name.lower().replace(" ", "_"): region_cells(lat, lon, name)
        for name in REGION_NAMES
    }
    for hemisphere, mask in (
        ("Gulf_Stream_front", (lat >= 30) & (lat <= 45) & (lon >= -80) & (lon < -40)),
        ("Kuroshio_front", (lat >= 25) & (lat <= 45) & (lon >= 125) & (lon < 170)),
        ("ACC_front", (lat >= -65) & (lat <= -45)),
    ):
        groups[hemisphere] = mask
    original, alternative = [np.digitize(d, [50.0, 150.0]) for d in depths]
    for i, name in enumerate(labels):
        groups["original_" + name] = original == i
        groups["alternative_" + name] = alternative == i
        for j, other in enumerate(labels):
            groups["transition_" + name + "_to_" + other] = (original == i) & (
                alternative == j
            )
    with xr.open_dataset(root / O01 / "native_overlap_geometry.nc") as overlap:
        rows, contribution = overlap.argo_cell.values, overlap.overlap_area.values
        parent = overlap.computational_flat_index.values
        assert active[parent].all()
        shapes = len(active) // 2
        e3 = overlap.E3_supported.values.astype(bool)
        core = np.bincount(rows, weights=contribution * e3, minlength=52200)[cells]
        groups["common_core"] = np.isclose(core, area, rtol=2e-13, atol=1e-5)
        groups["fringe_or_boundary"] = ~groups["common_core"]
        groups["wholly_unsupported"] = core == 0
        fast, rapid = np.zeros(len(rows), bool), np.zeros(len(rows), bool)
        base = root / "data/processed/cnes_cls22_candidate"
        for i, h in enumerate(HEMISPHERES):
            use = overlap.hemisphere.values == i
            with xr.open_dataset(base / f"supplied_{h}_native.nc") as d:
                speed = np.hypot(d.M_total_x.values, d.M_total_y.values) / d.H.values
                valid = d.active.values.astype(bool) & np.isfinite(speed)
                limit = quantiles(speed[valid], d.area.values[valid], [0.9])[0]
                fast[use] = (
                    speed.ravel()[overlap.native_flat_index.values[use]] >= limit
                )
            with xr.open_dataset(base / f"E3_{h}_coarse.nc") as d:
                valid = d.core.values.astype(bool) & np.isfinite(d["lambda"].values)
                lam = d["lambda"].values
                limit = quantiles(lam[valid], d.area.values[valid], [0.9])[0]
                rapid[use] = lam.ravel()[parent[use] - i * shapes] >= limit
        for label, use in [("high_current", fast), ("rapid_obduction", rapid)]:
            overlap_sum = np.bincount(
                rows, weights=contribution * use, minlength=52200
            )[cells]
            groups[label] = overlap_sum > 0.5 * area
    return groups


def temporal_correlation(a, b):
    a, b = stat.centre(a), stat.centre(b)
    numerator = np.mean(a * b, axis=0)
    denominator = np.sqrt(np.mean(a * a, axis=0) * np.mean(b * b, axis=0))
    return np.divide(
        numerator,
        denominator,
        out=np.full_like(numerator, np.nan),
        where=denominator > 0,
    )


def spatial_coherence(root, cells, area, records):
    """Keep the original O02 pairs and discard only endpoints lost in the paired support."""
    location = root / "runs/scientific_analysis/o02_statistical_evaluation"
    with xr.open_dataset(location / "common_grid_model.nc") as d:
        original_cells = d.cell.values
    position = {cell: i for i, cell in enumerate(cells)}
    lookup = np.array([position.get(cell, -1) for cell in original_cells])
    results = {}
    for path in sorted(location.glob("pairs_*.npz")):
        with np.load(path) as source:
            mapped = lookup[source["pairs"]]
            use = (mapped >= 0).all(axis=1)
            results[path.stem] = {
                name: stat.coherence(
                    values,
                    area,
                    mapped[use],
                    source["distance_km"][use],
                    source["direction"][use],
                    source["bin_edges_km"],
                )
                for name, values in records.items()
                if not name.endswith("operator")
            }
    assert results
    return results


def scientific_metrics(records, increments, terms, area, groups):
    variances = {name: v.var(axis=0) for name, v in records.items()}
    analogues = [("B0", "N0"), ("B_control", "N_control")]
    lags = {name: stat.acf(v, 1)[0][0] for name, v in records.items()}
    comparisons = [
        (model, target)
        for model in ["B0", "N0", "B_control", "N_control"]
        for target in ["Argo_B", "Argo_N"]
    ]
    result = {}
    covariance_fields = {}
    for b, n in analogues:
        shape = records[b].shape
        summed = stat.centre(records[b] + records[n])
        accumulated = np.cumsum(increments[n] - increments[b], axis=1)
        assert accumulated.shape[1:] == shape
        alloc = np.mean(summed[None, :] * accumulated, axis=1)
        np.testing.assert_allclose(
            alloc.sum(axis=0), variances[n] - variances[b], atol=2e-11, rtol=0
        )
        covariance_fields[b + "_to_" + n] = alloc
    correlations = {
        (m, t): temporal_correlation(records[m], records[t]) for m, t in comparisons
    }
    for name, use in groups.items():
        if not use.any():
            result[name] = {"cells": 0}
            continue
        w = area[use] / area[use].sum()
        means = {k: float(w @ v[use]) for k, v in variances.items()}
        result[name] = {
            "cells": int(use.sum()),
            "area_m2": float(area[use].sum()),
            "variance_K2": means,
            "sqrt_area_mean_variance_K": {
                k: float(np.sqrt(v)) for k, v in means.items()
            },
            "area_mean_local_SD_K": {
                k: float(w @ np.sqrt(v[use])) for k, v in variances.items()
            },
            "lag1": {
                k: float(
                    np.average(
                        v[use][np.isfinite(v[use])], weights=w[np.isfinite(v[use])]
                    )
                )
                if np.isfinite(v[use]).any()
                else None
                for k, v in lags.items()
            },
            "compared": {},
            "target_only_RMS_K": float(
                np.sqrt(
                    w
                    @ np.mean(
                        (records["Argo_N"][:, use] - records["Argo_B"][:, use]) ** 2,
                        axis=0,
                    )
                )
            ),
            "model_only_original_operator_RMS_K": float(
                np.sqrt(
                    w
                    @ np.mean(
                        (
                            records["N0_original_operator"][:, use]
                            - records["B0"][:, use]
                        )
                        ** 2,
                        axis=0,
                    )
                )
            ),
            "model_alt_evaluation_operator_RMS_K": float(
                np.sqrt(
                    w
                    @ np.mean(
                        (
                            records["N0"][:, use]
                            - records["N0_original_operator"][:, use]
                        )
                        ** 2,
                        axis=0,
                    )
                )
            ),
            "process_variance_change_allocation_K2": {
                k: dict(zip(terms, (v[:, use] @ w).tolist()))
                for k, v in covariance_fields.items()
            },
        }
        for m, t in comparisons:
            z = stat.variance_comparison(
                variances[m][use], variances[t][use], area[use]
            )
            z.pop("local_ratio")
            q = correlations[m, t][use]
            valid = np.isfinite(q)
            z["area_mean_local_temporal_correlation"] = (
                float(np.average(q[valid], weights=w[valid])) if valid.any() else None
            )
            result[name]["compared"][m + "_vs_" + t] = z
        if name in {"global", "north", "south", "original_deep"}:
            values = {
                k: v[:, use] for k, v in records.items() if not k.endswith("operator")
            }
            eofs = {k: stable_eof(v, area[use]) for k, v in values.items()}
            result[name]["leading_EOF_variance_fraction"] = {
                k: float(v["fractions"][0]) for k, v in eofs.items()
            }
            result[name]["EOF_agreement"] = {
                m + "_vs_" + t: stat.eof_similarity(eofs[m], eofs[t], area[use])
                for m, t in comparisons
            }
            result[name]["spectra"] = {
                k: spectral_summary(v, area[use])[0] for k, v in values.items()
            }
    return result, variances, covariance_fields


def figures(out, lon, lat, variances, metrics):
    plt.rcParams.update({"font.size": 9, "savefig.dpi": 220})
    labels = ["B0", "N0", "B_control", "N_control", "Argo_B", "Argo_N"]
    display = [
        "B0",
        "N0",
        "B0 control",
        "N0 control",
        "Argo bilinear",
        "Argo containing",
    ]
    colors = ["#245179", "#cc6129", "#668cb2", "#e99a6b", "#126b56", "#58a586"]
    fig, axs = plt.subplots(2, 1, figsize=(9.0, 6.4), layout="constrained")
    groups = ["global", "original_shallow", "original_intermediate", "original_deep"]
    x = np.arange(len(groups))
    for j, (k, label, c) in enumerate(zip(labels, display, colors)):
        axs[0].bar(
            x + (j - 2.5) * 0.13,
            [metrics[g]["variance_K2"][k] for g in groups],
            width=0.13,
            color=c,
            label=label,
        )
        spec = metrics["original_deep"]["spectra"][k]
        axs[1].plot(
            spec["frequency_cycles_per_year"][1:],
            spec["local_area_mean_density_K2_per_cycle_year"][1:],
            color=c,
            linestyle="--" if k in {"N0", "N_control", "Argo_N"} else "-",
            label=label,
        )
    axs[0].set(
        xticks=x,
        xticklabels=["All", "Shallow", "Intermediate", "Deep"],
        ylabel="Area-weighted local variance (K²)",
    )
    axs[0].legend(ncol=3, frameon=False, loc="lower center", bbox_to_anchor=(0.5, 1.01))
    axs[1].set(
        xlabel="Frequency (cycles per year)",
        ylabel="Local spectral density (K² per cycle/year)",
        title="Original deep class • 60 monthly samples",
    )
    for ax in axs:
        ax.spines[["top", "right"]].set_visible(False)
        ax.grid(axis="y", alpha=0.18)
    for ext in ("pdf", "png"):
        fig.savefig(out / f"amplitude_and_spectra.{ext}", bbox_inches="tight")
    plt.close(fig)
    fig, axs = plt.subplots(2, 1, figsize=(8.8, 6.7), layout="constrained")
    panels = [
        (
            variances["N0_original_operator"] - variances["B0"],
            "Model response on the fixed original operator",
        ),
        (
            variances["Argo_N"] - variances["Argo_B"],
            "Target-only change from linked native H",
        ),
    ]
    bound = max(np.quantile(abs(values), 0.98) for values, _ in panels)
    for ax, (values, title) in zip(axs, panels):
        plot = ax.scatter(
            lon,
            lat,
            c=values,
            vmin=-bound,
            vmax=bound,
            cmap="RdBu_r",
            s=3,
            linewidths=0,
            rasterized=True,
        )
        ax.set(xlim=(-180, 180), ylim=(-75, 75), ylabel="Latitude (°)", title=title)
        fig.colorbar(plot, ax=ax, label="Variance change (K²)", extend="both")
    axs[-1].set_xlabel("Longitude (°)")
    for ext in ("pdf", "png"):
        fig.savefig(out / f"paired_variance_changes.{ext}", bbox_inches="tight")
    plt.close(fig)


def analyze(root):
    started = perf_counter()
    out = root / OUT
    assert read(out / "production_complete.json")["accepted"] == 240
    cfg = tomllib.loads((root / CONFIG).read_text())
    folder = out / "analysis"
    folder.mkdir(exist_ok=False)
    with xr.open_dataset(out / "target.nc") as d:
        cells = d.paired_cell.values
        latitude = np.repeat(d.latitude.values, len(d.longitude))
        longitude = np.tile(d.longitude.values, len(d.latitude))
        lat, lon = latitude[cells], longitude[cells]
        ii = stat.calendar_window(d.time.values.astype("datetime64[M]"), "2008-02", 60)
        all_targets = d.potential_temperature_anomaly.values.reshape(2, 180, -1)[
            :, :, cells
        ]
        targets = all_targets[:, ii]
        depths = d.H_effective.values.reshape(2, -1)[:, cells]
    with xr.open_dataset(
        root / "data/processed/argo_fixed_layer/argo_fixed_layer_temperature.nc"
    ) as d:
        area = d.active_overlap_area.values.ravel()[cells]
    masks = []
    for h in HEMISPHERES:
        with xr.open_dataset(out / f"{h}_geometry.nc") as d:
            masks.append(d.active.values.ravel().astype(bool))
    active = np.concatenate(masks)
    original = load_npz(root / O01 / "model_volume_weights.npz")
    alternative = load_npz(out / "overlap_weights.npz")
    records, increments, terms = projection(
        root, out, cells, active, original, alternative
    )
    original_map = original[cells].tocsr()
    for label, phase in [("N0", "L0"), ("N_control", "L_control")]:
        fixed_operator = []
        for month in MONTHS[1:]:
            states = []
            for h in HEMISPHERES:
                with xr.open_dataset(out / phase / h / str(month) / "states.nc") as d:
                    states.append(d.temperature_anomaly.values[-1].ravel())
            fixed_operator.append(
                stat.aggregate_model(
                    original_map, np.concatenate(states)[None, :], active
                )[0]
            )
        records[label + "_original_operator"] = np.array(fixed_operator)
    records["Argo_B"], records["Argo_N"] = targets
    groups = original_classes(root, cells, area, lat, lon, depths, active)
    metrics, variances, cov_fields = scientific_metrics(
        records, increments, terms, area, groups
    )
    target_mse = np.mean((all_targets[1] - all_targets[0]) ** 2, axis=0)
    for group, mask in groups.items():
        if mask.any():
            metrics[group]["target_only_full_180_month_RMS_K"] = float(
                np.sqrt(np.average(target_mse[mask], weights=area[mask]))
            )
    for key in ["global", "original_deep"]:
        m = metrics[key]
        v = m["variance_K2"]
        gap = v["Argo_B"] - v["B0"]
        delta = v["N0_original_operator"] - v["B0"]
        m["original_gap_K2"] = gap
        m["fixed_operator_model_only_gap_fraction_closed"] = (
            delta / gap if gap > 0 else None
        )
        m["matched_pair_gap_change_K2"] = (v["Argo_B"] - v["B0"]) - (
            v["Argo_N"] - v["N0"]
        )
        m["model_only_material"] = (
            gap > 0 and delta / gap >= cfg["evaluation"]["material_gap_fraction"]
        )
    atomic_json(folder / "metrics.json", json_finite(metrics))
    atomic_json(
        folder / "spatial_coherence.json",
        json_finite(spatial_coherence(root, cells, area, records)),
    )
    names = list(records)
    write_dataset(
        xr.Dataset(
            {
                "temperature_anomaly": (
                    ("case", "month", "footprint"),
                    np.array(list(records.values())),
                    {"units": "K"},
                ),
                "variance": (
                    ("case", "footprint"),
                    np.array(list(variances.values())),
                    {"units": "K2"},
                ),
                "process_variance_change": (
                    ("transition", "process", "footprint"),
                    np.array(list(cov_fields.values())),
                    {"units": "K2"},
                ),
                "area": ("footprint", area),
                "original_H": ("footprint", depths[0]),
                "alternative_H": ("footprint", depths[1]),
            },
            coords={
                "case": names,
                "month": MONTHS[1:].astype("datetime64[ns]"),
                "footprint": cells,
                "latitude": ("footprint", lat),
                "longitude": ("footprint", lon),
                "process": terms,
                "transition": list(cov_fields),
            },
        ),
        folder / "paired_metrics.nc",
    )
    figures(folder, lon, lat, variances, metrics)
    atomic_json(
        folder / "complete.json",
        {
            "analysis_seconds": perf_counter() - started,
            "paired_footprints": int(len(cells)),
        },
    )
