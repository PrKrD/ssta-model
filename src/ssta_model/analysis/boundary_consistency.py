"""S05 source and bounded-preflight diagnostics; never imply five-year results."""

import csv
import json
from pathlib import Path

import numpy as np
import xarray as xr

from ssta_model.analysis.historical_transport import (
    REGION_NAMES,
    metrics,
    region_cells,
    samples,
)
from ssta_model.analysis.historical_transport_audit import DESTINATION as S03
from ssta_model.analysis.historical_transport_audit import duration_seconds
from ssta_model.analysis.transport_tendencies import weighted, write_csv
from ssta_model.boundary_consistency import DESTINATION, write_json
from ssta_model.data.prepare import checksum
from ssta_model.data.preview_history import BASELINE_MONTHS
from ssta_model.historical_transport import load_context, verify_records


def analyse(root):
    root = Path(root)
    output = root / DESTINATION
    destination = output / "diagnostics"
    if destination.exists():
        raise FileExistsError("Completed diagnostics preserved")
    source = json.loads((output / "source_provenance.json").read_text())
    verify_records(output, source["products"])
    pre = json.loads((output / "preflight.json").read_text())
    verify_records(output / pre["directory"], pre["products"])
    destination.mkdir()
    datasets = []
    direct = []
    for h in ["north", "south"]:
        with xr.open_dataset(output / f"{h}_sources.nc") as ds:
            datasets.append(ds.load())
        with xr.open_dataset(root / S03 / f"{h}_audit.nc") as ds:
            direct.append(ds.open_inflow.values)
    values = {
        name: np.concatenate([d[name].values for d in datasets], axis=1)
        for name in ["original", "corrected", "correction", "corrected_direct_inflow"]
    }
    values["original_direct_inflow"] = np.concatenate(direct, axis=1)
    lat = np.concatenate([d.latitude.values for d in datasets])
    lon = np.concatenate([d.longitude.values for d in datasets])
    area = np.concatenate([d.area.values for d in datasets])
    interior = np.concatenate([d.interior.values == 1 for d in datasets])
    rows = []
    for scope, mask in [
        ("supported", np.ones(len(area), bool)),
        ("interior", interior),
        ("boundary_influenced", ~interior),
    ]:
        for region in REGION_NAMES:
            selected = mask & region_cells(lat, lon, region)
            if not selected.any():
                continue
            for season in ["all", "winter"]:
                sample = samples(BASELINE_MONTHS[1:], lat[selected], season)
                w = np.broadcast_to(area[selected], sample.shape) * sample
                for name in ["original", "corrected", "correction"]:
                    v = values[name][:, selected]
                    mean = weighted(v, w)
                    cell_mean = np.sum(v * sample, axis=0) / sample.sum(axis=0)
                    cell_var = np.sum(
                        (v - cell_mean) ** 2 * sample, axis=0
                    ) / sample.sum(axis=0)
                    row = dict(
                        scope=scope,
                        region=region,
                        season=season,
                        source=name,
                        mean_K_day=mean * 86400,
                        pooled_rms_K_day=np.sqrt(weighted(v * v, w)) * 86400,
                        pooled_std_K_day=np.sqrt(weighted((v - mean) ** 2, w)) * 86400,
                        mean_local_temporal_std_K_day=weighted(
                            np.sqrt(cell_var), area[selected]
                        )
                        * 86400,
                        minimum_K_day=float(v[sample].min() * 86400),
                        maximum_K_day=float(v[sample].max() * 86400),
                        calendar_integrated_signed_area_mean_K=weighted(
                            np.sum(v * duration_seconds()[:, None] * sample, axis=0),
                            area[selected],
                        ),
                        calendar_integrated_absolute_area_mean_K=weighted(
                            np.sum(
                                abs(v) * duration_seconds()[:, None] * sample, axis=0
                            ),
                            area[selected],
                        ),
                        affected_area_time_fraction=float(
                            np.sum(w * (abs(values["correction"][:, selected]) > 1e-18))
                            / w.sum()
                        ),
                        direct_inflow_mean_K_day=None
                        if name == "correction"
                        else weighted(values[name + "_direct_inflow"][:, selected], w)
                        * 86400,
                    )
                    rows.append(row)
    write_csv(destination / "source_summary.csv", rows)
    convergence = list(csv.DictReader((output / "convergence_statistics.csv").open()))
    for row in convergence:
        for k in ["rms_K", "p95_K", "p99_K", "maximum_K"]:
            row[k] = float(row[k])
    bounded_comparisons(root, destination, pre)
    source_figures(root, destination, datasets, convergence)
    verify_records(root, json.loads((output / "preservation_before.json").read_text()))
    write_json(
        destination / "provenance.json",
        {
            "interpretation": "Corrected source diagnostics and bounded numerical gate only; no five-year S05 trajectories or performance estimates",
            "source_provenance_sha256": checksum(output / "source_provenance.json"),
            "preflight_sha256": checksum(output / "preflight.json"),
            "code_sha256": {
                str(Path(__file__).resolve().relative_to(root)): checksum(
                    Path(__file__)
                )
            },
            "products": {
                p.name: checksum(p) for p in destination.iterdir() if p.is_file()
            },
        },
    )


def bounded_comparisons(root, destination, pre):
    """Common S02 viewer-footprint estimator on two-month warm starts only.

    These tables cannot replace the requested, numerically gated five-year study.
    Global rows are omitted if either hemisphere failed, never silently reweighted.
    """
    context = load_context(root)
    area = np.load(context["cache"] / "display_area.npy")
    with xr.open_dataset(
        root / "runs/scientific_analysis/s04_blended_advection/comparison.nc"
    ) as ds:
        reference = ds.load()
    lat, lon = reference.latitude.values, reference.longitude.values
    output = root / DESTINATION
    rows, unavailable = [], []
    for variant, label in [("a", "s02_a"), ("b", "b"), ("c", "c")]:
        alpha = {"a": 1.0, "b": 0.25, "c": 0.5}[variant]
        for first in [1, 51]:
            window = str(BASELINE_MONTHS[first])
            base = reference.temperature.sel(experiment="baseline").values[
                first : first + 2
            ]
            era = reference.ERA5.values[first : first + 2]
            models = {
                ("original", 3.0): reference.temperature.sel(experiment=label).values[
                    first : first + 2
                ]
            }
            for source in ["original", "corrected"]:
                for days in [3.0, 1.0, 0.5]:
                    if (source, days) in models:
                        continue
                    fields = np.zeros_like(base)
                    paths = [
                        output
                        / pre["directory"]
                        / f"{variant}_{h}_{window}_{source}_{days}.nc"
                        for h in context["hemispheres"]
                    ]
                    if not all(p.is_file() for p in paths):
                        unavailable.append(
                            dict(
                                variant=variant,
                                window=window,
                                source=source,
                                days=days,
                                reason="Rejected hemisphere solve; no global or basin performance estimate",
                            )
                        )
                        continue
                    for (h, item), path in zip(context["hemispheres"].items(), paths):
                        with xr.open_dataset(path) as ds:
                            state = ds.sst_anomaly.values[1:]
                        fields += np.stack(
                            [
                                item["weights"]
                                @ np.where(item["data"]["active"], s, 0).ravel()
                                for s in state
                            ]
                        )
                    np.divide(fields, area[None], out=fields, where=area[None] > 0)
                    fields[:, area <= 0] = np.nan
                    models[source, days] = fields
            for (source, days), model in models.items():
                for region in REGION_NAMES:
                    selected = region_cells(lat, lon, region)
                    sample = np.ones((2, int(selected.sum())), bool)
                    stats, *_ = metrics(
                        model[:, selected],
                        era[:, selected],
                        base[:, selected],
                        area[selected],
                        sample,
                    )
                    matched = models.get(("original", days))
                    rows.append(
                        dict(
                            variant=variant,
                            alpha=alpha,
                            window=window,
                            months=2,
                            source=source,
                            days=days,
                            scope="full_active_viewer",
                            region=region,
                            interpretation="BOUNDED PREFLIGHT; not five-year skill",
                            **stats,
                            difference_from_matched_original_rms_K=None
                            if matched is None
                            else float(
                                np.sqrt(
                                    weighted(
                                        (model[:, selected] - matched[:, selected])
                                        ** 2,
                                        np.broadcast_to(area[selected], sample.shape),
                                    )
                                )
                            ),
                        )
                    )
    write_csv(destination / "bounded_matched_statistics.csv", rows)
    write_csv(destination / "bounded_unavailable.csv", unavailable)


def source_figures(root, destination, datasets, convergence):
    import matplotlib

    matplotlib.use("Agg")
    import matplotlib.pyplot as plt

    plt.rcParams.update({"font.size": 9, "savefig.dpi": 220})

    def save(fig, name):
        fig.savefig(destination / f"{name}.png", bbox_inches="tight")
        fig.savefig(destination / f"{name}.pdf", bbox_inches="tight")
        plt.close(fig)

    mean_limit = max(
        float(abs(d[k].values).max() * 86400)
        for d in datasets
        for k in ["original_mean", "corrected_mean"]
    )
    rms_limit = max(
        float(d[k].values.max() * 86400)
        for d in datasets
        for k in ["original_rms", "corrected_rms"]
    )
    fig, axes = plt.subplots(2, 4, figsize=(16, 7), layout="constrained")
    for j, d in enumerate(datasets):
        for ax, key in zip(
            axes[j],
            ["original_mean", "corrected_mean", "original_rms", "corrected_rms"],
        ):
            rms = key.endswith("rms")
            limit = rms_limit if rms else mean_limit
            sc = ax.scatter(
                (d.longitude.values + 180) % 360 - 180,
                d.latitude.values,
                c=d[key].values * 86400,
                s=0.8,
                rasterized=True,
                cmap="viridis" if rms else "RdBu_r",
                vmin=0 if rms else -limit,
                vmax=limit,
            )
            ax.set(
                title=f"{'North' if j == 0 else 'South'} · {key.replace('_', ' ')}",
                xlabel="Longitude (°E)",
                ylabel="Latitude (°N)",
            )
            fig.colorbar(sc, ax=ax, label="K/day")
    fig.suptitle(
        "Historical advection · original versus historical-consistent inflow · common scales"
    )
    save(fig, "01_source_mean_rms")
    fig, axes = plt.subplots(2, 2, figsize=(12, 7), layout="constrained")
    limit = max(float(abs(d.correction_mean.values).max() * 86400) for d in datasets)
    for j, d in enumerate(datasets):
        for ax, v, title, lo, hi, cmap in [
            (
                axes[j, 0],
                d.correction_mean.values * 86400,
                "Signed mean correction",
                -limit,
                limit,
                "RdBu_r",
            ),
            (
                axes[j, 1],
                np.mean(abs(d.correction.values) > 1e-18, axis=0),
                "Fraction of months affected",
                0,
                1,
                "viridis",
            ),
        ]:
            sc = ax.scatter(
                (d.longitude.values + 180) % 360 - 180,
                d.latitude.values,
                c=v,
                s=1,
                rasterized=True,
                vmin=lo,
                vmax=hi,
                cmap=cmap,
            )
            ax.set(title=title, xlabel="Longitude (°E)", ylabel="Latitude (°N)")
            fig.colorbar(sc, ax=ax, label="K/day" if lo < 0 else "Fraction")
    fig.suptitle(
        "Boundary correction support · original graph, masks and outflow retained"
    )
    save(fig, "02_correction_support")
    local = list(csv.DictReader((root / DESTINATION / "source_locations.csv").open()))
    ids = []
    for selection, hemisphere in [
        ("principal_extreme", "north"),
        ("a_negative", "north"),
        ("a_positive", "south"),
        ("a_negative", "south"),
    ]:
        match = next(
            (
                r
                for r in local
                if selection in r["selection"] and r["hemisphere"] == hemisphere
            ),
            None,
        )
        if match is not None and match["id"] not in ids:
            ids.append(match["id"])
    fig, axes = plt.subplots(
        len(ids), 2, figsize=(13, 3 * len(ids)), layout="constrained", squeeze=False
    )
    for j, identifier in enumerate(ids):
        records = [r for r in local if r["id"] == identifier]
        months = np.array([r["month"] for r in records], dtype="datetime64[M]")
        for name in ["original", "corrected"]:
            axes[j, 0].plot(
                months, [float(r[name + "_K_day"]) for r in records], label=name
            )
            axes[j, 1].plot(
                months, [float(r[name + "_cumulative_K"]) for r in records], label=name
            )
        axes[j, 0].set(title=identifier + " · historical source", ylabel="K/day")
        axes[j, 1].set(
            title="Exact prescribed-source integral before balancing", ylabel="K"
        )
        for ax in axes[j]:
            ax.legend()
            ax.grid(alpha=0.2)
    save(fig, "03_representative_sources")
    cases = sorted({(r["variant"], r["hemisphere"], r["window"]) for r in convergence})
    fig, axes = plt.subplots(1, 3, figsize=(16, 7), layout="constrained")
    labels = [f"{v.upper()} {h[0].upper()} {w}" for v, h, w in cases]
    for ax, key, title, threshold in zip(
        axes,
        ["rms_K", "p99_K", "maximum_K"],
        ["Area-weighted RMS", "Area-weighted p99", "Maximum local difference"],
        [0.005, 0.01, 0.05],
    ):
        for source, offset in [("corrected", -0.15), ("original", 0.15)]:
            for comparison, marker, color in [
                ("3_minus_1", "o", "tab:blue"),
                ("1_minus_half", "s", "tab:orange"),
                ("3_minus_half", "^", "tab:green"),
            ]:
                vals = [
                    next(
                        (
                            r[key]
                            for r in convergence
                            if (r["variant"], r["hemisphere"], r["window"]) == case
                            and r["source"] == source
                            and r["comparison"] == comparison
                            and r["scope"] == "full_active"
                        ),
                        np.nan,
                    )
                    for case in cases
                ]
                ax.scatter(
                    vals,
                    np.arange(len(cases)) + offset,
                    marker=marker,
                    color=color,
                    facecolors="none" if source == "original" else color,
                    label=source + " " + comparison,
                    s=35,
                )
        ax.axvline(
            threshold, color="red", linestyle="--", label="Predeclared criterion"
        )
        ax.set(
            yticks=np.arange(len(cases)), yticklabels=labels, xlabel="K", title=title
        )
        ax.grid(alpha=0.2)
    axes[-1].legend(fontsize=7, loc="best")
    fig.suptitle(
        "Bounded two-month checks only · missing marks denote rejected solves, not zero error"
    )
    save(fig, "04_local_convergence")
