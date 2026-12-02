"""V01 static completions: total-current gap sensitivity and boundary attribution."""

import csv

import numpy as np
import xarray as xr

from ssta_model.analysis.transport_gap_feasibility import face_error
from ssta_model.analysis.transport_tendencies import write_csv
from ssta_model.boundary_consistency import write_json
from ssta_model.historical_transport import load_context


def run(root, out):
    folder = out / "diagnostic_completion"
    folder.mkdir(exist_ok=False)
    context = load_context(root)
    support = []
    openrows = []
    with xr.open_dataset(out / "coverage/native_masks.nc") as ds:
        native = ds.load()
    for h, item in context["hemispheres"].items():
        data = item["data"]
        lat = native.latitude.values
        ids = np.flatnonzero(lat >= 20) if h == "north" else np.flatnonzero(lat <= -20)
        mapping = data["native_mapping"]
        active = native.active.values[ids] == 1
        core = native.native_core.values[ids] == 1
        area = native.area.values[ids]
        with xr.open_dataset(out / "coverage" / f"coarse_{h}_masks.nc") as ds:
            child = ds.all_child_core.values == 1
            known_child_lost = core & ~child.ravel()[mapping]
            known_child_lost_final = core & ~data["core"].ravel()[mapping]
            supported = np.bincount(
                mapping[active],
                weights=area[active] * core[active],
                minlength=data["active"].size,
            ).reshape(data["active"].shape)
            discarded = np.where(data["core"], 0.0, supported)
            xr.Dataset(
                {
                    "native_supported_child_area_m2": (
                        ("latitude", "longitude"),
                        supported,
                    ),
                    "supported_child_area_excluded_from_final_core_m2": (
                        ("latitude", "longitude"),
                        discarded,
                    ),
                },
                coords={"latitude": data["latitude"], "longitude": data["longitude"]},
                attrs={
                    "status": "Offline existing-supported-child accounting; no partially supported parent activated"
                },
            ).to_netcdf(folder / f"{h}_native_child_losses.nc")
            support.append(
                {
                    "hemisphere": h,
                    "native_core_area_m2": float(area[core].sum()),
                    "known_native_core_area_lost_by_complete_child_rule_m2": float(
                        area[known_child_lost].sum()
                    ),
                    "known_native_core_area_lost_by_all_coarse_rules_m2": float(
                        area[known_child_lost_final].sum()
                    ),
                    "fraction_active_area_lost_by_complete_child_rule": float(
                        area[known_child_lost].sum()
                        / data["area"][data["active"]].sum()
                    ),
                }
            )
        with xr.open_dataset(out / "coverage" / f"coarse_{h}_faces.nc") as ds:
            outside = ds.open_outside.values
            outside_lat = ds.latitude.values[outside // len(ds.longitude)]
            domain = abs(outside_lat) <= min(abs(ds.latitude.values)) + 0.5 + 1e-8
            for label, use in [
                ("geographic_domain_fringe", domain),
                ("internal_source_or_stencil_fringe", ~domain),
            ]:
                f = ds.open_outward_m3_s.values[use]
                openrows.append(
                    {
                        "hemisphere": h,
                        "category": label,
                        "faces": int(use.sum()),
                        "geometric_length_m": float(
                            ds.open_geometric_length_m.values[use].sum()
                        ),
                        "inflow_m3_s": float(-np.minimum(f, 0).sum()),
                        "outflow_m3_s": float(np.maximum(f, 0).sum()),
                        "net_outward_m3_s": float(f.sum()),
                        "definition": "Same original paint-audit band: outside core neighbour latitude within one coarse cell of innermost extratropical centre. This is the computational geographic buffer, not a new velocity field.",
                    }
                )
    write_csv(folder / "coarsening_child_losses.csv", support)
    write_csv(folder / "open_boundary_origins.csv", openrows)
    errors = []
    geo = list(csv.DictReader((out / "gaps/withheld_error.csv").open()))
    with xr.open_dataset(
        root / "data/processed/mean_circulation_era5_1979_2025.nc"
    ) as d:
        c = d[["u_Ek", "v_Ek"]].load()
    for path in (out / "gaps").glob("withheld_*.nc"):
        with xr.open_dataset(path) as ds:
            ue = c.u_Ek.sel(latitude=ds.latitude, longitude=ds.longitude).values
            ve = c.v_Ek.sel(latitude=ds.latitude, longitude=ds.longitude).values
            values = face_error(
                ds.H.values,
                ds.original_u.values + ue,
                ds.original_v.values + ve,
                ds.candidate_u.values + ue,
                ds.candidate_v.values + ve,
                ds.latitude.values,
                ds.longitude.values,
            )
            parts = path.stem.split("_")
            centre = float(parts[2])
            width = int(parts[3])
            row = {
                "centre_longitude": centre,
                "width_source_cells": width,
                "width_degrees": width * 0.5,
                **values,
            }
            errors.append(row)
            old = next(
                v
                for v in geo
                if float(v["centre_longitude"]) == centre
                and int(v["width_source_cells"]) == width
            )
            np.testing.assert_allclose(
                values["horizontal_divergence_RMS_error_m3_s"],
                float(old["horizontal_divergence_RMS_error_m3_s"]),
                rtol=1e-12,
                atol=1e-9,
            )
    errors.sort(key=lambda v: (v["centre_longitude"], v["width_source_cells"]))
    write_csv(folder / "total_mean_circulation_withheld_errors.csv", errors)
    write_json(
        folder / "definitions.json",
        {
            "gap_components": "Initial gap CSV measures geostrophic component alone; this supplement adds unchanged original mean Ekman before computing actual paired up/down errors. Linear face/divergence errors agree; positive/negative-part exchange need not. No new reconstruction or trajectory.",
            "solver_recording_limit": "All real process B calls used the unchanged physical stepper guards. Diffusion per-step solver summaries are retained; the first A4 observer retained exact heat ledgers and enforced guards but did not persist per-B CG summaries. No unrecorded maxima are inferred.",
            "snapshot_timestamps": "Intermediate real snapshots are labelled to nearest second; exact floating step durations are retained in budgets. Monthly/final endpoints are exact; all process sources are time invariant/zero.",
        },
    )
    import matplotlib

    matplotlib.use("Agg")
    import matplotlib.pyplot as plt

    fig, axes = plt.subplots(1, 2, figsize=(11, 3.8), layout="constrained")
    for centre in [-40.0, -160.0]:
        rows = [v for v in errors if v["centre_longitude"] == centre]
        x = [v["width_degrees"] for v in rows]
        axes[0].plot(
            x,
            [
                100
                * v["horizontal_divergence_RMS_error_m3_s"]
                / v["reference_divergence_RMS_m3_s"]
                for v in rows
            ],
            "o-",
            label=f"{centre}°",
        )
        axes[1].plot(
            x,
            [v["upward_exchange_RMS_error_m3_s"] / 1e3 for v in rows],
            "o-",
            label=f"{centre}° upward",
        )
        axes[1].plot(
            x,
            [v["downward_exchange_RMS_error_m3_s"] / 1e3 for v in rows],
            "s--",
            label=f"{centre}° downward",
        )
    axes[0].set(
        xlabel="Withheld width (degrees)",
        ylabel="Total-current D-error / reference D RMS (%)",
        title="Geostrophy plus unchanged original mean Ekman",
    )
    axes[1].set(
        xlabel="Withheld width (degrees)",
        ylabel="Exchange RMS error (10³ m³/s)",
        title="Actual paired positive/negative parts",
    )
    for ax in axes:
        ax.legend(fontsize=7)
        ax.grid(alpha=0.2)
    for ext in ["png", "pdf"]:
        fig.savefig(
            folder / f"07b_total_current_gap_sensitivity.{ext}",
            bbox_inches="tight",
            dpi=220,
        )
    plt.close(fig)
    return folder
