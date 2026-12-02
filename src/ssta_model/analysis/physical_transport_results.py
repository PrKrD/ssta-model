"""V01 final physical accounting and bounded source recommendations."""

import json

import numpy as np
import xarray as xr

from ssta_model.analysis.transport_gap_feasibility import harmonic_withheld
from ssta_model.analysis.transport_tendencies import write_csv
from ssta_model.boundary_consistency import write_json
from ssta_model.historical_transport import load_context
from ssta_model.transport_verification import settings


def run(root, out):
    folder = out / "assessment"
    folder.mkdir(exist_ok=False)
    context = load_context(root)
    boundary = []
    for h, item in context["hemispheres"].items():
        grid = item["grid"]
        d = grid.divergence
        up = np.maximum(d, 0)
        down = np.maximum(-d, 0)
        near = np.zeros(len(d), bool)
        near[grid.open_cell] = True
        opened = np.bincount(grid.open_cell, weights=grid.outward, minlength=len(d))
        closed = d - opened
        with xr.open_dataset(out / "coverage" / f"coarse_{h}_faces.nc") as ds:
            distance = ds.distance_to_unknown_vector_km.values
            boundary.append(
                {
                    "hemisphere": h,
                    "open_faces": int(grid.open.sum()),
                    "geometric_boundary_km": float(
                        ds.open_geometric_length_m.sum() / 1000
                    ),
                    "native_wet_aperture_km": float(
                        ds.open_known_native_wet_length_m.sum() / 1000
                    ),
                    "inflow_Sv": float(-np.minimum(grid.outward, 0).sum() / 1e6),
                    "outflow_Sv": float(np.maximum(grid.outward, 0).sum() / 1e6),
                    "net_outward_Sv": float(grid.outward.sum() / 1e6),
                    "upward_Sv": float(up.sum() / 1e6),
                    "downward_Sv": float(down.sum() / 1e6),
                    "boundary_cell_upward_fraction": float(up[near].sum() / up.sum()),
                    "boundary_cell_downward_fraction": float(
                        down[near].sum() / down.sum()
                    ),
                    "open_face_distance_to_unknown_vector_median_km": float(
                        np.median(distance)
                    ),
                    "open_face_distance_to_unknown_vector_p95_km": float(
                        np.percentile(distance, 95)
                    ),
                    "open_neighbor_complete_face_fraction": float(
                        ds.open_outside_has_complete_known_faces.mean()
                    ),
                    "counterfactual_closed_up_Sv": float(
                        np.maximum(closed, 0).sum() / 1e6
                    ),
                    "counterfactual_closed_down_Sv": float(
                        np.maximum(-closed, 0).sum() / 1e6
                    ),
                    "counterfactual_changed_lambda_cells": int(
                        np.count_nonzero(np.maximum(closed, 0) != up)
                    ),
                    "counterfactual_status": "Offline removal of open-face contribution from D only; not a trajectory, not adopted. Closing boundaries changes paired exchange and is a physical decision.",
                }
            )
    write_csv(folder / "boundary_influence.csv", boundary)
    # Append missing source-level height snapshots; do not rewrite the already sealed gap outputs.
    cfg = settings(root)["gap_feasibility"]
    archive = {}
    coast_checks = []
    with xr.open_dataset(cfg["source"]) as ds:
        lat = ds.LAT.values
        lon = ds.LON0_720.values[:-1]
        eta = ds.MDOT.values[0, :, :-1].astype(float) / 100
    with xr.open_dataset(root / "data/processed/era5_ocean_mask.nc") as ds:
        ocean = ds.ocean.load()
    for centre in cfg["centres_lat_lon"]:
        y = int(np.argmin(abs(lat - centre[0])))
        x = int(np.argmin(abs((lon - centre[1] + 180) % 360 - 180)))
        for width in cfg["withheld_square_width_source_cells"]:
            half = width // 2
            hole = np.zeros(eta.shape, bool)
            hole[y - half : y + half + 1, x - half : x + half + 1] = True
            sy = slice(y - half - 1, y + half + 2)
            sx = slice(x - half - 1, x + half + 2)
            wet = (
                ocean.sel(
                    latitude=xr.DataArray(lat[sy], dims="a"),
                    longitude=xr.DataArray(lon[sx] % 360, dims="b"),
                ).values
                == 1
            )
            if not wet.all():
                raise ValueError(
                    "Withheld hole or cardinal collar crosses physical land"
                )
            candidate = harmonic_withheld(eta, hole)
            key = f"{centre[0]}_{centre[1]}_{width}"
            archive["latitude_" + key] = lat[sy]
            archive["longitude_" + key] = lon[sx]
            archive["original_mdt_m_" + key] = eta[sy, sx]
            archive["candidate_mdt_m_" + key] = candidate[sy, sx]
            archive["withheld_" + key] = hole[sy, sx]
            coast_checks.append(
                {
                    "centre": centre,
                    "width_cells": width,
                    "all_hole_and_collar_points_ERA5_ocean": True,
                }
            )
    np.savez_compressed(folder / "withheld_height_candidates.npz", **archive)
    write_json(folder / "withheld_coast_checks.json", coast_checks)
    real_summary = []
    import csv

    for case in ["diffusion_12months", "advection_90days", "paired_90days"]:
        metrics = list(csv.DictReader((out / "real" / f"{case}_metrics.csv").open()))
        budgets = json.loads((out / "real" / f"{case}_budgets.json").read_text())
        stages = json.loads((out / "real" / f"{case}_stages.json").read_text())
        e0 = float(metrics[0]["signed_heat_J"])
        ef = float(metrics[-1]["signed_heat_J"])
        row = {
            "case": case,
            "initial_heat_J": e0,
            "final_heat_J": ef,
            "fraction_remaining": ef / e0,
            "initial_peak_K": float(metrics[0]["peak_K"]),
            "final_peak_K": float(metrics[-1]["peak_K"]),
            "initial_spread_km": float(metrics[0]["absolute_spread_km"]),
            "final_spread_km": float(metrics[-1]["absolute_spread_km"]),
            "square_norm_final_over_initial": float(
                metrics[-1]["volume_weighted_square_norm_K2_m3"]
            )
            / float(metrics[0]["volume_weighted_square_norm_K2_m3"]),
            "maximum_relative_stage_heat_residual": max(
                (s["relative_residual"] for s in stages),
                default=max(b.get("relative_residual", 0.0) for b in budgets),
            ),
            "minimum_saved_K": min(float(v["minimum_K"]) for v in metrics),
        }
        if case.startswith("diffusion"):
            work = sum(b["diffusion_J"] for b in budgets)
            row.update(
                actual_net_process_heat_J=work,
                residual_J=ef - e0 - work,
                relative_residual_to_initial_abs_heat=abs(ef - e0 - work) / e0,
            )
        else:
            totals = {
                key: sum(b[key] for b in budgets)
                for key in [
                    "external_export_J",
                    "external_import_J",
                    "divergence_correction_J",
                    "vertical_up_removal_J",
                    "up_A_diagnostic_J",
                    "down_A_diagnostic_J",
                    "split_quadrature_mismatch_J",
                ]
            }
            net = (
                -totals["external_export_J"]
                + totals["external_import_J"]
                + totals["divergence_correction_J"]
                - totals["vertical_up_removal_J"]
            )
            row.update(
                **totals,
                actual_net_process_heat_J=net,
                residual_J=ef - e0 - net,
                relative_residual_to_initial_abs_heat=abs(ef - e0 - net) / e0,
            )
        real_summary.append(row)
    write_json(folder / "real_summary.json", real_summary)
    write_json(
        folder / "source_assessment.json",
        {
            "review_date": "2026-12-01/02",
            "local_arrays_verified": [
                "Original Maximenko MDT and its mean-circulation derivatives",
                "Original ERA5 ocean/H/initial/regression masks and preparation caches",
            ],
            "modern_alternative_arrays_located": False,
            "local_search_scope": "Repository data/raw and data/processed, plus named original circulation source directory; no CNES-CLS22/DUACS/GLORYS candidate arrays found. Not a machine-wide inventory.",
            "recommendation": "First acquire a documented CNES-CLS22 MDT regional subset plus its distributed quality/error information and actual mask; compare source support and derivative/face budgets before full reprocessing. In parallel, consider a separately approved complete-known-face donor/hybrid support prototype. No production change now.",
            "official_sources": [
                {
                    "product": "CNES-CLS2022 MDT",
                    "url": "https://www.aviso.altimetry.fr/en/data/products/auxiliary-products/mdt/mdt-global-cnes-cls.html",
                    "description_url": "https://www.aviso.altimetry.fr/en/data/products/auxiliary-products/mdt/mdt-global-cnes-cls/description.html",
                    "published_metadata": "Nominal global 1/8-degree MDT; 1993-2012 reference. Mean geostrophic surface circulation, not total layer currents. Actual coastal/high-latitude mask unverified locally.",
                    "quality_url": "https://essd.copernicus.org/articles/18/2285/2026/index.html",
                    "uncertainty": "Published independent validation, Arctic improvements and short-scale noise caveats. Exact distributed error-variable semantics require checking acquired product files.",
                },
                {
                    "product": "DUACS absolute geostrophic velocities",
                    "product_id": "SEALEVEL_GLO_PHY_CLIMATE_L4_MY_008_057",
                    "url": "https://data.marine.copernicus.eu/product/SEALEVEL_GLO_PHY_CLIMATE_L4_MY_008_057/description",
                    "published_metadata": "Nominal global 0.25-degree, daily, 1993 onward; absolute geostrophic currents from altimetric ADT, not total velocity. Actual sea-ice/coastal mapping masks not inspected locally.",
                    "quality_url": "https://documentation.marine.copernicus.eu/SQO/CMEMS-SL-SQO-008-057.pdf",
                    "uncertainty": "Official quality documents and mapping/observational validation; not complete coastal/submesoscale information.",
                },
                {
                    "product": "GLORYS12V1",
                    "product_id": "GLOBAL_MULTIYEAR_PHY_001_030",
                    "url": "https://data.marine.copernicus.eu/product/GLOBAL_MULTIYEAR_PHY_001_030/description",
                    "published_metadata": "1/12-degree, 50 levels, daily/monthly, 1993 onward; model reanalysis total ocean currents, nominal -80 to 90 degrees latitude. Local masks/bottom and under-ice performance unverified.",
                    "uncertainty": "Official QUID validation; assimilative model uncertainty is not observational truth. No local error arrays assessed.",
                    "double_counting": "Do not add existing analytical Ekman transport to total reanalysis currents without a justified decomposition.",
                },
            ],
            "resource_estimates": "Nominal full 1/8-degree global grid has about 4.15 million centres, ~33 MB per dense float64 field. Nominal 0.25-degree global field ~8.3 MB. GLORYS -80..90 at 1/12 degree, 50 levels and two float32 velocity components ~3.5 GB per time slice before compression/masking. These are geometry-based uncompressed array estimates, not verified download sizes; request regional/monthly/limited-depth subsets first.",
            "new_data_limit": "Nominal geographical extent does not prove finite ocean coverage. No alternative dataset or large archive downloaded.",
            "framework": "Surface geostrophic currents still require a justified fixed-H depth-average approximation. GLORYS requires thickness-weighted integration to actual H, bathymetry/missing-depth treatment, shared-face reconstruction and a new paired D closure; user approval before replacement.",
        },
    )
    return folder
