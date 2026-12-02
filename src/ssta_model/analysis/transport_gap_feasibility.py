"""Bounded V01 withheld-MDT experiments; never fills true source gaps."""

import json
from pathlib import Path

import numpy as np
import xarray as xr
from scipy.sparse import lil_matrix
from scipy.sparse.linalg import spsolve

from ssta_model.analysis.circulation import (
    periodic_geostrophy,
    strict_periodic_interpolation,
)
from ssta_model.analysis.transport_coverage import mask_rows, patches
from ssta_model.analysis.transport_tendencies import write_csv
from ssta_model.boundary_consistency import write_json
from ssta_model.transport_verification import settings


def harmonic_withheld(field, hole):
    """Dirichlet cardinal graph, cyclic longitude, only wholly finite ocean holes."""
    if not hole.any() or not np.isfinite(field[hole]).all():
        raise ValueError(
            "Only known finite withheld source values may be reconstructed"
        )
    ny, nx = field.shape
    ys, xs = np.where(hole)
    index = np.full(field.shape, -1, int)
    index[ys, xs] = np.arange(len(ys))
    matrix = lil_matrix((len(ys), len(ys)))
    rhs = np.zeros(len(ys))
    for k, (y, x) in enumerate(zip(ys, xs)):
        matrix[k, k] = 4.0
        for yy, xx in [(y - 1, x), (y + 1, x), (y, (x - 1) % nx), (y, (x + 1) % nx)]:
            if yy < 0 or yy >= ny or not np.isfinite(field[yy, xx]):
                raise ValueError(
                    "Hole crosses unavailable source or a boundary; no interpolation across it"
                )
            j = index[yy, xx]
            if j >= 0:
                matrix[k, j] = -1.0
            else:
                rhs[k] += field[yy, xx]
    result = field.copy()
    result[hole] = spsolve(matrix.tocsr(), rhs)
    return result


def face_error(h, uo, vo, un, vn, lat, lon):
    """Same native spherical H*u face rule on a supported withheld-data neighbourhood."""
    radius = 6371000.0
    dphi = abs(np.deg2rad(lat[1] - lat[0]))
    dlam = abs(np.deg2rad(lon[1] - lon[0]))

    def faces(u, v):
        tx = h * u
        ty = h * v
        east = 0.5 * (tx[:, :-1] + tx[:, 1:]) * radius * dphi
        south = (
            -0.5
            * (ty[:-1] + ty[1:])
            * radius
            * np.cos(np.deg2rad((lat[:-1] + lat[1:]) / 2))[:, None]
            * dlam
        )
        div = east[1:-1, 1:] - east[1:-1, :-1] + south[1:, 1:-1] - south[:-1, 1:-1]
        return east, south, div

    eo, so, do = faces(uo, vo)
    en, sn, dn = faces(un, vn)

    def rms(a):
        return float(np.sqrt(np.nanmean(a * a)))

    allface = np.r_[(en - eo).ravel(), (sn - so).ravel()]
    return {
        "face_transport_RMS_error_m3_s": rms(allface),
        "face_transport_maximum_error_m3_s": float(np.nanmax(abs(allface))),
        "horizontal_divergence_RMS_error_m3_s": rms(dn - do),
        "upward_exchange_RMS_error_m3_s": rms(np.maximum(dn, 0) - np.maximum(do, 0)),
        "downward_exchange_RMS_error_m3_s": rms(
            np.maximum(-dn, 0) - np.maximum(-do, 0)
        ),
        "reference_divergence_RMS_m3_s": rms(do),
        "reference_face_RMS_m3_s": rms(np.r_[eo.ravel(), so.ravel()]),
    }


def run(root, out):
    root = Path(root)
    folder = out / "gaps"
    folder.mkdir(exist_ok=False)
    cfg = settings(root)["gap_feasibility"]
    with xr.open_dataset(cfg["source"]) as ds:
        lat = ds.LAT.values
        lon = ds.LON0_720.values[:-1]
        eta = ds.MDOT.values[0, :, :-1].astype(float) / 100
    u0, v0 = periodic_geostrophy(eta, lat, lon)
    with xr.open_dataset(
        root / "data/processed/mean_circulation_era5_1979_2025.nc"
    ) as ds:
        c = ds[["H", "model_active", "ocean", "circulation_valid"]].load()
    rows = []
    for centre in cfg["centres_lat_lon"]:
        y = int(np.argmin(abs(lat - centre[0])))
        x = int(np.argmin(abs((lon - centre[1] + 180) % 360 - 180)))
        for width in cfg["withheld_square_width_source_cells"]:
            hole = np.zeros(eta.shape, bool)
            half = width // 2
            hole[y - half : y + half + 1, x - half : x + half + 1] = True
            reconstructed = harmonic_withheld(eta, hole)
            u, v = periodic_geostrophy(reconstructed, lat, lon)
            target_lat = c.latitude.values[
                (c.latitude.values >= centre[0] - 4)
                & (c.latitude.values <= centre[0] + 4)
            ]
            target_lon = c.longitude.values[
                abs((c.longitude.values - centre[1] + 180) % 360 - 180) <= 4
            ]
            # Both declared offshore centres are away from the cyclic seam.
            order = np.argsort((target_lon + 180) % 360 - 180)
            target_lon = target_lon[order]
            hh = c.H.sel(latitude=target_lat, longitude=target_lon).values
            active = (
                c.model_active.sel(latitude=target_lat, longitude=target_lon).values
                == 1
            )
            original_u = strict_periodic_interpolation(
                u0, lat, lon, target_lat, target_lon
            )
            original_v = strict_periodic_interpolation(
                v0, lat, lon, target_lat, target_lon
            )
            candidate_u = strict_periodic_interpolation(
                u, lat, lon, target_lat, target_lon
            )
            candidate_v = strict_periodic_interpolation(
                v, lat, lon, target_lat, target_lon
            )
            affected = (
                (abs(target_lat[:, None] - lat[y]) <= 0.5 * half + 1)
                & (abs((target_lon[None] - lon[x] + 180) % 360 - 180) <= 0.5 * half + 1)
                & active
            )
            du = candidate_u - original_u
            dv = candidate_v - original_v
            error = face_error(
                np.where(active, hh, np.nan),
                original_u,
                original_v,
                candidate_u,
                candidate_v,
                target_lat,
                target_lon,
            )
            row = {
                "centre_latitude": float(lat[y]),
                "centre_longitude": float(lon[x]),
                "width_source_cells": width,
                "width_degrees": width * 0.5,
                "withheld_height_RMS_error_m": float(
                    np.sqrt(np.mean((reconstructed[hole] - eta[hole]) ** 2))
                ),
                "withheld_height_maximum_error_m": float(
                    abs(reconstructed[hole] - eta[hole]).max()
                ),
                "affected_velocity_RMS_error_m_s": float(
                    np.sqrt(np.nanmean((du**2 + dv**2)[affected]))
                ),
                "affected_velocity_maximum_error_m_s": float(
                    np.nanmax(np.hypot(du, dv)[affected])
                ),
                **error,
            }
            rows.append(row)
            name = f"withheld_{centre[0]}_{centre[1]}_{width}"
            ds = xr.Dataset(
                {
                    "H": (("latitude", "longitude"), hh),
                    "original_u": (("latitude", "longitude"), original_u),
                    "original_v": (("latitude", "longitude"), original_v),
                    "candidate_u": (("latitude", "longitude"), candidate_u),
                    "candidate_v": (("latitude", "longitude"), candidate_v),
                    "affected": (("latitude", "longitude"), affected.astype("i1")),
                },
                coords={"latitude": target_lat, "longitude": target_lon},
                attrs={
                    "status": "Withheld known ocean-data feasibility only, not an authoritative replacement",
                    "source_patch_width_cells": width,
                },
            )
            ds.to_netcdf(
                folder / f"{name}.nc",
                encoding={k: {"zlib": True, "complevel": 4} for k in ds.data_vars},
            )
    write_csv(folder / "withheld_error.csv", rows)
    # Separate genuine vector gaps from the connected unsupported-core fringe network.
    patchrows = []
    individual = []
    with xr.open_dataset(out / "coverage/native_masks.nc") as ds:
        for h, use in [
            ("north", ds.latitude.values >= 20),
            ("south", ds.latitude.values <= -20),
        ]:
            d = ds.isel(latitude=np.flatnonzero(use))
            mask = (d.active.values == 1) & (d.native_vector.values == 0)
            labels, stats = patches(
                mask,
                d.cause.values,
                d.latitude.values,
                d.longitude.values,
                d.area.values,
                d.physical_land.values == 0,
                "native_vector_gap_" + h,
            )
            patchrows.extend(stats)
            xr.Dataset(
                {"source_gap_patch_id": (("latitude", "longitude"), labels)},
                coords={"latitude": d.latitude, "longitude": d.longitude},
            ).to_netcdf(folder / f"{h}_source_components.nc")
        flags = {
            "missing_H": ds.missing_H.values == 1,
            "missing_regression": ds.missing_regression.values == 1,
            "missing_initialization": ds.missing_initialization.values == 1,
            "MDT_unavailable_on_active": (ds.active.values == 1)
            & (ds.MDT_nearest_supported.values == 0),
            "geo_velocity_unavailable_on_active": (ds.active.values == 1)
            & (ds.geostrophic_interpolated_supported.values == 0),
            "Ekman_unavailable_on_active": (ds.active.values == 1)
            & (ds.Ekman_supported.values == 0),
        }
        individual = mask_rows(
            "native_individual_overlapping",
            ds.latitude.values,
            ds.longitude.values,
            ds.area.values,
            ds.H.values,
            ds.active.values,
            list(flags.items()),
        )
        applied = ds.native_faces.values == 1
        stored = (c.circulation_valid.values == 1) & (ds.active.values == 1)
        difference = np.argwhere(applied & ~stored)
        write_json(
            folder / "source_product_mask_distinction.json",
            {
                "actual_combined_native_face_cells": int(applied.sum()),
                "stored_native_Su_valid_cells": int(stored.sum()),
                "applied_only_cells": [
                    {
                        "latitude": float(ds.latitude[y]),
                        "longitude": float(ds.longitude[x]),
                    }
                    for y, x in difference
                ],
                "reason": "Stored circulation_valid requires separately differentiated geostrophic subduction and Ekman pumping. Applied paired transport uses complete known combined horizontal faces. The one additional coastal point has valid geostrophic and Ekman velocities but missing pumping stencil; its transport is not filled or invented.",
            },
        )
    write_csv(folder / "source_gap_components.csv", patchrows)
    write_csv(folder / "individual_overlapping_masks.csv", individual)
    # Reuse actual full N03 stage ledgers, without inventing unrecorded per-cell substeps.
    stage_summary = []
    for h in ["north", "south"]:
        stages = json.loads(
            (
                root
                / f"runs/pinned_experiments/n03_refined_baseline/model_{h}_stages.json"
            ).read_text()
        )
        stage_summary.append(
            {
                "hemisphere": h,
                "advection_divergence_J": sum(
                    s.get("advection_divergence_correction_J", 0.0) for s in stages
                ),
                "B_obduction_J": sum(s.get("obduction_damping_J", 0.0) for s in stages),
                "horizontal_external_net_heat_J": sum(
                    s.get("horizontal_advective_flux_J", 0.0) for s in stages
                ),
                "physical_interpretation": "Different split-stage temperatures: A divergence correction and B up-removal do not cancel algebraically as if simultaneous. Existing scalar ledgers do not recover independent per-cell downward heat histories; new A4 probes record matching A quadrature separately.",
            }
        )
    write_json(folder / "N03_actual_ABA_transport_ledgers.json", stage_summary)
    write_json(
        folder / "definitions.json",
        {
            "source": "Exact existing Maximenko MDT, cm converted to m as original source calculation",
            "reconstruction": "Only known, completely finite offshore patches withheld. Harmonic graph excludes missing/land source values; native H/active mask retained. No true gaps reconstructed or production fields changed.",
            "geometry": "Velocity and face/divergence errors compared on existing native 0.25-degree coordinates; no invented H or current data",
            "scope": "Two offshore centres and widths 0.5/1.5/2.5 degrees; does not establish accuracy at coasts, high latitudes or large genuine gaps.",
            "face_error_support": "Face errors are descriptive RMS over the supported 8-degree local neighbourhood. Velocity RMS separately uses the affected patch plus derivative/interpolation support.",
        },
    )
    return folder
