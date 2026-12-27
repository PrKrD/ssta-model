"""One-month native LLC90 budget for the frozen February 2008 North Atlantic box."""

import json
import shutil
from contextlib import ExitStack
from pathlib import Path
from time import perf_counter

import numpy as np
import xarray as xr

from ssta_model.data.prepare import checksum

BASE = Path("data/raw/ecco")
OUT = Path("runs/scientific_analysis/v04p_ecco_feasibility")
MANIFEST = Path("docs/v04p_ecco_acquisition_manifest.json")
NATIVE = Path("data/processed/north_surface_h_era5_bilinear.nc")
E3 = Path("data/processed/cnes_cls22_candidate/E3_north_coarse.nc")
B0 = Path("runs/scientific_analysis/v04b_prescribed_subsurface/B0/north/2008-02")
SECONDS = 29 * 86400
RHO_CP = 1029 * 3994
DATES = np.array(["2008-02-01", "2008-03-01"], dtype="datetime64[ns]")


def region_faces(u, v, t, j, i):
    """Gather west/east/south/north faces for only the two frozen LLC tiles."""
    if not np.all(np.isin(t, [2, 10]) & (i < 89) & ((j < 89) | (t == 10))):
        raise ValueError("Unexpected LLC edge in frozen box")
    west, east = u[:, t, j, i], u[:, t, j, i + 1]
    south = v[:, t, j, i]
    north = v[:, t, np.minimum(j + 1, 89), i].copy()
    seam = (t == 10) & (j == 89)
    north[:, seam] = u[:, 2, 89 - i[seam], 0]
    return np.stack((west, east, south, north))


def layer_weights(z, h):
    """Fraction in an upper reference-coordinate cut; nominal positive-down interfaces."""
    return np.clip((h - z[:-1, None]) / np.diff(z)[:, None], 0, 1)


def weighted_column(value, weight):
    """Dry or unsampled levels have zero weight, not a propagated fill value."""
    return np.sum(np.where(weight != 0, value, 0) * weight, axis=0)


def quadrature(corners, resolution):
    """Approximate spherical area integral over a bilinear lon/lat quadrilateral."""
    m = (np.arange(resolution) + 0.5) / resolution
    a, b = [v.ravel()[:, None] for v in np.meshgrid(m, m)]
    p, q, r, s = corners
    points = (1 - a) * (1 - b) * p + a * (1 - b) * q + a * b * r + (1 - a) * b * s
    da = (1 - b) * (q - p) + b * (r - s)
    db = (1 - a) * (s - p) + a * (r - q)
    w = abs(da[:, 0] * db[:, 1] - da[:, 1] * db[:, 0]) * np.cos(
        np.deg2rad(points[:, 1])
    )
    return points, w / w.sum()


def sample(ds, points):
    lon = (ds.longitude.values + 180) % 360 - 180
    lat = ds.latitude.values
    i = np.abs(lon[:, None] - points[:, 0]).argmin(axis=0)
    j = np.abs(lat[:, None] - points[:, 1]).argmin(axis=0)
    for coordinates, values in ((lon, points[:, 0]), (lat, points[:, 1])):
        centres = np.sort(coordinates)
        lower = centres[0] - (centres[1] - centres[0]) / 2
        upper = centres[-1] + (centres[-1] - centres[-2]) / 2
        if np.any((values < lower) | (values > upper)):
            raise ValueError("Quadrature lies outside source-grid cell boundaries")
    return j, i


def run(root):
    started = perf_counter()
    out = root / OUT
    target = out / "numerical_result.json"
    if target.exists():
        raise FileExistsError(target)
    manifest = json.loads((root / MANIFEST).read_text())
    total = sum(r["bytes"] for r in manifest["granules"])
    assert total == 174931367 and shutil.disk_usage(root).free > 2_500_000_000
    hashes, files, inputs = {}, {}, []
    with ExitStack() as stack:

        def opened(path):
            return stack.enter_context(xr.open_dataset(root / path))

        for row in manifest["granules"]:
            p = BASE / (row["name"] + ".nc")
            assert (root / p).stat().st_size == row["bytes"], p
            with (root / p).open("rb") as stream:
                assert stream.read(8) == b"\x89HDF\r\n\x1a\n", p
            d = opened(p)
            expected = set(row["variables"])
            missing = expected - set(d.variables)
            assert not missing or missing == {"oceFWflx"}, (p, missing)
            hashes[str(p)] = checksum(root / p)
            inputs.append(
                {
                    "path": str(root / p),
                    "sha256": hashes[str(p)],
                    "bytes": row["bytes"],
                    "variables": {
                        k: str(d[k].attrs.get("units", "")) for k in d.data_vars
                    },
                    "sizes": dict(d.sizes),
                    "missing_manifest_variables": sorted(missing),
                }
            )
            files[
                row["name"].split("_2008")[0]
                + ("_end" if "2008-03" in row["name"] else "")
            ] = d

        g = files["GRID_GEOMETRY_ECCO_V4r4_native_llc0090"]
        for d in files.values():
            for key in (
                "tile",
                "i",
                "j",
                "i_g",
                "j_g",
                "k",
                "k_l",
                "k_p1",
                "XC",
                "YC",
                "XG",
                "YG",
                "Zp1",
            ):
                if key in d and key in g:
                    np.testing.assert_array_equal(
                        d[key].values, g[key].values, err_msg=key
                    )
            if "time_bnds" in d:
                np.testing.assert_array_equal(d.time_bnds.values.reshape(-1), DATES)
        for key in ("OCEAN_TEMPERATURE_SALINITY_snap", "SEA_SURFACE_HEIGHT_snap"):
            for i, suffix in enumerate(("", "_end")):
                np.testing.assert_array_equal(
                    files[key + suffix].time.values, DATES[i : i + 1]
                )
        native, e3 = opened(NATIVE), opened(E3)
        tendency = opened(B0 / "tendencies.nc")
        states = opened(B0 / "states.nc")
        assert tendency.attrs["interval_start"].startswith("2008-02-01")
        assert tendency.attrs["interval_end"].startswith("2008-03-01")
        for key in ("latitude", "longitude"):
            np.testing.assert_array_equal(tendency[key], e3[key])
        for path in (NATIVE, E3, B0 / "tendencies.nc", B0 / "states.nc"):
            hashes[str(path)] = checksum(root / path)
        assert (
            hashes[str(NATIVE)]
            == "f4bf9bcb2fee07c7554e9bb50522eb0768967dbf4c0975db3a71876ee0564096"
        )
        assert (
            hashes[str(E3)]
            == "251aab75721bcfb08cc919304bae5b3d8eaf16488cdd590ecc4324771b5a9596"
        )
        lat, lon = g.YC.values, g.XC.values
        selected = (
            (lat >= 48)
            & (lat <= 56)
            & (lon >= -45)
            & (lon <= -30)
            & (g.hFacC.values[0] > 0)
        )
        t, j, i = np.where(selected)
        a = g.rA.values[t, j, i].astype(float)
        z = -g.Zp1.values.astype(float)
        dr = g.drF.values.astype(float)
        wet = g.hFacC.values[:, t, j, i].astype(float)
        depth = g.Depth.values[t, j, i]
        corners = np.stack(
            (g.XC_bnds.values[t, j, i], g.YC_bnds.values[t, j, i]), axis=-1
        )
        h, h_coarse, coverage, b0_coverage, compare = [], [], [], [], []
        fields = [
            "atmospheric_heating",
            "ekman_heating",
            "surface_damping",
            "horizontal_advection",
            "vertical_exchange",
            "horizontal_diffusion",
            "net_tendency",
        ]
        nz = native.H.values
        active = e3.active.values.astype(bool)
        b0 = np.stack([tendency[k].values for k in fields])
        anomaly = states.temperature_anomaly.isel(time=-1).values
        for polygon in corners:
            estimates = []
            for n in (8, 16):
                xy, w = quadrature(polygon, n)
                y, x = sample(native, xy)
                valid = np.isfinite(nz[y, x]) & (nz[y, x] > 0)
                cov = w[valid].sum()
                estimates.append(
                    float(w[valid] @ nz[y[valid], x[valid]] / cov) if cov else np.nan
                )
            h_coarse.append(estimates[0])
            h.append(estimates[1])
            coverage.append(cov)
            y, x = sample(e3, xy)
            valid_b0 = active[y, x] & valid
            b0_coverage.append(w[valid_b0].sum())
            # B0 process rates K/day, weighted as native-area heat convergence.
            vals = (
                b0[:, y[valid_b0], x[valid_b0]]
                * e3.H.values[y[valid_b0], x[valid_b0]]
                * (1025 * 3990 / 86400)
            )
            compare.append(
                [
                    *(vals @ w[valid_b0]),
                    float(anomaly[y[valid_b0], x[valid_b0]] @ w[valid_b0]),
                ]
            )
        h = np.array(h)
        coverage = np.array(coverage)
        b0_coverage = np.array(b0_coverage)
        # Exclude incomplete footprints or any cut touching the bottom wet cell,
        # since the geothermal diagnostic is not in this bundle.
        upper = np.searchsorted(z, h, side="left").clip(1, len(z) - 1)
        bottom = (wet > 0).sum(axis=0)
        use = (coverage > 1 - 1e-10) & (b0_coverage > 1 - 1e-10) & (upper < bottom)
        assert use.any()

        def cell(d, k):
            v = d[k]
            if "time" in v.dims:
                v = v.isel(time=0)
            vertical = next((x for x in v.dims if x.startswith("k")), None)
            if vertical:
                return (
                    v.transpose(vertical, "tile", "j", "i")
                    .values[:, t, j, i]
                    .astype(float)
                )
            return v.transpose("tile", "j", "i").values[t, j, i].astype(float)

        def native_flux(d, k, dim, mask):
            v = d[k].isel(time=0).transpose("k", "tile", *dim).values
            return np.where(
                g[mask].transpose("k", "tile", *dim).values > 0, v, 0
            ).astype(float)

        def convergence(d, kx, ky, kz, volume=False):
            fx = native_flux(d, kx, ("j", "i_g"), "hFacW")
            fy = native_flux(d, ky, ("j_g", "i"), "hFacS")
            vz = cell(d, kz)
            if volume:
                fx *= (
                    dr[:, None, None, None] * g.dyG.transpose("tile", "j", "i_g").values
                )
                fy *= (
                    dr[:, None, None, None] * g.dxG.transpose("tile", "j_g", "i").values
                )
                vz *= a
            cross = region_faces(fx, fy, t, j, i)
            assert np.isfinite(cross[:, :, use]).all()
            lateral = (cross[0] - cross[1] + cross[2] - cross[3]) / a
            vertical = (np.vstack((vz[1:], np.zeros(len(t)))) - vz) / a
            return lateral, vertical, vz[0] / a

        flux = files["OCEAN_3D_TEMPERATURE_FLUX_mon_mean"]
        al, av, _ = convergence(flux, "ADVx_TH", "ADVy_TH", "ADVr_TH")
        dl, dv, _ = convergence(flux, "DFxE_TH", "DFyE_TH", "DFrE_TH")
        implicit = cell(flux, "DFrI_TH")
        di = (np.vstack((implicit[1:], np.zeros(len(t)))) - implicit) / a
        vl, vv, top = convergence(
            files["OCEAN_3D_VOLUME_FLUX_mon_mean"],
            "UVELMASS",
            "VVELMASS",
            "WVELMASS",
            True,
        )
        s, heat, eta = [], [], []
        for suffix in ("", "_end"):
            eta.append(cell(files["SEA_SURFACE_HEIGHT_snap" + suffix], "ETAN"))
            s.append(1 + eta[-1] / depth)
            heat.append(
                cell(files["OCEAN_TEMPERATURE_SALINITY_snap" + suffix], "THETA")
            )
        dz = dr[:, None] * wet
        storage = dz * (s[1] * heat[1] - s[0] * heat[0]) / SECONDS
        vstore = dz * (s[1] - s[0]) / SECONDS
        surf = files["OCEAN_AND_ICE_SURFACE_HEAT_FLUX_mon_mean"]
        q = cell(surf, "oceQsw")
        decay = 0.62 * np.exp(-z / 0.6) + 0.38 * np.exp(-z / 20)
        cut = np.flatnonzero(g.Z.values < -200)[0]
        decay[cut:] = 0
        deposition = np.diff(-decay)[:, None] * q
        other = np.zeros_like(deposition)
        other[0] = cell(surf, "TFLUX") - q
        terms = [
            storage * RHO_CP,
            al * RHO_CP,
            av * RHO_CP,
            dl * RHO_CP,
            dv * RHO_CP,
            di * RHO_CP,
            other,
            deposition,
        ]
        weights = layer_weights(z, h)
        arrays = {
            "shallow_staircase": (z[1:, None] <= h).astype(float),
            "deep_staircase": (z[:-1, None] < h).astype(float),
            "fractional_reference": weights,
        }
        mean_theta = cell(files["OCEAN_TEMPERATURE_SALINITY_mon_mean"], "THETA")
        results = {}

        def aggregate(x):
            return float(np.average(x[use], weights=a[use]))

        for name, w in arrays.items():
            vals = np.array([np.sum(np.where(w > 0, v, 0) * w, axis=0) for v in terms])
            closure = vals[0] - vals[1:].sum(axis=0)
            vm = weighted_column(vstore - vl - vv, w)
            assert np.isfinite(vals[:, use]).all()
            assert np.isfinite(vm[use]).all()
            results[name] = {
                "terms_W_m2": dict(
                    zip(
                        [
                            "storage",
                            "horizontal_advection",
                            "vertical_advection",
                            "lateral_diffusion",
                            "explicit_vertical_diffusion",
                            "implicit_vertical_diffusion",
                            "nonshortwave_surface",
                            "shortwave_absorbed",
                        ],
                        map(aggregate, vals),
                    )
                ),
                "heat_residual_W_m2": aggregate(closure),
                "heat_residual_RMS_W_m2": aggregate(closure**2) ** 0.5,
                "volume_residual_m_s": aggregate(vm),
                "volume_residual_RMS_m_s": aggregate(vm**2) ** 0.5,
                "region_volume_m3": float(np.sum(a[use] * np.sum(w * dz, axis=0)[use])),
                "mean_THETA_degC": float(
                    np.sum(weighted_column(mean_theta, w * dz)[use] * a[use])
                    / np.sum((w * dz)[:, use] * a[use])
                ),
            }
        wm = [layer_weights(z, (h + e) / r) for e, r in zip(eta, s)]
        adjustment = (
            (
                weighted_column(s[1] * heat[1], dz * (wm[1] - weights))
                - weighted_column(s[0] * heat[0], dz * (wm[0] - weights))
            )
            * RHO_CP
            / SECONDS
        )
        reference = np.array(compare)
        results.update(
            cells_in_box=len(t),
            qualified_cells=int(use.sum()),
            qualified_area_m2=float(a[use].sum()),
            excluded_incomplete_coverage=int(
                np.count_nonzero((coverage < 1 - 1e-10) | (b0_coverage < 1 - 1e-10))
            ),
            excluded_bottom_on_complete_support=int(
                (
                    (coverage > 1 - 1e-10)
                    & (b0_coverage > 1 - 1e-10)
                    & (upper >= bottom)
                ).sum()
            ),
            qualified_seam_cells=int((use & (t == 10) & (j == 89)).sum()),
            physical_cut_endpoint_adjustment_W_m2=float(
                np.average(adjustment[use], weights=a[use])
            ),
            physical_cut_endpoint_adjustment_RMS_W_m2=float(
                np.sqrt(np.average(adjustment[use] ** 2, weights=a[use]))
            ),
            remap_8_to_16_H_RMS_m=float(
                np.sqrt(np.average((h - np.array(h_coarse))[use] ** 2, weights=a[use]))
            ),
            model_surface_volume_from_negative_W_top_m_s=float(
                np.average(-top[use], weights=a[use])
            ),
            B0_area_means=dict(
                zip(
                    [*fields, "final_anomaly_K"],
                    np.average(reference[use], axis=0, weights=a[use]).tolist(),
                )
            ),
            source_and_reference_sha256=hashes,
            inputs=inputs,
            seconds=perf_counter() - started,
        )
        for k, v in hashes.items():
            assert checksum(root / k) == v, k
    with target.open("x") as f:
        json.dump(results, f, indent=2, allow_nan=False)
        f.write("\n")
