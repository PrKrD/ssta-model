"""Read-only source recovery and offline diagnostics; no model execution.

Usage: python experiments/reconstruct_circulation.py --old-repository /path/globetest
Generated products stay under runs/circulation_reconstruction; inputs are hashed.
"""

import hashlib
import json
import platform
import subprocess
from pathlib import Path

import numpy as np
import xarray as xr

from ssta_model.analysis.circulation import (
    SECONDS_PER_YEAR,
    ekman_pumping,
    finite_volume_subduction,
    legacy_geostrophy,
    periodic_geostrophy,
    spherical_divergence,
    strict_periodic_interpolation,
    subduction,
)
from ssta_model.paths import partner_root

INTERVALS = [
    ("1979-01", "2026-10"),
    ("1979-01", "2025-12"),
    ("1979-01", "2024-12"),
    ("1979-01", "2023-12"),
    ("1991-01", "2020-12"),
    ("1981-01", "2010-12"),
    ("1992-01", "2002-12"),
]


def checksum(path):
    with open(path, "rb") as f:
        return hashlib.file_digest(f, "sha256").hexdigest()


def compare(a, b, mask=None):
    a, b = np.asarray(a), np.asarray(b)
    use = np.isfinite(a) & np.isfinite(b)
    if mask is not None:
        use &= mask
    d = a[use] - b[use]
    return {
        "common": int(use.sum()),
        "a_only": int((np.isfinite(a) & ~np.isfinite(b)).sum()),
        "b_only": int((~np.isfinite(a) & np.isfinite(b)).sum()),
        "mean": float(d.mean()) if d.size else None,
        "rms": float(np.sqrt(np.mean(d * d))) if d.size else None,
        "max": float(abs(d).max()) if d.size else None,
        "correlation": float(np.corrcoef(a[use], b[use])[0, 1]) if d.size else None,
        "exact": bool(np.array_equal(a, b, equal_nan=True)),
    }


def summary(a):
    v = np.asarray(a)[np.isfinite(a)]
    return {
        "finite": int(v.size),
        "min": float(v.min()),
        "max": float(v.max()),
        "mean": float(v.mean()),
        "rms": float(np.sqrt(np.mean(v * v))),
        "p1_p50_p99": np.percentile(v, [1, 50, 99]).tolist(),
    }


def stress_means(source, output, cached):
    """Stream equal-month means and a distinct day-weighted full-period trial."""
    if cached:
        return {
            "/".join(interval): dict(
                np.load(
                    output / f"stress_{interval[0]}_{interval[1]}.npz",
                    allow_pickle=False,
                )
            )
            for interval in INTERVALS
        }
    result = {}
    with xr.open_dataset(source) as d:
        assert d.avg_iews.attrs["units"] == d.avg_inss.attrs["units"] == "N m**-2"
        dates = d.valid_time.values.astype("datetime64[M]")
        assert len(np.unique(dates)) == len(dates)
        assert np.all(np.diff(dates).astype(int) == 1)
        days = d.valid_time.dt.days_in_month.values
        sums = np.zeros((len(INTERVALS), 2, *d.avg_iews.shape[1:]))
        counts = np.zeros(len(INTERVALS))
        day_sum = np.zeros_like(sums[0])
        for start in range(0, len(dates), 12):
            stop = min(start + 12, len(dates))
            fields = np.stack(
                [
                    d[k].isel(valid_time=slice(start, stop)).values
                    for k in ["avg_iews", "avg_inss"]
                ]
            ).astype(float)
            for i, (lo, hi) in enumerate(INTERVALS):
                take = (dates[start:stop] >= np.datetime64(lo)) & (
                    dates[start:stop] <= np.datetime64(hi)
                )
                sums[i] += fields[:, take].sum(axis=1)
                counts[i] += take.sum()
            day_sum += (fields * days[None, start:stop, None, None]).sum(axis=1)
            if start % 120 == 0:
                print(f"Read {stop}/{len(dates)} stress months", flush=True)
        for i, interval in enumerate(INTERVALS):
            assert counts[i] > 0
            arrays = dict(
                tau_x=sums[i, 0] / counts[i],
                tau_y=sums[i, 1] / counts[i],
                latitude=d.latitude.values,
                longitude=d.longitude.values,
            )
            result["/".join(interval)] = arrays
            np.savez_compressed(
                output / f"stress_{interval[0]}_{interval[1]}.npz", **arrays
            )
        result["day_weighted_full"] = dict(
            tau_x=day_sum[0] / days.sum(), tau_y=day_sum[1] / days.sum()
        )
    return result


def reconstruct(old, output, cached=False):
    output.mkdir(parents=True, exist_ok=True)
    source = old / "backend/data"
    raw = source / "Maximenko_dyntopo.nc"
    stress_source = source / "3fa99ca792816ec2a9b65bf822235b4a.nc"
    partner = {
        p.stem: dict(np.load(p, allow_pickle=False))
        for p in partner_root().glob("*.npz")
    }
    protected = [
        *partner_root().glob("*"),
        raw,
        stress_source,
        *Path("data/processed").glob("*.nc"),
    ]
    hashes = {str(p): checksum(p) for p in protected if p.is_file()}
    report = {"input_sha256": hashes, "velocity": {}, "stress": {}, "ekman": {}}
    report["provenance"] = {
        "python": platform.python_version(),
        "numpy": np.__version__,
        "xarray": xr.__version__,
        "cached_stress": cached,
        "old_repository_revision": subprocess.run(
            ["git", "-C", str(old), "rev-parse", "HEAD"],
            check=True,
            capture_output=True,
            text=True,
        ).stdout.strip(),
        "implementation_sha256": {
            str(p): checksum(p)
            for p in [Path(__file__), Path(__file__).with_name("circulation.py")]
        },
        "old_backend_code_sha256": {
            name: checksum(old / "backend" / name)
            for name in [
                "README.md",
                "MSLP_SURFACE_REGRESSION.md",
                "app/dyntopo.py",
                "app/velocity.py",
                "app/subduction.py",
                "app/ocean_fields.py",
            ]
        },
    }
    if cached:
        report["provenance"]["cached_mean_sha256"] = {
            str(p): checksum(p) for p in output.glob("stress_*.npz")
        }

    with xr.open_dataset("data/processed/era5_ocean_mask.nc") as d:
        lat, lon = d.latitude.values, d.longitude.values
        ocean, fraction = d.ocean.values == 1, d.land_fraction.values
    with xr.open_dataset(raw) as d:
        eta = d.MDOT.values[0].astype(float) / 100
        glat, dup_lon = d.LAT.values, d.LON0_720.values
    v = partner["Geostrophic_Velocity"]
    assert np.array_equal(glat, v["lat"]) and np.array_equal(dup_lon, v["lon"])
    u, vv = legacy_geostrophy(eta, glat, dup_lon)
    report["velocity"] = {
        k: compare(a, v[k])
        for k, a in [("u", u), ("v", vv), ("speed", np.hypot(u, vv))]
    }
    report["velocity"]["eta_seam"] = compare(eta[:, 0], eta[:, -1])
    report["velocity"]["v_seam"] = compare(vv[:, 0], vv[:, -1])
    for key, mean in stress_means(stress_source, output, cached).items():
        report["stress"][key] = {}
        for name in ["mean_wind_stress", "mean_wind_stress_new"]:
            tau = partner[name]
            if "latitude" in mean:
                assert np.array_equal(mean["latitude"], tau["latitude"])
                assert np.array_equal(mean["longitude"], tau["longitude"])
            report["stress"][key][name] = {
                k: {
                    "global": compare(mean[k], tau[k]),
                    "ocean": compare(mean[k], tau[k], ocean),
                }
                for k in ["tau_x", "tau_y"]
            }
    pumping = {}
    for version in ["", "_new"]:
        tau = partner["mean_wind_stress" + version]
        mx, my, w = ekman_pumping(tau["tau_x"], tau["tau_y"], lat, lon)
        _, _, strict = ekman_pumping(
            tau["tau_x"], tau["tau_y"], lat, lon, ocean=fraction < 0.05
        )
        _, _, reference = ekman_pumping(
            tau["tau_x"], tau["tau_y"], lat, lon, ocean=ocean
        )
        name = version or "_old"
        pumping[name] = reference
        report["ekman"][name] = {
            "raw": {
                n: compare(w, partner[n]["w_Ek"])
                for n in ["ekman_pumping", "ekman_pumping_new", "ekman_pumping_ocean"]
            },
            "strict": {
                n: compare(strict, partner[n]["w_Ek"])
                for n in ["ekman_pumping_new", "ekman_pumping_ocean"]
            },
            "reference_summary_m_year": summary(reference * SECONDS_PER_YEAR),
            "reference_valid": int(np.isfinite(reference).sum()),
            "strict_valid": int(np.isfinite(strict).sum()),
            "strict_vs_reference": compare(strict, reference),
        }
        np.savez_compressed(
            output / f"ekman{name}.npz",
            latitude=lat,
            longitude=lon,
            Mx=mx,
            My=my,
            w_reference=reference,
            w_strict=strict,
            w_raw=w,
        )
    # Exact native samples of the selected H and ERA5 classification, no new H.
    glon = dup_lon[:-1]
    h = np.full((len(glat), len(glon)), np.nan)
    native = {}
    for hemisphere in ["north", "south"]:
        with xr.open_dataset(
            f"data/processed/{hemisphere}_surface_h_era5_bilinear.nc"
        ) as d:
            rows = np.flatnonzero(
                (glat >= float(d.latitude.min())) & (glat <= float(d.latitude.max()))
            )
            h[rows] = d.H.sel(latitude=glat[rows], longitude=glon % 360).values
        with xr.open_dataset(
            f"runs/historical_surface_flux_bilinear_h/{hemisphere}_sst.nc"
        ) as d:
            native[hemisphere] = (
                d.latitude.values,
                d.longitude.values,
                d.input_valid.values == 1,
                d.cell_area.values,
            )
    coarse_ocean = ocean[
        np.rint((90 - glat) * 4).astype(int)[:, None],
        np.rint((glon % 360) * 4).astype(int)[None, :],
    ]
    east, north = periodic_geostrophy(eta[:, :-1], glat, glon)
    report["velocity"]["periodic_east_vs_legacy"] = compare(east, u[:, :-1])
    report["velocity"]["periodic_north_vs_legacy"] = compare(north, vv[:, :-1])
    # Full periodic derivative replaces the legacy nonperiodic seam only.
    point = -spherical_divergence(h * east, h * north, glat, glon)
    point = np.where(coarse_ocean & np.isfinite(h * east * north), point, np.nan)
    fv, area, budget = finite_volume_subduction(
        h, east, north, glat, glon, coarse_ocean
    )
    w = strict_periodic_interpolation(pumping["_new"], lat, lon, glat, glon)
    total = subduction(fv, w)
    g = partner["Geostrophic_Subduction"]
    saved = partner["total_subduction"]
    archived_geo = -spherical_divergence(
        g["H"][:, :-1] * g["u"][:, :-1],
        g["H"][:, :-1] * g["v"][:, :-1],
        glat,
        glon,
    )
    report["archived_geostrophic_reconstruction"] = compare(
        archived_geo, g["S_geo"][:, :-1]
    )
    report["saved_total_algebra"] = {
        branch: compare(
            saved[f"Su_{branch}_m_per_s"],
            saved[f"S_geo_{branch}_m_per_s"] - saved["w_Ek_m_per_s"],
        )
        for branch in ["deboyer", "holte"]
    }

    report["subduction"] = {
        "finite_volume_budget": budget,
        "point_vs_legacy": compare(point, g["S_geo"][:, :-1]),
        "fv_vs_point": compare(fv, point),
        "fv_vs_legacy": compare(fv, g["S_geo"][:, :-1]),
        "total_vs_partner": compare(total, saved["Su_deboyer_m_per_s"]),
        "geo_vs_partner_total_component": compare(fv, saved["S_geo_deboyer_m_per_s"]),
        "w_vs_partner_total_component": compare(w, saved["w_Ek_m_per_s"]),
        "fv_m_year": summary(fv * SECONDS_PER_YEAR),
        "total_m_year": summary(total * SECONDS_PER_YEAR),
    }
    report["native_coverage"] = {}
    for hemisphere, (nlat, nlon, active, weights) in native.items():
        cover = {}
        for name, field in [
            (
                "velocity",
                np.where(np.isfinite(east) & np.isfinite(north), east, np.nan),
            ),
            ("S_geo", fv),
            ("total", total),
        ]:
            interp = strict_periodic_interpolation(field, glat, glon, nlat, nlon)
            valid = active & np.isfinite(interp)
            cover[name] = {
                "supported": int(valid.sum()),
                "unsupported": int((active & ~valid).sum()),
                "unsupported_area_fraction": float(
                    weights[active & ~valid].sum() / weights[active].sum()
                ),
            }
        rw = pumping["_new"][np.rint((90 - nlat) * 4).astype(int)]
        valid = active & np.isfinite(rw)
        cover["Ekman"] = {
            "supported": int(valid.sum()),
            "unsupported": int((active & ~valid).sum()),
            "unsupported_area_fraction": float(
                weights[active & ~valid].sum() / weights[active].sum()
            ),
        }
        cover["active"] = int(active.sum())
        report["native_coverage"][hemisphere] = cover
    np.savez_compressed(
        output / "subduction.npz",
        latitude=glat,
        longitude=glon,
        H=h,
        u=east,
        v=north,
        S_point=point,
        S_fv=fv,
        w_Ek=w,
        total=total,
        area=area,
        ocean=coarse_ocean,
    )
    report["inputs_unchanged"] = all(
        checksum(Path(p)) == sha for p, sha in hashes.items()
    )
    assert report["inputs_unchanged"]
    (output / "reconstruction.json").write_text(
        json.dumps(report, indent=2, allow_nan=False)
    )
    print(
        json.dumps(
            {k: report[k] for k in ["velocity", "subduction", "native_coverage"]},
            indent=2,
        )
    )


def plot_diagnostics(output):
    """Small local diagnostic maps; missing support stays visibly blank."""
    import matplotlib

    matplotlib.use("Agg")
    import matplotlib.pyplot as plt

    output = Path(output)
    fields = dict(np.load(output / "subduction.npz", allow_pickle=False))
    with xr.open_dataset("data/processed/era5_ocean_mask.nc") as d:
        ocean = d.ocean.values == 1
        lat, lon = d.latitude.values, d.longitude.values
    full = dict(np.load(output / "stress_1979-01_2026-10.npz", allow_pickle=False))
    groups = []
    stress_panels = []
    for version in ["", "_new"]:
        tau = dict(
            np.load(
                partner_root() / f"mean_wind_stress{version}.npz", allow_pickle=False
            )
        )
        for key in ["tau_x", "tau_y"]:
            stress_panels.append(
                (
                    lon,
                    lat,
                    np.where(ocean, full[key] - tau[key], np.nan),
                    f"1979–Oct 2026 mean − partner{version}: {key}",
                    0.015,
                )
            )
    groups.append(("stress_discrepancies.png", stress_panels, "N m⁻²"))
    ekman_panels = []
    for version in ["old", "new"]:
        data = dict(np.load(output / f"ekman_{version}.npz", allow_pickle=False))
        ekman_panels.append(
            (
                lon,
                lat,
                data["w_reference"] * SECONDS_PER_YEAR,
                f"{version} stress: ERA5 <0.5 ocean stencil",
                150,
            )
        )
        ekman_panels.append(
            (
                lon,
                lat,
                np.where(
                    np.isfinite(data["w_reference"]) & ~np.isfinite(data["w_strict"]),
                    1.0,
                    np.nan,
                ),
                f"{version}: support gained over <0.05 stencil",
                1,
            )
        )
    groups.append(
        ("ekman_masks.png", ekman_panels, "m yr⁻¹; support panels: 1 = gained")
    )
    panels = [
        (
            fields["longitude"],
            fields["latitude"],
            fields[key] * SECONDS_PER_YEAR,
            title,
            limit,
        )
        for key, title, limit in [
            ("S_point", "Cyclic point derivative S_geo", 1500),
            ("S_fv", "Conservative S_geo (unsupported faces missing)", 1500),
            ("w_Ek", "New-stress Ekman on reference ocean support", 150),
            ("total", "S_u = S_geo − w_Ek", 1500),
        ]
    ]
    groups.append(("subduction_fields.png", panels, "m yr⁻¹"))
    for filename, panels, units in groups:
        fig, axes = plt.subplots(2, 2, figsize=(13, 7), constrained_layout=True)
        for ax, (x, y, a, title, limit) in zip(axes.ravel(), panels, strict=True):
            ax.set_facecolor("#dddddd")
            image = ax.pcolormesh(
                x,
                y,
                a,
                cmap="RdBu_r",
                vmin=-limit,
                vmax=limit,
                shading="nearest",
                rasterized=True,
            )
            ax.set(xlabel="Longitude (°E)", ylabel="Latitude (°N)", title=title)
            fig.colorbar(image, ax=ax, shrink=0.7)
        fig.suptitle(
            f"Offline circulation reconstruction — {units}\n"
            "Grey: missing/land/outside support. Colours clipped; no field clipping."
        )
        fig.savefig(output / filename, dpi=160)
        plt.close(fig)
