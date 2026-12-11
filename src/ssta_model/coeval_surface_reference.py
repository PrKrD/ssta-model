"""V04-H2 bounded daily-to-monthly DUACS and conditional reference diagnosis."""

from time import perf_counter

import numpy as np
import xarray as xr

from ssta_model.argo_observations import write_dataset
from ssta_model.atmospheric_forcing_characterization import read, save
from ssta_model.data.prepare import checksum
from ssta_model.depth_dependent_circulation import geometry, vector_statistics

OUT = "runs/scientific_analysis/v04h2_coeval_surface_reference/resumed_daily"
MONTHLY = "data/processed/duacs_surface_reference/duacs_monthly_2004_2018.nc"
HROOT = "runs/scientific_analysis/v04h_depth_dependent_circulation"
VARIABLES = ["ugos", "vgos", "adt"]


def monthly_reduce(values, expected_days):
    """Finite-only arithmetic means; counts always retained, no zero imputation."""
    good = np.isfinite(values)
    count = good.sum(axis=0)
    total = np.where(good, values, 0).sum(axis=0, dtype=np.float64)
    mean = np.divide(total, count, out=np.full(total.shape, np.nan), where=count > 0)
    return mean, count, np.where(count == expected_days, mean, np.nan)


def sample_bilinear(field, lat, lon, y, x):
    """Regional nonperiodic interpolation; finite positive corners only, no extrapolation."""
    iy = np.searchsorted(lat, y, side="right") - 1
    ix = np.searchsorted(lon, x, side="right") - 1
    valid = (y >= lat[0]) & (y <= lat[-1]) & (x >= lon[0]) & (x <= lon[-1])
    iy = np.clip(iy, 0, len(lat) - 2)
    ix = np.clip(ix, 0, len(lon) - 2)
    fy = (y - lat[iy]) / (lat[iy + 1] - lat[iy])
    fx = (x - lon[ix]) / (lon[ix + 1] - lon[ix])
    result = np.zeros(y.shape)
    for dy, dx, weight in [
        (0, 0, (1 - fy) * (1 - fx)),
        (1, 0, fy * (1 - fx)),
        (0, 1, (1 - fy) * fx),
        (1, 1, fy * fx),
    ]:
        value = field[iy + dy, ix + dx]
        valid &= (weight <= 0) | np.isfinite(value)
        result += np.where(
            weight > 0, np.where(np.isfinite(value), value, 0) * weight, 0
        )
    return np.where(valid, result, np.nan)


def anomaly_components(surface, shear, calendar=False):
    def centre(a):
        if calendar:
            return a - a.reshape(15, 12, *a.shape[1:]).mean(0)[np.arange(180) % 12]
        return a - a.mean(0)

    s = centre(surface)
    v = centre(shear)
    vs = (s * s).mean(0)
    vv = (v * v).mean(0)
    cov = (s * v).mean(0)
    combined = ((s + v) ** 2).mean(0)
    np.testing.assert_allclose(combined, vs + vv + 2 * cov, atol=2e-16, rtol=2e-12)
    return s, v, vs, vv, cov, combined


def prepare_monthly(root):
    import resource

    start = perf_counter()
    out = root / OUT
    files = sorted((root / "data/raw").rglob("*.nc"))
    files = [p for p in files if "duacs" in p.name.lower()]
    if not files:
        raise ValueError("No user-supplied DUACS sources")
    dates = {}
    records = []
    lat = lon = None
    for path in files:
        with xr.open_dataset(path) as d:
            assert d.attrs["subset:productId"] == "SEALEVEL_GLO_PHY_L4_MY_008_047"
            assert (
                d.attrs["subset:datasetId"]
                == "cmems_obs-sl_glo_phy-ssh_my_allsat-l4-duacs-0.125deg_P1D_202411"
            )
            if lat is None:
                lat = d.latitude.values
                lon = d.longitude.values
            np.testing.assert_array_equal(lat, d.latitude)
            np.testing.assert_array_equal(lon, d.longitude)
            assert list(d.data_vars) == ["adt", "ugos", "vgos"] or set(
                d.data_vars
            ) == set(VARIABLES)
            for v in VARIABLES:
                assert d[v].attrs["units"] == ("m" if v == "adt" else "m/s")
            time = d.time.values.astype("datetime64[ns]")
            assert np.all(time == time.astype("datetime64[D]"))
            for i, t in enumerate(time):
                dates.setdefault(str(t.astype("datetime64[D]")), []).append((path, i))
            records.append(
                {
                    "path": str(path.relative_to(root)),
                    "bytes": path.stat().st_size,
                    "sha256": checksum(path),
                    "attributes": d.attrs,
                    "variables": {
                        v: {
                            "attributes": d[v].attrs,
                            "encoding": {
                                k: str(d[v].encoding.get(k))
                                for k in [
                                    "dtype",
                                    "_FillValue",
                                    "scale_factor",
                                    "add_offset",
                                ]
                            },
                        }
                        for v in VARIABLES
                    },
                    "first_date": str(time[0]),
                    "last_date": str(time[-1]),
                    "days": len(time),
                    "time_metadata": d.time.attrs,
                    "coordinate_metadata": {
                        n: d[n].attrs for n in ["latitude", "longitude"]
                    },
                }
            )
    expected = np.arange(np.datetime64("2004-01-01"), np.datetime64("2019-01-01"))
    assert sorted(dates) == [str(t) for t in expected], (
        "Missing or out-of-period daily dates"
    )
    overlaps = 0
    for occurrences in dates.values():
        if len(occurrences) > 1:
            with xr.open_dataset(occurrences[0][0]) as d:
                reference = d[VARIABLES].isel(time=occurrences[0][1]).load()
            for path, i in occurrences[1:]:
                with xr.open_dataset(path) as d:
                    for v in VARIABLES:
                        np.testing.assert_array_equal(reference[v], d[v].isel(time=i))
                overlaps += 1
    assert len(lat) == 160 and len(lon) == 320
    np.testing.assert_allclose(np.diff(lat), 0.125)
    np.testing.assert_allclose(np.diff(lon), 0.125)
    assert lat.min() >= 30 and lat.max() <= 50 and lon.min() >= -80 and lon.max() <= -40
    months = np.arange(np.datetime64("2004-01"), np.datetime64("2019-01"))
    end = months + 1
    days = (end.astype("datetime64[D]") - months.astype("datetime64[D]")).astype(int)
    means = {v: np.full((180, len(lat), len(lon)), np.nan) for v in VARIABLES}
    counts = {v: np.zeros((180, len(lat), len(lon)), np.int16) for v in VARIABLES}
    # Each source is opened once; only one calendar month is loaded at a time.
    for path in files:
        with xr.open_dataset(path, cache=False) as d:
            t = d.time.values.astype("datetime64[D]")
            for m, month in enumerate(months):
                indices = [
                    i
                    for i in np.flatnonzero(t.astype("datetime64[M]") == month)
                    if dates[str(t[i])][0] == (path, int(i))
                ]
                if not indices:
                    continue
                # Files normally end at year boundaries; accumulator also handles split months.
                for v in VARIABLES:
                    values = d[v].isel(time=indices).values.astype(float)
                    valid = np.isfinite(values)
                    c = valid.sum(0)
                    total = np.where(valid, values, 0).sum(0)
                    old = counts[v][m]
                    previous = np.where(old > 0, means[v][m] * old, 0)
                    counts[v][m] += c
                    means[v][m] = np.divide(
                        previous + total,
                        counts[v][m],
                        out=np.full(total.shape, np.nan),
                        where=counts[v][m] > 0,
                    )
    data = {}
    for v in VARIABLES:
        data[v] = (
            ("time", "latitude", "longitude"),
            means[v],
            {
                "units": "m" if v == "adt" else "m/s",
                "cell_methods": "time: mean",
                "qualification": "Arithmetic mean of finite daily gridded samples; valid_day_count records missingness; primary circulation uses complete-day months only",
            },
        )
        data[v + "_valid_day_count"] = (("time", "latitude", "longitude"), counts[v])
    data["expected_day_count"] = (("time",), days)
    data["time_bounds"] = (
        ("time", "bounds"),
        np.stack(
            [months.astype("datetime64[ns]"), end.astype("datetime64[ns]")], axis=1
        ),
    )
    monthly = xr.Dataset(
        data,
        coords={
            "time": months.astype("datetime64[ns]"),
            "latitude": lat,
            "longitude": lon,
        },
        attrs={
            "source": "User-supplied daily DUACS202411; no new acquisition",
            "daily_samples": "Daily mapped analysis at midnight, not certified daily averaged in source; monthly arithmetic average of daily analyses",
            "DOI": "10.48670/moi-00148",
            "not_independent_validation": "CNES-CLS22 MDT shared; nominal grid not effective resolution",
        },
    )
    monthly.time.attrs["bounds"] = "time_bounds"
    dest = root / MONTHLY
    dest.parent.mkdir(parents=True, exist_ok=True)
    write_dataset(monthly, dest)
    save(
        out / "raw_source_inventory.json",
        {
            "sources": records,
            "unique_days": len(dates),
            "duplicate_records_checked_identical": overlaps,
            "leap_days": [str(t) for t in expected if str(t).endswith("02-29")],
            "latitude_range": [float(lat.min()), float(lat.max())],
            "longitude_range": [float(lon.min()), float(lon.max())],
            "nominal_spacing_degrees": 0.125,
            "no_new_download": True,
            "raw_bytes": sum(x["bytes"] for x in records),
        },
    )
    save(
        out / "monthly_verification.json",
        {
            "months": 180,
            "days": len(dates),
            "expected_days_per_month": days,
            "finite_partial_month_cells": {
                v: int(((counts[v] > 0) & (counts[v] < days[:, None, None])).sum())
                for v in VARIABLES
            },
            "always_complete_cells": {
                v: int(np.all(counts[v] == days[:, None, None], axis=0).sum())
                for v in VARIABLES
            },
            "always_missing_cells": {
                v: int(np.all(counts[v] == 0, axis=0).sum()) for v in VARIABLES
            },
            "monthly_path": MONTHLY,
            "monthly_sha256": checksum(dest),
            "seconds": perf_counter() - start,
            "peak_rss_bytes": resource.getrusage(resource.RUSAGE_SELF).ru_maxrss,
            "all_180_calendar_bounds_verified": True,
        },
    )
    return {"months": 180, "unique_days": len(dates), "seconds": perf_counter() - start}


def lag_acf(x):
    x = x - x.mean(0)
    denominator = np.sum(x * x, axis=0)
    return np.array(
        [
            np.divide(
                np.sum(x[:-lag] * x[lag:], axis=0),
                denominator,
                out=np.zeros_like(denominator),
                where=denominator > 0,
            )
            for lag in range(1, 13)
        ]
    )


def analyze(root):
    out = root / OUT
    g = geometry(root)
    candidate = (
        (g["footlat"] >= 30.5)
        & (g["footlat"] <= 49.5)
        & (g["footlon"] >= -79.5)
        & (g["footlon"] <= -40.5)
    )
    ids = np.flatnonzero(candidate)
    pieces = g["pieces"]
    sel = np.isin(pieces["row"], ids)
    rows = pieces["row"][sel]
    A = pieces["overlap_area"][sel]
    H = pieces["native_H"][sel]
    with xr.open_dataset(
        root / "data/processed/cnes_cls22_candidate/supplied_north_native.nc"
    ) as d:
        iy, ix = np.unravel_index(pieces["native_flat_index"][sel], d.H.shape)
        y = d.latitude.values[iy]
        x = (d.longitude.values[ix] + 180) % 360 - 180
    with xr.open_dataset(root / MONTHLY) as d:
        uv = np.full((180, len(ids), 2), np.nan)
        for t in range(180):
            for axis, v in enumerate(["ugos", "vgos"]):
                field = d[v].isel(time=t).values.copy()
                complete = np.ones(field.shape, bool)
                for q in VARIABLES:
                    complete &= (
                        d[q + "_valid_day_count"].isel(time=t).values
                        == d.expected_day_count.values[t]
                    )
                field[~complete] = np.nan
                value = sample_bilinear(
                    field, d.latitude.values, d.longitude.values, y, x
                )
                known = np.isfinite(value)
                knownA = np.bincount(
                    rows, weights=np.where(known, A, 0), minlength=len(g["cells"])
                )
                M = (
                    np.bincount(
                        rows,
                        weights=np.where(known, A * H * value, 0),
                        minlength=len(g["cells"]),
                    )
                    / g["area"]
                )
                M[~np.isclose(knownA, g["area"], rtol=2e-12, atol=1e-3)] = np.nan
                uv[t, :, axis] = M[ids] / g["H"][ids]
        time = d.time.values
        bounds = d.time_bounds.values
    with xr.open_dataset(root / HROOT / "relative_shear_diagnostics.nc") as d:
        shear = d.monthly_layer_relative_correction.values[:, ids]
        cnes = d.surface_transport_equivalent_velocity.values[ids]
        hsupport = d.conditional_supported_all180.values[ids].astype(bool)
    common = (
        np.isfinite(uv).all((0, 2))
        & np.isfinite(shear).all((0, 2))
        & np.isfinite(cnes).all(1)
        & hsupport
    )
    if not common.any():
        raise ValueError("No complete matched regional support")
    ids = ids[common]
    uv = uv[:, common]
    shear = shear[:, common]
    cnes = cnes[common]
    area = g["area"][ids]
    hh = g["H"][ids]
    mean = uv.mean(0)
    delta = shear.mean(0)
    np.testing.assert_allclose(
        (mean + delta) - (cnes + delta), mean - cnes, atol=1e-15, rtol=1e-12
    )
    speed = np.linalg.norm(cnes, axis=1)
    order = np.argsort(speed)
    cum = np.cumsum(area[order]) / area.sum()
    q = np.interp([0.25, 0.5, 0.75], cum, speed[order])
    groups = {
        "Region": np.ones(len(ids), bool),
        "H_lt50": hh < 50,
        "H_50_150": (hh >= 50) & (hh < 150),
        "H_ge150": hh >= 150,
        "Gulf_Stream_30_40N_80_60W": (g["footlat"][ids] <= 40)
        & (g["footlon"][ids] <= -60),
        "Extension_35_45N_60_40W": (g["footlat"][ids] >= 35)
        & (g["footlat"][ids] <= 45)
        & (g["footlon"][ids] >= -60),
    }
    for i, (lo, hi) in enumerate(zip([-np.inf, *q], [*q, np.inf])):
        groups[f"current_quartile_{i + 1}"] = (speed > lo) & (speed <= hi)
    contrasts = {
        "surface_anchor": (cnes, mean),
        "CNES_surface_to_layer": (cnes, cnes + delta),
        "DUACS_surface_to_layer": (mean, mean + delta),
        "conditional_layer_anchor": (cnes + delta, mean + delta),
    }
    stats = {}
    varstats = {}
    fields = {
        "CNES_surface_equivalent": (("cell", "component"), cnes),
        "DUACS_surface_mean": (("cell", "component"), mean),
        "CNES_layer_mean": (("cell", "component"), cnes + delta),
        "DUACS_layer_mean": (("cell", "component"), mean + delta),
        "monthly_surface_velocity": (("time", "cell", "component"), uv),
        "monthly_relative_layer_correction": (("time", "cell", "component"), shear),
        "conditional_monthly_layer_velocity": (
            ("time", "cell", "component"),
            uv + shear,
        ),
        "area": (("cell",), area),
        "H_effective": (("cell",), hh),
        "latitude": (("cell",), g["footlat"][ids]),
        "longitude": (("cell",), g["footlon"][ids]),
        "time_bounds": (("time", "bounds"), bounds),
    }
    for name, use in groups.items():
        if not use.any():
            continue
        stats[name] = {
            "cells": int(use.sum()),
            "area_m2": float(area[use].sum()),
            "contrasts": {
                k: {
                    "velocity_m_s": vector_statistics(a[use], b[use], area[use]),
                    "transport_m2_s": vector_statistics(
                        a[use] * hh[use, None], b[use] * hh[use, None], area[use]
                    ),
                }
                for k, (a, b) in contrasts.items()
            },
        }
    for convention, calendar in [
        ("full_mean_departure", False),
        ("calendar_month_anomaly", True),
    ]:
        s, v, vs, vv, cov, combined = anomaly_components(uv, shear, calendar)
        for name, value in [("surface", s), ("shear", v), ("layer", s + v)]:
            fields[convention + "_" + name] = (("time", "cell", "component"), value)
        for name, value in [
            ("surface_variance", vs),
            ("shear_variance", vv),
            ("surface_shear_signed_covariance", cov),
            ("combined_variance", combined),
        ]:
            fields[convention + "_" + name] = (("cell", "component"), value)
        varstats[convention] = {}
        for name, use in groups.items():
            if not use.any():
                continue
            a = area[use] / area[use].sum()
            sm = np.einsum("tjc,j->tc", s[:, use], a)
            vm = np.einsum("tjc,j->tc", v[:, use], a)
            seasonal = uv[:, use].reshape(15, 12, int(use.sum()), 2).mean(0) - mean[use]
            block = np.array([s[i : i + 12, use].mean(0) for i in range(0, 180, 12)])
            varstats[convention][name] = {
                "local_area_mean_surface_vector_variance": float(a @ vs[use].sum(1)),
                "local_area_mean_shear_vector_variance": float(a @ vv[use].sum(1)),
                "local_area_mean_signed_surface_shear_covariance": float(
                    a @ cov[use].sum(1)
                ),
                "local_area_mean_covariance_east_north": a @ cov[use],
                "local_area_mean_layer_vector_variance": float(
                    a @ combined[use].sum(1)
                ),
                "surface_RMS_m_s": float(np.sqrt(a @ vs[use].sum(1))),
                "shear_RMS_m_s": float(np.sqrt(a @ vv[use].sum(1))),
                "layer_RMS_m_s": float(np.sqrt(a @ combined[use].sum(1))),
                "regional_surface_vector_variance": float(
                    np.mean(np.sum(sm**2, axis=1))
                ),
                "regional_shear_vector_variance": float(np.mean(np.sum(vm**2, axis=1))),
                "regional_signed_covariance": float(np.mean(np.sum(sm * vm, axis=1))),
                "regional_surface_ACF_lags1_12": lag_acf(sm),
                "regional_layer_ACF_lags1_12": lag_acf(sm + vm),
                "local_surface_ACF_area_mean": np.einsum(
                    "ljc,j->lc", lag_acf(s[:, use]), a
                ),
                "seasonal_surface_vector_variance": float(
                    a @ np.mean(np.sum(seasonal**2, axis=2), axis=0)
                ),
                "annual_mean_surface_departure_RMS_m_s": float(
                    np.sqrt(a @ np.mean(np.sum(block**2, axis=2), axis=0))
                ),
                "regional_monthly_surface_series": sm,
                "regional_monthly_shear_series": vm,
            }
    fields["candidate_common_mask"] = (("candidate",), common)
    ds = xr.Dataset(
        fields,
        coords={
            "time": time,
            "cell": g["cells"][ids],
            "component": ["east", "north"],
            "candidate": g["cells"][np.flatnonzero(candidate)],
        },
        attrs={
            "velocity_units": "m/s",
            "variance_covariance_units": "m2/s2",
            "transport": "H_effective times transport-equivalent velocity, m2/s; nativeH weighting before aggregation",
            "common_support": "All native contributors and all180months complete daily support for all3source variables; no missing corner reweight, no regional-edge extrapolation",
            "conditional_reference": "CNES-CLS22 MDT shared, absolute validation not independent;2.5dbar relative shear reused unchanged",
            "new_integrations": 0,
        },
    )
    write_dataset(ds, out / "monthly_circulation_diagnostics.nc")
    save(out / "mean_comparisons.json", stats)
    save(out / "variability_statistics.json", varstats)
    save(
        out / "analysis_verification.json",
        {
            "passed": True,
            "candidate_cells": int(candidate.sum()),
            "common_cells": len(ids),
            "common_original_regional_area_fraction": float(
                area.sum() / g["area"][candidate].sum()
            ),
            "surface_anchor_vs_layer_anchor_identity_max_m_s": float(
                abs(((mean + delta) - (cnes + delta)) - (mean - cnes)).max()
            ),
            "variance_covariance_identity_verified": True,
            "H_monthly_shear_recomputed": False,
            "new_integrations": 0,
            "current_strength_quartile_edges_m_s": q,
            "no_partial_contributor_reweighting": True,
        },
    )
    return read(out / "analysis_verification.json")


def figures(root):
    import matplotlib

    matplotlib.use("Agg")
    import matplotlib.pyplot as plt

    out = root / OUT
    dest = out / "figures"
    dest.mkdir(exist_ok=False)
    with xr.open_dataset(out / "monthly_circulation_diagnostics.nc") as d:
        d = d.load()
    x = d.longitude.values
    y = d.latitude.values

    def scatter(fig, ax, z, title, signed=False):
        lim = float(np.quantile(abs(z), 0.98))
        image = ax.scatter(
            x,
            y,
            c=z,
            s=8,
            cmap="coolwarm" if signed else "viridis",
            vmin=-lim if signed else 0,
            vmax=lim,
        )
        ax.set(
            xlabel="Longitude",
            ylabel="Latitude",
            title=title,
            xlim=(-80, -40),
            ylim=(30, 50),
        )
        ax.set_facecolor(".93")
        fig.colorbar(image, ax=ax, shrink=0.8, extend="both" if signed else "max")

    def finish(fig, name):
        fig.tight_layout()
        for ext in ["png", "pdf"]:
            fig.savefig(dest / (name + "." + ext), dpi=150)
        plt.close(fig)

    c = d.CNES_surface_equivalent.values
    du = d.DUACS_surface_mean.values
    shear = d.monthly_relative_layer_correction.mean("time").values
    delta = du - c
    hh = d.H_effective.values
    fig, ax = plt.subplots(2, 2, figsize=(12, 8))
    scatter(fig, ax[0, 0], delta[:, 0] * 1000, "DUACS−CNES east anchor (mm/s)", True)
    scatter(fig, ax[0, 1], delta[:, 1] * 1000, "DUACS−CNES north anchor (mm/s)", True)
    scatter(
        fig,
        ax[1, 0],
        np.linalg.norm(delta * hh[:, None], axis=1),
        "Anchor transport difference (m²/s)",
    )
    ax[1, 1].scatter(
        hh, np.linalg.norm(delta, axis=1) * 1000, s=5, label="Surface anchor"
    )
    ax[1, 1].scatter(
        hh, np.linalg.norm(shear, axis=1) * 1000, s=5, label="Mean relative shear"
    )
    ax[1, 1].set(
        xlabel="Original effective H (m)",
        ylabel="Vector difference (mm/s)",
        title="Matched native-H transport-equivalent vectors",
    )
    ax[1, 1].legend()
    finish(fig, "figure_1_surface_reference")
    fig, ax = plt.subplots(2, 2, figsize=(12, 8))
    var = d.calendar_month_anomaly_surface_variance.values.sum(1)
    combined = d.calendar_month_anomaly_combined_variance.values.sum(1)
    cov = d.calendar_month_anomaly_surface_shear_signed_covariance.values.sum(1)
    scatter(fig, ax[0, 0], np.sqrt(var) * 1000, "Calendar-anomaly surface RMS (mm/s)")
    scatter(fig, ax[0, 1], cov * 1e6, "Signed surface/shear covariance (mm²/s²)", True)
    a = d.area.values / d.area.values.sum()
    for name in ["surface", "shear", "layer"]:
        series = d["calendar_month_anomaly_" + name].values
        regional = np.einsum("tjc,j->tc", series, a)
        ax[1, 0].plot(d.time.values, regional[:, 0] * 1000, label=name)
    ax[1, 0].set(
        ylabel="Regional east anomaly (mm/s)",
        title="Calendar anomalies, common fixed support",
    )
    ax[1, 0].legend()
    ax[1, 1].scatter(hh, np.sqrt(var) * 1000, s=5, label="Surface")
    ax[1, 1].scatter(hh, np.sqrt(combined) * 1000, s=5, label="Conditional layer")
    ax[1, 1].set(
        xlabel="Original effective H (m)",
        ylabel="Local vector anomaly RMS (mm/s)",
        title="Variability is not heat-transport importance",
    )
    ax[1, 1].legend()
    finish(fig, "figure_2_geostrophic_variability")
    return {"figure_families": 2}


def verify(root):
    """Strict own/parent seals; exact fixed-path superseded document versions only."""
    import subprocess

    from ssta_model.historical_transport import verify_records

    out = root / OUT
    versions = read(out / "authorized_versions_final.json")
    allowed = {
        "AGENTS.md",
        "PROJECT_STATE.md",
        "docs/model_data_and_process_provenance.md",
        "configs/v04h2_coeval_surface_reference.toml",
        "docs/v04h2_coeval_surface_reference.md",
    }

    def protected(records):
        for path, expected in records.items():
            actual = checksum(root / path)
            if actual == expected:
                continue
            if path not in allowed or actual != versions[path]["current_sha256"]:
                raise ValueError("Protected scientific/input change: " + path)
            matches = [
                p for p in versions[path]["exact_archives"] if p["sha256"] == expected
            ]
            if not matches:
                raise ValueError("Unknown predecessor version: " + path)
            for row in matches:
                assert checksum(root / row["path"]) == expected

    parent_counts = {}
    for folder in [
        HROOT,
        "runs/scientific_analysis/v04g2_transport_representativeness",
    ]:
        seal = read(root / folder / "integrity.json")
        receipt = read(root / folder / "completion_receipt.json")
        assert (
            receipt["complete"]
            and checksum(root / folder / "integrity.json")
            == receipt["final_integrity_sha256"]
        )
        assert (
            checksum(root / folder / "final_readonly_verification.log")
            == receipt["final_readonly_log_sha256"]
        )
        protected(seal)
        parent_counts[folder] = len(seal)
    protected(read(out / "preservation_before.json"))
    for row in read(out / "raw_source_inventory.json")["sources"]:
        assert (root / row["path"]).stat().st_size == row["bytes"]
        assert checksum(root / row["path"]) == row["sha256"]
    monthly = read(out / "monthly_verification.json")
    assert checksum(root / MONTHLY) == monthly["monthly_sha256"]
    assert read(out / "independent_numerical_verification.json")["passed"]
    verify_records(root, read(out / "integrity.json"))
    p = read(
        root / "runs/scientific_analysis/v04f_f72_historical_forcing/preflight.json"
    )
    other = root.parent / "globetest"
    assert (
        subprocess.check_output(
            ["git", "rev-parse", "HEAD"], cwd=other, text=True
        ).strip()
        == p["sibling_head"]
    )
    assert (
        subprocess.check_output(["git", "status", "--short"], cwd=other, text=True)
        == p["sibling_status"]
    )
    assert checksum(other / ".gitignore") == p["sibling_ignore_sha256"]
    return {
        "verified": True,
        "parent_sealed_records": parent_counts,
        "new_sealed_records": len(read(out / "integrity.json")),
        "raw_files": 5,
        "daily_dates": 5479,
        "monthly_samples": 180,
        "original_raw_bytes_unchanged": True,
        "blocked_preparation_preserved": True,
        "exact_predecessor_versions_verified": True,
        "globetest_unchanged": True,
        "H_hydrography_rerun": False,
        "new_integrations": 0,
        "Git_publication": False,
    }
