"""Offline checks of saved anomaly regressions; no fit or model integration."""

import hashlib
import json
import platform
from pathlib import Path

import numpy as np
import xarray as xr

from ssta_model.paths import partner_root


def mean_prediction(coefficient, intercept, pcs):
    """Mean b + beta PC in the original PC units; intercept added once.

    Modes are the first coefficient axis and last PC axis. Missing spatial
    coefficients/intercepts remain missing. PCs must be finite, not rescaled.
    """
    beta, b, x = map(np.asarray, (coefficient, intercept, pcs))
    if x.ndim != 2 or beta.ndim < 2 or beta.shape[0] != x.shape[1]:
        raise ValueError("Coefficient and PC mode dimensions differ")
    if beta.shape[1:] != b.shape or not x.shape[0] or not np.isfinite(x).all():
        raise ValueError("Invalid intercept shape or PC series")
    contribution = np.tensordot(x.mean(axis=0), beta, axes=1)
    contribution = np.where(np.isfinite(beta).all(axis=0), contribution, np.nan)
    return np.where(np.isfinite(b), b + contribution, np.nan), contribution


def mean_climatology(climatology, months):
    """Average calendar-month background with the evaluation sample's counts."""
    clim, months = np.asarray(climatology), np.asarray(months)
    if (
        clim.ndim < 2
        or clim.shape[0] != 12
        or months.ndim != 1
        or not months.size
        or not np.isin(months, np.arange(1, 13)).all()
    ):
        raise ValueError("Require twelve climatologies and calendar months 1–12")
    counts = np.bincount(months.astype(int), minlength=13)[1:]
    used = counts > 0
    return np.tensordot(counts[used] / counts.sum(), clim[used], axes=1)


def statistics(a, b, mask):
    """Unweighted paired spatial statistics, with unavailable correlation explicit."""
    a, b, mask = np.asarray(a), np.asarray(b), np.asarray(mask, dtype=bool)
    if a.shape != b.shape or mask.shape != a.shape:
        raise ValueError("Comparison shapes differ")
    use = mask & np.isfinite(a) & np.isfinite(b)
    aa, bb = a[use], b[use]
    delta = aa - bb
    correlation = None
    if aa.size > 1 and np.std(aa) > 0 and np.std(bb) > 0:
        correlation = float(np.corrcoef(aa, bb)[0, 1])
    return {
        "common": int(use.sum()),
        "mean": float(delta.mean()) if delta.size else None,
        "rms": float(np.sqrt(np.mean(delta**2))) if delta.size else None,
        "max_absolute": float(abs(delta).max()) if delta.size else None,
        "correlation": correlation,
        "exact_on_common": bool(np.array_equal(aa, bb)) if aa.size else None,
    }


def fingerprint(path):
    path = Path(path)
    with path.open("rb") as f:
        digest = hashlib.file_digest(f, "sha256").hexdigest()
    return {"bytes": path.stat().st_size, "sha256": digest}


def verify_raw_tile(source, coefficients, pcs, ys, xs):
    """Check saved climatology/normal equations against a bounded raw-data tile.

    All 574 months are read in twelve-month chunks. No regression is refitted;
    mean residual and PC-residual covariance test the existing saved fit.
    """
    with xr.open_dataset(source) as raw:
        months = raw.valid_time.dt.month.values
        dates = raw.valid_time.values.astype("datetime64[M]")
        assert dates[0] == np.datetime64("1979-01") and dates[-1] == np.datetime64(
            "2026-10"
        )
        assert np.all(np.diff(dates).astype(int) == 1) and len(dates) == len(pcs)
        assert raw[coefficients.attrs["source_variable"]].attrs["units"] == "N m**-2"
        pieces = []
        for start in range(0, len(months), 12):
            a = (
                raw[coefficients.attrs["source_variable"]]
                .isel(valid_time=slice(start, start + 12), latitude=ys, longitude=xs)
                .values.astype(float)
            )
            pieces.append(a)
        values = np.concatenate(pieces)
    # Only this small tile, never the global time cube, is retained.
    tile = coefficients.isel(latitude=ys, longitude=xs)
    clim = np.stack([values[months == m].mean(axis=0) for m in range(1, 13)])
    saved_clim = tile.monthly_climatology.values
    beta, b = tile.coefficient.values, tile.intercept.values
    predicted = np.einsum("tk,kij->tij", pcs, beta) + b[None]
    anomalies = values - clim[months - 1]
    residual = anomalies - predicted
    good = np.isfinite(beta).all(axis=0) & np.isfinite(b)
    mean_error = residual.mean(axis=0)
    normal = np.einsum("tk,tij->kij", pcs - pcs.mean(axis=0), residual) / len(pcs)
    # Explicit temporal averaging tests the algebraic shortcut used globally.
    shortcut, _ = mean_prediction(beta, b, pcs)
    return {
        "valid_cells": int(good.sum()),
        "climatology_max_abs_difference": float(
            np.max(abs(clim[:, good] - saved_clim[:, good]))
        ),
        "residual_mean_max_abs": float(np.max(abs(mean_error[good]))),
        "pc_residual_covariance_max_abs": float(np.max(abs(normal[:, good]))),
        "explicit_vs_shortcut_max_abs": float(
            np.max(abs(predicted.mean(axis=0)[good] - shortcut[good]))
        ),
    }


def investigate(old_repository, output):
    """Evaluate documented full-period and matched-complete-year reconstructions."""
    old, out = Path(old_repository), Path(output)
    out.mkdir(parents=True, exist_ok=True)
    base = old / "backend/diagnostics/mslp_surface_regression"
    raw_path = old / "backend/data/3fa99ca792816ec2a9b65bf822235b4a.nc"
    with xr.open_dataset("data/processed/era5_ocean_mask.nc") as ds:
        lat, lon = ds.latitude.values, ds.longitude.values
        ocean = ds.ocean.values == 1
    archives = {
        n: dict(
            np.load(partner_root() / f"mean_wind_stress{n}.npz", allow_pickle=False)
        )
        for n in ["", "_new"]
    }
    for a in archives.values():
        assert np.array_equal(a["latitude"], lat) and np.array_equal(
            a["longitude"], lon
        )
    protected = [Path(partner_root() / f"mean_wind_stress{n}.npz") for n in archives]
    protected += [raw_path, Path("data/processed/era5_ocean_mask.nc")]
    for h in ["northern", "southern"]:
        for method in ["joint", "individual"]:
            protected += [
                base / f"{h}_hemisphere/{method}/{v}_stress.nc"
                for v in ["eastward", "northward"]
            ]
        protected += [
            base
            / "reports"
            / f"{'north' if h == 'northern' else 'south'}_pc_diagnostics.nc",
            old / f"backend/diagnostics/mslp_eof_12/{h}_hemisphere/1979_2026/eof.nc",
        ]
    protected += [
        base / "reports/metadata.json",
        old / "backend/MSLP_SURFACE_REGRESSION.md",
        old / "backend/app/mslp_surface_regression.py",
    ]
    initial = {str(p): fingerprint(p) for p in protected}
    report = {"source_fingerprints": initial, "hemispheres": {}, "comparisons": {}}
    report["implementation"] = {
        "python": platform.python_version(),
        "numpy": np.__version__,
        "xarray": xr.__version__,
        "source": fingerprint(Path(__file__)),
        "raw_tile": {"latitude_indices": [176, 180], "longitude_indices": [800, 804]},
    }

    candidates = {}
    rawchecks = {}
    for h in ["northern", "southern"]:
        short = "north" if h == "northern" else "south"
        with xr.open_dataset(base / "reports" / f"{short}_pc_diagnostics.nc") as ds:
            pcs = ds.standardized_pc.values
            dates = ds.time.values.astype("datetime64[M]")
            months = ds.time.dt.month.values
        with xr.open_dataset(
            old / f"backend/diagnostics/mslp_eof_12/{h}_hemisphere/1979_2026/eof.nc"
        ) as eof:
            assert np.array_equal(eof.standardized_pc.values, pcs)
            assert np.array_equal(eof.time.values.astype("datetime64[M]"), dates)
        assert pcs.shape == (574, 12) and dates[0] == np.datetime64("1979-01")
        assert dates[-1] == np.datetime64("2026-10") and np.all(
            np.diff(dates).astype(int) == 1
        )
        complete = dates < np.datetime64("2026-01")
        details = {
            "pc_max_abs_mean": float(abs(pcs.mean(0)).max()),
            "pc_sample_sd_range": [
                float(pcs.std(0, ddof=1).min()),
                float(pcs.std(0, ddof=1).max()),
            ],
            "complete_year_pc_means": pcs[complete].mean(0).tolist(),
            "month_counts": np.bincount(months, minlength=13)[1:].tolist(),
            "targets": {},
        }
        for direction, key in [("eastward", "tau_x"), ("northward", "tau_y")]:
            path = base / f"{h}_hemisphere/joint/{direction}_stress.nc"
            with xr.open_dataset(path) as ds:
                assert (
                    ds.attrs["first_month"] == "1979-01"
                    and ds.attrs["last_month"] == "2026-10"
                )
                assert ds.attrs["method"] == "joint" and ds.attrs["pilot"] == 0
                assert np.array_equal(ds.latitude.values, lat) and np.array_equal(
                    ds.longitude.values, lon
                )
                assert np.array_equal(ds.mode.values, np.arange(1, 13))
                beta, b, clim = (
                    ds.coefficient.values,
                    ds.intercept.values,
                    ds.monthly_climatology.values,
                )
                assert ds.coefficient.attrs["units"] == "N m-2 per EOF-training PC SD"
                assert (
                    ds.intercept.attrs["units"]
                    == ds.monthly_climatology.attrs["units"]
                    == "N m-2"
                )
                full, contribution = mean_prediction(beta, b, pcs)
                short_anomaly, _ = mean_prediction(beta, b, pcs[complete])
                background = mean_climatology(clim, months)
                variants = {
                    "anomaly_full": full,
                    "intercept": b,
                    "pc_mean_contribution": contribution,
                    "absolute_full": background + full,
                    "climatology_full": background,
                    "absolute_1979_2025": mean_climatology(clim, months[complete])
                    + short_anomaly,
                }
                # A uniform annual cycle is a separate, explicitly labelled diagnostic.
                variants["balanced_climatology"] = mean_climatology(
                    clim, np.arange(1, 13)
                )
                with xr.open_dataset(
                    base / f"{h}_hemisphere/individual/{direction}_stress.nc"
                ) as ind:
                    ibeta, ib = ind.coefficient.values, ind.intercept.values
                    overall_b = ds.target_mean.values - np.tensordot(
                        pcs.mean(0), ibeta, axes=1
                    )
                    ivalue, _ = mean_prediction(ibeta, overall_b, pcs)
                    variants["individual_anomaly_full"] = ivalue
                    individual_checks = {
                        "max_coefficient_difference": float(
                            np.nanmax(abs(ibeta - beta))
                        ),
                        "individual_intercept_identity_max": float(
                            np.nanmax(
                                abs(
                                    ib
                                    - (
                                        ds.target_mean.values[None]
                                        - pcs.mean(0)[:, None, None] * ibeta
                                    )
                                )
                            )
                        ),
                    }
                good = np.isfinite(full)
                assert np.array_equal(good, ocean)
                info = {
                    "file_bytes": path.stat().st_size,
                    "valid_cells": int(good.sum()),
                    "anomaly_mean_max_abs": float(np.nanmax(abs(full))),
                    "intercept_max_abs": float(np.nanmax(abs(b))),
                    "pc_mean_contribution_max_abs": float(np.nanmax(abs(contribution))),
                    "anomaly_vs_target_mean_max_abs": float(
                        np.nanmax(abs(full - ds.target_mean.values))
                    ),
                    **individual_checks,
                }
                details["targets"][key] = info
                # Source variable is a local adapter attribute, never written to inputs.
                local = ds.copy(deep=False)
                local.attrs = {
                    **ds.attrs,
                    "source_variable": "avg_iews" if key == "tau_x" else "avg_inss",
                }
                rawchecks[f"{short}_{key}"] = verify_raw_tile(
                    raw_path, local, pcs, slice(176, 180), slice(800, 804)
                )
                for variant, field in variants.items():
                    name = f"{short}_{variant}"
                    candidates.setdefault(name, {})[key] = field
            print(f"Checked {short} {direction} regression", flush=True)
        report["hemispheres"][short] = details
    regions = {
        "global_available": np.ones(ocean.shape, dtype=bool),
        "era5_ocean": ocean,
        "northern_extratropics": ocean & (lat[:, None] >= 20),
        "southern_extratropics": ocean & (lat[:, None] <= -20),
    }
    report["raw_tile_checks"] = rawchecks
    for name, fields in candidates.items():
        report["comparisons"][name] = {
            ("old" if version == "" else "new"): {
                key: {
                    region: statistics(fields[key], a[key], mask)
                    for region, mask in regions.items()
                }
                for key in ["tau_x", "tau_y"]
            }
            for version, a in archives.items()
        }
    # Compare fingerprints directly with partner-minus-background discrepancies.
    report["fingerprints"] = {}
    for short in ["north", "south"]:
        for version, a in archives.items():
            report["fingerprints"][f"{short}_{version or 'old'}"] = {
                key: {
                    kind: statistics(
                        candidates[f"{short}_{kind}"][key],
                        a[key] - candidates[f"{short}_climatology_full"][key],
                        ocean,
                    )
                    for kind in ["anomaly_full", "intercept", "pc_mean_contribution"]
                }
                for key in ["tau_x", "tau_y"]
            }
    for name in ["climatology_full", "absolute_full"]:
        report[f"hemisphere_agreement_{name}"] = {
            key: statistics(
                candidates[f"north_{name}"][key],
                candidates[f"south_{name}"][key],
                ocean,
            )
            for key in ["tau_x", "tau_y"]
        }
    # Previous directly calculated mean provides a benchmark, not a repeat experiment.
    previous_path = Path("runs/circulation_reconstruction/stress_1979-01_2026-10.npz")
    if previous_path.exists():
        report["previous_direct_mean_fingerprint"] = fingerprint(previous_path)
        with np.load(previous_path, allow_pickle=False) as previous:
            assert np.array_equal(previous["latitude"], lat)
            assert np.array_equal(previous["longitude"], lon)
            report["background_vs_previous_raw_mean"] = {
                key: statistics(
                    candidates["north_climatology_full"][key], previous[key], ocean
                )
                for key in ["tau_x", "tau_y"]
            }
    else:
        report["background_vs_previous_raw_mean"] = None
    np.savez_compressed(
        out / "candidate_means.npz",
        latitude=lat,
        longitude=lon,
        **{
            f"{name}_{k}": a
            for name, fields in candidates.items()
            for k, a in fields.items()
        },
    )
    report["inputs_unchanged"] = all(
        fingerprint(Path(p)) == val for p, val in initial.items()
    )
    assert report["inputs_unchanged"]
    (out / "investigation.json").write_text(
        json.dumps(report, indent=2, allow_nan=False)
    )
    plot_candidates(candidates, archives, lat, lon, out)
    return report


def plot_candidates(candidates, archives, lat, lon, output):
    """Compare background residuals and the most informative regression candidates."""
    import matplotlib

    matplotlib.use("Agg")
    import matplotlib.pyplot as plt

    for version, archive in archives.items():
        fig, axes = plt.subplots(3, 2, figsize=(13, 10), constrained_layout=True)
        kinds = [
            ("north", "absolute_full"),
            ("south", "absolute_1979_2025"),
            ("north", "anomaly_full"),
        ]
        for row, (hemisphere, kind) in enumerate(kinds):
            for col, key in enumerate(["tau_x", "tau_y"]):
                a = candidates[f"{hemisphere}_{kind}"][key] - archive[key]
                limit = 0.015 if kind != "anomaly_full" else 0.2
                ax = axes[row, col]
                ax.set_facecolor("#dddddd")
                im = ax.pcolormesh(
                    lon,
                    lat,
                    a,
                    vmin=-limit,
                    vmax=limit,
                    cmap="RdBu_r",
                    shading="nearest",
                    rasterized=True,
                )
                ax.set(
                    title=f"{hemisphere} {kind} − partner{version}: {key}",
                    xlabel="Longitude (°E)",
                    ylabel="Latitude (°N)",
                )
                fig.colorbar(im, ax=ax, shrink=0.7, label="N m⁻²")
        fig.suptitle(
            "Saved EOF regression investigation\nGrey = unavailable; colours saturate, numerical fields unchanged"
        )
        fig.savefig(output / f"differences_{version or 'old'}.png", dpi=150)
        plt.close(fig)
