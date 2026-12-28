"""Offline analysis of the one accepted long pair; no model advancement."""

from pathlib import Path

import numpy as np
import xarray as xr
from scipy.linalg import svd
from scipy.signal import detrend as linear_detrend

from ssta_model.analysis import reference_cache as cache
from ssta_model.analysis import reference_cases as cases
from ssta_model.analysis import variability as stat
from ssta_model.analysis.expanded_annual_response import saved_basis
from ssta_model.analysis.f72_response import response_identity
from ssta_model.analysis.historical_transport import REGION_NAMES
from ssta_model.analysis.prescribed_subsurface_response import quadratic
from ssta_model.analysis.unreconstructed_response import (
    coherence,
    physical_ledgers,
)
from ssta_model.analysis.zero_diffusion_response import grid_diagnostics
from ssta_model.argo_observations import write_dataset
from ssta_model.atmospheric_forcing_characterization import read, save
from ssta_model.data.prepare import checksum
from ssta_model.effective_surface_exchange import masks_for
from ssta_model.long_historical_reference import (
    CONFIG,
    HEMISPHERES,
    MONTHS,
    OUT,
    PHASES,
    endpoint,
    endpoint_path,
)
from ssta_model.statistical_evaluation import small_metrics

O02 = "runs/scientific_analysis/o02_statistical_evaluation"
OBS = "data/processed/argo_fixed_layer/potential_temperature/argo_fixed_layer_potential_temperature.nc"


def groups_with_fronts(root, groups):
    with xr.open_dataset(root / O02 / "common_grid_model.nc") as d:
        lat = d.latitude.values
        lon = (d.longitude.values + 180) % 360 - 180
    groups = dict(groups)
    groups.update(fronts(lat, lon))
    return groups


def fronts(lat, lon):
    return {
        "Gulf_Stream": (lat >= 30) & (lat <= 40) & (lon >= -80) & (lon <= -60),
        "Extension": (lat >= 35) & (lat <= 45) & (lon >= -60) & (lon <= -40),
        "Kuroshio": (lat >= 30) & (lat <= 45) & (lon >= 130) & (lon <= 180),
        "Agulhas": (lat >= -50) & (lat <= -30) & (lon >= 10) & (lon <= 60),
    }


def chosen_indices(labels):
    desired = np.asarray(labels).astype("datetime64[M]")
    idx = np.searchsorted(MONTHS, desired)
    if (
        np.any(idx < 1)
        or np.any(idx >= len(MONTHS))
        or not np.array_equal(MONTHS[idx], desired)
    ):
        raise ValueError("Requested actual completed months unavailable")
    return idx


def spectral_arrays(values, detrended=False):
    """One-sided boxcar density,12samples/year, population covariance convention."""
    values = np.asarray(values, float)
    if values.ndim != 2 or len(values) < 2 or not np.isfinite(values).all():
        raise ValueError("Finite contiguous time-cell array required")
    x = (
        linear_detrend(values, axis=0, type="linear")
        if detrended
        else values - values.mean(0)
    )
    n = len(x)
    f = np.fft.rfftfreq(n, d=1 / 12)
    z = np.fft.rfft(x, axis=0)
    multiplier = np.ones(len(f))
    multiplier[1:] = 2
    if n % 2 == 0:
        multiplier[-1] = 1
    density = abs(z) ** 2 * multiplier[:, None] / (12 * n)
    np.testing.assert_allclose(
        density.sum(0) * (12 / n), np.mean(x * x, 0), atol=2e-12, rtol=2e-12
    )
    return f, z, density, x, multiplier


def bands(f):
    return {
        "longer_than7yr": (f > 0) & (f < 1 / 7),
        "1to7yr": (f >= 1 / 7) & (f <= 1),
        "subannual": (f > 1) & (f <= 6),
    }


def spectral_summary(values, area, detrended=False):
    f, z, p, x, mult = spectral_arrays(values, detrended)
    weight = area / area.sum()
    local = p @ weight
    regional = abs(z @ weight) ** 2 * mult / (12 * len(values))
    df = 12 / len(values)
    result = {
        "frequency_cycles_per_year": f,
        "frequency_step_cycles_per_year": df,
        "samples": len(values),
        "nominal_years": len(values) / 12,
        "primary_or_sensitivity": "linear_detrended"
        if detrended
        else "local_temporal_mean_removed",
        "local_area_mean_density_K2_per_cycle_year": local,
        "regional_mean_density_K2_per_cycle_year": regional,
        "local_variance_K2": float(local.sum() * df),
        "regional_variance_K2": float(regional.sum() * df),
        "bands": {},
    }
    maps = {}
    for name, use in bands(f).items():
        resolved = bool(use.any())
        result["bands"][name] = {
            "resolved": resolved,
            "bin_count": int(use.sum()),
            "frequencies_cycles_year": f[use],
            "local_band_variance_K2": float(local[use].sum() * df)
            if resolved
            else None,
            "regional_band_variance_K2": float(regional[use].sum() * df)
            if resolved
            else None,
        }
        maps[name] = (
            p[use].sum(0) * df if resolved else np.full(values.shape[1], np.nan)
        )
    return result, maps


def cross_spectral_summary(temperature, source, area, detrended=False):
    f, t, pt, x, mult = spectral_arrays(temperature, detrended)
    f2, s, ps, y, m2 = spectral_arrays(source, detrended)
    np.testing.assert_array_equal(f, f2)
    w = area / area.sum()
    df = 12 / len(x)
    scale = mult / (12 * len(x))
    cross = t * np.conj(s) * scale[:, None]
    local = cross @ w
    regional = (t @ w) * np.conj(s @ w) * scale
    covariance = np.mean(x * y, 0)
    np.testing.assert_allclose(
        cross.real.sum(0) * df, covariance, atol=2e-12, rtol=3e-12
    )
    return {
        "frequency_cycles_per_year": f,
        "local_signed_cospectrum_K2_day_per_cycle_year": local.real,
        "local_quadrature_spectrum_K2_day_per_cycle_year": local.imag,
        "regional_signed_cospectrum_K2_day_per_cycle_year": regional.real,
        "source_local_density_K2_day2_per_cycle_year": ps @ w,
        "source_regional_density_K2_day2_per_cycle_year": abs(s @ w) ** 2 * scale,
        "local_signed_covariance_K2_day": float(covariance @ w),
        "regional_signed_covariance_K2_day": float(np.mean((x @ w) * (y @ w))),
        "bands": {
            n: {
                "resolved": bool(u.any()),
                "bin_count": int(u.sum()),
                "local_signed_band_covariance_K2_day": float(local.real[u].sum() * df)
                if u.any()
                else None,
                "regional_signed_band_covariance_K2_day": float(
                    regional.real[u].sum() * df
                )
                if u.any()
                else None,
            }
            for n, u in bands(f).items()
        },
        "meaning": "Month-end temperature versus actual constant-month applied source tendency; not instantaneous feedback, transfer-function identification or independent causal forcing",
    }


def _aggregate(root, out, geometry):
    geom, cells, area, groups, W, R = geometry
    for phase in PHASES:
        path = out / (phase + "_common.nc")
        common = np.empty((480, len(cells)))
        qa = np.empty((479, len(cells))) if phase == "L0" else None
        qe = np.empty_like(qa) if phase == "L0" else None
        records = []
        monthly = []
        for index in range(480):
            parts = []
            atm = []
            ek = []
            physical_row = {
                "forcing_month": str(MONTHS[index]) if index else "initial",
                "endpoint": str((MONTHS[index] + 1).astype("datetime64[s]")),
                "hemispheres": {},
            }
            for h in HEMISPHERES:
                p = endpoint_path(root, phase, h, index)
                if index:
                    receipt = read(
                        root
                        / OUT
                        / "accepted"
                        / phase
                        / h
                        / (str(MONTHS[index]) + ".json")
                    )
                    assert checksum(p) == receipt["files"][str(p.relative_to(root))]
                    physical_row["hemispheres"][h] = receipt["audit"]
                    monthly.append(
                        {
                            "phase": phase,
                            "hemisphere": h,
                            "month": str(MONTHS[index]),
                            "budget": read(p.parent / "budget.json"),
                            "exchange": read(p.parent / "physical_exchange.json"),
                        }
                    )
                values = endpoint(p).ravel()
                parts.append(values)
                if phase == "L0" and index:
                    t = p.parent / "tendencies.nc"
                    assert checksum(t) == receipt["files"][str(t.relative_to(root))]
                    with xr.open_dataset(t) as d:
                        atm.append(d.atmospheric_heating.values.ravel())
                        ek.append(d.ekman_heating.values.ravel())
            full = np.concatenate(parts)
            common[index] = stat.aggregate_model(W, full[None, :], geom["active"])[0]
            if phase == "L0" and index:
                qa[index - 1] = stat.aggregate_model(
                    W, np.concatenate(atm)[None, :], geom["active"]
                )[0]
                qe[index - 1] = stat.aggregate_model(
                    W, np.concatenate(ek)[None, :], geom["active"]
                )[0]
            records.append(physical_row)
        ds = xr.Dataset(
            {"temperature_anomaly": (("endpoint_time", "cell"), common)},
            coords={
                "endpoint_time": (MONTHS + 1).astype("datetime64[ns]"),
                "cell": cells,
            },
            attrs={
                "temperature_units": "K",
                "temperature_meaning": "Actual monthly endpoints including initial zero, not monthly mean observations",
                "forcing_month_mapping": "Endpoint indexi>=1 corresponds actual forcing MONTHS[i], prior endpoint indexi-1; no January1979 integration",
            },
        )
        ds.temperature_anomaly.attrs["units"] = "K"
        if phase == "L0":
            ds = ds.assign_coords(forcing_month=MONTHS[1:].astype("datetime64[ns]"))
            ds["applied_atmospheric_tendency"] = (("forcing_month", "cell"), qa)
            ds["applied_ekman_tendency"] = (("forcing_month", "cell"), qe)
            ds.applied_atmospheric_tendency.attrs["units"] = "K/day"
            ds.applied_ekman_tendency.attrs["units"] = "K/day"
        write_dataset(ds, path)
        save(out / (phase + "_native_history.json"), records)
        save(out / (phase + "_actual_monthly_ledgers.json"), monthly)


def json_finite(value):
    if isinstance(value, dict):
        return {str(k): json_finite(v) for k, v in value.items()}
    if isinstance(value, (list, tuple)):
        return [json_finite(v) for v in value]
    if isinstance(value, np.ndarray):
        return json_finite(value.tolist())
    if isinstance(value, np.generic):
        return json_finite(value.item())
    if isinstance(value, float) and not np.isfinite(value):
        return None
    return value


def derived_json(out, path, signature, compute):
    cache.derived_json(
        path,
        signature + "/" + str(path.relative_to(out)),
        lambda: json_finite(compute()),
    )


def stable_eof(values, area):
    """Preserve original EOF acceptance; direct SVD avoids squared-condition rank loss.

    Leading covariance/mode definitions are unchanged. Standard matrix singular-
    value rank retains resolved tiny modes that a covariance-eigenvalue cutoff
    can discard, while retaining the SAME reconstruction and trace limits.
    """
    try:
        result = stat.eof(values, area)
        result["factorization"] = "original_gram"
        return result
    except AssertionError:
        x = stat.centre(values)
        w = area / area.sum()
        weighted = x * np.sqrt(w)
        u, singular, _ = svd(weighted, full_matrices=False, lapack_driver="gesdd")
        tolerance = max(x.shape) * np.finfo(float).eps * singular[0]
        rank = int(np.sum(singular > tolerance))
        eigen = singular[:rank] ** 2 / len(x)
        k = min(5, rank)
        pattern = (u[:, :k].T @ x) / np.sqrt(len(x))
        unit = pattern / np.sqrt(eigen[:k, None])
        np.testing.assert_allclose((unit * w) @ unit.T, np.eye(k), atol=2e-11)
        reconstruction = u[:, :rank] @ (u[:, :rank].T @ weighted)
        error = float(
            np.linalg.norm(weighted - reconstruction) / np.linalg.norm(weighted)
        )
        closure = float(abs(eigen.sum() - np.mean(weighted**2, axis=0).sum()))
        assert error < 1e-10 and closure < 1e-11 * max(eigen.sum(), 1)
        return {
            "eigenvalues": eigen,
            "fractions": eigen / eigen.sum(),
            "pattern_K": pattern,
            "unit_pattern": unit,
            "rank": rank,
            "rank_tolerance_singular_value": float(tolerance),
            "reconstruction_relative_error": error,
            "variance_closure_error_K2": closure,
            "factorization": "direct_SVD_after_original_Gram_guard_failure",
        }


def statistical_record(root, values, observed, area, cells, groups, labels):
    result = {
        "regions": {},
        "EOFs": {},
        "observed_basis_projection": {},
        "EOF_similarity": {},
        "sensitivities": {},
    }
    for group, use in groups.items():
        if not use.any():
            continue
        result["regions"][group] = stat.amplitude(values[:, use], area[use])["summary"]
        inside = use & groups["fully_supported_interior"]
        result["sensitivities"][group] = {
            "calendar_removed": small_metrics(values[:, use], area[use], labels, True),
            "first_year_excluded": small_metrics(
                values[12:, use], area[use], labels[12:]
            ),
            "first_year_excluded_calendar_removed": small_metrics(
                values[12:, use], area[use], labels[12:], True
            ),
            "interior": small_metrics(values[:, inside], area[inside], labels)
            if inside.any()
            else None,
        }
        if group in REGION_NAMES:
            model = stable_eof(values[:, use], area[use])
            obs = stable_eof(observed[:, use], area[use])
            result["EOFs"][group] = {
                k: model[k]
                for k in [
                    "eigenvalues",
                    "fractions",
                    "rank",
                    "variance_closure_error_K2",
                    "reconstruction_relative_error",
                    "factorization",
                ]
            }
            basis = saved_basis(
                root / O02, "primary", group, "observed_basis", cells[use]
            )
            projected = stat.project(values[:, use], basis, area[use])
            projected.pop("scores_K")
            result["observed_basis_projection"][group] = projected
            result["EOF_similarity"][group] = stat.eof_similarity(model, obs, area[use])
    result["spatial_coherence"] = coherence(root, values, area, groups)
    result["variance_pattern"] = stat.variance_comparison(
        values.var(0), observed.var(0), area
    )
    result["variance_pattern"].pop("local_ratio")
    result["sampling"] = (
        "Actual completed month-end model states versus mapped monthly observation estimates on identical forcing-month labels; not temporal means equality"
    )
    result["undefined_statistics"] = "Explicit null, never replaced by zero"
    return result


def observation_clock(d, labels):
    """Processed RG coordinates are derived from monthly source labels, not endpoints."""
    calendar = np.datetime64("2004-01", "M") + np.arange(180)
    bounds = np.column_stack((calendar, calendar + 1)).astype("datetime64[ns]")
    mid = bounds[:, 0] + (bounds[:, 1] - bounds[:, 0]) // 2
    if (
        d.time.dims != ("time",)
        or d.time.attrs.get("bounds") != "time_bounds"
        or d.time_bounds.dims != ("time", "bounds")
        or not np.array_equal(d.time.values, mid)
        or not np.array_equal(d.time_bounds.values, bounds)
    ):
        raise ValueError("Argo midpoint or calendar bounds mismatch")
    idx = np.searchsorted(calendar, labels)
    if (
        not len(idx)
        or np.any(idx >= 180)
        or not np.array_equal(calendar[idx], labels)
        or np.any(np.diff(idx) != 1)
    ):
        raise ValueError("Invalid Argo month selection")
    return idx, dict(
        quantity="fixed-layer potential temperature anomaly (K)",
        sample_kind="monthly Argo analysis",
        observation_midpoints=d.time.values[idx]
        .astype("datetime64[s]")
        .astype(str)
        .tolist(),
        observation_bounds=d.time_bounds.values[idx]
        .astype("datetime64[s]")
        .astype(str)
        .tolist(),
        clock_origin="Processed RG time and bounds derived from half-integer monthly labels; not instrument timestamps",
        alignment="Same forcing month as completed model endpoint; no interpolation or model average",
    )


def spectral_clock(months, observation=None):
    """Keep the original month-index sampling and distinct physical clocks."""
    return dict(
        labels=months.astype(str),
        clock_schema="monthly-comparison/2",
        sample=observation
        if observation is not None
        else dict(
            quantity="fixed-layer potential temperature anomaly (K)",
            sample_kind="completed model endpoint",
        ),
        model_interval_starts=months.astype("datetime64[s]").astype(str),
        model_endpoint_times=(months + 1).astype("datetime64[s]").astype(str),
    )


def observation_context(root, labels, cells, *, with_clock=False):
    with xr.open_dataset(root / OBS) as d:
        indices, clock = observation_clock(d, labels)
        if (
            d.theta_prime_candidate.dims != ("time", "latitude", "longitude")
            or d.theta_prime_candidate.attrs.get("units") != "K"
        ):
            raise ValueError("Expected time-first latitude/longitude Argo field in K")
        values = d.theta_prime_candidate.values.reshape(180, -1)[indices][:, cells]
        return (values, clock) if with_clock else values


def observed_windows():
    result = {
        f"O02_Feb{year}_60": np.datetime64(f"{year}-02", "M") + np.arange(60)
        for year in range(2008, 2014)
    }
    result["Argo_full2004_2018"] = np.datetime64("2004-01", "M") + np.arange(180)
    result["Argo_modern2008_2018"] = np.datetime64("2008-01", "M") + np.arange(132)
    return result


def _observations(root, out, geometry, parent, baseline, signature):
    geom, cells, area, groups, W, R = geometry
    groups = groups_with_fronts(root, groups)
    for label, months in observed_windows().items():
        indices = chosen_indices(months)
        observed = observation_context(root, months, cells)
        models = {"Argo_A" if label == "O02_Feb2008_60" else "Argo": observed}
        for phase in PHASES:
            with xr.open_dataset(parent / (phase + "_common.nc")) as d:
                models[phase] = d.temperature_anomaly.values[indices]
        if label == "O02_Feb2008_60":
            models.update({k: v[0] for k, v in baseline.items()})
        for name, values in models.items():
            path = out / "windows" / label / (name + ".json")
            path.parent.mkdir(parents=True, exist_ok=True)
            derived_json(
                out,
                path,
                signature,
                lambda values=values: statistical_record(
                    root, values, observed, area, cells, groups, months
                ),
            )

        # Same exact source/target periods, no post-hoc score or fitted weights.
        for phase in PHASES:
            path = out / "windows" / label / (phase + "_gaps.json")

            def gaps(phase=phase):
                record = {}
                for name, use in groups.items():
                    if not use.any():
                        continue
                    model = stat.amplitude(models[phase][:, use], area[use])["summary"]
                    obs = stat.amplitude(observed[:, use], area[use])["summary"]
                    record[name] = {
                        "model_local_variance_K2": model["area_mean_local_variance_K2"],
                        "observed_local_variance_K2": obs[
                            "area_mean_local_variance_K2"
                        ],
                        "remaining_signed_variance_gap_K2": obs[
                            "area_mean_local_variance_K2"
                        ]
                        - model["area_mean_local_variance_K2"],
                        "model_observed_variance_ratio": model[
                            "area_mean_local_variance_K2"
                        ]
                        / obs["area_mean_local_variance_K2"],
                        "local_ACF1_difference_model_minus_observed": model[
                            "area_mean_local_acf"
                        ][0]
                        - obs["area_mean_local_acf"][0],
                        "regional_variance_ratio": model[
                            "regional_mean_temporal_variance_K2"
                        ]
                        / obs["regional_mean_temporal_variance_K2"],
                    }
                return record

            derived_json(out, path, signature, gaps)
        print("L observation window complete", label, flush=True)


def native_window(root, phase, indices):
    parts = []
    paths = {h: [] for h in HEMISPHERES}
    for h in HEMISPHERES:
        values = []
        for i in indices:
            path = endpoint_path(root, phase, h, int(i))
            values.append(endpoint(path).ravel())
            if i != indices[0]:
                paths[h].append(str(path.parent.relative_to(root)))
        parts.append(np.array(values))
    return np.concatenate(parts, axis=1), paths


def _primary(root, out, geometry, baseline):
    geom, cells, area, groups, W, R = geometry
    groups = groups_with_fronts(root, groups)
    indices = chosen_indices(np.datetime64("2008-02", "M") + np.arange(60))
    all_indices = np.r_[indices[0] - 1, indices]
    observed = observation_context(root, MONTHS[indices], cells)
    volume = np.asarray(W.sum(1)).ravel()
    lat = geom["lat"][geom["active"]]
    lon = (geom["lon"][geom["active"]] + 180) % 360 - 180
    depth = geom["depth"][geom["active"]]
    native_groups = masks_for(lat, lon, depth) | fronts(lat, lon)
    with xr.open_dataset(
        root
        / "runs/scientific_analysis/v03e_transport_boundary_diagnosis/support_contrast_maps.nc"
    ) as d:
        np.testing.assert_array_equal(
            d.physical_cell.values, np.flatnonzero(geom["active"])
        )
        classification = d.support_class.values
    native_groups.update(
        {
            "fully_supported_interior": classification == 6,
            "support_boundary_adjacent": np.isin(classification, [2, 3, 4]),
            "unsupported_active_fringe": np.isin(classification, [1, 2]),
            "E3_support": classification >= 3,
        }
    )
    records = {}
    difference_outputs = {}
    maps = {}
    variance_maps = {"Argo_A_local_variance_K2": (("cell",), observed.var(0))}
    ledgers = {}
    quadratic_records = {}
    native_records = {}
    effect_scales = {}
    heat_identities = {}
    for phase, oldphase, name in [
        ("L0", "B0", "delta_T"),
        ("L_control", "control", "delta_C"),
    ]:
        long, paths = native_window(root, phase, all_indices)
        old, oldpaths = baseline["B0" if oldphase == "B0" else "B_control"][2]
        common = stat.aggregate_model(W, long, geom["active"])
        oldcommon = stat.aggregate_model(W, old, geom["active"])
        delta = long - old
        dc = common - oldcommon
        variance_maps[phase + "_local_variance_K2"] = (("cell",), common[1:].var(0))
        variance_maps[
            ("B0" if phase == "L0" else "B_control") + "_local_variance_K2"
        ] = (("cell",), oldcommon[1:].var(0))
        variance_maps[phase + "_raw_time_mean_K"] = (("cell",), common[1:].mean(0))
        records[name] = response_identity(oldcommon[1:], dc[1:], area, groups)
        difference_outputs[name] = (("endpoint_time", "cell"), dc)
        maps[name] = (
            ("selected_endpoint", "physical_cell"),
            delta[[0, 12, 24, 36, 60]][:, geom["active"]],
        )
        series = {}
        for scope, use in native_groups.items():
            if not use.any():
                continue
            physical = np.flatnonzero(geom["active"])[use]
            ar = geom["area"][physical]
            vol = (geom["area"] * geom["depth"])[physical]
            x = delta[:, physical]
            series["native/" + scope] = {
                "area_RMS_K": np.sqrt(np.average(x * x, axis=1, weights=ar)),
                "volume_RMS_K": np.sqrt(np.average(x * x, axis=1, weights=vol)),
                "area_signed_mean_K": np.average(x, axis=1, weights=ar),
                "volume_signed_mean_K": np.average(x, axis=1, weights=vol),
                "signed_heat_difference_J": 1025 * 3990 * (x @ vol),
                "spatial_distributions": [
                    {
                        k: v
                        for k, v in stat.distribution(xx[None, :], ar).items()
                        if k not in ["histogram_edges_K", "histogram_probability_mass"]
                    }
                    for xx in x
                ],
            }
        for scope, use in groups.items():
            if not use.any():
                continue
            x = dc[:, use]
            ar = area[use]
            vol = volume[use]
            series["common/" + scope] = {
                "area_RMS_K": np.sqrt(np.average(x * x, axis=1, weights=ar)),
                "volume_RMS_K": np.sqrt(np.average(x * x, axis=1, weights=vol)),
                "area_signed_mean_K": np.average(x, axis=1, weights=ar),
                "represented_volume_heat_difference_J": 1025 * 3990 * (x @ vol),
            }
        native_records[name] = series
        ledgers[phase] = physical_ledgers(root, paths)
        ledgers["B0" if phase == "L0" else "B_control"] = physical_ledgers(
            root, oldpaths
        )
        oldname = "B0" if phase == "L0" else "B_control"
        signed_heat = series["native/Global"]["signed_heat_difference_J"]
        increments = np.array(
            [
                row["budgets"]["heat_content_change_J"]
                for row in ledgers[phase]["monthly"]
            ]
        ) - np.array(
            [
                row["budgets"]["heat_content_change_J"]
                for row in ledgers[oldname]["monthly"]
            ]
        )
        reconstructed = signed_heat[0] + np.r_[0, np.cumsum(increments)]
        scale = max(
            float(np.max(abs(signed_heat))), float(np.sum(abs(increments))), 1.0
        )
        error = float(abs(reconstructed - signed_heat).max()) / scale
        assert error < 1e-8
        heat_identities[name] = {
            "maximum_scaled_heat_difference_identity_error": error,
            "actual_signed_heat_difference_J": signed_heat,
            "initial_plus_accumulated_actual_ledger_difference_J": reconstructed,
            "original_tolerance": 1e-8,
        }
        # Original local decay diagnostics are descriptive, not bounds on coupled memory.
        local_rates = {label: [] for label in ["surface", "surface_plus_obduction"]}
        for hemi in HEMISPHERES:
            with xr.open_dataset(
                root
                / f"runs/scientific_analysis/v04j2_damping_sensitivity/analytical_{hemi}.nc"
            ) as diagnostic:
                for label in local_rates:
                    local_rates[label].append(
                        1
                        / (diagnostic[f"tau_{label}_16.072239642825945"].values * 86400)
                    )
        elapsed = (
            (MONTHS[all_indices] + 1).astype("datetime64[s]")
            - (MONTHS[all_indices[0]] + 1).astype("datetime64[s]")
        ) / np.timedelta64(1, "s")
        initial_delta = delta[0, geom["active"]]
        for label, parts in local_rates.items():
            if phase == "L_control" and label == "surface_plus_obduction":
                continue
            rate = np.concatenate(parts)
            predicted = initial_delta[None, :] * np.exp(
                -np.asarray(elapsed)[:, None] * rate[None, :]
            )
            for group, use in native_groups.items():
                if use.any():
                    native_records[name]["analytical_local_" + label + "/" + group] = {
                        "area_RMS_K": np.sqrt(
                            np.average(
                                predicted[:, use] ** 2,
                                axis=1,
                                weights=geom["area"][geom["active"]][use],
                            )
                        ),
                        "volume_RMS_K": np.sqrt(
                            np.average(
                                predicted[:, use] ** 2,
                                axis=1,
                                weights=(geom["area"] * geom["depth"])[geom["active"]][
                                    use
                                ],
                            )
                        ),
                        "qualification": "Known initial-difference shape under local rates only; ignores diffusion/advection/boundaries,not a coupled bound or fitted decay",
                    }

        native_records[phase + "_texture"] = grid_diagnostics(
            long[1:], geom, [(141, 720)] * 2
        )
        if phase == "L0":
            quadratic_records[phase] = quadratic(
                root, phase, long, common, paths, W, geom, area, groups, observed
            )
        for scope, use in groups.items():
            if not use.any():
                continue
            obsvar = float(np.average(observed[:, use].var(0), weights=area[use]))
            oldvar = float(np.average(oldcommon[1:, use].var(0), weights=area[use]))
            newvar = float(np.average(common[1:, use].var(0), weights=area[use]))
            gap = obsvar - oldvar
            effect_scales[phase + "/" + scope] = {
                "observed_variance_K2": obsvar,
                "zero_start_variance_K2": oldvar,
                "historical_variance_K2": newvar,
                "signed_history_variance_effect_K2": newvar - oldvar,
                "original_signed_variance_gap_K2": gap,
                "remaining_signed_variance_gap_K2": obsvar - newvar,
                "descriptive_signed_gap_change_fraction": (newvar - oldvar) / gap
                if gap != 0
                else None,
                "not_a_composite_skill_score": True,
            }
        primary_native_summary = {
            "minimum_K": float(np.nanmin(long[1:])),
            "maximum_K": float(np.nanmax(long[1:])),
            "actual_initial_developed_min_K": float(np.nanmin(long[0])),
            "actual_initial_developed_max_K": float(np.nanmax(long[0])),
        }
        summary_path = out / (phase + "_primary_native_summaries.json")
        save(summary_path, primary_native_summary)
    write_dataset(
        xr.Dataset(
            difference_outputs,
            coords={
                "endpoint_time": (MONTHS[all_indices] + 1).astype("datetime64[ns]"),
                "cell": cells,
            },
            attrs={
                "meaning": "Actual initial differences separately at1Feb2008 plus60completed endpoints; not monthly mean differences",
                "delta_T": "L0 minus retained B0",
                "delta_C": "L_control minus retained B_control",
            },
        ),
        out / "common_date_difference_fields.nc",
    )
    write_dataset(
        xr.Dataset(
            maps,
            coords={
                "selected_endpoint": (
                    MONTHS[all_indices[[0, 12, 24, 36, 60]]] + 1
                ).astype("datetime64[ns]"),
                "physical_cell": np.flatnonzero(geom["active"]),
            },
            attrs={
                "geometry": "Original solver-active north then south; selected initial/12/24/36/60month maps",
                "native_H_groups_not_observation_effective_H": "Yes, labels in summaries identify distinct supports",
            },
        ),
        out / "selected_native_difference_maps.nc",
    )
    write_dataset(
        xr.Dataset(variance_maps, coords={"cell": cells}),
        out / "primary_variance_maps.nc",
    )
    for label, value in [
        ("heat_difference_identity", heat_identities),
        ("finite_response_identities", records),
        ("difference_evolution", native_records),
        ("primary_actual_ledgers", ledgers),
        ("primary_quadratic_budgets", quadratic_records),
        ("history_effect_relative_to_original_gaps", effect_scales),
    ]:
        path = out / (label + ".json")
        save(path, value)


PRIMARY = {
    "heat_difference_identity.json",
    "finite_response_identities.json",
    "difference_evolution.json",
    "primary_actual_ledgers.json",
    "primary_quadratic_budgets.json",
    "history_effect_relative_to_original_gaps.json",
    "primary_variance_maps.nc",
    "selected_native_difference_maps.nc",
    "common_date_difference_fields.nc",
    "L0_primary_native_summaries.json",
    "L_control_primary_native_summaries.json",
}


def model_windows():
    result = {"full479": MONTHS[1:]}
    for years in [10, 20, 30]:
        n = years * 12
        result[f"prefix{years}yr"] = MONTHS[1 : 1 + n]
        result[f"trailing{years}yr"] = MONTHS[-n:]
    result.update(observed_windows())
    return result


def _spectra(root, out, geometry, parent, signature):
    geom, cells, area, groups, W, R = geometry
    groups = groups_with_fronts(root, groups)
    with xr.open_dataset(parent / "L0_common.nc") as d:
        full = d.temperature_anomaly.values
        atm = d.applied_atmospheric_tendency.values
        ek = d.applied_ekman_tendency.values
    with xr.open_dataset(parent / "L_control_common.nc") as d:
        control = d.temperature_anomaly.values
    maps = {}
    long_summary = {}
    for label, months in model_windows().items():
        indices = chosen_indices(months)
        records = {"L0": full[indices], "L_control": control[indices]}
        if label in observed_windows():
            records["Argo"], clock = observation_context(
                root, months, cells, with_clock=True
            )
        # Do not compare full40yr model power against15yr Argo power.
        for detrended in [False, True]:
            mode = "linear_detrended" if detrended else "primary_mean_removed"
            for name, values in records.items():
                path = out / "spectra" / label / (name + "_" + mode + ".json")
                path.parent.mkdir(parents=True, exist_ok=True)

                def record(values=values, name=name):
                    row = {}
                    for group, use in groups.items():
                        if not use.any():
                            continue
                        summary, bandmaps = spectral_summary(
                            values[:, use], area[use], detrended
                        )
                        row[group] = summary
                    return {
                        "results": row,
                        **spectral_clock(months, clock if name == "Argo" else None),
                        "sampling": "Monthly-index12samples/year despite unequal physical calendar months; actual production budgets use real durations",
                        "no_robust_independent_interdecadal_realizations_claimed": True,
                    }

                derived_json(out, path, signature, record)

                if label == "full479" and not detrended:
                    summary, bandmaps = spectral_summary(values, area, False)
                    for band, value in bandmaps.items():
                        maps[name + "_" + band + "_variance_K2"] = (("cell",), value)
            if label == "full479":
                for name, values in records.items():
                    long_summary[name + "/" + mode] = {}
                    for group, use in groups.items():
                        if not use.any():
                            continue
                        transformed = (
                            linear_detrend(values[:, use], axis=0, type="linear")
                            if detrended
                            else values[:, use]
                        )
                        long_summary[name + "/" + mode][group] = {
                            "signed_area_time_mean_K": float(
                                np.mean(values[:, use], axis=0)
                                @ (area[use] / area[use].sum())
                            ),
                            "area_mean_local_variance_K2": float(
                                transformed.var(0) @ (area[use] / area[use].sum())
                            ),
                            "regional_series_K": transformed
                            @ (area[use] / area[use].sum()),
                            "variance_estimator_detrended": detrended,
                        }
            # Matched forcing/state temporal labels; descriptive cross-spectra only.
            if label in ["full479", "Argo_full2004_2018", "O02_Feb2008_60"]:
                for name in ["L0", "L_control"]:
                    for source_name, source in [
                        ("atmospheric", atm[indices - 1]),
                        ("Ekman", ek[indices - 1]),
                        ("combined", atm[indices - 1] + ek[indices - 1]),
                    ]:
                        path = (
                            out
                            / "spectra"
                            / label
                            / (name + "_" + source_name + "_cross_" + mode + ".json")
                        )

                        def crossrecord(name=name, source=source):
                            return {
                                group: cross_spectral_summary(
                                    records[name][:, use],
                                    source[:, use],
                                    area[use],
                                    detrended,
                                )
                                for group, use in groups.items()
                                if use.any()
                            }

                        derived_json(out, path, signature, crossrecord)
    # Full-record/control differences are descriptive, not isolated process effects.
    for band in ["longer_than7yr", "1to7yr", "subannual"]:
        maps["L0_minus_control_" + band + "_variance_K2"] = (
            ("cell",),
            maps["L0_" + band + "_variance_K2"][1]
            - maps["L_control_" + band + "_variance_K2"][1],
        )
    write_dataset(
        xr.Dataset(
            maps,
            coords={"cell": cells},
            attrs={
                "units": "K2",
                "primary": "Full479monthly endpoints,mean removed,boxcar12samples/year",
                "scope": "Original O02 footprints; unresolved bands would be NaN,not zero",
            },
        ),
        out / "full_record_band_variance_maps.nc",
    )
    path = out / "long_regional_series.json"
    save(path, long_summary)


def _long(root, out, geometry, parent, signature):
    geom, cells, area, groups, W, R = geometry
    groups = groups_with_fronts(root, groups)
    for phase in PHASES:
        with xr.open_dataset(parent / (phase + "_common.nc")) as d:
            all_values = d.temperature_anomaly.values
        native = read(parent / (phase + "_native_history.json"))
        for label, months in model_windows().items():
            if label in observed_windows():
                continue
            indices = chosen_indices(months)
            values = all_values[indices]
            path = out / "long_windows" / (phase + "_" + label + ".json")
            path.parent.mkdir(parents=True, exist_ok=True)

            def compute(values=values, indices=indices):
                result = {
                    "regions": {},
                    "first_month": str(months[0]),
                    "last_month": str(months[-1]),
                    "samples": len(months),
                }
                for name, use in groups.items():
                    if not use.any():
                        continue
                    row = stat.amplitude(values[:, use], area[use])["summary"]
                    regional = values[:, use] @ (area[use] / area[use].sum())
                    row["regional_linear_trend_K_per_nominal_year"] = float(
                        np.polyfit(np.arange(len(regional)) / 12, regional, 1)[0]
                    )
                    row["trend_is_descriptive_not_model_parameter_fit"] = True
                    result["regions"][name] = row
                candidates = [
                    {
                        "month": str(MONTHS[i]),
                        "hemisphere": h,
                        "minimum_K": native[i]["hemispheres"][h]["minimum_K"],
                        "maximum_K": native[i]["hemispheres"][h]["maximum_K"],
                    }
                    for i in indices
                    for h in HEMISPHERES
                ]
                result["native_minimum"] = min(candidates, key=lambda x: x["minimum_K"])
                result["native_maximum"] = max(candidates, key=lambda x: x["maximum_K"])
                result["interpretation"] = (
                    "Same completed long trajectory; prefix/trailing changes mix period,finite-window and possible trend effects,not new initial-condition experiments"
                )
                return result

            derived_json(out, path, signature, compute)

        print("Long descriptive windows complete", phase, flush=True)


V2 = cache.BASE / "v04l"
L_SEAL = "ae75ce735df4539afc8c032dd8660882bb5d5c6fa4e410e5f81782416cddbc7a"
AGGREGATE = {
    p + "_" + suffix
    for p in PHASES
    for suffix in ("common.nc", "native_history.json", "actual_monthly_ledgers.json")
}


def inventory(stage):
    if stage == "aggregate":
        return AGGREGATE
    if stage == "primary":
        return PRIMARY
    if stage == "long":
        return {
            f"long_windows/{p}_{label}.json"
            for p in PHASES
            for label in model_windows()
            if label not in observed_windows()
        }
    if stage == "observations":
        names = set()
        for label in observed_windows():
            extra = (
                ["Argo_A", "B0", "B_control"] if label == "O02_Feb2008_60" else ["Argo"]
            )
            names.update(
                f"windows/{label}/{name}.json"
                for name in PHASES + extra + ["L0_gaps", "L_control_gaps"]
            )
        return names
    cases.require(stage == "spectra", "Unknown analysis stage")
    names = {"long_regional_series.json", "full_record_band_variance_maps.nc"}
    for label in model_windows():
        series = PHASES + (["Argo"] if label in observed_windows() else [])
        if label in ("full479", "Argo_full2004_2018", "O02_Feb2008_60"):
            series += [
                f"{p}_{source}_cross"
                for p in PHASES
                for source in ("atmospheric", "Ekman", "combined")
            ]
        names.update(
            f"spectra/{label}/{name}_{mode}.json"
            for name in series
            for mode in ("linear_detrended", "primary_mean_removed")
        )
    return names


def _production(root, files):
    base = Path(OUT)
    seal = read(cases.verified(root, base / "integrity.json", L_SEAL, files))
    records = seal["files"]
    path = base / "production_complete.json"
    prod = read(cases.verified(root, path, records.get(str(path)), files))
    cases.require(
        prod.get("complete") is True
        and prod.get("accepted_cases") == 1916
        and prod.get("intervals") == 479,
        "Incomplete V04-L production",
    )
    cases.verified(root, CONFIG, seal["exact_publication_files"][CONFIG], files)
    return records


def _native_inputs(root, stage, records, files):
    indices = range(1, len(MONTHS)) if stage == "aggregate" else range(348, 409)
    for phase in PHASES:
        for h in HEMISPHERES:
            for i in indices:
                rec = Path(OUT) / "accepted" / phase / h / (str(MONTHS[i]) + ".json")
                receipt = read(cases.verified(root, rec, records.get(str(rec)), files))
                if i == 1:
                    initial = Path(OUT) / f"initial_{h}.nc"
                    cases.verified(
                        root, initial, receipt["dependencies"].get(str(initial)), files
                    )
                directory = Path(OUT) / phase / h / str(MONTHS[i])
                names = ["states.nc", "budget.json", "physical_exchange.json"]
                if phase == "L0":
                    names.append("tendencies.nc")
                for name in names:
                    path = directory / name
                    cases.verified(root, path, receipt["files"].get(str(path)), files)


def sealed_parent(root, records, files):
    """Explicit read-only scientific input, never a v2 hit or a migration."""
    parent = Path(OUT) / "analysis"
    for phase in [*PHASES, None]:
        path = parent / ((phase + "_" if phase else "") + "aggregate_complete.json")
        marker = read(cases.verified(root, path, records.get(str(path)), files))
        expected = {
            str(parent / n) for n in AGGREGATE if not phase or n.startswith(phase + "_")
        }
        cases.require(
            marker.get("complete") is True and set(marker["products"]) == expected,
            f"Incomplete aggregate {path}",
        )
        for key in expected:
            cases.require(
                records.get(key) == marker["products"][key],
                f"Wrong sealed aggregate identity {key}",
            )
            if not phase:
                cases.verified(root, key, records[key], files)
    return root / parent


def _run(root, stage, *, use_sealed=False, verify_only=False):
    geometry, files = cases.context(root, stage)
    records = _production(root, files)
    baseline = {}
    if stage in ("primary", "observations"):
        baseline = {
            name: cases.resolve(root, name, geometry, native=stage == "primary")
            for name in cases.PHASE
        }
    options = {
        "phases": PHASES,
        "hemispheres": HEMISPHERES,
        "integration_months": MONTHS[1:].astype(str).tolist(),
    }
    if stage in ("aggregate", "primary"):
        _native_inputs(root, stage, records, files)
        if stage == "primary":
            manifest = read(root / cases.BROOT / "integrity.json")
            for _, _, (_, paths) in baseline.values():
                for directories in paths.values():
                    for directory in directories:
                        for name in ("budget.json", "physical_exchange.json"):
                            path = Path(directory) / name
                            cases.verified(root, path, manifest.get(str(path)), files)
    else:
        windows = observed_windows() if stage == "observations" else model_windows()
        options["windows"] = {k: v.astype(str).tolist() for k, v in windows.items()}
        if use_sealed:
            parent = sealed_parent(root, records, files)
            options["parent"] = "sealed V04-L original"
        else:
            options["parent"] = _run(root, "aggregate", verify_only=verify_only)[
                "integrity"
            ]
            parent = root / V2 / "aggregate"
        for phase in PHASES:
            with xr.open_dataset(parent / (phase + "_common.nc")) as ds:
                cases.require(
                    np.array_equal(ds.cell.values, geometry[1])
                    and np.array_equal(
                        ds.endpoint_time.values, (MONTHS + 1).astype("datetime64[ns]")
                    ),
                    f"{phase}: wrong aggregate coordinates",
                )
                v = ds.temperature_anomaly
                cases.require(
                    v.dims == ("endpoint_time", "cell")
                    and v.units == "K"
                    and np.isfinite(v.values).all(),
                    f"{phase}: invalid aggregate temperature",
                )
                if phase == "L0":
                    cases.require(
                        np.array_equal(
                            ds.forcing_month.values, MONTHS[1:].astype("datetime64[ns]")
                        ),
                        "Invalid L0 forcing months",
                    )
    dependencies = cache.identity(
        "V04-L", stage, files, options, {k: v[1] for k, v in baseline.items()}
    )

    def build(out, key):
        if stage == "aggregate":
            _aggregate(root, out, geometry)
        elif stage == "primary":
            _primary(root, out, geometry, baseline)
        elif stage == "observations":
            _observations(root, out, geometry, parent, baseline, key)
        elif stage == "long":
            _long(root, out, geometry, parent, key)
        else:
            _spectra(root, out, geometry, parent, key)

    return cache.stage_cache(
        root / V2 / stage,
        dependencies,
        inventory(stage),
        None if verify_only else build,
    )


def aggregate(root):
    return _run(root, "aggregate")


def primary_history(root):
    return _run(root, "primary")


def compare_observations(root, *, use_sealed=False):
    return _run(root, "observations", use_sealed=use_sealed)


def spectra(root, *, use_sealed=False):
    return _run(root, "spectra", use_sealed=use_sealed)


def long_statistics(root, *, use_sealed=False):
    return _run(root, "long", use_sealed=use_sealed)
