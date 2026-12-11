"""V04-I regional offline anomalous geostrophic transport; no solver entry point."""

import numpy as np
import xarray as xr

from ssta_model.analysis.observed_heat_budget import (
    align_monthly,
    longer_intervals,
    weighted_moments,
)
from ssta_model.argo_observations import write_dataset
from ssta_model.atmospheric_forcing_characterization import read, save
from ssta_model.coeval_surface_reference import OUT as H2
from ssta_model.depth_dependent_circulation import geometry

OUT = "runs/scientific_analysis/v04i_anomalous_geostrophic_transport"
G = "runs/scientific_analysis/v04g_observed_heat_budget"
R = 6371000.0
SCALE = 1025 * 3990 / 86400


def centre(x):
    if len(x) != 180:
        raise ValueError("Require180 aligned calendar months")
    climate = x.reshape(15, 12, *x.shape[1:]).mean(0)
    return x - climate[np.arange(180) % 12], climate


def gradient(field, lat):
    x = np.asarray(field, float)
    gx = (np.roll(x, -1, 1) - np.roll(x, 1, 1)) / (
        2 * R * np.deg2rad(1) * np.cos(np.deg2rad(lat))[:, None]
    )
    gy = np.full_like(x, np.nan)
    gy[1:-1] = (x[2:] - x[:-2]) / (2 * R * np.deg2rad(1))
    return np.stack([gx, gy], axis=-1)


def vector_heating(velocity, grad):
    return -np.sum(velocity * grad, axis=-1) * 86400


def paired(flux, edges, tracer, base, volume):
    """Shared first-order upwind face tracer, outward divergence, positive upward inflow."""
    flux = np.atleast_2d(flux)
    tracer = np.broadcast_to(tracer, (len(flux), len(volume)))
    base = np.broadcast_to(base, tracer.shape)
    a, b = edges.T
    face = np.where(flux >= 0, tracer[:, a], tracer[:, b])
    D = np.zeros_like(tracer)
    horizontal = np.zeros_like(tracer)
    for t in range(len(flux)):
        np.add.at(D[t], a, flux[t])
        np.add.at(D[t], b, -flux[t])
        np.add.at(horizontal[t], a, -flux[t] * face[t])
        np.add.at(horizontal[t], b, flux[t] * face[t])
    up = np.maximum(D, 0)
    down = np.maximum(-D, 0)
    divergence = D * tracer
    exchange = up * (base - tracer)
    result = (horizontal + divergence + exchange) / volume * 86400
    conservative = (horizontal + up * base - down * tracer) / volume * 86400
    np.testing.assert_allclose(result, conservative, atol=2e-12, rtol=2e-11)
    return {
        "total": result,
        "horizontal": horizontal / volume * 86400,
        "divergence": divergence / volume * 86400,
        "exchange": exchange / volume * 86400,
        "D": D,
        "up": up,
        "down": down,
    }


def graph(cells, shape, lat, wet):
    lookup = {int(c): i for i, c in enumerate(cells)}
    edges = []
    axes = []
    lengths = []
    ny, nx = shape
    for c, i in lookup.items():
        y, x = divmod(c, nx)
        for dy, dx, axis in [(0, 1, 0), (1, 0, 1)]:
            target = (y + dy) * nx + (x + dx) % nx
            j = lookup.get(target)
            if j is None or y + dy >= ny or not (wet[i] and wet[j]):
                continue
            edges.append([i, j])
            axes.append(axis)
            lengths.append(
                R
                * np.deg2rad(1)
                * (1 if axis == 0 else np.cos(np.deg2rad(lat[y] + 0.5)))
            )
    edges = np.array(edges, int)
    degree = np.bincount(edges.ravel(), minlength=len(cells))
    return edges, np.array(axes), np.array(lengths), degree == 4


def faces(transport, edges, axes, lengths):
    return (
        0.5
        * (transport[..., edges[:, 0], axes] + transport[..., edges[:, 1], axes])
        * lengths
    )


def covariance(x, y, days, area):
    w = days / days.sum()
    a = area / area.sum()
    xx = x - w @ x
    yy = y - w @ y
    return float((w @ (xx * yy)) @ a)


def run(root):
    from time import perf_counter

    from ssta_model.analysis.forcing_representation import band_masks, slab_gain
    from ssta_model.coeval_surface_reference import lag_acf
    from ssta_model.expanded_annual_forcing import config as annual_config

    start = perf_counter()
    out = root / OUT
    g = geometry(root)
    with xr.open_dataset(root / H2 / "monthly_circulation_diagnostics.nc") as d:
        cells = d.cell.values
        uv = d.calendar_month_anomaly_surface.values
        shear = d.calendar_month_anomaly_shear.values
        season = d.full_mean_departure_layer.values
    ids = np.searchsorted(g["cells"], cells)
    A = g["area"][ids]
    H = g["H"][ids]
    V = A * H
    with xr.open_dataset(
        root
        / "data/processed/argo_fixed_layer/potential_temperature/argo_fixed_layer_potential_temperature.nc"
    ) as d:
        shape = (d.sizes["latitude"], d.sizes["longitude"])
        lat = d.latitude.values
        absolute = d.theta_candidate.values.reshape(180, -1)
        temperature = d.theta_prime_candidate.values.reshape(180, -1)[:, cells]
        mean = absolute.mean(0).reshape(shape)
        time = d.time.values
        bounds = d.time_bounds.values
    from ssta_model.analysis.observed_heat_budget import intervals

    days, left = intervals(time, bounds)
    grad = gradient(mean, lat).reshape(-1, 2)[cells]
    hfield = np.full(np.prod(shape), np.nan)
    hfield[g["cells"]] = g["H"]
    gh = gradient(hfield.reshape(shape), lat).reshape(-1, 2)[cells]
    with xr.open_dataset(
        root
        / "runs/scientific_analysis/v04a_subsurface_anomaly_diagnosis/subsurface_anomalies.nc"
    ) as d:
        base = d.base_area_climatology.values.mean(0)[ids]
        baseprime = d.base_area_anomaly.values[:, ids]
        rate = d.rate.values[ids]
    corrected = grad - (base - mean.ravel()[cells])[:, None] * gh / H[:, None]
    # Original native background SST gradients, volume weighted before footprint aggregation.
    pieces = g["pieces"]
    use = np.isin(pieces["row"], ids)
    row = pieces["row"][use]
    ni = pieces["native_flat_index"][use]
    cache = annual_config(root)["inputs"]["ekman_cache"]
    with xr.open_dataset(root / cache / "north_native.nc") as d:
        proxy = np.stack(
            [d.gradient_east.values.ravel()[ni], d.gradient_north.values.ravel()[ni]],
            axis=1,
        )
    proxygrad = np.stack(
        [
            np.bincount(
                row,
                weights=pieces["overlap_area"][use]
                * pieces["native_H"][use]
                * proxy[:, axis],
                minlength=len(g["cells"]),
            )
            / g["volume"]
            for axis in range(2)
        ],
        axis=1,
    )[ids]
    monthly = {
        "geo_layer_vector": vector_heating(uv + shear, grad),
        "geo_surface_layer_gradient": vector_heating(uv, grad),
        "geo_shear_vector": vector_heating(shear, grad),
        "geo_surface_SST_proxy": vector_heating(uv, proxygrad),
        "geo_variable_H_gradient_sensitivity": vector_heating(uv + shear, corrected),
        "geo_seasonal_inclusive": vector_heating(season, grad),
    }
    # Wet geometry and ocean paths: H corrected full-wet flag, plus original pair paths.
    wet = g["fullwet"][ids]
    edges, axes, lengths, core = graph(cells, shape, lat, wet)
    ys, xs = np.unravel_index(cells[edges[:, 0]], shape)
    links = np.where(
        axes == 0,
        g["east_wet"][ys, xs],
        g["north_wet"][np.minimum(ys, len(lat) - 2), xs],
    )
    edges = edges[links]
    axes = axes[links]
    lengths = lengths[links]
    core = np.bincount(edges.ravel(), minlength=len(cells)) == 4
    core &= np.isfinite(base) & np.isfinite(baseprime).all(0)
    reference = g["surface_transport"][ids] + g["Ekman_transport"][ids]
    F = faces(reference, edges, axes, lengths)
    Fp = faces((uv + shear) * H[None, :, None], edges, axes, lengths)
    meanT = mean.ravel()[cells]
    refA = paired(F, edges, meanT, base, V)
    altA = paired(F[None] + Fp, edges, meanT, base, V)
    # Broadcast the reference flux to180months with observed anomaly state.
    refB = paired(
        np.broadcast_to(F, Fp.shape), edges, meanT + temperature, base + baseprime, V
    )
    altB = paired(F[None] + Fp, edges, meanT + temperature, base + baseprime, V)
    refprime = paired(np.broadcast_to(F, Fp.shape), edges, temperature, baseprime, V)
    product_means = {}
    for tag, a, b in [("background", altA, refA), ("state", altB, refB)]:
        for term in ["total", "horizontal", "divergence", "exchange"]:
            raw = a[term] - b[term]
            monthly["paired_" + tag + "_" + term + "_uncentred"] = raw
            centered, climate = centre(raw)
            monthly["paired_" + tag + "_" + term] = centered
            product_means[tag + "_" + term] = {
                "mean_K_day": raw.mean(0),
                "calendar_climatology_K_day": climate,
            }
    monthly["paired_state_interaction"] = (
        monthly["paired_state_total"] - monthly["paired_background_total"]
    )
    monthly["paired_reference_anomaly"] = refprime["total"]
    # Every comparison masks unsupported faces and bases, including tracer-neighbour availability.
    required = np.isfinite(baseprime).all(0) & np.isfinite(base)
    edgegood = required[edges].all(1) & np.isfinite(F) & np.isfinite(Fp).all(0)
    bad = np.unique(edges[~edgegood])
    core[bad] = False
    for key in list(monthly):
        if key.startswith("paired"):
            monthly[key][:, ~core] = np.nan
    with xr.open_dataset(root / G / "atmospheric_tendencies.nc") as d:
        for n in ["raw_turbulent", "raw_ekman", "annual_turbulent", "annual_ekman"]:
            monthly[n] = d[n].values[:, ids]
    monthly["gamma"] = -temperature * 86400 * 16.072239642825945 / (1025 * 3990 * H)
    interval = {n: align_monthly(x, left) for n, x in monthly.items()}
    with xr.open_dataset(root / G / "residual_products.nc") as d:
        np.testing.assert_array_equal(days, d.interval_days.values)
        obs = d.observed_tendency.values[:, ids]
        mid = d.midpoint_temperature.values[:, ids]
        original = d.B.values[:, ids]
        for n in ["advection", "exchange", "diffusion", "incoming", "gamma"]:
            interval["G_" + n] = d["term_" + n].values[:, ids]
    interval["observed_tendency"] = obs
    interval["observed_temperature"] = mid
    interval["G_residual_B"] = original
    other = (
        interval["raw_turbulent"]
        + interval["raw_ekman"]
        + interval["G_gamma"]
        + interval["G_diffusion"]
    )
    interval["footprint_reference_residual"] = (
        obs - other - interval["paired_reference_anomaly"]
    )
    interval["footprint_augmented_residual"] = (
        interval["footprint_reference_residual"] - interval["paired_state_total"]
    )
    # Original G subtraction is deliberately not labelled an operator-consistent augmentation.
    interval["G_residual_minus_vector_scale_only"] = (
        original - interval["geo_layer_vector"]
    )
    interval["G_residual_minus_paired_scale_only"] = (
        original - interval["paired_state_total"]
    )
    common = (
        np.isfinite(grad).all(1)
        & np.isfinite(proxygrad).all(1)
        & np.isfinite(corrected).all(1)
    )
    common &= (
        np.isfinite(
            np.stack(
                [
                    interval[k]
                    for k in [
                        "G_residual_B",
                        "footprint_reference_residual",
                        "paired_state_total",
                        "G_incoming",
                    ]
                ]
            )
        ).all((0, 1))
        & core
    )
    # Source comparisons retain a separate larger horizontal-only support.
    horizontal = (
        np.isfinite(grad).all(1)
        & np.isfinite(proxygrad).all(1)
        & np.isfinite(corrected).all(1)
    )
    speed = np.linalg.norm(g["surface_equivalent_velocity"][ids], axis=1)
    q = np.quantile(speed, [0.25, 0.5, 0.75])
    mag = np.linalg.norm(grad, axis=1)
    threshold = np.nanmedian(mag)
    groups = {
        "Region": np.ones(len(cells), bool),
        "H_lt50": H < 50,
        "H_50_150": (H >= 50) & (H < 150),
        "H_ge150": H >= 150,
        "Gulf_Stream": (g["footlat"][ids] <= 40) & (g["footlon"][ids] <= -60),
        "Extension": (g["footlat"][ids] >= 35)
        & (g["footlat"][ids] <= 45)
        & (g["footlon"][ids] >= -60),
        "gradient_below_median": mag <= threshold,
        "gradient_above_median": mag > threshold,
    }
    # Physical-area quartiles, not residual optimized.
    order = np.argsort(speed)
    q = np.interp([0.25, 0.5, 0.75], np.cumsum(A[order]) / A.sum(), speed[order])
    for i, (lo, hi) in enumerate(zip([-np.inf, *q], [*q, np.inf])):
        groups[f"current_quartile_{i + 1}"] = (speed > lo) & (speed <= hi)
    stats = {}
    covstats = {}
    sensitivity = {}
    spectra = {}
    maximum_identity = 0
    for name, mask in groups.items():
        use = mask & common
        a = A[use]
        stats[name] = {
            "original_H2_cells": int(mask.sum()),
            "horizontal_cells": int((mask & horizontal).sum()),
            "paired_budget_cells": int(use.sum()),
            "paired_area_fraction_of_original_group": float(
                A[use].sum() / A[mask].sum()
            )
            if mask.any()
            else None,
        }
        if not use.any():
            continue
        stats[name]["terms"] = {}
        covstats[name] = {}
        for term, x in interval.items():
            if not np.isfinite(x[:, use]).all():
                continue
            y = x[:, use]
            rowstats = weighted_moments(y, days, a)
            if term != "observed_temperature":
                rowstats["equivalent_heat_flux_W_m2"] = weighted_moments(
                    y * H[use] * SCALE, days, a
                )
            rowstats["area_mean_local_lag1_12"] = np.einsum(
                "lj,j->l", lag_acf(y)[:, :], a / a.sum()
            )[[0, 11]]
            rowstats["regional_lag1_12"] = lag_acf(y @ (a / a.sum()))[[0, 11]]
            stats[name]["terms"][term] = rowstats
        for f in ["geo_layer_vector", "paired_background_total", "paired_state_total"]:
            covstats[name][f] = {
                n: covariance(interval[f][:, use], interval[n][:, use], days, a)
                for n in [
                    "raw_turbulent",
                    "raw_ekman",
                    "annual_turbulent",
                    "annual_ekman",
                    "G_gamma",
                    "G_advection",
                    "G_exchange",
                    "G_incoming",
                    "G_residual_B",
                    "observed_tendency",
                    "observed_temperature",
                ]
            }
        ref = interval["footprint_reference_residual"][:, use]
        new = interval["footprint_augmented_residual"][:, use]
        f = interval["paired_state_total"][:, use]
        vr = weighted_moments(ref, days, a)["area_mean_local_variance_K2_day2"]
        vn = weighted_moments(new, days, a)["area_mean_local_variance_K2_day2"]
        vf = weighted_moments(f, days, a)["area_mean_local_variance_K2_day2"]
        cf = covariance(ref, f, days, a)
        err = abs(vn - (vr + vf - 2 * cf))
        maximum_identity = max(maximum_identity, err)
        np.testing.assert_allclose(vn, vr + vf - 2 * cf, atol=1e-14, rtol=2e-11)
        sensitivity[name] = {
            "residual_variance_identity_error": err,
            "reference_variance": vr,
            "augmented_variance": vn,
            "new_source_variance": vf,
            "signed_residual_source_covariance": cf,
            "three_month": {},
        }
        for term in [
            "geo_layer_vector",
            "geo_variable_H_gradient_sensitivity",
            "paired_state_total",
            "footprint_reference_residual",
            "footprint_augmented_residual",
            "G_residual_B",
        ]:
            z, dt, _ = longer_intervals(interval[term][:, use], days)
            sensitivity[name]["three_month"][term] = weighted_moments(z, dt, a)
        spectra[name] = {}
        for term in [
            "geo_layer_vector",
            "paired_background_total",
            "paired_state_total",
            "raw_turbulent",
            "raw_ekman",
            "annual_turbulent",
            "annual_ekman",
        ]:
            x = monthly[term][:, use]
            x = x - x.mean(0)
            transform = np.fft.rfft(x, axis=0)
            frequency = np.fft.rfftfreq(180, 1 / 12)
            weights = np.full(91, 2 / 180**2)
            weights[[0, -1]] /= 2
            power = abs(transform) ** 2 * weights[:, None]
            entry = {
                "frequency_cycles_year": frequency,
                "area_mean_variance_by_frequency": power @ (a / a.sum()),
                "bands": {},
            }
            for b, m in band_masks(frequency).items():
                entry["bands"][b] = float((power[m].sum(0)) @ (a / a.sum()))
            if term in ["geo_layer_vector", "paired_state_total"]:
                for label, relax in [
                    ("gamma_only", None),
                    ("gamma_plus_existing_obduction", rate[use]),
                ]:
                    gain = slab_gain(frequency, H[use], relax)
                    response = transform * gain
                    entry[label + "_temperature_variance_K2"] = float(
                        ((abs(response) ** 2 * weights[:, None]).sum(0)) @ (a / a.sum())
                    )
                    atmo = (
                        monthly["annual_turbulent"][:, use]
                        + monthly["annual_ekman"][:, use]
                    )
                    atmo = atmo - atmo.mean(0)
                    fa = np.fft.rfft(atmo, axis=0) * gain
                    entry[label + "_signed_filtered_atmospheric_covariance_K2"] = float(
                        ((response * fa.conj()).real * weights[:, None]).sum(0)
                        @ (a / a.sum())
                    )
                    entry[label + "_combined_filtered_variance_K2"] = float(
                        ((abs(response + fa) ** 2 * weights[:, None]).sum(0))
                        @ (a / a.sum())
                    )
            spectra[name][term] = entry
    fields = {n: (("time", "cell"), x) for n, x in monthly.items()}
    fields.update(
        {"interval_" + n: (("interval", "cell"), x) for n, x in interval.items()}
    )
    fields.update(
        {
            "area": (("cell",), A),
            "H": (("cell",), H),
            "layer_background_temperature": (("cell",), meanT),
            "base_background_temperature": (("cell",), base),
            "layer_gradient": (("cell", "component"), grad),
            "model_SST_proxy_gradient": (("cell", "component"), proxygrad),
            "variable_H_corrected_gradient": (("cell", "component"), corrected),
            "paired_core": (("cell",), core),
            "matched_budget_support": (("cell",), common),
            "horizontal_support": (("cell",), horizontal),
            "interval_days": (("interval",), days),
            "time_bounds": (("time", "bounds"), bounds),
            "reference_face_flux": (("face",), F),
            "anomalous_face_flux": (("time", "face"), Fp),
            "edge_cells": (("face", "endpoint"), cells[edges]),
            "reference_D": (("cell",), refA["D"][0]),
            "augmented_D": (("time", "cell"), altA["D"]),
            "reference_B_up": (("cell",), refA["up"][0]),
            "augmented_B_up": (("time", "cell"), altA["up"]),
            "reference_B_down": (("cell",), refA["down"][0]),
            "augmented_B_down": (("time", "cell"), altA["down"]),
        }
    )
    ds = xr.Dataset(
        fields,
        coords={
            "time": time,
            "cell": cells,
            "interval": np.arange(179),
            "component": ["east", "north"],
        },
        attrs={
            "tendency_units": "K/day, except observed_temperature K",
            "flux_equivalence": "rho*cp*H/86400, W/m2",
            "corrected_equation": "V*tendency=-sum(Fout*Tface)+Bup*Tbase-Bdown*Tcell",
            "upward_sign_authorization": "Explicit user confirmation restores original physics; initial failed counterexample retained",
            "face_tracer": "First-order upwind, same reconstruction all contrasts; no substituted unknown inflow tracer",
            "time_alignment": "Actual G midpoint gaps and duration-weighted adjacent monthly products; operator-consistent footprint reference and augmentation use identical quadrature, not original G E3 operator",
            "production_operator_replaced": 0,
        },
    )
    write_dataset(ds, out / "tendency_diagnostics.nc")
    save(out / "statistics.json", stats)
    save(out / "signed_covariances.json", covstats)
    save(out / "residual_and_interval_sensitivity.json", sensitivity)
    save(out / "spectra_and_slab_response.json", spectra)
    save(out / "uncentred_product_means.json", product_means)
    # Restriction-domain boundary flux equals summed divergence; internal faces cancel.
    boundary = np.sum(Fp[:, core[edges[:, 0]] & ~core[edges[:, 1]]], axis=1) - np.sum(
        Fp[:, ~core[edges[:, 0]] & core[edges[:, 1]]], axis=1
    )
    np.testing.assert_allclose(
        (altA["D"] - refA["D"])[:, core].sum(1), boundary, atol=2e-7, rtol=2e-12
    )
    switch = (np.sign(altA["D"]) != np.sign(refA["D"]))[:, core]
    save(
        out / "physical_verification.json",
        {
            "passed": True,
            "H2_cells": len(cells),
            "horizontal_cells": int(horizontal.sum()),
            "paired_core_cells": int(core.sum()),
            "matched_budget_cells": int(common.sum()),
            "new_integrations": 0,
            "upward_sign_corrected_as_authorized": True,
            "max_residual_variance_identity_error": maximum_identity,
            "paired_conservative_gradient_identity_verified": True,
            "internal_face_and_restricted_boundary_ledger_verified": True,
            "up_down_direction_switch_fraction_month_cells": float(switch.mean()),
            "upward_anomaly_is_not_positive_part_of_anomalous_D": True,
            "no_3D_product_claimed": True,
            "runtime_seconds": perf_counter() - start,
        },
    )
    return read(out / "physical_verification.json")


def supplement(root):
    from ssta_model.analysis import variability as stat
    from ssta_model.analysis.unreconstructed_response import O02

    out = root / OUT
    with xr.open_dataset(out / "tendency_diagnostics.nc") as d:
        d = d.load()
    cells = d.cell.values
    A = d.area.values
    common = d.matched_budget_support.values.astype(bool)
    dt = d.interval_days.values
    with xr.open_dataset(
        root
        / "runs/scientific_analysis/v04f_f72_historical_forcing/response/comparison_maps.nc"
    ) as m:
        m = m.sel(cell=cells)
        observed = m.Argo_A_local_variance_K2.values
        deficits = {
            c: observed - m[c + "_local_variance_K2"].values for c in ["B0", "F0", "D0"]
        }
    result = {
        "deficit_window": "Original F O02 Feb2008-Jan2013 matched60samples, not full15year observed variance",
        "heating_window": "Full2004-2018; matched60source-window sensitivity also retained",
        "deficit_associations": {},
        "spatial_pairs": {},
        "mean_anomaly_separation": {},
        "vector_covariance": {},
    }
    months = d.time.values.astype("datetime64[M]")
    w60 = (months >= np.datetime64("2008-02")) & (months <= np.datetime64("2013-01"))
    use = common
    a = A[use] / A[use].sum()

    def correlation(x, y, weight):
        x = x - weight @ x
        y = y - weight @ y
        den = np.sqrt((weight @ (x * x)) * (weight @ (y * y)))
        return float(weight @ (x * y) / den) if den > 0 else None

    for term in ["geo_layer_vector", "paired_background_total", "paired_state_total"]:
        x = d[term].values
        localvar = np.var(x, axis=0)
        local60 = np.var(x[w60], axis=0)
        result["deficit_associations"][term] = {}
        for model, deficit in deficits.items():
            good = use & np.isfinite(deficit)
            aa = A[good] / A[good].sum()
            boundary = np.median(deficit[good])
            high = good & (deficit >= boundary)
            result["deficit_associations"][term][model] = {
                "signed_area_weighted_correlation_heating_variance_vs_deficit": correlation(
                    localvar[good], deficit[good], aa
                ),
                "matched60_correlation": correlation(local60[good], deficit[good], aa),
                "fraction_heating_variance_weight_in_upper_half_deficit_cells": float(
                    np.sum(A[high] * localvar[high]) / np.sum(A[good] * localvar[good])
                ),
                "fraction_negative_or_zero_deficits": float(
                    A[good & (deficit <= 0)].sum() / A[good].sum()
                ),
            }
        with np.load(root / O02 / "pairs_North_Atlantic.npz") as pairs:
            # Original pairs index the full O02 population; map through original cell ids.
            with xr.open_dataset(root / G / "mapped_observed_terms.nc") as original:
                allcells = original.cell.values
            index = {int(c): i for i, c in enumerate(cells)}
            mapping = np.array([index.get(int(c), -1) for c in allcells])
            p = pairs["pairs"]
            keep = (mapping[p] >= 0).all(1)
            p = p[keep]
            keep2 = use[mapping[p]].all(1)
            p = p[keep2]
            dist = pairs["distance_km"][keep][keep2]
            direction = pairs["direction"][keep][keep2]
            result["spatial_pairs"][term] = stat.coherence(
                x, A, mapping[p], dist, direction, pairs["bin_edges_km"]
            )
    for tag in ["background", "state"]:
        for part in ["total", "horizontal", "divergence", "exchange"]:
            raw = d[f"paired_{tag}_{part}_uncentred"].values[:, use]
            centered = d[f"paired_{tag}_{part}"].values[:, use]
            result["mean_anomaly_separation"][tag + "_" + part] = {
                "signed_area_mean_raw_K_day": float(raw.mean(0) @ a),
                "area_RMS_local_time_mean_K_day": float(
                    np.sqrt((raw.mean(0) ** 2) @ a)
                ),
                "raw_RMS_K_day": float(np.sqrt(np.mean(raw**2, axis=0) @ a)),
                "calendar_centred_RMS_K_day": float(
                    np.sqrt(np.mean(centered**2, axis=0) @ a)
                ),
                "max_abs_calendar_mean_after_centring": float(
                    abs(centered.reshape(15, 12, len(a)).mean(0)).max()
                ),
            }
    s = d.interval_geo_surface_layer_gradient.values[:, use]
    v = d.interval_geo_shear_vector.values[:, use]
    total = d.interval_geo_layer_vector.values[:, use]

    def var(x):
        return weighted_moments(x, dt, A[use])["area_mean_local_variance_K2_day2"]

    cov = covariance(s, v, dt, A[use])
    np.testing.assert_allclose(
        var(total), var(s) + var(v) + 2 * cov, atol=1e-14, rtol=2e-11
    )
    result["vector_covariance"] = {
        "surface_variance": var(s),
        "shear_variance": var(v),
        "signed_covariance": cov,
        "combined_variance": var(total),
        "identity_verified": True,
    }
    # Full404 horizontal statistics explicitly separate from paired299 budget support.
    result["horizontal_all404"] = {}
    for term in [
        "geo_layer_vector",
        "geo_surface_layer_gradient",
        "geo_shear_vector",
        "geo_surface_SST_proxy",
        "geo_variable_H_gradient_sensitivity",
        "geo_seasonal_inclusive",
    ]:
        result["horizontal_all404"][term] = weighted_moments(
            d["interval_" + term].values, dt, A
        )
    save(out / "supplementary_structure_and_covariance.json", result)
    return {
        "supplement_complete": True,
        "spatial_pair_definitions": "Original O02 NorthAtlantic distance/direction bins, intersected exact cells",
    }


def figures(root):
    import matplotlib

    matplotlib.use("Agg")
    import matplotlib.pyplot as plt

    out = root / OUT
    dest = out / "figures"
    dest.mkdir(exist_ok=False)
    with xr.open_dataset(out / "tendency_diagnostics.nc") as d:
        d = d.load()
    with xr.open_dataset(root / H2 / "monthly_circulation_diagnostics.nc") as h:
        x = h.longitude.values
        y = h.latitude.values
    use = d.matched_budget_support.values.astype(bool)
    area = d.area.values
    weight = area[use] / area[use].sum()

    def panel(fig, ax, z, title, signed=False):
        ok = np.isfinite(z)
        lim = np.quantile(abs(z[ok]), 0.98)
        im = ax.scatter(
            x[ok],
            y[ok],
            c=z[ok],
            s=9,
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
        fig.colorbar(im, ax=ax, shrink=0.8, extend="both" if signed else "max")

    def finish(fig, name):
        fig.tight_layout()
        for ext in ["png", "pdf"]:
            fig.savefig(dest / (name + "." + ext), dpi=150)
        plt.close(fig)

    fig, ax = plt.subplots(2, 2, figsize=(12, 8))
    with xr.open_dataset(root / H2 / "monthly_circulation_diagnostics.nc") as h:
        velocity = np.sqrt(
            np.mean(np.sum(h.calendar_month_anomaly_layer.values**2, axis=2), axis=0)
        )
    panel(fig, ax[0, 0], velocity * 1000, "Conditional anomalous current RMS (mm/s)")
    panel(
        fig,
        ax[0, 1],
        np.linalg.norm(d.layer_gradient.values, axis=1) * 1e5,
        "Layer mean gradient (K/100km)",
    )
    panel(
        fig,
        ax[1, 0],
        np.sqrt(np.mean(d.geo_layer_vector.values**2, axis=0)),
        "Vector-product heating RMS (K/day)",
    )
    panel(
        fig,
        ax[1, 1],
        d.paired_background_total_uncentred.values.mean(0),
        "Paired background raw signed mean (K/day)",
        True,
    )
    finish(fig, "figure_1_currents_gradients_heating")
    fig, ax = plt.subplots(2, 2, figsize=(12, 8))
    stats = read(out / "statistics.json")
    names = ["H_50_150", "H_ge150", "Gulf_Stream", "Extension"]
    for k, term in enumerate(
        ["geo_layer_vector", "paired_state_total", "raw_turbulent", "raw_ekman"]
    ):
        ax[0, 0].bar(
            np.arange(4) + (k - 1.5) * 0.18,
            [stats[n]["terms"][term]["RMS_K_day"] for n in names],
            width=0.18,
            label=term,
        )
    ax[0, 0].set(
        xticks=np.arange(4),
        xticklabels=names,
        ylabel="RMS K/day",
        title="Identical paired/budget support",
    )
    ax[0, 0].legend(fontsize=7)
    panel(fig, ax[0, 1], d.H.values, "Original effective H (m)")
    for term in [
        "geo_layer_vector",
        "paired_state_total",
        "raw_turbulent",
        "raw_ekman",
    ]:
        ax[1, 0].plot(d.time.values, d[term].values[:, use] @ weight, label=term)
    ax[1, 0].set(ylabel="Regional-mean K/day", title="Spatial cancellation retained")
    ax[1, 0].legend(fontsize=7)
    spectra = read(out / "spectra_and_slab_response.json")["Region"]
    for term in [
        "geo_layer_vector",
        "paired_state_total",
        "raw_turbulent",
        "raw_ekman",
    ]:
        sp = spectra[term]
        ax[1, 1].loglog(
            sp["frequency_cycles_year"][1:],
            sp["area_mean_variance_by_frequency"][1:],
            label=term,
        )
    ax[1, 1].set(
        xlabel="Cycles/year",
        ylabel="Variance per Fourier bin (K/day)²",
        title="15years, not interdecadal validation",
    )
    ax[1, 1].legend(fontsize=7)
    finish(fig, "figure_2_regimes_and_structure")
    fig, ax = plt.subplots(2, 2, figsize=(12, 8))
    panel(
        fig,
        ax[0, 0],
        np.sqrt(np.nanmean(d.paired_state_interaction.values**2, axis=0)),
        "State interaction RMS (K/day)",
    )
    panel(
        fig,
        ax[0, 1],
        np.mean(np.sign(d.augmented_D.values) != np.sign(d.reference_D.values), axis=0),
        "Up/down switch fraction",
    )
    for term in [
        "G_residual_B",
        "footprint_reference_residual",
        "footprint_augmented_residual",
    ]:
        z = d["interval_" + term].values[:, use]
        ax[1, 0].plot(np.arange(179), z @ weight, label=term)
    ax[1, 0].set(
        xlabel="Actual midpoint interval",
        ylabel="Regional-mean residual K/day",
        title="G reference distinguished from footprint contrast",
    )
    ax[1, 0].legend(fontsize=7)
    residual = read(out / "residual_and_interval_sensitivity.json")
    ax[1, 1].bar(
        np.arange(4) - 0.18,
        [residual[n]["reference_variance"] for n in names],
        width=0.36,
        label="Footprint reference",
    )
    ax[1, 1].bar(
        np.arange(4) + 0.18,
        [residual[n]["augmented_variance"] for n in names],
        width=0.36,
        label="With anomalous paired transport",
    )
    ax[1, 1].set(
        xticks=np.arange(4),
        xticklabels=names,
        ylabel="Area-mean local residual variance (K/day)²",
        title="No fitted source amplitude",
    )
    ax[1, 1].legend(fontsize=7)
    finish(fig, "figure_3_exchange_and_residuals")
    return {"figure_families": 3}


def comparison_structure(root):
    """All retained comparison components, same original spatial pairs and nominal monthly FFT."""
    from ssta_model.analysis import variability as stat
    from ssta_model.analysis.unreconstructed_response import O02

    out = root / OUT
    with xr.open_dataset(out / "tendency_diagnostics.nc") as d:
        d = d.load()
    with xr.open_dataset(root / G / "mapped_observed_terms.nc") as original:
        allcells = original.cell.values
    cells = d.cell.values
    area = d.area.values
    use = d.matched_budget_support.values.astype(bool)
    a = area[use] / area[use].sum()
    lookup = {int(c): i for i, c in enumerate(cells)}
    mapping = np.array([lookup.get(int(c), -1) for c in allcells])
    with np.load(root / O02 / "pairs_North_Atlantic.npz") as pairs:
        p = pairs["pairs"]
        keep = (mapping[p] >= 0).all(1)
        p = p[keep]
        keep2 = use[mapping[p]].all(1)
        p = p[keep2]
        distance = pairs["distance_km"][keep][keep2]
        direction = pairs["direction"][keep][keep2]
        bins = pairs["bin_edges_km"]
    result = {
        "definition": "Actual179 G midpoint intervals, nominal12samples/year FFT only for spectral scale; no regularization of physical budget durations",
        "original_O02_pairs_retained": len(p),
        "terms": {},
    }
    for term in [
        "geo_layer_vector",
        "geo_surface_layer_gradient",
        "geo_shear_vector",
        "geo_surface_SST_proxy",
        "paired_background_total",
        "paired_state_total",
        "paired_state_interaction",
        "raw_turbulent",
        "raw_ekman",
        "annual_turbulent",
        "annual_ekman",
        "G_gamma",
        "G_advection",
        "G_exchange",
        "G_incoming",
        "observed_tendency",
        "observed_temperature",
    ]:
        x = d["interval_" + term].values
        z = x[:, use] - x[:, use].mean(0)
        n = len(z)
        f = np.fft.rfftfreq(n, 1 / 12)
        fac = np.full(len(f), 2 / n**2)
        fac[0] /= 2
        power = abs(np.fft.rfft(z, axis=0)) ** 2 * fac[:, None]
        result["terms"][term] = {
            "frequency_cycles_year": f,
            "local_area_mean_variance_by_frequency": power @ a,
            "regional_mean_variance_by_frequency": abs(np.fft.rfft(z @ a)) ** 2 * fac,
            "directional_spatial_correlations": stat.coherence(
                x, area, mapping[p], distance, direction, bins
            ),
        }
    save(out / "all_component_structure.json", result)
    return {"original_O02_pairs_retained": len(p), "components": len(result["terms"])}


def verify(root):
    import hashlib
    import subprocess

    from ssta_model.data.prepare import checksum
    from ssta_model.historical_transport import verify_records

    out = root / OUT
    versions = read(out / "authorized_document_versions_final.json")

    def protected(records):
        for path, expected in records.items():
            actual = checksum(root / path)
            if actual == expected:
                continue
            if path not in versions or actual != versions[path]["current_sha256"]:
                raise ValueError("Protected input changed: " + path)
            matches = [
                p
                for p in versions[path]["exact_predecessors"]
                if p["sha256"] == expected
            ]
            if not matches:
                raise ValueError("Unknown predecessor document: " + path)
            p = matches[0]
            if "archive" in p:
                raw = (root / p["archive"]).read_bytes()
            else:
                raw = subprocess.check_output(
                    ["git", "show", p["revision"] + ":" + path], cwd=root
                )
            assert hashlib.sha256(raw).hexdigest() == expected

    parent = {}
    for folder in [
        "runs/scientific_analysis/v04g2_transport_representativeness",
        "runs/scientific_analysis/v04h_depth_dependent_circulation",
        H2,
    ]:
        receipt = read(root / folder / "completion_receipt.json")
        assert receipt["complete"]
        assert (
            checksum(root / folder / "integrity.json")
            == receipt["final_integrity_sha256"]
        )
        assert (
            checksum(root / folder / "final_readonly_verification.log")
            == receipt["final_readonly_log_sha256"]
        )
        protected(read(root / folder / "integrity.json"))
        parent[folder] = len(read(root / folder / "integrity.json"))
    verify_records(root, read(out / "parent_files.json"))
    protected(read(out / "clarified_predecessors.json"))
    verify_records(root, read(out / "scientific_input_fingerprints.json"))
    verify_records(root, read(out / "integrity.json"))
    for p in (out / "execution_sources").glob("*/manifest.json"):
        verify_records(p.parent, read(p))
    proof = read(out / "physical_verification.json")
    assert proof["passed"] and proof["new_integrations"] == 0
    assert proof["max_residual_variance_identity_error"] < 1e-14
    old = read(
        root / "runs/scientific_analysis/v04f_f72_historical_forcing/preflight.json"
    )
    other = root.parent / "globetest"
    assert (
        subprocess.check_output(
            ["git", "rev-parse", "HEAD"], cwd=other, text=True
        ).strip()
        == old["sibling_head"]
    )
    assert (
        subprocess.check_output(["git", "status", "--short"], cwd=other, text=True)
        == old["sibling_status"]
    )
    assert checksum(other / ".gitignore") == old["sibling_ignore_sha256"]
    assert (
        subprocess.check_output(
            ["git", "rev-parse", "HEAD"], cwd=root, text=True
        ).strip()
        == "5808f42f622daf477425f25125b00c98b3657066"
    )
    return {
        "verified": True,
        "parent_sealed_records": parent,
        "new_sealed_records": len(read(out / "integrity.json")),
        "G2_H_H2_and_sign_preflight_preserved": True,
        "exact_document_versions_verified": True,
        "globetest_unchanged": True,
        "all_numerical_acceptance_checks_passed": True,
        "new_integrations": 0,
        "new_acquisition": False,
        "publication": False,
    }


def finalise_units_and_support(root):
    """Explicit-dimensional statistics and physical exchange outputs; original buffers immutable."""
    from ssta_model.data.prepare import checksum

    out = root / OUT
    stats = read(out / "statistics.json")
    names = {
        "signed_mean_K_day": "signed_mean_W_m2",
        "RMS_K_day": "RMS_W_m2",
        "area_mean_local_variance_K2_day2": "area_mean_local_variance_W2_m4",
        "regional_mean_variance_K2_day2": "regional_mean_variance_W2_m4",
    }
    for group in stats.values():
        for entry in group.get("terms", {}).values():
            if "equivalent_heat_flux_W_m2" in entry:
                flux = entry["equivalent_heat_flux_W_m2"]
                entry["equivalent_heat_flux_W_m2"] = {
                    names[k]: v for k, v in flux.items()
                }
    for group in stats.values():
        entry = group.get("terms", {}).get("observed_temperature")
        if entry is not None:
            for old, new in {
                "signed_mean_K_day": "signed_mean_K",
                "RMS_K_day": "RMS_K",
                "area_mean_local_variance_K2_day2": "area_mean_local_variance_K2",
                "regional_mean_variance_K2_day2": "regional_mean_variance_K2",
            }.items():
                entry[new] = entry.pop(old)
    save(out / "statistics_with_explicit_units.json", stats)
    with xr.open_dataset(out / "tendency_diagnostics.nc") as d:
        core = d.paired_core.values.astype(bool)
        area = d.area.values
        volume = area * d.H.values
        fields = {}
        for label in ["reference", "augmented"]:
            for variable in ["D", "B_up", "B_down"]:
                source = d[label + "_" + variable]
                values = source.values.copy()
                values[..., ~core] = np.nan
                fields[label + "_" + variable] = (
                    source.dims,
                    values,
                    {
                        "units": "m3/s",
                        "support": "paired_core only; unknown/partial faces missing",
                    },
                )
            val = fields[label + "_D"][1]
            fields[label + "_S_u"] = (
                d[label + "_D"].dims,
                -val / area,
                {"units": "m/s", "positive": "downward"},
            )
            fields[label + "_lambda_up"] = (
                d[label + "_D"].dims,
                fields[label + "_B_up"][1] / volume,
                {"units": "s-1"},
            )
        fields["paired_core"] = (("cell",), core)
        write_dataset(
            xr.Dataset(
                fields,
                coords={"time": d.time.values, "cell": d.cell.values},
                attrs={
                    "canonical_physical_exchange": "Only complete four-face corrected-wet support. Original tendency file D/B arrays contain internal partial-domain buffers outside paired_core; do not interpret those as physical known divergence."
                },
            ),
            out / "physical_exchange_support.nc",
        )
    save(
        out / "dimensional_and_support_accounting.json",
        {
            "original_statistics_sha256": checksum(out / "statistics.json"),
            "canonical_statistics": "statistics_with_explicit_units.json",
            "correction": "Nested equivalent_heat_flux numerical values were already W/m2; inherited generic estimator key suffixes K_day renamed without numerical changes",
            "canonical_exchange": "physical_exchange_support.nc",
            "original_tendency_dataset_sha256": checksum(
                out / "tendency_diagnostics.nc"
            ),
            "qualification": "Core304 physical D/B/S_u/lambda only; original scratch partial-face arrays outside core are not physical zeros or accepted exchange",
            "paired_core_or_matched_budget_changed": False,
            "scientific_values_on_accepted_support_changed": False,
        },
    )
    return {"units_and_physical_support_explicit": True}


def gradient_budget_sensitivity(root):
    """Explicit scale-only G contrasts; do not relabel mismatched operators as closure."""
    out = root / OUT
    with xr.open_dataset(out / "tendency_diagnostics.nc") as d:
        use = d.matched_budget_support.values.astype(bool)
        A = d.area.values[use]
        days = d.interval_days.values
        original = d.interval_G_residual_B.values[:, use]
        result = {
            "qualification": "Original G E3 residual and footprint vector sources use different spatial operators; subtraction here is algebraic scale/covariance sensitivity only, not operator-consistent closure",
            "contrasts": {},
        }
        for term in ["geo_layer_vector", "geo_variable_H_gradient_sensitivity"]:
            f = d["interval_" + term].values[:, use]
            residual = original - f

            def variance(x):
                return weighted_moments(x, days, A)["area_mean_local_variance_K2_day2"]

            c = covariance(original, f, days, A)
            error = abs(variance(residual) - (variance(original) + variance(f) - 2 * c))
            assert error < 1e-14
            long, dt, _ = longer_intervals(residual, days)
            result["contrasts"][term] = {
                "source": weighted_moments(f, days, A),
                "signed_covariance_with_G_residual": c,
                "scale_only_R_minus_f": weighted_moments(residual, days, A),
                "variance_identity_error": error,
                "three_month_scale_only_R_minus_f": weighted_moments(long, dt, A),
            }
    save(out / "gradient_residual_sensitivity.json", result)
    return result
