"""Offline fixed-interface exchange audit on frozen E3 and qualified Argo support."""

import gzip
import json
import shutil
import tomllib
from pathlib import Path
from time import perf_counter

import gsw
import numpy as np
import xarray as xr

from ssta_model.accepted_history import atomic_json, exclusive_writer, verify_files
from ssta_model.analysis.long_reference import json_finite
from ssta_model.analysis.modern_circulation import domains, quantiles
from ssta_model.analysis.subsurface_anomaly import (
    aggregate_supported,
    brackets,
    overlap_operator,
)
from ssta_model.analysis.variability import acf
from ssta_model.anomalous_geostrophic_transport import faces, graph
from ssta_model.argo_observations import write_dataset
from ssta_model.argo_potential_temperature import SOURCE_S, SOURCE_T
from ssta_model.coeval_surface_reference import HROOT, MONTHLY
from ssta_model.coeval_surface_reference import OUT as H2
from ssta_model.data.argo_fixed_layer import (
    monthly_coordinates,
    normalise_source,
    pressure_depth,
)
from ssta_model.data.argo_thermodynamics import aligned_historical_sources
from ssta_model.data.circulation_selection import supplied_faces
from ssta_model.data.prepare import checksum
from ssta_model.data.preview import aggregate, block_layout
from ssta_model.depth_dependent_circulation import geometry
from ssta_model.physics.masked_advection import MaskedMUSCL
from ssta_model.physics.paired_exchange import paired_exchange, temperature_forms
from ssta_model.prescribed_subsurface_experiment import DESTINATION as B
from ssta_model.subsurface_anomaly_diagnosis import DESTINATION as A
from ssta_model.subsurface_anomaly_diagnosis import O01, OBSERVATIONS

OUT = Path("runs/scientific_analysis/v04o_vertical_exchange_adequacy")
CONFIG = Path("configs/v04o_vertical_exchange_adequacy.toml")
F = Path("runs/scientific_analysis/v01f_circulation_consistency")
E3 = Path("data/processed/cnes_cls22_candidate")
N = Path("runs/scientific_analysis/v04n_fixed_layer_depth_sensitivity")
TERMS = ("velocity_H", "H_remainder", "Ekman")
MEAN = "data/processed/mean_circulation_era5_1979_2025.nc"


def read(path):
    return json.loads(path.read_text())


def retained(root):
    """Check originally sealed bytes, without running historical whole-tree checks."""
    policy = read(root / "docs/m02_retirement_registry.json")
    for item in ("ledger", "classes", "required_inputs"):
        row = policy[item]
        assert checksum(root / row["path"]) == row["sha256"]
    with gzip.open(root / policy["required_inputs"]["path"], "rt") as stream:
        known = {
            k.removeprefix("ssta-model/"): v
            for k, v in json.load(stream).items()
            if k.startswith("ssta-model/")
        }
    for path in (Path(H2), Path(HROOT), Path(A), Path(B)):
        known.update(
            read(root / path / "integrity.json")
            if (root / path / "integrity.json").is_file()
            else {}
        )
    known.update(read(root / F / "provenance.json")["products"])
    known[MONTHLY] = read(root / H2 / "monthly_verification.json")["monthly_sha256"]
    receipt = read(root / N / "completion_receipt.json")
    assert receipt["complete_including_publication"]
    verify_files(root / N, receipt["evidence_sha256"])
    files = [
        SOURCE_T,
        SOURCE_S,
        OBSERVATIONS,
        f"{O01}/native_overlap_geometry.nc",
        f"{A}/subsurface_anomalies.nc",
        f"{B}/model_grid_subsurface_source.nc",
        f"{H2}/monthly_circulation_diagnostics.nc",
        MONTHLY,
        MEAN,
    ]
    for h in ("north", "south"):
        files.extend(
            [
                str(E3 / f"E3_{h}_coarse.nc"),
                str(E3 / f"supplied_{h}_native.nc"),
                str(F / "analysis" / f"supplied_{h}_coarse_decomposition.nc"),
                str(F / "analysis" / f"supplied_{h}_native_decomposition.nc"),
                str(F / "analysis" / f"E3_{h}_risk.nc"),
            ]
        )
    result = {name: known[name] for name in files}
    verify_files(root, result)
    result[str(N / "completion_receipt.json")] = checksum(
        root / N / "completion_receipt.json"
    )
    return result


def spatial(values, weight, use):
    mask = use & np.isfinite(values) & np.isfinite(weight) & (weight > 0)
    if not mask.any():
        return None
    v, w = values[mask], weight[mask]
    return {
        "mean": float(np.average(v, weights=w)),
        "rms": float(np.sqrt(np.average(v**2, weights=w))),
        "p10_p50_p90": quantiles(v, w, [0.1, 0.5, 0.9]),
    }


def depth_groups(h):
    return {
        "all": np.ones(h.shape, bool),
        "shallow": h < 50,
        "intermediate": (h >= 50) & (h < 150),
        "deep": h >= 150,
    }


def global_exchange(root, out, cfg):
    records, rapid, high_current = {}, [], []
    for h in ("north", "south"):
        with xr.open_dataset(root / E3 / f"E3_{h}_coarse.nc") as d:
            base = d.load()
        area, depth, core = base.area.values, base.H.values, base.core.values == 1
        grid = MaskedMUSCL(
            area * depth,
            core,
            base.east.values,
            base.south.values,
            connectivity=supplied_faces(root, h),
        )
        exchange = paired_exchange(grid, area, depth)
        up, lam = exchange["up_m3_s"], exchange["lambda"]
        for key in ("divergence_m3_s", "up_m3_s", "down_m3_s", "S_u", "lambda"):
            np.testing.assert_array_equal(exchange[key], base[key])
        for term in temperature_forms(
            grid, np.full(len(grid.volume), 2.0), np.full(len(grid.flux), 2.0), 2.0
        ):
            np.testing.assert_allclose(term, 0, atol=1e-7)
        with xr.open_dataset(
            root / F / "analysis" / f"supplied_{h}_coarse_decomposition.nc"
        ) as d:
            for k in ("latitude", "longitude"):
                np.testing.assert_array_equal(d[k], base[k])
            np.testing.assert_allclose(
                sum(d[f"D_{k}"].values[core] for k in TERMS),
                exchange["divergence_m3_s"][core],
                rtol=0,
                atol=1e-7,
            )
            fields = {
                k: d[k].values
                for k in ["cancelled_up_down", *[f"S_{term}" for term in TERMS]]
            }
        with (
            xr.open_dataset(root / E3 / f"supplied_{h}_native.nc") as n,
            xr.open_dataset(
                root / F / "analysis" / f"supplied_{h}_native_decomposition.nc"
            ) as decomposed,
        ):
            mapping, lat, lon, _ = block_layout(
                n.latitude.values, n.longitude.values, 2
            )
            np.testing.assert_array_equal(lat, base.latitude)
            np.testing.assert_array_equal(lon, base.longitude)
            speed = np.hypot(n.u_geo.values, n.v_geo.values)
            active = n.active.values == 1
            fields["geostrophic_speed_m_s"] = aggregate(
                speed, n.area.values, mapping, core.shape, active
            )
            residual = decomposed.beta_residual.values
            fields["native_beta_residual_RMS_s_1"] = np.sqrt(
                aggregate(
                    residual**2,
                    n.area.values,
                    mapping,
                    core.shape,
                    active & np.isfinite(residual),
                )
            )
            dy, dx = np.gradient(n.H.values, 0.25)
            fields["native_H_gradient_m_per_degree"] = aggregate(
                np.hypot(dx, dy),
                n.area.values,
                mapping,
                core.shape,
                active & np.isfinite(dx) & np.isfinite(dy),
            )
        with xr.open_dataset(root / F / "analysis" / f"E3_{h}_risk.nc") as d:
            fields["coast_distance_km"] = d.coast_distance_km.values
        cutoff = quantiles(
            fields["geostrophic_speed_m_s"][core],
            area[core],
            [cfg["high_current_quantile"]],
        )[0]
        fast = core & (fields["geostrophic_speed_m_s"] >= cutoff)
        fast_exchange = core & (lam >= quantiles(lam[core], area[core], [0.9])[0])
        timescale = np.divide(
            1 / 86400, lam, out=np.full_like(lam, np.nan), where=lam > 0
        )
        rapid.append(np.where(core, timescale < 7, False).ravel())
        high_current.append(fast.ravel())
        fields.update(
            S_u_m_s=exchange["S_u"],
            lambda_s_1=lam,
            timescale_days=timescale,
            upward_m3_s=up,
            downward_m3_s=exchange["down_m3_s"],
            H_m=depth,
        )
        populations = {
            **domains(base.latitude.values, base.longitude.values),
            **depth_groups(depth),
            "high_current": fast,
            "obduction_upper_decile": fast_exchange,
            "actual_open_adjacent": base.boundary_adjacent.values == 1,
        }
        for days in cfg["rapid_days"]:
            populations[f"tau_below_{days}_days"] = timescale < days
        populations["deep_rapid_7d"] = (
            populations["deep"] & populations["tau_below_7_days"]
        )
        rows = {}
        for label, selection in populations.items():
            use = selection & core
            rows[label] = {
                "cells": int(use.sum()),
                "area_m2": float(area[use].sum()),
                "up_Sv": float(up[use].sum() / 1e6),
                "down_Sv": float(exchange["down_m3_s"][use].sum() / 1e6),
                "cancelled_Sv": float(
                    np.nansum(fields["cancelled_up_down"][use]) / 1e6
                ),
                "area_weighted": {k: spatial(v, area, use) for k, v in fields.items()},
                "up_weighted": {k: spatial(v, up, use) for k, v in fields.items()},
            }
        records[h] = {
            "regions": rows,
            "reference_speed_p90_m_s": cutoff,
            "open_volume_residual_m3_s": exchange["volume_balance_residual_m3_s"],
        }
        write_dataset(
            xr.Dataset(
                {
                    k: (("latitude", "longitude"), np.where(core, v, np.nan))
                    for k, v in fields.items()
                },
                coords={"latitude": base.latitude, "longitude": base.longitude},
            ),
            out / f"E3_{h}_exchange.nc",
        )
    return records, np.concatenate(rapid), np.concatenate(high_current)


def signed_divergence(flux, edges, cells):
    """Positive face flux leaves the first cell and enters the second."""
    value = np.zeros((*flux.shape[:-1], cells))
    for i, face in enumerate(edges):
        value[..., face[0]] += flux[..., i]
        value[..., face[1]] -= flux[..., i]
    scale = np.maximum(1, np.sum(abs(flux), axis=-1))
    np.testing.assert_allclose(value.sum(axis=-1) / scale, 0, atol=1e-12)
    return value


def anomaly(values, months):
    return values - np.stack([values[months == m].mean(axis=0) for m in months])


def thermal_stats(theta, tendency, area, transport, days):
    result = {}
    lag = acf(tendency, 1)[0][0]
    for label, weights in [("area", area), ("upward_transport", transport)]:
        w = np.broadcast_to(np.asarray(weights), tendency.shape) * days[:, None]
        if w.sum() == 0:
            result[label] = None
            continue

        def avg(value):
            return float(np.average(value, weights=w))

        result[label] = {
            "mean_K_day": avg(tendency),
            "rms_K_day": avg(tendency**2) ** 0.5,
            "layer_covariance_K2_day": avg(
                (theta - avg(theta)) * (tendency - avg(tendency))
            ),
            "reinforcing_weighted_fraction": avg(theta * tendency > 0),
            "damping_weighted_fraction": avg(theta * tendency < 0),
            "lag1": spatial(lag, w.sum(axis=0), np.ones(len(lag), bool)),
        }
    return result


def stratification(root, cells, time, pieces):
    """Convert adjacent native-H bracket endpoints before interpolation/averaging."""
    with (
        xr.open_dataset(root / SOURCE_T, decode_times=False) as t0,
        xr.open_dataset(root / SOURCE_S, decode_times=False) as s0,
    ):
        aligned_historical_sources(t0, s0)
        t = normalise_source(t0)
        s = s0.sel(LATITUDE=t.LATITUDE, PRESSURE=t.PRESSURE)
        s = s.assign_coords(
            LONGITUDE=(s.LONGITUDE.values.astype(float) + 180) % 360 - 180
        ).sortby("LONGITUDE")
        np.testing.assert_array_equal(
            monthly_coordinates(t0.TIME)[1].astype("datetime64[ns]"), time
        )
        p = t.PRESSURE.values
        n = len(t.LATITUDE) * len(t.LONGITUDE)
        global_cell = pieces["argo_cell"]
        lat_index = global_cell // len(t.LONGITUDE)
        depth = pressure_depth(p, t.LATITUDE.values)
        lo, hi, _, below, valid = brackets(depth[:, lat_index], pieces["native_H"])
        hi = np.where(lo == hi, below, hi)
        valid &= hi < len(p)
        hi = np.minimum(hi, len(p) - 1)
        keys = np.stack((lo * n + global_cell, hi * n + global_cell), axis=1)
        pairs, indices = np.unique(keys, axis=0, return_inverse=True)
        levels, ids = pairs.T // n, pairs.T % n
        xp = p[levels]
        lat = t.LATITUDE.values[ids[0] // len(t.LONGITUDE)]
        lon = t.LONGITUDE.values[ids[0] % len(t.LONGITUDE)]
        depths = depth[levels, ids // len(t.LONGITUDE)]
        gap = depths[1] - depths[0]
        op = overlap_operator(pieces["row"], pieces["overlap_area"], len(cells))
        denominator = np.asarray(op.sum(axis=1)).ravel()

        def take(d, name, index=None):
            data = d[name]
            if index is not None:
                data = data.isel(TIME=index)
            return (
                data.transpose("PRESSURE", "LATITUDE", "LONGITUDE")
                .values.reshape(-1)[pairs.T]
                .astype(float)
            )

        tm = take(t, "ARGO_TEMPERATURE_MEAN")
        sm = take(s, "ARGO_SALINITY_MEAN")
        output = np.full((2, len(time), len(cells)), np.nan)
        for i in range(len(time)):
            temp = tm + take(t, "ARGO_TEMPERATURE_ANOMALY", i)
            sal = sm + take(s, "ARGO_SALINITY_ANOMALY", i)
            ok = (
                np.isfinite(temp).all(0)
                & np.isfinite(sal).all(0)
                & (sal >= 0).all(0)
                & (gap > 0)
            )
            sa = gsw.SA_from_SP(sal[:, ok], xp[:, ok], lon[ok], lat[ok])
            ct = gsw.CT_from_t(sa, temp[:, ok], xp[:, ok])
            pt = gsw.pt0_from_t(sa, temp[:, ok], xp[:, ok])
            q = np.full((2, len(pairs)), np.nan)
            q[0, ok] = np.diff(pt, axis=0)[0] / gap[ok]
            q[1, ok] = gsw.Nsquared(sa, ct, xp[:, ok], lat[ok], axis=0)[0][0]
            for j in range(2):
                output[j, i] = aggregate_supported(
                    op, np.where(valid, q[j, indices], np.nan), denominator
                )
        return output


def regional_and_thermal(root, out, rapid, fast):
    g = geometry(root)
    with xr.open_dataset(root / H2 / "monthly_circulation_diagnostics.nc") as d:
        cells, time, bounds = d.cell.values, d.time.values, d.time_bounds.values
        ids = np.searchsorted(g["cells"], cells)
        np.testing.assert_array_equal(g["cells"][ids], cells)
        uv, shear = (
            d.monthly_surface_velocity.values,
            d.monthly_relative_layer_correction.values,
        )
        cnes = d.CNES_surface_equivalent.values
        np.testing.assert_allclose(
            cnes * g["H"][ids, None],
            g["surface_transport"][ids],
            rtol=2e-12,
            atol=1e-10,
        )
    with xr.open_dataset(root / MONTHLY) as d:
        np.testing.assert_array_equal(d.time.values, time)
        np.testing.assert_array_equal(d.time_bounds.values, bounds)
    with xr.open_dataset(root / OBSERVATIONS) as d:
        observation_time = d.time.values
        np.testing.assert_array_equal(
            observation_time.astype("datetime64[M]"), time.astype("datetime64[M]")
        )
        np.testing.assert_array_equal(d.time_bounds.values, bounds)
        layer = d.theta_prime_candidate.values.reshape(180, -1)
        absolute = d.theta_candidate.values.reshape(180, -1)
    days = (bounds[:, 1] - bounds[:, 0]) / np.timedelta64(1, "D")
    months = time.astype("datetime64[M]").astype(int) % 12
    area, volume, depth = [g[k][ids] for k in ("area", "volume", "H")]
    edges, axes, lengths, _ = graph(
        cells, (len(g["lat"]), len(g["lon"])), g["lat"], g["fullwet"][ids]
    )
    y, x = np.unravel_index(cells[edges[:, 0]], (len(g["lat"]), len(g["lon"])))
    links = np.where(
        axes == 0,
        g["east_wet"][y, x],
        g["north_wet"][np.minimum(y, len(g["lat"]) - 2), x],
    )
    edges, axes, lengths = edges[links], axes[links], lengths[links]
    core = np.bincount(edges.ravel(), minlength=len(cells)) == 4
    assert core.any()
    np.testing.assert_array_equal(
        np.isfinite(uv).all((0, 2)) & np.isfinite(shear).all((0, 2)),
        np.ones(len(cells), bool),
    )
    ek = g["Ekman_transport"][ids]
    variants = [np.broadcast_to(cnes, uv.shape), cnes + shear, uv, uv + shear]
    D = np.array(
        [
            signed_divergence(
                faces(v * depth[None, :, None] + ek, edges, axes, lengths),
                edges,
                len(cells),
            )
            for v in variants
        ]
    )
    D[..., ~core] = np.nan
    mean_d = np.mean(D, axis=1)
    positive = np.maximum(D, 0)
    mean_up = positive.mean(axis=1)
    up_of_mean = np.maximum(mean_d, 0)
    jensen = mean_up - up_of_mean
    assert np.min(jensen[:, core]) >= -1e-7
    daymean_d = np.einsum("t,vtc->vc", days / days.sum(), D)
    day_jensen = np.einsum("t,vtc->vc", days / days.sum(), positive) - np.maximum(
        daymean_d, 0
    )
    names = ("CNES_surface", "CNES_layer", "DUACS_surface", "DUACS_layer")
    np.testing.assert_allclose(
        mean_d[1, core] - mean_d[0, core],
        mean_d[3, core] - mean_d[2, core],
        atol=1e-7,
        rtol=0,
    )
    with xr.open_dataset(root / A / "subsurface_anomalies.nc") as a:
        np.testing.assert_array_equal(a.time.values, observation_time)
        a_cells = a.cell.values
        lookup = np.searchsorted(a_cells, cells)
        np.testing.assert_array_equal(a_cells[lookup], cells)
        base_area = a.base_area_anomaly.values[:, lookup]
        base_abs = base_area + a.base_area_climatology.values[months][:, lookup]
        rate, incoming = a.rate.values, a.incoming.values
        base = a.base_incoming_anomaly.values
        footprint_area = a.area.values
        hh = a.depth.values
    fixed = (
        np.isfinite(base).all(0)
        & (incoming > 0)
        & np.isfinite(layer[:, a_cells]).all(0)
    )
    zero = -86400 * rate * layer[:, a_cells]
    with_base = zero + 86400 * rate * base
    with xr.open_dataset(root / O01 / "native_overlap_geometry.nc") as overlap:
        p = overlap.load()
    obs_row = np.searchsorted(a_cells, p.argo_cell.values)
    exact = (obs_row < len(a_cells)) & (
        a_cells[np.minimum(obs_row, len(a_cells) - 1)] == p.argo_cell.values
    )
    parent = p.computational_flat_index.values[exact]
    weight = p.overlap_area.values[exact]
    modelclass = {}
    for label, flag in [
        ("E3_rapid_7d_majority", rapid),
        ("E3_high_current_majority", fast),
    ]:
        modelclass[label] = (
            np.bincount(
                obs_row[exact], weights=weight * flag[parent], minlength=len(a_cells)
            )
            > 0.5 * footprint_area
        )
    domains_ = depth_groups(hh)
    domains_.update(modelclass)
    for count in (3, 7, 30, 90):
        domains_[f"tau_below_{count}_days"] = rate > 1 / (86400 * count)
    domains_["deep_rapid_7d"] = domains_["deep"] & domains_["tau_below_7_days"]
    full = {}
    for name, pop in domains_.items():
        use = fixed & pop
        possible = pop & (incoming > 0)
        if use.any():
            full[name] = {
                "cells": int(use.sum()),
                "qualified_up_Sv": float(incoming[use].sum() / 1e6),
                "possible_up_Sv": float(incoming[possible].sum() / 1e6),
                "mean_layer_to_base_contrast_RMS_K": spatial(
                    np.mean((base - layer[:, a_cells])[:, use] ** 2, axis=0) ** 0.5,
                    footprint_area[use],
                    np.ones(use.sum(), bool),
                ),
                "zero": thermal_stats(
                    layer[:, a_cells[use]],
                    zero[:, use],
                    footprint_area[use],
                    incoming[use],
                    days,
                ),
                "observed_base": thermal_stats(
                    layer[:, a_cells[use]],
                    with_base[:, use],
                    footprint_area[use],
                    incoming[use],
                    days,
                ),
            }
    use = core & np.isfinite(base_area).all(0) & np.isfinite(layer[:, cells]).all(0)
    if not use.any():
        raise ValueError("No complete coeval conditional thermal support")
    theta, theta_abs = layer[:, cells], absolute[:, cells]
    compare = {}
    regions = depth_groups(depth)
    regions["reference_speed_upper_quartile"] = (
        np.hypot(*cnes.T) >= quantiles(np.hypot(*cnes.T), area, [0.75])[0]
    )
    regions["E3_rapid_7d_majority"] = modelclass["E3_rapid_7d_majority"][lookup]
    for label, mask in regions.items():
        select = mask & core
        wet = mask & use
        if not select.any():
            continue
        row = {}
        for i, name in enumerate(names):
            lam = up_of_mean[i] / volume
            b0 = up_of_mean[0]
            switched = np.sign(mean_d[i]) != np.sign(mean_d[0])
            result = {
                "cells": int(select.sum()),
                "area_m2": float(area[select].sum()),
                "up_Sv": float(up_of_mean[i, select].sum() / 1e6),
                "down_Sv": float(np.maximum(-mean_d[i, select], 0).sum() / 1e6),
                "mean_monthly_up_Sv": float(mean_up[i, select].sum() / 1e6),
                "day_weighted_jensen_Sv": float(day_jensen[i, select].sum() / 1e6),
                "direction_switch_area_fraction": float(
                    np.average(switched[select], weights=area[select])
                ),
                "direction_switch_reference_up_fraction": float(
                    np.average(switched[select], weights=b0[select])
                )
                if b0[select].sum() > 0
                else None,
                "lambda_area": spatial(lam, area, select),
                "lambda_upward": spatial(lam, up_of_mean[i], select),
            }
            if wet.any():
                k = 86400 * lam[wet]
                tk = 86400 * positive[i][:, wet] / volume[wet]
                aa, bb = theta[:, wet], base_area[:, wet]
                result["thermal"] = {
                    "cells": int(wet.sum()),
                    "fixed_zero": thermal_stats(
                        aa, -k * aa, area[wet], up_of_mean[i, wet], days
                    ),
                    "fixed_base": thermal_stats(
                        aa, k * (bb - aa), area[wet], up_of_mean[i, wet], days
                    ),
                    "variable_anomaly_product": thermal_stats(
                        aa, tk * (bb - aa), area[wet], positive[i][:, wet], days
                    ),
                    "variable_full_product_anomaly": thermal_stats(
                        aa,
                        anomaly(tk * (base_abs[:, wet] - theta_abs[:, wet]), months),
                        area[wet],
                        positive[i][:, wet],
                        days,
                    ),
                }
            row[name] = result
        compare[label] = row
    with xr.open_dataset(root / B / "model_grid_subsurface_source.nc") as d:
        expected = np.arange(
            np.datetime64("2008-02"), np.datetime64("2013-02"), dtype="datetime64[M]"
        )
        np.testing.assert_array_equal(d.time.values.astype("datetime64[M]"), expected)
        assert np.isfinite(
            d.incoming_anomaly_transport.values[
                :, np.isfinite(d.coverage_fraction.values)
            ]
        ).all()
        applied = {
            "months": len(expected),
            "positive_incoming_observed_Sv": float(
                np.nansum(d.observed_incoming.values) / 1e6
            ),
            "positive_incoming_applied_Sv": float(
                np.nansum(d.applied_incoming.values) / 1e6
            ),
            "fallback_incoming_Sv": float(np.nansum(d.fallback_incoming.values) / 1e6),
            "actual_applied_source_W_magnitude_peak": float(
                1025 * 3990 * np.nanmax(abs(d.incoming_anomaly_transport.values))
            ),
        }
    write_dataset(
        xr.Dataset(
            {
                "divergence": (("variant", "time", "cell"), D, {"units": "m3 s-1"}),
                "up_of_mean": (("variant", "cell"), up_of_mean, {"units": "m3 s-1"}),
                "mean_monthly_up": (("variant", "cell"), mean_up, {"units": "m3 s-1"}),
                "lambda": (("variant", "cell"), up_of_mean / volume, {"units": "s-1"}),
                "four_face_support": ("cell", core.astype("i1")),
                "thermal_support": ("cell", use.astype("i1")),
                "H": ("cell", depth),
                "latitude": ("cell", g["footlat"][ids]),
                "longitude": ("cell", g["footlon"][ids]),
            },
            coords={"variant": list(names), "time": time, "cell": cells},
        ),
        out / "coeval_exchange.nc",
    )
    # Stratification on V04-A fixed positive-incoming base-eligible rows only.
    row = obs_row[exact]
    selected = fixed[row]
    pieces = {
        "argo_cell": p.argo_cell.values[exact][selected],
        "native_H": p.native_H.values[exact][selected],
        "overlap_area": weight[selected],
        "row": np.cumsum(fixed)[row[selected]] - 1,
    }
    selected_cells = a_cells[fixed]
    gradients = stratification(root, selected_cells, observation_time, pieces)
    valid = np.isfinite(gradients).all((0, 1))
    strat = {}
    for name, pop in domains_.items():
        good = valid & pop[fixed]
        strat[name] = {
            "cells": int(good.sum()),
            "area_m2": float(footprint_area[fixed][good].sum()),
            "up_Sv": float(incoming[fixed][good].sum() / 1e6),
        }
        for j, key in enumerate(
            ("potential_temperature_gradient_K_m_positive_down", "N2_s_2")
        ):
            field = np.average(gradients[j], axis=0, weights=days)
            strat[name][key] = {
                "area": spatial(field, footprint_area[fixed], good),
                "upward_transport": spatial(field, incoming[fixed], good),
            }
    write_dataset(
        xr.Dataset(
            {
                "potential_temperature_gradient": (
                    ("time", "cell"),
                    gradients[0],
                    {"units": "K m-1", "positive": "down"},
                ),
                "N2": (("time", "cell"), gradients[1], {"units": "s-2"}),
                "joint_all_month_support": ("cell", valid.astype("i1")),
                "H": ("cell", hh[fixed]),
                "incoming": ("cell", incoming[fixed]),
                "zero_base_tendency": (
                    ("time", "cell"),
                    zero[:, fixed],
                    {"units": "K day-1"},
                ),
                "observed_base_tendency": (
                    ("time", "cell"),
                    with_base[:, fixed],
                    {"units": "K day-1"},
                ),
            },
            coords={"time": observation_time, "cell": selected_cells},
        ),
        out / "stratification_thermal.nc",
    )
    return {
        "four_face_count": int(core.sum()),
        "thermal_count": int(use.sum()),
        "regional": compare,
        "fixed_E3_footprint": full,
        "stratification": strat,
        "V04B_applied_source": applied,
    }


def run(root):
    started = perf_counter()
    root = Path(root)
    out = root / OUT
    out.mkdir(parents=True, exist_ok=False)
    with exclusive_writer(out):
        cfg = tomllib.loads((root / CONFIG).read_text())["scope"]
        free = shutil.disk_usage(root).free
        assert free >= cfg["reserve_bytes"] + cfg["working_budget_bytes"]
        sources = retained(root)
        atomic_json(
            out / "predeclaration.json",
            {
                "configuration_sha256": checksum(root / CONFIG),
                "scope": cfg,
                "source_identities": sources,
                "initial_free_bytes": free,
                "USB": "offline; no verification claim for archived payloads",
            },
        )
        e3, rapid, fast = global_exchange(root, out, cfg)
        atomic_json(out / "original_E3_statistics.json", json_finite(e3))
        results = regional_and_thermal(root, out, rapid, fast)
        atomic_json(out / "comparison_metrics.json", json_finite(results))
        verify_files(root, sources)
        atomic_json(
            out / "preservation.json",
            {
                "retained_verified_before_and_after": sources,
                "archives": "M03/M04 offline, not freshly verified; M01/M02 retirements not restored",
                "seconds": perf_counter() - started,
                "free_bytes": shutil.disk_usage(root).free,
                "ocean_steps": 0,
            },
        )
