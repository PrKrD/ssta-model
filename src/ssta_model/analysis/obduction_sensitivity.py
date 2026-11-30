"""Bounded offline obduction accuracy/sensitivity; no runtime or coefficient edits."""

import hashlib
import json
import math
import resource
import subprocess
import sys
import tomllib
from pathlib import Path
from time import perf_counter

import numpy as np
import xarray as xr
from scipy.ndimage import distance_transform_cdt

from ssta_model.analysis.circulation_sensitivity import weighted_stats
from ssta_model.analysis.obduction_validation import distribution
from ssta_model.core.preview import advance_month, diffusion_stepper
from ssta_model.data.obduction import (
    RHO_CP,
    coarse_obduction,
    load_obduction,
    prepare_obduction,
)
from ssta_model.data.prepare import checksum
from ssta_model.data.preview_cache import load_cached, prepare_cache
from ssta_model.paths import resolve_path, source_key


def weighted_quantile(values, area, valid, q):
    if not 0 <= q <= 1:
        raise ValueError("Quantile must lie in [0,1]")
    use = valid & np.isfinite(values) & np.isfinite(area) & (area > 0)
    if not use.any():
        raise ValueError("Empty weighted quantile support")
    v, w = values[use], area[use]
    order = np.argsort(v)
    return float(
        v[order][min(np.searchsorted(np.cumsum(w[order]), q * w.sum()), len(v) - 1)]
    )


def grid_distance(seed):
    """Taxicab native-index distance: periodic longitude, bounded latitude.

    These are four-face grid steps, never isotropic physical distances or
    water-path distances. An absent seed has infinite distance everywhere.
    """
    seed = np.asarray(seed, bool)
    if not seed.any():
        return np.full(seed.shape, np.inf)
    nx = seed.shape[1]
    return distance_transform_cdt(np.tile(~seed, (1, 3)), metric="taxicab")[
        :, nx : 2 * nx
    ].astype(float)


def h_gradient(depth, latitude, longitude, radius=6371000.0):
    """Centred cyclic spherical H slope; derivatives across missing H stay missing."""
    phi, lam = np.deg2rad(latitude), np.deg2rad(longitude)
    cosine = np.cos(phi[:, None])
    dx = np.full_like(depth, np.nan, dtype=float)
    np.divide(
        np.roll(depth, -1, 1) - np.roll(depth, 1, 1),
        2 * (lam[1] - lam[0]) * radius * cosine,
        out=dx,
        where=abs(cosine) > 1e-12,
    )
    dy = np.gradient(depth, phi, axis=0) / radius
    return np.hypot(dx, dy)


def block_any(mask, active, mapping, shape):
    mask = np.asarray(mask, dtype=bool)
    return (
        np.bincount(
            mapping[active],
            weights=mask[active].astype(float),
            minlength=np.prod(shape),
        )
        > 0
    ).reshape(shape)


def omitted_rate(original, support, omitted):
    """Only the applied diagonal is changed; physical unknown and zero stay distinct."""
    original, support, omitted = (
        np.asarray(original),
        np.asarray(support, bool),
        np.asarray(omitted, bool),
    )
    if original.shape != support.shape or original.shape != omitted.shape:
        raise ValueError("Coefficient and omission masks differ")
    if not np.all(np.isfinite(original[support]) & (original[support] >= 0)):
        raise ValueError("Declared coefficients require finite nonnegative s-1")
    if np.any(omitted & ~support):
        raise ValueError("Cannot describe unsupported cells as diagnostic omissions")
    result = np.zeros_like(original)
    result[support & ~omitted] = original[support & ~omitted]
    return result


def isolated_decay(tau_days, duration_days, max_days):
    if not all(math.isfinite(v) and v > 0 for v in (tau_days, duration_days, max_days)):
        raise ValueError("Positive finite durations required")
    pieces = int(np.ceil(duration_days / max_days))
    exact = math.exp(-duration_days / tau_days)
    numerical = math.exp(-pieces * math.log1p(duration_days / pieces / tau_days))
    return dict(
        pieces=pieces,
        dt_days=duration_days / pieces,
        exact=exact,
        backward_euler=numerical,
        absolute_error=numerical - exact,
        relative_remaining_error=numerical / exact - 1,
    )


class BudgetProbe:
    """Observe existing implicit steps in memory; never alter their states or solver."""

    def __init__(self, stepper, data):
        self.stepper = stepper
        self.active = data["active"]
        self.area = np.where(self.active, data["area"], 0)
        self.volume = np.where(self.active, data["area"] * data["H"], 0)
        self.rate = (
            np.zeros_like(data["H"])
            if stepper.additional_rate is None
            else stepper.additional_rate
        )
        self.tendency_integral = np.zeros_like(data["H"])
        self.absolute_exchange = np.zeros_like(data["H"])
        self.quadratic_exchange = np.zeros_like(data["H"])
        self.elapsed = 0.0
        self.heat = {k: 0.0 for k in ("forcing", "surface", "diffusion", "obduction")}
        self.quadratic = {
            k: 0.0
            for k in ("forcing", "surface", "diffusion", "obduction", "BE_dissipation")
        }

    def __getattr__(self, name):
        return getattr(self.stepper, name)

    def step(self, old, forcing, dt):
        new, info = self.stepper.step(old, forcing, dt)
        use = self.active
        a, v, t, f, r = (
            x[use] for x in (self.area, self.volume, new, forcing, self.rate)
        )
        g = self.stepper.geometry
        pooled = g.reduce(new, self.stepper.native_mass) / g.mass
        self.elapsed += dt
        self.tendency_integral[use] -= dt * r * t
        self.absolute_exchange[use] += dt * RHO_CP * v * r * abs(t)
        self.quadratic_exchange[use] += dt * RHO_CP * v * r * t * t
        self.heat["forcing"] += dt * float(np.sum(a * f))
        self.heat["surface"] -= dt * self.stepper.gamma * float(np.sum(a * t))
        self.heat["diffusion"] -= dt * RHO_CP * float(g.exchange(pooled).sum())
        self.heat["obduction"] -= dt * RHO_CP * float(np.sum(v * r * t))
        self.quadratic["forcing"] += dt * float(np.sum(a * f * t))
        self.quadratic["surface"] -= dt * self.stepper.gamma * float(np.sum(a * t * t))
        self.quadratic["diffusion"] -= (
            dt * RHO_CP * float(np.dot(pooled, g.exchange(pooled)))
        )
        self.quadratic["obduction"] -= dt * RHO_CP * float(np.sum(v * r * t * t))
        self.quadratic["BE_dissipation"] -= (
            0.5 * RHO_CP * float(np.sum(v * (new[use] - old[use]) ** 2))
        )
        return new, info

    def finish(self, initial, final):
        use = self.active
        change = RHO_CP * float(np.sum(self.volume[use] * (final[use] - initial[use])))
        qchange = (
            0.5
            * RHO_CP
            * float(np.sum(self.volume[use] * (final[use] ** 2 - initial[use] ** 2)))
        )
        residual = change - sum(self.heat.values())
        qresidual = qchange - sum(self.quadratic.values())
        heat_scale = max(sum(abs(x) for x in self.heat.values()), abs(change), 1.0)
        qscale = max(sum(abs(x) for x in self.quadratic.values()), abs(qchange), 1.0)
        if abs(residual) / heat_scale > 1e-8 or abs(qresidual) / qscale > 1e-8:
            raise RuntimeError("Independent heat/quadratic diagnostic budget failed")
        return dict(
            heat_terms_J=self.heat,
            heat_change_J=change,
            heat_residual_J=residual,
            heat_relative_residual=abs(residual) / heat_scale,
            quadratic_terms_J_K=self.quadratic,
            quadratic_change_J_K=qchange,
            quadratic_relative_residual=abs(qresidual) / qscale,
        )


def metrics(a, b, area, mask):
    use = mask & np.isfinite(a) & np.isfinite(b)
    if not use.any():
        return {"cells": 0, "area_m2": 0.0}
    w = area[use]
    x = a[use]
    y = b[use]
    d = x - y
    mx, my = np.average(x, weights=w), np.average(y, weights=w)
    vx, vy = np.average((x - mx) ** 2, weights=w), np.average((y - my) ** 2, weights=w)
    return dict(
        cells=int(use.sum()),
        area_m2=float(w.sum()),
        rms_K=float(np.sqrt(np.average(d * d, weights=w))),
        bias_K=float(np.average(d, weights=w)),
        max_abs_K=float(abs(d).max()),
        variance_a_K2=float(vx),
        variance_b_K2=float(vy),
        correlation=float(np.average((x - mx) * (y - my), weights=w) / np.sqrt(vx * vy))
        if vx * vy > 0
        else None,
    )


def mask_summary(mask, data, rate):
    area, volume = data["area"], data["area"] * data["H"]
    return dict(
        cells=int(mask.sum()),
        area_m2=float(area[mask].sum()),
        active_area_fraction=float(area[mask].sum() / area[data["active"]].sum()),
        integrated_exchange_m3_s=float(np.sum(volume[mask] * rate[mask])),
    )


def run_audit(root):
    root = Path(root).resolve()
    started = perf_counter()
    target = root / "runs/obduction_sensitivity_audit"
    if target.exists():
        raise FileExistsError(
            "Audit output already exists; preserve it and review before rerunning"
        )
    target.mkdir(parents=True)
    spec_path = root / "configs/obduction_sensitivity_audit.toml"
    spec = tomllib.loads(spec_path.read_text())
    if (
        spec["month"] != "1979-02"
        or spec["advection"]
        or spec["max_days"] != [7, 3, 1]
        or spec["physical_sensitivity_max_days"] != 1
    ):
        raise ValueError(
            "This bounded protocol permits only the declared February, no-advection cases"
        )
    # History files and every existing cache/source product are recorded, not modified.
    preserved = [
        p for p in (root / "runs/interactive_damping").rglob("*") if p.is_file()
    ]
    preserved += [
        root / "configs/viewer_experiments.toml",
        root / "frontend/public/data/static/manifest.json",
        resolve_path(root, "data/processed/mean_circulation_era5_1979_2025.nc"),
        spec_path,
    ]
    before = {source_key(root, p): checksum(p) for p in preserved}
    cache, static, cache_timing = prepare_cache(root)
    obd_folder, obd_manifest = prepare_obduction(root, cache, static["identity"])
    cache_hashes = {
        source_key(root, p): checksum(p)
        for p in [*cache.iterdir(), *obd_folder.iterdir()]
        if p.is_file()
    }
    cases = {}
    data = {}
    geometry = {}
    original = {}
    native = {}
    with xr.open_dataset(
        resolve_path(root, "data/processed/mean_circulation_era5_1979_2025.nc")
    ) as opened:
        source = opened.load()
    for name, units in [
        ("S_u", "m s-1"),
        ("H", "m"),
        ("lambda_obd", "s-1"),
        ("gamma_obd", "W m-2 K-1"),
    ]:
        if source[name].attrs.get("units") != units:
            raise ValueError("Source units changed: " + name)
    ocean = source.ocean.values == 1
    combined = np.isfinite(source.u_geo.values + source.u_Ek.values) & np.isfinite(
        source.v_geo.values + source.v_Ek.values
    )
    distance = grid_distance(ocean & ~combined)
    coast = grid_distance(~ocean)
    su_distance = grid_distance(
        (source.model_active.values == 1) & (source.valid_S_u.values != 1)
    )
    slope = h_gradient(source.H.values, source.latitude.values, source.longitude.values)
    source_support = (source.model_active.values == 1) & (source.valid_S_u.values == 1)
    threshold = weighted_quantile(
        slope,
        source.model_cell_area.values,
        source_support,
        spec["h_gradient_quantile"],
    )
    lat = source.latitude.values[:, None]
    edge = np.broadcast_to(
        np.minimum(
            abs(lat - spec["source_latitude_limits"][0]),
            abs(lat - spec["source_latitude_limits"][1]),
        )
        <= spec["source_edge_strip_degrees"],
        ocean.shape,
    )
    native_masks = {
        "near_missing_2": distance <= 2,
        "near_missing_4": distance <= 4,
        "near_coast_4": coast <= 4,
        "source_latitude_strip": edge,
        "high_H_gradient": np.isfinite(slope) & (slope >= threshold),
        "unknown_H_gradient": ~np.isfinite(slope),
        "near_missing_Su_4": su_distance <= 4,
    }
    indices = {}
    aggregation = {}
    for h in ["north", "south"]:
        indices[h] = np.flatnonzero(
            source.latitude.values >= 20
            if h == "north"
            else source.latitude.values <= -20
        )
        d, g, _ = load_cached(cache, h)
        data[h] = d
        geometry[h] = g
        original[h] = load_obduction(obd_folder, h)
        n = source.isel(latitude=indices[h])
        native[h] = n
        active = n.model_active.values == 1
        support = active & (n.valid_S_u.values == 1)
        # Coarse active support, areas and volumes are checked independently of cache coefficients.
        expected = coarse_obduction(
            n.S_u.values,
            n.H.values,
            n.model_cell_area.values,
            active,
            support,
            d["native_mapping"],
            d["area"],
            d["H"],
        )
        for key, value in expected.items():
            np.testing.assert_array_equal(value, original[h][key])
        np.testing.assert_allclose(
            n.lambda_obd.values[support],
            np.maximum(-n.S_u.values[support], 0) / n.H.values[support],
            rtol=2e-14,
            atol=0,
        )
        np.testing.assert_allclose(
            n.gamma_obd.values[support],
            RHO_CP * n.H.values[support] * n.lambda_obd.values[support],
            rtol=2e-14,
            atol=0,
        )
        support_c = original[h]["obduction_supported"]
        mapping = d["native_mapping"]
        nc = d["area"].size
        ac = np.bincount(
            mapping[active], weights=n.model_cell_area.values[active], minlength=nc
        ).reshape(d["area"].shape)
        vc = np.bincount(
            mapping[active],
            weights=(n.model_cell_area.values * n.H.values)[active],
            minlength=nc,
        ).reshape(d["area"].shape)
        np.testing.assert_allclose(ac, d["area"], atol=0, rtol=2e-14)
        np.testing.assert_allclose(
            vc[d["active"]], (d["area"] * d["H"])[d["active"]], atol=0, rtol=2e-14
        )
        native_sum = float(
            np.sum(
                (n.model_cell_area.values * np.maximum(-n.S_u.values, 0))[
                    active & support_c.ravel()[mapping]
                ]
            )
        )
        coarse_sum = float(
            np.sum((d["area"] * d["H"] * expected["obduction_lambda"])[support_c])
        )
        aggregation[h] = {
            "native_retained_exchange_m3_s": native_sum,
            "coarse_exchange_m3_s": coarse_sum,
            "relative_error": abs(native_sum - coarse_sum) / native_sum,
        }
        cm = {
            name: block_any(mask[indices[h]], active, mapping, d["active"].shape)
            & support_c
            for name, mask in native_masks.items()
        }
        cm["interior"] = support_c & ~(
            cm["near_missing_4"]
            | cm["source_latitude_strip"]
            | cm["near_coast_4"]
            | cm["unknown_H_gradient"]
        )
        positive = support_c & (expected["obduction_lambda"] > 0)
        cases[h] = {
            "masks": cm,
            "C2_omitted": positive
            & (cm["near_missing_4"] | cm["source_latitude_strip"]),
            "C3_omitted": positive & cm["high_H_gradient"],
        }
    # Global positive-Gamma p95 is declared from coefficients alone, before any solve.
    gam = np.concatenate([original[h]["obduction_gamma"].ravel() for h in data])
    areas = np.concatenate([data[h]["area"].ravel() for h in data])
    positive = np.concatenate(
        [
            (
                original[h]["obduction_supported"]
                & (original[h]["obduction_lambda"] > 0)
            ).ravel()
            for h in data
        ]
    )
    gamma95 = weighted_quantile(gam, areas, positive, spec["strong_gamma_quantile"])
    result = {
        "protocol": spec,
        "cache_identity": static["identity"],
        "obduction_provenance": obd_manifest,
        "cache_timing": cache_timing,
        "source_sha256": before,
        "h_gradient_p95_m_per_km": threshold * 1000,
        "positive_gamma_p95_W_m2_K": gamma95,
        "aggregation_checks": aggregation,
        "analytic": [
            {
                "tau_days": tau,
                "duration_days": duration,
                "max_days": step,
                **isolated_decay(tau, duration, step),
            }
            for duration in [7.0, 28.0]
            for tau in [4.0, 6.0, 10.0, 30.0, 90.0, 365.25, 1e8]
            for step in [7.0, 3.0, 1.0]
        ],
        "hemispheres": {},
    }
    raw = {}
    initial_hashes = {}
    forcing_hashes = {}
    for h, d in data.items():
        o = original[h]
        rate = o["obduction_lambda"]
        support = o["obduction_supported"]
        positive = support & (rate > 0)
        masks = cases[h]["masks"]
        masks.update(
            active=d["active"],
            supported=support,
            zero=support & (rate == 0),
            weak=positive & (o["obduction_gamma"] <= spec["gamma_w_m2_k"]),
            strong=support & (o["obduction_gamma"] > spec["gamma_w_m2_k"]),
            top5_positive_gamma=positive & (o["obduction_gamma"] >= gamma95),
            positive=positive,
            unsupported=d["active"] & ~support,
        )
        # Named basin boxes are descriptive diagnostics, not new model boundaries.
        lon = ((d["longitude"] + 180) % 360) - 180
        for name, west, east in [
            ("Atlantic", -80, 20),
            ("Indian", 20, 120),
            ("Pacific_east", 120, 180),
            ("Pacific_west", -180, -80),
        ]:
            masks[name + "_sector"] = support & (
                (lon[None, :] >= west) & (lon[None, :] < east)
            )
        initial = d["initial"].copy()
        forcing = np.einsum("k,kij->ij", d["pcs"][1], d["beta"])
        initial.setflags(write=False)
        forcing.setflags(write=False)
        initial_hashes[h] = hashlib.sha256(initial.tobytes()).hexdigest()
        forcing_hashes[h] = hashlib.sha256(forcing.tobytes()).hexdigest()
        snapshots = {k: np.array(v, copy=True) for k, v in o.items()}
        hemi = {
            "distribution": distribution(
                rate, o["obduction_gamma"], d["area"], d["active"], support
            ),
            "native_distribution": distribution(
                native[h].lambda_obd.values,
                native[h].gamma_obd.values,
                native[h].model_cell_area.values,
                native[h].model_active.values == 1,
                native[h].valid_S_u.values == 1,
            ),
            "categories": {
                k: mask_summary(v, d, np.where(support, rate, 0))
                for k, v in masks.items()
            },
            "omissions": {},
            "runs": {},
        }
        total = float(np.sum((d["area"] * d["H"] * rate)[support]))
        for case in ["C2", "C3"]:
            omitted = cases[h][case + "_omitted"]
            summary = mask_summary(omitted, d, rate)
            summary["original_exchange_fraction"] = (
                summary["integrated_exchange_m3_s"] / total
            )
            hemi["omissions"][case] = summary
        runs = [(c, step) for c in ["C0", "C1"] for step in spec["max_days"]] + [
            ("C2", 1),
            ("C3", 1),
        ]
        raw[h] = {}
        probes = {}
        for case, days in runs:
            omission = cases[h].get(case + "_omitted", np.zeros_like(support))
            applied = None if case == "C0" else omitted_rate(rate, support, omission)
            probe = BudgetProbe(
                diffusion_stepper(
                    geometry[h], d, spec["gamma_w_m2_k"], spec["kappa_m2_s"], applied
                ),
                d,
            )
            clock = perf_counter()
            state, info = advance_month(
                d,
                probe,
                None,
                initial,
                forcing,
                spec["month"],
                spec["gamma_w_m2_k"],
                max_days=days,
            )
            elapsed = perf_counter() - clock
            if info["advection_substeps"] != 0:
                raise RuntimeError("Offline audit must never invoke advection")
            np.testing.assert_array_equal(initial, d["initial"])
            if not np.array_equal(np.isfinite(state), d["active"]):
                raise ValueError("Missing state support changed")
            independent = probe.finish(initial, state)
            if case != "C0":
                for observed, recorded in [
                    ("forcing", "atmospheric_forcing_J"),
                    ("surface", "air_sea_damping_J"),
                    ("diffusion", "horizontal_diffusion_J"),
                    ("obduction", "obduction_damping_J"),
                ]:
                    np.testing.assert_allclose(
                        probe.heat[observed], info[recorded], rtol=1e-12, atol=1e8
                    )
            label = f"{case}_{days}day"
            raw[h][label] = state
            probes[label] = probe
            hemi["runs"][label] = {
                "seconds": elapsed,
                "diagnostics": info,
                "independent_budget": independent,
            }
            print(h, label, f"{elapsed:.3f}s", flush=True)
        for key in snapshots:
            np.testing.assert_array_equal(o[key], snapshots[key])
        applied = np.where(support, rate, 0)
        ref = raw[h]["C1_1day"]
        control = raw[h]["C0_1day"]
        probe = probes["C1_1day"]
        absolute_total = probe.absolute_exchange.sum()
        quadratic_total = probe.quadratic_exchange.sum()
        response = ref - control
        response_squared = float(
            np.sum(d["area"][d["active"]] * response[d["active"]] ** 2)
        )
        for name, mask in masks.items():
            record = hemi["categories"][name]
            record.update(
                response=metrics(ref, control, d["area"], mask),
                mean_month_integrated_sink_K=weighted_stats(
                    probe.tendency_integral, np.where(d["area"] > 0, d["area"], 1), mask
                ),
                absolute_obduction_heat_fraction=float(
                    probe.absolute_exchange[mask].sum() / absolute_total
                ),
                quadratic_obduction_sink_fraction=float(
                    probe.quadratic_exchange[mask].sum() / quadratic_total
                ),
                response_squared_fraction=float(
                    np.sum(d["area"][mask] * response[mask] ** 2) / response_squared
                ),
            )
        hemi["timestep"] = {}
        for days in [7, 3]:
            for prefix in ["C0", "C1"]:
                hemi["timestep"][f"{prefix}_{days}_vs_1"] = {
                    name: metrics(
                        raw[h][f"{prefix}_{days}day"],
                        raw[h][f"{prefix}_1day"],
                        d["area"],
                        mask,
                    )
                    for name, mask in masks.items()
                }
            response_coarse = raw[h][f"C1_{days}day"] - raw[h][f"C0_{days}day"]
            hemi["timestep"][f"response_{days}_vs_1"] = {
                name: metrics(response_coarse, response, d["area"], mask)
                for name, mask in masks.items()
            }
        hemi["physical_sensitivity"] = {
            case: {
                name: metrics(raw[h][case + "_1day"], ref, d["area"], mask)
                for name, mask in masks.items()
            }
            for case in ["C2", "C3"]
        }
        hotspots = []
        for flat in np.argsort(np.where(positive, rate, -np.inf).ravel())[-8:][::-1]:
            y, x = np.unravel_index(flat, rate.shape)
            children = (d["native_mapping"] == flat) & (
                native[h].model_active.values == 1
            )
            finite = children & np.isfinite(slope[indices[h]])
            hotspots.append(
                {
                    "latitude": float(d["latitude"][y]),
                    "longitude_E": float(d["longitude"][x]),
                    "lambda_s_1": float(rate[y, x]),
                    "gamma_W_m2_K": float(o["obduction_gamma"][y, x]),
                    "tau_days": float(1 / rate[y, x] / 86400),
                    "missing_ocean_velocity_grid_steps": float(
                        distance[indices[h]][children].min()
                    ),
                    "coast_grid_steps": float(coast[indices[h]][children].min()),
                    "max_H_gradient_m_per_km": float(
                        slope[indices[h]][finite].max() * 1000
                    )
                    if finite.any()
                    else None,
                    "C1_minus_C0_K": float(response[y, x]),
                    "seven_minus_one_K": float(raw[h]["C1_7day"][y, x] - ref[y, x]),
                    "C2_omitted": bool(cases[h]["C2_omitted"][y, x]),
                    "C3_omitted": bool(cases[h]["C3_omitted"][y, x]),
                }
            )
        hemi["hotspots"] = hotspots
        np.savez(
            target / f"{h}_monthly_diagnostics.npz",
            latitude=d["latitude"],
            longitude=d["longitude"],
            area=d["area"],
            H=d["H"],
            active=d["active"],
            coefficient=rate,
            support=support,
            C2_omitted=cases[h]["C2_omitted"],
            C3_omitted=cases[h]["C3_omitted"],
            initial=initial,
            **raw[h],
        )
        result["hemispheres"][h] = hemi
    # Combine actual arrays/weights, not averages of hemisphere RMS values.
    allarea = np.concatenate([data[h]["area"].ravel() for h in data])
    allactive = np.concatenate([data[h]["active"].ravel() for h in data])
    result["global_comparisons"] = {}
    labels = list(raw["north"])
    for label in labels:
        field = np.concatenate([raw[h][label].ravel() for h in data])
        reference = np.concatenate([raw[h]["C1_1day"].ravel() for h in data])
        result["global_comparisons"][label + "_minus_C1_1day"] = metrics(
            field, reference, allarea, allactive
        )
    result["global_matched_comparisons"] = global_matched_comparisons(data, raw)
    result["input_array_sha256"] = {
        "initial": initial_hashes,
        "february_forcing": forcing_hashes,
    }
    for p, digest in {**before, **cache_hashes}.items():
        if checksum(resolve_path(root, p)) != digest:
            raise RuntimeError("Protected source/cache/history changed: " + p)
    result["protected_files_unchanged"] = len(before) + len(cache_hashes)
    result["seconds"] = perf_counter() - started
    result["peak_rss_bytes"] = resource.getrusage(resource.RUSAGE_SELF).ru_maxrss * (
        1 if sys.platform == "darwin" else 1024
    )
    result["environment"] = {
        "python": sys.version,
        "numpy": np.__version__,
        "platform": sys.platform,
    }
    result["code_revision"] = subprocess.check_output(
        ["git", "rev-parse", "HEAD"], cwd=root, text=True
    ).strip()
    result["diagnostic_code_sha256"] = checksum(Path(__file__))
    (target / "summary.json").write_text(json.dumps(result, indent=2, allow_nan=False))
    make_figures(target, data, original, cases, raw)
    return result


def make_figures(target, data, coefficient, cases, states):
    import matplotlib

    matplotlib.use("Agg")
    import matplotlib.pyplot as plt

    for name, units, limit, extract in [
        (
            "timestep_7_minus_1",
            "K",
            None,
            lambda h: states[h]["C1_7day"] - states[h]["C1_1day"],
        ),
        (
            "obduction_response",
            "K",
            None,
            lambda h: states[h]["C1_1day"] - states[h]["C0_1day"],
        ),
        (
            "C2_source_edge_omission",
            "K",
            None,
            lambda h: states[h]["C2_1day"] - states[h]["C1_1day"],
        ),
        (
            "C3_H_gradient_omission",
            "K",
            None,
            lambda h: states[h]["C3_1day"] - states[h]["C1_1day"],
        ),
    ]:
        maximum = max(float(np.nanquantile(abs(extract(h)), 0.99)) for h in data)
        fig, axes = plt.subplots(2, 1, figsize=(11, 6), layout="constrained")
        for ax, h in zip(axes, data):
            lon = ((data[h]["longitude"] + 180) % 360) - 180
            order = np.argsort(lon)
            im = ax.pcolormesh(
                lon[order],
                data[h]["latitude"],
                extract(h)[:, order],
                cmap="RdBu_r",
                vmin=-maximum,
                vmax=maximum,
                rasterized=True,
                shading="nearest",
            )
            ax.set(
                xlabel="Longitude °E",
                ylabel="Latitude °N",
                title=h + " · February 1979 endpoint",
            )
        fig.colorbar(
            im, ax=axes, label=units + " (symmetric p99 colours; values not clipped)"
        )
        fig.savefig(target / f"{name}.png", dpi=150)
        plt.close(fig)
    fig, axes = plt.subplots(2, 3, figsize=(13, 6), layout="constrained")
    for row, h in zip(axes, data):
        lon = ((data[h]["longitude"] + 180) % 360) - 180
        order = np.argsort(lon)
        for ax, (label, mask) in zip(
            row,
            [
                ("Original support", coefficient[h]["obduction_supported"]),
                ("C2 omitted positive sink", cases[h]["C2_omitted"]),
                ("C3 omitted positive sink", cases[h]["C3_omitted"]),
            ],
        ):
            field = np.where(data[h]["active"], mask.astype(float), np.nan)
            ax.pcolormesh(
                lon[order],
                data[h]["latitude"],
                field[:, order],
                vmin=0,
                vmax=1,
                cmap="viridis",
                shading="nearest",
                rasterized=True,
            )
            ax.set(title=h + " · " + label, xlabel="Longitude °E", ylabel="Latitude °N")
    fig.suptitle(
        "Yellow: mask true; purple: active mask false; white: inactive ocean/land"
    )
    fig.savefig(target / "support_and_omission_masks.png", dpi=150)
    plt.close(fig)


def global_matched_comparisons(data, states):
    """Combine actual cell weights; never compare refined C1 with a mismatched C0."""
    area = np.concatenate([d["area"].ravel() for d in data.values()])
    active = np.concatenate([d["active"].ravel() for d in data.values()])

    def field(label):
        return np.concatenate([states[h][label].ravel() for h in data])

    control = field("C0_1day")
    reference = field("C1_1day")
    result = {"C1_response": metrics(reference, control, area, active)}
    for days in [7, 3]:
        result[f"C0_{days}_vs_1"] = metrics(
            field(f"C0_{days}day"), control, area, active
        )
        result[f"response_{days}_vs_1"] = metrics(
            field(f"C1_{days}day") - field(f"C0_{days}day"),
            reference - control,
            area,
            active,
        )
    for case in ["C2", "C3"]:
        result[f"{case}_response"] = metrics(
            field(case + "_1day"), control, area, active
        )
    return result


def summarize_saved_audit(root):
    """Finish global tables/maps from monthly endpoints; never integrate a model."""
    root = Path(root)
    target = root / "runs/obduction_sensitivity_audit"
    result = json.loads((target / "summary.json").read_text())
    data, states, coefficient, cases = {}, {}, {}, {}
    for h in ("north", "south"):
        with np.load(target / f"{h}_monthly_diagnostics.npz") as archive:
            d = {name: archive[name] for name in archive.files}
        data[h] = d
        states[h] = {name: d[name] for name in result["hemispheres"][h]["runs"]}
        coefficient[h] = {"obduction_supported": d["support"]}
        cases[h] = {name: d[name] for name in ("C2_omitted", "C3_omitted")}
    result["global_matched_comparisons"] = global_matched_comparisons(data, states)
    hemispheres = result["hemispheres"]
    active_area = sum(d["area"][d["active"]].sum() for d in data.values())
    total_exchange = sum(
        d["categories"]["active"]["integrated_exchange_m3_s"]
        for d in hemispheres.values()
    )
    heat = {
        h: -d["runs"]["C1_1day"]["diagnostics"]["obduction_warm_anomaly_removal_J"]
        + d["runs"]["C1_1day"]["diagnostics"]["obduction_cold_anomaly_relaxation_J"]
        for h, d in hemispheres.items()
    }
    quadratic = {
        h: -d["runs"]["C1_1day"]["independent_budget"]["quadratic_terms_J_K"][
            "obduction"
        ]
        for h, d in hemispheres.items()
    }
    response_squared = {
        h: d["categories"]["active"]["response"]["rms_K"] ** 2
        * d["categories"]["active"]["area_m2"]
        for h, d in hemispheres.items()
    }
    result["global_categories"] = {}
    for name in hemispheres["north"]["categories"]:
        rows = {h: d["categories"][name] for h, d in hemispheres.items()}
        area = sum(d["area_m2"] for d in rows.values())
        record = dict(
            area_m2=area,
            active_area_fraction=area / active_area,
            exchange_fraction=sum(r["integrated_exchange_m3_s"] for r in rows.values())
            / total_exchange,
        )
        for output_key, input_key, weights in [
            ("absolute_heat_fraction", "absolute_obduction_heat_fraction", heat),
            ("quadratic_sink_fraction", "quadratic_obduction_sink_fraction", quadratic),
            (
                "response_squared_fraction",
                "response_squared_fraction",
                response_squared,
            ),
        ]:
            record[output_key] = sum(
                rows[h][input_key] * weights[h] for h in data
            ) / sum(weights.values())
        record["response_rms_K"] = (
            float(
                np.sqrt(
                    sum(
                        r["response"].get("rms_K", 0) ** 2 * r["area_m2"]
                        for r in rows.values()
                    )
                    / area
                )
            )
            if area
            else None
        )
        result["global_categories"][name] = record
    result["extreme_timescale_categories"] = {}
    for days in (7, 30):
        area = squared = 0.0
        for h, d in data.items():
            mask = d["support"] & (d["coefficient"] > 1 / (days * 86400))
            response = states[h]["C1_1day"] - states[h]["C0_1day"]
            area += float(d["area"][mask].sum())
            squared += float(np.sum(d["area"][mask] * response[mask] ** 2))
        result["extreme_timescale_categories"][str(days)] = dict(
            active_area_fraction=area / active_area,
            response_squared_fraction=squared / sum(response_squared.values()),
        )
    result["timestep_maxima"] = {}
    for h, d in data.items():
        difference = abs(states[h]["C1_7day"] - states[h]["C1_1day"])
        y, x = np.unravel_index(np.nanargmax(difference), difference.shape)
        rate = d["coefficient"][y, x]
        result["timestep_maxima"][h] = dict(
            latitude=float(d["latitude"][y]),
            longitude_E=float(d["longitude"][x]),
            difference_K=float(difference[y, x]),
            H_m=float(d["H"][y, x]),
            tau_days=float(1 / rate / 86400)
            if np.isfinite(rate) and rate > 0
            else None,
            C2_omitted=bool(d["C2_omitted"][y, x]),
            C3_omitted=bool(d["C3_omitted"][y, x]),
        )
    previous = (
        root
        / "docs/archive/experiment_evidence/runs/obduction_only_validation/coefficient_audit.json"
    )
    result["previous_distribution_comparison"] = {}
    if previous.exists():
        before = json.loads(previous.read_text())
        for h in data:
            if before["hemispheres"][h]["coarse"] != hemispheres[h]["distribution"]:
                raise ValueError(
                    "Coefficient distribution differs from archived validated evidence"
                )
            result["previous_distribution_comparison"][h] = (
                "Exact equality of every distribution statistic"
            )
    result["C2_component_classification"] = c2_components(root, result, data)
    result["calendar"] = {
        "initial_label": "1979-01",
        "integration_month": "1979-02",
        "start": "1979-02-01T00:00:00Z",
        "end": "1979-03-01T00:00:00Z",
        "calendar": "proleptic Gregorian",
        "advection": False,
    }
    result["postprocessing_source_sha256"] = checksum(Path(__file__))
    (target / "summary.json").write_text(json.dumps(result, indent=2, allow_nan=False))
    make_figures(target, data, coefficient, cases, states)
    return result


def c2_components(root, result, data):
    """Explain C2 proximity without conflating missing geostrophy with domain cuts."""
    source_path = resolve_path(
        root, "data/processed/mean_circulation_era5_1979_2025.nc"
    )
    if not source_path.is_file():
        return {
            "status": "Authoritative source unavailable for component classification"
        }
    with xr.open_dataset(source_path) as source:
        latitude = source.latitude.values
        ocean = source.ocean.values == 1
        active = source.model_active.values == 1
        geo = np.isfinite(source.u_geo.values) & np.isfinite(source.v_geo.values)
    distance = grid_distance(ocean & ~geo)
    cache = root / "runs/application_cache/preview" / result["cache_identity"]
    components = {}
    for h, d in data.items():
        index = np.flatnonzero(latitude >= 20 if h == "north" else latitude <= -20)
        with np.load(cache / f"{h}.npz") as loaded:
            mapping = loaded["native_mapping"]
        near_geo = block_any(
            distance[index] <= 4, active[index], mapping, d["active"].shape
        )
        near_domain = block_any(
            np.broadcast_to(abs(latitude[index, None]) <= 21, active[index].shape),
            active[index],
            mapping,
            d["active"].shape,
        )
        omitted = d["C2_omitted"]
        volume, rate = d["area"] * d["H"], d["coefficient"]
        denominator = np.sum(volume[d["support"]] * rate[d["support"]])
        components[h] = {}
        for name, mask in [
            ("missing_geostrophy", omitted & near_geo),
            ("domain_cut_only", omitted & ~near_geo & near_domain),
            ("other", omitted & ~near_geo & ~near_domain),
            ("C2_C3_overlap", omitted & d["C3_omitted"]),
        ]:
            components[h][name] = {
                "cells": int(mask.sum()),
                "area_m2": float(d["area"][mask].sum()),
                "original_exchange_fraction": float(
                    np.sum(volume[mask] * rate[mask]) / denominator
                ),
            }
    return components
