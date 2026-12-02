"""O01-T: conditional historical RG potential temperature on unchanged O01 H."""

import importlib.metadata
import json
import shutil
import subprocess
from pathlib import Path
from time import perf_counter

import numpy as np
import xarray as xr

from ssta_model.analysis.modern_circulation import domains, quantiles
from ssta_model.argo_observations import plain, write_dataset
from ssta_model.boundary_consistency import code_records, write_json
from ssta_model.data.argo_fixed_layer import (
    aggregate_quadrature,
    apply_vertical,
    climatology,
    monthly_coordinates,
    normalise_source,
    pressure_depth,
)
from ssta_model.data.argo_thermodynamics import (
    aligned_historical_sources,
    complete_support,
    potential_temperature,
)
from ssta_model.data.prepare import checksum
from ssta_model.historical_transport import verify_records

O01 = "runs/scientific_analysis/o01_argo_fixed_layer_observations"
BASE = "data/processed/argo_fixed_layer"
DESTINATION = "runs/scientific_analysis/o01t_argo_potential_temperature"
PRODUCT = BASE + "/potential_temperature"
CONFIG = "configs/o01t_argo_potential_temperature.toml"
SOURCE_T = "data/raw/RG_ArgoClim_Temperature_2019.nc"
SOURCE_S = "data/raw/RG_ArgoClim_Salinity_2019.nc"
CONVENTION = "Conditional on documented historical RG mean-plus-anomaly reconstruction as ITS-90 in-situ temperature and PSS-78 Practical Salinity; not unconditional provider certification of these exact files."


def read(path):
    return json.loads(path.read_text())


def prepare(root):
    out = root / DESTINATION
    if (root / PRODUCT).exists() or (out / "execution.json").exists():
        raise FileExistsError("Preserve completed O01-T; use verify")
    out.mkdir(parents=True, exist_ok=True)
    verify_records(root, read(root / O01 / "integrity.json"))
    path = out / "preservation_before.json"
    if not path.exists():
        before = read(root / O01 / "preservation_before.json")
        names = set(before)
        for directory in [root / O01, root / BASE]:
            names.update(
                str(p.relative_to(root)) for p in directory.rglob("*") if p.is_file()
            )
        names.update([SOURCE_T, SOURCE_S, "data/raw/Week4_video_deseasonalised.py"])
        write_json(
            path,
            {
                k: checksum(root / k)
                for k in sorted(names)
                if (root / k).name != ".DS_Store"
            },
        )
    archive = out / "execution_sources"
    archive.mkdir(exist_ok=False)
    sources = [
        CONFIG,
        "experiments/prepare_o01t_argo_potential_temperature.py",
        "src/ssta_model/argo_potential_temperature.py",
        "src/ssta_model/data/argo_thermodynamics.py",
    ]
    for name in sources:
        target = archive / name
        target.parent.mkdir(parents=True, exist_ok=True)
        shutil.copyfile(root / name, target)
    write_json(archive / "manifest.json", {k: checksum(root / k) for k in sources})
    return out


def source_metadata(root, t, s):
    metadata = {}
    for label, path in [
        ("temperature", root / SOURCE_T),
        ("salinity", root / SOURCE_S),
    ]:
        with xr.open_dataset(path, decode_cf=False) as d:
            metadata[label] = {
                "path": str(path),
                "bytes": path.stat().st_size,
                "sha256": checksum(path),
                "dimensions": dict(d.sizes),
                "global_attributes": plain(d.attrs),
                "variables": {
                    k: {
                        "dimensions": list(v.dims),
                        "dtype": str(v.dtype),
                        "attributes": plain(v.attrs),
                        "values": plain(v.values) if k in d.coords else None,
                    }
                    for k, v in d.variables.items()
                },
            }
    metadata.update(
        exact_alignment=aligned_historical_sources(t, s),
        convention=CONVENTION,
        practical_salinity_evidence="Actual raw units: Practical Salinity Scale78",
        temperature_evidence="Actual ITS-90 units and primary RG-using literature support in-situ; local standard_name/reference-pressure certification remains absent",
        historical_reconstruction="Both static mean plus monthly anomaly; excludes post2018 extensions",
        sources_consulted=[
            "https://sio-argo.ucsd.edu/RG_Climatology.html",
            "https://doi.org/10.1029/2019JC015032",
            "https://essd.copernicus.org/articles/15/4481/2023/essd-15-4481-2023.html",
            "https://github.com/podaac/HOMaGE/blob/main/mod_dl_cv_SIO.jl",
        ],
        HOMaGE_status="Corroborates historical mean-plus-anomaly reconstruction before thermodynamic conversion, not provider certification; its Conservative Temperature target, fill handling and layer integration are not copied",
    )
    return metadata


def process(root):
    root = Path(root)
    out = prepare(root)
    started = perf_counter()
    with (
        xr.open_dataset(root / SOURCE_T, decode_times=False) as raw_t,
        xr.open_dataset(root / SOURCE_S, decode_times=False) as raw_s,
        xr.open_dataset(root / BASE / "argo_fixed_layer_temperature.nc") as original,
        xr.open_dataset(root / O01 / "native_overlap_geometry.nc") as native,
    ):
        metadata = source_metadata(root, raw_t, raw_s)
        write_json(out / "source_verification.json", metadata)
        t = normalise_source(raw_t)
        renamed = raw_s.rename(
            {
                "ARGO_SALINITY_MEAN": "ARGO_TEMPERATURE_MEAN",
                "ARGO_SALINITY_ANOMALY": "ARGO_TEMPERATURE_ANOMALY",
            }
        )
        s = normalise_source(renamed).rename(
            {
                "ARGO_TEMPERATURE_MEAN": "ARGO_SALINITY_MEAN",
                "ARGO_TEMPERATURE_ANOMALY": "ARGO_SALINITY_ANOMALY",
            }
        )
        months, times, bounds = monthly_coordinates(raw_t.TIME)
        np.testing.assert_array_equal(
            times.astype("datetime64[ns]"), original.time.values
        )
        lat, lon = original.latitude.values, original.longitude.values
        shape = (len(lat), len(lon))
        total = np.prod(shape)
        selected = np.flatnonzero(original.common_support.values.ravel() == 1)
        n = len(selected)
        lookup = np.full(total, -1, int)
        lookup[selected] = np.arange(n)
        use = lookup[native.argo_cell.values] >= 0
        rows = lookup[native.argo_cell.values[use]]
        H = native.native_H.values[use]
        overlap = native.overlap_area.values[use]
        latitude = np.repeat(lat, len(lon))[selected]
        longitude = np.tile(lon, len(lat))[selected]
        full_depths = np.repeat(
            pressure_depth(t.PRESSURE.values, lat), len(lon), axis=1
        )[:, selected]
        weights = aggregate_quadrature(rows, overlap, H, full_depths)
        last = int(np.flatnonzero(np.any(weights > 0, axis=1))[-1]) + 1
        weights = weights[:last]
        required = weights > 0
        p = np.broadcast_to(t.PRESSURE.values[:last, None], weights.shape)

        def profile(d, name, i=None):
            a = d[name].isel(PRESSURE=slice(0, last))
            if i is not None:
                a = a.isel(TIME=i)
            return (
                a.transpose("PRESSURE", "LATITUDE", "LONGITUDE")
                .values.astype(float)
                .reshape(last, total)[:, selected]
            )

        tm = profile(t, "ARGO_TEMPERATURE_MEAN")
        sm = profile(s, "ARGO_SALINITY_MEAN")
        ref_good = complete_support(np.isfinite(tm) & np.isfinite(sm), required)
        salinity_good = np.ones(n, bool)
        input_good = np.ones(n, bool)
        conversion_good = np.ones(n, bool)
        theta = np.full((len(months), n), np.nan)
        source = np.full_like(theta, np.nan)
        ranges = {
            key: [np.inf, -np.inf]
            for key in [
                "reconstructed_temperature_C",
                "reconstructed_SP",
                "converted_SA_g_kg",
                "potential_temperature_C",
                "raw_temperature_anomaly",
                "raw_salinity_anomaly",
            ]
        }
        counts = {
            "negative_SP_required_samples": 0,
            "missing_salinity_anomaly_required_samples": 0,
            "invalid_input_required_samples": 0,
            "GSW_nonfinite_required_samples": 0,
            "required_profile_samples_per_month": int(required.sum()),
            "processed_pressure_levels": last,
        }

        def extent(key, a):
            v = a[np.isfinite(a)]
            if len(v):
                ranges[key] = [
                    min(ranges[key][0], float(v.min())),
                    max(ranges[key][1], float(v.max())),
                ]

        for i, month in enumerate(months):
            ta = profile(t, "ARGO_TEMPERATURE_ANOMALY", i)
            sa = profile(s, "ARGO_SALINITY_ANOMALY", i)
            salinity_good &= complete_support(np.isfinite(sa), required)
            absolute_t = tm + ta
            SP = sm + sa
            converted, SA, valid = potential_temperature(
                absolute_t[required],
                SP[required],
                p[required],
                np.broadcast_to(longitude, weights.shape)[required],
                np.broadcast_to(latitude, weights.shape)[required],
            )
            good = np.ones(weights.shape, bool)
            good[required] = valid
            input_good &= complete_support(good, required)
            output_good = np.ones(weights.shape, bool)
            output_good[required] = np.isfinite(converted)
            conversion_good &= complete_support(output_good, required)
            counts["negative_SP_required_samples"] += int(np.sum(SP[required] < 0))
            counts["missing_salinity_anomaly_required_samples"] += int(
                np.sum(~np.isfinite(sa[required]))
            )
            counts["invalid_input_required_samples"] += int(np.sum(~valid))
            counts["GSW_nonfinite_required_samples"] += int(
                np.sum(valid & ~np.isfinite(converted))
            )
            converted_profile = np.full(weights.shape, np.nan)
            converted_profile[required] = converted
            theta[i] = apply_vertical(converted_profile, weights)
            source[i] = apply_vertical(absolute_t, weights)
            for key, values in [
                ("reconstructed_temperature_C", absolute_t[required]),
                ("reconstructed_SP", SP[required]),
                ("converted_SA_g_kg", SA),
                ("potential_temperature_C", converted),
                ("raw_temperature_anomaly", ta[required]),
                ("raw_salinity_anomaly", sa[required]),
            ]:
                extent(key, values)
            print("O01-T", str(month), flush=True)
        joint = (
            ref_good
            & salinity_good
            & input_good
            & conversion_good
            & np.isfinite(theta).all(axis=0)
            & np.isfinite(source).all(axis=0)
        )
        if not joint.any():
            raise ValueError("No fixed full-record joint support")
        theta[:, ~joint] = np.nan
        source[:, ~joint] = np.nan
        full = np.ones(len(months), bool)
        sensitivity = months >= np.datetime64("2008-01")
        month_ids = months.astype(int) % 12
        c, count, a = climatology(theta, months, full, 15)
        tc, tcount, b = climatology(source, months, full, 15)
        sc, scount, anomaly_sensitivity = climatology(theta, months, sensitivity, 11)
        correction = theta - source
        _, _, correction_anomaly = climatology(correction, months, full, 15)
        identity = float(np.max(abs((a - b - correction_anomaly)[:, joint])))
        residual = max(
            float(np.max(abs(a[month_ids == k][:, joint].mean(axis=0))))
            for k in range(12)
        )
        sensitivity_residual = max(
            float(
                np.max(
                    abs(
                        anomaly_sensitivity[sensitivity & (month_ids == k)][
                            :, joint
                        ].mean(axis=0)
                    )
                )
            )
            for k in range(12)
        )
        source_match = float(
            np.max(
                abs(
                    b[:, joint]
                    - original.source_temperature_prime.values.reshape(
                        len(months), total
                    )[:, selected[joint]]
                )
            )
        )
        assert max(identity, residual, sensitivity_residual, source_match) < 2e-12
        all_joint = np.zeros(total, bool)
        all_joint[selected[joint]] = True
        product = root / PRODUCT
        product.mkdir(parents=True)

        def cube(values):
            data = np.full((len(months), total), np.nan)
            data[:, selected] = values
            return data.reshape(len(months), *shape)

        def annual(values, missing=np.nan):
            data = np.full((12, total), missing, dtype=float)
            data[:, selected] = values
            return data.reshape(12, *shape)

        coords = {
            "time": times,
            "latitude": lat,
            "longitude": lon,
            "calendar_month": np.arange(1, 13),
            "bounds": [0, 1],
        }
        dims = ("time", "latitude", "longitude")
        cdims = ("calendar_month", "latitude", "longitude")
        ds = xr.Dataset(
            {
                "theta_candidate": (
                    dims,
                    cube(theta),
                    {
                        "units": "degree_Celsius",
                        "reference_pressure_dbar": 0.0,
                        "convention_status": CONVENTION,
                    },
                ),
                "theta_prime_candidate": (
                    dims,
                    cube(a),
                    {"units": "K", "convention_status": CONVENTION},
                ),
                "theta_climatology_candidate": (
                    cdims,
                    annual(c),
                    {"units": "degree_Celsius", "convention_status": CONVENTION},
                ),
                "climatology_count": (cdims, annual(count, 0).astype("i2")),
                "source_temperature_prime_joint": (
                    dims,
                    cube(b),
                    {
                        "units": "K",
                        "meaning": "Reconstructed in-situ candidate, same operator, support and primary climatology",
                    },
                ),
                "absolute_thermodynamic_correction": (
                    dims,
                    cube(correction),
                    {
                        "units": "K",
                        "meaning": "Potential minus reconstructed in-situ fixed-layer temperature",
                    },
                ),
                "thermodynamic_anomaly_correction": (dims, cube(a - b), {"units": "K"}),
                "joint_support": (
                    ("latitude", "longitude"),
                    all_joint.reshape(shape).astype("i1"),
                ),
                "time_bounds": (("time", "bounds"), bounds),
            },
            coords=coords,
            attrs={
                "title": "O01-T conditional fixed-layer potential temperature, reference pressure0dbar",
                "source_interpretation": CONVENTION,
                "unconditional_provider_certification": 0,
                "primary_reference_period": "2004-2018",
                "GSW_version": importlib.metadata.version("gsw"),
                "source_temperature_sha256": metadata["temperature"]["sha256"],
                "source_salinity_sha256": metadata["salinity"]["sha256"],
                "observation_operator": "Immutable O01 native-H physical-volume overlap; horizontally uniform mapped profile within footprint",
                "geometry_reference": O01 + "/native_overlap_geometry.nc",
                "volume_weight_reference": O01 + "/model_volume_weights.npz",
                "no_model_simulation_or_comparison": 1,
            },
        )
        for key in [
            "H_effective",
            "H_standard_deviation",
            "active_overlap_area",
            "effective_layer_volume",
            "E3_overlap_area",
            "latitude_bounds",
            "longitude_bounds",
        ]:
            ds[key] = original[key].load()
        ds.time.attrs["bounds"] = "time_bounds"
        ds.latitude.attrs.update(units="degrees_north", bounds="latitude_bounds")
        ds.longitude.attrs.update(units="degrees_east", bounds="longitude_bounds")
        write_dataset(ds, product / "argo_fixed_layer_potential_temperature.nc")
        sens = xr.Dataset(
            {
                "theta_prime_candidate": (
                    dims,
                    cube(anomaly_sensitivity),
                    {"units": "K", "convention_status": CONVENTION},
                ),
                "theta_climatology_candidate": (
                    cdims,
                    annual(sc),
                    {"units": "degree_Celsius"},
                ),
                "climatology_count": (cdims, annual(scount, 0).astype("i2")),
            },
            coords={k: v for k, v in coords.items() if k != "bounds"},
            attrs={**ds.attrs, "primary_reference_period": "2008-2018"},
        )
        write_dataset(sens, product / "climatology_2008_2018_sensitivity.nc")
        area = original.active_overlap_area.values.ravel()[selected]
        H_eff = original.H_effective.values.ravel()[selected]
        coverage = coverage_report(
            original,
            selected,
            ref_good,
            salinity_good,
            input_good,
            conversion_good,
            joint,
        )
        metrics = comparison_report(
            a,
            b,
            correction,
            area,
            H_eff,
            latitude,
            longitude,
            months,
            times,
            joint,
            lat,
            lon,
            selected,
        )
        write_json(
            out / "coverage_and_validity.json",
            plain(
                {
                    "coverage": coverage,
                    "input_counts": counts,
                    "required_profile_ranges": ranges,
                    "reference_missing_T_cells": int(
                        np.sum(~np.all(np.isfinite(tm) | ~required, axis=0))
                    ),
                    "reference_missing_SP_cells": int(
                        np.sum(~np.all(np.isfinite(sm) | ~required, axis=0))
                    ),
                }
            ),
        )
        write_json(out / "comparison_metrics.json", plain(metrics))
        write_json(
            out / "numerical_verification.json",
            {
                "anomaly_correction_identity_max_K": identity,
                "primary_calendar_month_residual_max_K": residual,
                "sensitivity_calendar_month_residual_max_K": sensitivity_residual,
                "source_anomaly_match_to_original_O01_max_K": source_match,
                "original_weights_sha256": checksum(
                    root / O01 / "model_volume_weights.npz"
                ),
                "original_geometry_sha256": checksum(
                    root / O01 / "native_overlap_geometry.nc"
                ),
                "GSW_version": importlib.metadata.version("gsw"),
                "primary_reference_samples_per_month": 15,
                "sensitivity_reference_samples_per_month": 11,
            },
        )
        real_checks(
            root,
            out,
            t,
            s,
            weights,
            required,
            selected,
            joint,
            latitude,
            longitude,
            H_eff,
            full_depths[:last],
            native,
        )
        figures(out, original, ds, metrics)
    write_json(
        out / "execution.json",
        {
            "base_commit": subprocess.check_output(
                ["git", "rev-parse", "HEAD"], cwd=root, text=True
            ).strip(),
            "code_sha256": code_records(root),
            "configuration_sha256": checksum(root / CONFIG),
            "total_processing_seconds": perf_counter() - started,
            "model_integrations": 0,
            "GSW_version": importlib.metadata.version("gsw"),
            "source_interpretation": CONVENTION,
        },
    )
    return {
        "completed": True,
        "conditional_source_interpretation": True,
        "joint_cells": int(joint.sum()),
        "product": PRODUCT,
    }


def coverage_report(original, selected, ref, sal, inputs, conversion, joint):
    area = original.active_overlap_area.values.ravel()[selected]
    e3 = original.E3_overlap_area.values.ravel()[selected]
    latitude = np.repeat(original.latitude.values, original.longitude.size)[selected]
    result = {}
    for name, scope in [
        ("all", np.ones(len(selected), bool)),
        ("north", latitude > 0),
        ("south", latitude < 0),
    ]:
        current = scope.copy()
        loss = {}
        for label, good in [
            ("missing_absolute_references", ref),
            ("salinity_availability", sal),
            ("invalid_thermodynamic_inputs", inputs),
            ("GSW_conversion", conversion),
            ("finite_integrated_state", joint),
        ]:
            lost = current & ~good
            loss[label] = {"area_m2": float(area[lost].sum()), "cells": int(lost.sum())}
            current &= good
        result[name] = {
            "O01_area_m2": float(area[scope].sum()),
            "O01_cells": int(scope.sum()),
            "joint_area_m2": float(area[scope & joint].sum()),
            "joint_cells": int(np.sum(scope & joint)),
            "joint_E3_area_m2": float(e3[scope & joint].sum()),
            "joint_active_fringe_area_m2": float((area - e3)[scope & joint].sum()),
            "ordered_disjoint_losses": loss,
        }
    return result


def comparison_report(
    a,
    b,
    absolute,
    area,
    H,
    lat,
    lon,
    months,
    times,
    joint,
    target_lat,
    target_lon,
    selected,
):
    scopes = {
        "all": joint,
        "north": joint & (lat > 0),
        "south": joint & (lat < 0),
        "H_below50m": joint & (H < 50),
        "H_50_to150m": joint & (H >= 50) & (H < 150),
        "H_at_least150m": joint & (H >= 150),
    }
    regions = domains(target_lat, target_lon)
    for name in [
        "North Atlantic",
        "North Pacific",
        "South Atlantic",
        "Southern Indian Ocean",
    ]:
        scopes[name] = joint & regions[name].ravel()[selected]
    difference = a - b

    def summary(values, use):
        value = values[:, use]
        w = np.broadcast_to(area[use], value.shape)
        if not value.size:
            return {"cells": 0}
        return {
            "cells": int(use.sum()),
            "area_m2": float(area[use].sum()),
            "rms_K": float(np.sqrt(np.average(value**2, weights=w))),
            "signed_mean_K": float(np.average(value, weights=w)),
            "mean_absolute_K": float(np.average(abs(value), weights=w)),
            "p95_p99_absolute_K": quantiles(abs(value), w, (0.95, 0.99)),
            "maximum_absolute_K": float(np.max(abs(value))),
        }

    results = {}
    regional = {}
    for name, use in scopes.items():
        if not use.any():
            continue
        av = np.var(a[:, use], axis=0)
        bv = np.var(b[:, use], axis=0)
        mean_a = float(np.average(av, weights=area[use]))
        mean_b = float(np.average(bv, weights=area[use]))
        results[name] = {
            "anomaly_correction": summary(difference, use),
            "absolute_correction": summary(absolute, use),
            "source_area_mean_local_temporal_variance_K2": mean_b,
            "potential_area_mean_local_temporal_variance_K2": mean_a,
            "signed_variance_change_K2": mean_a - mean_b,
            "relative_variance_change_percent": 100 * (mean_a / mean_b - 1)
            if mean_b
            else None,
            "mean_absolute_local_variance_change_K2": float(
                np.average(abs(av - bv), weights=area[use])
            ),
            "source_anomaly_distribution_p01_p50_p99_K": quantiles(
                b[:, use], np.broadcast_to(area[use], b[:, use].shape)
            ),
            "potential_anomaly_distribution_p01_p50_p99_K": quantiles(
                a[:, use], np.broadcast_to(area[use], a[:, use].shape)
            ),
        }
        if name in regions:
            source = np.average(b[:, use], weights=area[use], axis=1)
            potential = np.average(a[:, use], weights=area[use], axis=1)
            regional[name] = {
                "source_mean_series_K": source.tolist(),
                "potential_mean_series_K": potential.tolist(),
                "source_temporal_std_K": float(np.std(source)),
                "potential_temporal_std_K": float(np.std(potential)),
            }

    def maximum(values):
        v = np.where(joint[None], abs(values), np.nan)
        i, j = np.unravel_index(np.nanargmax(v), v.shape)
        return {
            "month": str(months[i]),
            "timestamp": str(times[i]),
            "latitude": float(lat[j]),
            "longitude": float(lon[j]),
            "signed_correction_K": float(values[i, j]),
            "H_effective_m": float(H[j]),
            "selected_cell_index": int(j),
            "time_index": int(i),
        }

    return {
        "scopes": results,
        "regional": regional,
        "maximum_anomaly_correction": maximum(difference),
        "maximum_absolute_correction": maximum(absolute),
        "interpretation": "Potential minus source temperature on identical joint full-record support; local temporal variance is not pooled spatial/temporal variance; all results conditional on documented historical source interpretation.",
    }


def real_checks(
    root, out, t, s, weights, required, selected, joint, lat, lon, H, depths, native
):
    """Independent direct GSW calls and explicit native integrals at real sites."""
    import gsw

    total = t.sizes["LATITUDE"] * t.sizes["LONGITUDE"]
    nz = len(weights)
    T = (
        (
            t.ARGO_TEMPERATURE_MEAN.astype("float64")
            + t.ARGO_TEMPERATURE_ANOMALY.isel(TIME=0).astype("float64")
        )
        .isel(PRESSURE=slice(0, nz))
        .transpose("PRESSURE", "LATITUDE", "LONGITUDE")
        .values.astype(float)
        .reshape(nz, total)[:, selected]
    )
    use = np.flatnonzero(joint)
    variation = np.max(np.where(required, T, -np.inf), axis=0) - np.min(
        np.where(required, T, np.inf), axis=0
    )
    choices = [
        ("shallow", use[np.argmin(H[use])]),
        ("deep", use[np.argmax(H[use])]),
        ("strong_vertical_structure", use[np.argmax(variation[use])]),
    ]
    extreme = read(out / "comparison_metrics.json")["maximum_anomaly_correction"]
    choices.append(("maximum_anomaly_correction", extreme["selected_cell_index"]))
    checks = []
    for label, j in choices:
        index = extreme["time_index"] if label == "maximum_anomaly_correction" else 0
        y, x = np.unravel_index(
            selected[j], (t.sizes["LATITUDE"], t.sizes["LONGITUDE"])
        )
        tp = (
            (
                t.ARGO_TEMPERATURE_MEAN.astype("float64")
                + t.ARGO_TEMPERATURE_ANOMALY.isel(TIME=index).astype("float64")
            )
            .isel(PRESSURE=slice(0, nz), LATITUDE=y, LONGITUDE=x)
            .values.astype(float)
        )
        sp = (
            (
                s.ARGO_SALINITY_MEAN.astype("float64")
                + s.ARGO_SALINITY_ANOMALY.isel(TIME=index).astype("float64")
            )
            .isel(PRESSURE=slice(0, nz), LATITUDE=y, LONGITUDE=x)
            .values.astype(float)
        )
        req = required[:, j]
        pressure = t.PRESSURE.values[:nz][req]
        z = depths[:, j][req]
        SA = gsw.SA_from_SP(sp[req], pressure, lon[j], lat[j])
        pt = gsw.pt0_from_t(SA, tp[req], pressure)
        wrapped, _, _ = potential_temperature(
            tp[req], sp[req], pressure, lon[j], lat[j]
        )
        np.testing.assert_array_equal(wrapped, pt)
        coefficients = weights[req, j]
        operator = float(np.dot(coefficients, pt))
        contributions = native.argo_cell.values == selected[j]
        local_H = native.native_H.values[contributions]
        local_A = native.overlap_area.values[contributions]

        def integral(profile, h):
            zz = np.r_[0, z[z < h], h]
            zz = np.unique(zz)
            vv = np.interp(zz, z, profile)
            return float(np.trapz(vv, zz))

        manual = sum(a * integral(pt, h) for a, h in zip(local_A, local_H)) / np.dot(
            local_A, local_H
        )
        assert abs(manual - operator) < 2e-12
        checks.append(
            {
                "case": label,
                "time_index": int(index),
                "latitude": float(lat[j]),
                "longitude": float(lon[j]),
                "pressure_dbar": pressure.tolist(),
                "depth_m": z.tolist(),
                "reconstructed_temperature_C": tp[req].tolist(),
                "reconstructed_Practical_Salinity": sp[req].tolist(),
                "Absolute_Salinity_g_kg": SA.tolist(),
                "potential_temperature_C": pt.tolist(),
                "H_min_max_m": [float(local_H.min()), float(local_H.max())],
                "manual_native_volume_mean_C": manual,
                "quadrature_native_volume_mean_C": operator,
                "difference_K": manual - operator,
            }
        )
    write_json(out / "real_profile_verification.json", checks)


def figures(out, original, data, metrics):
    import matplotlib

    matplotlib.use("Agg")
    import matplotlib.pyplot as plt

    dest = out / "figures"
    dest.mkdir(exist_ok=False)
    lat, lon = data.latitude.values, data.longitude.values
    joint = data.joint_support.values == 1
    a = data.theta_prime_candidate.values
    b = data.source_temperature_prime_joint.values
    delta = data.thermodynamic_anomaly_correction.values
    absolute = data.absolute_thermodynamic_correction.values

    def draw(ax, field, title, unit, positive=False):
        lim = float(np.nanmax(abs(field))) or 1.0
        im = ax.pcolormesh(
            lon,
            lat,
            np.ma.masked_invalid(field),
            cmap="viridis" if positive else "RdBu_r",
            vmin=0 if positive else -lim,
            vmax=lim,
            shading="nearest",
            rasterized=True,
        )
        ax.set(
            title=title,
            xlabel="Longitude °E",
            ylabel="Latitude °N",
            facecolor="#d0d0d0",
        )
        fig.colorbar(im, ax=ax, label=unit, shrink=0.8)

    def save(name):
        fig.suptitle(
            "O01-T · conditional historical RG in-situ/PSS78 interpretation · pt0",
            fontsize=11,
        )
        for ext in ["png", "pdf"]:
            fig.savefig(dest / f"{name}.{ext}", dpi=150, bbox_inches="tight")
        plt.close(fig)

    profiles = read(out / "real_profile_verification.json")
    fig, axes = plt.subplots(2, 3, figsize=(17, 10), layout="constrained")
    for ax, p in zip(axes[0], profiles[:3]):
        ax.plot(
            p["reconstructed_temperature_C"],
            p["depth_m"],
            label="Reconstructed in-situ",
        )
        ax.plot(
            p["potential_temperature_C"],
            p["depth_m"],
            ls="--",
            label="Potential at0dbar",
        )
        ax.axhline(
            p["H_min_max_m"][1], ls=":", color="black", label="Maximum local native H"
        )
        ax.invert_yaxis()
        ax.set(title=p["case"], xlabel="ITS-90 °C", ylabel="Depth / m")
        ax.legend(fontsize=7)
    for ax, f, title in zip(
        axes[1],
        [
            np.mean(absolute, axis=0),
            np.sqrt(np.mean(delta**2, axis=0)),
            delta[metrics["maximum_anomaly_correction"]["time_index"]],
        ],
        [
            "Mean absolute-temperature correction",
            "Deseasonalised correction RMS",
            "Month of maximum local anomaly correction",
        ],
    ):
        draw(ax, f, title, "K", title.endswith("RMS"))
    save("01_profiles_absolute_and_anomaly_correction")
    fig, axes = plt.subplots(2, 2, figsize=(14, 10), layout="constrained")
    av = np.var(a, axis=0)
    bv = np.var(b, axis=0)
    draw(axes[0, 0], av - bv, "Potential minus source local temporal variance", "K²")
    relative = np.full(av.shape, np.nan)
    np.divide(100 * (av - bv), bv, out=relative, where=bv > 0)
    draw(axes[0, 1], relative, "Relative local temporal variance change", "%")
    axes[1, 0].hexbin(
        data.H_effective.values[joint],
        np.sqrt(np.mean(delta[:, joint] ** 2, axis=0)),
        gridsize=45,
        mincnt=1,
        cmap="viridis",
    )
    axes[1, 0].set(xlabel="Effective H / m", ylabel="Anomaly correction RMS / K")
    axes[1, 1].hexbin(
        data.H_effective.values[joint],
        np.mean(absolute[:, joint], axis=0),
        gridsize=45,
        mincnt=1,
        cmap="viridis",
    )
    axes[1, 1].set(xlabel="Effective H / m", ylabel="Mean absolute correction / K")
    save("02_correction_variance_and_H")
    fig, axes = plt.subplots(2, 2, figsize=(14, 10), layout="constrained")
    status = np.where(original.common_support.values == 1, 1.0, np.nan)
    status[joint] = 2
    draw(
        axes[0, 0], status, "1 original O01;2 retained joint support", "category", True
    )
    draw(
        axes[0, 1],
        np.where(joint, data.E3_overlap_area / data.active_overlap_area, np.nan),
        "E3 fraction; active fringe retained",
        "fraction",
        True,
    )
    for name, r in metrics["regional"].items():
        axes[1, 0].plot(
            data.time.values, r["source_mean_series_K"], label=name + " source", lw=1
        )
        axes[1, 0].plot(
            data.time.values,
            r["potential_mean_series_K"],
            label=name + " potential",
            lw=0.8,
            ls="--",
        )
        axes[1, 1].plot(
            data.time.values,
            np.array(r["potential_mean_series_K"]) - r["source_mean_series_K"],
            label=name,
        )
    for ax, title in zip(
        axes[1],
        [
            "Regional anomalies on identical support",
            "Regional thermodynamic anomaly correction",
        ],
    ):
        ax.set(title=title, ylabel="K")
        ax.legend(fontsize=6)
        ax.tick_params(axis="x", rotation=25)
    save("03_joint_coverage_regional_anomalies")


def verify(root):
    root = Path(root)
    out = root / DESTINATION
    before = read(out / "preservation_before.json")
    changes = read(out / "declared_source_changes.json")
    assert set(changes) == {"tests/test_data_relocations.py"}
    for name, change in changes.items():
        assert before[name] == change["original_sha256"]
        assert checksum(root / name) == change["final_sha256"]
        assert (
            checksum(out / change["original_source_copy"]) == change["original_sha256"]
        )
    verify_records(root, {k: v for k, v in before.items() if k not in changes})
    verify_records(root, read(root / O01 / "integrity.json"))
    records = read(out / "integrity.json")
    verify_records(root, records)
    for folder in ["execution_sources", "final_sources"]:
        verify_records(out / folder, read(out / folder / "manifest.json"))
    with xr.open_dataset(
        root / PRODUCT / "argo_fixed_layer_potential_temperature.nc"
    ) as d:
        use = d.joint_support.values == 1
        for name in [
            "theta_candidate",
            "theta_prime_candidate",
            "source_temperature_prime_joint",
            "thermodynamic_anomaly_correction",
        ]:
            assert d[name].dtype == np.dtype("f8")
            assert np.isfinite(d[name].values[:, use]).all()
            assert np.isnan(d[name].values[:, ~use]).all()
        np.testing.assert_allclose(
            d.theta_prime_candidate.values[:, use]
            - d.source_temperature_prime_joint.values[:, use],
            d.thermodynamic_anomaly_correction.values[:, use],
            atol=2e-14,
        )
        for m in range(1, 13):
            np.testing.assert_allclose(
                d.theta_prime_candidate.values[d.time.dt.month.values == m][
                    :, use
                ].mean(axis=0),
                0,
                atol=2e-12,
            )
        assert d.attrs["unconditional_provider_certification"] == 0
        assert np.all(d.climatology_count.values[:, use] == 15)
        assert np.all(d.climatology_count.values[:, ~use] == 0)
        for case in read(out / "real_profile_verification.json"):
            actual = (
                d.theta_candidate.isel(time=case["time_index"])
                .sel(latitude=case["latitude"], longitude=case["longitude"])
                .item()
            )
            assert abs(actual - case["manual_native_volume_mean_C"]) < 2e-12
    with xr.open_dataset(root / PRODUCT / "climatology_2008_2018_sensitivity.nc") as d:
        assert np.all(d.climatology_count.values[:, use] == 11)
        for m in range(1, 13):
            selected = (d.time.dt.year.values >= 2008) & (d.time.dt.month.values == m)
            np.testing.assert_allclose(
                d.theta_prime_candidate.values[selected][:, use].mean(axis=0),
                0,
                atol=2e-12,
            )
    return {
        "preserved_files_checked": len(before) - len(changes),
        "declared_test_source_changes": changes,
        "sealed_O01T_files_checked": len(records),
        "fixed_joint_potential_temperature_candidate_verified": True,
        "original_O01_decision_and_products_unchanged": True,
        "source_interpretation_conditional": True,
    }
