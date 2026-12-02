"""O01 observational preparation with explicit source-convention limitations."""

import importlib.metadata
import json
import platform
import shutil
import subprocess
import tomllib
from pathlib import Path
from time import perf_counter

import numpy as np
import xarray as xr
from scipy.sparse import load_npz

from ssta_model.analysis.modern_circulation import domains, weighted_stats
from ssta_model.boundary_consistency import code_records, write_json
from ssta_model.data.argo_fixed_layer import (
    aggregate_quadrature,
    apply_vertical,
    climatology,
    monthly_coordinates,
    normalise_source,
    pressure_depth,
    supported_depth,
    vertical_weights,
)
from ssta_model.data.argo_geometry import V02R, build_geometry
from ssta_model.data.prepare import checksum
from ssta_model.historical_transport import verify_records

DESTINATION = "runs/scientific_analysis/o01_argo_fixed_layer_observations"
PRODUCT = "data/processed/argo_fixed_layer"
CONFIG = "configs/o01_argo_fixed_layer.toml"


def initialise_evidence(root, out):
    """Bootstrap a reproducible new preparation while preserving existing evidence."""
    original = root / V02R
    verify_records(
        root, json.loads((original / "provenance.json").read_text())["products"]
    )
    inventory_path = out / "preservation_before.json"
    if not inventory_path.exists():
        names = set(json.loads((original / "preservation_before.json").read_text()))
        for directory in [
            original,
            root / "runs/pinned_experiments/v02r_fixed_layer_baseline",
        ]:
            names.update(
                str(p.relative_to(root)) for p in directory.rglob("*") if p.is_file()
            )
        names.update(
            [
                "data/raw/Week4_video_deseasonalised.py",
                "data/raw/RG_ArgoClim_Temperature_2019.nc",
            ]
        )
        write_json(
            inventory_path,
            {
                k: checksum(root / k)
                for k in sorted(names)
                if (root / k).name != ".DS_Store"
            },
        )
    archive = out / "execution_sources"
    if not archive.exists():
        archive.mkdir()
        names = [
            "src/ssta_model/argo_observations.py",
            "src/ssta_model/data/argo_fixed_layer.py",
            "src/ssta_model/data/argo_geometry.py",
            "src/ssta_model/analysis/argo_observations.py",
            "experiments/prepare_o01_argo_fixed_layer.py",
            CONFIG,
            "pyproject.toml",
        ]
        for name in names:
            target = archive / name
            target.parent.mkdir(parents=True, exist_ok=True)
            shutil.copyfile(root / name, target)
        write_json(archive / "manifest.json", {k: checksum(root / k) for k in names})


def plain(value):
    if isinstance(value, dict):
        return {str(k): plain(v) for k, v in value.items()}
    if isinstance(value, (list, tuple, np.ndarray)):
        return [plain(v) for v in value]
    if isinstance(value, np.generic):
        return plain(value.item())
    if isinstance(value, float) and not np.isfinite(value):
        return None
    if isinstance(value, (str, int, float, bool)) or value is None:
        return value
    return str(value)


def inspect_source(root, source):
    with xr.open_dataset(source, decode_cf=False) as d:
        metadata = {
            "global_attributes": plain(d.attrs),
            "dimensions": dict(d.sizes),
            "variables": {
                k: {
                    "dimensions": list(v.dims),
                    "dtype": str(v.dtype),
                    "attributes": plain(v.attrs),
                    "coordinate_values": plain(v.values) if k in d.coords else None,
                }
                for k, v in d.variables.items()
            },
        }
        months, _, _ = monthly_coordinates(d.TIME)
    cfg = tomllib.loads((root / CONFIG).read_text())
    metadata.update(
        files={
            k: {
                "path": str(root / v),
                "bytes": (root / v).stat().st_size,
                "sha256": checksum(root / v),
            }
            for k, v in cfg["source"].items()
            if k in ["script", "temperature"]
        },
        verified_first_month=str(months[0]),
        verified_last_month=str(months[-1]),
        verified_month_count=len(months),
        annual_cycle_variables=[],
        mapping_error_variables=[],
        packing="No scale_factor/add_offset attributes present; float32 raw values with explicit fill sentinels",
        calendar="Not CF-decodable months-since; actual half-integer monthly labels decoded as calendar intervals, with explicit representative midpoint",
        local_extensions=[
            str(p.relative_to(root))
            for p in (root / "data/raw").rglob("RG_ArgoClim_??????_????.nc")
        ],
        temperature_quantity="Source ITS-90 temperature; in-situ interpretation supported by primary RG-using literature, potential-temperature identity not verified by this file",
        reference_convention="Time-independent 2004-2018 RG mean field plus historical anomaly field; historical anomaly retains a seasonal cycle. Absolute reconstruction is not asserted; reference-relative anomaly route is used.",
        sources_consulted=[
            {
                "url": "https://sio-argo.ucsd.edu/RG_Climatology.html",
                "finding": "2019 historical release spans 2004-2018, non-CF files; extension annual-cycle statement is not imposed on this historical file",
            },
            {
                "url": "https://doi.org/10.1029/2019JC015032",
                "finding": "Section2 converts RG in-situ temperatures to potential temperature",
            },
            {
                "url": "https://mpas-dev.github.io/MPAS-Analysis/1.13.0/users_guide/obs/roemmich_gilson_argo.html",
                "finding": "Calls an earlier RG release potential temperature; this does not resolve the supplied file and is not used to certify potential temperature",
            },
            {
                "url": "https://www.teos-10.org/pubs/gsw/html/gsw_z_from_p.html",
                "finding": "Sea pressure dbar and latitude degrees; depth=-height in metres",
            },
        ],
    )
    return metadata


def write_dataset(dataset, path):
    if path.exists():
        raise FileExistsError(path)
    encoding = {}
    for name in ["time", "time_bounds"]:
        if name in dataset:
            encoding[name] = {
                "units": "hours since 2004-01-01 00:00:00",
                "calendar": "proleptic_gregorian",
                "dtype": "int64",
            }
    for key, v in dataset.data_vars.items():
        if v.dtype.kind in "fiu" and v.ndim:
            encoding[key] = {"zlib": True, "complevel": 4}
            if v.dims == ("time", "latitude", "longitude"):
                encoding[key]["chunksizes"] = (
                    1,
                    min(40, dataset.sizes["latitude"]),
                    dataset.sizes["longitude"],
                )
    dataset.to_netcdf(path, encoding=encoding)


def process(root):
    root = Path(root)
    out = root / DESTINATION
    product = root / PRODUCT
    if product.exists():
        raise FileExistsError("Preserve existing O01 products; use verify")
    out.mkdir(parents=True, exist_ok=True)
    initialise_evidence(root, out)
    before = json.loads((out / "preservation_before.json").read_text())
    verify_records(root, {k: v for k, v in before.items() if k != "pyproject.toml"})
    verify_records(
        root, json.loads((root / V02R / "provenance.json").read_text())["products"]
    )
    started = perf_counter()
    cfg = tomllib.loads((root / CONFIG).read_text())
    source = root / cfg["source"]["temperature"]
    metadata = inspect_source(root, source)
    source_record = out / "source_verification.json"
    if source_record.exists():
        assert json.loads(source_record.read_text()) == metadata
    else:
        write_json(source_record, metadata)
    with xr.open_dataset(source, decode_times=False) as raw:
        d = normalise_source(raw)
        months, times, bounds = monthly_coordinates(raw.TIME)
        lat = d.LATITUDE.values
        lon = d.LONGITUDE.values
        n = len(lat) * len(lon)
        z = pressure_depth(d.PRESSURE.values, lat)
        depths = np.repeat(z, len(lon), axis=1)
        geometry = build_geometry(root, lat, lon, out)
        row, H, area = geometry["row"], geometry["H"], geometry["area"]
        source_variable = d.ARGO_TEMPERATURE_ANOMALY

        def profile(i):
            return (
                source_variable.isel(TIME=i)
                .transpose("PRESSURE", "LATITUDE", "LONGITUDE")
                .values.astype(float)
                .reshape(len(z), n)
            )

        prefix = np.zeros((len(months), n))
        surface = np.zeros((len(months), n), bool)
        available_area = np.zeros_like(prefix)
        available_volume = np.zeros_like(prefix)
        for i in range(len(months)):
            t = profile(i)
            prefix[i] = supported_depth(t, depths)
            surface[i] = np.isfinite(t[0])
            valid = (H <= prefix[i, row]) & surface[i, row]
            available_area[i] = np.bincount(row, weights=area * valid, minlength=n)
            available_volume[i] = np.bincount(
                row, weights=area * H * valid, minlength=n
            )
        primary_weights = aggregate_quadrature(row, area, H, depths)
        secondary_weights = vertical_weights(depths, geometry["H_effective"])
        common = (
            (geometry["total_area"] > 0)
            & np.all(surface, axis=0)
            & np.all(prefix >= geometry["H_max"][None], axis=0)
        )
        assert common.any()
        primary = np.empty_like(prefix)
        secondary = np.empty_like(prefix)
        # Only monthly source profiles are loaded; native quadrature work is chunked.
        for i in range(len(months)):
            t = profile(i)
            primary[i] = apply_vertical(t, primary_weights)
            secondary[i] = apply_vertical(t, secondary_weights)
            print("O01 integrated", str(months[i]), flush=True)
        dynamic_valid = np.isfinite(primary)
        primary[:, ~common] = np.nan
        secondary[:, ~common] = np.nan
        full = np.ones(len(months), bool)
        month_ids = months.astype(int) % 12
        required = min(int(np.sum(month_ids == k)) for k in range(12))
        clim, count, anomaly = climatology(primary, months, full, required)
        secondary_clim, secondary_count, secondary_anomaly = climatology(
            secondary, months, full, required
        )
        sensitivity_reference = months >= np.datetime64(
            cfg["climatology"]["sensitivity_start"], "M"
        )
        sensitivity_required = min(
            int(np.sum(sensitivity_reference & (month_ids == k))) for k in range(12)
        )
        sc, scount, sa = climatology(
            primary, months, sensitivity_reference, sensitivity_required
        )
        residual = max(
            float(np.max(abs(np.nanmean(anomaly[month_ids == k][:, common], axis=0))))
            for k in range(12)
        )
        sensitivity_residual = max(
            float(
                np.max(
                    abs(
                        np.nanmean(
                            sa[sensitivity_reference & (month_ids == k)][:, common],
                            axis=0,
                        )
                    )
                )
            )
            for k in range(12)
        )
        # Numerical identity only: a fixed reference cancels under the same operator/support.
        mean = (
            d.ARGO_TEMPERATURE_MEAN.transpose("PRESSURE", "LATITUDE", "LONGITUDE")
            .values.astype(float)
            .reshape(len(z), n)
        )
        reference = apply_vertical(mean, primary_weights)
        identity_support = common & np.isfinite(reference)
        reconstructed = np.where(
            identity_support[None], primary + reference[None], np.nan
        )
        _, _, reconstructed_anomaly = climatology(reconstructed, months, full, required)
        identity_error = float(
            np.max(
                abs(
                    reconstructed_anomaly[:, identity_support]
                    - anomaly[:, identity_support]
                )
            )
        )
        assert (
            residual < 1e-12 and sensitivity_residual < 1e-12 and identity_error < 1e-11
        )
        product.mkdir(parents=True)
        shape = (len(lat), len(lon))
        dims = ("latitude", "longitude")
        tdims = ("time", *dims)
        coords = {
            "time": times,
            "latitude": lat,
            "longitude": lon,
            "calendar_month": np.arange(1, 13),
            "bounds": [0, 1],
        }

        def grid(v):
            return np.asarray(v).reshape(shape)

        def cube(v):
            return np.asarray(v).reshape(len(months), *shape)

        def annual(v):
            return np.asarray(v).reshape(12, *shape)

        attrs = {
            "title": "O01 reference-relative fixed-layer source-temperature observations",
            "source_temperature_convention": metadata["temperature_quantity"],
            "potential_temperature_verified": 0,
            "absolute_temperature_reconstruction_verified": 0,
            "primary_reference_period": f"{months[0]}/{months[-1]}",
            "source_variable": "ARGO_TEMPERATURE_ANOMALY",
            "interpretation": "Mapped observational source temperature; not verified potential temperature Theta prime. No salinity-dependent conversion. Fixed-H and calendar anomalies retain source physical amplitude.",
            "surface_approximation": "Constant shallowest sample from surface, including positive H shallower than first sample; no interior or deep extrapolation",
            "observation_operator": "Volume-weighted native local-H means using exact spherical overlap and unchanged V02-R geometry",
            "horizontal_assumption": "One mapped Argo profile represents the full one-degree footprint; subgrid H varies but observed horizontal profiles do not",
            "support_policy": "Entire original active overlap must support every historical month; no dynamic spatial/vertical renormalisation",
            "time_convention": "Calendar-month analysis intervals; midpoint coordinates are labels, not instantaneous observation dates",
            "detrended": 0,
            "gsw_version": importlib.metadata.version("gsw"),
            "configuration_sha256": checksum(root / CONFIG),
        }
        variables = {
            "source_temperature_reference_relative": (
                tdims,
                cube(primary),
                {
                    "units": "K",
                    "long_name": "Fixed-layer integral of supplied reference-relative temperature; not verified absolute or potential temperature",
                },
            ),
            "source_temperature_prime": (
                tdims,
                cube(anomaly),
                {
                    "units": "K",
                    "long_name": "Calendar-month deseasonalised fixed-layer source-temperature anomaly",
                },
            ),
            "source_temperature_climatology_reference_relative": (
                ("calendar_month", *dims),
                annual(clim),
                {"units": "K"},
            ),
            "climatology_count": (
                ("calendar_month", *dims),
                annual(count).astype("i2"),
            ),
            "H_effective": (
                dims,
                grid(geometry["H_effective"]),
                {
                    "units": "m",
                    "long_name": "Active-area-weighted native H; volume divided by active overlap area",
                },
            ),
            "H_standard_deviation": (dims, grid(geometry["H_spread"]), {"units": "m"}),
            "H_min": (dims, grid(geometry["H_min"]), {"units": "m"}),
            "H_max": (dims, grid(geometry["H_max"]), {"units": "m"}),
            "active_overlap_area": (
                dims,
                grid(geometry["total_area"]),
                {"units": "m2"},
            ),
            "effective_layer_volume": (dims, grid(geometry["volume"]), {"units": "m3"}),
            "cell_area": (dims, grid(geometry["footprint_area"]), {"units": "m2"}),
            "model_active_overlap_fraction": (
                dims,
                grid(geometry["total_area"] / geometry["footprint_area"]),
                {"units": "1"},
            ),
            "E3_overlap_area": (dims, grid(geometry["E3_area"]), {"units": "m2"}),
            "contributing_native_cells": (
                dims,
                grid(geometry["equivalent_native_cells"]).astype("i4"),
            ),
            "common_support": (dims, grid(common).astype("i1")),
            "source_surface_available": (tdims, cube(surface).astype("i1")),
            "full_layer_available": (tdims, cube(dynamic_valid).astype("i1")),
            "available_overlap_area": (tdims, cube(available_area), {"units": "m2"}),
            "available_overlap_volume": (
                tdims,
                cube(available_volume),
                {"units": "m3"},
            ),
            "temporal_count": (
                dims,
                grid(np.isfinite(anomaly).sum(axis=0)).astype("i2"),
            ),
            "local_temporal_variance": (
                dims,
                grid(
                    np.where(
                        common,
                        np.mean(
                            np.where(np.isfinite(anomaly), anomaly, 0) ** 2, axis=0
                        ),
                        np.nan,
                    )
                ),
                {"units": "K2"},
            ),
            "time_bounds": (("time", "bounds"), bounds),
            "latitude_bounds": (
                ("latitude", "bounds"),
                np.stack([lat - 0.5, lat + 0.5], axis=1),
            ),
            "longitude_bounds": (
                ("longitude", "bounds"),
                np.stack([lon - 0.5, lon + 0.5], axis=1),
            ),
            "raw_source_time": (
                "time",
                raw.TIME.values,
                {
                    "units": "1",
                    "source_units": raw.TIME.attrs["units"],
                    "meaning": "Original half-integer RG monthly labels; not CF elapsed duration",
                },
            ),
        }
        dataset = xr.Dataset(variables, coords=coords, attrs=attrs)
        dataset["local_temporal_standard_deviation"] = np.sqrt(
            dataset.local_temporal_variance
        )
        dataset.local_temporal_standard_deviation.attrs["units"] = "K"
        dataset.time.attrs["bounds"] = "time_bounds"
        dataset.latitude.attrs.update(units="degrees_north", bounds="latitude_bounds")
        dataset.longitude.attrs.update(units="degrees_east", bounds="longitude_bounds")
        write_dataset(dataset, product / "argo_fixed_layer_temperature.nc")
        secondary_ds = xr.Dataset(
            {
                "source_temperature_reference_relative": (
                    tdims,
                    cube(secondary),
                    {"units": "K"},
                ),
                "source_temperature_prime": (
                    tdims,
                    cube(secondary_anomaly),
                    {"units": "K"},
                ),
                "source_temperature_climatology_reference_relative": (
                    ("calendar_month", *dims),
                    annual(secondary_clim),
                    {"units": "K"},
                ),
                "climatology_count": (
                    ("calendar_month", *dims),
                    annual(secondary_count).astype("i2"),
                ),
            },
            coords={k: v for k, v in coords.items() if k != "bounds"},
            attrs={
                **attrs,
                "observation_operator": "Single active-area-weighted representative H; same static common support",
            },
        )
        write_dataset(secondary_ds, product / "representative_H_sensitivity.nc")
        write_dataset(
            xr.Dataset(
                {
                    "source_temperature_prime": (tdims, cube(sa), {"units": "K"}),
                    "source_temperature_climatology_reference_relative": (
                        ("calendar_month", *dims),
                        annual(sc),
                        {"units": "K"},
                    ),
                    "climatology_count": (
                        ("calendar_month", *dims),
                        annual(scount).astype("i2"),
                    ),
                },
                coords={k: v for k, v in coords.items() if k != "bounds"},
                attrs={
                    **attrs,
                    "primary_reference_period": f"{months[sensitivity_reference][0]}/{months[sensitivity_reference][-1]}",
                },
            ),
            product / "climatology_2008_2018_sensitivity.nc",
        )
        report = diagnostics(
            months,
            lat,
            lon,
            geometry,
            common,
            primary,
            anomaly,
            secondary,
            secondary_anomaly,
            clim,
            secondary_clim,
            available_area,
            available_volume,
            surface,
        )
        report.update(
            calendar_month_residual_max_K=residual,
            sensitivity_calendar_month_residual_max_K=sensitivity_residual,
            reference_cancellation_max_error_K=identity_error,
            reference_identity_cells=int(identity_support.sum()),
            minimum_climatology_count=required,
            sensitivity_minimum_climatology_count=sensitivity_required,
            shallow_constant_extension_native_contributions=int(
                np.sum(H < depths[0, row])
            ),
            H_exceeds_coordinate_native_contributions=int(np.sum(H > depths[-1, row])),
            pressure_levels_dbar=raw.PRESSURE.values.tolist(),
            depth_range_m=[float(z.min()), float(z.max())],
            temperature_convention_blocker="Potential-temperature identity is not verified from supplied metadata. No salinity is required or acquired; published fields are explicitly reference-relative source temperature, not certified Theta prime.",
            elapsed_processing_seconds_before_figures=perf_counter() - started,
        )
        write_json(
            out / "geometry_verification.json",
            plain(
                {
                    k: v
                    for k, v in geometry.items()
                    if k in ["native", "original_active_area", "source_hashes"]
                }
            ),
        )
        write_json(out / "observational_diagnostics.json", plain(report))
        from ssta_model.analysis.argo_observations import figures

        figures(out, d, depths, geometry, dataset, secondary_ds, report)
    shutil.copyfile(root / CONFIG, out / "configuration.toml")
    write_json(
        out / "execution.json",
        {
            "base_commit": subprocess.check_output(
                ["git", "rev-parse", "HEAD"], cwd=root, text=True
            ).strip(),
            "configuration_sha256": checksum(root / CONFIG),
            "code_sha256": code_records(root),
            "versions": {
                k: importlib.metadata.version(k)
                for k in ["numpy", "xarray", "scipy", "netCDF4", "gsw", "matplotlib"]
            },
            "python": platform.python_version(),
            "total_processing_seconds": perf_counter() - started,
            "observational_only": True,
            "model_integrations": 0,
            "raw_inputs_modified": False,
        },
    )
    return {
        "product": PRODUCT,
        "reference_period": attrs["primary_reference_period"],
        "source_temperature_product_constructed": True,
        "verified_potential_temperature_product": False,
    }


def diagnostics(
    months,
    lat,
    lon,
    g,
    common,
    primary,
    anomaly,
    secondary,
    secondary_anomaly,
    clim,
    secondary_clim,
    available_area,
    available_volume,
    surface,
):
    area = g["total_area"]
    n = len(area)
    yy = np.repeat(lat, len(lon))
    scopes = {
        "modeled_extratropics": np.ones(n, bool),
        # Native +/-20-degree cells retain full footprints. Their edge strips
        # overlap target cells centred at +/-19.5, in the same hemisphere.
        "north": yy > 0,
        "south": yy < 0,
    }
    monthly = []
    for i, date in enumerate(months):
        monthly.append(
            {
                "month": str(date),
                **{
                    name: weighted_stats(anomaly[i], area, common & scope)
                    for name, scope in scopes.items()
                },
            }
        )
    coverage = {
        name: {
            "original_model_area_m2": g["original_active_area"]
            if name == "modeled_extratropics"
            else g["native"][name]["active_area_m2"],
            "model_overlap_with_Argo_grid_m2": float(area[scope].sum()),
            "static_complete_common_area_m2": float(area[scope & common].sum()),
            "minimum_monthly_supported_overlap_area_m2": float(
                available_area[:, scope].sum(axis=1).min()
            ),
            "maximum_monthly_supported_overlap_area_m2": float(
                available_area[:, scope].sum(axis=1).max()
            ),
            "minimum_monthly_supported_overlap_volume_m3": float(
                available_volume[:, scope].sum(axis=1).min()
            ),
            "missing_surface_area_m2_by_month": np.sum(
                np.where(surface[:, scope], 0, area[None, scope]), axis=1
            ).tolist(),
        }
        for name, scope in scopes.items()
    }
    regions = {}
    for name, mask in domains(lat, lon).items():
        if name not in [
            "North Atlantic",
            "North Pacific",
            "South Atlantic",
            "Southern Indian Ocean",
        ]:
            continue
        use = mask.ravel() & common
        if use.any():
            regions[name] = [
                float(np.average(v[use], weights=area[use])) for v in anomaly
            ]
    weights = np.broadcast_to(area, (len(months), n))
    use = np.broadcast_to(common, weights.shape)
    diff = primary - secondary
    adiff = anomaly - secondary_anomaly
    pvar = np.nanvar(anomaly[:, common], axis=0)
    svar = np.nanvar(secondary_anomaly[:, common], axis=0)
    sensitivity = {
        "reference_relative_temperature_RMS_K": float(
            np.sqrt(np.average(diff[use] ** 2, weights=weights[use]))
        ),
        "anomaly_RMS_K": float(
            np.sqrt(np.average(adiff[use] ** 2, weights=weights[use]))
        ),
        "climatology_reference_relative_RMS_K": float(
            np.sqrt(
                np.average(
                    (clim[:, common] - secondary_clim[:, common]) ** 2,
                    weights=np.broadcast_to(area[common], clim[:, common].shape),
                )
            )
        ),
        "area_mean_local_variance_primary_K2": float(
            np.average(pvar, weights=area[common])
        ),
        "area_mean_local_variance_secondary_K2": float(
            np.average(svar, weights=area[common])
        ),
        "area_mean_absolute_local_variance_difference_K2": float(
            np.average(abs(pvar - svar), weights=area[common])
        ),
        "maximum_local_anomaly_difference_K": float(np.max(abs(adiff[use]))),
        "recommendation": "Use native-H volume operator and unchanged full-record complete-overlap support for O02; representative-H results are a labelled sensitivity, never selected for model agreement.",
    }
    return {
        "coverage": coverage,
        "monthly": monthly,
        "regions": regions,
        "operator_sensitivity": sensitivity,
        "mapped_product_warning": "Finite mapped estimates are not proof of a local float observation; no profile-count/error variable exists in supplied file",
        "fixed_support_policy": "No partially supported native H is silently renormalised; entire footprint excluded from primary product if any active overlap fails at any historical month",
        "reference_period": f"{months[0]}/{months[-1]}",
    }


def verify(root):
    root = Path(root)
    out = root / DESTINATION
    before = json.loads((out / "preservation_before.json").read_text())
    verify_records(root, {k: v for k, v in before.items() if k != "pyproject.toml"})
    manifest = json.loads((out / "integrity.json").read_text())
    verify_records(root, manifest)
    with xr.open_dataset(root / PRODUCT / "argo_fixed_layer_temperature.nc") as d:
        active = d.common_support.values == 1
        assert d.source_temperature_prime.dtype == np.dtype("f8")
        values = d.source_temperature_prime.values
        assert (
            np.isfinite(values[:, active]).all() and np.isnan(values[:, ~active]).all()
        )
        for month in range(1, 13):
            np.testing.assert_allclose(
                values[d.time.dt.month.values == month][:, active].mean(axis=0),
                0,
                atol=1e-12,
            )
        weights = load_npz(out / "model_volume_weights.npz")
        np.testing.assert_allclose(
            np.asarray(weights.sum(axis=1)).ravel(),
            d.effective_layer_volume.values.ravel(),
            rtol=1e-14,
            atol=1,
        )
        assert d.attrs["potential_temperature_verified"] == 0
    return {
        "preserved_files_checked": len(before) - int("pyproject.toml" in before),
        "O01_integrity_files_checked": len(manifest),
        "reference_relative_source_temperature_verified": True,
        "potential_temperature_identity_verified": False,
    }
