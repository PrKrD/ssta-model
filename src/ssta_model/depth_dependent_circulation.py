"""V04-H quantitative conditional geostrophy; no production circulation or solver."""

import inspect
import tomllib
from time import perf_counter

import numpy as np
import xarray as xr

from ssta_model.analysis.geostrophic_shear import (
    complete_footprint,
    dynamic_height,
    relative_velocity,
)
from ssta_model.analysis.unreconstructed_response import common_geometry
from ssta_model.argo_observations import write_dataset
from ssta_model.atmospheric_forcing_characterization import read, save
from ssta_model.boundary_consistency import code_records
from ssta_model.data.prepare import checksum
from ssta_model.expanded_seasonal_forcing import snapshot

CONFIG = "configs/v04h_depth_dependent_circulation.toml"
DESTINATION = "runs/scientific_analysis/v04h_depth_dependent_circulation"
PRIOR = "runs/scientific_analysis/v04g2_transport_representativeness"
SOURCES = [
    CONFIG,
    "src/ssta_model/depth_dependent_circulation.py",
    "src/ssta_model/analysis/geostrophic_shear.py",
    "tests/test_geostrophic_shear.py",
    "experiments/assess_v04h_circulation.py",
]
T_SOURCE = "data/raw/RG_ArgoClim_Temperature_2019.nc"
S_SOURCE = "data/raw/RG_ArgoClim_Salinity_2019.nc"


def archive(root, phase):
    snapshot(
        root,
        root / DESTINATION / "execution_sources" / phase,
        list(code_records(root)) + SOURCES,
    )


def prepare(root):
    import gsw

    from ssta_model.historical_transport import verify_records

    out = root / DESTINATION
    if out.exists():
        raise FileExistsError("Preserve all V04-H attempts")
    parent = root / PRIOR
    receipt = read(parent / "completion_receipt.json")
    assert receipt["complete"] and not receipt["git_publication_requested_or_performed"]
    assert checksum(parent / "integrity.json") == receipt["final_integrity_sha256"]
    assert (
        checksum(parent / "final_readonly_verification.log")
        == receipt["final_readonly_log_sha256"]
    )
    verify_records(root, read(parent / "integrity.json"))
    for name in receipt["intended_working_tree_files"]:
        assert checksum(root / name) == read(parent / "integrity.json")[name]
    out.mkdir(parents=True)
    starting = {
        "G2_base_commit": receipt["base_commit"],
        "G2_unpublished_completion_seal_sha256": receipt["final_integrity_sha256"],
        "G2_completion_receipt_sha256": checksum(parent / "completion_receipt.json"),
        "exact_G2_version_archive": PRIOR + "/execution_sources/completion",
        "Git_publication_performed": False,
        "versioned_starting_point": "G2@sha256:" + receipt["final_integrity_sha256"],
    }
    save(out / "starting_point.json", starting)
    save(
        out / "preflight.json",
        {
            "configuration": tomllib.loads((root / CONFIG).read_text()),
            "starting_point": starting,
            "GSW_version": gsw.__version__,
            "GSW_api_signature": str(inspect.signature(gsw.geo_strf_dyn_height)),
            "official_method": "https://teos-10.org/pubs/gsw/html/gsw_geo_strf_dyn_height.html",
            "relative_reference_pressure_dbar": 2.5,
            "no_ocean_integrations": True,
            "no_publication_authorized": True,
        },
    )
    save(
        out / "prior_files.json",
        {
            str(p.relative_to(root)): checksum(p)
            for p in parent.rglob("*")
            if p.is_file() and p.name != ".DS_Store"
        },
    )
    archive(root, "preparation")
    return {"prepared": True, "versioned_start": starting["versioned_starting_point"]}


def geometry(root):
    from ssta_model.data.argo_fixed_layer import (
        aggregate_quadrature,
        pressure_depth,
        spherical_overlaps,
    )

    geom, cells, area, groups, W, R = common_geometry(root)
    path = (
        root
        / "data/processed/argo_fixed_layer/potential_temperature/argo_fixed_layer_potential_temperature.nc"
    )
    with xr.open_dataset(path) as d:
        lat = d.latitude.values
        lon = d.longitude.values
        volume = d.effective_layer_volume.values.ravel()[cells]
        H = volume / area
        interior = groups["fully_supported_interior"]
    with xr.open_dataset(root / T_SOURCE, decode_times=False) as d:
        p = d.PRESSURE.values.astype(float)
    with xr.open_dataset(
        root
        / "runs/scientific_analysis/o01_argo_fixed_layer_observations/native_overlap_geometry.nc"
    ) as d:
        selected = np.isin(d.argo_cell.values, cells)
        pieces = {
            k: d[k].values[selected]
            for k in [
                "argo_cell",
                "hemisphere",
                "native_flat_index",
                "overlap_area",
                "native_H",
            ]
        }
    row = np.searchsorted(cells, pieces["argo_cell"])
    pieces["row"] = row
    flatlat = np.repeat(lat, len(lon))
    flatlon = np.tile(lon, len(lat))
    depth = pressure_depth(p, flatlat[cells])
    weights = aggregate_quadrature(
        row, pieces["overlap_area"], pieces["native_H"], depth
    )
    np.testing.assert_allclose(weights.sum(0), 1, atol=2e-13, rtol=2e-13)
    needed = np.max(np.where(weights > 0, np.arange(len(p))[:, None] + 1, 0), axis=0)
    last = int(needed.max())
    p = p[:last]
    weights = weights[:last]
    depth = depth[:last]
    grid_need = np.zeros((len(lat), len(lon)), int)
    grid_need.ravel()[cells] = needed
    halo = grid_need.copy()
    halo = np.maximum(halo, np.roll(grid_need, 1, axis=1))
    halo = np.maximum(halo, np.roll(grid_need, -1, axis=1))
    halo[1:] = np.maximum(halo[1:], grid_need[:-1])
    halo[:-1] = np.maximum(halo[:-1], grid_need[1:])
    work = np.flatnonzero(halo.ravel() > 1)
    # Original higher-resolution reference values, integrated before aggregation.
    uv = np.full((len(row), 2), np.nan)
    ek = np.full_like(uv, np.nan)
    ocean = {}
    native_lat = {}
    full_native_area = np.zeros(len(lat) * len(lon))
    full_domain = np.zeros(len(flatlat), bool)
    with xr.open_dataset(
        root / "data/processed/mean_circulation_era5_1979_2025.nc"
    ) as old:
        for code, h in [(0, "north"), (1, "south")]:
            with xr.open_dataset(
                root / f"data/processed/cnes_cls22_candidate/supplied_{h}_native.nc"
            ) as d:
                use = pieces["hemisphere"] == code
                ids = pieces["native_flat_index"][use]
                np.testing.assert_allclose(
                    pieces["native_H"][use],
                    d.H.values.ravel()[ids],
                    atol=1e-12,
                    rtol=2e-12,
                )
                uv[use] = np.stack(
                    [d.u_geo.values.ravel()[ids], d.v_geo.values.ravel()[ids]], axis=1
                )
                base = old.sel(latitude=d.latitude, longitude=d.longitude)
                ek[use] = np.stack(
                    [base.M_x.values.ravel()[ids], base.M_y.values.ravel()[ids]], axis=1
                )
                ocean[code] = d.ocean.values.astype(bool)
                native_lat[code] = d.latitude.values
                overlap_rows, _, overlap_weights = spherical_overlaps(
                    d.latitude.values,
                    d.longitude.values,
                    d.area.values,
                    np.ones(d.area.shape, bool),
                    lat,
                    lon,
                )
                full_native_area += np.bincount(
                    overlap_rows,
                    weights=overlap_weights,
                    minlength=len(full_native_area),
                )
                lower = max(-90.0, float(d.latitude.values.min()) - 0.125)
                upper = min(90.0, float(d.latitude.values.max()) + 0.125)
                full_domain |= (flatlat - 0.5 >= lower) & (flatlat + 0.5 <= upper)
    a = pieces["overlap_area"]
    h = pieces["native_H"]
    known = np.isfinite(uv).all(1)
    knownA = np.bincount(row, weights=np.where(known, a, 0), minlength=len(cells))
    refok = np.isclose(knownA, area, rtol=2e-12, atol=1e-3)
    surface = np.stack(
        [
            np.bincount(
                row,
                weights=np.where(known, a * h * uv[:, axis], 0),
                minlength=len(cells),
            )
            / area
            for axis in range(2)
        ],
        axis=1,
    )
    surface[~refok] = np.nan
    ekok = np.isfinite(ek).all(1)
    ekA = np.bincount(row, weights=np.where(ekok, a, 0), minlength=len(cells))
    ekmean = np.stack(
        [
            np.bincount(
                row, weights=np.where(ekok, a * ek[:, axis], 0), minlength=len(cells)
            )
            / area
            for axis in range(2)
        ],
        axis=1,
    )
    ekmean[~np.isclose(ekA, area, rtol=2e-12, atol=1e-3)] = np.nan
    pieces["surface_uv"] = uv
    # Known original0.25degree surface-ocean path between hydrographic neighbours.
    east = np.zeros((len(lat), len(lon)), bool)
    north = np.zeros((len(lat) - 1, len(lon)), bool)
    for iy, phi in enumerate(lat):
        code = 0 if phi > 0 else 1
        y = int(round((native_lat[code][0] - phi) / 0.25))
        if y < 0 or y >= len(native_lat[code]):
            continue
        x = (np.round((lon % 360) / 0.25).astype(int)) % 1440
        east[iy] = np.all(ocean[code][y, (x[:, None] + np.arange(5)) % 1440], axis=1)
        if iy + 1 < len(lat) and np.sign(lat[iy + 1]) == np.sign(phi):
            yy = y - np.arange(5)
            if yy.min() >= 0 and yy.max() < len(native_lat[code]):
                north[iy] = np.all(ocean[code][yy[:, None], x[None, :]], axis=0)
    fullwet = complete_footprint(area, full_native_area[cells], full_domain[cells])
    return dict(
        cells=cells,
        area=area,
        volume=volume,
        H=H,
        groups=groups,
        lat=lat,
        lon=lon,
        footlat=flatlat[cells],
        footlon=flatlon[cells],
        pressure=p,
        depth=depth,
        weights=weights,
        needed=needed,
        work=work,
        required=halo.ravel()[work],
        worklat=flatlat[work],
        worklon=flatlon[work],
        pieces=pieces,
        surface_transport=surface,
        surface_equivalent_velocity=surface / H[:, None],
        reference_supported=refok,
        Ekman_transport=ekmean,
        north_wet=north,
        east_wet=east,
        fullwet=fullwet,
        interior=interior,
    )


def thermodynamics(t, sp, p, lon, lat, required, bathymetry, mapping):
    import gsw

    valid = (
        np.isfinite(t)
        & np.isfinite(sp)
        & (sp >= 0)
        & bathymetry
        & (p[:, None] <= mapping)
    )
    valid = np.logical_and.accumulate(valid, axis=0) & (
        np.arange(len(p))[:, None] < required[None]
    )
    SA = np.full_like(t, np.nan)
    CT = np.full_like(t, np.nan)
    pp = np.broadcast_to(p[:, None], t.shape)
    xx = np.broadcast_to(lon, t.shape)
    yy = np.broadcast_to(lat, t.shape)
    SA[valid] = gsw.SA_from_SP(sp[valid], pp[valid], xx[valid], yy[valid])
    CT[valid] = gsw.CT_from_t(SA[valid], t[valid], pp[valid])
    funnel = gsw.infunnel(SA[valid], CT[valid], pp[valid])
    return (
        SA,
        CT,
        {
            "negative_SP": int(np.sum(np.isfinite(sp) & (sp < 0))),
            "valid_converted_samples": int(valid.sum()),
            "outside_GSW_funnel": int(np.sum(~np.asarray(funnel, bool))),
            "temperature_clipped": False,
        },
    )


def monthly_velocity(t, sp, g, bath, mapping):
    SA, CT, counts = thermodynamics(
        t, sp, g["pressure"], g["worklon"], g["worklat"], g["required"], bath, mapping
    )
    psi = dynamic_height(SA, CT, g["pressure"], g["required"])
    grid = np.full((len(g["pressure"]), len(g["lat"]) * len(g["lon"])), np.nan)
    grid[:, g["work"]] = psi
    grid = grid.reshape(len(g["pressure"]), len(g["lat"]), len(g["lon"]))
    u, v = relative_velocity(grid, g["lat"], g["lon"], g["north_wet"], g["east_wet"])
    return np.stack(
        [
            u.reshape(len(g["pressure"]), -1)[:, g["cells"]],
            v.reshape(len(g["pressure"]), -1)[:, g["cells"]],
        ],
        axis=0,
    ), counts


def process(root):
    import resource

    import gsw

    from ssta_model.data.argo_fixed_layer import (
        apply_vertical,
        monthly_coordinates,
        normalise_source,
    )
    from ssta_model.data.argo_thermodynamics import aligned_historical_sources

    out = root / DESTINATION
    if (out / "relative_shear_diagnostics.nc").exists():
        raise FileExistsError("Preserve completed quantitative shear assessment")
    archive(root, "processing")
    started = perf_counter()
    g = geometry(root)
    p = g["pressure"]
    n = len(g["cells"])
    k = len(p)
    monthly = np.full((180, n, 2), np.nan)
    sums = np.zeros((2, k, n))
    squares = np.zeros_like(sums)
    counts = np.zeros_like(sums, dtype=int)
    quality = {"negative_SP": 0, "valid_converted_samples": 0, "outside_GSW_funnel": 0}
    with (
        xr.open_dataset(root / T_SOURCE, decode_times=False, cache=False) as rawt,
        xr.open_dataset(root / S_SOURCE, decode_times=False, cache=False) as raws,
    ):
        aligned_historical_sources(rawt, raws)
        t = normalise_source(rawt)
        s = raws.assign_coords(
            LONGITUDE=(raws.LONGITUDE.values.astype(float) + 180) % 360 - 180
        ).sortby(["LATITUDE", "LONGITUDE", "PRESSURE"])
        months, time, bounds = monthly_coordinates(rawt.TIME)

        def field(d, name, index=None):
            x = d[name].isel(PRESSURE=slice(0, k))
            if index is not None:
                x = x.isel(TIME=index)
            return (
                x.transpose("PRESSURE", "LATITUDE", "LONGITUDE")
                .values.astype(float)
                .reshape(k, -1)[:, g["work"]]
            )

        tm = field(t, "ARGO_TEMPERATURE_MEAN")
        sm = field(s, "ARGO_SALINITY_MEAN")
        bath = (field(t, "BATHYMETRY_MASK") == 1) & (field(s, "BATHYMETRY_MASK") == 1)
        limits = np.minimum(field(t, "MAPPING_MASK"), field(s, "MAPPING_MASK"))
        static, static_quality = monthly_velocity(tm, sm, g, bath, limits)
        for i, month in enumerate(months):
            absolute_t = tm + field(t, "ARGO_TEMPERATURE_ANOMALY", i)
            absolute_s = sm + field(s, "ARGO_SALINITY_ANOMALY", i)
            velocity, q = monthly_velocity(absolute_t, absolute_s, g, bath, limits)
            for key in quality:
                quality[key] += q[key]
            valid = np.isfinite(velocity)
            sums += np.where(valid, velocity, 0)
            squares += np.where(valid, velocity * velocity, 0)
            counts += valid
            for axis in range(2):
                monthly[i, :, axis] = apply_vertical(velocity[axis], g["weights"])
            if i % 12 == 0:
                print("V04-H monthly quantitative shear", str(month), flush=True)
    relative_support = np.isfinite(monthly).all(axis=(0, 2))
    support = relative_support & g["reference_supported"]
    mean = np.divide(sums, counts, out=np.full_like(sums, np.nan), where=counts == 180)
    variance = np.maximum(
        np.divide(
            squares, counts, out=np.full_like(squares, np.nan), where=counts == 180
        )
        - mean * mean,
        0,
    )
    correction = np.mean(monthly, axis=0)
    correction[~relative_support] = np.nan
    static_layer = np.stack(
        [apply_vertical(static[axis], g["weights"]) for axis in range(2)], axis=1
    )
    layer = g["surface_equivalent_velocity"] + correction
    surfaceM = g["surface_transport"]
    layerM = surfaceM + g["H"][:, None] * correction
    layer[~support] = np.nan
    surfaceM = np.where(support[:, None], surfaceM, np.nan)
    layerM[~support] = np.nan
    write_dataset(
        xr.Dataset(
            {
                "relative_velocity_mean": (("component", "pressure", "cell"), mean),
                "relative_velocity_std": (
                    ("component", "pressure", "cell"),
                    np.sqrt(variance),
                ),
                "relative_profile_month_count": (
                    ("component", "pressure", "cell"),
                    counts,
                ),
                "monthly_layer_relative_correction": (
                    ("time", "cell", "component"),
                    monthly,
                ),
                "mean_layer_relative_correction": (("cell", "component"), correction),
                "static_profile_layer_relative_correction": (
                    ("cell", "component"),
                    static_layer,
                ),
                "conditional_layer_velocity": (("cell", "component"), layer),
                "surface_transport_equivalent_velocity": (
                    ("cell", "component"),
                    np.where(
                        support[:, None], g["surface_equivalent_velocity"], np.nan
                    ),
                ),
                "surface_geostrophic_transport": (("cell", "component"), surfaceM),
                "conditional_layer_geostrophic_transport": (
                    ("cell", "component"),
                    layerM,
                ),
                "mean_Ekman_transport": (("cell", "component"), g["Ekman_transport"]),
                "relative_supported_all180": (("cell",), relative_support),
                "conditional_supported_all180": (("cell",), support),
                "full_wet_original_footprint": (("cell",), g["fullwet"]),
                "area": (("cell",), g["area"]),
                "volume": (("cell",), g["volume"]),
                "H_effective": (("cell",), g["H"]),
                "time_bounds": (("time", "bounds"), bounds),
            },
            coords={
                "time": time,
                "cell": g["cells"],
                "pressure": p,
                "component": ["east", "north"],
            },
            attrs={
                "velocity_units": "m s-1",
                "transport_units": "m2 s-1",
                "reference_pressure_dbar": 2.5,
                "reference_qualification": "Conditional anchoring of2.5dbar to CNES surface1993-2012 versus Argo2004-2018; NOT observed absolute circulation",
                "calculation_order": "Monthly nonlinear SA/CT/dynamic height; pressure-surface gradients and strict face collocation BEFORE native-H integration/aggregation",
                "upper_cap": "delta_u=0 and constant top theta between geometric surface and shallowest pressure2.5dbar",
                "hydro_support": "Additional conservative both-bathymetry-mask1/mapping-limit/contiguous/known-surface-ocean-link restrictions; not a revised O01 or production mask",
            },
        ),
        out / "relative_shear_diagnostics.nc",
    )
    save(
        out / "processing_verification.json",
        {
            "passed": True,
            "months": 180,
            "original_O02_footprints": n,
            "relative_supported_footprints": int(relative_support.sum()),
            "conditional_supported_footprints": int(support.sum()),
            "conditional_area_fraction": float(
                g["area"][support].sum() / g["area"].sum()
            ),
            "pressure_range_dbar": [float(p[0]), float(p[-1])],
            "source_halo_profiles": len(g["work"]),
            "quality": quality,
            "static_quality": static_quality,
            "GSW_version": gsw.__version__,
            "GSW_kwargs": {
                "p_ref": 2.5,
                "axis": 0,
                "max_dp": 1.0,
                "interp_method": "pchip",
            },
            "seconds": perf_counter() - started,
            "peak_rss_bytes": resource.getrusage(resource.RUSAGE_SELF).ru_maxrss,
            "velocity_fitted_scaled_or_promoted": False,
            "new_ocean_integrations": 0,
            "full_profile_archive_duplicated": False,
        },
    )
    return read(out / "processing_verification.json")


def vector_statistics(reference, candidate, area):
    from ssta_model.analysis.modern_circulation import quantiles

    a = area / area.sum()
    difference = candidate - reference
    x = np.linalg.norm(reference, axis=1)
    y = np.linalg.norm(candidate, axis=1)
    good = (x > 0) & (y > 0)
    cosine = np.sum(reference * candidate, axis=1) / np.where(good, x * y, np.nan)
    angle = np.degrees(np.arccos(np.clip(cosine, -1, 1)))
    cm = reference - a @ reference
    cn = candidate - a @ candidate
    denom = np.sqrt(
        np.sum(a * np.sum(cm * cm, axis=1)) * np.sum(a * np.sum(cn * cn, axis=1))
    )
    return {
        "signed_east_difference": float(a @ difference[:, 0]),
        "signed_north_difference": float(a @ difference[:, 1]),
        "east_RMS_difference": float(np.sqrt(a @ (difference[:, 0] ** 2))),
        "north_RMS_difference": float(np.sqrt(a @ (difference[:, 1] ** 2))),
        "vector_RMS_difference": float(np.sqrt(a @ np.sum(difference**2, axis=1))),
        "reference_vector_RMS": float(np.sqrt(a @ (x * x))),
        "candidate_vector_RMS": float(np.sqrt(a @ (y * y))),
        "RMS_speed_ratio": float(np.sqrt((a @ (y * y)) / (a @ (x * x))))
        if a @ (x * x) > 0
        else None,
        "mean_speed_ratio": float((a @ y) / (a @ x)) if a @ x > 0 else None,
        "cell_speed_ratio_p10_p50_p90": quantiles(
            y[good] / x[good], area[good], [0.1, 0.5, 0.9]
        )
        if good.any()
        else None,
        "mean_direction_difference_degrees": float(
            np.average(angle[good], weights=area[good])
        )
        if good.any()
        else None,
        "area_fraction_direction_reversal": float(
            np.average((cosine[good] < 0), weights=area[good])
        )
        if good.any()
        else None,
        "direction_valid_footprints": int(good.sum()),
        "centred_vector_correlation": float(np.sum(a * np.sum(cm * cn, axis=1)) / denom)
        if denom > 0
        else None,
        "footprints": len(area),
    }


def analyze(root):
    from ssta_model.analysis import variability as stat
    from ssta_model.analysis.modern_circulation import quantiles

    out = root / DESTINATION
    archive(root, "analysis")
    g = geometry(root)
    with xr.open_dataset(out / "relative_shear_diagnostics.nc") as d:
        support = d.conditional_supported_all180.values.astype(bool)
        relative = d.relative_supported_all180.values.astype(bool)
        surface = d.surface_transport_equivalent_velocity.values
        layer = d.conditional_layer_velocity.values
        ms = d.surface_geostrophic_transport.values
        ml = d.conditional_layer_geostrophic_transport.values
        monthly = d.monthly_layer_relative_correction.values
        delta = d.mean_layer_relative_correction.values
        static = d.static_profile_layer_relative_correction.values
    stats = {}
    coverage = {}
    temporal = {}
    sensitivity = {}
    speed = np.linalg.norm(surface, axis=1)
    q = quantiles(speed[support], g["area"][support], [0.25, 0.5, 0.75])
    labels = {**g["groups"]}
    for i, (lo, hi) in enumerate(zip([-np.inf, *q], [*q, np.inf])):
        labels[f"reference_speed_quartile_{i + 1}"] = (speed > lo) & (speed <= hi)
    for group, mask in labels.items():
        use = mask & support
        coverage[group] = {
            "original_footprints": int(mask.sum()),
            "relative_supported": int((mask & relative).sum()),
            "conditional_supported": int(use.sum()),
            "conditional_area_fraction": float(
                g["area"][use].sum() / g["area"][mask].sum()
            )
            if mask.any()
            else None,
        }
        if not use.any():
            continue
        stats[group] = {
            "velocity_m_s": vector_statistics(surface[use], layer[use], g["area"][use]),
            "geostrophic_transport_m2_s": vector_statistics(
                ms[use], ml[use], g["area"][use]
            ),
        }
        a = g["area"][use] / g["area"][use].sum()
        common = use & np.isfinite(static).all(1)
        diff = static[common] - delta[common]
        sensitivity[group] = {
            "common_footprints": int(common.sum()),
            "monthly_before_mean_minus_static_conversion_vector_RMS_m_s": float(
                np.sqrt(
                    np.average(np.sum(diff * diff, axis=1), weights=g["area"][common])
                )
            )
            if common.any()
            else None,
            "sign": "Stored vector difference is static-minus-monthly; RMS is sign invariant",
            "static_sensitivity_is_primary": False,
        }
        centred = monthly[:, use] - delta[use]
        temporal[group] = {
            "relative_layer_correction_vector_std_m_s": float(
                np.sqrt(np.sum(a * np.mean(np.sum(centred**2, axis=2), axis=0)))
            ),
            "regional_east_ACF_lags1_12": stat.acf(monthly[:, use, 0] @ a)[0][:, 0],
            "regional_north_ACF_lags1_12": stat.acf(monthly[:, use, 1] @ a)[0][:, 0],
            "five_year_mean_corrections": {
                str(i): np.mean(monthly[i : i + 60, use], axis=0).T @ a
                for i in [0, 60, 120]
            },
            "qualification": "Relative-to2.5dbar shear variability only; missing reference-velocity anomalies prevent interpretation as complete absolute-current variability",
        }
    selected, selection = select_heat_examples(g, support, speed)
    save(out / "circulation_statistics.json", stats)
    save(out / "diagnostic_coverage.json", coverage)
    save(out / "relative_temporal_statistics.json", temporal)
    save(out / "thermodynamic_mean_sensitivity.json", sensitivity)
    save(
        out / "heat_subset_selection.json",
        {
            "indices": selected,
            "selections": selection,
            "maximum_profiles": 24,
            "actual_profiles": len(selected),
            "qualification": "Deliberately bounded regime examples, not area-representative basin estimates or outcome-selected corrections",
        },
    )
    return {
        "complete": True,
        "conditional_footprints": int(support.sum()),
        "heat_subset_profiles": len(selected),
        "velocity_units": "m/s",
        "transport_units": "m2/s",
    }


def heat_covariance(root):
    import gsw

    from ssta_model.analysis.geostrophic_shear import integrate_product
    from ssta_model.data.argo_fixed_layer import (
        apply_vertical,
        monthly_coordinates,
        normalise_source,
        vertical_weights,
    )
    from ssta_model.data.argo_thermodynamics import aligned_historical_sources

    out = root / DESTINATION
    archive(root, "heat_covariance_geometry_recovery")
    g = geometry(root)
    selection = read(
        out
        / (
            "heat_subset_selection_geometry_corrected.json"
            if (out / "heat_subset_selection_geometry_corrected.json").exists()
            else "heat_subset_selection.json"
        )
    )
    indices = np.array(selection["indices"], int)
    if not len(indices):
        raise ValueError(
            "No qualified bounded heat subset; report insufficiency rather than force closure"
        )
    cells = g["cells"][indices]
    p = g["pressure"]
    k = len(p)
    ns = len(indices)
    with xr.open_dataset(out / "relative_shear_diagnostics.nc") as d:
        mean_velocity = d.relative_velocity_mean.values[:, :, indices]
    temperature = np.full((180, k, ns), np.nan)
    with (
        xr.open_dataset(root / T_SOURCE, decode_times=False, cache=False) as rt,
        xr.open_dataset(root / S_SOURCE, decode_times=False, cache=False) as rs,
    ):
        aligned_historical_sources(rt, rs)
        t = normalise_source(rt)
        s = rs.assign_coords(
            LONGITUDE=(rs.LONGITUDE.values.astype(float) + 180) % 360 - 180
        ).sortby(["LATITUDE", "LONGITUDE", "PRESSURE"])
        months, time, bounds = monthly_coordinates(rt.TIME)

        def field(d, name, i=None):
            x = d[name].isel(PRESSURE=slice(0, k))
            if i is not None:
                x = x.isel(TIME=i)
            return (
                x.transpose("PRESSURE", "LATITUDE", "LONGITUDE")
                .values.astype(float)
                .reshape(k, -1)[:, cells]
            )

        tm = field(t, "ARGO_TEMPERATURE_MEAN")
        sm = field(s, "ARGO_SALINITY_MEAN")
        bath = (field(t, "BATHYMETRY_MASK") == 1) & (field(s, "BATHYMETRY_MASK") == 1)
        mapping = np.minimum(field(t, "MAPPING_MASK"), field(s, "MAPPING_MASK"))
        pp = np.broadcast_to(p[:, None], (k, ns))
        lon = np.broadcast_to(g["footlon"][indices], (k, ns))
        lat = np.broadcast_to(g["footlat"][indices], (k, ns))
        for i in range(180):
            absolute_t = tm + field(t, "ARGO_TEMPERATURE_ANOMALY", i)
            SP = sm + field(s, "ARGO_SALINITY_ANOMALY", i)
            good = (
                np.isfinite(absolute_t)
                & np.isfinite(SP)
                & (SP >= 0)
                & bath
                & (pp <= mapping)
            )
            good = np.logical_and.accumulate(good, axis=0)
            SA = gsw.SA_from_SP(SP[good], pp[good], lon[good], lat[good])
            temperature[i][good] = gsw.pt0_from_t(SA, absolute_t[good], pp[good])
    climate = np.array(
        [np.mean(temperature[months.astype(int) % 12 == m], axis=0) for m in range(12)]
    )
    anomaly = temperature - climate[months.astype(int) % 12]
    flux = np.full((3, 180, ns, 2), np.nan)
    layer_temperature = np.empty((180, ns))
    mean_layer_velocity = np.empty((ns, 2))
    for site, index in enumerate(indices):
        use = g["pieces"]["row"] == index
        A = g["pieces"]["overlap_area"][use]
        H = g["pieces"]["native_H"][use]
        reference = g["pieces"]["surface_uv"][use]
        z = g["depth"][:, index]
        w = vertical_weights(np.broadcast_to(z[:, None], (k, len(H))), H)
        theta = anomaly[:, :, site]
        native_theta = np.array(
            [apply_vertical(np.broadcast_to(x[:, None], (k, len(H))), w) for x in theta]
        )
        layer_temperature[:, site] = native_theta @ (A * H) / g["volume"][index]
        for axis in range(2):
            relative = mean_velocity[axis, :, site]
            native_correction = apply_vertical(
                np.broadcast_to(relative[:, None], (k, len(H))), w
            )
            conditional = reference[:, axis] + native_correction
            mean_layer_velocity[site, axis] = (
                np.sum(A * H * conditional) / g["volume"][index]
            )
            first = native_theta @ (A * H * reference[:, axis]) / g["area"][index]
            second = native_theta @ (A * H * conditional) / g["area"][index]
            third = first.copy()
            for j in range(len(H)):
                integral = integrate_product(
                    z, np.broadcast_to(relative, (180, k)), theta, np.asarray(H[j])
                )
                third += A[j] * integral / g["area"][index]
            flux[0, :, site, axis] = first
            flux[1, :, site, axis] = second
            flux[2, :, site, axis] = third
    with xr.open_dataset(
        root
        / "data/processed/argo_fixed_layer/potential_temperature/argo_fixed_layer_potential_temperature.nc"
    ) as d:
        expected = d.theta_prime_candidate.values.reshape(180, -1)[:, cells]
    maxerror = float(abs(layer_temperature - expected).max())
    np.testing.assert_allclose(layer_temperature, expected, atol=2e-11, rtol=2e-12)
    stats = []
    for site, index in enumerate(indices):
        first, second, third = flux[:, :, site]
        records = {
            "cell": int(cells[site]),
            "index": int(index),
            "latitude": float(g["footlat"][index]),
            "longitude": float(g["footlon"][index]),
            "H_effective_m": float(g["H"][index]),
        }
        for label, value in [
            ("surface_proxy", first),
            ("layer_mean", second),
            ("profile_product", third),
            ("surface_to_layer_difference", second - first),
            ("vertical_covariance_difference", third - second),
        ]:
            records[label] = {
                "east_signed_mean_K_m2_s": float(value[:, 0].mean()),
                "north_signed_mean_K_m2_s": float(value[:, 1].mean()),
                "vector_RMS_K_m2_s": float(
                    np.sqrt(np.mean(np.sum(value * value, axis=1)))
                ),
                "vector_RMS_W_m": float(
                    1025 * 3990 * np.sqrt(np.mean(np.sum(value * value, axis=1)))
                ),
            }
        stats.append(records)
    write_dataset(
        xr.Dataset(
            {
                "geostrophic_anomaly_transport": (
                    ("formulation", "time", "site", "component"),
                    flux,
                ),
                "potential_temperature_anomaly": (
                    ("time", "pressure", "site"),
                    anomaly,
                ),
                "fixed_mean_relative_velocity": (
                    ("component", "pressure", "site"),
                    mean_velocity,
                ),
                "layer_temperature_anomaly": (("time", "site"), layer_temperature),
                "fixed_mean_layer_velocity": (
                    ("site", "component"),
                    mean_layer_velocity,
                ),
                "cell": (("site",), cells),
                "H_effective": (("site",), g["H"][indices]),
            },
            coords={
                "formulation": [
                    "native_H_surface_proxy",
                    "native_H_layer_mean",
                    "native_H_profile_product",
                ],
                "time": time,
                "pressure": p,
                "site": np.arange(ns),
                "component": ["east", "north"],
            },
            attrs={
                "transport_units": "K m2 s-1; multiply by original rho*cp for W/m width",
                "velocity_policy": "Full-record conditional MEAN velocity held fixed through time; monthly shear anomalies never enter this heat contrast",
                "temperature_reference": "Potential temperature at0dbar; original2004-2018 calendar means",
                "aggregation": "Native column products integrated to each original H before area aggregation; difference3-2 isolates within-column vertical covariance, not product-of-footprint-means covariance",
                "interpretation": "Local horizontal transport vectors, not their divergence or local heating tendencies",
            },
        ),
        out / "vertical_heat_transport_covariance.nc",
    )
    save(
        out / "heat_covariance_statistics.json",
        {
            "sites": stats,
            "profiles": ns,
            "samples": 180,
            "original_O01T_layer_anomaly_max_difference_K": maxerror,
            "fixed_velocity_through_time": True,
            "no_velocity_anomaly_transport_included": True,
            "no_local_temperature_tendency_inferred": True,
        },
    )
    return {
        "complete": True,
        "sites": ns,
        "months": 180,
        "O01T_anomaly_reproduction_error_K": maxerror,
    }


def divergence(root):
    from ssta_model.analysis.geostrophic_shear import conservative_divergence

    out = root / DESTINATION
    archive(root, "divergence_geometry_recovery")
    g = geometry(root)
    with xr.open_dataset(out / "relative_shear_diagnostics.nc") as d:
        supported = (
            d.conditional_supported_all180.values.astype(bool)
            & g["fullwet"]
            & np.isfinite(d.mean_Ekman_transport.values).all(1)
        )
        surface = d.surface_geostrophic_transport.values + d.mean_Ekman_transport.values
        layer = (
            d.conditional_layer_geostrophic_transport.values
            + d.mean_Ekman_transport.values
        )
    shape = (len(g["lat"]), len(g["lon"]))
    fullarea = np.full(np.prod(shape), np.nan)
    fullarea[g["cells"]] = g["area"]
    fullarea = fullarea.reshape(shape)
    fields = {}
    identities = {}
    for name, transport in [("surface_proxy", surface), ("conditional_layer", layer)]:
        full = np.full((np.prod(shape), 2), np.nan)
        full[g["cells"][supported]] = transport[supported]
        D, div, error = conservative_divergence(
            full.reshape(*shape, 2), g["lat"], g["lon"], fullarea
        )
        fields[name + "_D_m3_s"] = D.ravel()[g["cells"]]
        fields[name + "_S_u_m_s"] = -div.ravel()[g["cells"]]
        fields[name + "_lambda_s_inv"] = (
            np.maximum(fields[name + "_D_m3_s"], 0) / g["volume"]
        )
        identities[name] = error
    common = np.isfinite(fields["surface_proxy_D_m3_s"]) & np.isfinite(
        fields["conditional_layer_D_m3_s"]
    )
    statistics = {}
    for group, mask in g["groups"].items():
        u = mask & common
        if not u.any():
            continue
        a = g["area"][u] / g["area"][u].sum()
        delta = (
            fields["conditional_layer_S_u_m_s"][u] - fields["surface_proxy_S_u_m_s"][u]
        )
        statistics[group] = {
            "footprints": int(u.sum()),
            "original_group_area_fraction": float(
                g["area"][u].sum() / g["area"][mask].sum()
            ),
            "signed_S_u_difference_m_s": float(a @ delta),
            "RMS_S_u_difference_m_s": float(np.sqrt(a @ (delta * delta))),
            "surface_S_u_RMS_m_s": float(
                np.sqrt(a @ (fields["surface_proxy_S_u_m_s"][u] ** 2))
            ),
            "layer_S_u_RMS_m_s": float(
                np.sqrt(a @ (fields["conditional_layer_S_u_m_s"][u] ** 2))
            ),
            "surface_net_upward_Sv_on_this_support": float(
                np.maximum(fields["surface_proxy_D_m3_s"][u], 0).sum() / 1.0e6
            ),
            "layer_net_upward_Sv_on_this_support": float(
                np.maximum(fields["conditional_layer_D_m3_s"][u], 0).sum() / 1.0e6
            ),
        }
    write_dataset(
        xr.Dataset(
            {k: (("cell",), v) for k, v in fields.items()}
            | {"diagnostic_support": (("cell",), common)},
            coords={"cell": g["cells"]},
            attrs={
                "operator": "One-degree full-wet/common-neighbour shared-face diagnostic only; NOT original E3 face operator",
                "area_radius_m": 6371229.0,
                "face_radius_m": 6371000.0,
                "Ekman": "Same original depth-integrated area aggregate added once to both geostrophic alternatives",
                "unknown_edges": "Missing, never filled as no-flux walls; global totals are restricted-support diagnostics, not global ventilation",
                "sign": "S_u=-div(M_geo+meanV_Ek), downward-positive; paired upward=max(D,0)",
            },
        ),
        out / "footprint_divergence_authoritative_geometry.nc",
    )
    save(
        out / "paired_exchange_implications_geometry_corrected.json",
        {
            "statistics": statistics,
            "face_ledger_relative_error": identities,
            "footprints": int(common.sum()),
            "production_operator_replaced": False,
            "absolute_exchange_independently_validated": False,
            "qualification": "Resolution/support/reference-dependent volume-divergence comparison. No heat-flux divergence/local temperature tendency inferred; any later candidate must change horizontal faces and paired exchange consistently.",
        },
    )
    return {
        "complete": True,
        "diagnostic_footprints": int(common.sum()),
        "face_ledger_error": identities,
    }


def select_heat_examples(g, support, speed):
    selected = []
    selection = []
    for basin in [
        "North Atlantic",
        "North Pacific",
        "South Atlantic",
        "Southern Indian Ocean",
    ]:
        for hbin in ["H_lt50", "H_50_150", "H_ge150"]:
            use = (
                g["groups"][basin]
                & g["groups"][hbin]
                & support
                & g["fullwet"]
                & g["interior"]
            )
            ids = np.flatnonzero(use)
            if not len(ids):
                continue
            order = ids[np.argsort(speed[ids])]
            cumulative = np.cumsum(g["area"][order])
            mid = order[np.searchsorted(cumulative, 0.5 * cumulative[-1])]
            top = ids[np.argmax(speed[ids])]
            for index, reason in [
                (int(mid), "area_median_reference_speed"),
                (int(top), "maximum_reference_speed"),
            ]:
                if index not in selected:
                    selected.append(index)
                selection.append(
                    {
                        "index": index,
                        "cell": int(g["cells"][index]),
                        "basin": basin,
                        "H_bin": hbin,
                        "selection": reason,
                        "latitude": float(g["footlat"][index]),
                        "longitude": float(g["footlon"][index]),
                        "H_effective_m": float(g["H"][index]),
                        "selection_independent_of_shear_or_heat_covariance": True,
                    }
                )
    return selected, selection


def correct_geometry_support(root):
    out = root / DESTINATION
    archive(root, "geometry_support_correction")
    g = geometry(root)
    earlier = read(out / "authoritative_full_wet_geometry.json")
    np.testing.assert_array_equal(g["fullwet"], earlier["full_wet_mask"])
    with xr.open_dataset(out / "relative_shear_diagnostics.nc") as d:
        supported = d.conditional_supported_all180.values.astype(bool)
        speed = np.linalg.norm(d.surface_transport_equivalent_velocity.values, axis=1)
        original = d.full_wet_original_footprint.values
    selected, selection = select_heat_examples(g, supported, speed)
    save(
        out / "heat_subset_selection_geometry_corrected.json",
        {
            "indices": selected,
            "selections": selection,
            "maximum_profiles": 24,
            "actual_profiles": len(selected),
            "qualification": "Same prescribed reference-only selection, authoritative original-area full-wet mask; original zero-selection record preserved",
        },
    )
    write_dataset(
        xr.Dataset(
            {"full_wet_authoritative_original_geometry": (("cell",), g["fullwet"])},
            coords={"cell": g["cells"]},
            attrs={
                "supersedes": "Only the full_wet_original_footprint metadata flag in relative_shear_diagnostics.nc; no velocity/transport/profile value changes",
                "method": "Original authoritative native areas and spherical_overlaps, including complete source-domain rectangle; same2e-12/1e-3 numerical equality tolerances",
                "not_production_mask": 1,
            },
        ),
        out / "geometry_support_corrected.nc",
    )
    save(
        out / "geometry_support_correction.json",
        {
            "original_full_wet_count": int(np.sum(original)),
            "corrected_full_wet_count": int(g["fullwet"].sum()),
            "heat_profiles": len(selected),
            "reason": "Analytic nominal1degree area is not byte/numerically identical to the authoritative source-cell areas. Use original area-scaled overlaps, not a relaxed tolerance.",
            "velocity_transport_diagnostic_sha256_unchanged": checksum(
                out / "relative_shear_diagnostics.nc"
            ),
            "original_circulation_statistics_sha256_unchanged": checksum(
                out / "circulation_statistics.json"
            ),
            "old_zero_support_records_preserved": True,
            "canonical_corrected_support": "geometry_support_corrected.nc",
            "no_monthly_shear_recalculation": True,
        },
    )
    return {
        "corrected_full_wet": int(g["fullwet"].sum()),
        "heat_profiles": len(selected),
    }


def verify_physical_diagnostics(root):
    from ssta_model.analysis.geostrophic_shear import integrate_product
    from ssta_model.data.argo_fixed_layer import apply_vertical, vertical_weights

    out = root / DESTINATION
    archive(root, "physical_diagnostic_verification")
    g = geometry(root)
    with xr.open_dataset(out / "relative_shear_diagnostics.nc") as d:
        relative = d.relative_supported_all180.values.astype(bool)
        supported = d.conditional_supported_all180.values.astype(bool)
        mean = d.relative_velocity_mean.values
        correction = d.mean_layer_relative_correction.values
        storedM = d.conditional_layer_geostrophic_transport.values
        surfaceM = d.surface_geostrophic_transport.values
        ref = mean[:, 0, relative]
        np.testing.assert_allclose(ref, 0, atol=0, rtol=0)
        calc = np.stack(
            [apply_vertical(mean[axis], g["weights"]) for axis in range(2)], axis=1
        )
        error = float(abs(calc[relative] - correction[relative]).max())
        np.testing.assert_allclose(
            calc[relative], correction[relative], atol=2e-12, rtol=2e-12
        )
        np.testing.assert_allclose(
            storedM[supported],
            surfaceM[supported] + g["H"][supported, None] * correction[supported],
            atol=2e-11,
            rtol=2e-12,
        )
    with xr.open_dataset(out / "vertical_heat_transport_covariance.nc") as d:
        cells = d.cell.values
        theta = d.potential_temperature_anomaly.values
        velocity = d.fixed_mean_relative_velocity.values
        flux = d.geostrophic_anomaly_transport.values
        stored_layer_velocity = d.fixed_mean_layer_velocity.values
    maximum = 0.0
    for site, cell in enumerate(cells):
        index = int(np.searchsorted(g["cells"], cell))
        use = g["pieces"]["row"] == index
        A = g["pieces"]["overlap_area"][use]
        H = g["pieces"]["native_H"][use]
        z = g["depth"][:, index]
        w = vertical_weights(np.broadcast_to(z[:, None], (len(z), len(H))), H)
        native_theta = np.array(
            [
                apply_vertical(np.broadcast_to(x[:, None], w.shape), w)
                for x in theta[:, :, site]
            ]
        )
        for axis in range(2):
            profile = velocity[axis, :, site]
            bar = apply_vertical(np.broadcast_to(profile[:, None], w.shape), w)
            independent = np.zeros(180)
            for j in range(len(H)):
                a = np.broadcast_to(profile - bar[j], (180, len(z)))
                b = theta[:, :, site] - native_theta[:, j, None]
                independent += (
                    A[j]
                    * integrate_product(z, a, b, np.asarray(H[j]))
                    / g["area"][index]
                )
            actual = flux[2, :, site, axis] - flux[1, :, site, axis]
            maximum = max(maximum, float(abs(independent - actual).max()))
            np.testing.assert_allclose(independent, actual, atol=1e-10, rtol=2e-11)
        with xr.open_dataset(out / "relative_shear_diagnostics.nc") as d:
            np.testing.assert_allclose(
                stored_layer_velocity[site],
                d.conditional_layer_velocity.values[index],
                atol=2e-12,
                rtol=2e-12,
            )
    correction_record = read(out / "geometry_support_correction.json")
    assert (
        checksum(out / "relative_shear_diagnostics.nc")
        == correction_record["velocity_transport_diagnostic_sha256_unchanged"]
    )
    assert (
        checksum(out / "circulation_statistics.json")
        == correction_record["original_circulation_statistics_sha256_unchanged"]
    )
    save(
        out / "physical_diagnostics_verification.json",
        {
            "passed": True,
            "reference_velocity_exact_zero": True,
            "mean_of_monthly_H_integration_vs_H_integral_of_mean_max_error_m_s": error,
            "independent_centered_vertical_covariance_flux_max_error_K_m2_s": maximum,
            "original_O01T_anomaly_max_error_K": read(
                out / "heat_covariance_statistics.json"
            )["original_O01T_layer_anomaly_max_difference_K"],
            "monthly_shear_and_original_vector_statistics_unchanged": True,
            "original_geometry_and_reference_pressure_retained": True,
            "no_ocean_integrations": True,
        },
    )
    return read(out / "physical_diagnostics_verification.json")


def final_document_versions(root):
    from ssta_model.transport_representativeness import (
        final_document_versions as previous,
    )

    result = previous(root)
    seal = read(root / PRIOR / "integrity.json")
    for path, row in result.items():
        archived = PRIOR + "/execution_sources/completion/" + path
        assert checksum(root / archived) == seal[path]
        row["authorized_predecessors"].append(
            {"archive": archived, "sha256": seal[path]}
        )
        row["current_sha256"] = checksum(root / path)
        row["authorization"] = (
            "Explicit V04-H maintained-document updates; exact Git predecessors plus fixed sealed unpublished G2 completion archive only; no scientific-path exemption"
        )
    return result


def verify_documents(root, records, versions):
    import hashlib
    import subprocess

    allowed = final_document_versions(root)
    for path, expected in records.items():
        actual = checksum(root / path)
        if actual == expected:
            continue
        if path not in allowed or versions[path]["current_sha256"] != actual:
            raise ValueError("Protected input changed: " + path)
        matches = [
            x
            for x in allowed[path]["authorized_predecessors"]
            if x["sha256"] == expected
        ]
        if not matches:
            raise ValueError("Unknown document version: " + path)
        row = matches[0]
        if "archive" in row:
            assert row["archive"] == PRIOR + "/execution_sources/completion/" + path
            raw = (root / row["archive"]).read_bytes()
        else:
            raw = subprocess.check_output(
                ["git", "show", row["revision"] + ":" + path], cwd=root
            )
        assert hashlib.sha256(raw).hexdigest() == expected


def verify(root):
    import subprocess

    from ssta_model.historical_transport import verify_records

    out = root / DESTINATION
    versions = read(out / "authorized_document_versions_final.json")
    F = "runs/scientific_analysis/v04f_f72_historical_forcing"
    G = "runs/scientific_analysis/v04g_observed_heat_budget"
    checked = {}
    for path in [
        F + "/preservation_before.json",
        F + "/integrity.json",
        G + "/integrity.json",
        PRIOR + "/integrity.json",
    ]:
        records = read(root / path)
        verify_documents(root, records, versions)
        checked[path] = len(records)
    for folder in [G, PRIOR, DESTINATION]:
        verify_records(root, read(root / folder / "prior_files.json"))
    for folder, files in [
        (G, ["source_inputs.json"]),
        (
            "runs/scientific_analysis/v04e_atmospheric_representation",
            ["forcing_inputs.json", "external_inputs.json"],
        ),
    ]:
        for file in files:
            verify_records(root, read(root / folder / file))
    verify_records(
        root, read(root / PRIOR / "hydrography_capability.json")["source_fingerprints"]
    )
    verify_records(root, read(out / "integrity.json"))
    for file in (out / "execution_sources").glob("*/manifest.json"):
        verify_records(file.parent, read(file))
    physical = read(out / "physical_diagnostics_verification.json")
    assert physical["passed"] and read(out / "processing_verification.json")["passed"]
    correction = read(out / "geometry_support_correction.json")
    assert (
        checksum(out / "relative_shear_diagnostics.nc")
        == correction["velocity_transport_diagnostic_sha256_unchanged"]
    )
    assert (
        checksum(out / "circulation_statistics.json")
        == correction["original_circulation_statistics_sha256_unchanged"]
    )
    ledger = read(out / "paired_exchange_implications_geometry_corrected.json")
    assert max(ledger["face_ledger_relative_error"].values()) < 1e-12
    assert ledger["footprints"] == 17401
    prior = read(root / F / "preflight.json")
    other = root.parent / "globetest"
    assert (
        subprocess.check_output(
            ["git", "rev-parse", "HEAD"], cwd=other, text=True
        ).strip()
        == prior["sibling_head"]
    )
    assert (
        subprocess.check_output(["git", "status", "--short"], cwd=other, text=True)
        == prior["sibling_status"]
    )
    assert checksum(other / ".gitignore") == prior["sibling_ignore_sha256"]
    assert (
        subprocess.check_output(
            ["git", "rev-parse", "HEAD"], cwd=root, text=True
        ).strip()
        == read(out / "starting_point.json")["G2_base_commit"]
    )
    return {
        "verified": True,
        "inherited_manifests": checked,
        "new_sealed_records": len(read(out / "integrity.json")),
        "G2_and_all_prior_phase_files_unchanged": True,
        "globetest_unchanged": True,
        "physical_diagnostics_verified": True,
        "exact_historical_document_versions_verified": True,
        "new_integrations": 0,
        "publication_performed": False,
    }


def figures(root):
    import matplotlib

    matplotlib.use("Agg")
    import matplotlib.pyplot as plt

    out = root / DESTINATION
    archive(root, "figures")
    dest = out / "figures"
    dest.mkdir(exist_ok=False)
    g = geometry(root)
    with xr.open_dataset(out / "relative_shear_diagnostics.nc") as d:
        support = d.conditional_supported_all180.values.astype(bool)
        delta = d.mean_layer_relative_correction.values
        surface = d.surface_transport_equivalent_velocity.values
        layer = d.conditional_layer_velocity.values
        mean = d.relative_velocity_mean.values
        variability = d.relative_velocity_std.values
    sites = read(out / "heat_subset_selection_geometry_corrected.json")["selections"]

    def render(fig, name):
        fig.tight_layout()
        for ext in ["png", "pdf"]:
            fig.savefig(dest / (name + "." + ext), dpi=150)
        plt.close(fig)

    def map_values(ax, values, label, signed=False):
        use = np.isfinite(values) & support
        limit = np.nanquantile(abs(values[use]), 0.98)
        scatter = ax.scatter(
            g["footlon"][use],
            g["footlat"][use],
            c=values[use],
            s=2,
            cmap="coolwarm" if signed else "viridis",
            vmin=-limit if signed else 0,
            vmax=limit,
            rasterized=True,
        )
        ax.set(
            xlim=(-180, 180),
            ylim=(-80, 80),
            xlabel="Longitude",
            ylabel="Latitude",
            title=label,
        )
        ax.set_facecolor(".92")
        fig.colorbar(scatter, ax=ax, shrink=0.8, extend="both" if signed else "max")

    fig, axes = plt.subplots(2, 3, figsize=(15, 8))
    map_values(
        axes[0, 0],
        delta[:, 0] * 1000,
        "Mean relative layer correction east (mm/s)",
        True,
    )
    map_values(
        axes[0, 1],
        delta[:, 1] * 1000,
        "Mean relative layer correction north (mm/s)",
        True,
    )
    map_values(
        axes[0, 2], np.linalg.norm(delta, axis=1) * 1000, "Vector correction (mm/s)"
    )
    # Reference-selected deep/current examples; no outcome-dependent profile search.
    chosen = [
        r
        for r in sites
        if r["H_bin"] == "H_ge150" and r["selection"] == "maximum_reference_speed"
    ]
    colors = plt.get_cmap("tab10").colors
    for k, row in enumerate(chosen):
        i = row["index"]
        use = g["depth"][:, i] <= g["H"][i]
        for axis in [0, 1]:
            ax = axes[1, axis]
            ax.plot(
                mean[axis, use, i] * 1000,
                g["depth"][use, i],
                color=colors[k],
                label=f"{row['basin']} {row['latitude']:.1f},{row['longitude']:.1f}",
            )
            ax.fill_betweenx(
                g["depth"][use, i],
                (mean[axis, use, i] - variability[axis, use, i]) * 1000,
                (mean[axis, use, i] + variability[axis, use, i]) * 1000,
                color=colors[k],
                alpha=0.12,
            )
    for axis in [0, 1]:
        axes[1, axis].invert_yaxis()
        axes[1, axis].set(
            xlabel="Relative velocity (mm/s)",
            ylabel="Depth (m)",
            title=[
                "East profiles, monthly shear ±1 std",
                "North profiles, monthly shear ±1 std",
            ][axis],
        )
    axes[1, 2].axis("off")
    axes[1, 2].legend(*axes[1, 0].get_legend_handles_labels(), loc="center", fontsize=8)
    fig.suptitle(
        "V04-H | Relative to 2.5 dbar; not absolute-current variability", y=1.02
    )
    render(fig, "figure_1_relative_shear")
    fig, axes = plt.subplots(2, 2, figsize=(12, 8))
    map_values(
        axes[0, 0],
        (np.linalg.norm(layer, axis=1) / np.linalg.norm(surface, axis=1) - 1) * 100,
        "Conditional speed change (%)",
        True,
    )
    map_values(
        axes[0, 1],
        np.linalg.norm(delta * g["H"][:, None], axis=1),
        "Geostrophic transport difference (m²/s)",
    )
    axes[1, 0].hexbin(
        np.linalg.norm(surface[support], axis=1),
        np.linalg.norm(layer[support], axis=1),
        gridsize=80,
        bins="log",
        mincnt=1,
    )
    axes[1, 0].plot([0, 0.7], [0, 0.7], color=".5", lw=1)
    axes[1, 0].set(
        xlabel="Surface-equivalent speed (m/s)",
        ylabel="Conditional layer speed (m/s)",
        title="Identical supported footprint vectors",
    )
    stats = read(out / "circulation_statistics.json")
    names = ["H_lt50", "H_50_150", "H_ge150"]
    axes[1, 1].bar(
        names,
        [
            stats[n]["geostrophic_transport_m2_s"]["vector_RMS_difference"]
            for n in names
        ],
    )
    axes[1, 1].set(
        ylabel="Vector RMS transport difference (m²/s)",
        title="Original effective-H groups; original area weights",
    )
    fig.suptitle(
        "V04-H | Conditional CNES reference; not independently validated absolute velocity",
        y=1.02,
    )
    render(fig, "figure_2_layer_transport")
    fig, axes = plt.subplots(2, 2, figsize=(12, 8))
    heat = read(out / "heat_covariance_statistics.json")["sites"]
    x = np.arange(len(heat))
    axes[0, 0].bar(
        x, [r["surface_to_layer_difference"]["vector_RMS_W_m"] / 1e6 for r in heat]
    )
    axes[0, 0].set(
        title="Surface-to-layer flux difference",
        ylabel="RMS MW/m",
        xlabel="Reference-selected example (not area representative)",
    )
    axes[0, 1].bar(
        x, [r["vertical_covariance_difference"]["vector_RMS_W_m"] / 1e6 for r in heat]
    )
    axes[0, 1].set(
        title="Within-column vertical covariance",
        ylabel="RMS MW/m",
        xlabel="Same 24 examples; fixed mean velocity",
    )
    with xr.open_dataset(out / "footprint_divergence_authoritative_geometry.nc") as d:
        ds = (d.conditional_layer_S_u_m_s - d.surface_proxy_S_u_m_s).values
    map_values(axes[1, 0], ds * 1e6, "Downward-positive ΔS_u (µm/s)", True)
    exchange = read(out / "paired_exchange_implications_geometry_corrected.json")[
        "statistics"
    ]
    q = np.arange(3)
    axes[1, 1].bar(
        q - 0.18,
        [exchange[n]["surface_net_upward_Sv_on_this_support"] for n in names],
        width=0.36,
        label="Surface proxy",
    )
    axes[1, 1].bar(
        q + 0.18,
        [exchange[n]["layer_net_upward_Sv_on_this_support"] for n in names],
        width=0.36,
        label="Conditional layer",
    )
    axes[1, 1].set(
        xticks=q,
        xticklabels=names,
        ylabel="Upward Sv, restricted footprint support",
        title="Diagnostic shared faces; NOT production E3",
    )
    axes[1, 1].legend()
    fig.suptitle(
        "V04-H | Heat-transport vectors are not local heating; paired geometry remains essential",
        y=1.02,
    )
    render(fig, "figure_3_covariance_exchange")
    return {"figure_families": 3}


def geographical_examples(root):
    """Descriptive current-system boxes, not fitted masks or new physical regimes."""
    out = root / DESTINATION
    archive(root, "geographical_examples")
    g = geometry(root)
    lat, lon = g["footlat"], g["footlon"]
    boxes = {
        "Gulf Stream and extension": [30, 45, -80, -40],
        "Kuroshio and extension": [30, 45, 130, 180],
        "Brazil Malvinas confluence": [-50, -30, -65, -35],
        "Agulhas and return": [-50, -30, 10, 60],
        "Southern Ocean frontal belt": [-60, -40, -180, 180],
    }
    with xr.open_dataset(out / "relative_shear_diagnostics.nc") as d:
        support = d.conditional_supported_all180.values.astype(bool)
        surface = d.surface_transport_equivalent_velocity.values
        layer = d.conditional_layer_velocity.values
        ms = d.surface_geostrophic_transport.values
        ml = d.conditional_layer_geostrophic_transport.values
    result = {}
    for name, (south, north, west, east) in boxes.items():
        mask = (lat >= south) & (lat <= north) & (lon >= west) & (lon <= east)
        for suffix, restriction in [
            ("", np.ones_like(mask)),
            (" H>=150m", g["H"] >= 150),
        ]:
            use = mask & restriction & support
            target = mask & restriction
            if not use.any():
                continue
            result[name + suffix] = {
                "box_latlon_bounds": [south, north, west, east],
                "supported_original_area_fraction": float(
                    g["area"][use].sum() / g["area"][target].sum()
                ),
                "velocity_m_s": vector_statistics(
                    surface[use], layer[use], g["area"][use]
                ),
                "transport_m2_s": vector_statistics(ms[use], ml[use], g["area"][use]),
            }
    save(
        out / "geographical_examples.json",
        {
            "qualification": "Descriptive geographic boxes, selected by named current systems, not hydrographic front detection; smoothed1degree hydrography and reference/support limitations apply",
            "regions": result,
        },
    )
    return result
