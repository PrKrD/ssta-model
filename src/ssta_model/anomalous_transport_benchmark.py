"""V04-I2 controlled regional snapshot benchmark; no time-stepper or acquisition."""

import numpy as np
import xarray as xr

from ssta_model.analysis.observed_heat_budget import lift_operator, strict_apply
from ssta_model.analysis.unreconstructed_response import common_geometry
from ssta_model.anomalous_geostrophic_transport import OUT as IROOT
from ssta_model.anomalous_geostrophic_transport import faces, paired
from ssta_model.argo_observations import write_dataset
from ssta_model.atmospheric_forcing_characterization import read, save
from ssta_model.coeval_surface_reference import MONTHLY, sample_bilinear
from ssta_model.coeval_surface_reference import OUT as H2
from ssta_model.data.circulation_selection import supplied_faces
from ssta_model.data.prepare import checksum
from ssta_model.depth_dependent_circulation import geometry

OUT = "runs/scientific_analysis/v04i2_anomalous_transport_representativeness"


def reproduce(root):
    """Independent physical vector reproduction, not reuse of I tendency values."""
    out = root / OUT
    g = geometry(root)
    with xr.open_dataset(root / H2 / "monthly_circulation_diagnostics.nc") as h:
        cells = h.cell.values
        time = h.time.values
        surface = h.calendar_month_anomaly_surface.values
        layer = h.calendar_month_anomaly_layer.values
        lat = h.latitude.values
    # Independently re-aggregate the actual monthly source with native A*H weights.
    from scipy.sparse import coo_matrix

    pieces = g["pieces"]
    ids = np.searchsorted(g["cells"], cells)
    selected = np.isin(pieces["row"], ids)
    rows = np.searchsorted(ids, pieces["row"][selected])
    ni = pieces["native_flat_index"][selected]
    with xr.open_dataset(
        root / "data/processed/cnes_cls22_candidate/supplied_north_native.nc"
    ) as n:
        iy, ix = np.unravel_index(ni, n.H.shape)
        y = n.latitude.values[iy]
        x = (n.longitude.values[ix] + 180) % 360 - 180
    weights = coo_matrix(
        (
            pieces["overlap_area"][selected]
            * pieces["native_H"][selected]
            / g["volume"][ids][rows],
            (rows, np.arange(len(rows))),
        ),
        shape=(len(cells), len(rows)),
    ).tocsr()
    independent = np.empty((180, len(cells), 2))
    with xr.open_dataset(root / MONTHLY) as source:
        for t in range(180):
            for axis, v in enumerate(["ugos", "vgos"]):
                values = sample_bilinear(
                    source[v].isel(time=t).values,
                    source.latitude.values,
                    source.longitude.values,
                    y,
                    x,
                )
                if not np.isfinite(values).all():
                    raise ValueError("H2 matched contributor support changed")
                independent[t, :, axis] = weights @ values
    climate = independent.reshape(15, 12, len(cells), 2).mean(0)
    independent -= climate[np.arange(180) % 12]
    np.testing.assert_allclose(independent, surface, atol=2e-15, rtol=2e-12)
    with xr.open_dataset(root / H2 / "monthly_circulation_diagnostics.nc") as h:
        layer = independent + h.calendar_month_anomaly_shear.values
    with xr.open_dataset(
        root
        / "data/processed/argo_fixed_layer/potential_temperature/argo_fixed_layer_potential_temperature.nc"
    ) as d:
        original_latitude = d.latitude.values
        mean = d.theta_candidate.mean("time").values
        ys, xs = np.unravel_index(cells, mean.shape)
        east = (mean[ys, xs + 1] - mean[ys, xs - 1]) / (
            6371000 * np.cos(np.deg2rad(lat)) * np.deg2rad(2)
        )
        north = (mean[ys + 1, xs] - mean[ys - 1, xs]) / (6371000 * np.deg2rad(2))
    high_precision_components = -layer * np.stack([east, north], 1) * 86400
    # Match the original coordinate-array precision for strict reproduction; retain
    # the independent float64-distance result separately as a numerical sensitivity.
    legacy_dx = 2 * 6371000 * np.deg2rad(1) * np.cos(np.deg2rad(original_latitude[ys]))
    east = (mean[ys, xs + 1] - mean[ys, xs - 1]) / legacy_dx
    components = -layer * np.stack([east, north], 1) * 86400
    with xr.open_dataset(root / IROOT / "tendency_diagnostics.nc") as d:
        np.testing.assert_array_equal(cells, d.cell)
        error = float(abs(components.sum(2) - d.geo_layer_vector.values).max())
        np.testing.assert_allclose(
            components.sum(2), d.geo_layer_vector, atol=2e-14, rtol=2e-12
        )
        H = d.H.values
        area = d.area.values
        grad = d.layer_gradient.values
        proxy = d.model_SST_proxy_gradient.values
        corrected = d.variable_H_corrected_gradient.values
    speed = np.linalg.norm(layer, axis=2)
    magnitude = np.linalg.norm(grad, axis=1)
    denom = speed * magnitude
    dot = np.sum(layer * grad, axis=2)
    cosine = np.divide(dot, denom, out=np.full_like(dot, np.nan), where=denom > 0)
    local = np.mean(components.sum(2) ** 2, axis=0)
    u = np.sqrt(np.mean(speed**2, axis=0))
    a = area / area.sum()

    def corr(x, y):
        x = x - a @ x
        y = y - a @ y
        return float(a @ (x * y) / np.sqrt((a @ (x * x)) * (a @ (y * y))))

    diagnostics = {
        "independent_max_tendency_error_K_day": error,
        "float64_spherical_metric_sensitivity_max_K_day": float(
            abs(high_precision_components - components).max()
        ),
        "precision_qualification": "Original Argo coordinate arrays use float32 trigonometric metrics; strict reproduction matches them, independent float64 metric difference retained, no original result changed",
        "velocity_units": "m/s",
        "gradient_units": "K/m",
        "seconds_per_day": 86400,
        "coriolis": "No new geostrophic inversion; DUACS east/north supplied conventions retained",
        "velocity_magnitude_quantiles_m_s": np.quantile(
            speed, [0, 0.1, 0.5, 0.9, 0.99, 1]
        ),
        "gradient_magnitude_quantiles_K_per_100km": np.quantile(
            magnitude * 1e5, [0, 0.1, 0.5, 0.9, 0.99, 1]
        ),
        "actual_alignment_cosine_quantiles": np.nanquantile(
            cosine, [0, 0.1, 0.5, 0.9, 0.99, 1]
        ),
        "area_weighted_correlations_local_heating_variance": {
            "current_RMS": corr(local, u),
            "gradient_magnitude": corr(local, magnitude),
            "mean_squared_alignment": corr(local, np.nanmean(cosine**2, axis=0)),
        },
        "no_extremes_removed": True,
        "H2_cells": len(cells),
        "original_H_weighting": "Retained monthly transport-equivalent H2 velocities; native A*H before footprint aggregation",
    }
    write_dataset(
        xr.Dataset(
            {
                "float64_metric_signed_components": (
                    ("time", "cell", "component"),
                    high_precision_components,
                ),
                "independent_signed_components": (
                    ("time", "cell", "component"),
                    components,
                ),
                "velocity_magnitude": (("time", "cell"), speed),
                "current_gradient_cosine": (("time", "cell"), cosine),
                "gradient_B": (("cell", "component"), grad),
                "gradient_A": (("cell", "component"), proxy),
                "gradient_D": (("cell", "component"), corrected),
                "H": (("cell",), H),
                "area": (("cell",), area),
            },
            coords={
                "time": time,
                "cell": cells,
                "component": ["east", "north"],
            },
            attrs={
                "tendency_units": "K/day",
                "gradient_units": "K/m",
                "definition": "Independent centred spherical differences from absolute O01T mean, exact same cell/month alignment",
            },
        ),
        out / "independent_scale_diagnostics.nc",
    )
    save(out / "independent_scale_verification.json", diagnostics)
    return diagnostics


def direct_gradients(root):
    """Monthly nonlinear pt0 conversion on selected profiles and cardinal halo only."""
    import gsw

    from ssta_model.data.argo_fixed_layer import apply_vertical, normalise_source

    out = root / OUT
    g = geometry(root)
    with xr.open_dataset(root / IROOT / "tendency_diagnostics.nc") as d:
        cells = d.cell.values
        H = d.H.values
        area = d.area.values
        B = d.layer_gradient.values
        A = d.model_SST_proxy_gradient.values
        D = d.variable_H_corrected_gradient.values
    with xr.open_dataset(root / H2 / "monthly_circulation_diagnostics.nc") as d:
        speed = np.linalg.norm(d.CNES_surface_equivalent.values, axis=1)
        velocity = d.calendar_month_anomaly_surface.values
        time = d.time.values
    # Independent of directly evaluated C: median and strongest B-gradient representative per H/current stratum.
    q = np.quantile(speed, [0.25, 0.5, 0.75])
    selected = []
    for lo, hi in [(50, 150), (150, np.inf)]:
        for left, right in zip([-np.inf, *q], [*q, np.inf]):
            ids = np.flatnonzero(
                (H >= lo) & (H < hi) & (speed > left) & (speed <= right)
            )
            if not len(ids):
                continue
            order = ids[np.argsort(np.linalg.norm(B[ids], axis=1))]
            for i in [int(order[len(order) // 2]), int(order[-1])]:
                if i not in selected:
                    selected.append(i)
    selected = np.array(selected)
    target = cells[selected]
    ny = len(g["lat"])
    nx = len(g["lon"])
    neighbours = np.stack([target, target - 1, target + 1, target - nx, target + nx], 1)
    points = np.unique(neighbours)
    iy, ix = np.unravel_index(points, (ny, nx))
    p = g["pressure"]
    k = len(p)
    means = np.zeros((k, len(points)))
    counts = np.zeros((k, len(points)), int)
    with (
        xr.open_dataset(
            root / "data/raw/RG_ArgoClim_Temperature_2019.nc",
            decode_times=False,
            cache=False,
        ) as rt,
        xr.open_dataset(
            root / "data/raw/RG_ArgoClim_Salinity_2019.nc",
            decode_times=False,
            cache=False,
        ) as rs,
    ):
        t = normalise_source(rt)
        from ssta_model.data.argo_thermodynamics import aligned_historical_sources

        aligned_historical_sources(rt, rs)
        s = rs.assign_coords(
            LONGITUDE=(rs.LONGITUDE.values.astype(float) + 180) % 360 - 180
        ).sortby(["LATITUDE", "LONGITUDE", "PRESSURE"])

        def extract(ds, name, i=None):
            x = ds[name].isel(
                PRESSURE=slice(0, k),
                LATITUDE=xr.DataArray(iy, dims="profile"),
                LONGITUDE=xr.DataArray(ix, dims="profile"),
            )
            if i is not None:
                x = x.isel(TIME=i)
            return x.transpose("PRESSURE", "profile").values.astype(float)

        tm = extract(t, "ARGO_TEMPERATURE_MEAN")
        sm = extract(s, "ARGO_SALINITY_MEAN")
        bath = (extract(t, "BATHYMETRY_MASK") == 1) & (
            extract(s, "BATHYMETRY_MASK") == 1
        )

        # Original mapping limits are pressure-dependent; require both source masks at every level.
        def mapping(ds):
            return extract(ds, "MAPPING_MASK")

        support = bath & (p[:, None] <= np.minimum(mapping(t), mapping(s)))
        pp = np.broadcast_to(p[:, None], tm.shape)
        yy = np.broadcast_to(g["lat"][iy], tm.shape)
        xx = np.broadcast_to(g["lon"][ix], tm.shape)
        for month in range(180):
            temp = tm + extract(t, "ARGO_TEMPERATURE_ANOMALY", month)
            sp = sm + extract(s, "ARGO_SALINITY_ANOMALY", month)
            valid = np.logical_and.accumulate(
                support & np.isfinite(temp) & np.isfinite(sp) & (sp >= 0), axis=0
            )
            theta = np.full_like(temp, np.nan)
            SA = gsw.SA_from_SP(sp[valid], pp[valid], xx[valid], yy[valid])
            theta[valid] = gsw.pt0_from_t(SA, temp[valid], pp[valid])
            means += np.where(valid, theta, 0)
            counts += valid
    means = np.where(counts == 180, means / 180, np.nan)
    index = np.searchsorted(points, neighbours)
    profile_gradient = common_level_gradient(
        means[:, index[:, 1]],
        means[:, index[:, 2]],
        means[:, index[:, 3]],
        means[:, index[:, 4]],
        g["footlat"][np.searchsorted(g["cells"], target)],
    )
    gx, gy = profile_gradient[:, :, 0], profile_gradient[:, :, 1]
    rows = np.searchsorted(g["cells"], target)
    C = np.stack(
        [
            apply_vertical(gx, g["weights"][:, rows]),
            apply_vertical(gy, g["weights"][:, rows]),
        ],
        1,
    )
    valid = np.isfinite(C).all(1)
    statistics = {}
    for label, grad in [
        ("A_SST_proxy", A[selected]),
        ("B_layer_gradient", B[selected]),
        ("C_common_pressure_integral", C),
        ("D_effective_H_correction", D[selected]),
    ]:
        forcing = -np.sum(velocity[:, selected] * grad, axis=2) * 86400
        aa = area[selected][valid]
        aa = aa / aa.sum()
        statistics[label] = {
            "examples": int(valid.sum()),
            "signed_mean_gradient_components_K_m": aa @ grad[valid],
            "gradient_vector_RMS_K_m": float(
                np.sqrt(aa @ np.sum(grad[valid] ** 2, axis=1))
            ),
            "surface_uniform_velocity_heating_RMS_K_day": float(
                np.sqrt(aa @ np.mean(forcing[:, valid] ** 2, axis=0))
            ),
            "C_difference_vector_RMS_K_m": float(
                np.sqrt(aa @ np.sum((grad[valid] - C[valid]) ** 2, axis=1))
            ),
            "C_tendency_difference_RMS_K_day": float(
                np.sqrt(
                    aa
                    @ np.mean(
                        (
                            forcing[:, valid]
                            + np.sum(velocity[:, selected[valid]] * C[valid], axis=2)
                            * 86400
                        )
                        ** 2,
                        axis=0,
                    )
                )
            ),
        }
    write_dataset(
        xr.Dataset(
            {
                "A": (("cell", "component"), A[selected]),
                "B": (("cell", "component"), B[selected]),
                "C": (("cell", "component"), C),
                "D": (("cell", "component"), D[selected]),
                "H": (("cell",), H[selected]),
                "direct_supported": (("cell",), valid),
                "surface_velocity_anomaly": (
                    ("time", "cell", "component"),
                    velocity[:, selected],
                ),
                "mean_potential_temperature_profiles": (("pressure", "profile"), means),
                "complete_month_counts": (("pressure", "profile"), counts),
            },
            coords={
                "cell": target,
                "component": ["east", "north"],
                "time": time,
                "pressure": p,
                "profile": points,
            },
            attrs={
                "method": "Monthly reconstructed absolute T/SP -> SA/pt0 before averaging; common pressure spherical horizontal differences BEFORE original contributing native-H integration",
                "qualification": "Pressure-surface approximation to depth-surface gradients; bounded selected examples, not population area estimates or exact3D velocity*gradient",
                "upper_cap": "Constant shallowest theta gradient to2.5dbar depth; no lower extrapolation",
            },
        ),
        out / "direct_background_gradients.nc",
    )
    save(
        out / "direct_gradient_statistics.json",
        {
            "statistics": statistics,
            "selected_examples": len(selected),
            "profiles_with_halo": len(points),
            "selection": "Median and strongest original B-gradient per effective-H/current-speed stratum, not C/outcome selected",
            "raw_hydrography_global_recomputed": False,
            "GSW_version": gsw.__version__,
        },
    )
    return statistics


def native_paired(grid, field, base, order):
    """Instantaneous established MC traces or same donor traces; strict dependency masking."""
    from ssta_model.analysis.transport_tendencies import face_validity

    packed = field.ravel()[grid.active]
    finite = np.isfinite(packed)
    safe = np.where(finite, packed, 0)
    outside = np.where(grid.has_left, grid.native_right, grid.native_left)[grid.open]
    boundary = field.ravel()[outside]
    okboundary = np.isfinite(boundary)
    valid = finite & np.isfinite(base.ravel()[grid.active])
    face_ok = face_validity(grid, finite, okboundary)
    if order == 2:
        q = grid.reconstructed_faces(safe, (np.where(okboundary, boundary, 0),))
    else:
        q = safe[grid.donor].copy()
        q[grid.open] = np.where(
            grid.outward >= 0, safe[grid.open_cell], np.where(okboundary, boundary, 0)
        )
    valid[grid.left[grid.has_left & ~face_ok]] = False
    valid[grid.right[grid.has_right & ~face_ok]] = False
    volume_error = abs(grid.divergence.sum() - grid.outward.sum()) / max(
        float(abs(grid.divergence).sum()), float(abs(grid.outward).sum()), 1.0
    )
    if volume_error > 1e-12:
        raise ValueError("Native open-domain volume ledger fails")
    n = len(packed)
    horizontal = np.bincount(
        grid.left_cell, weights=grid.left_flux * q[grid.left_edge], minlength=n
    ) + np.bincount(
        grid.right_cell, weights=grid.right_flux * q[grid.right_edge], minlength=n
    )
    div = grid.divergence * safe
    up = np.maximum(grid.divergence, 0)
    down = np.maximum(-grid.divergence, 0)
    baseval = base.ravel()[grid.active]
    exchange = up * (baseval - safe)
    total = (horizontal + div + exchange) / grid.volume * 86400
    conservative = (horizontal + up * baseval - down * safe) / grid.volume * 86400
    np.testing.assert_allclose(
        total[valid], conservative[valid], atol=2e-12, rtol=2e-11
    )
    lv = grid.has_left & valid[grid.left_safe]
    rv = grid.has_right & valid[grid.right_safe]
    boundary_heat = np.sum(grid.flux * q * (lv.astype(int) - rv.astype(int)))
    vertical = np.sum((up * baseval - down * safe)[valid])
    actual = np.sum(total[valid] * grid.volume[valid] / 86400)
    scale = max(
        float(np.sum(abs(total[valid] * grid.volume[valid] / 86400))),
        float(abs(boundary_heat)),
        float(abs(vertical)),
        1.0,
    )
    if abs(actual - (-boundary_heat + vertical)) / scale > 1e-12:
        raise ValueError("Native restricted heat ledger fails")
    result = (
        np.stack([horizontal, div, exchange, horizontal + div + exchange])
        / grid.volume
        * 86400
    )
    result[:, ~valid] = np.nan
    return result


def benchmark(root):
    from ssta_model.analysis.transport_tendencies import independent_interior
    from ssta_model.physics.masked_advection import MaskedMUSCL

    out = root / OUT
    geom, allcells, _, _, W, Robs = common_geometry(root)
    P, complete, _ = lift_operator(W, geom["area"] * geom["depth"])
    with xr.open_dataset(root / IROOT / "tendency_diagnostics.nc") as d:
        cells = d.cell.values
        edges = np.searchsorted(cells, d.edge_cells.values)
        Ffoot = d.reference_face_flux.values
        area = d.area.values
        H = d.H.values
        V = area * H
    ids = np.searchsorted(allcells, cells)
    projection = Robs[ids, :101520].tocsr()
    assert Robs[ids, 101520:].nnz == 0
    with xr.open_dataset(
        root
        / "data/processed/argo_fixed_layer/potential_temperature/argo_fixed_layer_potential_temperature.nc"
    ) as d:
        mean = d.theta_candidate.mean("time").values.ravel()[allcells]
    with xr.open_dataset(
        root
        / "runs/scientific_analysis/v04a_subsurface_anomaly_diagnosis/subsurface_anomalies.nc"
    ) as d:
        base = d.base_area_climatology.mean("calendar_month").values
    nativeT = (P @ mean)[:101520]
    nativeBase = (P @ base)[:101520]
    nativeT[~complete[:101520]] = np.nan
    nativeBase[~complete[:101520]] = np.nan
    footT = strict_apply(projection, nativeT[None])[0]
    footBase = strict_apply(projection, nativeBase[None])[0]
    (
        carea,
        ch,
        originalcore,
        meanE,
        meanS,
        labels,
        endpoint,
        anomalyE,
        anomalyS,
        indices,
    ) = regional_transport(root)
    finite = np.isfinite(anomalyE).all(0) & np.isfinite(anomalyS).all(0)
    north = np.r_[
        np.zeros((1, finite.shape[1]), bool), np.isfinite(anomalyS).all(0)[:-1]
    ]
    core = originalcore & finite & np.roll(np.isfinite(anomalyE).all(0), 1, 1) & north
    ref = MaskedMUSCL(
        carea * ch, core, meanE, meanS, connectivity=supplied_faces(root, "north")
    )
    interior = independent_interior(ref)
    nativeValid = np.zeros(101520, bool)
    nativeValid[ref.active] = interior
    knownVolume = np.asarray(projection @ nativeValid.astype(float)).ravel()
    nativefoot = np.isclose(knownVolume, 1, rtol=2e-12, atol=2e-12)
    nativeT = nativeT.reshape(ch.shape)
    nativeBase = nativeBase.reshape(ch.shape)
    with xr.open_dataset(root / H2 / "monthly_circulation_diagnostics.nc") as d:
        surf = d.calendar_month_anomaly_surface.values[indices]
    # Existing footprint anomaly representation: identical surface-only choice, original H weighting.
    with xr.open_dataset(root / IROOT / "tendency_diagnostics.nc") as d:
        edgeids = d.edge_cells.values
    g = geometry(root)
    shape = (len(g["lat"]), len(g["lon"]))
    y, x = np.unravel_index(edgeids[:, 0], shape)
    axes = np.where(edgeids[:, 1] - edgeids[:, 0] == 1, 0, 1)
    lengths = (
        6371000
        * np.deg2rad(1)
        * np.where(axes == 0, 1, np.cos(np.deg2rad(g["lat"][y] + 0.5)))
    )
    fp = faces(surf * H[None, :, None], edges, axes, lengths)
    with xr.open_dataset(root / IROOT / "physical_exchange_support.nc") as d:
        footcore = d.paired_core.values.astype(bool)
    records = {}
    native_result = {}
    foot_result = {}
    supports = {}
    lifted_result = {}
    tracer_roundtrip = {}
    maxswitch = 0
    for case, folder in [
        ("B0", "v04b_prescribed_subsurface"),
        ("D0", "v04d_unreconstructed_atmospheric_forcing"),
    ]:
        native_result[case] = np.full((2, 2, 60, len(cells), 4), np.nan)
        foot_result[case] = np.full((2, 60, len(cells), 4), np.nan)
        lifted_result[case] = np.full((60, len(cells), 4), np.nan)
        tracer_roundtrip[case] = []
        for t, label in enumerate(labels):
            path = (
                root
                / f"runs/scientific_analysis/{folder}/{case}/north/{label}/states.nc"
            )
            with xr.open_dataset(path) as d:
                assert d.time.values[-1] == endpoint[t]
                state = d.temperature_anomaly.values[-1]
            records[str(path.relative_to(root))] = checksum(path)
            projected = strict_apply(projection, state.reshape(1, -1))[0]
            full_observation = strict_apply(Robs[:, :101520], state.reshape(1, -1))
            lifted = strict_apply(P[:101520], full_observation)[0]
            lifted[~complete[:101520]] = np.nan
            tracer_roundtrip[case].append(
                strict_apply(projection, lifted[None])[0] - projected
            )
            total = MaskedMUSCL(
                carea * ch,
                core,
                meanE + anomalyE[t],
                meanS + anomalyS[t],
                connectivity=ref.connectivity,
            )
            assert np.array_equal(total.active, ref.active)
            maxswitch += int(
                np.sum(np.sign(total.divergence) != np.sign(ref.divergence))
            )
            lost_field = nativeT + lifted.reshape(ch.shape)
            lost_delta = native_paired(
                total, lost_field, nativeBase, 2
            ) - native_paired(ref, lost_field, nativeBase, 2)
            lost_full = np.full((4, 101520), np.nan)
            lost_full[:, ref.active] = lost_delta
            lifted_result[case][t] = strict_apply(projection, lost_full).T
            for k, anom in enumerate([np.zeros_like(state), state]):
                field = nativeT + anom
                for order in [2, 1]:
                    a = native_paired(total, field, nativeBase, order)
                    b = native_paired(ref, field, nativeBase, order)
                    delta = a - b
                    full = np.full((4, 101520), np.nan)
                    full[:, ref.active] = delta
                    mapped = strict_apply(projection, full).T
                    native_result[case][2 - order, k, t] = mapped
                pfield = footT + (np.zeros(len(cells)) if k == 0 else projected)
                pa = paired(Ffoot + fp[t], edges, pfield, footBase, V)
                pb = paired(Ffoot, edges, pfield, footBase, V)
                vals = np.stack(
                    [
                        pa[n][0] - pb[n][0]
                        for n in ["horizontal", "divergence", "exchange", "total"]
                    ],
                    1,
                )
                vals[~footcore] = np.nan
                foot_result[case][k, t] = vals
        supports[case] = (
            nativefoot
            & footcore
            & np.isfinite(native_result[case]).all((0, 1, 2, 4))
            & np.isfinite(foot_result[case]).all((0, 1, 3))
        )
    common = supports["B0"] & supports["D0"]
    common &= np.isfinite(lifted_result["B0"]).all((0, 2)) & np.isfinite(
        lifted_result["D0"]
    ).all((0, 2))
    from ssta_model.physics.masked_advection import neighbours

    all_donor_safe = core.copy()
    for _ in range(2):
        all_donor_safe &= np.logical_and.reduce(neighbours(all_donor_safe))
    safe_fraction = np.asarray(
        projection @ all_donor_safe.ravel().astype(float)
    ).ravel()
    if np.any(common & ~np.isclose(safe_fraction, 1, rtol=2e-12, atol=2e-12)):
        raise ValueError("Insufficient native halo for changed MUSCL donor directions")
    if not common.any():
        raise ValueError("No exact complete native/footprint paired snapshot support")
    fields = {
        "N1_lifted_anomaly": (
            ("case", "snapshot", "cell", "part"),
            np.stack([lifted_result[c] for c in ["B0", "D0"]]),
        ),
        "anomaly_temperature_roundtrip_loss": (
            ("case", "snapshot", "cell"),
            np.array([tracer_roundtrip[c] for c in ["B0", "D0"]]),
        ),
        "N": (
            ("case", "reconstruction", "state", "snapshot", "cell", "part"),
            np.stack([native_result[c] for c in ["B0", "D0"]]),
        ),
        "P1": (
            ("case", "state", "snapshot", "cell", "part"),
            np.stack([foot_result[c] for c in ["B0", "D0"]]),
        ),
        "common_support": (("cell",), common),
        "native_interrior_complete_footprints": (("cell",), nativefoot),
        "footprint_base_background": (("cell",), footBase),
        "footprint_layer_background": (("cell",), footT),
        "H": (("cell",), H),
        "area": (("cell",), area),
        "monthly_label": (("snapshot",), labels.astype("datetime64[ns]")),
        "actual_endpoint_time": (("snapshot",), endpoint),
    }
    write_dataset(
        xr.Dataset(
            fields,
            coords={
                "case": ["B0", "D0"],
                "reconstruction": ["MUSCL", "donor"],
                "state": ["background", "background_plus_saved_anomaly"],
                "snapshot": np.arange(60),
                "cell": cells,
                "part": [
                    "horizontal_flux",
                    "divergence_correction",
                    "vertical_relaxation",
                    "total",
                ],
            },
            attrs={
                "units": "K/day",
                "native": "Actual E3 solver0.5degree grid; native DUACS/H faces prepared on original0.25degree and conservatively summed to E3outerfaces",
                "base": "Same physically referenced V04A base background lifted to E3 and projected; zero incoming anomaly for both saved zero-incoming B0/D0 cases, not zero absolute base",
                "reference": "Original E3 actual mean faces including unchanged mean Ekman; footprint existing Imean, no newmean anchor",
                "timing": "Saved model endpoint snapshots with contemporaneous DUACS month means, approximate pairing not integrated budget",
                "unknown_support": "No anomalous transport zero outside rectangle; complete face support and original MUSCL independent-interior/dependency masks; allnativeO02contributions required",
                "conservative_native_to_footprint_face_aggregation": "Not feasible exactly: E3 face locations offset from Argo rectangle faces; no newcutcellgeometry invented",
            },
        ),
        out / "snapshot_benchmark.nc",
    )
    save(out / "snapshot_source_fingerprints.json", records)
    save(
        out / "snapshot_support.json",
        {
            "H2_start_cells": len(cells),
            "native_core_cells": int(core.sum()),
            "native_independent_interior_complete_footprints": int(nativefoot.sum()),
            "common_operator_cells": int(common.sum()),
            "common_original_H2_area_fraction": float(area[common].sum() / area.sum()),
            "native_exchange_switch_cell_snapshots_B0_D0": maxswitch,
            "no_trajectory_rerun": True,
            "exact_footprint_face_aggregation_available": False,
            "reason": "E3centres0.125+0.5n ->faces0.375+0.5n, not Argo integer-degree edges",
        },
    )
    return read(out / "snapshot_support.json")


def analyze(root):
    from ssta_model.analysis.observed_heat_budget import weighted_moments

    out = root / OUT
    with xr.open_dataset(out / "snapshot_benchmark.nc") as d:
        d = d.load()
    with xr.open_dataset(root / H2 / "monthly_circulation_diagnostics.nc") as h:
        lat = h.latitude.values
        lon = h.longitude.values
        speed = np.linalg.norm(h.CNES_surface_equivalent.values, axis=1)
    cells = d.cell.values
    A = d.area.values
    H = d.H.values
    common = d.common_support.values.astype(bool)
    labels = d.monthly_label.values.astype("datetime64[M]")
    days = (
        (labels + 1).astype("datetime64[D]") - labels.astype("datetime64[D]")
    ).astype(float)
    with xr.open_dataset(root / IROOT / "tendency_diagnostics.nc") as i:
        mean_difference = (
            d.footprint_layer_background.values - i.layer_background_temperature.values
        )
        base_difference = (
            d.footprint_base_background.values - i.base_background_temperature.values
        )
        monthidx = np.searchsorted(i.time.values.astype("datetime64[M]"), labels)
        context = {
            n: i[n].values[monthidx]
            for n in [
                "geo_layer_vector",
                "geo_surface_layer_gradient",
                "paired_state_total",
            ]
        }
        gcontext = i.interval_G_residual_B.values[monthidx]
        gdays = i.interval_days.values[monthidx]
        gradientnorm = np.linalg.norm(i.layer_gradient.values, axis=1)
    groups = {
        "Region": np.ones(len(cells), bool),
        "H_50_150": (H >= 50) & (H < 150),
        "H_ge150": H >= 150,
        "Gulf_Stream": (lat <= 40) & (lon <= -60),
        "Extension": (lat >= 35) & (lat <= 45) & (lon >= -60),
        "gradient_below_median": gradientnorm <= np.median(gradientnorm),
        "gradient_above_median": gradientnorm > np.median(gradientnorm),
    }
    order = np.argsort(speed)
    q = np.interp([0.25, 0.5, 0.75], np.cumsum(A[order]) / A.sum(), speed[order])
    for j, (lo, hi) in enumerate(zip([-np.inf, *q], [*q, np.inf])):
        groups[f"current_quartile_{j + 1}"] = (speed > lo) & (speed <= hi)
    stats = {}
    covariances = {}
    max_error = 0
    errorfields = []
    for case in range(2):
        n = d.N.values[case]
        p = d.P1.values[case]
        err_recon = n[0] - n[1]
        err_geometry = n[1] - p
        total = n[0] - p
        np.testing.assert_allclose(
            total[:, :, common],
            (err_recon + err_geometry)[:, :, common],
            atol=2e-14,
            rtol=2e-12,
        )
        errorfields.append(np.stack([err_recon, err_geometry, total]))
        cname = str(d.case.values[case])
        stats[cname] = {}
        covariances[cname] = {}
        for group, mask in groups.items():
            use = mask & common
            area = A[use]
            row = {
                "original_H2_cells": int(mask.sum()),
                "common_cells": int(use.sum()),
                "original_group_area_fraction": float(A[use].sum() / A[mask].sum())
                if mask.any()
                else None,
            }
            if not use.any():
                stats[cname][group] = row
                continue
            row["conditions"] = {}
            covariances[cname][group] = {}
            for state in range(2):
                values = {
                    "N1_MUSCL": n[0, state],
                    "N2_donor": n[1, state],
                    "P1_donor": p[state],
                    "N1_minus_N2": err_recon[state],
                    "N2_minus_P1": err_geometry[state],
                    "N1_minus_P1": total[state],
                }
                if state == 1:
                    values["N1_lifted_minus_true"] = (
                        d.N1_lifted_anomaly.values[case] - n[0, state]
                    )
                row["conditions"][str(d.state.values[state])] = {
                    name: {
                        str(d.part.values[k]): weighted_moments(
                            val[:, use, k], days, area
                        )
                        for k in range(4)
                    }
                    for name, val in values.items()
                }
                # Explicit indexing avoids numpy advanced-axis permutation ambiguity.
                a = err_recon[state, :, :, 3][:, use]
                b = err_geometry[state, :, :, 3][:, use]
                w = days / days.sum()
                ar = area / area.sum()
                ac = a - w @ a
                bc = b - w @ b
                cov = float((w @ (ac * bc)) @ ar)

                def var(x):
                    return weighted_moments(x, days, area)[
                        "area_mean_local_variance_K2_day2"
                    ]

                err = abs(var(a + b) - (var(a) + var(b) + 2 * cov))
                assert err < 1e-14
                max_error = max(max_error, err)
                covariances[cname][group][str(d.state.values[state])] = {
                    "reconstruction_variance": var(a),
                    "geometry_and_mapping_variance": var(b),
                    "signed_covariance": cov,
                    "combined_variance": var(a + b),
                    "variance_identity_error": err,
                }
            row["state_interactions"] = {}
            for name, val in [
                ("N1_MUSCL", n[0, 1] - n[0, 0]),
                ("N2_donor", n[1, 1] - n[1, 0]),
                ("P1_donor", p[1] - p[0]),
            ]:
                row["state_interactions"][name] = {
                    str(d.part.values[k]): weighted_moments(val[:, use, k], days, area)
                    for k in range(4)
                }
            valid = (
                use
                & np.isfinite(gcontext).all(0)
                & np.isfinite(context["paired_state_total"]).all(0)
            )
            row["I_G_context"] = {
                "common_context_cells": int(valid.sum()),
                "qualification": "Imonthly observed-state products and Gleft-labelled midpoint intervals are contextual scales; endpoints are not Argo monthly means and benchmark differences are not observational error corrections",
            }
            if valid.any():
                for name, val in context.items():
                    row["I_G_context"][name] = weighted_moments(
                        val[:, valid], days, A[valid]
                    )
                row["I_G_context"]["G_B_midpoint_residual"] = weighted_moments(
                    gcontext[:, valid], gdays, A[valid]
                )
            loss = d.anomaly_temperature_roundtrip_loss.values[case][:, use]
            row["anomaly_roundtrip_loss_RMS_K"] = float(
                np.sqrt(np.mean(loss**2, axis=0) @ (area / area.sum()))
            )
            row["background_roundtrip_layer_RMS_K"] = float(
                np.sqrt((mean_difference[use] ** 2) @ (area / area.sum()))
            )
            row["background_roundtrip_base_RMS_K"] = float(
                np.sqrt((base_difference[use] ** 2) @ (area / area.sum()))
            )
            stats[cname][group] = row
    np.testing.assert_equal(d.N.values[0, :, 0], d.N.values[1, :, 0])
    np.testing.assert_equal(d.P1.values[0, 0], d.P1.values[1, 0])
    save(out / "controlled_operator_statistics.json", stats)
    save(out / "controlled_error_covariances.json", covariances)
    write_dataset(
        xr.Dataset(
            {
                "controlled_differences": (
                    ("case", "contrast", "state", "snapshot", "cell", "part"),
                    np.stack(errorfields),
                ),
                "common_support": (("cell",), common),
            },
            coords={
                "case": d.case.values,
                "contrast": ["N1_minus_N2", "N2_minus_P1", "N1_minus_P1"],
                "state": d.state.values,
                "snapshot": d.snapshot.values,
                "cell": cells,
                "part": d.part.values,
            },
            attrs={
                "units": "K/day",
                "not_observational_errors": "Known-state operator contrasts; do not subtract from observed residual",
                "reassembly": "N1-P1=(N1-N2)+(N2-P1); signed covariance retained, geometry/mapping/paired differences not uniquely independent",
            },
        ),
        out / "controlled_operator_differences.nc",
    )
    # Direct C contrasts on exactly common selected examples, including front/depth strata.
    with xr.open_dataset(out / "direct_background_gradients.nc") as c:
        target = c.cell.values
        indices = np.searchsorted(cells, target)
        valid = c.direct_supported.values.astype(bool)
        gradstats = {}
        for group, mask in [
            ("selected_all", np.ones(len(target), bool)),
            ("H_50_150", (c.H.values >= 50) & (c.H.values < 150)),
            ("H_ge150", c.H.values >= 150),
            ("shared_native_operator_support", common[indices]),
        ]:
            use = valid & mask
            if not use.any():
                continue
            ar = A[indices][use]
            ar = ar / ar.sum()
            reference = c.C.values[use]
            gradstats[group] = {}
            for name in ["A", "B", "C", "D"]:
                value = c[name].values[use]
                diff = value - reference
                dot = np.sum(value * reference, axis=1)
                den = np.linalg.norm(value, axis=1) * np.linalg.norm(reference, axis=1)
                angle = np.rad2deg(np.arccos(np.clip(dot / den, -1, 1)))
                gradstats[group][name] = {
                    "selected_examples": int(use.sum()),
                    "signed_component_difference_from_C_K_m": ar @ diff,
                    "vector_RMS_difference_from_C_K_m": float(
                        np.sqrt(ar @ np.sum(diff**2, axis=1))
                    ),
                    "area_mean_direction_angle_from_C_degrees": float(ar @ angle),
                    "conditional_surface_heating_RMS_K_day": float(
                        np.sqrt(
                            ar
                            @ np.mean(
                                (
                                    -np.sum(
                                        c.surface_velocity_anomaly.values[:, use]
                                        * value,
                                        axis=2,
                                    )
                                    * 86400
                                )
                                ** 2,
                                axis=0,
                            )
                        )
                    ),
                }
    save(out / "gradient_direction_and_depth_comparisons.json", gradstats)
    save(
        out / "benchmark_verification.json",
        {
            "passed": True,
            "exact_controlled_difference_reassembly": True,
            "maximum_signed_variance_reassembly_error": max_error,
            "B0_D0_background_identical": True,
            "native_conservative_gradient_identity_every_evaluation": True,
            "native_internal_volume_and_restricted_boundary_heat_ledger_every_evaluation": True,
            "all_paired_upward_signs_positive": True,
            "endpoint_states_not_monthly_means": True,
            "new_integrations": 0,
        },
    )
    return stats["B0"]["Region"]


def common_level_gradient(west, east, south, north, latitude):
    """Strict cardinal differences at common levels (pressure or depth, never varying H)."""
    gx = (east - west) / (6371000 * np.cos(np.deg2rad(latitude)) * np.deg2rad(2))
    gy = (north - south) / (6371000 * np.deg2rad(2))
    return np.stack([gx, gy], axis=-1)


def figures(root):
    import matplotlib

    matplotlib.use("Agg")
    import matplotlib.pyplot as plt

    out = root / OUT
    dest = out / "figures"
    dest.mkdir(exist_ok=False)
    with xr.open_dataset(out / "independent_scale_diagnostics.nc") as s:
        s = s.load()
    with xr.open_dataset(out / "direct_background_gradients.nc") as c:
        c = c.load()
    with xr.open_dataset(out / "snapshot_benchmark.nc") as b:
        b = b.load()
    with xr.open_dataset(root / H2 / "monthly_circulation_diagnostics.nc") as h:
        x = h.longitude.values
        y = h.latitude.values

    def panel(fig, ax, z, title, signed=False):
        use = np.isfinite(z)
        lim = np.quantile(abs(z[use]), 0.98)
        im = ax.scatter(
            x[use],
            y[use],
            c=z[use],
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

    fig, ax = plt.subplots(2, 3, figsize=(16, 9))
    panel(
        fig,
        ax[0, 0],
        np.sqrt(np.mean(s.velocity_magnitude.values**2, axis=0)) * 1000,
        "Independent anomalous current RMS (mm/s)",
    )
    panel(
        fig,
        ax[0, 1],
        np.linalg.norm(s.gradient_B.values, axis=1) * 1e5,
        "Layer-average gradient B (K/100km)",
    )
    panel(
        fig,
        ax[0, 2],
        np.sqrt(np.mean(s.independent_signed_components.values.sum(2) ** 2, axis=0)),
        "Independent vector heating RMS (K/day)",
    )
    for name in ["A", "B", "C", "D"]:
        ax[1, 0].plot(
            c.H.values, np.linalg.norm(c[name].values, axis=1) * 1e5, "o", label=name
        )
    ax[1, 0].set(
        xlabel="Selected native-H-weighted effective H (m)",
        ylabel="Gradient magnitude K/100km",
        title="16selected examples, not population estimates",
    )
    ax[1, 0].legend()
    summary = read(out / "direct_gradient_statistics.json")["statistics"]
    labels = list(summary)
    ax[1, 1].bar(
        ["A", "B", "C", "D"],
        [summary[n]["surface_uniform_velocity_heating_RMS_K_day"] for n in labels],
    )
    ax[1, 1].set(
        ylabel="K/day RMS, same16examples",
        title="C: gradient BEFORE native-H integration",
    )
    ax[1, 2].hist(s.current_gradient_cosine.values.ravel(), bins=40)
    ax[1, 2].set(
        xlabel="Actual cos(current, gradient)",
        ylabel="Monthly point samples",
        title="Signs/alignment retained, no clipping",
    )
    finish(fig, "figure_1_gradients_and_scale")
    fig, ax = plt.subplots(2, 3, figsize=(16, 9))
    use = b.common_support.values.astype(bool)

    def rmsmap(v):
        z = np.sqrt(np.mean(v**2, axis=0))
        return np.where(use, z, np.nan)

    native = b.N.sel(
        case="B0", state="background_plus_saved_anomaly", part="total"
    ).values
    foot = b.P1.sel(
        case="B0", state="background_plus_saved_anomaly", part="total"
    ).values
    panel(
        fig, ax[0, 0], rmsmap(native[0] - native[1]), "Native MUSCL−donor RMS (K/day)"
    )
    panel(
        fig,
        ax[0, 1],
        rmsmap(native[1] - foot),
        "Native donor−footprint donor RMS (K/day)",
    )
    vertical = (
        b.N.sel(
            case="B0", state="background_plus_saved_anomaly", part="vertical_relaxation"
        ).values[0]
        - b.P1.sel(
            case="B0", state="background_plus_saved_anomaly", part="vertical_relaxation"
        ).values
    )
    panel(fig, ax[0, 2], rmsmap(vertical), "Paired vertical-exchange difference RMS")
    stats = read(out / "controlled_operator_statistics.json")
    for k, name in enumerate(["N1_MUSCL", "N2_donor", "P1_donor"]):
        ax[1, 0].bar(
            np.arange(2) + (k - 1) * 0.24,
            [
                stats[case]["Region"]["conditions"]["background_plus_saved_anomaly"][
                    name
                ]["total"]["RMS_K_day"]
                for case in ["B0", "D0"]
            ],
            width=0.24,
            label=name,
        )
    ax[1, 0].set(
        xticks=[0, 1],
        xticklabels=["B0", "D0"],
        ylabel="Paired difference RMS K/day",
        title="All284common footprints",
    )
    ax[1, 0].legend(fontsize=8)
    for k, name in enumerate(["N1_MUSCL", "P1_donor"]):
        ax[1, 1].bar(
            np.arange(2) + (k - 0.5) * 0.35,
            [
                stats["B0"][group]["conditions"]["background_plus_saved_anomaly"][name][
                    "total"
                ]["RMS_K_day"]
                for group in ["H_50_150", "H_ge150"]
            ],
            width=0.35,
            label=name,
        )
    ax[1, 1].set(
        xticks=[0, 1],
        xticklabels=["Intermediate H", "Deep H"],
        ylabel="Paired difference RMS K/day",
        title="Identical depth-group support",
    )
    ax[1, 1].legend(fontsize=8)
    covariance = read(out / "controlled_error_covariances.json")["B0"]["Region"][
        "background_plus_saved_anomaly"
    ]
    matrix = np.array(
        [
            [covariance["reconstruction_variance"], covariance["signed_covariance"]],
            [
                covariance["signed_covariance"],
                covariance["geometry_and_mapping_variance"],
            ],
        ]
    )
    im = ax[1, 2].imshow(matrix, cmap="coolwarm")
    ax[1, 2].set(
        xticks=[0, 1],
        xticklabels=["Reconstruction", "Geometry/mapping"],
        yticks=[0, 1],
        yticklabels=["Reconstruction", "Geometry/mapping"],
        title="Signed error covariance (K/day)²",
    )
    fig.colorbar(im, ax=ax[1, 2], shrink=0.8)
    finish(fig, "figure_2_controlled_operators")
    return {"figure_families": 2}


def regional_transport(root):
    """Original native-H anomaly preparation and exact outer-face sums, no tracer."""
    from ssta_model.data.wind_stress import sum_faces

    with xr.open_dataset(
        root / "data/processed/cnes_cls22_candidate/supplied_north_native.nc"
    ) as n:
        nlat = n.latitude.values
        nlon = n.longitude.values
        nh = n.H.values
        wet = n.ocean.values.astype(bool)
        active = n.active.values.astype(bool)
    with xr.open_dataset(
        root / "data/processed/cnes_cls22_candidate/E3_north_coarse.nc"
    ) as d:
        carea = d.area.values
        ch = d.H.values
        originalcore = d.core.values.astype(bool)
        meanE = d.east.values
        meanS = d.south.values
    yy, xx = np.meshgrid(nlat, (nlon + 180) % 360 - 180, indexing="ij")
    labels = np.arange(np.datetime64("2008-02"), np.datetime64("2013-02"))
    endpoint = (labels + 1).astype("datetime64[ns]")
    anomalyE = []
    anomalyS = []
    with xr.open_dataset(root / MONTHLY) as d:
        months = d.time.values.astype("datetime64[M]")
        indices = np.searchsorted(months, labels)
        assert np.array_equal(months[indices], labels)
        clim = {
            v: d[v].values.reshape(15, 12, len(d.latitude), len(d.longitude)).mean(0)
            for v in ["ugos", "vgos"]
        }
        for t in indices:
            u = sample_bilinear(
                d.ugos.values[t] - clim["ugos"][t % 12],
                d.latitude.values,
                d.longitude.values,
                yy,
                xx,
            )
            v = sample_bilinear(
                d.vgos.values[t] - clim["vgos"][t % 12],
                d.latitude.values,
                d.longitude.values,
                yy,
                xx,
            )
            tx = np.where(active, nh * u, np.nan)
            ty = np.where(active, nh * v, np.nan)
            east = 0.5 * (tx + np.roll(tx, -1, 1)) * 6371000 * np.deg2rad(0.25)
            south = np.full_like(east, np.nan)
            south[:-1] = (
                -0.5
                * (ty[:-1] + ty[1:])
                * 6371000
                * np.cos(np.deg2rad((nlat[:-1] + nlat[1:]) / 2))[:, None]
                * np.deg2rad(0.25)
            )
            east[~wet | ~np.roll(wet, -1, 1)] = 0
            south[:-1][~wet[:-1] | ~wet[1:]] = 0
            e, s = sum_faces(east, south, nlat, nlon)
            anomalyE.append(e)
            anomalyS.append(s)
    anomalyE = np.array(anomalyE)
    anomalyS = np.array(anomalyS)
    return (
        carea,
        ch,
        originalcore,
        meanE,
        meanS,
        labels,
        endpoint,
        anomalyE,
        anomalyS,
        indices,
    )


def exchange_comparison(root):
    from ssta_model.physics.masked_advection import MaskedMUSCL

    out = root / OUT
    carea, ch, originalcore, east, south, labels, _, ae, asouth, indices = (
        regional_transport(root)
    )
    finite = np.isfinite(ae).all(0) & np.isfinite(asouth).all(0)
    north = np.r_[np.zeros((1, finite.shape[1]), bool), np.isfinite(asouth).all(0)[:-1]]
    core = originalcore & finite & np.roll(np.isfinite(ae).all(0), 1, 1) & north
    ref = MaskedMUSCL(
        carea * ch, core, east, south, connectivity=supplied_faces(root, "north")
    )
    geom, allcells, _, _, W, Robs = common_geometry(root)
    P, complete, _ = lift_operator(W, geom["area"] * geom["depth"])
    with xr.open_dataset(out / "snapshot_benchmark.nc") as b:
        b = b.load()
    cells = b.cell.values
    ids = np.searchsorted(allcells, cells)
    projection = Robs[ids, :101520].tocsr()
    use = b.common_support.values.astype(bool)
    A = b.area.values
    H = b.H.values
    V = A * H
    with xr.open_dataset(
        root
        / "data/processed/argo_fixed_layer/potential_temperature/argo_fixed_layer_potential_temperature.nc"
    ) as d:
        mean = d.theta_candidate.mean("time").values.ravel()[allcells]
    with xr.open_dataset(
        root
        / "runs/scientific_analysis/v04a_subsurface_anomaly_diagnosis/subsurface_anomalies.nc"
    ) as d:
        base = d.base_area_climatology.mean("calendar_month").values
    t = (P @ mean)[:101520]
    tb = (P @ base)[:101520]
    t[~complete[:101520]] = np.nan
    tb[~complete[:101520]] = np.nan

    def project(x):
        full = np.full(101520, np.nan)
        full[ref.active] = x
        return strict_apply(projection, full[None])[0]

    with xr.open_dataset(root / IROOT / "tendency_diagnostics.nc") as i:
        edges = np.searchsorted(cells, i.edge_cells.values)
        F = i.reference_face_flux.values
        shape = (145, 360)
        y, x = np.unravel_index(i.edge_cells.values[:, 0], shape)
    with xr.open_dataset(root / H2 / "monthly_circulation_diagnostics.nc") as h:
        surf = h.calendar_month_anomaly_surface.values[indices]
    # Endpoint graph orientation from original ordered cell ids.
    axes = np.where(cells[edges[:, 1]] - cells[edges[:, 0]] == 1, 0, 1)
    with xr.open_dataset(
        root
        / "data/processed/argo_fixed_layer/potential_temperature/argo_fixed_layer_potential_temperature.nc"
    ) as h:
        phi = h.latitude.values[y]
    length = (
        6371000 * np.deg2rad(1) * np.where(axes == 0, 1, np.cos(np.deg2rad(phi + 0.5)))
    )
    fp = faces(surf * H[None, :, None], edges, axes, length)

    def divergence(f):
        return np.bincount(edges[:, 0], weights=f, minlength=len(cells)) - np.bincount(
            edges[:, 1], weights=f, minlength=len(cells)
        )

    pd = divergence(F)
    fields = {
        n: []
        for n in [
            "native_delta_lambda_up",
            "footprint_delta_lambda_up",
            "native_switch_fraction",
            "footprint_switch",
            "native_background_exchange_delta",
            "footprint_background_exchange_delta",
        ]
    }
    for i in range(60):
        pert = MaskedMUSCL(
            carea * ch,
            core,
            east + ae[i],
            south + asouth[i],
            connectivity=ref.connectivity,
        )
        assert np.array_equal(ref.active, pert.active)
        nr = (
            np.maximum(pert.divergence, 0) - np.maximum(ref.divergence, 0)
        ) / ref.volume
        ndelta = project(nr * (tb[ref.active] - t[ref.active]) * 86400)
        pnew = divergence(F + fp[i])
        pr = (np.maximum(pnew, 0) - np.maximum(pd, 0)) / V
        pdelta = (
            pr
            * (b.footprint_base_background.values - b.footprint_layer_background.values)
            * 86400
        )
        values = [
            project(nr),
            pr,
            project(
                (np.sign(pert.divergence) != np.sign(ref.divergence)).astype(float)
            ),
            (np.sign(pnew) != np.sign(pd)).astype(float),
            ndelta,
            pdelta,
        ]
        for name, value in zip(fields, values):
            value[~use] = np.nan
            fields[name].append(value)
    fields = {n: np.array(v) for n, v in fields.items()}
    np.testing.assert_allclose(
        fields["native_background_exchange_delta"][:, use],
        b.N.sel(
            case="B0",
            reconstruction="donor",
            state="background",
            part="vertical_relaxation",
        ).values[:, use],
        atol=2e-14,
        rtol=2e-12,
    )
    np.testing.assert_allclose(
        fields["footprint_background_exchange_delta"][:, use],
        b.P1.sel(case="B0", state="background", part="vertical_relaxation").values[
            :, use
        ],
        atol=2e-14,
        rtol=2e-12,
    )
    weight = A[use] / A[use].sum()
    summary = {}
    for name, val in fields.items():
        summary[name] = {
            "signed_area_time_mean": float(val[:, use].mean(0) @ weight),
            "RMS": float(np.sqrt(np.mean(val[:, use] ** 2, axis=0) @ weight)),
        }
    save(
        out / "exchange_rate_and_switch_statistics.json",
        {
            "statistics": summary,
            "rate_units": "s-1, not K/day",
            "switch_definition": "Native original-volume-weighted fraction of contributing E3cells switching versus footprint divergence sign; not identical events",
            "actual_upward_anomaly": "positive part of TOTAL divergence minus positive part of REFERENCE; never max(Dprime,0)",
            "stored_background_vertical_differences_independently_reproduced": True,
        },
    )
    write_dataset(
        xr.Dataset(
            {n: (("snapshot", "cell"), v) for n, v in fields.items()},
            coords={"snapshot": np.arange(60), "cell": cells},
            attrs={
                "support": "Exact common284 comparison, all other cells missing",
                "qualification": "Native rates projected with original physical-volume operator; sign-switch averaging and taking positive parts do not commute with aggregation",
            },
        ),
        out / "exchange_rate_and_switch_diagnostics.nc",
    )
    return summary


def complete_metadata(root):
    from ssta_model.analysis.observed_heat_budget import weighted_moments
    from ssta_model.analysis.transport_representativeness import covariance_matrix

    out = root / OUT
    with xr.open_dataset(out / "snapshot_benchmark.nc") as b:
        b = b.load()
    months = b.monthly_label.values.astype("datetime64[M]")
    days = (
        (months + 1).astype("datetime64[D]") - months.astype("datetime64[D]")
    ).astype(float)
    use = b.common_support.values.astype(bool)
    area = b.area.values[use]
    with xr.open_dataset(out / "exchange_rate_and_switch_diagnostics.nc") as d:
        exchange = {}
        for name in d.data_vars:
            stats = weighted_moments(d[name].values[:, use], days, area)
            exchange[name] = {
                "units": "s-1"
                if "lambda" in name
                else "K/day"
                if "exchange_delta" in name
                else "fraction",
                "signed_mean": stats["signed_mean_K_day"],
                "RMS": stats["RMS_K_day"],
                "area_mean_local_variance": stats["area_mean_local_variance_K2_day2"],
                "regional_mean_variance": stats["regional_mean_variance_K2_day2"],
            }
    save(
        out / "calendar_weighted_exchange_statistics.json",
        {
            "weighting": "Actual month-day statistical weights, identical to controlled benchmark; snapshots are not process integrals",
            "statistics": exchange,
        },
    )
    joint = {}
    for i, case in enumerate(["B0", "D0"]):
        n = b.N.values[i]
        p = b.P1.values[i]
        recon = n[0, 1, :, :, 3] - n[1, 1, :, :, 3]
        geometry = n[1, 1, :, :, 3] - p[1, :, :, 3]
        mapping = b.N1_lifted_anomaly.values[i, :, :, 3] - n[0, 1, :, :, 3]
        stack = np.stack([recon, geometry, mapping])[:, :, use]
        matrix = covariance_matrix(stack, days, area)
        target = b.N1_lifted_anomaly.values[i, :, :, 3] - p[1, :, :, 3]
        np.testing.assert_allclose(stack.sum(0), target[:, use], atol=2e-14, rtol=2e-12)
        var = weighted_moments(target[:, use], days, area)[
            "area_mean_local_variance_K2_day2"
        ]
        np.testing.assert_allclose(matrix.sum(), var, atol=1e-14, rtol=2e-12)
        joint[case] = {
            "labels": ["N1_minus_N2", "N2_minus_P1", "N1_lifted_minus_true"],
            "signed_covariance_matrix": matrix,
            "target": "N1_lifted-P1, not N1true-P1",
            "target_variance": var,
            "exact_covariance_reassembly_error": float(abs(matrix.sum() - var)),
            "interpretation": "Controlled contrast algebra; not independent or uniquely causal observational errors",
        }
    save(out / "joint_difference_covariance.json", joint)
    with (
        xr.open_dataset(out / "independent_scale_diagnostics.nc") as d,
        xr.open_dataset(
            root / "data/processed/duacs_surface_reference/duacs_monthly_2004_2018.nc"
        ) as src,
    ):
        comp = d.independent_signed_components.values
        total = comp.sum(2)
        area = d.area.values
        days = src.expected_day_count.values.astype(float)
        m = covariance_matrix(comp.transpose(2, 0, 1), days, area)
        var = weighted_moments(total, days, area)["area_mean_local_variance_K2_day2"]
        np.testing.assert_allclose(m.sum(), var, atol=1e-14, rtol=2e-12)
        save(
            out / "signed_zonal_meridional_statistics.json",
            {
                "zonal": weighted_moments(comp[:, :, 0], days, area),
                "meridional": weighted_moments(comp[:, :, 1], days, area),
                "total": weighted_moments(total, days, area),
                "signed_zonal_meridional_covariance": float(m[0, 1]),
                "exact_variance_identity_verified": True,
            },
        )
    canonical = read(root / IROOT / "statistics_with_explicit_units.json")
    save(
        out / "canonical_I_context.json",
        {
            "canonical_statistics_sha256": checksum(
                root / IROOT / "statistics_with_explicit_units.json"
            ),
            "canonical_physical_exchange_sha256": checksum(
                root / IROOT / "physical_exchange_support.nc"
            ),
            "original_I_region_299_midpoint_intervals": {
                n: canonical["Region"]["terms"][n]
                for n in [
                    "geo_layer_vector",
                    "paired_state_total",
                    "footprint_reference_residual",
                    "footprint_augmented_residual",
                ]
            },
            "qualification": "Original I population/time operator, distinct from exact284-cell60endpoint benchmark context in controlled_operator_statistics",
        },
    )
    save(
        out / "diagnostic_units_and_definitions.json",
        {
            "snapshot_benchmark.nc": {
                "N": "K/day, original O02physical-volume projection of native E3paired snapshot differences",
                "P1": "K/day, footprint paired snapshot difference on same projected tracer information",
                "anomaly_temperature_roundtrip_loss": "K",
                "monthly_label": "DUACS averaging calendar month",
                "actual_endpoint_time": "Actual model state endpoint, not monthly mean",
            },
            "direct_background_gradients.nc": {
                "A_B_C_D": "K/m",
                "mean_potential_temperature_profiles": "degree_Celsius referenced0dbar",
                "pressure": "sea pressure dbar, not depth metres",
                "H": "metres",
                "surface_velocity_anomaly": "m/s",
                "C": "Common-pressure gradient before native-H integration; not exact constant-depth derivative or3Dheat product",
            },
            "independent_scale_diagnostics.nc": {
                "signed_components": "K/day, east and north signed contributions",
                "velocity_magnitude": "m/s",
                "current_gradient_cosine": "dimensionless, signs retained",
            },
            "exchange_rate_and_switch_diagnostics.nc": {
                "delta_lambda_up": "s-1",
                "background_exchange_delta": "K/day",
                "switch": "Weighted native contributor fraction or footprint event, not identical events",
            },
            "no_units_or_references_invented": True,
        },
    )
    return {
        "signed_covariance_reassembly_verified": True,
        "canonical_I_statistics_and_exchange_used": True,
    }


def verify(root):
    import hashlib
    import subprocess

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
                raise ValueError("Unknown document predecessor: " + path)
            p = matches[0]
            raw = (
                (root / p["archive"]).read_bytes()
                if "archive" in p
                else subprocess.check_output(
                    ["git", "show", p["revision"] + ":" + path], cwd=root
                )
            )
            assert hashlib.sha256(raw).hexdigest() == expected

    parent = {}
    for folder in [
        "runs/scientific_analysis/v04g2_transport_representativeness",
        "runs/scientific_analysis/v04h_depth_dependent_circulation",
        H2,
        IROOT,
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
    verify_records(root, read(out / "scientific_input_fingerprints.json"))
    verify_records(root, read(out / "inherited_code_fingerprints.json"))
    verify_records(root, read(out / "integrity.json"))
    for file in (out / "execution_sources").glob("*/manifest.json"):
        verify_records(file.parent, read(file))
    assert read(out / "benchmark_verification.json")["passed"]
    halo = read(out / "all_donor_halo_probe.json")
    assert halo["original_common"] == halo["all_possible_donor_two_ring_supported"]
    assert read(out / "independent_direct_gradient_verification.json")["passed"]
    assert (
        read(out / "independent_scale_verification.json")[
            "independent_max_tendency_error_K_day"
        ]
        < 2e-14
    )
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
        "G2_H_H2_I_products_preserved": True,
        "snapshot_sources_unchanged": True,
        "exact_predecessor_versions_verified": True,
        "globetest_unchanged": True,
        "all_scientific_and_numerical_acceptance_checks_passed": True,
        "new_integrations": 0,
        "new_acquisition": False,
        "publication": False,
    }
