"""V04-G2 saved-state perfect-model observation and transport audit."""

import subprocess
import tomllib
from time import perf_counter

import numpy as np
import xarray as xr

from ssta_model.analysis.observed_heat_budget import (
    lift_operator,
    strict_apply,
    weighted_moments,
)
from ssta_model.analysis.transport_representativeness import (
    covariance_matrix,
    decompose_error,
    omit_evaluated_transport,
    trapezoid,
)
from ssta_model.analysis.unreconstructed_response import common_geometry, load_states
from ssta_model.argo_observations import write_dataset
from ssta_model.atmospheric_forcing_characterization import read, save
from ssta_model.boundary_consistency import code_records
from ssta_model.data.prepare import checksum
from ssta_model.expanded_seasonal_forcing import snapshot
from ssta_model.observed_budget_diagnosis import mapped_operators

CONFIG = "configs/v04g2_transport_representativeness.toml"
DESTINATION = "runs/scientific_analysis/v04g2_transport_representativeness"
PRIOR = "runs/scientific_analysis/v04g_observed_heat_budget"
SOURCES = [
    CONFIG,
    "src/ssta_model/transport_representativeness.py",
    "src/ssta_model/analysis/transport_representativeness.py",
    "tests/test_transport_representativeness.py",
    "experiments/diagnose_v04g2_transport.py",
]
CASES = {
    "B0": "v04b_prescribed_subsurface",
    "F0": "v04f_f72_historical_forcing",
    "D0": "v04d_unreconstructed_atmospheric_forcing",
}


def archive(root, phase):
    snapshot(
        root,
        root / DESTINATION / "execution_sources" / phase,
        list(code_records(root)) + SOURCES,
    )


def prepare(root):
    out = root / DESTINATION
    if out.exists():
        raise FileExistsError("Preserve all V04-G2 evidence")
    prior = read(root / PRIOR / "publication_receipt.json")
    assert prior["complete"]
    assert (
        subprocess.check_output(
            ["git", "rev-parse", "HEAD"], cwd=root, text=True
        ).strip()
        == prior["commit"]
    )
    out.mkdir(parents=True)
    save(
        out / "preflight.json",
        {
            "configuration": tomllib.loads((root / CONFIG).read_text()),
            "base_commit": prior["commit"],
            "prior_verified_receipt_sha256": checksum(
                root / PRIOR / "publication_receipt.json"
            ),
            "prior_final_verification": prior["final_verification"],
            "new_ocean_integrations": 0,
            "boundary_policy": "Unknown incoming tracer excluded identically; never substitute an external control",
        },
    )
    save(
        out / "prior_files.json",
        {
            str(p.relative_to(root)): checksum(p)
            for p in (root / PRIOR).rglob("*")
            if p.is_file() and p.name != ".DS_Store"
        },
    )
    archive(root, "preparation")
    return {"prepared": True}


def summary(error, truth, days, area, groups, mask, units="K day-1"):
    result = {}
    rename = {
        "signed_mean_K_day": "signed_mean",
        "RMS_K_day": "RMS",
        "area_mean_local_variance_K2_day2": "area_mean_local_variance",
        "regional_mean_variance_K2_day2": "regional_mean_variance",
    }
    for g, u in groups.items():
        u = u & mask
        if not u.any():
            continue
        err = weighted_moments(error[:, u], days, area[u])
        true = weighted_moments(truth[:, u], days, area[u])
        row = {rename[k]: v for k, v in err.items()}
        row["truth"] = {rename[k]: v for k, v in true.items()}
        row["signed_covariance_error_truth"] = float(
            covariance_matrix(np.stack([error[:, u], truth[:, u]]), days, area[u])[0, 1]
        )
        row.update(units=units, samples=len(days), footprints=int(u.sum()))
        result[g] = row
    return result


def observed(root):
    out = root / DESTINATION
    archive(root, "observed")
    geom, cells, area, groups, W, R = common_geometry(root)
    records = {}
    maps = {}
    fields = {}
    maximum = 0.0
    with xr.open_dataset(root / PRIOR / "residual_products.nc") as d:
        days = d.interval_days.values
        mask = d.primary_support.values.astype(bool)
        obs = d.observed_tendency.values
        a = d.term_advection.values
        e = d.term_exchange.values
        for name in read(root / PRIOR / "budget_definitions.json")["primary_budgets"]:
            r = d[name].values
            no_a, no_pair = omit_evaluated_transport(r, a, e)
            other = obs - r - a - e
            entry = {}
            for g, u in groups.items():
                u = u & mask
                if not u.any():
                    continue
                c = covariance_matrix(
                    np.stack([obs[:, u], a[:, u], e[:, u], other[:, u], r[:, u]]),
                    days,
                    area[u],
                )
                entry[g] = {
                    "original": weighted_moments(r[:, u], days, area[u]),
                    "without_evaluated_advection": weighted_moments(
                        no_a[:, u], days, area[u]
                    ),
                    "without_evaluated_paired_transport": weighted_moments(
                        no_pair[:, u], days, area[u]
                    ),
                    "labels": [
                        "observed",
                        "advection",
                        "exchange",
                        "remaining",
                        "residual",
                    ],
                    "signed_covariance_K2_day2": c,
                    "samples": len(days),
                    "footprints": int(u.sum()),
                }
                var = entry[g]["without_evaluated_advection"][
                    "area_mean_local_variance_K2_day2"
                ]
                err = abs(var - c[4, 4] - c[1, 1] - 2 * c[4, 1])
                maximum = max(maximum, err)
                np.testing.assert_allclose(
                    var, c[4, 4] + c[1, 1] + 2 * c[4, 1], atol=1e-15, rtol=2e-12
                )
            records[name] = entry
            if name == "B":
                fields = {
                    "without_advection": (("interval", "cell"), no_a),
                    "without_paired": (("interval", "cell"), no_pair),
                    "primary_support": (("cell",), mask),
                    "interval_days": (("interval",), days),
                }
                for label, x in [
                    ("original", r),
                    ("without_advection", no_a),
                    ("without_paired", no_pair),
                ]:
                    w = days / days.sum()
                    v = np.where(mask, x, 0)
                    mean = w @ v
                    maps[label + "_mean_K_day"] = (
                        ("cell",),
                        np.where(mask, mean, np.nan),
                    )
                    maps[label + "_variance_K2_day2"] = (
                        ("cell",),
                        np.where(mask, w @ ((v - mean) ** 2), np.nan),
                    )
        times = d.interval.values
    write_dataset(
        xr.Dataset(
            fields,
            coords={"interval": times, "cell": cells},
            attrs={
                "units": "K day-1",
                "interpretation": "Algebraic omission only: no physical circulation alternative, transport ablation or trajectory",
            },
        ),
        out / "observed_omission_fields.nc",
    )
    write_dataset(
        xr.Dataset(maps, coords={"cell": cells}), out / "observed_omission_maps.nc"
    )
    save(
        out / "observed_covariance_diagnosis.json",
        {
            "budgets": records,
            "maximum_variance_identity_error": maximum,
            "new_integrations": 0,
        },
    )
    return {"complete": True, "variance_identity_error": maximum}


def projected_snapshot(root, geom, R, values):
    raw, identity = mapped_operators(root, geom, values)
    result = {k: strict_apply(R, v) for k, v in raw.items()}
    del raw
    gamma = -values * 86400 * 16.072239642825945 / (1025 * 3990 * geom["depth"])
    result["gamma"] = strict_apply(R, gamma)
    return result, identity


def projected_gradients(root, geom, R, values):
    from ssta_model.physics.ekman_mean_gradient import spherical_gradient

    fields = np.full((len(values), 2, 203040), np.nan)
    for h, off in [("north", 0), ("south", 101520)]:
        with xr.open_dataset(
            root / f"data/processed/cnes_cls22_candidate/E3_{h}_coarse.nc"
        ) as d:
            lat = d.latitude.values
            lon = d.longitude.values
        ordinary = abs(lat) < 90
        for i, v in enumerate(values[:, off : off + 101520]):
            field = v.reshape(141, 720)[ordinary]
            gx, gy = spherical_gradient(field, lat[ordinary], lon, np.isfinite(field))
            for axis, g in enumerate([gx, gy]):
                whole = np.full((141, 720), np.nan)
                whole[ordinary] = g
                fields[i, axis, off : off + 101520] = whole.ravel()
    return np.stack([strict_apply(R, fields[:, axis]) for axis in range(2)], axis=1)


def perfect_model(root):
    import resource

    from ssta_model.analysis import variability as stat
    from ssta_model.fixed_layer_baseline import PROCESSES
    from ssta_model.prescribed_subsurface_experiment import MONTHS, SOURCE_NAME

    out = root / DESTINATION
    if (out / "perfect_model_complete.json").exists():
        raise FileExistsError("Preserve completed benchmark")
    archive(root, "perfect_model_recovery_1")
    started = perf_counter()
    geom, cells, area, groups, W, R = common_geometry(root)
    P, covered, volume_covered = lift_operator(W, geom["area"] * geom["depth"])
    assert R[:, np.flatnonzero(abs(geom["lat"]) == 90)].nnz == 0
    dominant = np.asarray(W.T.argmax(axis=1)).ravel()
    days = (
        (MONTHS[1:] + 1).astype("datetime64[D]") - MONTHS[1:].astype("datetime64[D]")
    ) / np.timedelta64(1, "D")
    times = np.concatenate(
        [
            np.array(["2008-02-01"], dtype="datetime64[ns]"),
            (MONTHS[1:] + 1).astype("datetime64[ns]"),
        ]
    )
    stats = {}
    support = {}
    dense_all = {}
    associations = {}
    proof = {}
    for case, folder in CASES.items():
        base = "runs/scientific_analysis/" + folder
        full, paths = load_states(root, base, case, geom)
        for h, off in [("north", 0), ("south", 101520)]:
            with xr.open_dataset(root / base / f"initial_{h}.nc") as d:
                np.testing.assert_array_equal(
                    full[0, off : off + 101520], d.temperature_anomaly.values.ravel()
                )
                assert np.datetime64(d.attrs["time"]) == times[0]
        common = strict_apply(R, full)
        primary = strict_apply(P, common)
        primary[:, ~covered] = np.nan
        alternative = common[:, dominant]
        alternative[:, ~covered] = np.nan
        lifted = {"native": full, "primary": primary, "alternative": alternative}
        snapshots = {}
        gradient = {}
        roundtrip = {}
        maxidentity = 0.0
        for name, values in lifted.items():
            snapshots[name], identity = projected_snapshot(root, geom, R, values)
            maxidentity = max(maxidentity, identity)
            gradient[name] = projected_gradients(root, geom, R, values)
            roundtrip[name] = strict_apply(R, values)
        mask = np.isfinite(common).all(0)
        for name in snapshots:
            for values in snapshots[name].values():
                mask &= np.isfinite(values).all(0)
            mask &= np.isfinite(roundtrip[name]).all(0)
        support[case] = {
            "footprints": int(mask.sum()),
            "area_fraction": float(area[mask].sum() / area.sum()),
            "months": 60,
            "snapshots_including_initial": 61,
            "boundary": "Same unknown incoming boundary and original stencil masking for native and both lifts",
        }
        labels = [*PROCESSES, SOURCE_NAME, "numerical_residual"]
        actual = {name: np.empty((60, len(cells))) for name in labels}
        maxclosure = 0.0
        for i, m in enumerate(MONTHS[1:]):
            pieces = []
            for h in ["north", "south"]:
                with xr.open_dataset(root / paths[h][i] / "tendencies.nc") as d:
                    pieces.append(np.stack([d[k].values.ravel() for k in labels]))
            rates = np.concatenate(pieces, axis=1)
            valid = geom["active"]
            err = full[i + 1] - full[i] - days[i] * rates.sum(0)
            maxclosure = max(maxclosure, float(abs(err[valid]).max()))
            assert maxclosure < 3e-13
            mapped = strict_apply(R, rates)
            for k, v in zip(labels, mapped):
                actual[k][i] = v
        true_slope = np.diff(common, axis=0) / days[:, None]
        true_budget = sum(actual[k] for k in labels)
        np.testing.assert_allclose(
            (true_slope - true_budget)[:, mask], 0, atol=3e-13, rtol=0
        )
        state_map = {
            "advection": "horizontal_advection",
            "exchange": "vertical_exchange",
            "diffusion": "horizontal_diffusion",
            "gamma": "surface_damping",
        }
        case_stats = {}
        maps = {}
        # Snapshot errors at the same60 actual completed timestamps; zero initialization excluded from moments.
        for name in ["primary", "alternative"]:
            error = roundtrip[name][1:] - common[1:]
            case_stats[name + "_temperature_roundtrip"] = summary(
                error, common[1:], np.ones(60), area, groups, mask, "K"
            )
            maps[name + "_temperature_RMS_K"] = (
                ("cell",),
                np.where(mask, np.sqrt(np.mean(error**2, 0)), np.nan),
            )
            for axis, direction in [(0, "east"), (1, "north")]:
                e = gradient[name][1:, axis] - gradient["native"][1:, axis]
                valid = (
                    mask
                    & np.isfinite(e).all(0)
                    & np.isfinite(gradient["native"][1:, axis]).all(0)
                )
                case_stats[name + "_gradient_" + direction] = summary(
                    e,
                    gradient["native"][1:, axis],
                    np.ones(60),
                    area,
                    groups,
                    valid,
                    "K m-1",
                )
            for process in state_map:
                e = snapshots[name][process][1:] - snapshots["native"][process][1:]
                case_stats[name + "_snapshot_" + process] = summary(
                    e, snapshots["native"][process][1:], np.ones(60), area, groups, mask
                )
                maps[name + "_snapshot_" + process + "_RMS_K_day"] = (
                    ("cell",),
                    np.where(mask, np.sqrt(np.mean(e**2, 0)), np.nan),
                )
        # Actual source integrals are reused, not diagnosed from synthetic endpoint means.
        source = (
            actual["atmospheric_heating"]
            + actual["ekman_heating"]
            + actual[SOURCE_NAME]
        )
        diag = {
            name: {p: trapezoid(v, days) for p, v in row.items()}
            for name, row in snapshots.items()
        }
        residues = {}
        for name in snapshots:
            residues[name] = true_slope - source - sum(diag[name].values())
            case_stats[name + "_artificial_budget_residual"] = summary(
                residues[name], true_slope, days, area, groups, mask
            )
            maps[name + "_artificial_residual_RMS_K_day"] = (
                ("cell",),
                np.where(
                    mask,
                    np.sqrt(np.average(residues[name] ** 2, axis=0, weights=days)),
                    np.nan,
                ),
            )
            for process, true_name in state_map.items():
                error = diag[name][process] - actual[true_name]
                case_stats[name + "_temporal_total_" + process] = summary(
                    error, actual[true_name], days, area, groups, mask
                )
                if name != "native":
                    spatial, temporal, total = decompose_error(
                        diag["native"][process], diag[name][process], actual[true_name]
                    )
                    case_stats[name + "_interval_spatial_" + process] = summary(
                        spatial, actual[true_name], days, area, groups, mask
                    )
                    maps[name + "_interval_spatial_" + process + "_RMS_K_day"] = (
                        ("cell",),
                        np.where(
                            mask,
                            np.sqrt(np.average(spatial**2, axis=0, weights=days)),
                            np.nan,
                        ),
                    )
        # Compact native/primary/alternative regional monthly series, not complete trajectories.
        monthly = {}
        for g, u in groups.items():
            u = u & mask
            if not u.any():
                continue
            a = area[u] / area[u].sum()
            monthly[g] = {
                name: {
                    "signed_regional_mean_K_day": residues[name][:, u] @ a,
                    "equal_footprint_RMS_K_day": np.sqrt(
                        np.mean(residues[name][:, u] ** 2, axis=1)
                    ),
                }
                for name in residues
            }
        # Bounded temporal diagnostic from actually retained production half-day states.
        dense_records = {}
        dense_values = {k: [] for k in state_map}
        dense_truth = {k: [] for k in state_map}
        dense_endpoint = {k: [] for k in state_map}
        dense_days = []
        for index in [1, 13]:
            frames = []
            node_time = None
            for h in ["north", "south"]:
                with xr.open_dataset(
                    root / base / case / h / str(MONTHS[index]) / "states.nc"
                ) as d:
                    assert d.sizes["time"] > 2
                    if node_time is None:
                        node_time = d.time.values
                    else:
                        np.testing.assert_array_equal(node_time, d.time.values)
                    frames.append(
                        d.temperature_anomaly.values.reshape(len(node_time), -1)
                    )
            assert node_time[0] == times[index - 1] and node_time[-1] == times[index]
            fine = np.concatenate(frames, axis=1)
            dt = np.diff(node_time) / np.timedelta64(1, "D")
            np.testing.assert_allclose(dt, 0.5, atol=0, rtol=0)
            op, identity = projected_snapshot(root, geom, R, fine)
            maxidentity = max(maxidentity, identity)
            for p, true_name in state_map.items():
                average = np.sum(trapezoid(op[p], dt) * dt[:, None], axis=0) / dt.sum()
                dense_values[p].append(average)
                dense_truth[p].append(actual[true_name][index - 1])
                dense_endpoint[p].append(diag["native"][p][index - 1])
            dense_days.append(float(dt.sum()))
            dense_records[str(MONTHS[index])] = {
                "states": len(node_time),
                "intervals": len(dt),
                "physical_start": str(node_time[0]),
                "physical_end": str(node_time[-1]),
                "source": "Actual production completed half-day endpoints, not quarter-day reference trajectory",
            }
        dense_summary = {}
        for p in state_map:
            average = np.array(dense_values[p])
            truth = np.array(dense_truth[p])
            endpoint = np.array(dense_endpoint[p])
            dense_summary[p] = {
                "endpoint_minus_dense": summary(
                    endpoint - average, truth, np.array(dense_days), area, groups, mask
                ),
                "dense_minus_actual": summary(
                    average - truth, truth, np.array(dense_days), area, groups, mask
                ),
                "qualification": "Dense remainder contains sub-coupling/split-stage and nonlinear operator/quadrature effects; no unique decomposition without original internal stage history",
            }
        dense_all[case] = {"available_nodes": dense_records, "errors": dense_summary}
        # Dependence diagnostics use true native-state gradients and unchanged saved mean-current proxy.
        with xr.open_dataset(root / PRIOR / "mean_flow_and_gradient_regimes.nc") as d:
            speed = d.mean_speed_m_s.values
        tempvar = np.var(common[1:], axis=0)
        gradnorm = np.sqrt(np.mean(np.sum(gradient["native"][1:] ** 2, axis=1), axis=0))
        dependencies = {}
        for name in ["primary", "alternative"]:
            for process in ["advection", "exchange", "diffusion"]:
                e = snapshots[name][process][1:] - snapshots["native"][process][1:]
                errvar = np.mean(e**2, axis=0)
                dependencies[name + "/" + process] = {}
                for g, u in groups.items():
                    dependencies[name + "/" + process][g] = {}
                    for metric, value in [
                        ("true_temperature_variance_K2", tempvar),
                        ("true_gradient_RMS_K_m", gradnorm),
                        ("mean_speed_m_s", speed),
                    ]:
                        v = u & mask & np.isfinite(value) & np.isfinite(errvar)
                        if v.sum() < 3:
                            continue
                        dependencies[name + "/" + process][g][metric] = {
                            "footprints": int(v.sum()),
                            "weighted_pattern_correlation": stat.pattern_correlation(
                                errvar[v], value[v], area[v]
                            ),
                        }
        associations[case] = dependencies
        stats[case] = case_stats
        proof[case] = {
            "maximum_native_increment_closure_K": maxclosure,
            "maximum_instantaneous_paired_identity_error": maxidentity,
            "native_states_copied_to_output": False,
            "actual_source_increments_retained_by_reference": True,
            "boundary_histories_substituted": False,
        }
        write_dataset(
            xr.Dataset(
                maps,
                coords={"cell": cells},
                attrs={
                    "snapshot_samples": 60,
                    "actual_intervals": 60,
                    "fields": "Compact error maps only; no full trajectory copies",
                },
            ),
            out / f"{case}_error_maps.nc",
        )
        save(
            out / f"{case}_monthly_region_errors.json",
            {"times": times[1:].astype(str), "actual_days": days, "regions": monthly},
        )
        print("V04-G2 completed saved-state benchmark", case, flush=True)
        del (
            full,
            common,
            primary,
            alternative,
            lifted,
            snapshots,
            gradient,
            roundtrip,
            actual,
        )
    save(out / "perfect_model_statistics.json", stats)
    save(out / "perfect_model_support.json", support)
    save(out / "dense_checkpoint_diagnostics.json", dense_all)
    save(out / "error_regime_associations.json", associations)
    save(out / "perfect_model_verification.json", {"passed": True, "cases": proof})
    save(
        out / "perfect_model_complete.json",
        {
            "complete": True,
            "seconds": perf_counter() - started,
            "peak_rss_bytes": resource.getrusage(resource.RUSAGE_SELF).ru_maxrss,
            "new_integrations": 0,
            "endpoints_each": 61,
            "intervals_each": 60,
        },
    )
    return read(out / "perfect_model_complete.json")


def hydrography(root):
    import gsw

    from ssta_model.data.argo_fixed_layer import monthly_coordinates, normalise_source
    from ssta_model.data.argo_thermodynamics import aligned_historical_sources

    out = root / DESTINATION
    archive(root, "hydrography_recovery_1")
    geom, cells, area, groups, W, R = common_geometry(root)
    with xr.open_dataset(
        root
        / "data/processed/argo_fixed_layer/potential_temperature/argo_fixed_layer_potential_temperature.nc"
    ) as d:
        lat, lon = np.meshgrid(d.latitude.values, d.longitude.values, indexing="ij")
        lat = lat.ravel()[cells]
        shape = (d.sizes["latitude"], d.sizes["longitude"])
    maximumH = np.zeros(len(cells))
    with xr.open_dataset(
        root
        / "runs/scientific_analysis/o01_argo_fixed_layer_observations/native_overlap_geometry.nc"
    ) as d:
        valid = np.isin(d.argo_cell.values, cells)
        rows = np.searchsorted(cells, d.argo_cell.values[valid])
        np.maximum.at(maximumH, rows, d.native_H.values[valid])
    lookup = np.full(np.prod(shape), -1, dtype=int)
    lookup[cells] = np.arange(len(cells))
    lookup = lookup.reshape(shape)
    pairs = {}
    for direction, other in [
        ("east", np.roll(lookup, -1, axis=1)),
        ("north", np.concatenate([lookup[1:], np.full_like(lookup[:1], -1)])),
    ]:
        ok = (lookup >= 0) & (other >= 0)
        pairs[direction] = np.stack([lookup[ok], other[ok]], axis=1)
    tpath = root / "data/raw/RG_ArgoClim_Temperature_2019.nc"
    spath = root / "data/raw/RG_ArgoClim_Salinity_2019.nc"
    records = {}
    with (
        xr.open_dataset(tpath, decode_times=False) as traw,
        xr.open_dataset(spath, decode_times=False) as sraw,
    ):
        aligned_historical_sources(traw, sraw)
        months, mid, bounds = monthly_coordinates(traw.TIME)
        t = normalise_source(traw)
        s = sraw.assign_coords(
            LONGITUDE=(sraw.LONGITUDE.values.astype(float) + 180) % 360 - 180
        ).sortby(["LATITUDE", "LONGITUDE", "PRESSURE"])
        pressure = t.PRESSURE.values
        depth = -gsw.z_from_p(pressure[:, None], lat[None])
        baseT = t.ARGO_TEMPERATURE_MEAN.transpose(
            "PRESSURE", "LATITUDE", "LONGITUDE"
        ).values.reshape(58, -1)[:, cells]
        baseS = s.ARGO_SALINITY_MEAN.transpose(
            "PRESSURE", "LATITUDE", "LONGITUDE"
        ).values.reshape(58, -1)[:, cells]
        for label, index in [
            ("mapped_static_mean", None),
            (str(months[0]), 0),
            (str(months[-1]), 179),
        ]:
            temp = baseT.copy()
            salt = baseS.copy()
            if index is not None:
                temp += (
                    t.ARGO_TEMPERATURE_ANOMALY.isel(TIME=index)
                    .transpose("PRESSURE", "LATITUDE", "LONGITUDE")
                    .values.reshape(58, -1)[:, cells]
                )
                salt += (
                    s.ARGO_SALINITY_ANOMALY.isel(TIME=index)
                    .transpose("PRESSURE", "LATITUDE", "LONGITUDE")
                    .values.reshape(58, -1)[:, cells]
                )
            valid = np.isfinite(temp) & np.isfinite(salt) & (salt >= 0)
            prefix = np.logical_and.accumulate(valid, axis=0)
            count = prefix.sum(0)
            records[label] = {}
            for basin in [
                "North Atlantic",
                "North Pacific",
                "South Atlantic",
                "Southern Indian Ocean",
            ]:
                mask = groups[basin]
                last = np.maximum(count - 1, 0)
                deepest = depth[last, np.arange(len(cells))]
                covered = (count >= 2) & (deepest >= maximumH)
                row = {
                    "profiles": int(mask.sum()),
                    "at_least_two_contiguous_joint_levels": int(
                        (mask & (count >= 2)).sum()
                    ),
                    "all_native_H_supported_by_contiguous_joint_profile": int(
                        (mask & covered).sum()
                    ),
                    "pair_capability": {},
                }
                for direction, pair in pairs.items():
                    pair = pair[mask[pair].all(1)]
                    shared = np.minimum(count[pair[:, 0]], count[pair[:, 1]])
                    ip = np.maximum(shared - 1, 0)
                    left_depth = depth[ip, pair[:, 0]]
                    right_depth = depth[ip, pair[:, 1]]
                    eligible = (
                        (shared >= 2)
                        & (left_depth >= maximumH[pair[:, 0]])
                        & (right_depth >= maximumH[pair[:, 1]])
                    )
                    actual_p = pressure[ip[shared >= 2]]
                    row["pair_capability"][direction] = {
                        "adjacent_profile_pairs": len(pair),
                        "shared_at_least_two_contiguous_levels": int(
                            (shared >= 2).sum()
                        ),
                        "joint_support_through_both_native_H": int(eligible.sum()),
                        "deepest_shared_pressure_range_dbar": [
                            float(actual_p.min()),
                            float(actual_p.max()),
                        ]
                        if len(actual_p)
                        else None,
                    }
                records[label][basin] = row
        metadata = {
            "levels": len(pressure),
            "pressure_range_dbar": [float(pressure[0]), float(pressure[-1])],
            "profile_samples_checked": "Mapped static T/SP means plus first/last reconstructed months only, not a claim of full-time shear-quality certification",
            "temperature_attributes": traw.ARGO_TEMPERATURE_MEAN.attrs,
            "salinity_attributes": sraw.ARGO_SALINITY_MEAN.attrs,
            "source_time_units": traw.TIME.attrs["units"],
            "source_time_handling": "Existing monthly_coordinates; decode_times=False for the known non-CF months-since encoding",
            "density_qualification": "Conditional original in-situ ITS-90/PSS78 convention; nonlinear EOS means density of mean T/SP is not certified mean density",
            "absolute_reference_velocity_available_in_T_SP": False,
            "velocity_field_created": False,
        }
    flow = {}
    with xr.open_dataset(
        root / "data/processed/mean_circulation_era5_1979_2025.nc"
    ) as old:
        for h in ["north", "south"]:
            with xr.open_dataset(
                root / f"data/processed/cnes_cls22_candidate/supplied_{h}_native.nc"
            ) as d:
                base = old.sel(latitude=d.latitude, longitude=d.longitude)
                valid = (
                    d.vector.values.astype(bool)
                    & np.isfinite(d.M_total_x.values)
                    & np.isfinite(base.M_x.values)
                    & np.isfinite(base.M_y.values)
                )
                errors = {}
                for axis, velocity, ek in [
                    ("x", "u_geo", "M_x"),
                    ("y", "v_geo", "M_y"),
                ]:
                    expected = d.H.values * d[velocity].values
                    np.testing.assert_allclose(
                        d["M_geo_" + axis].values[valid],
                        expected[valid],
                        atol=2e-12,
                        rtol=2e-12,
                    )
                    expected = expected + base[ek].values
                    np.testing.assert_allclose(
                        d["M_total_" + axis].values[valid],
                        expected[valid],
                        atol=2e-12,
                        rtol=2e-12,
                    )
                    errors[axis] = float(
                        abs(d["M_total_" + axis].values[valid] - expected[valid]).max()
                    )
                flow[h] = {
                    "checked_native_cells": int(valid.sum()),
                    "maximum_transport_product_error_m2_s": errors,
                    "implemented": "M_geo=H*u_geo(surface proxy); M_total=M_geo+original depth-integrated mean Ekman. Layer uniformity of geostrophic velocity is an unverified approximation.",
                }
    with xr.open_dataset(root / "data/raw/mdt_cnes_cls22_global.nc") as d:
        source = {
            "velocity_dimensions": {k: list(d[k].dims) for k in ["u", "v"]},
            "velocity_units": {k: d[k].attrs.get("units") for k in ["u", "v"]},
            "velocity_error_units": {
                k: d[k].attrs.get("units") for k in ["err_u", "err_v"]
            },
            "vertical_coordinate_present": any(
                k.lower() in ["depth", "pressure"] for k in d.variables
            ),
        }
    save(
        out / "hydrography_capability.json",
        {
            "metadata": metadata,
            "regimes": records,
            "source_fingerprints": {
                str(tpath.relative_to(root)): checksum(tpath),
                str(spath.relative_to(root)): checksum(spath),
            },
            "qualification": "Relative geostrophic shear requires hydrostatic/geostrophic assumptions, horizontal density gradients and compatible pressure surfaces. Deepest shared levels are coverage descriptors, NOT an assumed zero-flow datum or a constructed velocity field. Absolute velocity requires an independent reference and matching epoch/vertical representativeness; vertical v-temperature-gradient covariance remains unverified.",
        },
    )
    save(
        out / "mean_flow_audit.json",
        {
            "native_product_identities": flow,
            "CNES_metadata": source,
            "fixed_layer_depth_average_certified": False,
            "new_circulation_implemented": False,
            "temperature_velocity_gradient_product_certified": False,
        },
    )
    return {
        "capability_audit_complete": True,
        "velocity_reference_present": False,
        "circulation_field_created": False,
    }


def context_comparison(root):
    from ssta_model.analysis import variability as stat
    from ssta_model.analysis.transport_representativeness import (
        analytic_gradient_resolution,
    )
    from ssta_model.physics.ekman_mean_gradient import spherical_gradient

    out = root / DESTINATION
    archive(root, "context_comparison")
    geom, cells, area, groups, W, R = common_geometry(root)
    P, complete, covered = lift_operator(W, geom["area"] * geom["depth"])
    with xr.open_dataset(
        root
        / "data/processed/argo_fixed_layer/potential_temperature/argo_fixed_layer_potential_temperature.nc"
    ) as d:
        months = d.time.values.astype("datetime64[M]")
        ii = stat.calendar_window(months, "2008-02", 60)
        obs = d.theta_prime_candidate.values.reshape(180, -1)[ii][:, cells]
        lat = d.latitude.values
        lon = d.longitude.values
        observed_times = d.time.values[ii]
    with xr.open_dataset(out / "observed_omission_fields.nc") as d:
        mask = d.primary_support.values.astype(bool)
    common_values = {"Argo_mapped": obs}
    times = {"Argo_mapped": observed_times}
    for case, folder in CASES.items():
        with xr.open_dataset(
            root
            / "runs/scientific_analysis"
            / folder
            / "response"
            / f"{case}_common_grid.nc"
        ) as d:
            np.testing.assert_array_equal(d.cell.values, cells)
            common_values[case] = d.temperature_anomaly.values
            times[case] = d.time.values
    gradient = {}
    roundtrip = {}
    for name, x in common_values.items():
        lifted = strict_apply(P, x)
        lifted[:, ~complete] = np.nan
        back = strict_apply(R, lifted)
        roundtrip[name] = back - x
        grad = np.full((len(x), len(cells)), np.nan)
        for i, values in enumerate(x):
            field = np.full((len(lat), len(lon)), np.nan)
            field.ravel()[cells] = values
            gx, gy = spherical_gradient(field, lat, lon, np.isfinite(field))
            grad[i] = np.hypot(gx, gy).ravel()[cells]
        gradient[name] = grad
    shared = mask.copy()
    for grad in gradient.values():
        shared &= np.isfinite(grad).all(0)
    records = {}
    for group, u in groups.items():
        u = u & shared
        if not u.any():
            continue
        records[group] = {}
        for name, x in common_values.items():
            records[group][name] = {
                "RMS_1degree_gradient_K_m": float(
                    np.sqrt(
                        np.average(
                            np.mean(gradient[name][:, u] ** 2, 0), weights=area[u]
                        )
                    )
                ),
                "roundtrip_RMS_K": float(
                    np.sqrt(
                        np.average(
                            np.mean(roundtrip[name][:, u] ** 2, 0), weights=area[u]
                        )
                    )
                ),
                "samples": len(x),
                "footprints": int(u.sum()),
                "physical_time_bounds": [str(times[name][0]), str(times[name][-1])],
            }
    with xr.open_dataset(root / PRIOR / "residual_products.nc") as d:
        bounds = d.time_bounds.values
        keep = (bounds[:, 0] >= np.datetime64("2008-02-01")) & (
            bounds[:, 1] <= np.datetime64("2013-02-01")
        )
        duration = d.interval_days.values[keep]
        r = d.B.values[keep]
        observed_record = {
            g: weighted_moments(r[:, u & mask], duration, area[u & mask])
            | {"samples": int(keep.sum())}
            for g, u in groups.items()
            if (u & mask).any()
        }
    save(
        out / "observation_model_smoothness.json",
        {
            "groups": records,
            "qualification": "Same original footprint grid/gradient support, but Argo monthly mapped estimates and model month-end states are different measurements. Structural comparison, not pointwise skill, an uncertainty bound or an error scaling/correction.",
        },
    )
    save(
        out / "matched_observed_discrepancy.json",
        {
            "groups": observed_record,
            "intervals": int(keep.sum()),
            "qualification": "Observed midpoint gaps differ from the60 actual model calendar intervals; report both counts/definitions, never subtract benchmark errors from these observed residuals.",
        },
    )
    save(
        out / "analytic_gradient_resolution.json",
        {
            "controlled_test": analytic_gradient_resolution(),
            "qualification": "Smooth unit-amplitude sin(longitude) at45degrees, two samplings in one test. Constrains derivative truncation only, not lifted sharp gradients or nonlinear MUSCL errors.",
        },
    )
    # Correct metadata only; first monthly-series files remain immutable evidence.
    corrections = {}
    for case in CASES:
        source = out / f"{case}_monthly_region_errors.json"
        record = read(source)
        for group, variants in record["regions"].items():
            for name, row in variants.items():
                row["equal_footprint_RMS_K_day"] = row.pop("area_RMS_K_day")
        record["metadata_correction"] = (
            "Original area_RMS label was inaccurate: values are equal-footprint RMS. Formal published summary statistics are duration/physical-area weighted and unaffected; signed regional means already correctly area weighted."
        )
        dest = out / f"{case}_monthly_region_errors_corrected.json"
        save(dest, record)
        corrections[source.name] = {
            "original_sha256": checksum(source),
            "corrected_metadata_file": dest.name,
            "numerical_values_changed": False,
        }
    save(out / "monthly_series_metadata_correction.json", corrections)
    return {
        "complete": True,
        "matched_observed_intervals": int(keep.sum()),
        "common_gradient_footprints": int(shared.sum()),
    }


def native_information_loss(root):
    from ssta_model.analysis.unreconstructed_response import load_states

    out = root / DESTINATION
    archive(root, "native_information_loss")
    geom, cells, area, groups, W, R = common_geometry(root)
    P, covered, _ = lift_operator(W, geom["area"] * geom["depth"])
    dominant = np.asarray(W.T.argmax(axis=1)).ravel()
    with xr.open_dataset(out / "observed_omission_fields.nc") as d:
        mask = d.primary_support.values.astype(bool)
    records = {}
    maps = {}
    minimum = 0.0
    for case, folder in CASES.items():
        full, _ = load_states(root, "runs/scientific_analysis/" + folder, case, geom)
        full = full[1:]
        common = strict_apply(R, full)
        records[case] = {}
        for name, lifted in [
            ("primary", strict_apply(P, common)),
            ("alternative", common[:, dominant]),
        ]:
            lifted[:, ~covered] = np.nan
            error = lifted - full
            sq = strict_apply(R, error * error)
            projected = strict_apply(R, error)
            delta = sq - projected**2
            minimum = min(minimum, float(np.nanmin(delta[:, mask])))
            assert minimum > -1e-13
            e = error - np.mean(error, axis=0)
            t = full - np.mean(full, axis=0)
            cov = strict_apply(R, np.mean(e * t, axis=0)[None])[0]
            variance = strict_apply(R, np.mean(e * e, axis=0)[None])[0]
            row = {}
            for group, u in groups.items():
                u = u & mask
                if not u.any():
                    continue
                row[group] = {
                    "RMS_native_lift_error_K": float(
                        np.sqrt(np.average(np.mean(sq[:, u], 0), weights=area[u]))
                    ),
                    "RMS_projected_roundtrip_error_K": float(
                        np.sqrt(
                            np.average(
                                np.mean(projected[:, u] ** 2, 0), weights=area[u]
                            )
                        )
                    ),
                    "native_error_variance_K2": float(
                        np.average(variance[u], weights=area[u])
                    ),
                    "signed_native_error_truth_covariance_K2": float(
                        np.average(cov[u], weights=area[u])
                    ),
                    "samples": 60,
                    "footprints": int(u.sum()),
                }
            records[case][name] = row
            maps[case + "_" + name + "_native_error_RMS_K"] = (
                ("cell",),
                np.where(mask, np.sqrt(np.mean(sq, axis=0)), np.nan),
            )
        del full
    write_dataset(
        xr.Dataset(
            maps,
            coords={"cell": cells},
            attrs={
                "metric": "Original overlap-volume projection of squared native reconstruction error, THEN time/area moments; not squared round-trip mean error"
            },
        ),
        out / "native_information_loss_maps.nc",
    )
    save(
        out / "native_information_loss.json",
        {
            "models": records,
            "minimum_Jensen_difference_K2": minimum,
            "qualification": "Projection can cancel native errors. Both native reconstruction loss and footprint round-trip are reported; no observational error correction.",
        },
    )
    return {"complete": True, "minimum_Jensen_difference_K2": minimum}


def figures(root):
    import matplotlib

    matplotlib.use("Agg")
    import matplotlib.pyplot as plt
    from matplotlib.colors import LogNorm

    out = root / DESTINATION
    dest = out / "figures"
    archive(root, "figures")
    dest.mkdir()
    obs = read(out / "observed_covariance_diagnosis.json")["budgets"]["B"]
    stats = read(out / "perfect_model_statistics.json")
    dense = read(out / "dense_checkpoint_diagnostics.json")
    groups = ["Global", "H_lt50", "H_50_150", "H_ge150"]
    labels = ["Common", "H<50m", "50–150m", "H≥150m"]
    fig, axes = plt.subplots(1, 3, figsize=(16, 5))
    for name, label in [
        ("original", "Original R"),
        ("without_evaluated_advection", "R + evaluated A"),
        ("without_evaluated_paired_transport", "R + evaluated A + exchange"),
    ]:
        axes[0].plot(
            labels, [obs[g][name]["RMS_K_day"] for g in groups], "o-", label=label
        )
    axes[0].set_ylabel("Duration/area-weighted RMS (K/day)")
    axes[0].legend(fontsize=8)
    for j, (name, index) in enumerate(
        [("Var(R)", 4), ("Var(A)", 1), ("2Cov(R,A)", None)]
    ):
        values = [
            obs[g]["signed_covariance_K2_day2"][index][index]
            if index is not None
            else 2 * obs[g]["signed_covariance_K2_day2"][4][1]
            for g in groups
        ]
        axes[1].bar(np.arange(4) + (j - 1) * 0.25, values, 0.25, label=name)
    axes[1].set_xticks(range(4), labels)
    axes[1].set_ylabel("Signed variance-identity terms (K/day)²")
    axes[1].legend(fontsize=8)
    with xr.open_dataset(out / "observed_omission_maps.nc") as d:
        ratio = (
            d.without_advection_variance_K2_day2.values
            / d.original_variance_K2_day2.values
        )
    with xr.open_dataset(
        root
        / "runs/scientific_analysis/o02_statistical_evaluation/common_grid_model.nc"
    ) as d:
        lat = d.latitude.values
        lon = (d.longitude.values + 180) % 360 - 180
    use = np.isfinite(ratio) & (ratio > 0)
    p = axes[2].scatter(
        lon[use], lat[use], c=ratio[use], s=2, norm=LogNorm(), cmap="viridis"
    )
    fig.colorbar(p, ax=axes[2], label="Var(R+A) / Var(R)")
    axes[2].set(xlabel="Longitude", ylabel="Latitude")
    fig.suptitle("Algebraic omissions only—not alternative circulation simulations")
    fig.tight_layout()
    for ext in ["png", "pdf"]:
        fig.savefig(dest / f"figure_1.{ext}", dpi=150)
    plt.close(fig)
    fig, axes = plt.subplots(2, 2, figsize=(13, 9))
    for case in CASES:
        axes[0, 0].plot(
            labels,
            [stats[case]["primary_temperature_roundtrip"][g]["RMS"] for g in groups],
            "o-",
            label=case,
        )
        axes[0, 1].plot(
            labels,
            [stats[case]["primary_snapshot_advection"][g]["RMS"] for g in groups],
            "o-",
            label=case + " primary",
        )
        axes[0, 1].plot(
            labels,
            [stats[case]["alternative_snapshot_advection"][g]["RMS"] for g in groups],
            "--",
            label=case + " alternative",
        )
    axes[0, 0].set_ylabel("Footprint round-trip RMS (K)")
    axes[0, 0].legend(fontsize=8)
    axes[0, 1].set_ylabel("Same-timestamp advection error RMS (K/day)")
    axes[0, 1].legend(fontsize=7)
    for name, label in [
        ("native", "Native endpoints"),
        ("primary", "Primary lift"),
        ("alternative", "Alternative lift"),
    ]:
        axes[1, 0].plot(
            list(CASES),
            [
                stats[c][name + "_artificial_budget_residual"]["H_ge150"]["RMS"]
                for c in CASES
            ],
            "o-",
            label=label,
        )
    axes[1, 0].set_ylabel("60-interval deep-H artificial residual RMS (K/day)")
    axes[1, 0].legend(fontsize=8)
    for key, label in [
        ("endpoint_minus_dense", "Endpoint minus actual half-day nodes"),
        ("dense_minus_actual", "Half-day-node versus applied increments"),
    ]:
        axes[1, 1].plot(
            list(CASES),
            [dense[c]["errors"]["advection"][key]["H_ge150"]["RMS"] for c in CASES],
            "o-",
            label=label,
        )
    axes[1, 1].set(
        yscale="log", ylabel="Two-checkpoint deep-H advection error RMS (K/day)"
    )
    axes[1, 1].legend(fontsize=7)
    fig.suptitle(
        "Perfect-model fidelity: spatial lifting versus temporal sampling; not an observed-error bound"
    )
    fig.tight_layout()
    for ext in ["png", "pdf"]:
        fig.savefig(dest / f"figure_2.{ext}", dpi=150)
    plt.close(fig)
    return {"figure_families": 2}


def final_document_versions(root):
    import hashlib

    from ssta_model.observed_budget_diagnosis import (
        final_document_versions as prior_versions,
    )

    result = prior_versions(root)
    base = "5808f42f622daf477425f25125b00c98b3657066"
    seal = read(root / PRIOR / "integrity.json")
    for path, row in result.items():
        raw = subprocess.check_output(["git", "show", base + ":" + path], cwd=root)
        digest = hashlib.sha256(raw).hexdigest()
        assert digest == seal[path]
        row["authorized_predecessors"].append({"revision": base, "sha256": digest})
        row["current_sha256"] = checksum(root / path)
        row["authorization"] = (
            "Explicit V04-G2 required maintained-document updates; only exact d306445/857309c/5808f42 predecessors, no scientific-path exemption"
        )
    return result


def verify_documents(root, records, versions):
    import hashlib

    allowed = final_document_versions(root)
    for path, expected in records.items():
        actual = checksum(root / path)
        if actual == expected:
            continue
        if path not in allowed or versions[path]["current_sha256"] != actual:
            raise ValueError("Protected input changed: " + path)
        match = [
            p
            for p in allowed[path]["authorized_predecessors"]
            if p["sha256"] == expected
        ]
        if not match:
            raise ValueError("Unknown document version: " + path)
        raw = subprocess.check_output(
            ["git", "show", match[0]["revision"] + ":" + path], cwd=root
        )
        assert hashlib.sha256(raw).hexdigest() == expected


def verify(root):
    from ssta_model.historical_transport import verify_records

    out = root / DESTINATION
    versions = read(out / "authorized_document_versions_final.json")
    for path in [
        "runs/scientific_analysis/v04f_f72_historical_forcing/preservation_before.json",
        "runs/scientific_analysis/v04f_f72_historical_forcing/integrity.json",
        PRIOR + "/integrity.json",
    ]:
        verify_documents(root, read(root / path), versions)
    verify_records(root, read(root / PRIOR / "prior_files.json"))
    verify_records(root, read(out / "prior_files.json"))
    for folder, files in [
        (PRIOR, ["source_inputs.json"]),
        (
            "runs/scientific_analysis/v04e_atmospheric_representation",
            ["forcing_inputs.json", "external_inputs.json"],
        ),
    ]:
        for file in files:
            verify_records(root, read(root / folder / file))
    verify_records(
        root, read(out / "hydrography_capability.json")["source_fingerprints"]
    )
    verify_records(root, read(out / "integrity.json"))
    for file in (out / "execution_sources").glob("*/manifest.json"):
        verify_records(file.parent, read(file))
    proof = read(out / "perfect_model_verification.json")
    assert proof["passed"]
    for case, row in proof["cases"].items():
        assert row["maximum_native_increment_closure_K"] < 3e-13
        assert row["maximum_instantaneous_paired_identity_error"] < 1e-12
        assert (
            not row["native_states_copied_to_output"]
            and not row["boundary_histories_substituted"]
        )
    assert read(out / "perfect_model_complete.json")["new_integrations"] == 0
    assert (
        read(out / "observed_covariance_diagnosis.json")[
            "maximum_variance_identity_error"
        ]
        < 1e-15
    )
    for source, correction in read(
        out / "monthly_series_metadata_correction.json"
    ).items():
        assert (
            checksum(out / source) == correction["original_sha256"]
            and not correction["numerical_values_changed"]
        )
    assert not read(out / "mean_flow_audit.json")["new_circulation_implemented"]
    prior = read(
        root / "runs/scientific_analysis/v04f_f72_historical_forcing/preflight.json"
    )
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
    return {
        "verified": True,
        "inherited_legacy_records": len(
            read(
                root
                / "runs/scientific_analysis/v04f_f72_historical_forcing/preservation_before.json"
            )
        ),
        "parent_G_sealed_records": len(read(root / PRIOR / "integrity.json")),
        "new_sealed_records": len(read(out / "integrity.json")),
        "new_integrations": 0,
        "model_cases": ["B0", "F0", "D0"],
        "model_intervals_each": 60,
        "observed_intervals": 179,
        "globetest_unchanged": True,
        "exact_historical_document_versions_verified": True,
    }
