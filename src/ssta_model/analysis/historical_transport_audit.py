"""S03: read-only historical-source, face-budget and local-response audit."""

import json
from pathlib import Path

import numpy as np
import xarray as xr

from ssta_model.analysis.transport_tendencies import snapshot, weighted, write_csv
from ssta_model.data.historical_transport_display import verify as verify_s02
from ssta_model.data.prepare import checksum
from ssta_model.data.preview import aggregate
from ssta_model.data.preview_history import BASELINE_MONTHS
from ssta_model.historical_transport import RHO_CP, load_context, verify_records
from ssta_model.paths import resolve_path
from ssta_model.pinned_experiments import pinned_entries, verify_pinned

DESTINATION = "runs/scientific_analysis/s03_historical_transport_audit"
CASES = ["baseline", "a", "b", "c"]


def preservation(root):
    """All existing pins plus the full S01/S02 analysis seals/products."""
    records = {}
    for entry in pinned_entries(root).values():
        for name, digest in verify_pinned(entry["path"]).items():
            records[str((entry["path"].parent / name).relative_to(root))] = digest
        records[str((entry["path"].parent / "integrity.json").relative_to(root))] = (
            checksum(entry["path"].parent / "integrity.json")
        )
    for name in ["s01_transport_tendencies", "s02_historical_transport"]:
        folder = root / "runs/scientific_analysis" / name
        report = json.loads((folder / "provenance.json").read_text())
        for file, digest in report["products"].items():
            records[str((folder / file).relative_to(root))] = digest
        records[str((folder / "provenance.json").relative_to(root))] = checksum(
            folder / "provenance.json"
        )
    verify_records(root, records)
    return records


def duration_seconds():
    months = BASELINE_MONTHS[1:]
    return (
        (months + 1).astype("datetime64[s]") - months.astype("datetime64[s]")
    ).astype(float)


def face_decomposition(grid, tracer, boundary):
    """Actual shared face traces, gradient contributions and raw flux/correction."""
    t = np.asarray(tracer)
    q = grid.reconstructed_faces(t, (np.asarray(boundary),))
    categories = np.full(len(q), 0, int)
    categories[grid.open] = np.where(grid.outward < 0, 1, 2)
    names = ["shared", "open_inflow", "open_outflow"]
    fields = {name: np.zeros(len(t)) for name in names}
    raw = np.zeros(len(t))
    for has, cell, sign in [
        (grid.has_left, grid.left, -1),
        (grid.has_right, grid.right, 1),
    ]:
        ids = cell[has]
        flux = sign * grid.flux[has]
        raw += np.bincount(ids, weights=flux * q[has], minlength=len(t)) / grid.volume
        contribution = flux * (q[has] - t[ids]) / grid.volume[ids]
        for c, name in enumerate(names):
            use = categories[has] == c
            fields[name] += np.bincount(
                ids[use], weights=contribution[use], minlength=len(t)
            )
    fields["divergence_correction"] = grid.divergence * t / grid.volume
    fields["raw_flux"] = raw
    fields["total"] = sum(fields[name] for name in names)
    expected, _ = grid.rhs(t, (boundary,))
    np.testing.assert_allclose(fields["total"], expected, rtol=1e-12, atol=1e-18)
    np.testing.assert_allclose(
        raw + fields["divergence_correction"], expected, rtol=1e-12, atol=1e-18
    )
    return fields, q, categories


def source_statistics(source, seconds):
    mean = source.mean(axis=0)
    fluctuation = source - mean
    fft = np.fft.rfft(fluctuation, axis=0)
    power = abs(fft) ** 2
    factors = np.full(len(power), 2.0)
    factors[[0, -1]] = 1
    frequency = np.fft.rfftfreq(len(source))
    low = (frequency > 0) & (frequency <= 1 / 12)
    denom = (power[1:] * factors[1:, None]).sum(axis=0)
    fraction = np.full_like(mean, np.nan)
    np.divide(
        (power[low] * factors[low, None]).sum(axis=0),
        denom,
        out=fraction,
        where=denom > 0,
    )
    a, b = source[:-1], source[1:]
    ac, bc = a - a.mean(axis=0), b - b.mean(axis=0)
    sd = np.sqrt(np.sum(ac * ac, axis=0) * np.sum(bc * bc, axis=0))
    lag = np.full_like(mean, np.nan)
    np.divide(np.sum(ac * bc, axis=0), sd, out=lag, where=sd > 0)
    return dict(
        mean=mean,
        std=source.std(axis=0),
        rms=np.sqrt(np.mean(source * source, axis=0)),
        minimum=source.min(axis=0),
        maximum=source.max(axis=0),
        cumulative_signed=(source * seconds[:, None]).sum(axis=0),
        cumulative_absolute=(abs(source) * seconds[:, None]).sum(axis=0),
        mean_component_cumulative=mean * seconds.sum(),
        varying_component_cumulative=(fluctuation * seconds[:, None]).sum(axis=0),
        lag_one=lag,
        annual_and_longer_variance_fraction=fraction,
    )


def historical_grid(root, context, h):
    """Original volume mapping, retaining missing native wet-child support."""
    data = context["hemispheres"][h]["data"]
    with xr.open_dataset(resolve_path(root, f"data/processed/{h}_era5_ssta.nc")) as era:
        with xr.open_dataset(
            resolve_path(root, "data/processed/mean_circulation_era5_1979_2025.nc")
        ) as circulation:
            native = circulation.sel(latitude=era.latitude).load()
        active = native.model_active.values == 1
        mass = np.where(active, native.model_cell_area.values * native.H.values, 0)
        mapping = data["native_mapping"]
        months = era.time.values.astype("datetime64[M]")
        indices = np.searchsorted(months, BASELINE_MONTHS)
        if not np.array_equal(months[indices], BASELINE_MONTHS):
            raise ValueError("Historical audit calendar differs")
        fields = []
        for i in indices:
            field = era.sst_anomaly.isel(time=int(i)).values
            valid = active & np.isfinite(field)
            result = aggregate(field, mass, mapping, data["active"].shape, valid)
            missing = (
                np.bincount(mapping[active & ~valid], minlength=result.size).reshape(
                    result.shape
                )
                > 0
            )
            result[missing] = np.nan
            fields.append(result)
        velocities = []
        for name in ["u", "v"]:
            value = native[f"{name}_geo"].values + native[f"{name}_Ek"].values
            velocities.append(
                aggregate(
                    value,
                    mass,
                    mapping,
                    data["active"].shape,
                    active & np.isfinite(value),
                )
            )
    return np.array(fields), velocities


def select_locations(grid, data, states, speed, interior, h):
    idx = grid.active
    max_a = np.max(abs(states["a"][1:].reshape(60, -1)[:, idx]), axis=0)
    max_c = np.max(abs(states["c"][1:].reshape(60, -1)[:, idx]), axis=0)
    selections = []
    if h == "north":
        y = np.flatnonzero(data["latitude"] == 36.125)
        x = np.flatnonzero(np.isclose((data["longitude"] + 180) % 360 - 180, -73.375))
        if len(y) != 1 or len(x) != 1:
            raise ValueError("Principal extreme coordinates missing")
        selections.append(("principal_extreme", int(y[0] * grid.shape[1] + x[0])))
        for dy in range(-2, 3):
            for dx in range(-2, 3):
                native_id = int(
                    (y[0] + dy) * grid.shape[1] + (x[0] + dx) % grid.shape[1]
                )
                if native_id in idx and (dy or dx):
                    selections.append(("principal_5x5_window", native_id))
    for case in ["a", "c"]:
        values = states[case][1:].reshape(60, -1)[:, idx]
        for kind, mask, sign in [
            ("positive", np.ones(len(idx), bool), 1),
            ("negative", np.ones(len(idx), bool), -1),
            ("interior_absolute", interior, 0),
        ]:
            score = (
                values.max(axis=0)
                if sign == 1
                else -values.min(axis=0)
                if sign == -1
                else abs(values).max(axis=0)
            )
            winner = np.argmax(np.where(mask, score, -np.inf))
            selections.append((case + "_" + kind, int(idx[winner])))
    quiet = (max_a < 3) & (max_c < 3) & np.isfinite(speed)
    if quiet.any():
        selections.append(
            (
                "strong_flow_without_3K_extreme",
                int(idx[np.argmax(np.where(quiet, speed, -np.inf))]),
            )
        )
    boundary = ~interior
    order = np.flatnonzero(boundary)[np.argsort(max_c[boundary])]
    if len(order):
        selections.append(
            ("representative_boundary_median", int(idx[order[len(order) // 2]]))
        )
    # The principal surrounding 5x5 index window is retained separately, not used
    # to replace the deliberately diverse representative-cell selection.
    return selections


def run(root):
    root = Path(root)
    output = root / DESTINATION
    if output.exists():
        raise FileExistsError("Existing S03 audit preserved")
    verify_s02(root)
    before = preservation(root)
    context = load_context(root)
    seconds = duration_seconds()
    if seconds.sum() != 1826 * 86400:
        raise ValueError("Five-year duration differs")
    series, faces, locations, domain, balance = [], [], [], [], []
    datasets = []
    for h, item in context["hemispheres"].items():
        print("Auditing " + h, flush=True)
        data, grid = item["data"], item["grid"]
        idx = grid.active
        states = {"baseline": item["baseline"].sst_anomaly.values}
        for case in ["a", "b", "c"]:
            with xr.open_dataset(
                root / f"runs/pinned_experiments/s02_{case}/model/{h}.nc"
            ) as ds:
                states[case] = ds.sst_anomaly.values
        with xr.open_dataset(
            root
            / f"runs/scientific_analysis/s01_transport_tendencies/{h}_diagnostics.nc"
        ) as ds:
            interior = ds.interior.values.astype(bool)
            speed = ds.speed.values
        observed, velocities = historical_grid(root, context, h)
        np.testing.assert_array_equal(
            observed[1:].reshape(60, -1)[:, idx],
            item["original"].historical_temperature.values,
        )
        selections = select_locations(grid, data, states, speed, interior, h)
        unique = sorted({i for _, i in selections})
        lookup = {i: j for j, i in enumerate(idx)}
        rate = item["original"].paired_lambda.values
        area = data["area"].ravel()[idx]
        depth = data["H"].ravel()[idx]
        gamma = 16.072239642825945
        tau_gamma = RHO_CP * depth / gamma
        tau_local = 1 / (1 / tau_gamma + rate)
        source = item["original"].historical_tendency.values[:, 0]
        stats = source_statistics(source, seconds)
        maps = {
            name: np.empty_like(source)
            for name in [
                "shared",
                "open_inflow",
                "open_outflow",
                "divergence_correction",
                "raw_flux",
                "counterfactual_historical_boundary",
                "counterfactual_difference",
            ]
        }
        residual = 0.0
        internal_counterfactual_change = 0.0
        for native_id in unique:
            j = lookup[native_id]
            y, x = np.unravel_index(native_id, grid.shape)
            tags = [tag for tag, i in selections if i == native_id]
            row = dict(
                id=h + "_" + str(native_id),
                hemisphere=h,
                native_index=native_id,
                latitude=float(data["latitude"][y]),
                longitude=float((data["longitude"][x] + 180) % 360 - 180),
                selection="; ".join(tags),
                interior=bool(interior[j]),
                boundary_adjacent=bool(
                    item["exchange"]["boundary_adjacent"].ravel()[native_id]
                ),
                H_m=float(depth[j]),
                speed_m_s=float(speed[j]),
                u_mean_m_s=float(velocities[0].ravel()[native_id]),
                v_mean_m_s=float(velocities[1].ravel()[native_id]),
                lambda_s_1=float(rate[j]),
                tau_gamma_days=float(tau_gamma[j] / 86400),
                tau_local_days=float(tau_local[j] / 86400),
                source_mean_K_day=float(stats["mean"][j] * 86400),
                source_rms_K_day=float(stats["rms"][j] * 86400),
                source_lag_one=float(stats["lag_one"][j]),
                source_cumulative_K=float(stats["cumulative_signed"][j]),
                mean_source_equilibrium_A_K=float(stats["mean"][j] * tau_local[j]),
                mean_source_equilibrium_C_K=float(stats["mean"][j] * tau_gamma[j]),
            )
            locations.append(row)
        for i in range(1, 61):
            control = item["baseline"].control_boundary.values[i].ravel()
            boundary = 0.5 * (
                control[grid.native_left[grid.open]]
                + control[grid.native_right[grid.open]]
            )
            tracer = observed[i].ravel()[idx]
            decomposition, q, categories = face_decomposition(grid, tracer, boundary)
            residual = max(
                residual, float(np.max(abs(decomposition["total"] - source[i - 1])))
            )
            np.testing.assert_allclose(
                decomposition["total"], source[i - 1], rtol=1e-12, atol=1e-18
            )
            alternative = 0.5 * (
                observed[i].ravel()[grid.native_left[grid.open]]
                + observed[i].ravel()[grid.native_right[grid.open]]
            )
            alt, _ = snapshot(grid, observed[i], alternative, rate)
            # Fixed historical core tracers: prescribed exterior g is absent from
            # internal MC slopes in this implementation (zero-slope edge fallback).
            qa = grid.reconstructed_faces(
                tracer, (np.where(np.isfinite(alternative), alternative, 0),)
            )
            internal_counterfactual_change = max(
                internal_counterfactual_change,
                float(np.max(abs(qa[~grid.open] - q[~grid.open]))),
            )
            for name in [
                "shared",
                "open_inflow",
                "open_outflow",
                "divergence_correction",
                "raw_flux",
            ]:
                maps[name][i - 1] = decomposition[name]
            maps["counterfactual_historical_boundary"][i - 1] = alt[0]
            maps["counterfactual_difference"][i - 1] = alt[0] - source[i - 1]
            for native_id in unique:
                j = lookup[native_id]
                for f in np.flatnonzero((grid.left == j) | (grid.right == j)):
                    outward = grid.flux[f] if grid.left[f] == j else -grid.flux[f]
                    neighbour = (
                        grid.native_right[f]
                        if grid.left[f] == j
                        else grid.native_left[f]
                    )
                    g = (
                        boundary[np.flatnonzero(np.flatnonzero(grid.open) == f)[0]]
                        if grid.open[f]
                        else np.nan
                    )
                    faces.append(
                        dict(
                            id=h + "_" + str(native_id),
                            month=str(BASELINE_MONTHS[i]),
                            face=int(f),
                            axis="east_west" if grid.axis[f] == 0 else "north_south",
                            category=["shared", "open_inflow", "open_outflow"][
                                categories[f]
                            ],
                            outward_m3_s=float(outward),
                            historical_cell_K=float(tracer[j]),
                            face_tracer_K=float(q[f]),
                            prescribed_control_boundary_K=float(g),
                            adjacent_historical_K=float(observed[i].ravel()[neighbour]),
                            gradient_contribution_K_day=float(
                                -outward * (q[f] - tracer[j]) / grid.volume[j] * 86400
                            ),
                        )
                    )
            forcing = np.einsum(
                "k,kij->ij", context["history"][h + "_pcs"][i], data["beta"]
            ) / (RHO_CP * data["H"])
            ekman = item["baseline"].ekman_mean_gradient_forcing.values[i] / (
                RHO_CP * data["H"]
            )
            geometry = item["geometry"]
            mass = (data["area"] * data["H"]).ravel()[geometry.active]
            for case, state in states.items():
                field = state[i]
                prog, _ = snapshot(grid, field, boundary, rate)
                pooled = geometry.reduce(field, mass) / geometry.mass
                diffusion = geometry.expand(
                    -1000 * geometry.exchange(pooled) / geometry.mass
                )
                for native_id in unique:
                    j = lookup[native_id]
                    theta = float(field.ravel()[native_id])
                    series.append(
                        dict(
                            id=h + "_" + str(native_id),
                            experiment=case,
                            month=str(BASELINE_MONTHS[i]),
                            temperature_K=theta,
                            historical_temperature_K=float(tracer[j]),
                            historical_advection_K_day=float(source[i - 1, j] * 86400),
                            prognostic_advection_K_day=float(prog[0, j] * 86400),
                            historical_obduction_K_day=float(
                                item["original"].historical_tendency.values[i - 1, 1, j]
                                * 86400
                            ),
                            prognostic_obduction_K_day=float(-rate[j] * theta * 86400),
                            atmospheric_K_day=float(forcing.ravel()[native_id] * 86400),
                            ekman_K_day=float(ekman.ravel()[native_id] * 86400),
                            surface_damping_K_day=float(-theta / tau_gamma[j] * 86400),
                            diffusion_snapshot_K_day=float(
                                diffusion.ravel()[native_id] * 86400
                            ),
                            elapsed_seconds=float(seconds[i - 1]),
                            exact_cumulative_historical_advection_K=float(
                                np.sum(source[:i, j] * seconds[:i])
                            ),
                            open_inflow_K_day=float(
                                decomposition["open_inflow"][j] * 86400
                            ),
                            shared_faces_K_day=float(
                                decomposition["shared"][j] * 86400
                            ),
                            historical_boundary_counterfactual_K_day=float(
                                alt[0, j] * 86400
                            ),
                        )
                    )
        for native_id in unique:
            for case, state in states.items():
                initial = {key: np.nan for key in series[-1]}
                initial.update(
                    id=h + "_" + str(native_id),
                    experiment=case,
                    month="1979-01",
                    temperature_K=float(state[0].ravel()[native_id]),
                    historical_temperature_K=float(observed[0].ravel()[native_id]),
                    elapsed_seconds=0.0,
                    exact_cumulative_historical_advection_K=0.0,
                )
                series.append(initial)
        # Recheck source energy, calendar, recorded heat closure and actual saved
        # heat-content changes, independently of local endpoint diagnostics.
        for case in ["a", "b", "c"]:
            budgets = json.loads(
                (root / f"runs/pinned_experiments/s02_{case}/budgets.json").read_text()
            )[h]
            for i, b in enumerate(budgets, start=1):
                if case in ["a", "c"] and any(
                    b.get(k, 0) != 0
                    for k in [
                        "advection_external_outward_K_m3",
                        "advection_divergence_correction_K_m3",
                    ]
                ):
                    raise ValueError(
                        "Historical advection did not replace prognostic advection"
                    )
                if case in ["b", "c"] and b.get("obduction_damping_J", 0) != 0:
                    raise ValueError(
                        "Historical obduction did not replace prognostic relaxation"
                    )
                if b["month"] != str(BASELINE_MONTHS[i]):
                    raise ValueError("S02 source alignment differs")
                for p, name in enumerate(["advection", "obduction"]):
                    if (
                        case in ["a", "c"]
                        if name == "advection"
                        else case in ["b", "c"]
                    ):
                        original = item["original"].historical_tendency.values[i - 1, p]
                        expected = (
                            RHO_CP * seconds[i - 1] * np.sum(grid.volume * original)
                        )
                        scale = max(
                            RHO_CP
                            * seconds[i - 1]
                            * np.sum(abs(grid.volume * original)),
                            1,
                        )
                        error = abs(expected - b["prescribed_" + name + "_J"]) / scale
                        if error > 1e-12:
                            raise ValueError("S03 source-energy verification failed")
                        balance.append(
                            dict(
                                experiment=case,
                                hemisphere=h,
                                month=b["month"],
                                process=name,
                                prescribed_energy_relative_error=float(error),
                                monthly_heat_relative_error=b[
                                    "whole_step_relative_budget"
                                ],
                            )
                        )
                active = data["active"]
                volume = (data["area"] * data["H"])[active]
                change = RHO_CP * np.sum(
                    volume * (states[case][i, active] - states[case][i - 1, active])
                )
                scale = max(RHO_CP * b["whole_step_budget_scale_K_m3"], 1)
                if abs(change - b["heat_content_change_J"]) / scale > 1e-12:
                    raise ValueError("Saved heat change differs from ledger")
                terms = [
                    "atmospheric_forcing_J",
                    "ekman_mean_gradient_J",
                    "air_sea_damping_J",
                    "horizontal_diffusion_J",
                    "obduction_damping_J",
                    "prescribed_advection_J",
                    "prescribed_obduction_J",
                    "horizontal_advective_flux_J",
                    "advection_divergence_correction_J",
                ]
                if abs(change - sum(b.get(k, 0) for k in terms)) / scale > 1e-8:
                    raise ValueError("S03 heat-budget verification failed")
        for scope, mask in [
            ("supported", np.ones(len(idx), bool)),
            ("interior", interior),
            ("boundary_influenced", ~interior),
        ]:
            w = np.broadcast_to(area, source.shape) * mask
            for name, value in [
                ("total", source),
                *[
                    (k, maps[k])
                    for k in [
                        "shared",
                        "open_inflow",
                        "open_outflow",
                        "counterfactual_historical_boundary",
                        "counterfactual_difference",
                    ]
                ],
            ]:
                domain.append(
                    dict(
                        hemisphere=h,
                        scope=scope,
                        component=name,
                        mean_K_day=weighted(value, w) * 86400,
                        rms_K_day=np.sqrt(weighted(value**2, w)) * 86400,
                        cumulative_signed_energy_J=float(
                            RHO_CP
                            * np.nansum(
                                value[:, mask] * grid.volume[mask] * seconds[:, None]
                            )
                        ),
                        mean_absolute_K_day=weighted(abs(value), w) * 86400,
                    )
                )
        yy, xx = np.unravel_index(idx, grid.shape)
        ds = xr.Dataset(
            {
                **{name: (("time", "cell"), value) for name, value in maps.items()},
                **{name: ("cell", value) for name, value in stats.items()},
                "historical_advection": (("time", "cell"), source),
                "cumulative": (
                    ("time", "cell"),
                    np.cumsum(source * seconds[:, None], axis=0),
                ),
                "calendar_month_mean": (
                    ("calendar_month", "cell"),
                    np.stack(
                        [
                            source[
                                (BASELINE_MONTHS[1:].astype(int) % 12 + 1) == m
                            ].mean(axis=0)
                            for m in range(1, 13)
                        ]
                    ),
                ),
                "tau_gamma": ("cell", tau_gamma),
                "tau_local_A": ("cell", tau_local),
                "equilibrium_mean_source_A": ("cell", stats["mean"] * tau_local),
                "equilibrium_mean_source_C": ("cell", stats["mean"] * tau_gamma),
                "H": ("cell", depth),
                "area": ("cell", area),
                "speed": ("cell", speed),
                "paired_lambda": ("cell", rate),
                "interior": ("cell", interior.astype("i1")),
                "native_index": ("cell", idx),
                "maximum_absolute_A": (
                    "cell",
                    abs(states["a"][1:].reshape(60, -1)[:, idx]).max(axis=0),
                ),
                "maximum_absolute_C": (
                    "cell",
                    abs(states["c"][1:].reshape(60, -1)[:, idx]).max(axis=0),
                ),
            },
            coords={
                "time": (BASELINE_MONTHS[1:] + 1).astype("datetime64[ns]"),
                "month": ("time", BASELINE_MONTHS[1:].astype(str)),
                "cell": np.arange(len(idx)),
                "latitude": ("cell", data["latitude"][yy]),
                "longitude": ("cell", data["longitude"][xx]),
                "calendar_month": np.arange(1, 13),
            },
            attrs={
                "statistics": "Equal months; cumulative quantities use actual calendar seconds",
                "local_processes": "Saved-state snapshots, not exact local integrated process budgets",
                "counterfactual": "Historical-consistent boundary face averages; no integration; original topology and MC policy retained",
                "maximum_absolute_reconstruction_error_K_s": residual,
                "internal_face_trace_change_under_boundary_counterfactual_K": internal_counterfactual_change,
            },
        )
        for k in ds.data_vars:
            ds[k].attrs["units"] = (
                "K"
                if k.startswith(
                    (
                        "cumulative",
                        "mean_component_cumulative",
                        "varying_component_cumulative",
                        "equilibrium",
                        "maximum_absolute",
                    )
                )
                else "s"
                if k.startswith("tau_")
                else "1"
                if k
                in [
                    "lag_one",
                    "annual_and_longer_variance_fraction",
                    "interior",
                    "native_index",
                ]
                else "m"
                if k == "H"
                else "m2"
                if k == "area"
                else "m s-1"
                if k == "speed"
                else "s-1"
                if k == "paired_lambda"
                else "K s-1"
            )
        datasets.append((h, ds))
    output.mkdir(parents=True, exist_ok=False)
    for h, ds in datasets:
        ds.to_netcdf(
            output / f"{h}_audit.nc",
            encoding={k: {"zlib": True, "complevel": 4} for k in ds.data_vars},
        )
    for name, rows in [
        ("locations", locations),
        ("local_series", series),
        ("selected_faces", faces),
        ("domain_face_statistics", domain),
        ("source_energy_checks", balance),
    ]:
        write_csv(output / f"{name}.csv", rows)
    verify_records(root, before)
    report = dict(
        schema="s03-v1",
        s04_gate="passed: no unresolved unit, alignment, replacement or conservation error identified",
        protected_before=before,
        protected_files_unchanged=len(before),
        maximum_source_energy_relative_error=max(
            r["prescribed_energy_relative_error"] for r in balance
        ),
        maximum_monthly_heat_relative_error=max(
            r["monthly_heat_relative_error"] for r in balance
        ),
        principal=next(r for r in locations if "principal_extreme" in r["selection"]),
        source_code_sha256=checksum(Path(__file__)),
    )
    from ssta_model.analysis.historical_transport_audit_figures import figures

    figures(datasets, locations, series, faces, output)
    report["products"] = {p.name: checksum(p) for p in output.iterdir() if p.is_file()}
    (output / "provenance.json").write_text(
        json.dumps(report, indent=2, allow_nan=False)
    )
    print(
        json.dumps(
            {
                k: v
                for k, v in report.items()
                if k not in ["protected_before", "products"]
            },
            indent=2,
        ),
        flush=True,
    )
    return report
