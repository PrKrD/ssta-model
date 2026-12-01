"""N01 common-support temporal, mechanism, control and performance diagnostics."""

import csv
import json
from pathlib import Path

import numpy as np
import xarray as xr

from ssta_model.analysis.historical_transport import region_cells
from ssta_model.analysis.transport_tendencies import weighted, write_csv
from ssta_model.boundary_consistency import (
    difference_statistics,
    gradient_magnitude,
    write_json,
)
from ssta_model.data.prepare import checksum
from ssta_model.data.preview_history import BASELINE_MONTHS
from ssta_model.historical_transport import RHO_CP, load_context, verify_records
from ssta_model.numerical_convergence import DESTINATION, S01, config

REGIONS = ["North Atlantic", "North Pacific", "South Atlantic", "Southern Indian Ocean"]
ENERGIES = [
    "atmospheric_forcing_J",
    "ekman_mean_gradient_J",
    "air_sea_damping_J",
    "obduction_damping_J",
    "horizontal_diffusion_J",
    "horizontal_advective_flux_J",
    "advection_divergence_correction_J",
    "heat_content_change_J",
]


def scopes(root, item, h, first):
    data = item["data"]
    grid = item["grid"]
    active = data["active"]
    with xr.open_dataset(root / S01 / f"{h}_diagnostics.nc") as ds:
        interior = ds.interior.values == 1
        speed = ds.speed.values

    def unpack(v):
        a = np.zeros(grid.shape, bool)
        a.ravel()[grid.active] = v
        return a

    area = data["area"].ravel()[grid.active]
    from ssta_model.analysis.blended_advection import percentile

    strong = unpack(speed >= percentile(speed, area, [90])[0])
    initial = item["baseline"].sst_anomaly.values[first - 1]
    gradient = gradient_magnitude(initial, data)
    use = data["core"] & np.isfinite(gradient)
    frontal = use & (gradient >= percentile(gradient[use], data["area"][use], [90])[0])
    lat, lon = np.meshgrid(data["latitude"], data["longitude"], indexing="ij")
    return {
        "full_active": active,
        "supported": data["core"],
        "interior": unpack(interior),
        "boundary_influenced": data["core"] & ~unpack(interior),
        "strong_current_top_decile": strong,
        "frontal_top_decile": frontal,
        **{
            name: active
            & region_cells(lat.ravel(), lon.ravel(), name).reshape(grid.shape)
            for name in REGIONS
        },
    }


def read_state(folder, label):
    path = folder / f"{label}.nc"
    if not path.exists():
        return None
    with xr.open_dataset(path) as ds:
        return ds.sst_anomaly.values


def validate_case(folder, label, item, first):
    path = folder / f"{label}.nc"
    if not path.exists():
        return
    with xr.open_dataset(path) as ds:
        np.testing.assert_array_equal(
            ds.time,
            (BASELINE_MONTHS[first - 1 : first + 2] + 1).astype("datetime64[ns]"),
        )
        np.testing.assert_array_equal(
            ds.month, BASELINE_MONTHS[first - 1 : first + 2].astype(str)
        )
        np.testing.assert_array_equal(ds.latitude, item["data"]["latitude"])
        np.testing.assert_array_equal(ds.longitude, item["data"]["longitude"])
        if ds.sst_anomaly.dtype != np.dtype("f8"):
            raise ValueError("N01 trajectory must be float64")
        p = json.loads(ds.attrs["parameters_json"])
        initial = (
            item["baseline"].control_boundary.values[first - 1]
            if label.startswith("control")
            else item["baseline"].sst_anomaly.values[first - 1]
        )
        np.testing.assert_array_equal(ds.sst_anomaly.values[0], initial)
        use = item["data"]["active"]
        if not np.isfinite(ds.sst_anomaly.values[:, use]).all():
            raise ValueError("Nonfinite active N01 state")
        budgets = json.loads((folder / f"{label}_budgets.json").read_text())
        for i, b in enumerate(budgets, first):
            m = BASELINE_MONTHS[i]
            seconds = float(
                ((m + 1).astype("datetime64[s]") - m.astype("datetime64[s]"))
                / np.timedelta64(1, "s")
            )
            np.testing.assert_allclose(
                b["coupling_pieces"] * b["coupling_dt_seconds"],
                seconds,
                rtol=1e-15,
                atol=1e-9,
            )
            if b["coupling_dt_seconds"] > p["max_coupling_days"] * 86400 + 1e-9:
                raise ValueError("Coupling bound exceeded")


def compare_case(
    root, folder, item, h, first, a, b, label, rows, monthly, locations, spatial
):
    if a is None or b is None:
        return
    data = item["data"]
    area = data["area"]
    diff = a[1:] - b[1:]
    masks = scopes(root, item, h, first)
    ga = np.stack([gradient_magnitude(v, data) for v in a[1:]])
    gb = np.stack([gradient_magnitude(v, data) for v in b[1:]])
    gd = ga - gb
    for scope, mask in masks.items():
        if not mask.any():
            continue
        w = np.broadcast_to(area, diff.shape)
        use = np.broadcast_to(mask, diff.shape)
        stats = difference_statistics(diff.ravel(), w.ravel(), use.ravel())
        row = dict(
            hemisphere=h,
            first=first,
            window=str(BASELINE_MONTHS[first]),
            comparison=label,
            scope=scope,
            **stats,
            mean_absolute_K=weighted(abs(diff), w * use),
            signed_mean_K=weighted(diff, w * use),
            gradient_magnitude_difference_rms_K_100km=float(
                np.sqrt(weighted(gd * gd, w * use)) * 1e5
            ),
        )
        rows.append(row)
        z = np.where(use & np.isfinite(diff), abs(diff), -np.inf)
        t, y, x = np.unravel_index(int(np.argmax(z)), diff.shape)
        native = y * diff.shape[2] + x
        grid = item["grid"]
        ids = np.flatnonzero(grid.active == native)
        j = int(ids[0]) if len(ids) else None
        rate = float(np.nan_to_num(item["exchange"]["lambda"][y, x], nan=0))
        old_grad = gradient_magnitude(
            item["baseline"].sst_anomaly.values[first - 1], data
        )
        g = item["geometry"]
        dof = int(g.mapping[np.flatnonzero(g.active == native)[0]])
        incident = (g.left == dof) | (g.right == dof)
        locations.append(
            {
                **row,
                "forcing_month": str(BASELINE_MONTHS[first + t]),
                "timestamp": str(
                    (BASELINE_MONTHS[first + t] + 1).astype("datetime64[s]")
                ),
                "native_index": native,
                "latitude": float(data["latitude"][y]),
                "longitude": float(data["longitude"][x]),
                "signed_difference_K": float(diff[t, y, x]),
                "H_m": float(data["H"][y, x]),
                "area_m2": float(area[y, x]),
                "core": bool(data["core"][y, x]),
                "boundary_adjacent": bool(item["exchange"]["boundary_adjacent"][y, x]),
                "interior": bool(masks["interior"][y, x]),
                "initial_gradient_K_100km": float(old_grad[y, x] * 1e5)
                if np.isfinite(old_grad[y, x])
                else None,
                "surface_damping_days": float(
                    RHO_CP * data["H"][y, x] / 16.072239642825945 / 86400
                ),
                "obduction_days": None if rate == 0 else 1 / rate / 86400,
                "absolute_face_CFL_rate_s_1": None
                if j is None
                else float(grid.absolute_rate[j]),
                "diffusion_conductance_sum_m3_s": float(
                    1000 * g.conductance[incident].sum()
                ),
                "polar_cap": bool(abs(data["latitude"][y]) == 90),
            }
        )
        for t in range(2):
            monthly.append(
                dict(
                    hemisphere=h,
                    window=str(BASELINE_MONTHS[first]),
                    comparison=label,
                    scope=scope,
                    month=str(BASELINE_MONTHS[first + t]),
                    mean_coarse_K=weighted(a[t + 1], area * mask),
                    mean_fine_K=weighted(b[t + 1], area * mask),
                    signed_mean_difference_K=weighted(diff[t], area * mask),
                    heat_content_difference_J=float(
                        RHO_CP * np.sum(area[mask] * data["H"][mask] * diff[t, mask])
                    ),
                )
            )
    spatial.append((h, first, label, diff, gd))


def analyse(root):
    root = Path(root)
    output = root / DESTINATION
    folder = output / "trajectories"
    definition = json.loads((output / "definition.json").read_text())
    verify_records(
        folder,
        json.loads((output / "execution_provenance.json").read_text())["products"],
    )
    destination = output / "diagnostics"
    destination.mkdir(exist_ok=False)
    context = load_context(root)
    rows = []
    monthly = []
    locations = []
    spatial = []
    budgets = []
    performance = []
    orders = []
    states = {}
    for h, item in context["hemispheres"].items():
        for first in definition["window_first_indices"]:
            for days in [3.0, 1.0, 0.5, 0.25]:
                label = f"main_{h}_{first}_{days}"
                validate_case(folder, label, item, first)
                states[h, first, days] = read_state(folder, label)
            for coarse, fine in [
                (3.0, 1.0),
                (1.0, 0.5),
                (0.5, 0.25),
                (3.0, 0.25),
                (1.0, 0.25),
            ]:
                label = f"main_{coarse}_minus_{fine}"
                compare_case(
                    root,
                    folder,
                    item,
                    h,
                    first,
                    states[h, first, coarse],
                    states[h, first, fine],
                    label,
                    rows,
                    monthly,
                    locations,
                    spatial,
                )
                ca = json.loads(
                    (folder / f"main_{h}_{first}_{coarse}_budgets.json").read_text()
                )
                cb = json.loads(
                    (folder / f"main_{h}_{first}_{fine}_budgets.json").read_text()
                )
                if len(ca) != 2 or len(cb) != 2:
                    continue
                for i, (a, b) in enumerate(zip(ca, cb)):
                    for key in ENERGIES:
                        budgets.append(
                            dict(
                                hemisphere=h,
                                window=str(BASELINE_MONTHS[first]),
                                month=str(BASELINE_MONTHS[first + i]),
                                comparison=label,
                                process=key,
                                coarse_J=a[key],
                                fine_J=b[key],
                                difference_J=a[key] - b[key],
                            )
                        )
            for scope in scopes(root, item, h, first):
                r1 = next(
                    (
                        r
                        for r in rows
                        if r["hemisphere"] == h
                        and r["first"] == first
                        and r["comparison"] == "main_1.0_minus_0.5"
                        and r["scope"] == scope
                    ),
                    None,
                )
                r2 = next(
                    (
                        r
                        for r in rows
                        if r["hemisphere"] == h
                        and r["first"] == first
                        and r["comparison"] == "main_0.5_minus_0.25"
                        and r["scope"] == scope
                    ),
                    None,
                )
                if r1 and r2:
                    orders.append(
                        dict(
                            hemisphere=h,
                            window=str(BASELINE_MONTHS[first]),
                            scope=scope,
                            observed_order_rms=float(
                                np.log2(r1["rms_K"] / r2["rms_K"])
                            ),
                            observed_order_maximum=float(
                                np.log2(r1["maximum_K"] / r2["maximum_K"])
                            ),
                        )
                    )
        for days in [3.0, 1.0, 0.5, 0.25]:
            validate_case(folder, f"control_{h}_1_{days}", item, 1)
        for coarse, fine in [
            (3.0, 1.0),
            (1.0, 0.5),
            (0.5, 0.25),
            (3.0, 0.25),
            (1.0, 0.25),
        ]:
            compare_case(
                root,
                folder,
                item,
                h,
                1,
                read_state(folder, f"control_{h}_1_{coarse}"),
                read_state(folder, f"control_{h}_1_{fine}"),
                f"control_{coarse}_minus_{fine}",
                rows,
                monthly,
                locations,
                spatial,
            )
        compare_case(
            root,
            folder,
            item,
            h,
            1,
            read_state(folder, f"end_to_end_{h}_1_0.25"),
            states[h, 1, 0.25],
            "refined_control_effect_at_0.25",
            rows,
            monthly,
            locations,
            spatial,
        )
        compare_case(
            root,
            folder,
            item,
            h,
            1,
            item["baseline"].sst_anomaly.values[:3],
            read_state(folder, f"end_to_end_{h}_1_0.25"),
            "baseline_3_minus_end_to_end_0.25",
            rows,
            monthly,
            locations,
            spatial,
        )
        compare_case(
            root,
            folder,
            item,
            h,
            1,
            read_state(folder, f"default_{h}_1_3.0"),
            states[h, 1, 3.0],
            "default_solver_minus_tight_3.0",
            rows,
            monthly,
            locations,
            spatial,
        )
    # Aggregate full active global norms from the same two monthly samples.
    for first in definition["window_first_indices"]:
        for coarse, fine in [
            (3.0, 1.0),
            (1.0, 0.5),
            (0.5, 0.25),
            (3.0, 0.25),
            (1.0, 0.25),
        ]:
            pieces = []
            weights = []
            for h, item in context["hemispheres"].items():
                use = item["data"]["active"]
                if states[h, first, coarse] is None or states[h, first, fine] is None:
                    continue
                pieces.append(
                    (states[h, first, coarse][1:] - states[h, first, fine][1:])[
                        :, use
                    ].ravel()
                )
                weights.append(
                    np.broadcast_to(
                        item["data"]["area"][use], (2, int(use.sum()))
                    ).ravel()
                )
            if len(pieces) != 2:
                continue
            d = np.concatenate(pieces)
            w = np.concatenate(weights)
            stats = difference_statistics(d, w, np.ones(len(d), bool))
            rows.append(
                dict(
                    hemisphere="global",
                    first=first,
                    window=str(BASELINE_MONTHS[first]),
                    comparison=f"main_{coarse}_minus_{fine}",
                    scope="full_active",
                    **stats,
                    mean_absolute_K=weighted(abs(d), w),
                    signed_mean_K=weighted(d, w),
                    gradient_magnitude_difference_rms_K_100km=None,
                )
            )
    for path in folder.glob("*_performance.json"):
        performance.append(json.loads(path.read_text()))
    for h, item in context["hemispheres"].items():
        selected = [v for v in spatial if v[0] == h]
        ds = xr.Dataset(
            {
                "temperature_difference": (
                    ("comparison", "month_in_window", "latitude", "longitude"),
                    np.stack([v[3] for v in selected]),
                ),
                "gradient_magnitude_difference": (
                    ("comparison", "month_in_window", "latitude", "longitude"),
                    np.stack([v[4] for v in selected]),
                ),
            },
            coords={
                "comparison": [f"{v[1]}_{v[2]}" for v in selected],
                "month_in_window": [1, 2],
                "latitude": item["data"]["latitude"],
                "longitude": item["data"]["longitude"],
            },
            attrs={
                "interpretation": "Bounded warm-start differences; first index encoded in comparison name; no converged/exact reference assumed"
            },
        )
        ds.temperature_difference.attrs["units"] = "K"
        ds.gradient_magnitude_difference.attrs["units"] = "K m-1"
        ds.to_netcdf(
            destination / f"{h}_differences.nc",
            encoding={key: {"zlib": True, "complevel": 4} for key in ds.data_vars},
        )
    write_csv(destination / "convergence.csv", rows)
    write_csv(destination / "monthly_differences.csv", monthly)
    write_csv(destination / "maximum_locations.csv", locations)
    write_csv(destination / "budget_differences.csv", budgets)
    write_csv(destination / "observed_order.csv", orders)
    # A consistent key set also accommodates rejected trajectories.
    keys = sorted({k for r in performance for k in r})
    write_csv(
        destination / "performance.csv",
        [{k: r.get(k) for k in keys} for r in performance],
    )
    criteria = config(root)["acceptance"]
    acceptance = []
    for days in [3.0, 1.0, 0.5]:
        candidate = [r for r in rows if r["comparison"] == f"main_{days}_minus_0.25"]
        # 0.5–0.25 already appears as a uniform pair; require all six hemisphere windows.
        complete = all(
            any(
                r["hemisphere"] == h
                and r["first"] == first
                and r["scope"] == "full_active"
                for r in candidate
            )
            for h in ["north", "south"]
            for first in definition["window_first_indices"]
        )
        acceptance.append(
            {
                "days": days,
                "complete": complete,
                "all_scopes_pass": complete
                and all(
                    r[k] <= criteria[k]
                    for r in candidate
                    for k in ["rms_K", "p99_K", "maximum_K"]
                ),
                "worst_rms_K": max(r["rms_K"] for r in candidate),
                "worst_p99_K": max(r["p99_K"] for r in candidate),
                "worst_maximum_K": max(r["maximum_K"] for r in candidate),
            }
        )
    costs = []
    for days in [3.0, 1.0, 0.5, 0.25]:
        cases = [
            r
            for r in performance
            if r["label"].startswith("main_")
            and r["label"].endswith(f"_{days}")
            and r["accepted"]
        ]
        wall = sum(r["wall_seconds"] for r in cases)
        diag = sum(r["diagnostics_seconds"] for r in cases)
        costs.append(
            {
                "days": days,
                "hemisphere_windows": len(cases),
                "measured_six_month_global_core_seconds": wall,
                "measured_diagnostics_seconds": diag,
                "estimated_five_year_core_seconds": wall * 10,
                "estimated_thirty_year_core_seconds": wall * 60,
                "estimated_seventy_five_year_core_seconds": wall * 150,
                "estimated_five_year_without_scalar_diagnostics_seconds": max(
                    0, wall - diag
                )
                * 10,
            }
        )
    write_json(
        destination / "summary.json",
        {
            "acceptance_vs_finest_tested_quarter_day": acceptance,
            "cost_extrapolations": costs,
            "finest_reference_status": "0.25 day is finest tested, not independently established as exact or asymptotically converged",
            "failed_trajectory_count": sum(not r["accepted"] for r in performance),
        },
    )
    from ssta_model.analysis.numerical_convergence_figures import figures

    figures(
        root, context, definition, rows, locations, states, budgets, performance, costs
    )
    verify_records(root, json.loads((output / "preservation_before.json").read_text()))
    write_json(
        destination / "provenance.json",
        {
            "execution_provenance_sha256": checksum(
                output / "execution_provenance.json"
            ),
            "analysis_code_sha256": {
                str(Path(__file__).resolve().relative_to(root)): checksum(
                    Path(__file__)
                )
            },
            "products": {
                p.name: checksum(p) for p in destination.iterdir() if p.is_file()
            },
        },
    )
    print(json.dumps(acceptance, indent=2), flush=True)


def assess(root):
    """Append an independent assessment without changing completed diagnostics."""
    root = Path(root)
    output = root / DESTINATION
    destination = output / "assessment"
    if destination.exists() and any(destination.iterdir()):
        raise FileExistsError("Existing assessment evidence preserved")
    destination.mkdir(exist_ok=True)
    rows = list(csv.DictReader((output / "diagnostics/convergence.csv").open()))
    orders = list(csv.DictReader((output / "diagnostics/observed_order.csv").open()))
    loc = list(csv.DictReader((output / "diagnostics/maximum_locations.csv").open()))
    context = load_context(root)
    richardson = []
    for row in rows:
        if row["comparison"] != "main_0.5_minus_0.25" or row["hemisphere"] == "global":
            continue
        prior = next(
            r
            for r in rows
            if r["hemisphere"] == row["hemisphere"]
            and r["first"] == row["first"]
            and r["scope"] == row["scope"]
            and r["comparison"] == "main_1.0_minus_0.5"
        )
        for key in ["rms_K", "p99_K", "maximum_K"]:
            d1, d2 = float(prior[key]), float(row[key])
            p = np.log2(d1 / d2)
            richardson.append(
                dict(
                    hemisphere=row["hemisphere"],
                    window=row["window"],
                    scope=row["scope"],
                    metric=key,
                    observed_order=float(p),
                    estimated_quarter_day_remainder_K=float(d2 / (2**p - 1))
                    if p > 0
                    else None,
                    estimated_half_day_remainder_K=float(d2 + d2 / (2**p - 1))
                    if p > 0
                    else None,
                    interpretation="Diagnostic extrapolation only; not a rigorous bound or independent finer solve",
                )
            )
    write_csv(destination / "richardson_estimates.csv", richardson)
    augmented = []
    for row in loc:
        if row["comparison"] != "main_3.0_minus_0.25" or row["scope"] != "full_active":
            continue
        h = row["hemisphere"]
        item = context["hemispheres"][h]
        native = int(row["native_index"])
        with xr.open_dataset(root / S01 / f"{h}_diagnostics.nc") as ds:
            indices = np.flatnonzero(ds.native_index.values == native)
            speed = (
                None if not len(indices) else float(ds.speed.values[int(indices[0])])
            )
        g = item["geometry"]
        position = int(np.flatnonzero(g.active == native)[0])
        dof = int(g.mapping[position])
        incident = (g.left == dof) | (g.right == dof)
        strength = float(1000 * g.conductance[incident].sum())
        first = int(row["first"])
        y, x = np.unravel_index(native, item["grid"].shape)
        a = read_state(output / "trajectories", f"main_{h}_{first}_3.0")
        b = read_state(output / "trajectories", f"main_{h}_{first}_0.25")
        t = int(np.argmax(abs(a[1:, y, x] - b[1:, y, x]))) + 1
        augmented.append(
            {
                **row,
                "longitude_signed": float((float(row["longitude"]) + 180) % 360 - 180),
                "speed_m_s": speed,
                "coarse_temperature_K": float(a[t, y, x]),
                "quarter_day_temperature_K": float(b[t, y, x]),
                "diffusion_diagonal_timescale_days": None
                if strength == 0
                else float(g.mass[dof] / strength / 86400),
            }
        )
    write_csv(destination / "principal_numerical_cells.csv", augmented)
    perfs = [
        json.loads(p.read_text())
        for p in (output / "trajectories").glob("*_performance.json")
    ]
    solves = [
        r
        for p in (output / "trajectories").glob("*_solves.json")
        for r in json.loads(p.read_text())
    ]
    events = json.loads((output / "solver_audit/solves.json").read_text())
    audit = []
    for tol in [1e-12, 1e-13, 1e-14]:
        a = [r for r in events if r["cg_rtol"] == tol]
        audit.append(
            {
                "rtol": tol,
                "solves": len(a),
                "rejected": sum(r["rejected"] for r in a),
                "mean_iterations": float(np.mean([r["iterations"] for r in a])),
                "max_iterations": max(r["iterations"] for r in a),
                "maximum_physical_W_m2": max(r["physical_maximum_W_m2"] for r in a),
                "total_solve_seconds": sum(r["wall_seconds"] for r in a),
            }
        )
    costs = []
    main = json.loads((output / "diagnostics/summary.json").read_text())[
        "cost_extrapolations"
    ]
    for days in [3.0, 1.0, 0.5, 0.25]:
        m = next(v for v in main if v["days"] == days)
        controls = [
            v
            for v in perfs
            if v["label"].startswith("control_") and v["label"].endswith(f"_{days}")
        ]
        control5 = sum(v["wall_seconds"] for v in controls) * 30
        core5 = m["estimated_five_year_core_seconds"]
        costs.append(
            {
                "days": days,
                "main_five_year_seconds": core5,
                "control_five_year_seconds": control5,
                "end_to_end_five_year_seconds": core5 + control5,
                "end_to_end_thirty_year_seconds": (core5 + control5) * 6,
                "end_to_end_seventy_five_year_seconds": (core5 + control5) * 15,
                "extrapolation": "Same single-thread core, short-window state/iteration behaviour, includes diagnostics and repeated short-run setup; excludes I/O/preparation; not measured long-run runtime",
            }
        )
    write_json(
        destination / "failed_solves.json",
        {
            "records": [r for r in solves + events if r["rejected"]],
            "controlled_test_rejection": "Manufactured nonconvergence test verifies a rejected solve retains status, location and independently calculated residual",
        },
    )
    write_json(
        destination / "summary.json",
        {
            "solver_audit": audit,
            "bounded_trajectories": len(perfs),
            "implicit_solve_count": len(solves),
            "failed_trajectory_count": sum(not p["accepted"] for p in perfs),
            "maximum_physical_residual_W_m2": max(
                r["physical_maximum_W_m2"] for r in solves
            ),
            "maximum_conversion_roundoff_W_m2": max(
                r["conversion_roundoff_maximum_W_m2"] for r in solves
            ),
            "maximum_recorded_process_peak_RSS_bytes": max(
                p["process_peak_rss_bytes"] for p in perfs
            ),
            "full_active_observed_RMS_order_range": [
                min(
                    float(r["observed_order_rms"])
                    for r in orders
                    if r["scope"] == "full_active"
                ),
                max(
                    float(r["observed_order_rms"])
                    for r in orders
                    if r["scope"] == "full_active"
                ),
            ],
            "end_to_end_cost_estimates": costs,
            "recommendation": "0.5-day maximum coupling, CFL 0.25, explicit CG rtol 1e-14, unchanged physical guard; passes tested pairwise criteria vs 0.25 day. Quarter-day verification for frontal or <0.01 K claims. Finest remaining error is estimated, not independently bounded; no default or frozen-reference replacement.",
        },
    )
    write_json(
        destination / "provenance.json",
        {
            "diagnostic_provenance_sha256": checksum(
                output / "diagnostics/provenance.json"
            ),
            "code_sha256": {
                str(Path(__file__).resolve().relative_to(root)): checksum(
                    Path(__file__)
                )
            },
            "products": {
                p.name: checksum(p) for p in destination.iterdir() if p.is_file()
            },
        },
    )
