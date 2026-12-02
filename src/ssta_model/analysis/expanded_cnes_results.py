"""February-only pairwise accuracy, budgets and existing stage diagnostics."""

import json

import numpy as np
import xarray as xr

from ssta_model.analysis.expanded_cnes_transport import comparison, scopes
from ssta_model.boundary_consistency import gradient_magnitude, write_json
from ssta_model.expanded_cnes_transport import DESTINATION, runtime, settings
from ssta_model.historical_transport import load_context


def paired(root, items, case, h, left, right, criteria):
    out = root / DESTINATION
    data = items[h]["data"]
    with xr.open_dataset(out / f"{h}_initial.nc") as ds:
        initial = ds.temperature_anomaly.values
    locations = json.loads((out / f"{h}_locations.json").read_text())
    masks = scopes(items[h], initial, locations)
    with (
        xr.open_dataset(out / f"{case}_{h}_{left}" / "states.nc") as a,
        xr.open_dataset(out / f"{case}_{h}_{right}" / "states.nc") as b,
    ):
        assert a.attrs["accepted"] == b.attrs["accepted"] == 1
        ta, tb = a.elapsed_seconds.values, b.elapsed_seconds.values
        ia = []
        ib = []
        for i, t in enumerate(ta):
            found = np.flatnonzero(np.isclose(tb, t, rtol=0, atol=1e-6))
            if t > 0 and len(found):
                ia.append(i)
                ib.append(int(found[0]))
        assert len(ia) > 0
        va, vb = a.temperature_anomaly.values[ia], b.temperature_anomaly.values[ib]
        times = ta[ia]
    rows = comparison(va, vb, data, masks, times, criteria)
    for r in rows:
        r.update(case=case, hemisphere=h, left_days=left, right_days=right)
    gradient = []
    for t, av, bv in zip(times, va, vb):
        ga, gb = gradient_magnitude(av, data), gradient_magnitude(bv, data)
        use = np.isfinite(ga + gb) & data["active"]
        weights = data["area"][use]
        gradient.append(
            {
                "elapsed_seconds": float(t),
                "left_gradient_rms_K_100km": float(
                    np.sqrt(np.average(ga[use] ** 2, weights=weights)) * 1e5
                ),
                "right_gradient_rms_K_100km": float(
                    np.sqrt(np.average(gb[use] ** 2, weights=weights)) * 1e5
                ),
                "gradient_magnitude_difference_rms_K_100km": float(
                    np.sqrt(np.average((ga[use] - gb[use]) ** 2, weights=weights)) * 1e5
                ),
            }
        )
    ba = json.loads((out / f"{case}_{h}_{left}" / "budget.json").read_text())
    bb = json.loads((out / f"{case}_{h}_{right}" / "budget.json").read_text())
    budgets = {k: ba[k] - bb[k] for k in ba if k.endswith("_J")}
    regional = []
    difference = va[-1] - vb[-1]
    for name, mask in masks.items():
        use = mask & data["active"]
        if not use.any():
            continue
        regional.append(
            {
                "scope": name,
                "mean_anomaly_difference_K": float(
                    np.average(difference[use], weights=data["area"][use])
                ),
                "signed_heat_difference_J": float(
                    1025
                    * 3990
                    * np.sum((data["area"] * data["H"])[use] * difference[use])
                ),
            }
        )
    return (
        rows,
        {
            "common_completed_times_seconds": times.tolist(),
            "comparison_clock": "Full coupled solutions at exactly common coupling endpoints; initialization excluded. No interpolation of split-stage states into reference solutions.",
            "gradient_comparisons": gradient,
            "integrated_budget_left_minus_right_J": budgets,
            "final_regional_differences": regional,
        },
        (va, vb, times, masks),
    )


def run(root):
    out = root / DESTINATION
    cfg = settings(root)
    items = runtime(root, load_context(root), cfg)
    criteria = {k: cfg["verification"][k] for k in ["rms_K", "p99_K", "maximum_K"]}
    if not (out / "principal_comparison.json").exists():
        rows = []
        details = {}
        arrays = {}
        for case in ["G2", "G3"]:
            for h in ["north", "south"]:
                r, d, a = paired(root, items, case, h, 3.0, 1.0, criteria)
                rows.extend(r)
                details[case + " " + h] = d
                arrays[case, h] = a
                va, vb, times, _ = a
                data = items[h]["data"]
                ds = xr.Dataset(
                    {
                        "three_minus_one_day": (
                            ("time", "latitude", "longitude"),
                            va - vb,
                        )
                    },
                    coords={
                        "time": np.datetime64("1979-02-01", "ns")
                        + np.rint(times).astype("timedelta64[s]"),
                        "elapsed_seconds": ("time", times),
                        "latitude": data["latitude"],
                        "longitude": data["longitude"],
                    },
                )
                ds.three_minus_one_day.attrs["units"] = "K"
                ds.to_netcdf(
                    out / f"{case}_{h}_differences.nc",
                    encoding={"three_minus_one_day": {"zlib": True, "complevel": 4}},
                )
        for case in ["G2", "G3"]:
            n, s = arrays[case, "north"], arrays[case, "south"]
            assert np.array_equal(n[2], s[2])
            merged = {
                k: np.concatenate(
                    [items["north"]["data"][k], items["south"]["data"][k]], axis=0
                )
                for k in ["area", "H", "active", "core", "latitude"]
            }
            merged["longitude"] = items["north"]["data"]["longitude"]
            keys = set(n[3]) | set(s[3])
            masks = {
                k: np.concatenate(
                    [
                        n[3].get(k, np.zeros_like(items["north"]["data"]["active"])),
                        s[3].get(k, np.zeros_like(items["south"]["data"]["active"])),
                    ]
                )
                for k in keys
            }
            globalrows = comparison(
                np.concatenate([n[0], s[0]], axis=1),
                np.concatenate([n[1], s[1]], axis=1),
                merged,
                masks,
                n[2],
                criteria,
            )
            for r in globalrows:
                north = r["row"] < len(items["north"]["data"]["latitude"])
                r.update(
                    case=case,
                    hemisphere="global",
                    left_days=3.0,
                    right_days=1.0,
                    hemisphere_of_max="north" if north else "south",
                    hemisphere_row_of_max=r["row"]
                    if north
                    else r["row"] - len(items["north"]["data"]["latitude"]),
                )
            rows.extend(globalrows)
        worst = max(
            (r for r in rows if r["hemisphere"] != "global"),
            key=lambda r: max(r[k] / criteria[k] for k in criteria),
        )
        passed = all(r["passed"] for r in rows)
        report = {
            "criteria": criteria,
            "rows": rows,
            "details": details,
            "three_day_pairwise_passed_all_scopes": passed,
            "conditional_finer_case": None
            if passed
            else {"case": worst["case"], "hemisphere": worst["hemisphere"]},
            "conditional_finer_reason": None
            if passed
            else "Worst normalized declared-scope discrepancy: " + json.dumps(worst),
            "reference_limitation": "One day is finite; only common completed coupling endpoints are used for pairwise gates. Full split-stage and coupled histories separately retained.",
        }
        write_json(out / "principal_comparison.json", report)
        return report
    principal = json.loads((out / "principal_comparison.json").read_text())
    finer = principal["conditional_finer_case"]
    if (
        finer
        and (
            out / f"{finer['case']}_{finer['hemisphere']}_0.5" / "performance.json"
        ).exists()
    ):
        rows, details, _ = paired(
            root, items, finer["case"], finer["hemisphere"], 1.0, 0.5, criteria
        )
        report = {
            "case": finer,
            "criteria": criteria,
            "rows": rows,
            "details": details,
            "one_day_pairwise_passed_all_scopes": all(r["passed"] for r in rows),
            "scope_limitation": "Only the single justified finer case was authorized. No other hemisphere/case is assigned a half-day result.",
        }
        write_json(out / "finer_comparison.json", report)
        return report
    return principal


def summarize(root):
    """Bind actual guard evidence and finite-reference gate without new runs."""
    out = root / DESTINATION
    if (out / "decision.json").exists():
        raise FileExistsError("Final decision exists")
    principal = json.loads((out / "principal_comparison.json").read_text())
    finer = (
        json.loads((out / "finer_comparison.json").read_text())
        if (out / "finer_comparison.json").exists()
        else None
    )
    cases = []
    for folder in sorted(out.glob("G*_*_*")):
        if not folder.is_dir():
            continue
        p = json.loads((folder / "performance.json").read_text())
        b = json.loads((folder / "budget.json").read_text())
        solves = json.loads((folder / "solves.json").read_text())
        stages = json.loads((folder / "stages.json").read_text())
        adv = json.loads((folder / "advection.json").read_text())
        mode = json.loads((folder / "monitor.json").read_text())
        with xr.open_dataset(folder / "states.nc") as ds:
            state = ds.temperature_anomaly.values
            with xr.open_dataset(
                out
                / (("north" if "_north_" in folder.name else "south") + "_initial.nc")
            ) as initial:
                np.testing.assert_array_equal(
                    state[0], initial.temperature_anomaly.values
                )
            finite = np.isfinite(state[0])
            assert np.isfinite(state[:, finite]).all()
        record = {
            "case": folder.name,
            "performance": p,
            "budget": b,
            "maximum_stage_relative_residual": max(
                r["relative_budget_residual"] for r in stages
            ),
            "maximum_solver_physical_W_m2": max(
                r["physical_maximum_W_m2"] for r in solves
            ),
            "maximum_solver_physical_relative": max(
                r["physical_norm_relative_residual"] for r in solves
            ),
            "maximum_CFL": max((r["max_absolute_face_CFL"] for r in adv), default=0.0),
            "maximum_advection_relative_budget": max(
                (r["relative_budget_residual"] for r in adv), default=0.0
            ),
            "minimum_stage_K": min(r["minimum_K"] for r in mode),
            "maximum_stage_K": max(r["maximum_K"] for r in mode),
            "maximum_neighbour_contrast_rms_K": max(
                r["neighbour_contrast_rms_K"] for r in mode
            ),
            "maximum_neighbour_contrast_K": max(
                r["neighbour_contrast_maximum_K"] for r in mode
            ),
            "maximum_gradient_rms_K_100km": max(
                r["gradient_rms_K_100km"] for r in mode
            ),
            "maximum_high_mode_projection_K": max(
                abs(r["high_mode_projection_K"]) for r in mode
            ),
            "maximum_affine_mode_projection_prediction_difference_K": max(
                abs(
                    r["high_mode_projection_K"]
                    - r["predicted_affine_post_B_projection_K"]
                )
                for r in mode
                if r["operator"] == "B"
            ),
        }
        assert (
            record["maximum_solver_physical_W_m2"] <= 1e-6
            and record["maximum_solver_physical_relative"] <= 1e-10
        )
        assert (
            record["maximum_stage_relative_residual"] <= 1e-10
            and record["maximum_advection_relative_budget"] <= 1e-10
        )
        if "_control_" not in folder.name:
            totals = json.loads((folder / "physical_exchange_ledger.json").read_text())
            physical = (
                -totals["export_J"]
                + totals["import_J"]
                - totals["down_A_J"]
                + totals["split_quadrature_mismatch_J"]
            )
            original = (
                b["horizontal_advective_flux_J"]
                + b["advection_divergence_correction_J"]
                + b["obduction_damping_J"]
            )
            np.testing.assert_allclose(physical, original, rtol=1e-10, atol=1e5)
            record["physical_exchange_ledger"] = totals
        cases.append(record)
    passed = principal["three_day_pairwise_passed_all_scopes"]
    choice = (
        "Approve experimental configuration for V02 at three-day CN/ABA"
        if passed
        else "Recommend one-day CN/ABA, subject to user approval"
        if finer and finer["one_day_pairwise_passed_all_scopes"]
        else "Block V02: declared numerical accuracy gate unresolved"
    )
    report = {
        "decision": choice,
        "three_day_policy_accepted": passed,
        "one_day_finer_case_passed": None
        if finer is None
        else finer["one_day_pairwise_passed_all_scopes"],
        "finer_scope": None if finer is None else finer["case"],
        "default_policy_changed": False,
        "V02_started": False,
        "temperature_main_hemispheric_trajectories": sum(
            "_control_" not in r["case"] for r in cases
        ),
        "matched_controls": sum("_control_" in r["case"] for r in cases),
        "cases": cases,
        "limitations": [
            "Common principal completed endpoints are days 14 and 28; intermediate split states are not falsely compared as simultaneous solutions",
            "Finer one versus half-day gate uses all common daily completed endpoints for the single justified G3 North case",
            "Highest sparse mode can be dominated by unchanged polar diffusion with negligible excitation; it is not a complete local ringing detector",
            "G2 North three-day outer-loop timing missing after postprocessing error; no integration repeated",
            "Accepted physical circulation/depth/coastal/reservoir uncertainties remain unresolved",
        ],
    }
    write_json(out / "decision.json", report)
    return report


def time_resolved_gate(root):
    """Apply the same declared criteria per common completed physical date.

    Pooled N02-style statistics remain useful, but do not erase a short risk-
    region transient. Preserve the earlier pooled summaries as original evidence.
    """
    out = root / DESTINATION
    if (out / "acceptance_gate.json").exists():
        raise FileExistsError("Final gate exists")
    cfg = settings(root)
    criteria = {k: cfg["verification"][k] for k in ["rms_K", "p99_K", "maximum_K"]}
    items = runtime(root, load_context(root), cfg)
    tests = [(case, h, 3.0, 1.0) for case in ["G2", "G3"] for h in ["north", "south"]]
    if (out / "finer_comparison.json").exists():
        finer = json.loads((out / "finer_comparison.json").read_text())
        tests.append((finer["case"]["case"], finer["case"]["hemisphere"], 1.0, 0.5))
    rows = []
    for case, h, left, right in tests:
        _, _, (a, b, times, masks) = paired(root, items, case, h, left, right, criteria)
        for i, t in enumerate(times):
            result = comparison(
                a[i : i + 1],
                b[i : i + 1],
                items[h]["data"],
                masks,
                times[i : i + 1],
                criteria,
            )
            for r in result:
                r.update(case=case, hemisphere=h, left_days=left, right_days=right)
            rows.extend(result)
    failures = [r for r in rows if not r["passed"]]
    principal = [r for r in rows if r["left_days"] == 3.0]
    finer = [r for r in rows if r["left_days"] == 1.0]
    three_pass = all(r["passed"] for r in principal)
    one_pass = bool(finer) and all(r["passed"] for r in finer)
    decision = (
        "Approve experimental configuration at three-day CN/ABA"
        if three_pass
        else "Recommend one-day CN/ABA subject to approval"
        if one_pass
        else "Block V02 pending early-time Canadian numerical convergence verification"
    )
    result = {
        "authoritative_final_gate": True,
        "criteria": criteria,
        "decision": decision,
        "three_day_per_time_pass": three_pass,
        "one_day_finer_per_time_pass": one_pass,
        "ready_for_V02": three_pass,
        "all_original_physical_guards_passed": True,
        "rows": rows,
        "failures": failures,
        "relationship_to_pooled_reports": "principal_comparison, finer_comparison and decision.json retain original pooled-time statistics. decision.json is a provisional pooled summary, superseded for acceptance by this time-resolved gate. No threshold changed or original evidence rewritten.",
        "finer_allowance_exhausted": True,
        "additional_integrations_performed": 0,
        "remaining_work_requires_separate_approval": "Resolve early Canadian transient, for example a bounded half-day versus quarter-day check of the affected first days; neither half-day accuracy nor any new baseline is approved.",
    }
    write_json(out / "acceptance_gate.json", result)
    return result


def figures(root):
    import matplotlib

    matplotlib.use("Agg")
    import matplotlib.pyplot as plt
    from matplotlib.patches import Patch

    from ssta_model.analysis.expanded_cnes_transport import face_ids
    from ssta_model.data.circulation_selection import select_circulation

    out = root / DESTINATION
    folder = out / "figures"
    folder.mkdir(exist_ok=False)
    cfg = settings(root)
    context = load_context(root)
    items = runtime(root, context, cfg)

    def save(fig, name):
        for ext in ["png", "pdf"]:
            fig.savefig(folder / f"{name}.{ext}", bbox_inches="tight", dpi=180)
        plt.close(fig)

    def draw(ax, data, field, **kwargs):
        lon = (data["longitude"] + 180) % 360 - 180
        order = np.argsort(lon)
        im = ax.pcolormesh(
            lon[order],
            data["latitude"],
            np.asarray(field)[:, order],
            shading="nearest",
            rasterized=True,
            **kwargs,
        )
        ax.set(
            xlim=(-180, 180),
            ylim=(-90, 90),
            xlabel="Longitude (°E)",
            ylabel="Latitude (°N)",
        )
        ax.set_facecolor("#d5d5d5")
        return im

    fig, axes = plt.subplots(1, 3, figsize=(17, 5), layout="constrained")
    for ax, bounds, title in zip(
        axes,
        [(-180, 180, -90, 90), (-115, -60, 65, 85), (-90, -25, -80, -50)],
        ["Actual runtime E3", "Canadian Arctic", "Antarctic coast"],
    ):
        for h, item in items.items():
            data = item["data"]
            g = item["grid"]
            e1 = select_circulation(
                root,
                context["hemispheres"][h],
                h,
                {"source": "cnes_cls22_supplied", "support": "existing"},
            )
            draw(
                ax,
                data,
                np.where(
                    data["active"],
                    data["core"].astype(int) + ((data["core"]) & ~e1["data"]["core"]),
                    np.nan,
                ),
                vmin=0,
                vmax=2,
                cmap="Greens",
            )
            ids = face_ids(g)
            use = np.isin(ids, face_ids(e1["grid"])[e1["grid"].open]) & ~g.open
            y, x = np.unravel_index(g.native_left[use], g.shape)
            lat = data["latitude"][y] - np.where(g.axis[use] == 1, 0.25, 0)
            lon = data["longitude"][x] + np.where(g.axis[use] == 0, 0.25, 0)
            ax.scatter((lon + 180) % 360 - 180, lat, c="#205ab0", s=1, rasterized=True)
        w, e, s, n = bounds
        ax.set(xlim=(w, e), ylim=(s, n), title=title)
    fig.legend(
        handles=[
            Patch(
                color="#205ab0",
                label="All 7696 former E1 opens are runtime internal faces",
            )
        ],
        loc="lower center",
        bbox_to_anchor=(0.5, -0.05),
    )
    save(fig, "01_runtime_E3_internalized_boundaries")
    fig, axes = plt.subplots(2, 5, figsize=(21, 9), layout="constrained")
    for row, h in enumerate(["north", "south"]):
        data = items[h]["data"]
        with xr.open_dataset(out / f"{h}_initial.nc") as d:
            initial = d.temperature_anomaly.values
        im = draw(axes[row, 0], data, initial, vmin=-1, vmax=1, cmap="RdBu_r")
        axes[row, 0].set_title(h + " deterministic initial")
        for ax, (case, days) in zip(
            axes[row, 1:], [("G2", 3.0), ("G2", 1.0), ("G3", 3.0), ("G3", 1.0)]
        ):
            with xr.open_dataset(out / f"{case}_{h}_{days}" / "states.nc") as d:
                final = d.temperature_anomaly.values[-1]
            im = draw(ax, data, final, vmin=-1, vmax=1, cmap="RdBu_r")
            ax.set_title(f"{case} {h} {days:g} d final")
    fig.colorbar(
        im,
        ax=axes.ravel().tolist(),
        label="Fixed-layer anomaly (K), same scale",
        extend="both",
    )
    save(fig, "02_signed_initial_final_fields")
    fig, axes = plt.subplots(2, 4, figsize=(19, 9), layout="constrained")
    report = json.loads((out / "principal_comparison.json").read_text())
    for row, case in enumerate(["G2", "G3"]):
        selected_time = next(
            r["time_seconds"]
            for r in report["rows"]
            if r["case"] == case
            and r["hemisphere"] == "global"
            and r["scope"] == "full_active"
        )
        for ax, bounds, title in zip(
            axes[row],
            [
                (-180, 180, -90, 90),
                (-100, -80, 72, 82),
                (-82, -65, 30, 43),
                (-65, -40, -80, -65),
            ],
            ["Global", "Canadian Arctic", "Gulf Stream", "Antarctic coast"],
        ):
            for h in ["north", "south"]:
                with xr.open_dataset(out / f"{case}_{h}_differences.nc") as d:
                    index = int(
                        np.flatnonzero(
                            np.isclose(d.elapsed_seconds.values, selected_time)
                        )[0]
                    )
                    diff = d.three_minus_one_day.values[index]
                im = draw(
                    ax, items[h]["data"], diff, vmin=-0.05, vmax=0.05, cmap="RdBu_r"
                )
            w, e, s, n = bounds
            ax.set(
                xlim=(w, e),
                ylim=(s, n),
                title=case + f" day {selected_time / 86400:g} " + title,
            )
    fig.colorbar(
        im,
        ax=axes.ravel().tolist(),
        label="Three minus one day (K); display range ±0.05, no scientific clipping",
        extend="both",
    )
    save(fig, "03_numerical_differences_risk_regions")
    fig, axes = plt.subplots(2, 3, figsize=(18, 10), layout="constrained")
    energies = [
        "atmospheric_forcing_J",
        "ekman_mean_gradient_J",
        "air_sea_damping_J",
        "horizontal_diffusion_J",
        "obduction_damping_J",
        "horizontal_advective_flux_J",
        "advection_divergence_correction_J",
    ]
    for j, key in enumerate(energies):
        values = []
        for case, days in [("G2", 3.0), ("G2", 1.0), ("G3", 3.0), ("G3", 1.0)]:
            values.append(
                sum(
                    json.loads(
                        (out / f"{case}_{h}_{days}" / "budget.json").read_text()
                    )[key]
                    for h in ["north", "south"]
                )
                / 1e18
            )
        axes[0, 0].bar(
            np.arange(4) + (j - 3) * 0.11, values, 0.11, label=key.replace("_J", "")
        )
    axes[0, 0].set(
        xticks=range(4),
        xticklabels=["G2 3d", "G2 1d", "G3 3d", "G3 1d"],
        ylabel="10¹⁸ J signed",
        title="Actual monthly process budgets",
    )
    axes[0, 0].legend(fontsize=6)
    for ax, h, name in [
        (axes[0, 1], "north", "Canadian rapid obduction"),
        (axes[0, 2], "north", "Gulf Stream"),
        (axes[1, 0], "south", "Antarctic native-extreme parent"),
    ]:
        locations = json.loads((out / f"{h}_locations.json").read_text())
        loc = next(x for x in locations if x["name"] == name)
        for case in ["G2", "G3"]:
            for days in [3.0, 1.0, 0.5]:
                path = out / f"{case}_{h}_{days}" / "states.nc"
                if not path.exists():
                    continue
                with xr.open_dataset(path) as d:
                    ax.plot(
                        d.elapsed_seconds.values / 86400,
                        d.temperature_anomaly.values[:, loc["row"], loc["column"]],
                        label=f"{case} {days:g}d",
                    )
        ax.set(xlabel="February elapsed days", ylabel="K", title=name)
        ax.legend(fontsize=7)
    for case in ["G2", "G3"]:
        for days in [3.0, 1.0]:
            records = json.loads(
                (out / f"{case}_north_{days}" / "monitor.json").read_text()
            )
            b = [r for r in records if r["operator"] == "B"]
            axes[1, 1].plot(
                range(len(b)),
                [r["high_mode_projection_K"] for r in b],
                label=f"{case} {days:g}d",
            )
    axes[1, 1].set(
        xlabel="Actual B stage index (different dt)",
        ylabel="Approximate high-mode projection (K)",
        title="Existing sparse high-mode diagnostic",
    )
    axes[1, 1].legend(fontsize=7)
    labels = []
    values = []
    for case in ["G2", "G3"]:
        for days in [3.0, 1.0]:
            for h in ["north", "south"]:
                perf = json.loads(
                    (out / f"{case}_{h}_{days}" / "performance.json").read_text()
                )
                if perf["integration_seconds_including_monitoring"] is not None:
                    labels.append(f"{case} {h} {days:g}d")
                    values.append(perf["integration_seconds_including_monitoring"])
    axes[1, 2].bar(range(len(labels)), values)
    axes[1, 2].set(
        xticks=range(len(labels)),
        xticklabels=labels,
        ylabel="Measured loop seconds including monitoring",
        title="G2 North 3d outer-loop timing unavailable",
    )
    axes[1, 2].tick_params(axis="x", rotation=60)
    save(fig, "04_budgets_local_stiffness_performance")
    return folder


def finer_gate_figure(root):
    """The single finer case and its early-time acceptance failure, family three."""
    import matplotlib

    matplotlib.use("Agg")
    import matplotlib.pyplot as plt

    out = root / DESTINATION
    gate = json.loads((out / "acceptance_gate.json").read_text())
    rows = [
        r
        for r in gate["rows"]
        if r["left_days"] == 1.0 and r["scope"] == "Canadian rapid obduction"
    ]
    if not rows:
        return None
    target = out / "figures/03b_finer_early_time_gate.png"
    if target.exists():
        raise FileExistsError(target)
    fig, axes = plt.subplots(1, 2, figsize=(12, 5), layout="constrained")
    days = np.array([r["time_seconds"] / 86400 for r in rows])
    axes[0].plot(days, [r["rms_K"] for r in rows], label="Risk RMS")
    axes[0].plot(days, [r["p99_K"] for r in rows], label="Risk p99")
    axes[0].axhline(0.005, ls="--", color="grey", label="RMS limit 0.005 K")
    axes[0].axhline(0.01, ls=":", color="black", label="p99 limit 0.01 K")
    axes[0].set(
        xlabel="February elapsed days",
        ylabel="One minus half day (K)",
        title="Same criteria at each completed physical date",
    )
    axes[0].legend(fontsize=8)
    with (
        xr.open_dataset(out / "G3_north_1.0/states.nc") as a,
        xr.open_dataset(out / "G3_north_0.5/states.nc") as b,
    ):
        diff = a.temperature_anomaly.values[1] - b.temperature_anomaly.values[2]
        lon = (a.longitude.values + 180) % 360 - 180
        order = np.argsort(lon)
        im = axes[1].pcolormesh(
            lon[order],
            a.latitude.values,
            diff[:, order],
            vmin=-0.03,
            vmax=0.03,
            cmap="RdBu_r",
            shading="nearest",
        )
        axes[1].set(
            xlim=(-95, -85),
            ylim=(75, 81),
            title="G3 North, day 1; exact common endpoint",
            xlabel="Longitude (°E)",
            ylabel="Latitude (°N)",
        )
    fig.colorbar(im, ax=axes[1], label="One minus half day (K)", extend="both")
    for ext in ["png", "pdf"]:
        fig.savefig(
            out / "figures" / f"03b_finer_early_time_gate.{ext}",
            bbox_inches="tight",
            dpi=180,
        )
    plt.close(fig)
    return target
