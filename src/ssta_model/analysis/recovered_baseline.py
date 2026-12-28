"""Completed recovered V02 analysis using original native weights and ledgers."""

from math import isfinite
from time import perf_counter

import numpy as np
import xarray as xr

from ssta_model.analysis.baseline_sst import persistence
from ssta_model.analysis.blended_advection import percentile
from ssta_model.boundary_consistency import write_json
from ssta_model.data.prepare import checksum
from ssta_model.data.preview_history import BASELINE_MONTHS
from ssta_model.fixed_layer_baseline import PROCESSES, RHO_CP
from ssta_model.historical_transport import verify_records
from ssta_model.recovered_baseline import (
    CHANGED,
    DESTINATION,
    PACKAGE,
    production_path,
)
from ssta_model.targeted_convergence import read


def case_summary(folder):
    def checked(value, field, limit):
        if not isfinite(value) or value > limit:
            raise ValueError(
                f"{folder}: {field}={value!r} must be finite and <= {limit}"
            )
        return value

    def maximum(rows, field, limit, *, default=None):
        values = (checked(row[field], field, limit) for row in rows)
        return max(values) if default is None else max(values, default=default)

    p = read(folder / "performance.json")
    b = read(folder / "budget.json")
    s = read(folder / "solves.json")
    st = read(folder / "stages.json")
    a = read(folder / "advection.json")
    m = read(folder / "monitor.json")
    for i, solve in enumerate(s):
        if solve["rejected"] or solve["cg_status"] != 0:
            raise ValueError(
                f"{folder}: rejected step or failed cg_status at solve {i}"
            )
    r = {
        "path": str(folder),
        "performance": p,
        "budget": b,
        "maximum_physical_W_m2": maximum(s, "physical_maximum_W_m2", 1e-6),
        "maximum_physical_relative": maximum(
            s, "physical_norm_relative_residual", 1e-10
        ),
        "maximum_stage_relative": maximum(st, "relative_budget_residual", 1e-10),
        "maximum_advection_relative": maximum(
            a, "relative_budget_residual", 1e-10, default=0.0
        ),
        "maximum_CFL": maximum(a, "max_absolute_face_CFL", 0.25 + 1e-12, default=0.0),
        "minimum_K": min(x["minimum_K"] for x in m),
        "maximum_K": max(x["maximum_K"] for x in m),
        "maximum_neighbour_contrast_K": max(
            x["neighbour_contrast_maximum_K"] for x in m
        ),
        "maximum_gradient_K_100km": max(x["gradient_rms_K_100km"] for x in m),
        "maximum_high_mode_K": max(abs(x["high_mode_projection_K"]) for x in m),
    }
    checked(b["whole_step_relative_budget"], "whole_step_relative_budget", 1e-8)
    checked(
        p["maximum_cell_closure_tolerance_ratio"],
        "maximum_cell_closure_tolerance_ratio",
        1,
    )
    for stage in st:
        if (
            stage["operator"] == "B"
            and stage["temperature_quadrature"] != "reduced old/new average"
        ):
            raise ValueError(f"{folder}: invalid B temperature_quadrature")
    return r


def verify_science(root):
    out = root / DESTINATION
    before = read(out / "preservation_before.json")
    metadata_path = out / "incidental_metadata_changes.json"
    metadata = read(metadata_path) if metadata_path.exists() else {"changes": []}
    incidental = set()
    for change in metadata["changes"]:
        path = change["path"]
        assert (root / path).name == ".DS_Store"
        assert before[path] == change["original_sha256"]
        assert checksum(root / path) == change["current_sha256"]
        incidental.add(path)
    verify_records(
        root,
        {k: v for k, v in before.items() if k not in CHANGED and k not in incidental},
    )
    assert (
        read(out / "integration_complete.json")["complete"]
        and read(out / "confirmation_result.json")["passed"]
    )
    assert read(out / "policy_selection.json")["supported"]
    for comparison in ["recovery_half_quarter", "confirmation"]:
        for h in ["north", "south"]:
            report = read(out / f"{comparison}_{h}.json")
            assert report["all_passed"] and not report["failures"]
            for side in ["left", "right"]:
                assert (
                    checksum(root / report[side] / "states.nc")
                    == report[f"{side}_sha256"]
                )
            assert {r["time_seconds"] for r in report["rows"]} == {
                i * 43200.0 for i in range(1, 59)
            }
            assert all(
                r["rms_K"] <= 0.005 and r["p99_K"] <= 0.01 and r["maximum_K"] <= 0.05
                for r in report["rows"]
            )
    definition = read(out / "definition.json")
    days = read(out / "policy_selection.json")["maximum_days"]
    snapshots = [
        (p.parent, read(p)) for p in (out / "execution_sources").glob("*/manifest.json")
    ]
    for folder, records in snapshots:
        verify_records(folder, records)
    records = []
    for phase in ["model", "control"]:
        for h in ["north", "south"]:
            with xr.open_dataset(out / f"{h}_geometry_initial.nc") as g:
                active = g.active.values.astype(bool)
                previous = g.temperature_anomaly.values.copy()
                assert (
                    np.all(previous[active] == 0.0)
                    and np.isnan(previous[~active]).all()
                )
            for i in range(1, 61):
                folder = production_path(root, phase, h, BASELINE_MONTHS[i])
                ex = read(folder / "execution.json")
                assert (
                    ex["days"] == days
                    and ex["configuration_sha256"] == definition["configuration_sha256"]
                    and ex["geometry_identity"] == definition["geometry_identity"][h]
                    and ex["source_selection"] == definition["selection"][h]
                )
                assert any(
                    all(s.get(k) == v for k, v in ex["code_sha256"].items())
                    for _, s in snapshots
                )
                with (
                    xr.open_dataset(folder / "states.nc") as d,
                    xr.open_dataset(folder / "tendencies.nc") as t,
                ):
                    assert d.temperature_anomaly.dtype == np.dtype("f8")
                    assert d.time.values[-1] == (BASELINE_MONTHS[i] + 1).astype(
                        "datetime64[ns]"
                    )
                    saved = d.temperature_anomaly.values
                    assert np.isfinite(saved[:, active]).all()
                    assert np.isnan(saved[:, ~active]).all()
                    final = saved[-1]
                    if d.sizes["time"] > 1:
                        np.testing.assert_array_equal(
                            d.temperature_anomaly.values[0], previous
                        )
                    assert (
                        np.isfinite(final[active]).all()
                        and np.isnan(final[~active]).all()
                    )
                    seconds = float(
                        (
                            (BASELINE_MONTHS[i] + 1).astype("datetime64[s]")
                            - BASELINE_MONTHS[i].astype("datetime64[s]")
                        )
                        / np.timedelta64(1, "s")
                    )
                    np.testing.assert_allclose(
                        (
                            final
                            - previous
                            - sum(t[k].values for k in PROCESSES) * seconds / 86400
                        )[active],
                        t.numerical_residual.values[active] * seconds / 86400,
                        atol=2e-13,
                        rtol=1e-5,
                    )
                    previous = final.copy()
                record = case_summary(folder)
                record.update(phase=phase, hemisphere=h, index=i)
                records.append(record)
    for phase in ["recovery", "confirmation"]:
        for h in ["north", "south"]:
            record = case_summary(out / phase / h)
            record.update(phase=phase, hemisphere=h)
            records.append(record)
    changed = {
        k: {"original": v, "current": checksum(root / k)}
        for k, v in read(out / "preservation_before.json").items()
        if k in CHANGED and checksum(root / k) != v
    }
    return {
        "eligible_for_publication": True,
        "complete_months_per_hemisphere": 60,
        "monthly_states_including_initial": 61,
        "maximum_days": days,
        "all_original_physical_and_cellwise_guards_passed": True,
        "previous_files_unchanged": len(before) - len(changed) - len(incidental),
        "incidental_metadata_changes": metadata,
        "declared_source_catalogue_changes": changed,
        "cases": records,
        "scope": "Numerical verification of this experiment, not observational validation or universal future convergence",
    }


def verify(root):
    """Read-only final scientific, original-product and publication verification."""
    from ssta_model.boundary_consistency import code_records
    from ssta_model.pinned_experiments import pinned_entries, verify_pinned

    result = verify_science(root)
    out = root / DESTINATION
    provenance = read(out / "provenance.json")
    verify_records(root, provenance["products"])
    verify_records(root, provenance["publication_sources"])
    assert code_records(root) == provenance["final_code_sha256"]
    assert read(out / "acceptance_gate.json")["accepted"]
    for entry in pinned_entries(root).values():
        verify_pinned(entry["path"])
    old_catalogue = (out / "catalogue_before.toml").read_bytes()
    assert (
        (root / "configs/pinned_experiments.toml")
        .read_bytes()
        .startswith(old_catalogue)
    )
    assert (root / PACKAGE / "display/manifest.json").is_file()
    return {
        "accepted": True,
        "original_files_unchanged": result["previous_files_unchanged"],
        "incidental_metadata_changes": result["incidental_metadata_changes"],
        "scientific_products_checked": len(provenance["products"]),
        "all_visible_and_archived_pinned_packages_verified": True,
        "execution_archives_and_final_source_fingerprints_verified": True,
    }


def review_monitors(root):
    """Compact full-trajectory review of the existing V02 stage observer."""
    import matplotlib

    matplotlib.use("Agg")
    import matplotlib.pyplot as plt

    out = root / DESTINATION
    fig, axes = plt.subplots(2, 3, figsize=(16, 9), layout="constrained")
    report = {}
    for row, h in enumerate(["north", "south"]):
        summaries, histories = [], {}
        for i in range(1, 61):
            folder = production_path(root, "model", h, BASELINE_MONTHS[i])
            m = read(folder / "monitor.json")
            summaries.append(
                {
                    "month": str(BASELINE_MONTHS[i]),
                    "minimum_K": min(x["minimum_K"] for x in m),
                    "maximum_K": max(x["maximum_K"] for x in m),
                    "high_mode_absolute_K": max(
                        abs(x["high_mode_projection_K"]) for x in m
                    ),
                    "neighbour_contrast_maximum_K": max(
                        x["neighbour_contrast_maximum_K"] for x in m
                    ),
                    "gradient_rms_K_100km": max(x["gradient_rms_K_100km"] for x in m),
                }
            )
            local = read(folder / "local_histories.json")
            # Last A in each actual A-B-A triplet is the completed physical state.
            assert len(local) % 3 == 0
            for x in local[2::3]:
                for name, value in x["values_K"].items():
                    histories.setdefault(name, []).append(value)
        report[h] = {
            "monthly_stage_envelopes": summaries,
            "completed_local_K": histories,
        }
        months = np.arange(1, 61)
        ax = axes[row, 0]
        for key in ["minimum_K", "maximum_K", "neighbour_contrast_maximum_K"]:
            ax.plot(months, [s[key] for s in summaries], label=key)
        ax.set(
            title=h + " actual stage envelopes", xlabel="Completed months", ylabel="K"
        )
        ax.legend(fontsize=7)
        ax = axes[row, 1]
        ax.semilogy(months, [s["high_mode_absolute_K"] for s in summaries])
        ax.set(
            title="Existing approximate sparse stiff mode",
            xlabel="Months",
            ylabel="Maximum |projection| K",
        )
        ax = axes[row, 2]
        for name, values in histories.items():
            ax.plot(np.arange(1, len(values) + 1) / 2, values, label=name, lw=0.7)
        ax.set(
            title="Completed half-day local histories",
            xlabel="Elapsed days",
            ylabel="K",
        )
        ax.legend(fontsize=6)
    fig.suptitle("V02-R · full five-year existing stage and local-history diagnostics")
    for ext in ["png", "pdf"]:
        fig.savefig(out / "figures" / f"06b_full_trajectory_monitoring.{ext}", dpi=160)
    plt.close(fig)
    write_json(out / "full_trajectory_monitor_review.json", report)
    return {
        "months": 60,
        "hemispheres": 2,
        "observer": "Unchanged V02 stage/local histories",
    }


def seal(root):
    """Create the single final gate and seal existing products without rewriting them."""
    from ssta_model.boundary_consistency import code_records
    from ssta_model.pinned_experiments import verify_pinned
    from ssta_model.recovered_baseline import CONFIG

    out = root / DESTINATION
    assert read(out / "browser_verification.json")["all_checks_passed"]
    assert read(out / "software_verification.json")["all_checks_passed"]
    assert read(out / "scientific_interpretation.json")[
        "no_material_unexplained_persistent_ringing_identified"
    ]
    verified = verify_science(root)
    verify_pinned(root / PACKAGE / "display")
    write_json(
        out / "acceptance_gate.json",
        {
            "authoritative_final_gate": True,
            "accepted": True,
            "published": True,
            "maximum_days": verified["maximum_days"],
            "recovery_and_own_checkpoint_passed": True,
            "continuous_months": 60,
            "states_including_zero_initialization": 61,
            "original_physical_and_cellwise_guards_passed": True,
            "original_V02_gate_remains_failed": True,
            "original_files_byte_identical": verified["previous_files_unchanged"],
            "incidental_metadata_changes": verified["incidental_metadata_changes"],
            "observationally_validated": False,
            "scope": "Numerically verified experimental reference for V03; finite references and original physical limitations retained",
        },
    )
    sources = CHANGED | {
        CONFIG,
        "docs/v02r_fixed_layer_baseline.md",
        "experiments/run_v02r_fixed_layer_baseline.py",
        "tests/test_recovered_baseline.py",
        "tests/test_recovered_publication.py",
        "frontend/tests/fixed-layer.test.mjs",
    }
    final_code = code_records(root)
    published_code = read(root / PACKAGE / "publication.json")["code_sha256"]
    write_json(
        out / "provenance.json",
        {
            "products": {
                str(p.relative_to(root)): checksum(p)
                for directory in [out, root / PACKAGE]
                for p in directory.rglob("*")
                if p.is_file() and p.name != ".DS_Store"
            },
            "final_code_sha256": final_code,
            "publication_sources": {k: checksum(root / k) for k in sorted(sources)},
            "reporting_changes_after_package_publication": {
                k: {"at_publication": v, "final": final_code.get(k)}
                for k, v in published_code.items()
                if final_code.get(k) != v
            },
            "execution_fingerprints": "Original recovery/production/resume archives retained unchanged; final reporting code is separately fingerprinted",
        },
    )
    return {"accepted": True, "sealed": True}


def analyse(root):
    out = root / DESTINATION
    started = perf_counter()
    verified = verify_science(root)
    write_json(out / "scientific_verification.json", verified)
    arrays = {}
    controls = {}
    geom = {}
    regions = {}
    heat = {}
    localvar = {}
    regional_series = {}
    process_totals = {}
    extrema = {}
    for h in ["north", "south"]:
        with xr.open_dataset(out / f"{h}_geometry_initial.nc") as g:
            geom[h] = g.load()
        active = geom[h].active.values.astype(bool)
        area = geom[h].area.values
        for phase, target in [("model", arrays), ("control", controls)]:
            values = [geom[h].temperature_anomaly.values]
            for i in range(1, 61):
                with xr.open_dataset(
                    production_path(root, phase, h, BASELINE_MONTHS[i]) / "states.nc"
                ) as d:
                    values.append(d.temperature_anomaly.values[-1].copy())
            target[h] = np.array(values)
            ds = xr.Dataset(
                {"temperature_anomaly": (("time", "latitude", "longitude"), target[h])},
                coords={
                    "time": (BASELINE_MONTHS + 1).astype("datetime64[ns]"),
                    "latitude": geom[h].latitude.values,
                    "longitude": geom[h].longitude.values,
                    "playback_month": ("time", BASELINE_MONTHS.astype(str)),
                },
                attrs={
                    "meaning": "Fixed-layer temperature anomaly Theta prime; actual completed endpoints, initial zero on1Feb1979",
                    "maximum_coupling_days": verified["maximum_days"],
                    "implicit_method": "crank_nicolson",
                    "splitting": "ABA",
                },
            )
            ds.temperature_anomaly.attrs["units"] = "K"
            ds.to_netcdf(
                out / f"{phase}_{h}_monthly.nc",
                encoding={"temperature_anomaly": {"zlib": True, "complevel": 4}},
            )
        localvar[h] = np.var(arrays[h][1:], axis=0)
        r = []
        he = [
            {
                k: 0.0
                for k in [
                    "signed_heat_J",
                    "positive_heat_J",
                    "negative_heat_J",
                    "absolute_heat_J",
                    "volume_weighted_mean_K",
                    "volume_weighted_square_norm_K2_m3",
                ]
            }
        ]
        for i in range(1, 61):
            folder = production_path(root, "model", h, BASELINE_MONTHS[i])
            r.append(read(folder / "regional.json"))
            he.append(read(folder / "heat_content.json"))
            with xr.open_dataset(folder / "tendencies.nc") as t:
                for key in PROCESSES + ["net_tendency"]:
                    f = t[key].values
                    flat = np.where(active, f, np.nan)
                    for mode, func in [
                        ("maximum", np.nanargmax),
                        ("minimum", np.nanargmin),
                    ]:
                        y, x = np.unravel_index(func(flat), flat.shape)
                        value = float(flat[y, x])
                        old = extrema.get((key, mode))
                        if old is None or (
                            value > old["value_K_day"]
                            if mode == "maximum"
                            else value < old["value_K_day"]
                        ):
                            extrema[key, mode] = {
                                "value_K_day": value,
                                "hemisphere": h,
                                "integration_month": str(BASELINE_MONTHS[i]),
                                "latitude": float(geom[h].latitude.values[y]),
                                "longitude": float(
                                    (geom[h].longitude.values[x] + 180) % 360 - 180
                                ),
                            }
            b = read(folder / "budget.json")
            q = read(folder / "physical_exchange.json")
            for k, v in b.items():
                if k.endswith("_J"):
                    process_totals[k] = process_totals.get(k, 0.0) + v
            for k in [
                "import_J",
                "export_J",
                "up_A_J",
                "down_A_J",
                "up_B_J",
                "split_quadrature_mismatch_J",
            ]:
                process_totals[k] = process_totals.get(k, 0.0) + q[k]
        heat[h] = he
        regions[h] = r
        means = {name: [x[name]["state"]["mean"] for x in r] for name in r[0]}
        regional_series[h] = {
            name: {"area_mean_K": v, "descriptive_persistence": persistence(v)}
            for name, v in means.items()
        }
        v = arrays[h][1:, active]
        w = np.broadcast_to(area[active], v.shape)
        mean = np.average(v, weights=w)
        winter = np.isin(
            BASELINE_MONTHS[1:].astype(int) % 12 + 1,
            [12, 1, 2] if h == "north" else [6, 7, 8],
        )
        vari = {
            "pooled_space_time_variance_K2": float(
                np.average((v - mean) ** 2, weights=w)
            ),
            "area_weighted_local_temporal_variance_K2": float(
                np.average(localvar[h][active], weights=area[active])
            ),
            "area_weighted_local_temporal_std_K": float(
                np.average(np.sqrt(localvar[h][active]), weights=area[active])
            ),
            "winter_sample_months": int(winter.sum()),
            "winter_spatial_rms_K": float(
                np.sqrt(np.average(v[winter] ** 2, weights=w[winter]))
            ),
            "warning": "Initialization excluded;60monthly endpoints, not monthly means. No established spin-up timescale, no robust decadal inference.",
        }
        write_json(out / f"{h}_variability.json", vari)
        xr.Dataset(
            {
                "temporal_standard_deviation": (
                    ("latitude", "longitude"),
                    np.sqrt(localvar[h]),
                )
            },
            coords={
                "latitude": geom[h].latitude.values,
                "longitude": geom[h].longitude.values,
            },
            attrs={"units": "K", "initialization_excluded": 1},
        ).to_netcdf(out / f"{h}_temporal_variability.nc")
    monthly = []
    vol = sum(
        float(np.sum(g.volume.values[g.active.values.astype(bool)]))
        for g in geom.values()
    )
    area_total = sum(
        float(np.sum(g.area.values[g.active.values.astype(bool)]))
        for g in geom.values()
    )
    for i in range(61):
        row = {
            k: sum(heat[h][i][k] for h in heat)
            for k in [
                "signed_heat_J",
                "positive_heat_J",
                "negative_heat_J",
                "absolute_heat_J",
                "volume_weighted_square_norm_K2_m3",
            ]
        }
        vals = np.concatenate(
            [arrays[h][i][geom[h].active.values.astype(bool)] for h in geom]
        )
        weights = np.concatenate(
            [geom[h].area.values[geom[h].active.values.astype(bool)] for h in geom]
        )
        row.update(
            time=str((BASELINE_MONTHS[i] + 1).astype("datetime64[s]")),
            volume_mean_K=row["signed_heat_J"] / RHO_CP / vol,
            area_mean_K=float(np.average(vals, weights=weights)),
            spatial_rms_K=float(np.sqrt(np.average(vals**2, weights=weights))),
            spatial_variance_K2=float(
                np.average(
                    (vals - np.average(vals, weights=weights)) ** 2, weights=weights
                )
            ),
            minimum_K=float(vals.min()),
            maximum_K=float(vals.max()),
            p01_p50_p99_K=percentile(vals, weights, [1, 50, 99]).tolist(),
        )
        monthly.append(row)
    write_json(
        out / "monthly_global_statistics.json",
        {
            "rows": monthly,
            "modeled_active_area_m2": area_total,
            "modeled_volume_m3": vol,
            "meaning": "Global is the modeled extratropical active domain, not the whole ocean",
        },
    )
    write_json(out / "hemisphere_heat_content.json", heat)
    write_json(out / "regional_statistics.json", regional_series)
    write_json(out / "cumulative_process_budgets.json", process_totals)
    write_json(
        out / "tendency_extrema.json",
        {
            key: {mode: extrema[key, mode] for mode in ["minimum", "maximum"]}
            for key in PROCESSES + ["net_tendency"]
        },
    )
    figures(root, arrays, geom, heat, regions, localvar)
    timing = {
        phase: {
            k: sum(
                r["performance"][k] for r in verified["cases"] if r["phase"] == phase
            )
            for k in [
                "integration_seconds",
                "implicit_seconds",
                "advection_seconds",
                "cell_diagnostic_seconds",
                "solver_diagnostic_seconds",
                "output_seconds",
                "coupling_intervals",
                "advection_substeps",
            ]
        }
        for phase in ["model", "control", "recovery", "confirmation"]
    }
    timing["monitor_seconds"] = {
        phase: sum(
            sum(r["performance"]["monitor_seconds"].values())
            for r in verified["cases"]
            if r["phase"] == phase
        )
        for phase in timing
    }
    timing["scientific_analysis_seconds_including_verification_and_figures"] = (
        perf_counter() - started
    )
    timing["failed_unsaved_partial_May_loop_time"] = (
        "Unavailable; preserved diagnostic failure at15.5days. Accepted-month totals do not include discarded partial work."
    )
    write_json(out / "runtime_summary.json", timing)
    return {"verified": True, "final_global": monthly[-1], "timing": timing}


def figures(root, arrays, geom, heat, regions, localvar):
    import matplotlib

    matplotlib.use("Agg")
    import matplotlib.pyplot as plt

    out = root / DESTINATION
    dest = out / "figures"
    dest.mkdir(exist_ok=False)

    def save(fig, name):
        fig.suptitle(
            "V02-R · recovered half-day CN/ABA · fixed-layer temperature anomaly",
            fontsize=12,
        )
        for ext in ["png", "pdf"]:
            fig.savefig(dest / f"{name}.{ext}", dpi=160, bbox_inches="tight")
        plt.close(fig)

    def draw(ax, fields, limit, title, positive=False):
        for h, f in fields.items():
            lon = (geom[h].longitude.values + 180) % 360 - 180
            order = np.argsort(lon)
            im = ax.pcolormesh(
                lon[order],
                geom[h].latitude.values,
                f[:, order],
                vmin=0 if positive else -limit,
                vmax=limit,
                cmap="viridis" if positive else "RdBu_r",
                shading="nearest",
                rasterized=True,
            )
        ax.set(
            xlim=(-180, 180),
            ylim=(-90, 90),
            title=title,
            xlabel="Longitude °E",
            ylabel="Latitude °N",
        )
        ax.set_facecolor("#d5d5d5")
        return im

    fig, axes = plt.subplots(1, 4, figsize=(20, 5), layout="constrained")
    for ax, i, title in zip(
        axes, [0, 1, 12, 60], ["1Feb1979 zero", "1Mar1979", "1Feb1980", "1Feb1984"]
    ):
        im = draw(ax, {h: a[i] for h, a in arrays.items()}, 2, title)
    fig.colorbar(
        im,
        ax=axes.tolist(),
        label="Fixed-layer temperature anomaly K; display±2, no scientific clipping",
        extend="both",
    )
    save(fig, "01_anomaly_evolution_from_zero")
    fig, axes = plt.subplots(1, 2, figsize=(14, 5), layout="constrained")
    t = np.arange(61)
    for k in ["signed_heat_J", "positive_heat_J", "negative_heat_J", "absolute_heat_J"]:
        axes[0].plot(
            t, [sum(heat[h][i][k] for h in heat) / 1e21 for i in range(61)], label=k
        )
    for h, name in [
        ("north", "North Atlantic"),
        ("north", "North Pacific"),
        ("south", "South Atlantic"),
        ("south", "Southern Indian Ocean"),
    ]:
        axes[1].plot(
            t,
            [0.0] + [r[name]["state"]["heat_J"] / 1e21 for r in regions[h]],
            label=name,
        )
    for ax in axes:
        ax.set(xlabel="Completed months", ylabel="10²¹J, signed/absolute as labelled")
        ax.legend(fontsize=7)
    save(fig, "02_heat_content_global_regional")
    fig, axes = plt.subplots(1, 2, figsize=(14, 5), layout="constrained")
    keys = [
        "atmospheric_forcing_J",
        "ekman_mean_gradient_J",
        "air_sea_damping_J",
        "horizontal_diffusion_J",
        "horizontal_advective_flux_J",
        "advection_divergence_correction_J",
        "obduction_damping_J",
    ]
    for k in keys:
        y = [
            sum(
                read(
                    production_path(root, "model", h, BASELINE_MONTHS[i])
                    / "budget.json"
                )[k]
                for h in heat
            )
            for i in range(1, 61)
        ]
        axes[0].plot(np.arange(1, 61), np.cumsum(y) / 1e21, label=k)
    for k in PROCESSES:
        axes[1].plot(
            np.arange(1, 61),
            np.cumsum([r["North Atlantic"]["process_J"][k] for r in regions["north"]])
            / 1e21,
            label=k,
        )
    for ax in axes:
        ax.set(xlabel="Completed months", ylabel="Actual cumulative10²¹J")
        ax.legend(fontsize=6)
    axes[0].set_title("Global implemented terms")
    axes[1].set_title("North Atlantic; cross-boundary transport retained")
    save(fig, "03_actual_cumulative_budgets")
    fig, axes = plt.subplots(2, 4, figsize=(20, 10), layout="constrained")
    source = {
        h: xr.open_dataset(
            production_path(root, "model", h, BASELINE_MONTHS[60]) / "tendencies.nc"
        )
        for h in heat
    }
    for ax, k in zip(axes.ravel(), PROCESSES + ["net_tendency", "numerical_residual"]):
        f = {h: d[k].values for h, d in source.items()}
        lim = max(max(float(np.nanmax(abs(v))) for v in f.values()), 1e-16)
        im = draw(ax, f, lim, k + " · Jan1984 actual mean")
        fig.colorbar(im, ax=ax, label="K/day")
    for d in source.values():
        d.close()
    save(fig, "04_spatial_actual_tendency_contributions")
    fig, axes = plt.subplots(2, 2, figsize=(14, 10), layout="constrained")
    for h in heat:
        axes[0, 0].plot(
            np.arange(1, 61),
            [r["full_active"]["state"]["rms"] for r in regions[h]],
            label=h + " spatial RMS",
        )
    for h, name in [
        ("north", "North Atlantic"),
        ("north", "North Pacific"),
        ("south", "South Atlantic"),
        ("south", "Southern Indian Ocean"),
    ]:
        axes[0, 1].plot(
            np.arange(1, 61), [r[name]["state"]["mean"] for r in regions[h]], label=name
        )
    im = draw(
        axes[1, 0],
        {h: np.sqrt(v) for h, v in localvar.items()},
        0.6,
        "Local temporal std; initialization excluded",
        True,
    )
    fig.colorbar(im, ax=axes[1, 0], label="K")
    for h, name in [
        ("north", "North Atlantic"),
        ("north", "North Pacific"),
        ("south", "South Atlantic"),
        ("south", "Southern Indian Ocean"),
    ]:
        x = persistence([r[name]["state"]["mean"] for r in regions[h]], maximum_lag=12)
        axes[1, 1].plot(x["lags_months"], x["correlation"], label=name)
    axes[1, 1].set(
        xlabel="Lag months", ylabel="Descriptive raw lag correlation;5years only"
    )
    for ax in [axes[0, 0], axes[0, 1], axes[1, 1]]:
        ax.legend(fontsize=6)
    axes[0, 0].set(xlabel="Completed months", ylabel="Spatial RMS K")
    axes[0, 1].set(xlabel="Completed months", ylabel="Area mean K")
    save(fig, "05_variability_regional_evolution_persistence")
    fig, axes = plt.subplots(1, 3, figsize=(16, 5), layout="constrained")
    for h, scope in [
        ("north", "Gulf Stream"),
        ("south", "Antarctic native-extreme parent"),
    ]:
        for phase, label in [
            ("recovery_half_quarter", "original warm state"),
            ("confirmation", "recovered warm state"),
        ]:
            p = out / f"{phase}_{h}.json"
            r = [x for x in read(p)["rows"] if x["scope"] == scope]
            axes[0 if h == "north" else 1].plot(
                [x["time_seconds"] / 86400 for x in r],
                [x["p99_K"] for x in r],
                label=label,
            )
    for ax in axes[:2]:
        ax.axhline(0.01, color="black", ls="--")
        ax.set(xlabel="February1980 elapsed days", ylabel="Risk-scope per-date p99 K")
        ax.legend(fontsize=7)
    with (
        xr.open_dataset(out / "model/north/1980-02/states.nc") as a,
        xr.open_dataset(out / "confirmation/north/states.nc") as b,
    ):
        for d, label in [(a, "half-day main"), (b, "quarter-day check")]:
            axes[2].plot(
                d.elapsed_seconds.values / 86400,
                d.temperature_anomaly.values[:, 107, 572],
                label=label,
            )
    axes[2].set(
        xlabel="February1980 elapsed days",
        ylabel="Fixed-layer anomaly K",
        title="Original failed Gulf point; recovered trajectory",
    )
    axes[2].legend(fontsize=7)
    save(fig, "06_recovery_confirmation_risk_monitoring")
