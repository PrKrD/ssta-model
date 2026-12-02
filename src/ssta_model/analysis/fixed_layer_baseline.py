"""Read-only diagnosis and partial-product reporting for the stopped V02 gate."""

import numpy as np
import xarray as xr

from ssta_model.analysis.baseline_sst import persistence
from ssta_model.boundary_consistency import code_records, write_json
from ssta_model.data.prepare import checksum
from ssta_model.fixed_layer_baseline import CONFIG, DESTINATION, PROCESSES
from ssta_model.historical_transport import verify_records
from ssta_model.targeted_convergence import read


def inspect(root):
    out = root / DESTINATION
    gate = read(out / "acceptance_gate.json")
    assert not gate["accepted"] and not gate["published"]
    heat = {}
    regions = {}
    arrays = {}
    geometries = {}
    localvar = {}
    all_cases = []
    for h in ["north", "south"]:
        with xr.open_dataset(out / f"{h}_geometry_initial.nc") as ds:
            geom = ds.load()
        geometries[h] = geom
        active = geom.active.values.astype(bool)
        area = geom.area.values
        files = sorted((out / "model" / h).glob("*/states.nc"))
        assert len(files) == 13
        values = [geom.temperature_anomaly.values]
        heat[h] = [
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
        regional = []
        for p in files:
            with xr.open_dataset(p) as ds:
                values.append(ds.temperature_anomaly.values[-1].copy())
            heat[h].append(read(p.parent / "heat_content.json"))
            regional.append(read(p.parent / "regional.json"))
        arrays[h] = np.array(values)
        regions[h] = regional
        localvar[h] = np.var(arrays[h][1:], axis=0)
        masks = read(out / "model" / h / "1980-02/regional.json")
        summaries = {}
        for name in masks:
            series = [r[name]["state"]["mean"] for r in regional if name in r]
            lag = persistence(series, maximum_lag=6)
            lag.pop("AR1_efolding_months", None)
            summaries[name] = {"regional_area_mean_K": series, "lag_correlations": lag}
        w = np.broadcast_to(area, arrays[h][1:].shape)[:, active]
        v = arrays[h][1:, active]
        mean = float(np.average(v, weights=w))
        seasonal = {}
        months = np.array([int(p.parent.name[-2:]) for p in files])
        for name, select in [
            ("all", np.ones(13, bool)),
            (
                "hemisphere_winter",
                np.isin(months, [12, 1, 2] if h == "north" else [6, 7, 8]),
            ),
        ]:
            z = v[select]
            ww = w[select]
            seasonal[name] = {
                "states": int(select.sum()),
                "spatial_rms_K": float(np.sqrt(np.average(z * z, weights=ww))),
                "weighted_mean_K": float(np.average(z, weights=ww)),
            }
        summaries["variance_definitions"] = {
            "pooled_space_time_variance_K2": float(
                np.average((v - mean) ** 2, weights=w)
            ),
            "area_weighted_local_temporal_variance_K2": float(
                np.average(localvar[h][active], weights=area[active])
            ),
            "area_weighted_local_temporal_std_K": float(
                np.average(np.sqrt(localvar[h][active]), weights=area[active])
            ),
            "seasonal": seasonal,
            "initialization_excluded": True,
            "warning": "13-month stopped trajectory from zero is not an equilibrated climate sample or a spin-up timescale estimate",
        }
        write_json(out / f"{h}_partial_variability.json", summaries)
    for phase in ["model", "control", "developed_check"]:
        for p in (out / phase).rglob("performance.json"):
            record = {
                "phase": phase,
                "path": str(p.parent.relative_to(out)),
                "performance": read(p),
                "budget": read(p.parent / "budget.json"),
            }
            solves = read(p.parent / "solves.json")
            stages = read(p.parent / "stages.json")
            adv = read(p.parent / "advection.json")
            mon = read(p.parent / "monitor.json")
            record.update(
                max_physical_W_m2=max(r["physical_maximum_W_m2"] for r in solves),
                max_physical_relative=max(
                    r["physical_norm_relative_residual"] for r in solves
                ),
                max_stage_heat_relative=max(
                    r["relative_budget_residual"] for r in stages
                ),
                max_advective_relative=max(
                    (r["relative_budget_residual"] for r in adv), default=0.0
                ),
                max_CFL=max((r["max_absolute_face_CFL"] for r in adv), default=0.0),
                minimum_K=min(r["minimum_K"] for r in mon),
                maximum_K=max(r["maximum_K"] for r in mon),
                max_neighbour_contrast_K=max(
                    r["neighbour_contrast_maximum_K"] for r in mon
                ),
                max_gradient_K_100km=max(r["gradient_rms_K_100km"] for r in mon),
                max_high_mode_K=max(abs(r["high_mode_projection_K"]) for r in mon),
            )
            assert (
                record["max_physical_W_m2"] <= 1e-6
                and record["max_physical_relative"] <= 1e-10
            )
            assert (
                record["max_stage_heat_relative"] <= 1e-10
                and record["max_advective_relative"] <= 1e-10
                and record["max_CFL"] <= 0.25 + 1e-12
            )
            assert record["budget"]["whole_step_relative_budget"] <= 1e-8
            assert record["performance"]["maximum_cell_closure_tolerance_ratio"] <= 1
            all_cases.append(record)
    write_json(
        out / "physical_verification.json",
        {
            "all_original_guards_passed": True,
            "cases": all_cases,
            "distinction": "Physical/cellwise closure passes; the separate pairwise temporal accuracy gate fails",
        },
    )
    timing = {
        phase: {
            k: sum(r["performance"][k] for r in all_cases if r["phase"] == phase)
            for k in [
                "integration_seconds",
                "implicit_seconds",
                "advection_seconds",
                "cell_diagnostic_seconds",
                "solver_diagnostic_seconds",
                "output_seconds",
                "advection_substeps",
                "coupling_intervals",
            ]
        }
        for phase in ["model", "control", "developed_check"]
    }
    timing["monitor_seconds"] = {
        phase: sum(
            sum(r["performance"]["monitor_seconds"].values())
            for r in all_cases
            if r["phase"] == phase
        )
        for phase in ["model", "control", "developed_check"]
    }
    timing["full_five_year_runtime_measured"] = False
    timing["reference_estimate"] = (
        "V01-G3 estimated12.44minutes combined for5years; V02 stopped after13months and adds cellwise diagnostic work. These partial measured times are not a five-year benchmark."
    )
    write_json(out / "runtime_summary.json", timing)
    failures = []
    for h in ["north", "south"]:
        r = read(out / f"developed_{h}.json")
        for failed in r["failures"]:
            x = {
                **failed,
                "hemisphere": h,
                "timestamp": str(
                    np.datetime64("1980-02-01T00:00:00")
                    + np.timedelta64(int(failed["time_seconds"]), "s")
                ),
            }
            with (
                xr.open_dataset(out / "model" / h / "1980-02/states.nc") as a,
                xr.open_dataset(out / "developed_check" / h / "states.nc") as b,
            ):
                ia = int(
                    np.flatnonzero(a.elapsed_seconds.values == failed["time_seconds"])[
                        0
                    ]
                )
                ib = int(
                    np.flatnonzero(b.elapsed_seconds.values == failed["time_seconds"])[
                        0
                    ]
                )
                y, z = failed["row"], failed["column"]
                x.update(
                    one_day_K=float(a.temperature_anomaly.values[ia, y, z]),
                    quarter_day_K=float(b.temperature_anomaly.values[ib, y, z]),
                    warm_initial_identical=bool(
                        np.array_equal(
                            a.temperature_anomaly.values[0],
                            b.temperature_anomaly.values[0],
                            equal_nan=True,
                        )
                    ),
                )
            failures.append(x)
    write_json(
        out / "failure_diagnosis.json",
        {
            "failures": failures,
            "classification": "Local coupled temporal accuracy, not a physical guard/heat closure failure",
            "boundary": "Identical one-day control endpoints and physical-time interpolation; control-policy differences are excluded",
            "attribution": "No unique attribution among splitting, reconstruction/advection and implicit processes established; no process-isolation experiment performed",
            "reference_uncertainty": "Quarter-day is a finite comparison, not exact truth; the declared pairwise gate still fails",
            "no_material_unexplained_ringing_identified": True,
            "scientific_run_stopped": True,
            "no_policy_switch_or_restart": True,
        },
    )
    figures(root, arrays, geometries, heat, regions, localvar)
    return {
        "failure": failures,
        "timing": timing,
        "last_heat": {h: v[-1] for h, v in heat.items()},
    }


def figures(root, arrays, geometries, heat, regions, localvar):
    import matplotlib

    matplotlib.use("Agg")
    import matplotlib.pyplot as plt

    out = root / DESTINATION
    dest = out / "figures"
    dest.mkdir(exist_ok=False)

    def save(fig, name):
        fig.suptitle(
            "V02 STOPPED — partial13-month trajectory; developed-state gate failed",
            fontsize=12,
        )
        for ext in ["png", "pdf"]:
            fig.savefig(dest / f"{name}.{ext}", dpi=160, bbox_inches="tight")
        plt.close(fig)

    def draw(ax, fields, limit, label, positive=False):
        for h, field in fields.items():
            g = geometries[h]
            lon = (g.longitude.values + 180) % 360 - 180
            order = np.argsort(lon)
            im = ax.pcolormesh(
                lon[order],
                g.latitude.values,
                field[:, order],
                vmin=0 if positive else -limit,
                vmax=limit,
                cmap="viridis" if positive else "RdBu_r",
                shading="nearest",
                rasterized=True,
            )
        ax.set(
            xlim=(-180, 180),
            ylim=(-90, 90),
            title=label,
            xlabel="Longitude °E",
            ylabel="Latitude °N",
        )
        return im

    fig, axes = plt.subplots(1, 4, figsize=(19, 4.5), layout="constrained")
    for ax, i, label in zip(
        axes,
        [0, 1, 7, 13],
        ["1Feb1979 zero initialization", "1Mar1979", "1Sep1979", "1Mar1980 stopped"],
    ):
        im = draw(ax, {h: a[i] for h, a in arrays.items()}, 2.0, label)
    fig.colorbar(
        im,
        ax=axes.tolist(),
        label="Fixed-layer temperature anomaly K; display±2K, no data clipping",
        extend="both",
    )
    save(fig, "01_partial_anomaly_generation")
    fig, axes = plt.subplots(1, 2, figsize=(13, 5), layout="constrained")
    t = np.arange(14)
    for h in heat:
        axes[0].plot(t, [x["signed_heat_J"] / 1e21 for x in heat[h]], label=h)
    for key in [
        "signed_heat_J",
        "positive_heat_J",
        "negative_heat_J",
        "absolute_heat_J",
    ]:
        axes[0].plot(
            t,
            [sum(heat[h][i][key] for h in heat) / 1e21 for i in range(14)],
            label="combined " + key,
            ls="--",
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
        ax.set(
            xlabel="Completed months from zero",
            ylabel="Signed/absolute heat,10²¹J as labelled",
        )
        ax.legend(fontsize=7)
    save(fig, "02_partial_heat_content")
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
    files = {h: sorted((out / "model" / h).glob("*/budget.json")) for h in heat}
    for key in keys:
        v = [sum(read(files[h][i])[key] for h in heat) for i in range(13)]
        axes[0].plot(np.arange(1, 14), np.cumsum(v) / 1e21, label=key)
    for name in PROCESSES:
        v = [
            regions["north"][i]["North Atlantic"]["process_J"][name] for i in range(13)
        ]
        axes[1].plot(np.arange(1, 14), np.cumsum(v) / 1e21, label=name)
    for ax in axes:
        ax.set(xlabel="Completed months", ylabel="Cumulative signed10²¹J")
        ax.legend(fontsize=6)
    axes[0].set_title("Global actual process ledgers")
    axes[1].set_title("North Atlantic; boundary fluxes retained in cell increments")
    save(fig, "03_partial_cumulative_process_budgets")
    fig, axes = plt.subplots(2, 4, figsize=(20, 9), layout="constrained")
    fields = {
        h: xr.open_dataset(out / "model" / h / "1980-02/tendencies.nc") for h in heat
    }
    for ax, key in zip(
        axes.ravel(), PROCESSES + ["net_tendency", "numerical_residual"]
    ):
        f = {h: d[key].values for h, d in fields.items()}
        maximum = max(float(np.nanmax(abs(v))) for v in f.values())
        limit = max(maximum, 1e-16)
        im = draw(ax, f, limit, key)
        fig.colorbar(im, ax=ax, label="K/day")
    for x in fields.values():
        x.close()
    save(fig, "04_actual_partial_monthly_tendencies")
    fig, axes = plt.subplots(2, 2, figsize=(13, 10), layout="constrained")
    for h in heat:
        r = regions[h]
        axes[0, 0].plot(
            np.arange(1, 14),
            [x["full_active"]["state"]["rms"] for x in r],
            label=h + " spatial RMS",
        )
        axes[0, 1].plot(
            np.arange(1, 14),
            [
                x["full_active"]["state"]["rms"] ** 2
                - x["full_active"]["state"]["mean"] ** 2
                for x in r
            ],
            label=h,
        )
    axes[0, 0].set(ylabel="K", xlabel="Months from zero")
    axes[0, 1].set(
        ylabel="Area-weighted spatial variance K²", xlabel="Completed months"
    )
    for ax in axes[0]:
        ax.legend()
    im = draw(
        axes[1, 0],
        {h: np.sqrt(v) for h, v in localvar.items()},
        0.6,
        "Local temporal std;13endpoints, initialization excluded",
        positive=True,
    )
    fig.colorbar(im, ax=axes[1, 0], label="K; symmetric map scale")
    for h, name in [
        ("north", "North Atlantic"),
        ("north", "North Pacific"),
        ("south", "South Atlantic"),
        ("south", "Southern Indian Ocean"),
    ]:
        axes[1, 1].plot(
            np.arange(1, 14), [x[name]["state"]["mean"] for x in regions[h]], label=name
        )
    axes[1, 1].set(xlabel="Completed months", ylabel="Area-mean fixed-layer anomaly K")
    axes[1, 1].legend(fontsize=7)
    save(fig, "05_partial_variability_regional_evolution")
    fig, axes = plt.subplots(1, 3, figsize=(16, 5), layout="constrained")
    for h in heat:
        rows = read(out / f"developed_{h}.json")["rows"]
        scope = "Gulf Stream" if h == "north" else "Antarctic native-extreme parent"
        r = [x for x in rows if x["scope"] == scope]
        axes[0].plot(
            [x["time_seconds"] / 86400 for x in r],
            [x["p99_K"] for x in r],
            ".-",
            label=scope,
        )
    axes[0].axhline(0.01, color="black", ls="--")
    axes[0].set(xlabel="February1980 elapsed days", ylabel="Per-date p99 difference K")
    axes[0].legend(fontsize=7)
    with (
        xr.open_dataset(out / "model/north/1980-02/states.nc") as a,
        xr.open_dataset(out / "developed_check/north/states.nc") as b,
    ):
        ia = int(np.flatnonzero(a.elapsed_seconds.values == 11 * 86400)[0])
        ib = int(np.flatnonzero(b.elapsed_seconds.values == 11 * 86400)[0])
        im = draw(
            axes[1],
            {
                "north": a.temperature_anomaly.values[ia]
                - b.temperature_anomaly.values[ib]
            },
            0.014,
            "12Feb1980 one−quarter day",
        )
        axes[1].set(xlim=(-80, -65), ylim=(30, 43))
        fig.colorbar(im, ax=axes[1], label="K")
        for d, label in [(a, "one day principal"), (b, "quarter day verification")]:
            axes[2].plot(
                d.elapsed_seconds.values / 86400,
                d.temperature_anomaly.values[:, 107, 572],
                label=label,
            )
    axes[2].set(
        xlabel="February1980 elapsed days",
        ylabel="Actual completed target anomaly K",
        title="36.625°N,73.875°W",
    )
    axes[2].legend(fontsize=7)
    save(fig, "06_failed_developed_state_gate")


def verify(root):
    out = root / DESTINATION
    before = read(out / "preservation_before.json")
    verify_records(root, before)
    definition = read(out / "definition.json")
    verify_records(out / "execution_sources", definition["code_sha256"])
    assert checksum(root / CONFIG) == definition["configuration_sha256"]
    gate = read(out / "acceptance_gate.json")
    assert (
        not gate["accepted"]
        and not gate["published"]
        and not gate["remaining_years_started"]
    )
    count = 0
    for phase in ["model", "control"]:
        for h in ["north", "south"]:
            folders = sorted((out / phase / h).glob("*/performance.json"))
            assert len(folders) == 13
            with xr.open_dataset(out / f"{h}_geometry_initial.nc") as g:
                active = g.active.values.astype(bool)
                previous = g.temperature_anomaly.values.copy()
                assert (
                    np.all(previous[active] == 0) and np.isnan(previous[~active]).all()
                )
            for path in folders:
                ex = read(path.parent / "execution.json")
                assert ex["geometry_identity"] == definition["geometry_identity"][h]
                with (
                    xr.open_dataset(path.parent / "states.nc") as d,
                    xr.open_dataset(path.parent / "tendencies.nc") as t,
                ):
                    if d.sizes["time"] > 1:
                        np.testing.assert_array_equal(
                            d.temperature_anomaly.values[0], previous
                        )
                    final = d.temperature_anomaly.values[-1]
                    assert (
                        final.dtype == np.dtype("f8")
                        and np.isfinite(final[active]).all()
                        and np.isnan(final[~active]).all()
                    )
                    duration = float(
                        (
                            (np.datetime64(ex["month"], "M") + 1).astype(
                                "datetime64[s]"
                            )
                            - np.datetime64(ex["month"]).astype("datetime64[s]")
                        )
                        / np.timedelta64(1, "s")
                    )
                    residual = (
                        final
                        - previous
                        - sum(t[k].values for k in PROCESSES) * (duration / 86400)
                    )
                    np.testing.assert_allclose(
                        residual[active],
                        t.numerical_residual.values[active] * (duration / 86400),
                        atol=1e-13,
                        rtol=1e-5,
                    )
                    previous = final.copy()
                count += 1
    if (out / "provenance.json").exists():
        p = read(out / "provenance.json")
        verify_records(root, p["products"])
        assert code_records(root) == p["final_code_sha256"]
        verify_records(root, p["publication_sources"])
    return {
        "protected_files_unchanged": len(before),
        "accepted_continuous_hemisphere_months": count,
        "five_year_completion": False,
        "published": False,
        "no_original_source_files_changed": True,
    }


def seal(root):
    out = root / DESTINATION
    result = verify(root)
    write_json(out / "final_verification.json", result)
    write_json(
        out / "provenance.json",
        {
            "products": {
                str(p.relative_to(root)): checksum(p)
                for p in out.rglob("*")
                if p.is_file()
            },
            "final_code_sha256": code_records(root),
            "publication_sources": {
                x: checksum(root / x)
                for x in [
                    CONFIG,
                    "docs/v02_fixed_layer_baseline.md",
                    "experiments/run_v02_fixed_layer_baseline.py",
                    "tests/test_fixed_layer_baseline.py",
                ]
            },
            "status": "Stopped scientific evidence; never a verified/published V02 baseline",
        },
    )
