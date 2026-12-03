"""V03-C: offline endpoint budgets using immutable accepted trajectories."""

import shutil
from time import perf_counter

import numpy as np
import xarray as xr
from scipy.sparse import load_npz

from ssta_model.analysis import variability as stat
from ssta_model.analysis.expanded_annual_response import saved_basis
from ssta_model.analysis.historical_transport import REGION_NAMES
from ssta_model.analysis.modern_circulation import domains
from ssta_model.analysis.quadratic_temperature import (
    quadratic_allocation,
    relaxation_days,
)
from ssta_model.annual_forcing_verification import verify as verify_b2
from ssta_model.argo_observations import write_dataset
from ssta_model.atmospheric_forcing_characterization import read, save
from ssta_model.boundary_consistency import code_records
from ssta_model.data.prepare import checksum
from ssta_model.data.preview_history import BASELINE_MONTHS
from ssta_model.expanded_annual_forcing import DESTINATION as B2
from ssta_model.expanded_annual_forcing import accepted_path, config
from ssta_model.fixed_layer_baseline import PROCESSES
from ssta_model.historical_transport import verify_records
from ssta_model.recovered_baseline import production_path

DESTINATION = "runs/scientific_analysis/v03c_temperature_variability_budget"
PRODUCTS = DESTINATION + "/verified_analysis"
SOURCES = [
    "src/ssta_model/analysis/quadratic_temperature.py",
    "src/ssta_model/temperature_variability_budget.py",
    "experiments/diagnose_v03c_variability.py",
    "tests/test_quadratic_temperature.py",
]
REPORT = "docs/v03c_temperature_variability_budget.md"
LABELS = ["annual12_model", "annual12_control", "annual24_model", "annual24_control"]
HBINS = ["H_lt50", "H_50_150", "H_ge150"]
GROUPS = REGION_NAMES + HBINS
COMPONENTS = [*PROCESSES, "numerical_residual"]


def records(root):
    """Extend the accepted preservation chain; never rewrite historical seals."""
    prior = root / B2
    result = read(prior / "preservation_before.json")
    result.update(read(prior / "integrity.json"))
    result.update(
        {
            str(p.relative_to(root)): checksum(p)
            for p in prior.rglob("*")
            if p.is_file() and p.name != ".DS_Store"
        }
    )
    return result


def snapshot(root, phase, names):
    out = root / PRODUCTS / "sources" / phase
    if out.exists():
        raise FileExistsError("Preserve original source archives")
    hashes = {n: checksum(root / n) for n in names}
    for name in names:
        p = out / name
        p.parent.mkdir(parents=True, exist_ok=True)
        shutil.copyfile(root / name, p)
    save(out / "manifest.json", hashes)


def masks(regions, depth):
    return {k: regions[k] for k in REGION_NAMES} | {
        "H_lt50": depth < 50,
        "H_50_150": (depth >= 50) & (depth < 150),
        "H_ge150": depth >= 150,
    }


def geometry(root):
    arrays = {k: [] for k in ["active", "area", "depth", "exchange", "lat", "lon"]}
    regions = {k: [] for k in REGION_NAMES}
    for h in ["north", "south"]:
        with xr.open_dataset(
            root / config(root)["inputs"]["reference"] / f"{h}_geometry_initial.nc"
        ) as g:
            aa = g.active.values.astype(bool)
            arrays["active"].append(aa.ravel())
            arrays["area"].append(g.area.values.ravel())
            arrays["depth"].append(g.H.values.ravel())
            yy, xx = np.meshgrid(g.latitude.values, g.longitude.values, indexing="ij")
            arrays["lat"].append(yy.ravel())
            arrays["lon"].append(xx.ravel())
            dd = domains(g.latitude.values, g.longitude.values)
            for k in regions:
                regions[k].append(dd[k].ravel())
            assert np.all(g.temperature_anomaly.values[aa] == 0)
        with xr.open_dataset(
            root / f"data/processed/cnes_cls22_candidate/E3_{h}_coarse.nc"
        ) as d:
            arrays["exchange"].append(
                np.where(d.supported.values, d["lambda"].values, 0).ravel()
            )
    arrays = {k: np.concatenate(v) for k, v in arrays.items()}
    return arrays, {k: np.concatenate(v) for k, v in regions.items()}


def statistics(value, area, groups, cells, old):
    """Original O02 estimators, bases and fixed spatial pairs; no Argo reanalysis."""
    summary, eofs, projected = {}, {}, {}
    for region in GROUPS:
        use = groups[region]
        x, a = value[1:, use], area[use]
        amp = stat.amplitude(x, a)
        summary[region] = amp["summary"]
        if region in REGION_NAMES:
            e = stat.eof(x, a)
            eofs[region] = {k: e[k] for k in ["eigenvalues", "fractions", "rank"]}
            basis = saved_basis(old, "primary", region, "observed_basis", cells[use])
            projection = stat.project(x, basis, a)
            projection.pop("scores_K")
            projected[region] = projection
    coherence = {}
    for basin in REGION_NAMES[3:]:
        with np.load(old / f"pairs_{basin.replace(' ', '_')}.npz") as p:
            coherence[basin] = stat.coherence(
                value[1:],
                area,
                p["pairs"],
                p["distance_km"],
                p["direction"],
                p["bin_edges_km"],
            )
    amp = stat.amplitude(value[1:], area)
    return {
        "regional": summary,
        "eofs": eofs,
        "observed_basis": projected,
        "coherence": coherence,
    }, amp


def analyze(root):
    started = perf_counter()
    out = root / PRODUCTS
    if out.exists():
        raise FileExistsError(
            "Preserve existing V03-C evidence; diagnose before resuming"
        )
    out.mkdir(parents=True)
    prior_preflight = root / DESTINATION / "preflight.json"
    prior = (
        {
            "reused_preflight_sha256": checksum(prior_preflight),
            "verified": read(prior_preflight)["prior_readonly_verification"],
        }
        if prior_preflight.exists()
        else verify_b2(root)
    )
    save(
        out / "preflight.json",
        {
            "scientific_output_upper_estimate_bytes": 140_000_000,
            "estimated_runtime_seconds": [120, 360],
            "estimated_peak_memory_bytes": 1_500_000_000,
            "free_bytes_before": shutil.disk_usage(root).free,
            "no_integrations_or_input_duplication": True,
            "prior_readonly_verification": prior,
        },
    )
    earlier = root / DESTINATION / "preservation_before.json"
    before = read(earlier) if earlier.exists() else records(root)
    verify_records(root, before)
    save(out / "preservation_before.json", before)
    snapshot(root, "execution", list(code_records(root)) + SOURCES[2:])
    old = root / "runs/scientific_analysis/o02_statistical_evaluation"
    with xr.open_dataset(old / "common_grid_model.nc") as d:
        cells, area, depth = d.cell.values, d.active_overlap_area.values, d.H_m.values
        lat, lon = d.latitude.values, d.longitude.values
        months = d.integration_month.values.astype("datetime64[M]")
        np.testing.assert_array_equal(months, BASELINE_MONTHS[1:])
    operator = load_npz(
        root
        / "runs/scientific_analysis/o01_argo_fixed_layer_observations/model_volume_weights.npz"
    )[cells].tocsr()
    geom, regions = geometry(root)
    active = geom["active"]
    physical = np.flatnonzero(active)
    common_regions = {
        k: v.ravel()[cells]
        for k, v in domains(np.arange(-64.5, 80), np.arange(-179.5, 180)).items()
    }
    groups = [
        masks({k: v[active] for k, v in regions.items()}, geom["depth"][active]),
        masks(common_regions, depth),
    ]
    weights = [
        (geom["area"][active], (geom["area"] * geom["depth"])[active]),
        (area, np.asarray(operator.sum(axis=1)).ravel()),
    ]

    def aggregate(x):
        return stat.aggregate_model(operator, x, active)

    days = np.array(
        [
            float(
                ((m + 1).astype("datetime64[D]") - m.astype("datetime64[D]"))
                / np.timedelta64(1, "D")
            )
            for m in months
        ]
    )
    # trajectory, support, reference, weight, group, interval, component, sign
    budget = np.empty((4, 2, 2, 2, len(GROUPS), 60, 7, 3))
    endpoints = np.empty((4, 2, 2, 2, len(GROUPS), 61))
    totals = np.array(
        [
            [[w[mask].sum() for mask in gr.values()] for w in ww]
            for gr, ww in zip(groups, weights)
        ]
    )
    stats, closure, source_index, map_data, context = {}, {}, {}, {}, {}
    for j, label in enumerate(LABELS):
        annual, phase = label.split("_")
        path = production_path if annual == "annual12" else accepted_path
        native = []
        paths = []
        for h in ["north", "south"]:
            values = []
            hp = []
            for month in months:
                p = path(root, phase, h, month)
                assert not (p / "failure.json").exists()
                with xr.open_dataset(p / "states.nc") as d:
                    assert d.temperature_anomaly.dtype == np.dtype("f8")
                    assert d.time.values[-1] == (month + 1).astype("datetime64[ns]")
                    values.append(d.temperature_anomaly.values[-1].ravel())
                hp.append(str(p.relative_to(root)))
            native.append(np.stack(values))
            paths.append(hp)
        full = np.concatenate(native, axis=1)
        full = np.concatenate([np.where(active, 0.0, np.nan)[None], full])
        common = aggregate(full)
        np.testing.assert_array_equal(common[0], 0)
        for cached, name in [
            (old / "common_grid_model.nc", "annual12_model"),
            (root / B2 / "response/common_grid_model.nc", "annual24_model"),
        ]:
            if label == name:
                with xr.open_dataset(cached) as d:
                    np.testing.assert_allclose(
                        common[1:], d.temperature_anomaly.values, atol=2e-15, rtol=2e-14
                    )
        source_index[label] = {
            "paths_north_south": paths,
            "initial": "Exactly zero, verified against accepted geometry",
            "saved_states": 61,
            "completed_intervals": 60,
        }
        values = [full[:, active], common]
        refs = [v[1:].mean(0) for v in values]
        cumulative = [np.zeros((2, 7, v.shape[1])) for v in values]
        forcing_sum = [np.zeros(v.shape[1]) for v in values]
        forcing_sq = [np.zeros(v.shape[1]) for v in values]
        for s, v in enumerate(values):
            for r, reference in enumerate([0.0, refs[s]]):
                for w, ww in enumerate(weights[s]):
                    for g, mask in enumerate(groups[s].values()):
                        endpoints[j, s, r, w, g] = 0.5 * (
                            (v[:, mask] - np.broadcast_to(reference, v.shape[1])[mask])
                            ** 2
                            @ (ww[mask] / ww[mask].sum())
                        )
        maximum_state = 0.0
        maximum_quadratic = 0.0
        maximum_residual = 0.0
        maximum_projection = 0.0
        for i in range(60):
            inc = []
            for hp in paths:
                with xr.open_dataset(root / hp[i] / "tendencies.nc") as t:
                    inc.append(
                        np.stack([t[k].values.ravel() for k in COMPONENTS]) * days[i]
                    )
                    if "native_cap_projection" in t:
                        maximum_projection = max(
                            maximum_projection,
                            float(
                                np.nanmax(abs(t.native_cap_projection.values * days[i]))
                            ),
                        )
            increment = np.concatenate(inc, axis=1)
            common_inc = aggregate(increment)
            maximum_state = max(
                maximum_state,
                float(np.max(abs((full[i + 1] - full[i] - increment.sum(0))[active]))),
            )
            maximum_residual = max(
                maximum_residual, float(np.max(abs(increment[-1, active])))
            )
            for s, delta in enumerate([increment[:, active], common_inc]):
                force = delta[:2].sum(0) / days[i]
                forcing_sum[s] += force
                forcing_sq[s] += force**2
                for r, reference in enumerate([0.0, refs[s]]):
                    alloc, change, error = quadratic_allocation(
                        values[s][i], values[s][i + 1], delta[:-1], delta[-1], reference
                    )
                    maximum_quadratic = max(maximum_quadratic, float(abs(error).max()))
                    cumulative[s][r] += alloc
                    for w, ww in enumerate(weights[s]):
                        for g, mask in enumerate(groups[s].values()):
                            a = alloc[:, mask]
                            wt = ww[mask] / ww[mask].sum()
                            budget[j, s, r, w, g, i] = np.stack(
                                [a @ wt, np.maximum(a, 0) @ wt, np.minimum(a, 0) @ wt],
                                axis=-1,
                            )
        closure[label] = {
            "max_state_identity_error_K": maximum_state,
            "max_quadratic_identity_error_K2": maximum_quadratic,
            "max_retained_residual_increment_K": maximum_residual,
            "max_native_cap_projection_increment_K": maximum_projection,
            "native_cap_projection_already_in_diffusion": True,
        }
        for s, support in enumerate(["physical", "common"]):
            write_dataset(
                xr.Dataset(
                    {
                        "cumulative_allocation": (
                            ("reference", "process", "cell"),
                            cumulative[s],
                        )
                    },
                    coords={
                        "reference": ["zero", "temporal_mean"],
                        "process": COMPONENTS,
                        "cell": physical if s == 0 else cells,
                    },
                    attrs={
                        "units": "K2",
                        "physical_geometry_reference": config(root)["inputs"][
                            "reference"
                        ],
                        "support": support,
                        "definition": "Sum of monthly midpoint times actual integrated increments, residual retained",
                    },
                ),
                out / f"{label}_{support}_budget_maps.nc",
            )
        stats[label], amp = statistics(common, area, groups[1], cells, old)
        map_data[f"{label}_variance"] = ("cell", amp["local_variance"])
        map_data[f"{label}_acf1"] = ("cell", amp["local_acf"][0])
        surface, times = relaxation_days(
            geom["depth"][active],
            geom["exchange"][active] if phase == "model" else np.zeros(active.sum()),
            **{k: config(root)["physics"][k] for k in ["rho", "cp", "gamma"]},
        )
        rates = np.where(active, 0.0, np.nan)
        rates[active] = surface
        exchange = np.where(active, 0.0, np.nan)
        if phase == "model":
            exchange[active] = geom["exchange"][active]
        else:
            exchange[active] = 0.0
        surface_common, exchange_common = (
            aggregate(rates[None])[0],
            aggregate(exchange[None])[0],
        )
        common_times = {
            "surface": 1 / (surface_common * 86400),
            "combined": 1 / ((surface_common + exchange_common) * 86400),
            "exchange": np.divide(
                1.0,
                exchange_common * 86400,
                out=np.full(len(cells), np.nan),
                where=exchange_common > 0,
            ),
        }
        forcing_var = np.maximum(forcing_sq[1] / 60 - (forcing_sum[1] / 60) ** 2, 0)
        map_data[f"{label}_forcing_std_K_day"] = ("cell", np.sqrt(forcing_var))
        for k, v in common_times.items():
            map_data[f"{label}_{k}_days"] = ("cell", v)
        context[label] = {}
        for region, use in groups[1].items():
            w = area[use] / area[use].sum()
            local = amp["local_variance"][use]
            lag = amp["local_acf"][0, use]
            context[label][region] = {
                "forcing_temporal_variance_K2_day2": float(w @ forcing_var[use]),
                "timescale_days": {
                    k: {
                        "area_mean_finite": float(
                            np.average(
                                v[use][np.isfinite(v[use])],
                                weights=area[use][np.isfinite(v[use])],
                            )
                        )
                        if np.isfinite(v[use]).any()
                        else None,
                        "finite_area_fraction": float(w @ np.isfinite(v[use])),
                    }
                    for k, v in common_times.items()
                },
                "descriptive_pattern_correlations": {
                    k: {
                        "with_variance": stat.pattern_correlation(
                            np.log10(v[use]), local, area[use]
                        ),
                        "with_lag1": stat.pattern_correlation(
                            np.log10(v[use]), lag, area[use]
                        ),
                        "with_forcing_variance": stat.pattern_correlation(
                            np.log10(v[use]), forcing_var[use], area[use]
                        ),
                    }
                    for k, v in common_times.items()
                    if k != "exchange"
                },
            }
        # Native applied rates/timescales: compact maps, no copied geometry.
        if annual == "annual12":
            write_dataset(
                xr.Dataset(
                    {k: ("cell", v) for k, v in times.items()},
                    coords={"cell": physical},
                    attrs={
                        "units": "days",
                        "absent_exchange": "NaN; no finite relaxation time",
                        "combined": "descriptive sum of local rates; not model decorrelation",
                    },
                ),
                out / f"{phase}_physical_timescales.nc",
            )
        print(
            label,
            stats[label]["regional"]["Global"]["area_mean_local_variance_K2"],
            closure[label],
            flush=True,
        )
    coords = {
        "trajectory": LABELS,
        "support": ["physical", "common"],
        "reference": ["zero", "temporal_mean"],
        "weight": ["area", "volume"],
        "group": GROUPS,
        "interval": months.astype(str),
        "process": COMPONENTS,
        "sign": ["net", "positive", "negative"],
        "state": np.arange(61),
    }
    dims = (
        "trajectory",
        "support",
        "reference",
        "weight",
        "group",
        "interval",
        "process",
        "sign",
    )
    ds = xr.Dataset(
        {
            "allocation": (dims, budget),
            "endpoint_quadratic": (dims[:5] + ("state",), endpoints),
            "normalization": (("support", "weight", "group"), totals),
        },
        coords=coords,
        attrs={
            "allocation_units": "K2 per monthly interval, normalized by indicated area or physical volume",
            "integrals": "allocation*normalization gives K2 m2 or K2 m3; never heat J",
            "reference": "Own mean of 60 completed endpoints; constant applied also to initial state",
            "common_products": "Original O02 volume aggregation applied to states and increments before quadratic products",
            "limitations": "Endpoint allocation, not instantaneous variance production nor decomposition of time-average variance",
        },
    )
    write_dataset(ds, out / "monthly_quadratic_budgets.nc")
    cumulative = ds[["allocation"]].cumsum("interval")
    write_dataset(cumulative, out / "cumulative_quadratic_budgets.nc")
    seasons = np.array(["DJF", "MAM", "JJA", "SON"])[
        ((months.astype(int) % 12 + 1) % 12) // 3
    ]
    seasonal = xr.concat(
        [
            ds.allocation.isel(interval=np.flatnonzero(seasons == s)).sum("interval")
            for s in ["DJF", "MAM", "JJA", "SON"]
        ],
        dim=xr.IndexVariable("season", ["DJF", "MAM", "JJA", "SON"]),
    )
    write_dataset(
        xr.Dataset(
            {
                "summed_allocation_K2": seasonal,
                "interval_count": (
                    "season",
                    [(seasons == s).sum() for s in ["DJF", "MAM", "JJA", "SON"]],
                ),
            }
        ),
        out / "seasonal_quadratic_budgets.nc",
    )
    write_dataset(
        xr.Dataset(
            map_data,
            coords={
                "cell": cells,
                "latitude": ("cell", lat),
                "longitude": ("cell", lon),
                "H_m": ("cell", depth),
            },
            attrs={
                "timescales": "Volume-aggregate local rates then inverse; descriptive effective footprint relaxation only"
            },
        ),
        out / "common_diagnostic_maps.nc",
    )
    save(out / "statistics.json", stats)
    save(out / "timescale_context.json", context)
    save(out / "closure.json", closure)
    save(out / "accepted_sources.json", source_index)
    np.testing.assert_allclose(
        budget[..., 0].sum(axis=-1).sum(axis=-1),
        endpoints[..., -1] - endpoints[..., 0],
        atol=2e-11,
        rtol=1e-10,
    )
    save(
        out / "reused_observations.json",
        {
            n: {"path": str((old / n).relative_to(root)), "sha256": checksum(old / n)}
            for n in [
                "regional_statistics.json",
                "eof_statistics.json",
                "observed_basis_projections.json",
                "spatial_coherence.json",
                "sampling_windows.json",
                "physical_context.json",
            ]
        },
    )
    figures(out, stats, budget, context)
    verify_records(root, before)
    save(
        out / "analysis_runtime.json",
        {
            "complete": True,
            "seconds": perf_counter() - started,
            "bytes_before_finalization": sum(
                p.stat().st_size for p in out.rglob("*") if p.is_file()
            ),
            "free_bytes_after_analysis": shutil.disk_usage(root).free,
        },
    )
    return closure


def figures(out, stats, budget, context):
    import matplotlib

    matplotlib.use("Agg")
    import matplotlib.pyplot as plt

    fig, ax = plt.subplots(1, 2, figsize=(12, 4))
    for label in LABELS:
        ax[0].plot(
            np.arange(1, 13),
            stats[label]["regional"]["Global"]["area_mean_local_acf"],
            label=label,
        )
        ax[1].plot(
            np.arange(1, 6),
            np.cumsum(stats[label]["eofs"]["Global"]["fractions"][:5]),
            label=label,
        )
    ax[0].set(xlabel="Lag months", ylabel="Mean local correlation")
    ax[0].legend(fontsize=8)
    ax[1].set(xlabel="Leading EOF count", ylabel="Cumulative variance fraction")
    family = [fig]
    fig, ax = plt.subplots(2, 2, figsize=(12, 8))
    for j, label in enumerate(LABELS):
        for p, name in enumerate(COMPONENTS):
            ax.flat[j].plot(
                np.arange(1, 61), np.cumsum(budget[j, 1, 0, 0, 0, :, p, 0]), label=name
            )
        ax.flat[j].set(
            title=label,
            xlabel="Completed month",
            ylabel="Cumulative common-area allocation K²",
        )
    ax.flat[0].legend(fontsize=6)
    family.append(fig)
    fig, ax = plt.subplots(1, 2, figsize=(12, 4))
    for label in LABELS:
        ax[0].plot(
            HBINS,
            [stats[label]["regional"][b]["area_mean_local_variance_K2"] for b in HBINS],
            "o-",
            label=label,
        )
        ax[1].plot(
            HBINS,
            [
                context[label][b]["timescale_days"]["combined"]["area_mean_finite"]
                for b in HBINS
            ],
            "o-",
            label=label,
        )
    ax[0].set(ylabel="Local temporal variance K²")
    ax[0].legend(fontsize=8)
    ax[1].set(ylabel="Descriptive local relaxation days")
    family.append(fig)
    for i, fig in enumerate(family, 1):
        fig.tight_layout()
        fig.savefig(out / f"figure_{i}.png", dpi=150)
        fig.savefig(out / f"figure_{i}.pdf")
        plt.close(fig)


def finalize(root):
    out = root / PRODUCTS
    if (out / "integrity.json").exists():
        raise FileExistsError("Existing seal is immutable; use verify")
    assert read(out / "analysis_runtime.json")["complete"]
    assert read(out / "software_verification.json")["passed"]
    snapshot(root, "publication", SOURCES + [REPORT])
    save(
        out / "acceptance.json",
        {
            "offline_diagnosis_complete": True,
            "no_new_integrations": True,
            "no_default_or_physics_changes": True,
            "original_acceptance_and_failed_evidence_unchanged": True,
            "monthly_endpoint_allocation_not_instantaneous_variance_production": True,
        },
    )
    all_outputs = root / DESTINATION
    assert (
        sum(p.stat().st_size for p in all_outputs.rglob("*") if p.is_file())
        < 150_000_000
    )
    save(
        out / "integrity.json",
        {
            str(p.relative_to(root)): checksum(p)
            for p in all_outputs.rglob("*")
            if p.is_file() and p.name != ".DS_Store"
        }
        | {n: checksum(root / n) for n in SOURCES + [REPORT]},
    )
    return verify(root)


def verify(root):
    out = root / PRODUCTS
    verify_records(root, read(out / "preservation_before.json"))
    sealed = read(out / "integrity.json")
    verify_records(root, sealed)
    for attempt in [root / DESTINATION, out]:
        for p in (attempt / "sources").glob("*/manifest.json"):
            verify_records(p.parent, read(p))
    assert read(out / "acceptance.json")["offline_diagnosis_complete"]
    with xr.open_dataset(out / "monthly_quadratic_budgets.nc") as d:
        a = d.allocation.sel(sign="net").sum(["interval", "process"])
        change = d.endpoint_quadratic.isel(state=-1) - d.endpoint_quadratic.isel(
            state=0
        )
        np.testing.assert_allclose(a, change, atol=2e-11, rtol=1e-10)
    prior = verify_b2(root)
    return {
        "verified": True,
        "sealed_records": len(sealed),
        "preserved_records": len(read(out / "preservation_before.json")),
        "prior": prior,
        "incremental_bytes": sum(
            p.stat().st_size for p in (root / DESTINATION).rglob("*") if p.is_file()
        ),
    }
