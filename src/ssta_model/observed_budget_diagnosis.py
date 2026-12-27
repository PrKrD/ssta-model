"""V04-G: observation support and bounded offline heat-budget diagnostics."""

import subprocess
import tomllib
from time import perf_counter

import numpy as np
import xarray as xr

from ssta_model.analysis.observed_heat_budget import (
    intervals,
    lift_operator,
    strict_apply,
)
from ssta_model.analysis.transport_tendencies import snapshot as transport_snapshot
from ssta_model.analysis.unreconstructed_response import common_geometry
from ssta_model.argo_observations import write_dataset
from ssta_model.atmospheric_forcing_characterization import read, save
from ssta_model.boundary_consistency import code_records
from ssta_model.data.circulation_selection import supplied_faces
from ssta_model.data.prepare import checksum
from ssta_model.expanded_seasonal_forcing import snapshot
from ssta_model.physics.horizontal_diffusion import build_diffusion
from ssta_model.physics.masked_advection import MaskedMUSCL
from ssta_model.physics.paired_exchange import paired_exchange
from ssta_model.subsurface_anomaly_diagnosis import OBSERVATIONS

CONFIG = "configs/v04g_observed_heat_budget.toml"
DESTINATION = "runs/scientific_analysis/v04g_observed_heat_budget"
PRIOR = "runs/scientific_analysis/v04f_f72_historical_forcing"
SOURCES = [
    CONFIG,
    "src/ssta_model/observed_budget_diagnosis.py",
    "src/ssta_model/analysis/observed_heat_budget.py",
    "experiments/diagnose_v04g_observed_budget.py",
    "tests/test_observed_heat_budget.py",
]


def archive(root, phase):
    snapshot(
        root,
        root / DESTINATION / "execution_sources" / phase,
        list(code_records(root)) + SOURCES,
    )


def prepare(root):
    out = root / DESTINATION
    if out.exists():
        raise FileExistsError("Preserve all V04-G attempts")
    prior = read(root / PRIOR / "publication_receipt.json")
    assert prior["complete"] and prior["final_verification"]["verified"]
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
            "reused_prior_final_verification": prior["final_verification"],
            "prior_receipt_sha256": checksum(root / PRIOR / "publication_receipt.json"),
            "no_integrations": True,
            "mapping_gate_precedes_budget_processing": True,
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
    return {"prepared": True, "prior_complete": True}


def observation_data(root):
    geom, cells, area, groups, W, R = common_geometry(root)
    with xr.open_dataset(root / OBSERVATIONS) as d:
        time = d.time.values
        bounds = d.time_bounds.values
        theta = d.theta_prime_candidate.values.reshape(180, -1)[:, cells]
        mean = d.theta_climatology_candidate.values.reshape(12, -1)[:, cells].mean(0)
    days, weight = intervals(time, bounds)
    P, complete, covered = lift_operator(W, geom["area"] * geom["depth"])
    return (
        geom,
        cells,
        area,
        groups,
        W,
        R,
        P,
        complete,
        covered,
        theta,
        mean,
        time,
        bounds,
        days,
        weight,
    )


def mapped_operators(root, geom, values):
    result = {
        k: np.full_like(values, np.nan) for k in ["advection", "exchange", "diffusion"]
    }
    identity = 0.0
    for h, off in [("north", 0), ("south", 101520)]:
        with xr.open_dataset(
            root / f"data/processed/cnes_cls22_candidate/E3_{h}_coarse.nc"
        ) as d:
            active = d.active.values.astype(bool)
            area = d.area.values
            H = d.H.values
            grid = MaskedMUSCL(
                area * H,
                d.core.values.astype(bool),
                d.east.values,
                d.south.values,
                connectivity=supplied_faces(root, h),
            )
            exchange = paired_exchange(grid, area, H)
            np.testing.assert_allclose(
                exchange["lambda"][d.core.values.astype(bool)],
                d["lambda"].values[d.core.values.astype(bool)],
                rtol=2e-14,
            )
            rate = exchange["lambda"].ravel()[grid.active]
            diff = build_diffusion(
                d.latitude.values, d.longitude.values, area, H, active, 1000.0
            )
        for i, v in enumerate(values[:, off : off + 101520]):
            field = v.reshape(141, 720)
            terms, error = transport_snapshot(
                grid, field, np.full(len(grid.outward), np.nan), rate
            )
            identity = max(identity, error)
            for name, term in [("advection", terms[0]), ("exchange", terms[1])]:
                result[name][i, off + grid.active] = term * 86400
            # No unknown tracer is interpreted as zero: mask both endpoints of every affected diffusion edge.
            packed = field.ravel()[diff.active]
            finite = np.isfinite(packed)
            count = np.bincount(diff.mapping, weights=finite, minlength=len(diff.mass))
            need = np.bincount(diff.mapping, minlength=len(diff.mass))
            valid = count == need
            reduced = (
                diff.reduce(
                    np.where(np.isfinite(field), field, 0),
                    (area * H).ravel()[diff.active],
                )
                / diff.mass
            )
            invalid_edges = ~valid[diff.left] | ~valid[diff.right]
            valid = valid.copy()
            valid[diff.left[invalid_edges]] = False
            valid[diff.right[invalid_edges]] = False
            tendency = -diff.exchange(reduced) / diff.mass * 86400
            tendency[~valid] = np.nan
            result["diffusion"][i, off + diff.active] = tendency[diff.mapping]
    return result, identity


def mapping(root):
    started = perf_counter()
    out = root / DESTINATION
    archive(root, "mapping")
    (
        geom,
        cells,
        area,
        groups,
        W,
        R,
        P,
        complete,
        covered,
        theta,
        mean,
        time,
        bounds,
        days,
        weight,
    ) = observation_data(root)
    np.testing.assert_allclose(np.asarray(P.sum(1)).ravel()[covered > 0], 1, atol=2e-13)
    lifted = strict_apply(P, theta)
    lifted[:, ~complete] = np.nan
    # Bounded second mapping: dominant overlap footprint, not a fitted field.
    dominant = np.asarray(W.T.argmax(axis=1)).ravel()
    second = theta[:, dominant]
    second[:, ~complete] = np.nan
    back = strict_apply(R, lifted)
    observed_valid = np.isfinite(back).all(0)
    error = back[:, observed_valid] - theta[:, observed_valid]
    roundtrip = {
        "retained_footprints": int(observed_valid.sum()),
        "area_fraction": float(area[observed_valid].sum() / area.sum()),
        "RMS_K": float(
            np.sqrt(np.average(np.mean(error**2, 0), weights=area[observed_valid]))
        ),
        "maximum_K": float(abs(error).max()),
    }
    primary, identity = mapped_operators(root, geom, lifted)
    sensitivity, other_identity = mapped_operators(root, geom, second)
    fields = {"temperature": (("time", "cell"), theta)}
    diagnostics = {}
    for name in primary:
        a = strict_apply(R, primary[name])
        b = strict_apply(R, sensitivity[name])
        fields[name] = (("time", "cell"), a)
        fields[name + "_mapping_sensitivity"] = (("time", "cell"), b)
        valid = np.isfinite(a).all(0) & np.isfinite(b).all(0)
        diagnostics[name] = {
            "footprints": int(valid.sum()),
            "area_fraction": float(area[valid].sum() / area.sum()),
            "RMS_difference_K_day": float(
                np.sqrt(
                    np.average(
                        np.mean((a[:, valid] - b[:, valid]) ** 2, 0),
                        weights=area[valid],
                    )
                )
            ),
        }
    for key in ["advection", "exchange", "diffusion"]:
        assert np.isfinite(fields[key][1]).any()
    fields["mapping_roundtrip_temperature"] = (("time", "cell"), back)
    fields["time_bounds"] = (("time", "bounds"), bounds)
    write_dataset(
        xr.Dataset(
            fields,
            coords={"time": time, "cell": cells},
            attrs={
                "temperature_units": "K",
                "tendency_units": "K day-1",
                "mapping": "Original overlap-volume lift, complete model-cell coverage only; no new observational resolution",
                "boundary": "Unknown artificial inflow remains missing; full donor/stencil dependency masking",
                "paired_identity_max_relative_error": max(identity, other_identity),
            },
        ),
        out / "mapped_observed_terms.nc",
    )
    save(
        out / "mapping_verification.json",
        {
            "passed": True,
            "original_footprints": len(cells),
            "full_observation_months": len(time),
            "midpoint_days_minmax": [float(days.min()), float(days.max())],
            "fully_covered_model_cells": int(complete.sum()),
            "roundtrip": roundtrip,
            "operator_mapping_sensitivity": diagnostics,
            "paired_identity_max_relative_error": max(identity, other_identity),
            "exact_native_state_identifiable": False,
            "seconds": perf_counter() - started,
            "source_observation_sha256": checksum(root / OBSERVATIONS),
        },
    )
    return read(out / "mapping_verification.json")


def sources(root):
    from scipy.sparse import coo_matrix, diags

    from ssta_model.analysis import variability as stat
    from ssta_model.analysis.circulation import ekman_pumping
    from ssta_model.analysis.unreconstructed_forcing import fixed_gradient_heating
    from ssta_model.expanded_annual_forcing import config as annual_config
    from ssta_model.physics.ekman_mean_gradient import transport_heating
    from ssta_model.prescribed_subsurface_experiment import provider as saved_annual
    from ssta_model.unreconstructed_atmospheric_forcing import provider as saved_raw

    out = root / DESTINATION
    if (out / "atmospheric_tendencies.nc").exists():
        raise FileExistsError("Preserve completed source product")
    archive(root, "sources_recovery_1")
    started = perf_counter()
    (
        geom,
        cells,
        area,
        groups,
        W,
        R,
        P,
        complete,
        covered,
        theta,
        mean,
        time,
        bounds,
        days,
        weight,
    ) = observation_data(root)
    acfg = annual_config(root)
    months = time.astype("datetime64[M]")
    fields = {
        n: np.zeros((180, len(cells)))
        for n in [
            "annual_turbulent",
            "annual_ekman",
            "raw_turbulent",
            "raw_ekman",
            "shortwave",
            "longwave",
        ]
    }
    assert R[:, np.flatnonzero(abs(geom["lat"]) == 90)].nnz == 0, (
        "Observed footprints cannot see the caps; retain original projection elsewhere"
    )
    inputs = {}
    known = {}
    for folder, name in [
        ("v04e_atmospheric_representation", "forcing_inputs.json"),
        ("v04e_atmospheric_representation", "external_inputs.json"),
        ("v03f_radiative_forcing", "external_inputs.json"),
    ]:
        known.update(read(root / "runs/scientific_analysis" / folder / name))

    def identity(path):
        key = str(path)
        local = str(path.relative_to(root)) if path.is_relative_to(root) else key
        inputs[key] = known.get(key, known.get(local))
        if inputs[key] is None:
            inputs[key] = checksum(path)

    other = root.parent / "globetest"
    rawpath = other / acfg["inputs"]["surface"]
    radpath = other / "backend/data/2378ba0bac1d7c7c0b8ba0d0eb0a1b0b.nc"
    identity(rawpath)
    identity(radpath)
    with (
        xr.open_dataset(rawpath, cache=False) as raw,
        xr.open_dataset(radpath, cache=False) as rad,
    ):
        fullmonths = raw.valid_time.values.astype("datetime64[M]")
        ii = stat.calendar_window(fullmonths, "2004-01", 180)
        np.testing.assert_array_equal(
            fullmonths, rad.valid_time.values.astype("datetime64[M]")
        )
        for name in ["avg_slhtf", "avg_ishf", "avg_iews", "avg_inss"]:
            assert raw[name].attrs["units"] == (
                "N m**-2" if name in ["avg_iews", "avg_inss"] else "W m**-2"
            )
        for name in ["avg_snswrf", "avg_snlwrf"]:
            assert rad[name].attrs["units"] == "W m**-2"
        for h, off in [("north", 0), ("south", 101520)]:
            nativepath = (
                root / f"data/processed/cnes_cls22_candidate/supplied_{h}_native.nc"
            )
            ekpath = root / acfg["inputs"]["ekman_cache"] / f"{h}_native.nc"
            mappath = root / acfg["inputs"]["preview_cache"] / f"{h}.npz"
            for p in [nativepath, ekpath, mappath]:
                identity(p)
            with xr.open_dataset(nativepath) as native, xr.open_dataset(ekpath) as ek:
                active = native.active.values.astype(bool)
                ar = native.area.values
                lat = native.latitude.values
                lon = native.longitude.values
                with np.load(mappath) as d:
                    mp = d["native_mapping"]
                ids = np.flatnonzero(geom["active"][off : off + 101520])
                volume = (geom["area"] * geom["depth"])[off : off + 101520]
                sumarea = np.bincount(mp[active], weights=ar[active], minlength=101520)
                np.testing.assert_allclose(
                    sumarea[ids], geom["area"][off + ids], rtol=2e-12, atol=1e-3
                )
                wet = np.isfinite(ek.background_temperature.values)
                one = np.ones(active.shape)
                zero = np.zeros(active.shape)
                response = [
                    transport_heating(
                        *ekman_pumping(x, y, lat, lon, ocean=wet)[:2],
                        ek.gradient_east.values,
                        ek.gradient_north.values,
                    )
                    for x, y in [(one, zero), (zero, one)]
                ]
                support = active & np.isfinite(response[0]) & np.isfinite(response[1])
                hemi = "northern_hemisphere" if h == "north" else "southern_hemisphere"
                climate_paths = {
                    n: other
                    / "backend/diagnostics/mslp_surface_regression"
                    / hemi
                    / "joint"
                    / f"{n}.nc"
                    for n in ["turbulent", "eastward_stress", "northward_stress"]
                }
                for p in climate_paths.values():
                    identity(p)
                from contextlib import ExitStack

                with ExitStack() as stack:
                    climates = {
                        n: stack.enter_context(xr.open_dataset(p, cache=False))
                        for n, p in climate_paths.items()
                    }
                    for y in range(0, len(lat), 121):
                        ys = slice(y, min(y + 121, len(lat)))
                        for x in range(0, len(lon), 240):
                            xs = slice(x, min(x + 240, len(lon)))
                            aa = active[ys, xs]
                            if not aa.any():
                                continue
                            ids_tile = np.unique(mp[ys, xs][aa])
                            A = coo_matrix(
                                (
                                    ar[ys, xs][aa],
                                    (
                                        np.searchsorted(ids_tile, mp[ys, xs][aa]),
                                        np.arange(aa.sum()),
                                    ),
                                ),
                                shape=(len(ids_tile), int(aa.sum())),
                            ).tocsr()
                            project = R[:, off + ids_tile] @ diags(
                                86400 / (1025 * 3990 * volume[ids_tile])
                            )
                            selection = {"latitude": lat[ys], "longitude": lon[xs]}
                            values = {}
                            for label, variables in [
                                ("turbulent", ["avg_slhtf", "avg_ishf"]),
                                ("eastward_stress", ["avg_iews"]),
                                ("northward_stress", ["avg_inss"]),
                            ]:
                                c = (
                                    climates[label]
                                    .monthly_climatology.sel(**selection)
                                    .values
                                )
                                values[label] = (
                                    sum(
                                        raw[n]
                                        .isel(valid_time=ii)
                                        .sel(**selection)
                                        .values.astype(float)
                                        for n in variables
                                    )
                                    - c[months.astype(int) % 12]
                                )
                            values["ekman"] = fixed_gradient_heating(
                                values["eastward_stress"],
                                values["northward_stress"],
                                response[0][ys, xs],
                                response[1][ys, xs],
                                support[ys, xs],
                            )
                            for label, name in [
                                ("turbulent", "raw_turbulent"),
                                ("ekman", "raw_ekman"),
                            ]:
                                if not np.isfinite(values[label][:, aa]).all():
                                    raise ValueError(
                                        "Missing required original heat input"
                                    )
                                fields[name] += (
                                    project @ (A @ values[label][:, aa].T)
                                ).T
                            del values
                            for label, var in [
                                ("shortwave", "avg_snswrf"),
                                ("longwave", "avg_snlwrf"),
                            ]:
                                rv = rad[var].sel(**selection).values.astype(float)
                                c = np.array(
                                    [
                                        rv[fullmonths.astype(int) % 12 == m].mean(0)
                                        for m in range(12)
                                    ]
                                )
                                selected = rv[ii] - c[months.astype(int) % 12]
                                if not np.isfinite(selected[:, aa]).all():
                                    raise ValueError(
                                        "Missing required original radiation input"
                                    )
                                fields[label] += (project @ (A @ selected[:, aa].T)).T
                            print("V04-G source tile", h, y, x, flush=True)
                path = (
                    root
                    / f"runs/scientific_analysis/v03b2_expanded_annual_forcing/coefficients/{h}_runtime.nc"
                )
                basispath = root / acfg["inputs"][h + "_basis"]
                identity(path)
                identity(basispath)
                with xr.open_dataset(path) as coef, xr.open_dataset(basispath) as basis:
                    pi = stat.calendar_window(
                        basis.time.values.astype("datetime64[M]"), "2004-01", 180
                    )
                    pc = basis.standardized_pc.values[pi]
                    for label, var in [
                        ("annual_turbulent", "turbulent"),
                        ("annual_ekman", "ekman"),
                    ]:
                        beta = (
                            coef[var].values.reshape(24, -1)[:, ids]
                            * 86400
                            / (1025 * 3990 * geom["depth"][off + ids])
                        )
                        fields[label] += (R[:, off + ids] @ beta.T @ pc.T).T
    # Independent reproduction of the actual original 60-month model interfaces.
    overlap = stat.calendar_window(months, "2008-02", 60)
    maximum = 0.0
    expected = {
        n: np.zeros((60, len(cells)))
        for n in ["annual_turbulent", "annual_ekman", "raw_turbulent", "raw_ekman"]
    }
    for h, off in [("north", 0), ("south", 101520)]:
        ids = np.flatnonzero(geom["active"][off : off + 101520])
        factor = 86400 / (1025 * 3990 * geom["depth"][off + ids])
        for prefix, p in [
            ("annual", saved_annual(root, h)),
            ("raw", saved_raw(root, h)),
        ]:
            for j in range(60):
                for label, field in zip(["turbulent", "ekman"], p(j + 1)):
                    expected[prefix + "_" + label][j] += R[:, off + ids] @ (
                        field.ravel()[ids] * factor
                    )
    for name, x in expected.items():
        maximum = max(maximum, float(abs(fields[name][overlap] - x).max()))
        np.testing.assert_allclose(fields[name][overlap], x, rtol=2e-11, atol=3e-14)
    write_dataset(
        xr.Dataset(
            {n: (("time", "cell"), v) for n, v in fields.items()},
            coords={"time": time, "cell": cells},
            attrs={
                "units": "K day-1",
                "anomaly_reference": "1979-01 through2026-10 original calendar means; no period recentering",
                "source_mapping": "Native physical-area heat aggregation to original model geometry, then original volume observation operator",
                "polar": "Original cap projection is annihilated by the observation operator; cap weights checked exactly zero",
                "radiation": "Raw downward-positive net shortwave/longwave, not pressure reconstruction",
            },
        ),
        out / "atmospheric_tendencies.nc",
    )
    save(out / "source_inputs.json", inputs)
    save(
        out / "source_verification.json",
        {
            "passed": True,
            "months": 180,
            "radiation_reference_months": 574,
            "original_60month_interface_max_difference_K_day": maximum,
            "sources_refitted": False,
            "source_products_modified": False,
            "seconds": perf_counter() - started,
            "tile_recovery": "Original incomplete scalar-time attempt retained; traversal only changed",
        },
    )
    return read(out / "source_verification.json")


def analyze(root):
    from ssta_model.analysis import variability as stat
    from ssta_model.analysis.forcing_representation import band_masks, monthly_spectra
    from ssta_model.analysis.observed_heat_budget import (
        align_monthly,
        longer_intervals,
        residual,
        weighted_moments,
    )
    from ssta_model.analysis.unreconstructed_response import coherence

    out = root / DESTINATION
    if (out / "residual_products.nc").exists():
        raise FileExistsError("Preserve completed residual products")
    assert (
        read(out / "mapping_verification.json")["passed"]
        and read(out / "source_verification.json")["passed"]
    )
    archive(root, "analysis_recovery_1")
    started = perf_counter()
    (
        geom,
        cells,
        area,
        groups,
        W,
        R,
        P,
        complete,
        covered,
        theta,
        mean,
        time,
        bounds,
        days,
        weight,
    ) = observation_data(root)
    volume = np.asarray(W.sum(1)).ravel()
    H = volume / area
    obs = np.diff(theta, axis=0) / days[:, None]
    midtemp = 0.5 * (theta[:-1] + theta[1:])
    with xr.open_dataset(out / "mapped_observed_terms.nc") as d:
        terms = {
            n: 0.5 * (d[n].values[:-1] + d[n].values[1:])
            for n in ["advection", "exchange", "diffusion"]
        }
        alternate = {
            n: 0.5
            * (
                d[n + "_mapping_sensitivity"].values[:-1]
                + d[n + "_mapping_sensitivity"].values[1:]
            )
            for n in ["advection", "exchange", "diffusion"]
        }
    lifted = strict_apply(P, theta)
    lifted[:, ~complete] = np.nan
    monthly_gamma = strict_apply(
        R, -lifted * 86400 * 16.072239642825945 / (1025 * 3990 * geom["depth"])
    )
    terms["gamma"] = 0.5 * (monthly_gamma[:-1] + monthly_gamma[1:])
    dominant = np.asarray(W.T.argmax(axis=1)).ravel()
    alt = theta[:, dominant]
    alt[:, ~complete] = np.nan
    monthly_alt_gamma = strict_apply(
        R, -alt * 86400 * 16.072239642825945 / (1025 * 3990 * geom["depth"])
    )
    alternate["gamma"] = 0.5 * (monthly_alt_gamma[:-1] + monthly_alt_gamma[1:])
    del lifted, alt
    with xr.open_dataset(out / "atmospheric_tendencies.nc") as d:
        monthly = {n: d[n].values for n in d.data_vars}
        for n, x in monthly.items():
            terms[n] = align_monthly(x, weight)
    terms["radiation"] = terms["shortwave"] + terms["longwave"]
    with xr.open_dataset(
        root
        / "runs/scientific_analysis/v04a_subsurface_anomaly_diagnosis/subsurface_anomalies.nc"
    ) as d:
        np.testing.assert_array_equal(d.cell.values, cells)
        np.testing.assert_array_equal(d.time.values, time)
        rate = d.rate.values
        incoming = np.where(
            rate[None] == 0, 0, d.base_incoming_anomaly.values * rate * 86400
        )
        terms["incoming"] = 0.5 * (incoming[:-1] + incoming[1:])
        incoming_coverage = {
            "positive_incoming_footprints": int((rate > 0).sum()),
            "zero_applied_incoming_footprints": int((rate == 0).sum()),
            "missing_incoming_footprints": int((~np.isfinite(incoming).all(0)).sum()),
            "identity": "Qualified V04-A full180month footprint allocation, not the actual V04-B coarse applied source",
        }
    definitions = {
        "A": [
            "annual_turbulent",
            "annual_ekman",
            "gamma",
            "advection",
            "exchange",
            "diffusion",
        ],
        "B": [
            "raw_turbulent",
            "raw_ekman",
            "gamma",
            "advection",
            "exchange",
            "diffusion",
        ],
        "C": ["raw_turbulent", "raw_ekman", "advection", "exchange", "diffusion"],
    }
    for n in ["A", "B", "C"]:
        definitions[n + "_D"] = definitions[n] + ["incoming"]
    for n in ["B", "C", "B_D", "C_D"]:
        definitions[n + "_rad"] = definitions[n] + ["radiation"]
    residuals = {
        n: residual(obs, np.array([terms[k] for k in keys]))
        for n, keys in definitions.items()
    }
    for n in ["A", "B", "C"]:
        altterms = {**terms, **alternate}
        residuals[n + "_mapping_alt"] = residual(
            obs, np.array([altterms[k] for k in definitions[n]])
        )
    # Limited source-reference sensitivity; original primary references remain untouched.
    common_reference = {}
    months = time.astype("datetime64[M]")
    for name in ["raw_turbulent", "raw_ekman"]:
        x = monthly[name].copy()
        for m in range(12):
            selected = months.astype(int) % 12 == m
            x[selected] -= x[selected].mean(0)
        common_reference[name] = align_monthly(x, weight)
    residuals["B_common_reference"] = residual(
        obs, np.array([{**terms, **common_reference}[k] for k in definitions["B"]])
    )
    primary = np.isfinite(obs).all(0)
    for n in ["A", "B", "C", "A_mapping_alt", "B_mapping_alt", "C_mapping_alt"]:
        primary &= np.isfinite(residuals[n]).all(0)
    if not primary.any():
        raise ValueError("No common observed transport/diffusion support")
    support = {
        "primary": {
            "footprints": int(primary.sum()),
            "area_fraction_of_original_O02": float(area[primary].sum() / area.sum()),
        },
        "original_O02_footprints": len(cells),
        "incoming": incoming_coverage,
    }
    statistics = {}
    covariances = {}
    spatial = {}
    spectra = {}
    blockstats = {}
    smoothing = {}
    maps = {}
    emitted = {}
    for n, x in residuals.items():
        use = primary & np.isfinite(x).all(0)
        support[n] = {
            "footprints": int(use.sum()),
            "area_fraction_of_original_O02": float(area[use].sum() / area.sum()),
        }
        x = np.where(use, x, np.nan)
        emitted[n] = (("interval", "cell"), x)
        statistics[n] = {}
        covariances[n] = {}
        blockstats[n] = {}
        smoothing[n] = {}
        spectra[n] = {}
        w = days / days.sum()
        localmean = w @ np.where(use, x, 0)
        localvar = w @ ((np.where(use, x, 0) - localmean) ** 2)
        maps[n + "_mean_K_day"] = (("cell",), np.where(use, localmean, np.nan))
        maps[n + "_variance_K2_day2"] = (("cell",), np.where(use, localvar, np.nan))
        groups_here = {g: u & use for g, u in groups.items()}
        # Same saved spatial pairs; no newly sampled or interpolated observation pairs.
        spatial[n] = coherence(root, x, area, groups_here)
        for group, u in groups_here.items():
            if not u.any():
                continue
            a = area[u] / area[u].sum()
            z = x[:, u]
            o = obs[:, u]
            row = weighted_moments(z, days, area[u])
            obsrow = weighted_moments(o, days, area[u])
            row["observed_total_tendency"] = obsrow
            row["residual_variance_over_observed"] = (
                row["area_mean_local_variance_K2_day2"]
                / obsrow["area_mean_local_variance_K2_day2"]
            )
            flux = z * (1025 * 3990 * H[u] / 86400)
            fluxrow = weighted_moments(flux, days, area[u])
            row["equivalent_flux_RMS_W_m2"] = fluxrow["RMS_K_day"]
            row["equivalent_flux_signed_mean_W_m2"] = fluxrow["signed_mean_K_day"]
            row["local_ACF_lags1_12"] = [
                float(np.average(v, weights=area[u])) for v in stat.acf(z)[0]
            ]
            row["regional_ACF_lags1_12"] = stat.acf(z @ a)[0][:, 0]
            row["samples"] = len(days)
            row["footprints"] = int(u.sum())
            row["quadratic_signed_product_K2_day"] = float(
                (w @ (midtemp[:, u] * z)) @ a
            )
            statistics[n][group] = row
            # Exact signed local covariance, then physical-area average; not independent fractions.
            keys = definitions.get(
                n,
                definitions[
                    "B" if n == "B_common_reference" else n.split("_mapping_alt")[0]
                ],
            )
            source_terms = (
                {**terms, **alternate}
                if n.endswith("_mapping_alt")
                else (
                    {**terms, **common_reference}
                    if n == "B_common_reference"
                    else terms
                )
            )
            values = np.array([source_terms[k][:, u] for k in keys] + [z, o])
            means = np.einsum("t,ktc->kc", w, values)
            centred = values - means[:, None]
            cov = np.einsum("t,ktc,ltc,c->kl", w, centred, centred, a, optimize=True)
            covariances[n][group] = {
                "labels": keys + ["residual", "observed_total"],
                "covariance_K2_day2": cov,
                "covariance_with_temperature_K2_day": np.array(
                    [
                        ((w @ (midtemp[:, u] * v)) - (w @ midtemp[:, u]) * (w @ v)) @ a
                        for v in values
                    ]
                ),
            }
            for start, end in [
                ("2004-01", "2009-01"),
                ("2009-01", "2014-01"),
                ("2014-01", "2019-01"),
            ]:
                select = (months[:-1] >= np.datetime64(start, "M")) & (
                    months[1:] < np.datetime64(end, "M")
                )
                blockstats[n].setdefault(group, {})[start + "_" + end] = (
                    weighted_moments(z[select], days[select], area[u])
                    | {"samples": int(select.sum())}
                )
            longer, longdays, starts = longer_intervals(z, days)
            lo, _, _ = longer_intervals(o, days)
            np.testing.assert_allclose(
                lo,
                (theta[starts + 3][:, u] - theta[starts][:, u]) / longdays[:, None],
                atol=1e-15,
                rtol=2e-12,
            )
            smoothing[n][group] = {
                "residual": weighted_moments(longer, longdays, area[u]),
                "observed": weighted_moments(lo, longdays, area[u]),
                "samples": len(longdays),
                "span": "Three constituent midpoint gaps, nonoverlapping, exact summed interval integrals",
            }
            f, p, fft, mult = monthly_spectra(np.stack([z, np.zeros_like(z)]))
            local = np.average(p[0], axis=1, weights=area[u])
            regional = abs(fft[0] @ a) ** 2 * mult
            spectra[n][group] = {
                "frequency_cycles_year": f,
                "local_PSD_K2_day2_per_cycles_year": local,
                "regional_PSD_K2_day2_per_cycles_year": regional,
                "bands": {
                    band: {
                        "bins": int(mask.sum()),
                        "local_variance_K2_day2": float(local[mask].sum() * 12 / len(z))
                        if mask.any()
                        else None,
                    }
                    for band, mask in band_masks(f).items()
                },
                "qualification": "Equal-month-index spectrum of actual-calendar differentiated data; <15yr, only two >7yr bins, no robust decadal/interdecadal inference",
            }
        # Algebraic physical accounting on supported observed overlap volume only.
        heat_rate = np.sum(np.where(use, x, 0) * volume, axis=1) * 1025 * 3990 / 86400
        flux_rate = np.sum(
            np.where(use, x, 0) * (1025 * 3990 * H / 86400) * area, axis=1
        )
        np.testing.assert_allclose(heat_rate, flux_rate, rtol=2e-12, atol=1.0)
        statistics[n]["physical_accounting"] = {
            "signed_residual_energy_J": float(np.sum(heat_rate * days * 86400)),
            "signed_residual_mean_heat_rate_W": float(
                np.average(heat_rate, weights=days)
            ),
            "qualification": "Same observed overlap volume and finite-interval representation; exact dimensional/algebraic identity, not independently measured physical closure",
        }
    # Actual applied V04-B coarse product exists only for the original60 months.
    path = (
        root
        / "runs/scientific_analysis/v04b_prescribed_subsurface/model_grid_subsurface_source.nc"
    )
    with xr.open_dataset(path) as d:
        coarse = d.incoming_anomaly_transport.values
        source = np.divide(
            coarse * 86400,
            geom["area"] * geom["depth"],
            out=np.full_like(coarse, np.nan),
            where=geom["active"],
        )
        applied = (R @ np.where(geom["active"], source, 0).T).T
    ii = stat.calendar_window(months, "2008-02", 60)
    applied_interval = align_monthly(applied, weight[ii[:-1]])
    selected = ii[:-1]
    subset = primary & np.isfinite(applied_interval).all(0)
    new = residuals["B"][selected] - applied_interval
    comparisons = {}
    for group, mask in groups.items():
        u = mask & subset
        if not u.any():
            continue
        comparisons[group] = {
            "B_same59_intervals": weighted_moments(
                residuals["B"][selected][:, u], days[selected], area[u]
            ),
            "B_plus_actual_applied60_source": weighted_moments(
                new[:, u], days[selected], area[u]
            ),
            "samples": len(selected),
            "source_difference_from_V04A_RMS_K_day": float(
                np.sqrt(
                    np.average(
                        np.mean(
                            (applied_interval[:, u] - terms["incoming"][selected][:, u])
                            ** 2,
                            0,
                        ),
                        weights=area[u],
                    )
                )
            ),
        }
    # Compare prior model coherence on exactly the diagnostic footprint restriction.
    modelcoherence = {}
    for name, folder in [
        ("B0", "v04b_prescribed_subsurface"),
        ("F0", "v04f_f72_historical_forcing"),
        ("D0", "v04d_unreconstructed_atmospheric_forcing"),
    ]:
        with xr.open_dataset(
            root
            / "runs/scientific_analysis"
            / folder
            / "response"
            / f"{name}_common_grid.nc"
        ) as d:
            np.testing.assert_array_equal(d.cell.values, cells)
            values = np.where(primary, d.temperature_anomaly.values, np.nan)
            modelcoherence[name] = coherence(
                root, values, area, {g: u & primary for g, u in groups.items()}
            )
    emitted.update(
        {
            "observed_tendency": (("interval", "cell"), obs),
            "midpoint_temperature": (("interval", "cell"), midtemp),
            "primary_support": (("cell",), primary),
            "interval_days": (("interval",), days),
            "time_bounds": (
                ("interval", "bounds"),
                np.stack([time[:-1], time[1:]], axis=1),
            ),
        }
    )
    for name, x in terms.items():
        emitted["term_" + name] = (("interval", "cell"), x)
    write_dataset(
        xr.Dataset(
            emitted,
            coords={"interval": time[:-1] + (time[1:] - time[:-1]) / 2, "cell": cells},
            attrs={
                "tendency_units": "K day-1",
                "primary_observation_reference": "2004-2018 calendar anomalies",
                "atmospheric_reference": "1979-2026 calendar anomalies; B_common_reference is explicit secondary sensitivity",
                "support": "Original O02 remains unchanged; primary_support is an additional full-stencil diagnostic restriction",
                "physical_interpretation": "Residual is not measured geostrophic heating; includes mapping, differentiation, forcing and observational errors, unresolved submonthly covariance and missing physical processes",
            },
        ),
        out / "residual_products.nc",
    )
    write_dataset(xr.Dataset(maps, coords={"cell": cells}), out / "residual_maps.nc")
    for name, value in [
        ("statistics", statistics),
        ("covariance", covariances),
        ("spatial_coherence", spatial),
        ("spectra", spectra),
        ("five_year_blocks", blockstats),
        ("longer_interval_sensitivity", smoothing),
        ("diagnostic_support", support),
        ("actual_applied60_comparison", comparisons),
        ("matched_support_model_coherence", modelcoherence),
    ]:
        save(out / (name + ".json"), value)
    save(
        out / "analysis_complete.json",
        {
            "complete": True,
            "seconds": perf_counter() - started,
            "intervals": 179,
            "longer_intervals": 59,
            "no_integrations": True,
            "no_fits": True,
            "budget_labels": list(residuals),
            "primary_footprints": int(primary.sum()),
        },
    )
    return read(out / "analysis_complete.json")


def regime_assessment(root):
    from ssta_model.analysis import variability as stat
    from ssta_model.expanded_annual_forcing import config as annual_config
    from ssta_model.physics.ekman_mean_gradient import spherical_gradient

    out = root / DESTINATION
    geom, cells, area, groups, W, R, P, complete, covered, theta, mean, *_ = (
        observation_data(root)
    )
    acfg = annual_config(root)
    field = (P @ mean).ravel()
    field[~complete] = np.nan
    metrics = {
        n: np.full(203040, np.nan)
        for n in [
            "mean_speed_m_s",
            "surface_proxy_gradient_K_m",
            "observed_layer_mean_gradient_K_m",
        ]
    }
    for h, off in [("north", 0), ("south", 101520)]:
        with (
            xr.open_dataset(
                root / f"data/processed/cnes_cls22_candidate/E3_{h}_coarse.nc"
            ) as g,
            xr.open_dataset(
                root / f"data/processed/cnes_cls22_candidate/supplied_{h}_native.nc"
            ) as native,
            xr.open_dataset(
                root / acfg["inputs"]["ekman_cache"] / f"{h}_native.nc"
            ) as ek,
        ):
            with np.load(root / acfg["inputs"]["preview_cache"] / f"{h}.npz") as d:
                mp = d["native_mapping"]
            ar = native.area.values
            active = native.active.values.astype(bool)
            ca = g.area.values.ravel()

            def aggregate_strict(value):
                use = active & np.isfinite(value)
                weight = np.bincount(mp[use], weights=ar[use], minlength=101520)
                numerator = np.bincount(
                    mp[use], weights=ar[use] * value[use], minlength=101520
                )
                result = np.full(101520, np.nan)
                valid = (weight > 0) & np.isclose(weight, ca, rtol=2e-12, atol=1e-3)
                result[valid] = numerator[valid] / ca[valid]
                return result

            u = aggregate_strict(native.M_total_x.values / native.H.values)
            v = aggregate_strict(native.M_total_y.values / native.H.values)
            speed = np.hypot(u, v)
            speed[~g.core.values.astype(bool).ravel()] = np.nan
            metrics["mean_speed_m_s"][off : off + 101520] = speed
            gx = aggregate_strict(ek.gradient_east.values)
            gy = aggregate_strict(ek.gradient_north.values)
            metrics["surface_proxy_gradient_K_m"][off : off + 101520] = np.hypot(gx, gy)
            ordinary = abs(g.latitude.values) < 90
            x = field[off : off + 101520].reshape(141, 720)
            grad = spherical_gradient(
                x[ordinary],
                g.latitude.values[ordinary],
                g.longitude.values,
                np.isfinite(x[ordinary]),
            )
            value = np.full((141, 720), np.nan)
            value[ordinary] = np.hypot(*grad)
            metrics["observed_layer_mean_gradient_K_m"][off : off + 101520] = (
                value.ravel()
            )
    metrics = {k: strict_apply(R, v[None])[0] for k, v in metrics.items()}
    with xr.open_dataset(out / "residual_maps.nc") as d:
        fields = {
            k: d[k].values for k in d.data_vars if k.endswith("_variance_K2_day2")
        }
    result = {}
    for label, variance in fields.items():
        result[label] = {}
        for group, u in groups.items():
            valid = u & np.isfinite(variance)
            result[label][group] = {}
            for metric, v in metrics.items():
                ok = valid & np.isfinite(v)
                if ok.sum() < 3:
                    continue
                result[label][group][metric] = {
                    "footprints": int(ok.sum()),
                    "area_fraction_of_original_group": float(
                        area[ok].sum() / area[u].sum()
                    ),
                    "weighted_spatial_pattern_correlation": stat.pattern_correlation(
                        variance[ok], v[ok], area[ok]
                    ),
                }
    valid = np.isfinite(metrics["surface_proxy_gradient_K_m"]) & np.isfinite(
        metrics["observed_layer_mean_gradient_K_m"]
    )
    comparison = {
        "footprints": int(valid.sum()),
        "weighted_pattern_correlation": stat.pattern_correlation(
            metrics["surface_proxy_gradient_K_m"][valid],
            metrics["observed_layer_mean_gradient_K_m"][valid],
            area[valid],
        ),
        "qualification": "Mapped observed fixed-layer annual mean versus unchanged surface-gradient proxy; different source periods, smoothing and layer meanings. Association is not geostrophic heat transport.",
    }
    write_dataset(
        xr.Dataset(
            {k: (("cell",), v) for k, v in metrics.items()}, coords={"cell": cells}
        ),
        out / "mean_flow_and_gradient_regimes.nc",
    )
    save(
        out / "regime_associations.json",
        {
            "associations": result,
            "gradient_comparison": comparison,
            "qualification": "Fixed spatial associations, not fitted residual forcing or causal attribution. Original source masks and additional finite-gradient support are explicit.",
        },
    )
    return comparison


def supplement(root):
    from ssta_model.analysis.forcing_representation import (
        band_masks,
        monthly_spectra,
        slab_gain,
    )
    from ssta_model.analysis.observed_heat_budget import (
        longer_intervals,
        weighted_moments,
    )

    out = root / DESTINATION
    archive(root, "supplement")
    (
        geom,
        cells,
        area,
        groups,
        W,
        R,
        P,
        complete,
        covered,
        theta,
        mean,
        time,
        bounds,
        days,
        weight,
    ) = observation_data(root)
    with xr.open_dataset(out / "residual_products.nc") as d:
        use = d.primary_support.values.astype(bool)
        terms = {
            k.removeprefix("term_"): d[k].values
            for k in d.data_vars
            if k.startswith("term_")
        }
        obs = d.observed_tendency.values
        rr = {k: d[k].values for k in ["A", "B", "C", "B_D", "C_D"]}
    terms.update(
        observed=obs,
        raw_combined=terms["raw_turbulent"] + terms["raw_ekman"],
        annual_combined=terms["annual_turbulent"] + terms["annual_ekman"],
    )
    stats = {}
    frequency = {}
    longstats = {}
    for name, x in {**terms, **{"residual_" + k: v for k, v in rr.items()}}.items():
        stats[name] = {}
        longstats[name] = {}
        for group, mask in groups.items():
            u = mask & use & np.isfinite(x).all(0)
            if not u.any():
                continue
            stats[name][group] = weighted_moments(x[:, u], days, area[u])
            longer, dt, starts = longer_intervals(x[:, u], days)
            longstats[name][group] = weighted_moments(longer, dt, area[u]) | {
                "samples": len(dt)
            }
    for name, x in [
        ("observed", obs),
        ("raw_combined", terms["raw_combined"]),
        ("annual_combined", terms["annual_combined"]),
        ("residual_B", rr["B"]),
        ("residual_C", rr["C"]),
    ]:
        frequency[name] = {}
        for group, mask in groups.items():
            u = mask & use
            if not u.any():
                continue
            f, p, fft, mult = monthly_spectra(
                np.stack([x[:, u], np.zeros_like(x[:, u])])
            )
            local = np.average(p[0], axis=1, weights=area[u])
            H = np.asarray(W.sum(1)).ravel()[u] / area[u]
            filtered = np.average(
                p[0] * abs(slab_gain(f, H)) ** 2, axis=1, weights=area[u]
            )
            frequency[name][group] = {
                "frequency_cycles_year": f,
                "local_PSD_K2_day2_per_cycles_year": local,
                "illustrative_surface_only_response_PSD_K2_per_cycles_year": filtered,
                "bands": {
                    band: {
                        "bins": int(v.sum()),
                        "local_variance_K2_day2": float(local[v].sum() * 12 / len(days))
                        if v.any()
                        else None,
                        "illustrative_response_variance_K2": float(
                            filtered[v].sum() * 12 / len(days)
                        )
                        if v.any()
                        else None,
                    }
                    for band, v in band_masks(f).items()
                },
                "qualification": "The residual is not a prescribed causal forcing; local transfer only describes frequency overlap with fixed-H damping, not a new integration or predicted variance. Two >7yr bins cannot establish decadal skill.",
            }
    definitions = {
        "A": [
            "annual_turbulent",
            "annual_ekman",
            "gamma",
            "advection",
            "exchange",
            "diffusion",
        ],
        "B": [
            "raw_turbulent",
            "raw_ekman",
            "gamma",
            "advection",
            "exchange",
            "diffusion",
        ],
        "C": ["raw_turbulent", "raw_ekman", "advection", "exchange", "diffusion"],
    }
    for k in ["A", "B", "C"]:
        definitions[k + "_D"] = definitions[k] + ["incoming"]
    for k in ["B", "C", "B_D", "C_D"]:
        definitions[k + "_rad"] = definitions[k] + ["radiation"]
    maximum = 0.0
    with xr.open_dataset(out / "residual_products.nc") as d:
        for name, keys in definitions.items():
            long_o, dt, starts = longer_intervals(obs[:, use], days)
            long_sum = sum(longer_intervals(terms[k][:, use], days)[0] for k in keys)
            long_r = longer_intervals(d[name].values[:, use], days)[0]
            error = float(abs(long_o - long_sum - long_r).max())
            maximum = max(maximum, error)
            np.testing.assert_allclose(
                long_o, long_sum + long_r, atol=1e-15, rtol=2e-12
            )
    save(out / "term_statistics.json", stats)
    save(out / "longer_interval_term_statistics.json", longstats)
    save(out / "source_observed_residual_spectra.json", frequency)
    save(
        out / "budget_definitions.json",
        {
            "primary_budgets": definitions,
            "mapping_sensitivity": "A/B/C_mapping_alt use the same sources, alternate observed-state mapping and gamma, with identical declared support",
            "common_reference": "B_common_reference removes only the2004-2018 calendar means from the original raw turbulent/Ekman tendency fields as an explicit secondary reference sensitivity",
            "longer_interval_reassembly_max_error_K_day": maximum,
            "no_incoming_source_coverage_renormalization": True,
        },
    )
    return regime_assessment(root)


def figures(root):
    import matplotlib

    matplotlib.use("Agg")
    import matplotlib.pyplot as plt
    from matplotlib.colors import LogNorm

    out = root / DESTINATION
    dest = out / "figures_publication"
    archive(root, "figures_publication")
    dest.mkdir()
    (
        geom,
        cells,
        area,
        groups,
        W,
        R,
        P,
        complete,
        covered,
        theta,
        mean,
        time,
        bounds,
        days,
        weight,
    ) = observation_data(root)
    s = read(out / "statistics.json")
    ts = read(out / "term_statistics.json")
    sm = read(out / "longer_interval_sensitivity.json")
    with xr.open_dataset(
        root
        / "runs/scientific_analysis/o02_statistical_evaluation/common_grid_model.nc"
    ) as d:
        lat = d.latitude.values
        lon = (d.longitude.values + 180) % 360 - 180
    with xr.open_dataset(out / "residual_products.nc") as d:
        use = d.primary_support.values.astype(bool)
        obs = d.observed_tendency.values
        raw = d.B.values
        alt = d.B_mapping_alt.values
        data = [
            np.sqrt(np.average(obs**2, axis=0, weights=days)),
            np.sqrt(np.average(raw**2, axis=0, weights=days)),
            np.sqrt(np.average((alt - raw) ** 2, axis=0, weights=days)),
        ]
    fig, axes = plt.subplots(1, 3, figsize=(15, 4.8))
    for ax, x, title in zip(
        axes,
        data,
        [
            "Observed midpoint tendency",
            "Raw+gamma budget residual B",
            "Mapping-sensitive residual difference",
        ],
    ):
        good = use & np.isfinite(x) & (x > 0)
        c = ax.scatter(
            lon[good], lat[good], c=x[good], s=2, norm=LogNorm(), cmap="viridis"
        )
        fig.colorbar(c, ax=ax, label="Duration-weighted RMS (K/day)")
        ax.set(
            title=title,
            xlabel="Longitude (degrees east)",
            ylabel="Latitude (degrees north)",
            ylim=(-90, 90),
        )
    fig.suptitle(
        "V04-G: observed changes, approximate budget residuals and mapping uncertainty"
    )
    fig.tight_layout()
    for ext in ["png", "pdf"]:
        fig.savefig(dest / f"figure_1.{ext}", dpi=150)
    plt.close(fig)
    groups4 = ["Global", "H_lt50", "H_50_150", "H_ge150"]
    labels = ["Common", "H<50m", "50–150m", "H≥150m"]
    fig, axes = plt.subplots(1, 2, figsize=(13, 5))
    for name in ["A", "B", "C", "B_D", "C_D", "B_rad"]:
        axes[0].plot(
            labels, [s[name][g]["RMS_K_day"] for g in groups4], "o-", label=name
        )
    axes[0].plot(
        labels,
        [s["B"][g]["observed_total_tendency"]["RMS_K_day"] for g in groups4],
        "k--",
        label="Observed",
    )
    axes[0].set_ylabel("Duration/area-weighted RMS (K/day)")
    axes[0].legend(fontsize=8)
    for name in [
        "raw_combined",
        "advection",
        "exchange",
        "gamma",
        "diffusion",
        "incoming",
    ]:
        axes[1].plot(
            labels,
            [ts[name][g]["RMS_K_day"] for g in groups4],
            "o-",
            label=name.replace("_", " "),
        )
    axes[1].set_ylabel("Diagnosed component RMS (K/day)")
    axes[1].legend(fontsize=8)
    fig.suptitle(
        "Depth-dependent budget scales; RMS components do not add independently"
    )
    fig.tight_layout()
    for ext in ["png", "pdf"]:
        fig.savefig(dest / f"figure_2.{ext}", dpi=150)
    plt.close(fig)
    co = read(out / "matched_window_structure.json")["coherence"]
    models = {name: co[name + "_temperature"] for name in ["B0", "F0", "D0"]}
    fig, axes = plt.subplots(1, 3, figsize=(16, 4.8))
    for name in ["A", "B", "C", "B_D", "B_rad", "B_mapping_alt"]:
        axes[0].plot(range(1, 13), s[name]["H_ge150"]["local_ACF_lags1_12"], label=name)
        row = co[name]["North Atlantic / primary"]["all"] if name in co else None
        if row is None:
            continue
        axes[1].plot(
            [r["high_km"] for r in row],
            [r["correlation"] for r in row],
            "o-",
            label=name,
        )
    for name in ["B0", "F0", "D0"]:
        row = models[name]["North Atlantic / primary"]["all"]
        axes[1].plot(
            [r["high_km"] for r in row],
            [r["correlation"] for r in row],
            "--",
            label=name + " temperature",
        )
    for name in ["B", "C", "B_D", "B_rad", "B_mapping_alt"]:
        axes[2].plot(
            labels,
            [
                sm[name][g]["residual"]["RMS_K_day"] / s[name][g]["RMS_K_day"]
                for g in groups4
            ],
            "o-",
            label=name,
        )
    axes[0].set(xlabel="Lag (monthly samples)", ylabel="Deep-H mean local ACF")
    axes[0].legend(fontsize=7)
    axes[1].set(
        xlabel="Pair-bin upper bound (km)",
        ylabel="Matched-window North Atlantic correlation",
        xscale="log",
    )
    axes[1].legend(fontsize=6)
    axes[2].set_ylabel("Three-gap / adjacent residual RMS")
    axes[2].legend(fontsize=7)
    fig.suptitle("Residual structure and sensitivity: not measured geostrophic heating")
    fig.tight_layout()
    for ext in ["png", "pdf"]:
        fig.savefig(dest / f"figure_3.{ext}", dpi=150)
    plt.close(fig)
    return {"figure_families": 3}


def structure(root):
    from ssta_model.analysis.unreconstructed_response import coherence

    out = root / DESTINATION
    archive(root, "structure")
    (
        geom,
        cells,
        area,
        groups,
        W,
        R,
        P,
        complete,
        covered,
        theta,
        mean,
        time,
        bounds,
        days,
        weight,
    ) = observation_data(root)
    selected = (time[:-1] >= np.datetime64("2008-02-01")) & (
        time[1:] < np.datetime64("2013-02-01")
    )
    with xr.open_dataset(out / "residual_products.nc") as d:
        use = d.primary_support.values.astype(bool)
        values = {
            n: d[n].values[selected] for n in ["A", "B", "C", "B_D", "C_D", "B_rad"]
        }
        values["observed_tendency"] = np.where(
            use, d.observed_tendency.values[selected], np.nan
        )
    labels = {g: u & use for g, u in groups.items()}
    counts = {k: int(selected.sum()) for k in values}
    end = time[1:][selected][-1]
    start = time[:-1][selected][0]
    for name, folder in [
        ("B0", "v04b_prescribed_subsurface"),
        ("F0", "v04f_f72_historical_forcing"),
        ("D0", "v04d_unreconstructed_atmospheric_forcing"),
    ]:
        with xr.open_dataset(
            root
            / "runs/scientific_analysis"
            / folder
            / "response"
            / f"{name}_common_grid.nc"
        ) as d:
            keep = (d.time.values >= start) & (d.time.values <= end)
            values[name + "_temperature"] = np.where(
                use, d.temperature_anomaly.values[keep], np.nan
            )
            counts[name + "_temperature"] = int(keep.sum())
    allco = {name: coherence(root, x, area, labels) for name, x in values.items()}
    crossing = {}
    for name, co in allco.items():
        crossing[name] = {}
        for scope, directions in co.items():
            crossing[name][scope] = {}
            for direction, rows in directions.items():
                eligible = [
                    row
                    for row in rows
                    if row["correlation"] is not None and row["correlation"] <= 0.5
                ]
                crossing[name][scope][direction] = (
                    {
                        "bin_km": [eligible[0]["low_km"], eligible[0]["high_km"]],
                        "interpretation": "First supported bin at or below0.5 correlation; not a fitted continuous correlation length",
                    }
                    if eligible
                    else {
                        "bin_km": None,
                        "interpretation": "Not resolved within supported bins",
                    }
                )
    with xr.open_dataset(out / "residual_products.nc") as d:
        x = d.B.values[:, use]
        a = area[use] / area[use].sum()
        regional_RMS = np.sqrt(np.sum(x * x * a, axis=1))
        largest = np.argsort(regional_RMS)[-5:][::-1]
        events = [
            {
                "interval_start": str(time[i]),
                "interval_end": str(time[i + 1]),
                "area_RMS_K_day": float(regional_RMS[i]),
            }
            for i in largest
        ]
    with xr.open_dataset(
        root
        / "runs/scientific_analysis/v04a_subsurface_anomaly_diagnosis/subsurface_anomalies.nc"
    ) as d:
        covered_incoming = float(d.incoming.values[use].sum())
        all_common = float(d.incoming.values.sum())
    full = float(
        np.sum((geom["exchange"] * geom["area"] * geom["depth"])[geom["active"]])
    )
    save(
        out / "matched_window_structure.json",
        {
            "physical_window": [str(start), str(end)],
            "sample_counts": counts,
            "coherence": allco,
            "half_correlation_bin": crossing,
            "largest_B_residual_intervals": events,
            "qualification": "Observed finite differences and model endpoints remain different measurements; no pointwise time correlation or continuous-length fit. Same supported footprints and original spatial pairs.",
        },
    )
    save(
        out / "incoming_transport_coverage.json",
        {
            "original_O02_allocated_Sv": all_common / 1e6,
            "diagnostic_supported_allocated_Sv": covered_incoming / 1e6,
            "original_full_model_applied_net_incoming_Sv": full / 1e6,
            "diagnostic_fraction_of_full": covered_incoming / full,
            "renormalization": False,
            "qualification": "V04-A footprint allocation is not the actual V04-B coarse source; its original60-month partial-coverage zero-anomaly fallback is explicitly an implementation sensitivity, not observed zero outside coverage",
        },
    )
    return {"matched_counts": counts, "largest_intervals": events}


def final_document_versions(root):
    import hashlib

    from ssta_model.historical_document_versions import HISTORICAL, REVISION

    base = "857309cbdfe137950e76641838ee6c194b260eae"
    pinned = read(root / PRIOR / "integrity.json")
    records = {}
    for path in [
        "AGENTS.md",
        "docs/model_data_and_process_provenance.md",
        "PROJECT_STATE.md",
    ]:
        predecessors = []
        for revision in [REVISION, base] if path in HISTORICAL else [base]:
            original = subprocess.check_output(
                ["git", "show", revision + ":" + path], cwd=root
            )
            digest = hashlib.sha256(original).hexdigest()
            assert digest == (
                HISTORICAL[path] if revision == REVISION else pinned.get(path, digest)
            )
            predecessors.append({"revision": revision, "sha256": digest})
        records[path] = {
            "current_sha256": checksum(root / path),
            "authorized_predecessors": predecessors,
            "authorization": "Explicit V04-G mandatory maintained research records; exact predecessor Git versions only, not a scientific-path exemption",
        }
    return records


def verify_inherited(root, records, versions):
    import hashlib

    allowed = final_document_versions(root)
    for path, expected in records.items():
        actual = checksum(root / path)
        if actual == expected:
            continue
        if path not in allowed or versions[path]["current_sha256"] != actual:
            raise ValueError("Protected input changed: " + path)
        matching = [
            p
            for p in allowed[path]["authorized_predecessors"]
            if p["sha256"] == expected
        ]
        if not matching:
            raise ValueError("Unknown historical document version: " + path)
        original = subprocess.check_output(
            ["git", "show", matching[0]["revision"] + ":" + path], cwd=root
        )
        assert hashlib.sha256(original).hexdigest() == expected


def verify(root):
    from ssta_model.analysis.observed_heat_budget import residual
    from ssta_model.historical_transport import verify_records

    out = root / DESTINATION
    versions = read(out / "authorized_document_versions_final.json")
    for manifest in ["preservation_before.json", "integrity.json"]:
        verify_inherited(root, read(root / PRIOR / manifest), versions)
    verify_records(root, read(out / "prior_files.json"))
    for parent_input in ["forcing_inputs.json", "external_inputs.json"]:
        verify_records(
            root,
            read(
                root
                / "runs/scientific_analysis/v04e_atmospheric_representation"
                / parent_input
            ),
        )
    verify_records(root, read(out / "source_inputs.json"))
    verify_records(root, read(out / "integrity.json"))
    for manifest in (out / "execution_sources").glob("*/manifest.json"):
        verify_records(manifest.parent, read(manifest))
    prior = read(root / PRIOR / "preflight.json")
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
        read(out / "mapping_verification.json")["passed"]
        and read(out / "source_verification.json")["passed"]
    )
    assert (
        read(out / "mapping_verification.json")["paired_identity_max_relative_error"]
        < 1e-12
    )
    assert read(out / "constant_and_volume_verification.json")["passed"]
    assert (
        read(out / "source_verification.json")[
            "original_60month_interface_max_difference_K_day"
        ]
        < 3e-14
    )
    definitions = read(out / "budget_definitions.json")["primary_budgets"]
    with xr.open_dataset(out / "residual_products.nc") as d:
        assert d.sizes["interval"] == 179 and d.sizes["cell"] == 22052
        use = d.primary_support.values.astype(bool)
        assert (
            int(use.sum()) == read(out / "analysis_complete.json")["primary_footprints"]
        )
        observed = d.observed_tendency.values
        for name, keys in definitions.items():
            expected = residual(
                observed, np.array([d["term_" + k].values for k in keys])
            )
            np.testing.assert_allclose(
                expected[:, use], d[name].values[:, use], atol=1e-15, rtol=2e-12
            )
            assert np.isnan(d[name].values[:, ~use]).all()
    assert (
        read(out / "budget_definitions.json")[
            "longer_interval_reassembly_max_error_K_day"
        ]
        < 1e-15
    )
    return {
        "verified": True,
        "parent_inherited_records": len(
            read(root / PRIOR / "preservation_before.json")
        ),
        "parent_sealed_records": len(read(root / PRIOR / "integrity.json")),
        "prior_phase_records": len(read(out / "prior_files.json")),
        "new_sealed_records": len(read(out / "integrity.json")),
        "original_footprints": 22052,
        "diagnostic_footprints": int(use.sum()),
        "adjacent_intervals": 179,
        "no_ocean_integration": True,
        "globetest_unchanged": True,
        "historical_documents_exactly_accounted": True,
    }
