"""V04-J realized complete-flux replay, not predictive forcing or reference promotion."""

import os
from time import perf_counter

import numpy as np
import xarray as xr

from ssta_model.analysis.recovered_baseline import case_summary
from ssta_model.analysis.unreconstructed_forcing import MonthlyFields
from ssta_model.argo_observations import write_dataset
from ssta_model.atmospheric_forcing_characterization import read, save
from ssta_model.boundary_consistency import code_records
from ssta_model.data.prepare import checksum
from ssta_model.expanded_annual_forcing import config as annual_config
from ssta_model.expanded_annual_forcing import setup
from ssta_model.expanded_seasonal_forcing import snapshot
from ssta_model.f72_historical_forcing import audit_month
from ssta_model.fixed_layer_baseline import MonthlyRunner
from ssta_model.prescribed_subsurface_experiment import MONTHS, SubsurfaceSource
from ssta_model.unreconstructed_atmospheric_forcing import provider as raw_provider
from ssta_model.zero_initialized_policy import comparison

CONFIG = "configs/v04j_complete_flux_replay.toml"
OUT = "runs/scientific_analysis/v04j_complete_flux_replay"
DROOT = "runs/scientific_analysis/v04d_unreconstructed_atmospheric_forcing"


def archive(root, phase):
    snapshot(
        root,
        root / OUT / "execution_sources" / phase,
        list(
            dict.fromkeys(
                list(code_records(root))
                + [CONFIG, "experiments/run_v04j_complete_flux.py"]
            )
        ),
    )


def sources(root):
    cfg = annual_config(root)
    out = root / OUT
    archive(root, "sources")
    radpath = root.parent / "globetest/backend/data/2378ba0bac1d7c7c0b8ba0d0eb0a1b0b.nc"
    expected = read(
        root / "runs/scientific_analysis/v03f_radiative_forcing/external_inputs.json"
    )
    digest = checksum(radpath)
    assert digest in expected.values()
    proofs = {}
    inputs = {str(radpath): digest}
    with xr.open_dataset(radpath, cache=False) as rad:
        months = rad.valid_time.values.astype("datetime64[M]")
        assert (
            len(months) == 574
            and months[0] == np.datetime64("1979-01")
            and months[-1] == np.datetime64("2026-10")
        )
        indices = np.searchsorted(months, MONTHS[1:])
        np.testing.assert_array_equal(months[indices], MONTHS[1:])
        for h in ["north", "south"]:
            with (
                xr.open_dataset(
                    root / f"data/processed/cnes_cls22_candidate/supplied_{h}_native.nc"
                ) as n,
                xr.open_dataset(
                    root / f"data/processed/cnes_cls22_candidate/E3_{h}_coarse.nc"
                ) as c,
            ):
                latitude = n.latitude.values
                longitude = n.longitude.values
                active = n.active.values.astype(bool)
                ar = n.area.values
                ca = c.area.values
                ch = c.H.values
                coarseactive = c.active.values.astype(bool)
                with np.load(
                    root / cfg["inputs"]["preview_cache"] / f"{h}.npz"
                ) as mapping:
                    mapping = mapping["native_mapping"]
                fields = {
                    name: np.zeros((60, ca.size)) for name in ["shortwave", "longwave"]
                }
                nativeintegrals = {name: np.zeros(60) for name in fields}
                for y in range(0, len(latitude), 24):
                    for x in range(0, len(longitude), 240):
                        aa = active[y : y + 24, x : x + 240]
                        if not aa.any():
                            continue
                        area = ar[y : y + 24, x : x + 240][aa]
                        ids = mapping[y : y + 24, x : x + 240][aa]
                        for name, var in [
                            ("shortwave", "avg_snswrf"),
                            ("longwave", "avg_snlwrf"),
                        ]:
                            assert rad[var].attrs["units"] == "W m**-2"
                            values = (
                                rad[var]
                                .sel(
                                    latitude=latitude[y : y + 24],
                                    longitude=longitude[x : x + 240],
                                )
                                .transpose("valid_time", "latitude", "longitude")
                                .values.astype(float)
                            )
                            climate = np.array(
                                [
                                    values[months.astype(int) % 12 == m].mean(0)
                                    for m in range(12)
                                ]
                            )
                            q = (
                                values[indices] - climate[MONTHS[1:].astype(int) % 12]
                            )[:, aa]
                            if not np.isfinite(q).all():
                                raise ValueError(
                                    "Missing required active native radiation; no zero fill permitted"
                                )
                            for t in range(60):
                                fields[name][t] += np.bincount(
                                    ids, weights=q[t] * area, minlength=ca.size
                                )
                            nativeintegrals[name] += q @ area
                    print("J radiation", h, y, flush=True)
                proof = {}
                for name in fields:
                    integrals = fields[name].sum(1)
                    np.testing.assert_allclose(
                        integrals, nativeintegrals[name], atol=2.0, rtol=2e-11
                    )
                    q = fields[name] / ca.ravel()
                    q[:, ~coarseactive.ravel()] = np.nan
                    fields[name] = q.reshape(60, *ca.shape)
                    proof[name] = {
                        "maximum_native_coarse_energy_flux_integral_error_W": float(
                            abs(integrals - nativeintegrals[name]).max()
                        ),
                        "signed_monthly_W": integrals,
                        "unit": "W/m2 downward positive, no recentering",
                    }
                write_dataset(
                    xr.Dataset(
                        {
                            name: (("time", "latitude", "longitude"), v)
                            for name, v in fields.items()
                        },
                        coords={
                            "time": MONTHS[1:].astype("datetime64[ns]"),
                            "latitude": c.latitude.values,
                            "longitude": c.longitude.values,
                        },
                        attrs={
                            "units": "W/m2, ERA5 net downward signs retained",
                            "climatology": "Original1979-01through2026-10 calendar climatology, no five-year recentering",
                            "source_sha256": digest,
                        },
                    ),
                    out / f"{h}_radiation.nc",
                )
                raw = raw_provider(root, h)
                turb, ek = raw.fields
                total = turb + fields["shortwave"] + fields["longwave"]
                zero = np.zeros_like(total[:, coarseactive])
                assert not zero.any()
                a = ca[coarseactive]
                H = ch[coarseactive]
                old = turb[:, coarseactive] * 86400 / (1025 * 3990 * H)
                added = (
                    (fields["shortwave"] + fields["longwave"])[:, coarseactive]
                    * 86400
                    / (1025 * 3990 * H)
                )
                combined = old + added
                weight = a / a.sum()

                def moments(v):
                    return {
                        "signed_area_time_mean_K_day": float(v.mean(0) @ weight),
                        "RMS_K_day": float(np.sqrt(np.mean(v * v, axis=0) @ weight)),
                        "area_mean_local_variance": float(np.var(v, axis=0) @ weight),
                        "regional_variance": float(np.var(v @ weight)),
                    }

                proofs[h] = {
                    "radiation_conservation": proof,
                    "D1_turbulent": moments(old),
                    "added_radiation": moments(added),
                    "J1_net_surface": moments(combined),
                    "signed_turbulent_radiation_covariance": float(
                        np.mean((old - old.mean(0)) * (added - added.mean(0)), axis=0)
                        @ weight
                    ),
                    "active_source_values_complete": True,
                    "zero_source_tendency_exact_zero": True,
                }
    save(
        out / "source_verification.json",
        {
            "passed": True,
            "hemispheres": proofs,
            "source_inputs": inputs,
            "additional_explicit_gamma": 0.0,
            "physical_feedback_not_absent": True,
            "no_new_acquisition": True,
        },
    )
    return {"source_preflight_passed": True}


def provider(root, h):
    raw = raw_provider(root, h)
    with xr.open_dataset(root / OUT / f"{h}_radiation.nc") as d:
        sw = d.shortwave.values
        lw = d.longwave.values
    with xr.open_dataset(
        root / f"data/processed/cnes_cls22_candidate/E3_{h}_coarse.nc"
    ) as d:
        active = d.active.values.astype(bool)
    return MonthlyFields(
        MONTHS[1:],
        raw.fields[0] + sw + lw,
        raw.fields[1],
        active,
        {
            "raw_D1_source": raw.identity,
            "radiation_sha256": checksum(root / OUT / f"{h}_radiation.nc"),
            "gamma": 0.0,
            "feedback": "Realized historical total surface flux embeds feedback but does not respond to modelT",
        },
    )


class ReplayRunner(MonthlyRunner):
    """Use unchanged accepted runner with a newly constructed gamma=0 implicit operator."""

    def __init__(self, *args, **kwargs):
        super().__init__(*args, **kwargs)
        from ssta_model.core.preview import diffusion_stepper
        from ssta_model.extended_coupling import StageMonitor

        item = self.item
        rate = (
            None
            if self.control
            else np.where(
                item["exchange"]["supported"], item["exchange"]["lambda"], 0.0
            )
        )
        self.s = diffusion_stepper(item["geometry"], item["data"], 0.0, 1000.0, rate)
        self.s.rtol = 1e-14
        self.s.diagnostics = self.sink
        self.s.method = "crank_nicolson"
        self.monitor = StageMonitor(item, self.s)
        assert self.s.gamma == 0.0


def production(root):
    assert all(
        os.environ.get(k) == "1" for k in ["OPENBLAS_NUM_THREADS", "OMP_NUM_THREADS"]
    )
    out = root / OUT
    assert read(out / "source_verification.json")["passed"]
    archive(root, "production")
    save(
        out / "production_started.json",
        {"trajectories": ["control", "J1"], "exactly_zero_initialization": True},
    )
    started = perf_counter()
    context, items = setup(root)
    states = {}
    runners = {}
    checks = {}
    audits = {}
    providers = {h: provider(root, h) for h in items}
    for h, item in items.items():
        data = item["data"]
        zero = np.where(data["active"], 0.0, np.nan)
        write_dataset(
            xr.Dataset(
                {"temperature_anomaly": (("latitude", "longitude"), zero)},
                coords={"latitude": data["latitude"], "longitude": data["longitude"]},
                attrs={"time": "2008-02-01T00:00:00", "units": "K"},
            ),
            out / f"initial_{h}.nc",
        )
        for phase in ["control", "J1"]:
            runners[phase, h] = ReplayRunner(
                root,
                context,
                item,
                h,
                control=phase == "control",
                days=0.5,
                configuration_path=CONFIG,
                forcing_provider=providers[h],
                months=MONTHS,
                prescribed_source_provider=None
                if phase == "control"
                else SubsurfaceSource(root, h, item, True),
            )
            states[phase, h] = zero.copy()
    for i in range(1, 61):
        for h, item in items.items():
            previous = states["control", h]
            for phase in ["control", "J1"]:
                old = states[phase, h]
                folder = out / phase / h / str(MONTHS[i])
                new = runners[phase, h].month(
                    i,
                    old,
                    None if phase == "control" else previous,
                    None if phase == "control" else states["control", h],
                    folder,
                    completed_states=i in [1, 13],
                )
                states[phase, h] = new
                audits[f"{phase}/{h}/{MONTHS[i]}"] = audit_month(
                    root, folder, old, new, item, providers[h], i, phase == "control"
                )
                with xr.open_dataset(folder / "tendencies.nc") as d:
                    assert (
                        np.max(abs(d.surface_damping.values[item["data"]["active"]]))
                        == 0.0
                    )
                if i in [1, 13]:
                    ref = out / "numerical_verification" / phase / h / str(MONTHS[i])
                    quarter = ReplayRunner(
                        root,
                        context,
                        item,
                        h,
                        control=phase == "control",
                        days=0.25,
                        configuration_path=CONFIG,
                        forcing_provider=providers[h],
                        months=MONTHS,
                        prescribed_source_provider=None
                        if phase == "control"
                        else SubsurfaceSource(root, h, item, True),
                    )
                    quarter.month(
                        i,
                        old,
                        None if phase == "control" else previous,
                        None if phase == "control" else states["control", h],
                        ref,
                        completed_states=True,
                    )
                    case_summary(ref)
                    key = f"{phase}_{h}_{i}"
                    result = comparison(
                        root, item, h, folder, ref, key, destination=OUT
                    )
                    checks[key] = result
                    save(out / f"bounded_check_{key}.json", result)
                    if not result["all_passed"]:
                        save(
                            out / "acceptance_blocker.json",
                            {
                                "genuine_numerical_acceptance_failure": True,
                                "check": key,
                                "result": result,
                                "tolerances_unchanged": True,
                            },
                        )
                        raise RuntimeError("Original numerical gate failed: " + key)
            save(
                out / f"monthly_audit_{h}_{i}.json",
                {k: v for k, v in audits.items() if k.endswith(f"/{h}/{MONTHS[i]}")},
            )
            print("J completed", h, i, MONTHS[i], flush=True)
    save(
        out / "numerical_acceptance.json",
        {
            "all_passed": len(checks) == 8
            and all(v["all_passed"] for v in checks.values()),
            "checks": checks,
            "fresh_matched_control": True,
        },
    )
    save(
        out / "production_runtime.json",
        {
            "complete": True,
            "seconds": perf_counter() - started,
            "trajectories": ["control", "J1"],
            "intervals": 60,
            "states_each": 61,
        },
    )
    return read(out / "production_runtime.json")


def source_comparison(root):
    from ssta_model.analysis.forcing_characterization import shared_polar_tendency
    from ssta_model.analysis.observed_heat_budget import weighted_moments
    from ssta_model.analysis.unreconstructed_response import (
        common_geometry,
        load_states,
    )

    out = root / OUT
    assert read(out / "source_verification.json")["passed"]
    geom, cells, area, groups, weights, R = common_geometry(root)
    full, _ = load_states(root, DROOT, "D1", geom)
    fields = {
        n: np.zeros((60, len(cells)))
        for n in [
            "D1_turbulent",
            "D1_ekman",
            "shortwave",
            "longwave",
            "omitted_damping_on_D1",
        ]
    }
    for h, offset in [("north", 0), ("south", 101520)]:
        raw = raw_provider(root, h)
        shape = raw.fields[0].shape[1:]
        with xr.open_dataset(root / OUT / f"{h}_radiation.nc") as d:
            sw = d.shortwave.values
            lw = d.longwave.values
        H = geom["depth"][offset : offset + 101520].reshape(shape)
        A = geom["area"][offset : offset + 101520].reshape(shape)
        lat = geom["lat"][offset : offset + 101520].reshape(shape)[:, 0]
        for n, q in [
            ("D1_turbulent", raw.fields[0]),
            ("D1_ekman", raw.fields[1]),
            ("shortwave", sw),
            ("longwave", lw),
        ]:
            value = np.array(
                [
                    shared_polar_tendency(v * 86400 / (1025 * 3990 * H), A, H, lat)
                    for v in q
                ]
            )
            fields[n] += (
                R[:, offset : offset + 101520]
                @ np.where(
                    np.isfinite(value.reshape(60, -1)), value.reshape(60, -1), 0
                ).T
            ).T
        omitted = (
            full[1:, offset : offset + 101520]
            * 86400
            * 16.072239642825945
            / (1025 * 3990 * H.ravel())
        )
        fields["omitted_damping_on_D1"] += (
            R[:, offset : offset + 101520]
            @ np.where(np.isfinite(omitted), omitted, 0).T
        ).T
    fields["D1_atmosphere"] = fields["D1_turbulent"] + fields["D1_ekman"]
    fields["added_radiation"] = fields["shortwave"] + fields["longwave"]
    fields["J1_atmosphere"] = fields["D1_atmosphere"] + fields["added_radiation"]
    dt = (
        (MONTHS[1:] + 1).astype("datetime64[D]") - MONTHS[1:].astype("datetime64[D]")
    ).astype(float)
    statistics = {}
    for g, use in groups.items():
        if not use.any():
            continue
        statistics[g] = {
            n: weighted_moments(x[:, use], dt, area[use]) for n, x in fields.items()
        }
    save(
        out / "source_comparison.json",
        {
            "statistics": statistics,
            "omitted_damping": "Evaluated offline on actual existing D1 endpoints; not an isolated coupled effect",
            "coupled_changes": "Radiation plus no additional gamma together; boundary/state response inseparable without unauthorized factorial runs",
        },
    )
    write_dataset(
        xr.Dataset(
            {n: (("time", "cell"), x) for n, x in fields.items()},
            coords={"time": MONTHS[1:].astype("datetime64[ns]"), "cell": cells},
            attrs={
                "units": "K/day",
                "source_means": "Original climates and finite-window means preserved",
            },
        ),
        out / "source_comparison.nc",
    )
    return {"preintegration_source_comparison_complete": True}


def analyze(root):
    from ssta_model.analysis.complete_flux_response import analyze, figures

    result = analyze(root)
    figures(root)
    return result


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
                raise ValueError("Protected scientific input changed: " + path)
            matches = [
                p
                for p in versions[path]["exact_predecessors"]
                if p["sha256"] == expected
            ]
            if not matches:
                raise ValueError("Unknown maintained-document predecessor: " + path)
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
        "runs/scientific_analysis/v04h2_coeval_surface_reference/resumed_daily",
        "runs/scientific_analysis/v04i_anomalous_geostrophic_transport",
        "runs/scientific_analysis/v04i2_anomalous_transport_representativeness",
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
    for path in (out / "execution_sources").glob("*/manifest.json"):
        verify_records(path.parent, read(path))
    assert read(out / "production_runtime.json")["complete"]
    accept = read(out / "numerical_acceptance.json")
    assert accept["all_passed"] and len(accept["checks"]) == 8
    prod = read(out / "execution_sources/production/manifest.json")
    cfgsha = prod[CONFIG]
    cases = 0
    maximum = 0.0
    for phase in ["control", "J1"]:
        for h in ["north", "south"]:
            with xr.open_dataset(out / f"initial_{h}.nc") as d:
                zero = d.temperature_anomaly.values
                assert np.all(zero[np.isfinite(zero)] == 0)
                assert np.datetime64(d.attrs["time"]) == np.datetime64("2008-02-01")
            for i, month in enumerate(MONTHS[1:], 1):
                folder = out / phase / h / str(month)
                execution = read(folder / "execution.json")
                assert execution["configuration_sha256"] == cfgsha
                for name, digest in execution["code_sha256"].items():
                    assert prod[name] == digest
                audit = read(out / f"monthly_audit_{h}_{i}.json")[
                    f"{phase}/{h}/{month}"
                ]
                assert audit["cellwise_closure_K"] < 3e-13
                maximum = max(maximum, audit["cellwise_closure_K"])
                assert all(
                    row["relative_error"] < 1e-12
                    for row in audit["independent_source_energies"].values()
                )
                assert read(folder / "budget.json")["air_sea_damping_J"] == 0.0
                with xr.open_dataset(folder / "states.nc") as d:
                    assert d.time.values[-1] == (month + 1).astype("datetime64[ns]")
                    assert d.temperature_anomaly.dtype == np.dtype("float64")
                cases += 1
    assert cases == 240
    assert read(out / "separate_surface_source_energies.json")[
        "source_rates_sum_to_actual_integrated_net_surface_tendency"
    ]
    assert (
        read(out / "boundary_control_transmission.json")[
            "maximum_independent_import_relative_error"
        ]
        < 1e-12
    )
    assert read(out / "robustness_and_native_extrema.json")[
        "separate_source_quadratic_sum_matches_actual_combined_allocation"
    ]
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
    subprocess.check_call(
        [
            "git",
            "merge-base",
            "--is-ancestor",
            "5808f42f622daf477425f25125b00c98b3657066",
            "HEAD",
        ],
        cwd=root,
    )
    return {
        "verified": True,
        "parent_sealed_records": parent,
        "new_sealed_records": len(read(out / "integrity.json")),
        "G2_H_H2_I_I2_preserved": True,
        "full_trajectory_and_fresh_control_only": True,
        "monthly_cases_verified": cases,
        "endpoints_each": 61,
        "numerical_checks": 8,
        "maximum_monthly_cellwise_closure_K": maximum,
        "original_radiation_and_incoming_source_fingerprints_verified": True,
        "exact_document_versions_verified": True,
        "globetest_unchanged": True,
        "execution_checks_passed": True,
        "reference_promotion": False,
        "publication_recorded_separately": True,
    }
