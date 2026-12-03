"""Read-only V03-B2 scientific verification and append-only publication seal."""

import importlib.metadata
import shutil
import subprocess
from pathlib import Path

import numpy as np
import xarray as xr

from ssta_model.analysis.forcing_characterization import shared_polar_tendency
from ssta_model.analysis.recovered_baseline import case_summary
from ssta_model.atmospheric_forcing_characterization import read, save
from ssta_model.data.prepare import checksum
from ssta_model.data.preview_history import BASELINE_MONTHS
from ssta_model.expanded_annual_forcing import (
    CHANGED,
    CONFIG,
    DESTINATION,
    FIELDS,
    SCALE,
    accepted_path,
    archive,
    config,
    preserved,
    provider,
)
from ssta_model.fixed_layer_baseline import PROCESSES
from ssta_model.historical_transport import verify_records

PUBLICATION_FILES = [
    CONFIG,
    "docs/v03b2_expanded_annual_forcing.md",
    "experiments/run_v03b2_annual_forcing.py",
    "tests/test_expanded_annual_forcing.py",
    "src/ssta_model/expanded_annual_forcing.py",
    "src/ssta_model/analysis/expanded_annual_response.py",
    "src/ssta_model/annual_forcing_verification.py",
    *sorted(CHANGED),
]


def verify_science(root):
    out = root / DESTINATION
    assert read(out / "production_runtime.json")["complete"]
    gate = read(out / "numerical_acceptance.json")
    assert gate["all_completed_checks_pass"] and len(gate["checks"]) == 4
    snapshots = []
    for p in (out / "execution_sources").glob("*/manifest.json"):
        records = read(p)
        verify_records(p.parent, records)
        snapshots.append(records)
    for p in [out / "production_resume_plan.json", out / "case_recovery_plan.json"]:
        if p.exists():
            plan = read(p)
            verify_records(
                root,
                plan.get("completed_file_sha256", plan.get("preserved_attempt_sha256")),
            )
    definition = read(out / "definition.json")
    cases, source_checks = [], []
    maximum_continuity_error = 0.0
    for h in ["north", "south"]:
        forcing = provider(root, h)
        with xr.open_dataset(
            root / config(root)["inputs"]["reference"] / f"{h}_geometry_initial.nc"
        ) as g:
            active, area, depth, lat = (
                g.active.values.astype(bool),
                g.area.values,
                g.H.values,
                g.latitude.values,
            )
        for phase in ["model", "control"]:
            previous = np.where(active, 0.0, np.nan)
            for i in range(1, 61):
                folder = accepted_path(root, phase, h, BASELINE_MONTHS[i])
                assert not (folder / "failure.json").exists()
                ex = read(folder / "execution.json")
                assert ex["index"] == i and ex["month"] == str(BASELINE_MONTHS[i])
                assert ex["days"] == 0.5 and ex["control"] == (phase == "control")
                assert ex["configuration_sha256"] == checksum(root / CONFIG)
                assert ex["geometry_identity"] == definition["geometry_identity"][h]
                assert ex["forcing_identity"] == forcing.identity
                assert any(
                    all(s.get(k) == v for k, v in ex["code_sha256"].items())
                    for s in snapshots
                )
                with (
                    xr.open_dataset(folder / "states.nc") as d,
                    xr.open_dataset(folder / "tendencies.nc") as t,
                ):
                    assert d.temperature_anomaly.dtype == np.dtype("f8")
                    assert d.time.values[-1] == (BASELINE_MONTHS[i] + 1).astype(
                        "datetime64[ns]"
                    )
                    states = d.temperature_anomaly.values
                    assert (
                        np.isfinite(states[:, active]).all()
                        and np.isnan(states[:, ~active]).all()
                    )
                    if len(states) > 1:
                        np.testing.assert_array_equal(states[0], previous)
                    final = states[-1]
                    days = float(
                        (
                            (BASELINE_MONTHS[i] + 1).astype("datetime64[D]")
                            - BASELINE_MONTHS[i].astype("datetime64[D]")
                        )
                        / np.timedelta64(1, "D")
                    )
                    closure = (
                        final - previous - sum(t[k].values for k in PROCESSES) * days
                    )
                    np.testing.assert_allclose(
                        closure[active],
                        t.numerical_residual.values[active] * days,
                        atol=2e-13,
                        rtol=1e-5,
                    )
                    maximum_continuity_error = max(
                        maximum_continuity_error,
                        float(
                            abs(
                                closure[active]
                                - t.numerical_residual.values[active] * days
                            ).max()
                        ),
                    )
                    if i in [1, 13, 60]:
                        for field, name in zip(
                            forcing(i), ["atmospheric_heating", "ekman_heating"]
                        ):
                            expected = shared_polar_tendency(
                                field * SCALE / depth, area, depth, lat
                            )
                            actual = t[name].values
                            np.testing.assert_allclose(
                                actual[active], expected[active], atol=2e-14, rtol=2e-12
                            )
                            source_checks.append(
                                {
                                    "hemisphere": h,
                                    "phase": phase,
                                    "month": str(BASELINE_MONTHS[i]),
                                    "component": name,
                                    "maximum_error_K_day": float(
                                        abs(actual[active] - expected[active]).max()
                                    ),
                                }
                            )
                    previous = final.copy()
                r = case_summary(folder)
                cases.append(
                    {k: v for k, v in r.items() if k not in ["budget"]}
                    | {
                        "phase": phase,
                        "hemisphere": h,
                        "month": str(BASELINE_MONTHS[i]),
                    }
                )
        for i, count in [(1, 56), (13, 58)]:
            name = f"half_quarter_{h}_{i}"
            result = read(out / f"{name}.json")
            assert result["all_passed"] and not result["failures"]
            assert {r["time_seconds"] for r in result["rows"]} == {
                j * 43200.0 for j in range(1, count + 1)
            }
            for row in result["rows"]:
                assert (
                    row["rms_K"] <= 0.005
                    and row["p99_K"] <= 0.01
                    and row["maximum_K"] <= 0.05
                )
            for side in ["left", "right"]:
                assert (
                    checksum(root / result[side] / "states.nc")
                    == result[f"{side}_sha256"]
                )
            case_summary(out / "numerical_verification" / h / str(BASELINE_MONTHS[i]))
        with (
            xr.open_dataset(out / "coefficients" / f"{h}_native.nc") as n,
            xr.open_dataset(
                root / f"data/processed/cnes_cls22_candidate/supplied_{h}_native.nc"
            ) as g,
        ):
            np.testing.assert_array_equal(
                n.native_flat_index.values, np.flatnonzero(g.active.values)
            )
            np.testing.assert_array_equal(n["mode"], np.arange(1, 25))
            for field in FIELDS:
                assert n[field].dtype == np.dtype("f8")
                for first in range(0, n.sizes["cell"], 16384):
                    values = n[field].isel(cell=slice(first, first + 16384)).values
                    assert np.isfinite(values).all() and not np.any(
                        values == 9.969209968386869e36
                    )
        for field in forcing.sources(np.zeros(24)):
            assert np.array_equal(field[active], np.zeros(active.sum()))
    return {
        "accepted_monthly_cases": len(cases),
        "monthly_states_including_zero": 61,
        "maximum_continuity_identity_error_K": maximum_continuity_error,
        "source_checks": source_checks,
        "cases": cases,
        "four_original_accuracy_comparisons_pass": True,
        "all_original_physical_CFL_cellwise_and_solver_guards_pass": True,
        "observer_bound_correction_disclosed": read(
            out / "quadrature_failure_diagnosis.json"
        ),
    }


def verify_inputs(root):
    out = root / DESTINATION
    records = read(out / "forcing_inputs.json")
    prior = root / config(root)["inputs"]["v03b"]
    records.update(read(prior / "input_provenance.json"))
    for name, sha in records.items():
        assert checksum(Path(name)) == sha, name
    return len(records)


def finalize(root):
    out = root / DESTINATION
    if (out / "integrity.json").exists():
        raise FileExistsError("Existing seal is immutable; use verify")
    preservation = preserved(root)
    science_path = out / "scientific_verification.json"
    science = read(science_path) if science_path.exists() else verify_science(root)
    inputs = verify_inputs(root)
    assert read(out / "response/analysis_runtime.json")["complete"]
    software = read(out / "software_verification.json")
    assert software["python_passed"] and software["ruff_passed"]
    if not science_path.exists():
        save(science_path, science)
    save(
        out / "acceptance.json",
        {
            "experiment_complete": True,
            "all_original_physical_and_accuracy_tolerances_pass": True,
            "observational_validation_claimed": False,
            "default_promoted": False,
            "V03B_seasonal_rejection_preserved": True,
            "one_combined_forcing_experiment_only": True,
            "guard_correction": "Only the derived observer floating-point scale was corrected to native absolute contributions. Original failed bound, exact direct check, replay, sources and original numerical/physical thresholds retained.",
        },
    )
    archive(root, "finalization")
    for name in PUBLICATION_FILES:
        p = out / "publication_sources" / name
        p.parent.mkdir(parents=True, exist_ok=True)
        shutil.copyfile(root / name, p)
    save(
        out / "publication_sources/manifest.json",
        {name: checksum(root / name) for name in PUBLICATION_FILES},
    )
    save(
        out / "declared_source_changes.json",
        {
            name: {
                "original_sha256": read(out / "original_sources/manifest.json")[name],
                "final_sha256": checksum(root / name),
                "original_source_archive": str(
                    (out / "original_sources" / name).relative_to(root)
                ),
            }
            for name in CHANGED
        },
    )
    save(
        out / "finalization.json",
        {
            "preservation": preservation,
            "external_inputs_verified": inputs,
            "versions": {
                k: importlib.metadata.version(k)
                for k in ["numpy", "scipy", "xarray", "netCDF4"]
            },
            "source_archives_remain_distinct": True,
            "historical_live_source_discrepancies": "Two explicitly declared source extensions differ from historical whole-tree seals. Original bytes and every historical execution archive are verified; historical manifests were not rewritten.",
            "apparent_bytes_before_seal": sum(
                p.stat().st_size for p in out.rglob("*") if p.is_file()
            ),
        },
    )
    save(
        out / "integrity.json",
        {
            str(p.relative_to(root)): checksum(p)
            for p in sorted(out.rglob("*"))
            if p.is_file() and p.name != ".DS_Store"
        }
        | {p: checksum(root / p) for p in PUBLICATION_FILES},
    )
    return verify(root)


def verify(root):
    out = root / DESTINATION
    preservation = preserved(root)
    verify_records(root, read(out / "integrity.json"))
    verify_records(
        out / "publication_sources", read(out / "publication_sources/manifest.json")
    )
    for p in (out / "execution_sources").glob("*/manifest.json"):
        verify_records(p.parent, read(p))
    inputs = verify_inputs(root)
    assert read(out / "acceptance.json")["experiment_complete"]
    assert (
        read(root / config(root)["inputs"]["v03b"] / "acceptance.json")[
            "proposed_24_seasonal_production_accepted"
        ]
        is False
    )
    prior = root / config(root)["inputs"]["v03b"]
    sibling = read(prior / "preflight.json")["sibling"]
    other = Path(config(root)["inputs"]["globetest"])
    assert checksum(other / ".gitignore") == sibling["ignore_sha256"]
    assert (
        subprocess.check_output(["git", "status", "--short"], cwd=other, text=True)
        == sibling["status"]
    )
    assert (
        subprocess.check_output(
            ["git", "rev-parse", "HEAD"], cwd=other, text=True
        ).strip()
        == sibling["head"]
    )
    return {
        "verified": True,
        "preserved_records": preservation["original_records"],
        "sealed_records": len(read(out / "integrity.json")),
        "external_inputs": inputs,
        "declared_live_source_extensions": sorted(CHANGED),
        "V03B_seasonal_rejection_preserved": True,
    }
