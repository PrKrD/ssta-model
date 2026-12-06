"""V04-F: bounded historical F72 experiment, independent of frontend/API."""

import os
import resource
import shutil
import subprocess
import tomllib
from time import perf_counter

import numpy as np
import xarray as xr

from ssta_model.analysis import variability as stat
from ssta_model.analysis.forcing_characterization import shared_polar_tendency
from ssta_model.analysis.forcing_representation_diagnostics import compact_stats
from ssta_model.analysis.recovered_baseline import case_summary
from ssta_model.analysis.unreconstructed_response import common_geometry
from ssta_model.argo_observations import write_dataset
from ssta_model.atmospheric_forcing_characterization import read, save
from ssta_model.boundary_consistency import code_records
from ssta_model.data.prepare import checksum
from ssta_model.expanded_annual_forcing import setup
from ssta_model.expanded_seasonal_forcing import snapshot
from ssta_model.fixed_layer_baseline import PROCESSES, MonthlyRunner, geometry_identity
from ssta_model.historical_document_versions import (
    document_versions,
    verify_versioned_records,
)
from ssta_model.prescribed_subsurface_experiment import (
    MONTHS,
    SOURCE_NAME,
    SubsurfaceSource,
)
from ssta_model.zero_initialized_policy import comparison

CONFIG = "configs/v04f_f72_historical_forcing.toml"
DESTINATION = "runs/scientific_analysis/v04f_f72_historical_forcing"
PRIOR = "runs/scientific_analysis/v04e_atmospheric_representation"
B_REFERENCE = "runs/scientific_analysis/v04b_prescribed_subsurface"
D_REFERENCE = "runs/scientific_analysis/v04d_unreconstructed_atmospheric_forcing"
SOURCES = [
    CONFIG,
    "src/ssta_model/f72_historical_forcing.py",
    "src/ssta_model/analysis/f72_response.py",
    "src/ssta_model/historical_document_versions.py",
    "experiments/run_v04f_historical_forcing.py",
    "tests/test_f72_historical_forcing.py",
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
        raise FileExistsError("Preserve all V04-F preparation/failed evidence")
    cfg = tomllib.loads((root / CONFIG).read_text())
    versions = document_versions(root)
    prior = root / PRIOR
    # Full inherited hashing already passed in this conversation at unchanged HEAD.
    # Capture that explicit receipt, not a claim that the legacy verifier passed.
    head = subprocess.check_output(
        ["git", "rev-parse", "HEAD"], cwd=root, text=True
    ).strip()
    if head != "136c6cc55a917ded6ddf43c100f534b9034e6367":
        raise ValueError("Preflight source revision changed; investigate before reuse")
    before = read(prior / "preservation_before.json") | read(prior / "integrity.json")
    before.update(
        {
            str(p.relative_to(root)): checksum(p)
            for p in prior.rglob("*")
            if p.is_file() and p.name != ".DS_Store"
        }
    )
    other = root.parent / "globetest"
    original = read(prior / "preflight.json")
    sibling = {
        "sibling_head": subprocess.check_output(
            ["git", "rev-parse", "HEAD"], cwd=other, text=True
        ).strip(),
        "sibling_status": subprocess.check_output(
            ["git", "status", "--short"], cwd=other, text=True
        ),
        "sibling_ignore_sha256": checksum(other / ".gitignore"),
    }
    assert all(v == original[k] for k, v in sibling.items())
    assert shutil.disk_usage(root).free > 2 * cfg["output"]["maximum_incremental_bytes"]
    out.mkdir(parents=True)
    save(out / "preservation_before.json", before)
    save(out / "authorized_document_versions.json", versions)
    save(
        out / "preflight.json",
        {
            "configuration": cfg,
            "base_commit": head,
            **sibling,
            "free_bytes": shutil.disk_usage(root).free,
            "reused_preflight": {
                "source": "Read-only tools in this conversation immediately before authorized continuation; no tracked/input changes between checks and continuation",
                "inherited_records": 34473,
                "sealed_records": 1016,
                "forcing_input_records": 19,
                "external_input_records": 32,
                "unexpected_mismatches": [],
                "execution_archives_verified": True,
                "saved_scientific_checks": 2268,
                "maximum_covariance_identity_residual": 4.917544564985834e-19,
                "legacy_verifier_not_silently_exempted": True,
            },
            "estimates": cfg["output"],
            "no_prior_trajectories_rerun": True,
        },
    )
    archive(root, "preparation")
    return {"prepared": True, "inherited_records": len(before)}


class F72Source:
    """Apply fixed physical coefficients to dimensional observed coordinates."""

    def __init__(self, path, active, offset):
        with xr.open_dataset(path) as d:
            if (
                d.attrs["representation"] != "F72"
                or d.attrs["coordinate_units"] != "K day-1"
                or d.attrs["coefficient_units"] != "W m-2 per coordinate unit"
            ):
                raise ValueError("Not the authoritative primary-norm dimensional F72")
            np.testing.assert_array_equal(d.mode.values, np.arange(1, 73))
            np.testing.assert_array_equal(d.component.values, ["turbulent", "Ekman"])
            months = d.time.values.astype("datetime64[M]")
            selected = stat.calendar_window(months, "2008-02", 60)
            self.coordinates = d.historical_coordinate.values[selected]
            self.coefficients = d.flux_coefficient.values
            self.ids = d.cell.values - offset
        self.active = np.asarray(active, bool)
        np.testing.assert_array_equal(self.ids, np.flatnonzero(self.active))
        if not (
            np.isfinite(self.coordinates).all() and np.isfinite(self.coefficients).all()
        ):
            raise ValueError("Missing F72 coordinates or coefficients")
        self.identity = {
            "representation": "V04E_primary_F72",
            "basis_sha256": checksum(path),
            "coordinate_units": "K day-1",
            "source_months": MONTHS[1:].astype(str).tolist(),
            "coefficient_units": "W m-2 per coordinate unit",
            "no_recentering_or_rescaling": True,
        }

    def sources(self, coordinates):
        coordinates = np.asarray(coordinates, float)
        if coordinates.shape != (72,) or not np.isfinite(coordinates).all():
            raise ValueError("Exactly 72 finite dimensional coordinates required")
        packed = np.einsum("m,mci->ci", coordinates, self.coefficients, optimize=True)
        result = []
        for channel in packed:
            field = np.full(self.active.shape, np.nan)
            field.ravel()[self.ids] = channel
            result.append(field)
        return tuple(result)

    def __call__(self, index):
        if not isinstance(index, (int, np.integer)) or not 1 <= index <= 60:
            raise ValueError("Source index must be 1..60")
        return self.sources(self.coordinates[index - 1])


def provider(root, h, geom=None):
    if geom is None:
        geom = common_geometry(root)[0]
    offset = 0 if h == "north" else 101520
    active = geom["active"][offset : offset + 101520].reshape(141, 720)
    return F72Source(root / PRIOR / f"{h}_recommended_basis.nc", active, offset)


def sources(root):
    out = root / DESTINATION
    if (out / "source_verification.json").exists():
        raise FileExistsError("Never overwrite source verification")
    archive(
        root,
        "source_verification_recovery_1"
        if (out / "execution_sources/source_verification").exists()
        else "source_verification",
    )
    geom, _, area, groups, _, op = common_geometry(root)
    mapped = np.zeros((2, 60, len(area)))
    checks, inputs = {}, {}
    for h, offset in [("north", 0), ("south", 101520)]:
        p = provider(root, h, geom)
        inputs[h] = p.identity
        for v in p.sources(np.zeros(72)):
            np.testing.assert_array_equal(v[p.active], 0)
        maximum = 0.0
        for i in range(60):
            direct = sum(p.coordinates[i, m] * p.coefficients[m] for m in range(72))
            runtime = np.stack([v.ravel()[p.ids] for v in p(i + 1)])
            np.testing.assert_allclose(runtime, direct, atol=2e-12, rtol=2e-12)
            maximum = max(maximum, float(abs(runtime - direct).max()))
            tendency = runtime * 86400 / (1025 * 3990 * geom["depth"][offset + p.ids])
            mapped[:, i] += (op[:, offset + p.ids] @ tendency.T).T
        checks[h] = {
            "maximum_independent_contraction_error_W_m2": maximum,
            "zero_response_exact": True,
            "mode_and_cell_order_verified": True,
        }
    expected = read(root / PRIOR / "common_overlap_metrics.json")["overlap / F72"]
    reproduced = {}
    for i, name in enumerate(["turbulent", "Ekman", "combined"]):
        x = mapped.sum(0) if i == 2 else mapped[i]
        reproduced[name] = compact_stats(x, area, groups)
        for group, row in reproduced[name].items():
            for key in [
                "area_mean_local_variance",
                "signed_mean",
                "regional_mean_variance",
                "mean_local_ACF",
                "regional_mean_ACF",
            ]:
                np.testing.assert_allclose(
                    row[key],
                    expected["prediction"][name][group][key],
                    atol=2e-13,
                    rtol=2e-9,
                )
    from ssta_model.analysis.subsurface_anomaly import covariance

    with xr.open_dataset(root / B_REFERENCE / "model_grid_subsurface_source.nc") as d:
        flux = d.incoming_anomaly_transport.values
        tendency = np.divide(
            flux * 86400,
            geom["area"] * geom["depth"],
            out=np.zeros_like(flux),
            where=geom["active"],
        )
        incoming = (op @ tendency.T).T
    cov = {}
    for i, name in enumerate(["turbulent", "Ekman", "combined"]):
        x = mapped.sum(0) if i == 2 else mapped[i]
        cov[name] = {}
        for group, u in groups.items():
            if not u.any():
                continue
            actual = float(
                np.average(covariance(x[:, u], incoming[:, u]), weights=area[u])
            )
            wanted = expected["moments"][name][
                "unchanged_subsurface_source_covariance"
            ][group]["prediction"]
            np.testing.assert_allclose(actual, wanted, atol=1e-16, rtol=2e-9)
            cov[name][group] = actual
    save(
        out / "source_verification.json",
        {
            "passed": True,
            "inputs": inputs,
            "hemispheres": checks,
            "reproduced_V04E_overlap": reproduced,
            "signed_covariance_with_existing_incoming_source": cov,
            "no_forcing_cubes_written": True,
        },
    )
    return {"passed": True, "combined_Global": reproduced["combined"]["Global"]}


def audit_month(root, folder, previous, final, item, forcing, index, control):
    """Independent real-calendar source-energy and cellwise increment audit."""
    summary = case_summary(folder)
    data = item["data"]
    active, area, depth = data["active"], data["area"], data["H"]
    days = float(
        (
            (MONTHS[index] + 1).astype("datetime64[D]")
            - MONTHS[index].astype("datetime64[D]")
        )
        / np.timedelta64(1, "D")
    )
    with xr.open_dataset(folder / "tendencies.nc") as d:
        components = [*PROCESSES, "numerical_residual"] + (
            [] if control else [SOURCE_NAME]
        )
        residual = final - previous - days * sum(d[k].values for k in components)
        closure = float(abs(residual[active]).max())
        assert closure < 3e-13
        energies = {}
        for field, name, ledger in zip(
            forcing(index),
            ["atmospheric_heating", "ekman_heating"],
            ["atmospheric_forcing_J", "ekman_mean_gradient_J"],
        ):
            expected = shared_polar_tendency(
                field * 86400 / (1025 * 3990 * depth), area, depth, data["latitude"]
            )
            np.testing.assert_allclose(
                d[name].values[active], expected[active], atol=3e-14, rtol=2e-12
            )
            energy = days * 86400 * np.sum(field[active] * area[active])
            scale = days * 86400 * np.sum(abs(field[active]) * area[active])
            error = abs(summary["budget"][ledger] - energy) / max(float(scale), 1.0)
            assert error < 1e-12
            energies[ledger] = {
                "independent_J": float(energy),
                "relative_error": float(error),
            }
    return {"cellwise_closure_K": closure, "independent_source_energies": energies}


def production(root):
    if any(
        os.environ.get(k) != "1" for k in ["OPENBLAS_NUM_THREADS", "OMP_NUM_THREADS"]
    ):
        raise ValueError("Use declared single-thread settings")
    out = root / DESTINATION
    if (out / "production_started.json").exists():
        raise FileExistsError("Preserve prior attempt; explicit recovery required")
    assert read(out / "source_verification.json")["passed"]
    archive(root, "production")
    started = perf_counter()
    save(out / "production_started.json", {"started": True})
    context, items = setup(root)
    geom = common_geometry(root)[0]
    providers = {h: provider(root, h, geom) for h in items}
    save(
        out / "definition.json",
        {
            "geometry_identity": {
                h: geometry_identity(item) for h, item in items.items()
            },
            "configuration_sha256": checksum(root / CONFIG),
            "boundary": "Fresh matched F72 control, physical-time endpoint interpolation",
            "incoming_anomaly": "exact zero",
        },
    )
    states, runners, checks, audits = {}, {}, {}, {}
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
        for phase in ["control", "F0"]:
            runners[phase, h] = MonthlyRunner(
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
                else SubsurfaceSource(root, h, item, False),
            )
            states[phase, h] = zero.copy()
    for index in range(1, 61):
        for h, item in items.items():
            old_control = states["control", h]
            for phase in ["control", "F0"]:
                initial = states[phase, h]
                folder = out / phase / h / str(MONTHS[index])
                final = runners[phase, h].month(
                    index,
                    initial,
                    None if phase == "control" else old_control,
                    None if phase == "control" else states["control", h],
                    folder,
                    completed_states=phase == "F0" and index in [1, 13],
                )
                states[phase, h] = final
                audits[f"{phase}/{h}/{MONTHS[index]}"] = audit_month(
                    root,
                    folder,
                    initial,
                    final,
                    item,
                    providers[h],
                    index,
                    phase == "control",
                )
            if index in [1, 13]:
                folder = out / "F0" / h / str(MONTHS[index])
                ref = out / "numerical_verification" / "F0" / h / str(MONTHS[index])
                runner = MonthlyRunner(
                    root,
                    context,
                    item,
                    h,
                    days=0.25,
                    configuration_path=CONFIG,
                    forcing_provider=providers[h],
                    months=MONTHS,
                    prescribed_source_provider=SubsurfaceSource(root, h, item, False),
                )
                runner.month(
                    index,
                    initial,
                    old_control,
                    states["control", h],
                    ref,
                    completed_states=True,
                )
                case_summary(ref)
                key = f"half_quarter_F0_{h}_{index}"
                result = comparison(
                    root, item, h, folder, ref, key, destination=DESTINATION
                )
                checks[key] = {
                    "passed": result["all_passed"],
                    "failures": result["failures"],
                    "largest": {
                        k: max(v[k] for v in result["rows"])
                        for k in ["rms_K", "p99_K", "maximum_K"]
                    },
                }
                save(out / f"numerical_progress_{key}.json", checks[key])
                if not result["all_passed"]:
                    save(
                        out / "acceptance.json", {"accepted": False, "failed_gate": key}
                    )
                    raise RuntimeError(f"V04-F original numerical gate failed: {key}")
            save(
                out / f"monthly_audit_{h}_{index}.json",
                {
                    k: v
                    for k, v in audits.items()
                    if k.endswith(f"/{h}/{MONTHS[index]}")
                },
            )
            print("V04-F completed", h, index, MONTHS[index], flush=True)
    save(out / "monthly_audit_progress.json", audits)
    assert len(checks) == 4 and all(v["passed"] for v in checks.values())
    save(
        out / "numerical_acceptance.json",
        {"all_passed": True, "checks": checks, "same_fresh_control": True},
    )
    save(
        out / "monthly_state_index.json",
        {
            f"{phase}_{h}": [
                {"time": "2008-02-01", "path": f"{DESTINATION}/initial_{h}.nc"}
            ]
            + [
                {
                    "time": str((m + 1).astype("datetime64[s]")),
                    "path": f"{DESTINATION}/{phase}/{h}/{m}/states.nc",
                    "selection": "last completed endpoint",
                }
                for m in MONTHS[1:]
            ]
            for phase in ["control", "F0"]
            for h in items
        },
    )
    save(
        out / "production_runtime.json",
        {
            "complete": True,
            "seconds": perf_counter() - started,
            "peak_rss_bytes": resource.getrusage(resource.RUSAGE_SELF).ru_maxrss,
            "monthly_cases": len(audits),
            "trajectories": ["control", "F0"],
            "intervals": 60,
            "states_each": 61,
        },
    )
    return read(out / "production_runtime.json")


def analyze(root):
    from ssta_model.analysis.f72_response import analyze as run

    return run(root)


def figures(root):
    from ssta_model.analysis.f72_response import figures as run

    return run(root)


def verify(root):
    """Read-only exact fingerprints plus original physical/numerical gates."""
    from ssta_model.historical_transport import verify_records

    out = root / DESTINATION
    versions = read(out / "authorized_document_versions_final.json")
    verify_versioned_records(root, read(out / "preservation_before.json"), versions)
    archives = []
    for phase in (out / "execution_sources").glob("*/manifest.json"):
        records = read(phase)
        verify_records(phase.parent, records)
        archives.append(records)
    verify_records(root, read(out / "integrity.json"))
    for name in ["forcing_inputs.json", "external_inputs.json"]:
        verify_records(root, read(root / PRIOR / name))
    before = read(out / "preflight.json")
    other = root.parent / "globetest"
    assert (
        subprocess.check_output(
            ["git", "rev-parse", "HEAD"], cwd=other, text=True
        ).strip()
        == before["sibling_head"]
    )
    assert (
        subprocess.check_output(["git", "status", "--short"], cwd=other, text=True)
        == before["sibling_status"]
    )
    assert checksum(other / ".gitignore") == before["sibling_ignore_sha256"]
    assert read(out / "production_runtime.json")["complete"]
    gate = read(out / "numerical_acceptance.json")
    assert gate["all_passed"] and len(gate["checks"]) == 4
    for name, row in gate["checks"].items():
        assert row["passed"] and not row["failures"]
        for metric, limit in [("rms_K", 0.005), ("p99_K", 0.01), ("maximum_K", 0.05)]:
            assert row["largest"][metric] <= limit
        report = read(out / (name + ".json"))
        assert report["all_passed"] and not report["failures"]
        count = 58 if name.endswith("_1") else 56
        assert {r["time_seconds"] for r in report["rows"]} == {
            i * 43200.0 for i in range(1, count + 1)
        }
        for side in ["left", "right"]:
            assert (
                checksum(root / report[side] / "states.nc") == report[side + "_sha256"]
            )
    audits = read(out / "monthly_audit_progress.json")
    assert len(audits) == 240
    geom = common_geometry(root)[0]
    indices = read(out / "monthly_state_index.json")
    definition = read(out / "definition.json")
    cases = 0
    for h, off in [("north", 0), ("south", 101520)]:
        forcing = provider(root, h, geom)
        active = geom["active"][off : off + 101520].reshape(141, 720)
        with xr.open_dataset(out / f"initial_{h}.nc") as d:
            zero = d.temperature_anomaly.values
            np.testing.assert_array_equal(zero[active], 0)
            assert np.isnan(zero[~active]).all()
        for phase in ["control", "F0"]:
            assert len(indices[f"{phase}_{h}"]) == 61
            previous = zero.copy()
            for i, month in enumerate(MONTHS[1:], 1):
                folder = out / phase / h / str(month)
                execution = read(folder / "execution.json")
                assert execution["month"] == str(month) and execution["index"] == i
                assert execution["days"] == 0.5 and execution["control"] == (
                    phase == "control"
                )
                assert (
                    execution["configuration_sha256"]
                    == checksum(root / CONFIG)
                    == definition["configuration_sha256"]
                )
                assert (
                    execution["geometry_identity"] == definition["geometry_identity"][h]
                )
                assert execution["forcing_identity"] == forcing.identity
                assert any(
                    all(a.get(k) == v for k, v in execution["code_sha256"].items())
                    for a in archives
                )
                # Original case_summary checks re-read retained physical/solver/CFL guards.
                case_summary(folder)
                with xr.open_dataset(folder / "states.nc") as d:
                    final = d.temperature_anomaly.values[-1]
                    assert final.dtype == np.dtype("f8")
                    assert d.time.values[-1] == (month + 1).astype("datetime64[ns]")
                    assert (
                        np.isfinite(final[active]).all()
                        and np.isnan(final[~active]).all()
                    )
                days = float(
                    (
                        (month + 1).astype("datetime64[D]")
                        - month.astype("datetime64[D]")
                    )
                    / np.timedelta64(1, "D")
                )
                with xr.open_dataset(folder / "tendencies.nc") as d:
                    names = [*PROCESSES, "numerical_residual"] + (
                        [] if phase == "control" else [SOURCE_NAME]
                    )
                    residual = final - previous - days * sum(d[k].values for k in names)
                    assert abs(residual[active]).max() < 3e-13
                    for field, name, ledger in zip(
                        forcing(i),
                        ["atmospheric_heating", "ekman_heating"],
                        ["atmospheric_forcing_J", "ekman_mean_gradient_J"],
                    ):
                        area = geom["area"][off : off + 101520].reshape(141, 720)
                        depth = geom["depth"][off : off + 101520].reshape(141, 720)
                        lat = geom["lat"][off : off + 101520].reshape(141, 720)[:, 0]
                        expected = shared_polar_tendency(
                            field * 86400 / (1025 * 3990 * depth), area, depth, lat
                        )
                        np.testing.assert_allclose(
                            d[name].values[active],
                            expected[active],
                            atol=3e-14,
                            rtol=2e-12,
                        )
                        recorded = audits[f"{phase}/{h}/{month}"][
                            "independent_source_energies"
                        ][ledger]
                        energy = days * 86400 * np.sum(field[active] * area[active])
                        np.testing.assert_allclose(
                            energy, recorded["independent_J"], rtol=2e-12
                        )
                        assert recorded["relative_error"] < 1e-12
                previous = final
                cases += 1
    assert read(out / "analysis_complete.json")["complete"]
    assert read(out / "analysis_complete.json")["common_footprints"] == 22052
    assert (
        read(out / "response/quadratic_budgets.json")["F0"][
            "maximum_state_update_closure_K"
        ]
        < 3e-13
    )
    for label, entry in read(out / "response/finite_response_identities.json").items():
        for row in entry.values():
            np.testing.assert_allclose(
                row["resulting_variance_K2"],
                row["reference_variance_K2"]
                + row["increment_variance_K2"]
                + row["twice_signed_covariance_K2"],
                atol=1e-14,
                rtol=3e-12,
            )
    return {
        "verified": True,
        "inherited_records": len(read(out / "preservation_before.json")),
        "sealed_records": len(read(out / "integrity.json")),
        "accepted_monthly_cases": cases,
        "bounded_comparisons": 4,
        "globetest_unchanged": True,
        "historical_documents_accounted_not_exempted": True,
    }
