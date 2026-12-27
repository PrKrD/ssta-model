"""One opt-in annual24 kappa=0 sensitivity; immutable reference products."""

import os
import shutil
import subprocess
import tomllib
from time import perf_counter

import numpy as np
import xarray as xr

from ssta_model.analysis.recovered_baseline import case_summary
from ssta_model.atmospheric_forcing_characterization import read, save
from ssta_model.baseline_sst import configuration
from ssta_model.boundary_consistency import code_records
from ssta_model.data.prepare import checksum
from ssta_model.data.preview_history import BASELINE_MONTHS
from ssta_model.expanded_annual_forcing import config as reference_config
from ssta_model.expanded_annual_forcing import provider, setup
from ssta_model.extended_coupling import StageMonitor
from ssta_model.fixed_layer_baseline import CellProbe, MonthlyRunner, geometry_identity
from ssta_model.historical_transport import verify_records
from ssta_model.numerical_convergence import stepper
from ssta_model.recovered_baseline import get_state
from ssta_model.temperature_variability_budget import DESTINATION as C
from ssta_model.temperature_variability_budget import PRODUCTS as C_PRODUCTS
from ssta_model.zero_initialized_policy import comparison

CONFIG = "configs/v03d_zero_diffusion.toml"
DESTINATION = "runs/scientific_analysis/v03d_zero_diffusion"
SOURCES = [
    CONFIG,
    "src/ssta_model/zero_diffusion_experiment.py",
    "src/ssta_model/analysis/zero_diffusion_response.py",
    "experiments/run_v03d_zero_diffusion.py",
    "tests/test_zero_diffusion.py",
]
REPORT = "docs/v03d_zero_diffusion.md"


def config(root):
    cfg = tomllib.loads((root / CONFIG).read_text())
    expected = reference_config(root)
    expected["physics"]["kappa"] = 0.0
    expected["output"]["directory"] = DESTINATION
    assert cfg == expected, "Only kappa and independent destination may differ"
    return cfg


def archive(root, phase):
    out = root / DESTINATION / "sources" / phase
    if out.exists():
        raise FileExistsError(out)
    records = code_records(root) | {n: checksum(root / n) for n in SOURCES}
    for name in records:
        p = out / name
        p.parent.mkdir(parents=True, exist_ok=True)
        shutil.copyfile(root / name, p)
    save(out / "manifest.json", records)


def prepare(root, verification_log):
    """Record estimate and verify the inherited chain before any new integration."""
    out = root / DESTINATION
    if out.exists():
        raise FileExistsError("Diagnose existing evidence rather than restart")
    cfg = config(root)
    assert "'verified': True" in verification_log.read_text()
    out.mkdir()
    save(
        out / "preflight.json",
        {
            "estimated_output_upper_bytes": 3_000_000_000,
            "estimated_production_and_checks_seconds": [900, 1800],
            "estimated_analysis_seconds": [120, 360],
            "estimated_peak_memory_bytes": 2_500_000_000,
            "free_bytes_before": shutil.disk_usage(root).free,
            "base_commit": subprocess.check_output(
                ["git", "rev-parse", "HEAD"], cwd=root, text=True
            ).strip(),
            "configuration": cfg,
            "prior_verification_log_sha256": checksum(verification_log),
            "no_new_forcing_or_geometry_products": True,
        },
    )
    with (out / "prior_readonly_verification.log").open("x") as f:
        f.write(verification_log.read_text())
    prior = root / C_PRODUCTS
    before = read(prior / "preservation_before.json")
    before.update(read(prior / "integrity.json"))
    before.update(
        {
            str(p.relative_to(root)): checksum(p)
            for p in (root / C).rglob("*")
            if p.is_file() and p.name != ".DS_Store"
        }
    )
    verify_records(root, before)
    save(out / "preservation_before.json", before)
    archive(root, "preparation")
    return {"preserved": len(before), "estimated_upper_bytes": 3_000_000_000}


def zero_stepper(item, parameters, sink, *, control=False):
    """Scale only physical diffusion; keep all geometry and solver guards."""
    s = stepper(item, {**parameters, "kappa_m2_s": 0.0}, 1e-14, sink, control=control)
    s.method = "crank_nicolson"
    g = s.geometry
    for name in ["matrix", "line_matrix"]:
        assert not np.any(getattr(g, name).data)
    assert not np.any(g.conductance)
    np.testing.assert_array_equal(g.exchange(np.arange(len(g.mass), dtype=float)), 0)
    for name in ["active", "mapping", "mass", "area"]:
        np.testing.assert_array_equal(getattr(g, name), getattr(item["geometry"], name))
    return s


class QuadraticProbe(CellProbe):
    """Read-only scalar quadratic flux/RK diagnostics on the existing MUSCL call."""

    def rhs(self, t, boundary, order=2):
        rate, info = super().rhs(t, boundary, order)
        q = (
            self._q
            if self.kernel is not None
            else self.reconstructed_faces(t, boundary, order)
        )
        work = float(np.sum(self.volume * t * rate))
        external = float(-0.5 * np.sum(self.outward * q[self.open] ** 2))
        divergence = float(0.5 * np.sum(self.divergence * t * t))
        mixing = float(
            0.5
            * np.sum(
                np.minimum(self.outward, 0) * (t[self.open_cell] - boundary[0]) ** 2
            )
        )
        self.q_samples.append(
            [work, external, divergence, mixing, work - external - divergence - mixing]
        )
        return rate, info

    def step(self, *args, **kwargs):
        self.q_samples = []
        old = np.asarray(args[0]).ravel()[self.active]
        new, info = super().step(*args, **kwargs)
        final = new.ravel()[self.active]
        change = float(0.5 * np.sum(self.volume * (final * final - old * old)))
        work, external, divergence, mixing, internal = (
            0.5 * info["dt_seconds"] * np.sum(self.q_samples, axis=0)
        )
        if not hasattr(self, "q_records"):
            self.q_records = []
        self.q_records.append(
            {
                "change": change,
                "rhs_work": float(work),
                "external_quadratic_flux": float(external),
                "divergence": float(divergence),
                "inflow_mixing_defect": float(mixing),
                "internal_spatial_flux_defect": float(internal),
                "RK_quadrature_defect": float(change - work),
            }
        )
        return new, info


def runner(root, context, item, h, *, control=False, days=0.5):
    r = MonthlyRunner(
        root,
        context,
        item,
        h,
        control=control,
        days=days,
        configuration_path=CONFIG,
        forcing_provider=provider(root, h),
    )
    r.s = zero_stepper(item, configuration(root)[1], r.sink, control=control)
    r.monitor = StageMonitor(item, r.s)
    r.grid = QuadraticProbe(
        item["data"]["area"] * item["data"]["H"],
        item["data"]["core"],
        item["data"]["east"],
        item["data"]["south"],
        kernel=item["grid"].kernel,
        connectivity=item["grid"].connectivity,
    )
    return r


def case_path(root, phase, h, month):
    """Existing explicit replacement plans only; never choose a failed folder."""
    out = root / DESTINATION
    plan = out / "case_recovery_plan.json"
    key = f"{phase}/{h}/{month}"
    replacements = read(plan)["replacement_cases"] if plan.exists() else {}
    return out / replacements.get(key, key)


def run_month(r, index, initial, previous, following, folder, *, completed=False):
    r.grid.q_records = []
    value = r.month(
        index, initial, previous, following, folder, completed_states=completed
    )
    with xr.open_dataset(folder / "tendencies.nc") as d:
        active = r.data["active"]
        np.testing.assert_array_equal(
            d.horizontal_diffusion.values[active],
            d.native_cap_projection.values[active],
        )
        projection = float(np.nanmax(abs(d.native_cap_projection.values)))
    save(
        folder / "zero_diffusion.json",
        {
            "physical_diffusive_flux_exactly_zero": True,
            "redistribution_equals_retained_polar_projection": True,
            "maximum_projection_K_day": projection,
            "advection_quadratic_units": "K2 m3 per A stage; inflow mixing separate; internal spatial and RK defects are numerical diagnostics, not a fitted diffusivity",
            "advection_quadratic": r.grid.q_records,
        },
    )
    case_summary(folder)
    return value


def production(root):
    cfg = config(root)
    out = root / DESTINATION
    assert all(
        os.environ.get(k) == "1" for k in ["OPENBLAS_NUM_THREADS", "OMP_NUM_THREADS"]
    )
    assert (out / "preflight.json").exists()
    resume = (out / "production_resume_plan.json").exists()
    if ((out / "model").exists() or (out / "control").exists()) and not resume:
        raise FileExistsError("Preserve/diagnose existing partial production")
    if resume:
        verify_records(
            root, read(out / "production_resume_plan.json")["completed_file_sha256"]
        )
    started = perf_counter()
    context, items = setup(root)
    archive(root, "production" if not resume else "production_resume")
    definition = {
        "configuration": cfg,
        "geometry_identity": {h: geometry_identity(i) for h, i in items.items()},
        "masked_advection": {
            h: i["grid"].operator_identity() for h, i in items.items()
        },
        "forcing_identity": {h: provider(root, h).identity for h in items},
        "physical_diffusion": "Exactly zero conductance, matrix and face exchange; original polar mapping/mass/area retained",
        "initialization": "Exactly zero, fresh matched kappa=0 control, physical-time boundary interpolation",
    }
    if (out / "definition.json").exists():
        assert read(out / "definition.json") == definition
    else:
        save(out / "definition.json", definition)
    runners = {
        (phase, h): runner(root, context, item, h, control=phase == "control")
        for phase in ["model", "control"]
        for h, item in items.items()
    }
    states = {
        (p, h): np.where(i["data"]["active"], 0.0, np.nan)
        for p in ["model", "control"]
        for h, i in items.items()
    }
    checks = {}
    for index in range(1, 61):
        for h, item in items.items():
            previous = states["control", h]
            cp = case_path(root, "control", h, BASELINE_MONTHS[index])
            if cp.exists():
                item["grid"].require_compatible(read(cp / "execution.json"))
            following = (
                get_state(cp / "states.nc")
                if cp.exists()
                else run_month(runners["control", h], index, previous, None, None, cp)
            )
            case_summary(cp)
            states["control", h] = following
            initial = states["model", h]
            mp = case_path(root, "model", h, BASELINE_MONTHS[index])
            if mp.exists():
                item["grid"].require_compatible(read(mp / "execution.json"))
            states["model", h] = (
                get_state(mp / "states.nc")
                if mp.exists()
                else run_month(
                    runners["model", h],
                    index,
                    initial,
                    previous,
                    following,
                    mp,
                    completed=index in [1, 13],
                )
            )
            case_summary(mp)
            if index in [1, 13]:
                ref = out / "numerical_verification" / h / str(BASELINE_MONTHS[index])
                if ref.exists():
                    item["grid"].require_compatible(read(ref / "execution.json"))
                if not ref.exists():
                    run_month(
                        runner(root, context, item, h, days=0.25),
                        index,
                        initial,
                        previous,
                        following,
                        ref,
                        completed=True,
                    )
                case_summary(ref)
                name = f"half_quarter_{h}_{index}"
                result = comparison(
                    root, item, h, mp, ref, name, destination=DESTINATION
                )
                checks[name] = {
                    "passed": result["all_passed"],
                    "failures": result["failures"],
                    "largest": {
                        k: max(r[k] for r in result["rows"])
                        for k in ["rms_K", "p99_K", "maximum_K"]
                    },
                }
                progress = out / f"numerical_progress_{name}.json"
                if progress.exists():
                    assert read(progress) == checks[name]
                else:
                    save(progress, checks[name])
                if not result["all_passed"]:
                    save(
                        out / "acceptance.json",
                        {
                            "accepted": False,
                            "reason": "Original bounded accuracy gate failed; stop without method/threshold changes",
                            "checks": checks,
                        },
                    )
                    raise RuntimeError("V03-D numerical acceptance failure")
            print("V03-D", h, index, str(BASELINE_MONTHS[index]), flush=True)
    save(
        out / "numerical_acceptance.json",
        {
            "checks": checks,
            "all_passed": len(checks) == 4
            and all(c["passed"] for c in checks.values()),
        },
    )
    save(
        out / "production_runtime.json",
        {
            "complete": True,
            "intervals": 60,
            "states": 61,
            "seconds_including_setup_output_and_bounded_checks": perf_counter()
            - started,
        },
    )
    return checks
