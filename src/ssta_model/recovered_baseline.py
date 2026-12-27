"""V02-R: bounded recovery and one consistently integrated fixed-layer baseline."""

import os
import shutil
import subprocess
import tomllib

import numpy as np
import xarray as xr

from ssta_model.baseline_sst import configuration
from ssta_model.boundary_consistency import code_records, write_json
from ssta_model.data.prepare import checksum
from ssta_model.data.preview_history import BASELINE_MONTHS
from ssta_model.expanded_cnes_transport import runtime, settings
from ssta_model.fixed_layer_baseline import DESTINATION as V02
from ssta_model.fixed_layer_baseline import MonthlyRunner, geometry_identity
from ssta_model.historical_transport import load_context, verify_records
from ssta_model.targeted_convergence import read
from ssta_model.zero_initialized_policy import comparison

CONFIG = "configs/v02r_fixed_layer_baseline.toml"
DESTINATION = "runs/scientific_analysis/v02r_fixed_layer_baseline"
PACKAGE = "runs/pinned_experiments/v02r_fixed_layer_baseline"
CHANGED = {
    "src/ssta_model/fixed_layer_baseline.py",
    "src/ssta_model/zero_initialized_policy.py",
    "frontend/src/data/comparison.ts",
    "frontend/src/data/experiments.ts",
    "frontend/src/data/field.ts",
    "frontend/src/ui/Tooltip.ts",
    "frontend/src/ui/ExperimentInfo.ts",
    "configs/pinned_experiments.toml",
}


def prepare(root):
    out = root / DESTINATION
    verify_records(
        root,
        {
            k: v
            for k, v in read(out / "preservation_before.json").items()
            if k not in CHANGED
        },
    )
    verify_records(root, read(root / V02 / "provenance.json")["products"])
    cfg = tomllib.loads((root / CONFIG).read_text())
    assert cfg["circulation"] == {
        "source": "cnes_cls22_supplied",
        "support": "e3_complete_known_faces",
        "variable_ekman": False,
    }
    assert cfg["physics"] == {
        "rho": 1025.0,
        "cp": 3990.0,
        "gamma": 16.072239642825945,
        "kappa": 1000.0,
    }
    assert cfg["numerics"] == {
        "implicit_method": "crank_nicolson",
        "splitting": "ABA",
        "candidate_days": 0.5,
        "fallback_days": 0.25,
        "conditional_reference_days": 0.125,
        "cfl": 0.25,
        "cg_rtol": 1e-14,
    }
    context = load_context(root)
    items = runtime(root, context, settings(root))
    original = read(root / V02 / "definition.json")
    for h, item in items.items():
        assert geometry_identity(item) == original["geometry_identity"][h]
    if not (out / "definition.json").exists():
        for h in items:
            shutil.copyfile(
                root / V02 / f"{h}_geometry_initial.nc",
                out / f"{h}_geometry_initial.nc",
            )
        write_json(
            out / "definition.json",
            {
                "configuration": cfg,
                "configuration_sha256": checksum(root / CONFIG),
                "base_commit": subprocess.check_output(
                    ["git", "rev-parse", "HEAD"], cwd=root, text=True
                ).strip(),
                "physical_parameters": configuration(root)[1],
                "selection": original["selection"],
                "geometry_identity": original["geometry_identity"],
                "original_V02_gate_sha256": checksum(
                    root / V02 / "acceptance_gate.json"
                ),
                "original_gate_remains_failed": True,
            },
        )
    return context, items


def snapshot(root, phase):
    out = root / DESTINATION / "execution_sources" / phase
    if out.exists():
        return
    out.mkdir(parents=True)
    records = code_records(root)
    for name in [CONFIG, "experiments/run_v02r_fixed_layer_baseline.py"]:
        records[name] = checksum(root / name)
    for name, digest in records.items():
        target = out / name
        target.parent.mkdir(parents=True, exist_ok=True)
        shutil.copyfile(root / name, target)
        assert checksum(target) == digest
    write_json(out / "manifest.json", records)


def get_state(path):
    with xr.open_dataset(path) as ds:
        return ds.temperature_anomaly.values[-1].copy()


def make_runner(root, context, item, h, *, control=False, days=0.5):
    return MonthlyRunner(
        root, context, item, h, control=control, days=days, configuration_path=CONFIG
    )


def recover(root):
    context, items = prepare(root)
    snapshot(root, "recovery")
    out = root / DESTINATION
    for h, item in items.items():
        initial = get_state(root / V02 / "model" / h / "1980-01/states.nc")
        previous = get_state(root / V02 / "control" / h / "1980-01/states.nc")
        following = get_state(root / V02 / "control" / h / "1980-02/states.nc")
        folder = out / "recovery" / h
        make_runner(root, context, item, h).month(
            13, initial, previous, following, folder, detailed=True
        )
        for ref, label in [
            (root / V02 / "developed_check" / h, "half_quarter"),
            (root / V02 / "model" / h / "1980-02", "half_one"),
        ]:
            result = comparison(
                root,
                item,
                h,
                folder,
                ref,
                f"recovery_{label}_{h}",
                destination=DESTINATION,
            )
            print(
                "Recovery",
                h,
                label,
                result["all_passed"],
                result["failures"],
                flush=True,
            )


def fallback(root, hemisphere):
    out = root / DESTINATION
    reason = read(out / "fallback_authorization.json")
    assert hemisphere in reason["necessary_hemispheres"]
    context, items = prepare(root)
    snapshot(root, "fallback_" + hemisphere)
    h = hemisphere
    folder = out / "fallback" / h
    make_runner(root, context, items[h], h, days=0.125).month(
        13,
        get_state(root / V02 / "model" / h / "1980-01/states.nc"),
        get_state(root / V02 / "control" / h / "1980-01/states.nc"),
        get_state(root / V02 / "control" / h / "1980-02/states.nc"),
        folder,
        detailed=True,
    )
    for left, label in [
        (root / V02 / "developed_check" / h, "quarter_eighth"),
        (out / "recovery" / h, "half_eighth"),
    ]:
        comparison(
            root,
            items[h],
            h,
            left,
            folder,
            f"recovery_{label}_{h}",
            destination=DESTINATION,
        )


def production_path(root, phase, h, month):
    out = root / DESTINATION
    original = out / phase / h / str(month)
    if not (original / "failure.json").exists():
        return original
    plan = read(out / "diagnostic_resume_plan.json")
    key = str(original.relative_to(out))
    assert key in plan["incomplete_months"]
    assert checksum(original / "failure.json") == plan["incomplete_months"][key]
    return out / "resumed" / phase / h / str(month)


def accepted_or_run(runner, index, initial, previous, following, folder, *, detailed):
    if (folder / "performance.json").exists():
        runner.grid.require_compatible(read(folder / "execution.json"))
        assert not (folder / "failure.json").exists()
        with xr.open_dataset(folder / "states.nc") as ds:
            assert ds.attrs["accepted"] == 1 and ds.attrs["days"] == runner.days
        return get_state(folder / "states.nc")
    return runner.month(index, initial, previous, following, folder, detailed=detailed)


def production(root):
    if any(
        os.environ.get(k) != "1" for k in ["OPENBLAS_NUM_THREADS", "OMP_NUM_THREADS"]
    ):
        raise ValueError("Use declared single-thread settings")
    out = root / DESTINATION
    choice = read(out / "policy_selection.json")
    assert choice["supported"] and choice["maximum_days"] in [0.5, 0.25]
    days = choice["maximum_days"]
    context, items = prepare(root)
    snapshot(
        root,
        "production_resume"
        if (out / "diagnostic_resume_plan.json").exists()
        else "production",
    )
    runners = {
        (phase, h): make_runner(
            root, context, item, h, control=phase == "control", days=days
        )
        for phase in ["model", "control"]
        for h, item in items.items()
    }
    states = {
        (phase, h): np.where(item["data"]["active"], 0.0, np.nan)
        for phase in ["model", "control"]
        for h, item in items.items()
    }
    for i in range(1, 61):
        for h in items:
            before = states["control", h]
            after = accepted_or_run(
                runners["control", h],
                i,
                before,
                None,
                None,
                production_path(root, "control", h, BASELINE_MONTHS[i]),
                detailed=i == 13,
            )
            states["control", h] = after
            states["model", h] = accepted_or_run(
                runners["model", h],
                i,
                states["model", h],
                before,
                after,
                production_path(root, "model", h, BASELINE_MONTHS[i]),
                detailed=i == 13,
            )
            print("V02-R", h, i, str(BASELINE_MONTHS[i]), flush=True)
        if i == 13:
            results = {}
            for h, item in items.items():
                folder = out / "confirmation" / h
                make_runner(root, context, item, h, days=days / 2).month(
                    13,
                    get_state(out / "model" / h / "1980-01/states.nc"),
                    get_state(out / "control" / h / "1980-01/states.nc"),
                    get_state(out / "control" / h / "1980-02/states.nc"),
                    folder,
                    detailed=True,
                )
                r = comparison(
                    root,
                    item,
                    h,
                    out / "model" / h / "1980-02",
                    folder,
                    f"confirmation_{h}",
                    destination=DESTINATION,
                )
                results[h] = {"passed": r["all_passed"], "failures": r["failures"]}
                print(
                    "Own-state confirmation",
                    h,
                    r["all_passed"],
                    r["failures"],
                    flush=True,
                )
            passed = all(r["passed"] for r in results.values())
            write_json(
                out / "confirmation_result.json",
                {
                    "passed": passed,
                    "selected_days": days,
                    "reference_days": days / 2,
                    "results": results,
                    "boundary": "Same selected-policy control endpoints, actual recovered warm state; principal month reused",
                    "fine_state_never_spliced": True,
                },
            )
            if not passed:
                write_json(
                    out / "acceptance_gate.json",
                    {
                        "authoritative_final_gate": True,
                        "accepted": False,
                        "published": False,
                        "reason": "Recovered developed-state confirmation failed",
                        "completed_months": 13,
                    },
                )
                return False
    write_json(
        out / "integration_complete.json",
        {
            "complete": True,
            "months": 60,
            "monthly_states_including_initial": 61,
            "maximum_days": days,
            "initial_time": "1979-02-01T00:00:00",
            "final_time": "1984-02-01T00:00:00",
            "consistent_policy_no_splice": True,
        },
    )
    return True
