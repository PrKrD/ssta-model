"""N03 publication using the existing v4 frames and float64 triplet support."""

import json
import shutil
from pathlib import Path

import numpy as np
import xarray as xr

from ssta_model.boundary_consistency import code_records, write_json
from ssta_model.data.prepare import checksum
from ssta_model.historical_transport import verify_records
from ssta_model.pinned_experiments import verify_pinned
from ssta_model.refined_baseline import CONFIG, DESTINATION, PACKAGE, verify


def analysis_manifest(out):
    final = out / "analysis_final_integrity.json"
    return final if final.exists() else out / "analysis_integrity.json"


def publish(root):
    root = Path(root)
    out = root / DESTINATION
    folder = root / PACKAGE
    display = folder / "display"
    verify(root)
    verify_records(out, json.loads((analysis_manifest(out)).read_text()))
    if display.exists() or (folder / "integrity.json").exists():
        raise FileExistsError("N03 display already exists; preserve it")
    template = json.loads(
        (
            root / "runs/pinned_experiments/baseline_sst/display/manifest.json"
        ).read_text()
    )
    fixed = json.loads(
        (
            root / "runs/scientific_analysis/s02_historical_transport/provenance.json"
        ).read_text()
    )["fixed_display_populations"]
    (display / "frames").mkdir(parents=True)
    (display / "precision").mkdir()
    with xr.open_dataset(out / "comparison.nc") as ds:
        frames = []
        for i in range(61):
            values = [ds[k].values[i] for k in ["n03", "ERA5", "original"]]
            frame = display / f"frames/{i:04d}.bin"
            np.stack(values[:2]).astype("<f4").tofile(frame)
            np.stack(values).astype("<f8").tofile(display / f"precision/{i:04d}.bin")
            frames.append({"file": f"frames/{i:04d}.bin", "sha256": checksum(frame)})
    shutil.copyfile(
        root / "runs/pinned_experiments/baseline_sst/display/depth.bin",
        display / "depth.bin",
    )
    p = {
        **template["parameters"],
        "implicit_method": "crank_nicolson",
        "splitting": "ABA",
        "cg_rtol": 1e-14,
    }
    manifest = {
        **template,
        "name": "📌 N03 — Refined Baseline SST",
        "role": "n03_refined_baseline",
        "parameters": p,
        "frames": frames,
        "description": "Continuous refined fixed-layer baseline; same-policy float64 CN control supplies artificial inflow. ERA5 is a retrospective monthly surface reference, not independent forecast skill. Difference from baseline is N03 minus original frozen baseline.",
        "refinedBaseline": {
            "format": "n03-layers-v1",
            "precision": "float64-triplet",
            "populations": {k: fixed[k] for k in ["anomaly", "difference"]},
        },
        "configuration_identity": checksum(root / CONFIG),
    }
    write_json(display / "manifest.json", manifest)
    write_json(
        folder / "publication.json",
        {
            "code_sha256": code_records(root),
            "analysis_sha256": checksum(analysis_manifest(out)),
            "science_sha256": checksum(folder / "science_integrity.json"),
            "configuration_sha256": checksum(root / CONFIG),
            "baseline_reference_sha256": checksum(
                root / "runs/pinned_experiments/baseline_sst/integrity.json"
            ),
            "precision": "float64 triplets: N03, ERA5, original baseline; all differences computed from unrounded values",
        },
    )
    write_json(
        folder / "integrity.json",
        {
            str(p.relative_to(folder)): checksum(p)
            for p in folder.rglob("*")
            if p.is_file()
        },
    )
    verify_pinned(display)


def verify_publication(root):
    """Read-only N03 ledgers, catalogue extension and all precise viewer buffers."""
    import tomllib

    from ssta_model.analysis.numerical_convergence import ENERGIES
    from ssta_model.refined_baseline import settings

    root = Path(root)
    out = root / DESTINATION
    folder = root / PACKAGE
    result = verify(root)
    completion = out / "completion_provenance.json"
    if completion.exists():
        verify_records(out, json.loads(completion.read_text())["products"])
    definition = json.loads((out / "definition.json").read_text())
    settings(root)
    if checksum(root / CONFIG) != definition["configuration_sha256"]:
        raise ValueError("N03 configuration changed")
    execution = json.loads((folder / "execution.json").read_text())
    for name, digest in execution["code_sha256"].items():
        if name.startswith("src/ssta_model/core/") and checksum(root / name) != digest:
            raise ValueError("Executed numerical kernel differs: " + name)
    original = tomllib.loads((out / "catalogue_before.toml").read_text())
    current = tomllib.loads((root / "configs/pinned_experiments.toml").read_text())
    entry = current["experiments"].pop("n03_refined_baseline", None)
    if current != original or entry != {
        "name": "📌 N03 — Refined Baseline SST",
        "directory": PACKAGE + "/display",
        "kind": "sst",
        "baseline_reference": True,
        "regenerate": "Preserve existing products; python experiments/run_n03_refined_baseline.py verify",
    }:
        raise ValueError("Catalogue differs beyond the authorized N03 registration")
    for h in ["north", "south"]:
        for phase in ["model", "control"]:
            stages = json.loads((folder / f"{phase}_{h}_stages.json").read_text())
            budgets = json.loads((folder / f"{phase}_{h}_budgets.json").read_text())
            for b in budgets:
                ss = [s for s in stages if s["month"] == b["month"]]
                for key in ENERGIES:
                    np.testing.assert_allclose(
                        sum(s.get(key, 0.0) for s in ss), b[key], rtol=1e-13, atol=1e-6
                    )
                for index in range(1, b["coupling_pieces"] + 1):
                    group = [s for s in ss if s["coupling_index"] == index]
                    if [s["operator"] for s in group] != (
                        ["B"] if phase == "control" else ["A", "B", "A"]
                    ):
                        raise ValueError("N03 actual stage ordering differs")
                    dt = b["coupling_dt_seconds"]
                    t = (index - 1) * dt
                    expected = (
                        [(dt, t)]
                        if phase == "control"
                        else [(dt / 2, t), (dt, t), (dt / 2, t + dt / 2)]
                    )
                    np.testing.assert_allclose(
                        [
                            (s["dt_seconds"], s["physical_offset_seconds"])
                            for s in group
                        ],
                        expected,
                        rtol=1e-14,
                        atol=1e-8,
                    )
                    if any(
                        s["temperature_quadrature"] != "reduced old/new average"
                        for s in group
                        if s["operator"] == "B"
                    ):
                        raise ValueError("CN endpoint ledger used")
    verify_records(out, json.loads((analysis_manifest(out)).read_text()))
    manifest = json.loads((folder / "display/manifest.json").read_text())
    baseline = json.loads(
        (
            root / "runs/pinned_experiments/baseline_sst/display/manifest.json"
        ).read_text()
    )
    for key in [
        "grid",
        "months",
        "timestamps",
        "frameLabels",
        "staticDepth",
        "depthDescription",
    ]:
        if manifest[key] != baseline[key]:
            raise ValueError("N03 viewing geometry/calendar differs")
    if len(manifest["frames"]) != 61:
        raise ValueError("N03 display incomplete")
    with xr.open_dataset(out / "comparison.nc") as ds:
        count = ds.sizes["tile"]
        for i in range(61):
            exact = np.stack([ds[k].values[i] for k in ["n03", "ERA5", "original"]])
            precise = np.fromfile(
                folder / f"display/precision/{i:04d}.bin", dtype="<f8"
            ).reshape(3, count)
            np.testing.assert_array_equal(precise, exact)
            np.testing.assert_array_equal(
                np.fromfile(
                    folder / f"display/frames/{i:04d}.bin", dtype="<f4"
                ).reshape(2, count),
                exact[:2].astype("f4"),
            )
    result.update(
        {
            "display_states": 61,
            "precise_triplets_verified": 61,
            "catalogue_only_authorized_N03_extension": True,
            "actual_ABA_clocks_and_process_ledger_sums": "passed",
            "executed_numerical_core_fingerprints": "unchanged",
        }
    )
    return result
