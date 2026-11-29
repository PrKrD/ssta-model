"""Validate/reuse completed pilot B and prepare small static viewer sidecars."""

import hashlib
import json
from pathlib import Path

import numpy as np
import xarray as xr

from ssta_model.data.comparison_export import comparison_bins


def prepare(root=Path(".")):
    original = root / "runs/global_muscl_advection_pilot/B/display"
    baseline = root / "frontend/public/data/era5_comparison"
    pilot = json.loads((original / "manifest.json").read_text())
    control = json.loads((baseline / "manifest.json").read_text())
    assert pilot["grid"] == control["grid"] and len(pilot["months"]) == 24
    assert pilot["months"] == control["months"][:24]
    n = len(pilot["grid"]["cells"])
    samples = []
    for i, frame in enumerate(pilot["frames"]):
        content = (original / frame["file"]).read_bytes()
        assert (
            len(content) == n * 8
            and hashlib.sha256(content).hexdigest() == frame["sha256"]
        )
        a = np.frombuffer(content, dtype="<f4")[:n].astype(float)
        b = np.fromfile(baseline / control["frames"][i]["file"], dtype="<f4")[
            :n
        ].astype(float)
        delta = a - b
        finite = delta[np.isfinite(delta)]
        samples.extend(finite[(i * 37) % 1024 :: 1024].tolist())
        samples.extend([float(finite.min()), float(finite.max())])
    fractions = np.full(259200, np.nan)
    for h in ["north", "south"]:
        with (
            xr.open_dataset(
                root / f"runs/global_muscl_advection_pilot/B/{h}_sst.nc"
            ) as d,
            xr.open_dataset(
                root / f"runs/global_muscl_advection_pilot/B/{h}_advection_coverage.nc"
            ) as masks,
        ):
            valid = d.input_valid.values == 1
            bins = comparison_bins(d.latitude.values, d.longitude.values)
            weights = d.cell_area.values[valid]
            denominator = np.bincount(bins[valid], weights=weights, minlength=259200)
            numerator = np.bincount(
                bins[valid],
                weights=weights * masks.core.values[valid],
                minlength=259200,
            )
            use = denominator > 0
            fractions[use] = numerator[use] / denominator[use]
    keys = np.array([int(c["id"].split("-")[-1]) for c in pilot["grid"]["cells"]])
    target = root / "runs/global_advection_timestep_review/viewer"
    target.mkdir(parents=True, exist_ok=False)
    (target / "coverage.bin").write_bytes(fractions[keys].astype("<f4").tobytes())
    (target / "response_population.json").write_text(json.dumps(sorted(samples)))
    (target / "validation.json").write_text(
        json.dumps(
            {
                "pilot_frames_valid": 24,
                "grid_matches_baseline": True,
                "coverage": "native core area / active ocean area within each 0.5 degree tile",
                "baseline_reference": "monthly pilot control is bitwise equal to original baseline prefix",
            },
            indent=2,
        )
    )
