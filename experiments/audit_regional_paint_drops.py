"""Verify and interpret saved regional evidence; no five-year reintegration."""

import json
from pathlib import Path

from ssta_model.analysis.paint_drop_accuracy import analytical, spatial, timestep
from ssta_model.analysis.paint_drop_audit import audit, figures
from ssta_model.paint_drop import REGIONS

if __name__ == "__main__":
    root = Path(__file__).resolve().parents[1]
    summaries = []
    for region in REGIONS:
        summary = audit(root, region)
        summaries.append(summary)
        print(
            region,
            summary["final"]["peak_K"],
            summary["content_change_attribution"],
            flush=True,
        )
    for region in ["atlantic", "south_atlantic"]:
        timestep(root, region)
        try:
            spatial(root, region)
        except (ValueError, KeyError, AssertionError) as error:
            (
                root / f"runs/paint_drop_audit/{region}/spatial_unresolved.json"
            ).write_text(
                json.dumps(
                    {
                        "status": "No valid native comparison claimed",
                        "error": str(error),
                    }
                )
            )
            print("Spatial comparison unresolved", region, str(error), flush=True)
    analytical(root)
    figures(root, summaries)
    compact = {
        s["region"]: {
            key: s[key]
            for key in [
                "initial_square",
                "selected_parent_footprint_bounds",
                "initial_distance",
                "coverage",
                "final",
                "content_change_attribution",
                "appreciable_contact",
                "maximum_saved_budget_residual",
                "maximum_CFL",
                "source_execution",
            ]
        }
        for s in summaries
    }
    (root / "runs/paint_drop_audit/comparison.json").write_text(
        json.dumps(compact, indent=2, allow_nan=False)
    )
