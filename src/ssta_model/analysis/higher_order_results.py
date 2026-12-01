"""N02 final bounded control, uncertainty, budgets and efficiency results."""

import csv
import json
from pathlib import Path

from ssta_model.analysis.higher_order_coupling import read
from ssta_model.analysis.numerical_convergence import compare_case
from ssta_model.analysis.transport_tendencies import write_csv
from ssta_model.boundary_consistency import write_json
from ssta_model.data.prepare import checksum
from ssta_model.higher_order_coupling import DESTINATION, N01
from ssta_model.historical_transport import load_context, verify_records


def finish(root):
    root = Path(root)
    out = root / DESTINATION
    dest = out / "diagnostics"
    dest.mkdir(exist_ok=False)
    context = load_context(root)
    policy = json.loads((out / "refined_assessment/policy_selection.json").read_text())[
        "selected_control_policy"
    ]
    scheme, days = policy["scheme"], policy["days"]
    rows = []
    monthly = []
    locations = []
    spatial = []
    for h, item in context["hemispheres"].items():
        ctrl = read(out / "control" / f"control_{scheme}_{h}_1_{days}.nc")
        be_ctrl = read(root / N01 / f"trajectories/control_{h}_1_0.25.nc")
        be_ctrl_half = read(root / N01 / f"trajectories/control_{h}_1_0.5.nc")
        ete = read(out / "control" / f"end_to_end_{scheme}_{h}_1_{days}.nc")
        principal = read(out / "screen" / f"{scheme}_{h}_1_{days}.nc")
        fine_cn = read(out / "higher_reference" / f"c2_{h}_1_0.125.nc")
        cn_quarter = read(out / "refinement" / f"c2_{h}_1_0.25.nc")
        for label, a, b in [
            ("selected_control_minus_N01_BE_quarter_control", ctrl, be_ctrl),
            (
                "selected_control_minus_control_Richardson",
                ctrl,
                2 * be_ctrl - be_ctrl_half,
            ),
            ("selected_end_to_end_minus_frozen_control_main", ete, principal),
            (
                "selected_end_to_end_minus_N01_end_to_end_BE_quarter",
                ete,
                read(root / N01 / f"trajectories/end_to_end_{h}_1_0.25.nc"),
            ),
            ("CN_quarter_minus_CN_eighth", cn_quarter, fine_cn),
            ("selected_main_minus_CN_eighth", principal, fine_cn),
            (
                "CN_one_day_minus_CN_eighth",
                read(out / "screen" / f"c2_{h}_1_1.0.nc"),
                fine_cn,
            ),
            (
                "N01_BE_half_minus_CN_eighth",
                read(root / N01 / f"trajectories/main_{h}_1_0.5.nc"),
                fine_cn,
            ),
            (
                "BE_eighth_minus_CN_eighth",
                read(out / "reference" / f"be_lie_{h}_1_0.125.nc"),
                fine_cn,
            ),
        ]:
            old = len(locations)
            compare_case(
                root, out, item, h, 1, a, b, label, rows, monthly, locations, spatial
            )
            for row in locations[old:]:
                row["obduction_enabled"] = not label.startswith("selected_control")
                if not row["obduction_enabled"]:
                    row["obduction_days"] = None
    write_csv(dest / "control_and_reference.csv", rows)
    write_csv(dest / "control_monthly.csv", monthly)
    write_csv(dest / "control_locations.csv", locations)
    perfs = []
    solves = []
    budgets = []
    stages = []
    for phase in [
        "screen",
        "refinement",
        "reference",
        "higher_reference",
        "control",
        "stiffness",
    ]:
        folder = out / phase
        verify_records(
            folder, json.loads((folder / "provenance.json").read_text())["products"]
        )
        perfs += [json.loads(p.read_text()) for p in folder.glob("*_performance.json")]
        solves += [
            r for p in folder.glob("*_solves.json") for r in json.loads(p.read_text())
        ]
        budgets += [
            r for p in folder.glob("*_budgets.json") for r in json.loads(p.read_text())
        ]
        stages += [
            r for p in folder.glob("*_stages.json") for r in json.loads(p.read_text())
        ]
    timing = json.loads((out / "production_timing/timings.json").read_text())
    production = {
        s: sum(r["wall_seconds"] for r in timing if r["scheme"] == s) / 2
        for s in ["be_lie", scheme]
    }
    texture = list(
        csv.DictReader((out / "screen_assessment/texture_extremes.csv").open())
    )
    unforced = list(csv.DictReader((out / "stiffness/unforced_modes.csv").open()))
    energy_increases = sum(r["energy_increased"] == "True" for r in unforced)
    control_cost = sum(
        p["wall_seconds"] for p in perfs if p["label"].startswith("control_")
    )
    main_cost = policy["wall_seconds_six_global_months"]
    five = main_cost * 10 + control_cost * 30
    costs = {
        "instrumented_main_five_year_seconds": main_cost * 10,
        "instrumented_control_five_year_seconds": control_cost * 30,
        "instrumented_end_to_end_five_year_seconds": five,
        "instrumented_end_to_end_thirty_year_seconds": five * 6,
        "instrumented_end_to_end_seventy_five_year_seconds": five * 15,
        "production_style_early_two_month_global_seconds": production,
        "production_style_speed_ratio_new_over_BE_half": production[scheme]
        / production["be_lie"],
        "interpretation": "Extrapolated from bounded single-thread core timings; no measured long integrations; excludes I/O/preparation, includes short-run setup; production-style ratio uses paired repeats, scalar/stage diagnostics disabled",
    }
    summary = {
        "policy": policy,
        "costs": costs,
        "stored_bounded_trajectories": len(perfs),
        "production_timing_repeats": len(timing),
        "instrumented_implicit_solves_including_stiff_tests": len(solves),
        "failed_trajectories": sum(not p["accepted"] for p in perfs),
        "failed_implicit_solves": sum(r["rejected"] for r in solves),
        "unforced_energy_increase_count": energy_increases,
        "maximum_physical_residual_W_m2": max(
            r["physical_maximum_W_m2"] for r in solves
        ),
        "maximum_monthly_relative_heat_residual": max(
            r["whole_step_relative_budget"] for r in budgets
        ),
        "maximum_stage_relative_heat_residual": max(
            r["relative_budget_residual"] for r in stages
        ),
        "maximum_advection_CFL": max(
            r["advection_max_absolute_face_CFL"] for r in budgets
        ),
        "screen_maximum_neighbor_contrast_ratio_to_BE_quarter": max(
            float(r["contrast_rms_ratio"]) for r in texture
        ),
        "maximum_execution_process_RSS_bytes": max(
            p.get("peak_process_RSS_bytes", p.get("process_peak_rss_bytes", 0))
            for p in perfs
        ),
        "no_default_change": True,
        "reference_status": "Finite CN eighth-day only in demanding early window, CN quarter-day elsewhere; independent BE eighth-day and diagnostic Richardson checks retained; no exact-reference claim",
    }
    write_json(dest / "summary.json", summary)
    write_json(
        dest / "failed_solves.json",
        {
            "solves": [r for r in solves if r["rejected"]],
            "trajectories": [p for p in perfs if not p["accepted"]],
        },
    )
    keys = sorted({k for p in perfs for k in p})
    write_csv(dest / "performance.csv", [{k: p.get(k) for k in keys} for p in perfs])
    from ssta_model.analysis.higher_order_figures import figures

    figures(root, context)
    verify_records(root, json.loads((out / "preservation_before.json").read_text()))
    write_json(
        dest / "provenance.json",
        {
            "code_sha256": {
                str(Path(__file__).resolve().relative_to(root)): checksum(
                    Path(__file__)
                )
            },
            "products": {p.name: checksum(p) for p in dest.iterdir() if p.is_file()},
        },
    )
    print(json.dumps(summary, indent=2), flush=True)
