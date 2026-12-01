"""Independent reference-uncertainty and selected-policy assessment for N02."""

import csv
import json
from pathlib import Path

import numpy as np
import xarray as xr

from ssta_model.analysis.higher_order_coupling import phase_metrics, read
from ssta_model.analysis.numerical_convergence import ENERGIES, compare_case
from ssta_model.analysis.transport_tendencies import write_csv
from ssta_model.boundary_consistency import write_json
from ssta_model.data.prepare import checksum
from ssta_model.higher_order_coupling import DESTINATION, N01, settings


def refined_assessment(root):
    root = Path(root)
    out = root / DESTINATION
    dest = out / "refined_assessment"
    dest.mkdir(exist_ok=False)
    context, _, _, _, _, _ = phase_metrics(root, "refinement", dest)
    rows = []
    monthly = []
    locations = []
    orders = []
    budgets = []
    models = {}
    perfs = []
    informative = []
    for phase in ["screen", "refinement"]:
        for path in (out / phase).glob("*.nc"):
            with xr.open_dataset(path) as ds:
                p = json.loads(ds.attrs["parameters_json"])
                h = ds.attrs["hemisphere"]
                first = int(ds.attrs["first_index"])
                models[p["scheme"], p["max_coupling_days"], h, first] = (
                    ds.sst_anomaly.values
                )
        perfs += [
            json.loads(p.read_text()) for p in (out / phase).glob("*_performance.json")
        ]
    for h in ["north", "south"]:
        for first in [1, 3, 51]:
            for days in [3.0, 1.0, 0.5, 0.25]:
                models["be_lie", days, h, first] = read(
                    root / N01 / f"trajectories/main_{h}_{first}_{days}.nc"
                )
    selection = json.loads((out / "screen_assessment/selection.json").read_text())
    cn = next((s for s in selection["refined_schemes"] if s in ["c2", "c1"]), None)
    if cn is None:
        raise ValueError(
            "No refined second-order reference; report screening limits before expanding"
        )
    for (scheme, days, h, first), a in models.items():
        if scheme == cn and days == 0.25:
            continue
        ref = models[cn, 0.25, h, first]
        label = f"{scheme}_{days}_minus_{cn}_0.25"
        old = len(rows)
        temp = []
        compare_case(
            root,
            out,
            context["hemispheres"][h],
            h,
            first,
            a,
            ref,
            label,
            rows,
            monthly,
            locations,
            temp,
        )
        for v in rows[old:]:
            v.update(scheme=scheme, days=days, reference=f"{cn}_0.25")
        if (scheme, days) in [(cn, 3.0), (cn, 1.0), ("be_lie", 0.5), ("a", 1.0)]:
            informative += temp
        if scheme == "be_lie":
            a_path = root / N01 / f"trajectories/main_{h}_{first}_{days}_budgets.json"
        else:
            a_path = next(
                out / phase / f"{scheme}_{h}_{first}_{days}_budgets.json"
                for phase in ["screen", "refinement"]
                if (out / phase / f"{scheme}_{h}_{first}_{days}_budgets.json").exists()
            )
        aa = json.loads(a_path.read_text())
        bb = json.loads(
            (out / "refinement" / f"{cn}_{h}_{first}_0.25_budgets.json").read_text()
        )
        for i, (ba, bc) in enumerate(zip(aa, bb)):
            for key in ENERGIES:
                budgets.append(
                    dict(
                        scheme=scheme,
                        days=days,
                        hemisphere=h,
                        first=first,
                        month_index=i + 1,
                        process=key,
                        coarse_J=ba[key],
                        reference_J=bc[key],
                        difference_J=ba[key] - bc[key],
                    )
                )
    order_rows = []
    order_monthly = []
    order_locations = []
    order_spatial = []
    for scheme in selection["refined_schemes"]:
        for h in ["north", "south"]:
            for first in [1, 3, 51]:
                for a, b in [(1.0, 0.5), (0.5, 0.25)]:
                    compare_case(
                        root,
                        out,
                        context["hemispheres"][h],
                        h,
                        first,
                        models[scheme, a, h, first],
                        models[scheme, b, h, first],
                        f"{scheme}_{a}_minus_{b}",
                        order_rows,
                        order_monthly,
                        order_locations,
                        order_spatial,
                    )
                for scope in sorted(
                    {
                        v["scope"]
                        for v in order_rows
                        if v["hemisphere"] == h and v["first"] == first
                    }
                ):
                    aa = next(
                        v
                        for v in order_rows
                        if v["hemisphere"] == h
                        and v["first"] == first
                        and v["scope"] == scope
                        and v["comparison"] == f"{scheme}_1.0_minus_0.5"
                    )
                    bb = next(
                        v
                        for v in order_rows
                        if v["hemisphere"] == h
                        and v["first"] == first
                        and v["scope"] == scope
                        and v["comparison"] == f"{scheme}_0.5_minus_0.25"
                    )
                    orders.append(
                        dict(
                            scheme=scheme,
                            hemisphere=h,
                            first=first,
                            scope=scope,
                            rms_order=float(np.log2(aa["rms_K"] / bb["rms_K"])),
                            maximum_order=float(
                                np.log2(aa["maximum_K"] / bb["maximum_K"])
                            ),
                            rms_half_minus_quarter_K=bb["rms_K"],
                            maximum_half_minus_quarter_K=bb["maximum_K"],
                        )
                    )
    references = []
    ref_month = []
    ref_loc = []
    ref_spatial = []
    for h in ["north", "south"]:
        eighth = read(out / "reference" / f"be_lie_{h}_1_0.125.nc")
        quarter = models["be_lie", 0.25, h, 1]
        half = models["be_lie", 0.5, h, 1]
        extra = 2 * quarter - half
        comparisons = [
            ("BE_quarter_minus_eighth", quarter, eighth),
            ("BE_eighth_minus_Richardson", eighth, extra),
            (f"{cn}_quarter_minus_BE_eighth", models[cn, 0.25, h, 1], eighth),
            (f"{cn}_quarter_minus_Richardson", models[cn, 0.25, h, 1], extra),
            ("BE_half_minus_eighth", half, eighth),
        ] + [
            (f"{s}_{d}_minus_BE_eighth", models[s, d, h, 1], eighth)
            for s, d in [(cn, 3.0), (cn, 1.0), ("a", 1.0)]
        ]
        for label, a, b in comparisons:
            compare_case(
                root,
                out,
                context["hemispheres"][h],
                h,
                1,
                a,
                b,
                label,
                references,
                ref_month,
                ref_loc,
                ref_spatial,
            )
        data = context["hemispheres"][h]["data"]
        ds = xr.Dataset(
            {"Richardson_diagnostic": (("time", "latitude", "longitude"), extra)},
            coords={
                "time": (
                    np.arange(
                        np.datetime64("1979-01", "M"), np.datetime64("1979-04", "M")
                    )
                    + 1
                ).astype("datetime64[ns]"),
                "latitude": data["latitude"],
                "longitude": data["longitude"],
            },
            attrs={
                "interpretation": "2*BE_quarter-BE_half; diagnostic only, not a conservation-verified trajectory or exact solution"
            },
        )
        ds.to_netcdf(
            dest / f"{h}_Richardson.nc",
            encoding={"Richardson_diagnostic": {"zlib": True, "complevel": 4}},
        )
    scores = []
    n01perf = list(csv.DictReader((root / N01 / "diagnostics/performance.csv").open()))
    for scheme, days in sorted({(v["scheme"], v["days"]) for v in rows}):
        vals = [v for v in rows if v["scheme"] == scheme and v["days"] == days]
        cost = (
            sum(
                float(v["wall_seconds"])
                for v in n01perf
                if v["label"].startswith("main_") and v["label"].endswith(f"_{days}")
            )
            if scheme == "be_lie"
            else sum(
                v["wall_seconds"]
                for v in perfs
                if v.get("scheme") == scheme and v.get("days") == days
            )
        )
        scores.append(
            {
                "scheme": scheme,
                "days": days,
                "worst_rms_K": max(v["rms_K"] for v in vals),
                "worst_p99_K": max(v["p99_K"] for v in vals),
                "worst_maximum_K": max(v["maximum_K"] for v in vals),
                "wall_seconds_six_global_months": cost,
                "all_scopes_pass": all(
                    v[k] <= settings(root)["acceptance"][k]
                    for v in vals
                    for k in ["rms_K", "p99_K", "maximum_K"]
                ),
            }
        )
    frontier = [
        v
        for v in scores
        if not any(
            o["worst_maximum_K"] <= v["worst_maximum_K"]
            and o["wall_seconds_six_global_months"]
            <= v["wall_seconds_six_global_months"]
            and (
                o["worst_maximum_K"] < v["worst_maximum_K"]
                or o["wall_seconds_six_global_months"]
                < v["wall_seconds_six_global_months"]
            )
            for o in scores
        )
    ]
    eligible = [
        v
        for v in scores
        if v["scheme"] != "be_lie" and v["all_scopes_pass"] and v["days"] in [3.0, 1.0]
    ]
    eligible.sort(key=lambda v: v["wall_seconds_six_global_months"])
    chosen = (
        eligible[0]
        if eligible
        else next(v for v in scores if v["scheme"] == cn and v["days"] == 1.0)
    )
    for name, data_rows in [
        ("higher_order_reference_convergence", rows),
        ("higher_order_reference_locations", locations),
        ("monthly_differences_to_CN", monthly),
        ("budget_differences", budgets),
        ("observed_orders", orders),
        ("successive_differences", order_rows),
        ("reference_uncertainty", references),
    ]:
        write_csv(dest / f"{name}.csv", data_rows)
    for h, item in context["hemispheres"].items():
        fields = [v for v in informative if v[0] == h]
        ds = xr.Dataset(
            {
                "temperature_difference": (
                    ("comparison", "endpoint", "latitude", "longitude"),
                    np.stack([v[3] for v in fields]),
                ),
                "gradient_magnitude_difference": (
                    ("comparison", "endpoint", "latitude", "longitude"),
                    np.stack([v[4] for v in fields]),
                ),
            },
            coords={
                "comparison": [f"{v[1]}_{v[2]}" for v in fields],
                "endpoint": [1, 2],
                "latitude": item["data"]["latitude"],
                "longitude": item["data"]["longitude"],
            },
            attrs={
                "reference": f"Finite {cn} quarter-day, not exact; labels encode first month index"
            },
        )
        ds.temperature_difference.attrs["units"] = "K"
        ds.gradient_magnitude_difference.attrs["units"] = "K m-1"
        ds.to_netcdf(
            dest / f"{h}_spatial_differences.nc",
            encoding={k: {"zlib": True, "complevel": 4} for k in ds.data_vars},
        )
    write_json(
        dest / "policy_selection.json",
        {
            "scores": scores,
            "Pareto_frontier_maximum_error_vs_core_time": frontier,
            "selected_control_policy": chosen,
            "higher_order_reference_scheme": cn,
            "reference_uncertainty": "Quarter-day CN is finite, checked with same-method refinement, independent eighth-day BE and Richardson diagnostic; no exact-reference claim",
        },
    )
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
    print(
        json.dumps({"scores": scores, "selected_control_policy": chosen}, indent=2),
        flush=True,
    )
