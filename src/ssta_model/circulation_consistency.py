"""V01-F orchestration over immutable V01-E arrays; no temperature trajectories."""

import json
import subprocess
import tomllib
from pathlib import Path

import numpy as np
import xarray as xr

from ssta_model.analysis.circulation_consistency import (
    DAY,
    TERMS,
    aggregate_terms,
    arrays,
    boundary_transitions,
    coast_fields,
    coastline_distance,
    decomposition_statistics,
    exact_native,
    graph_audit,
    numerical_fields,
    safe_interior,
    short_timescales,
    write_maps,
)
from ssta_model.analysis.modern_circulation import domains, weighted_stats
from ssta_model.analysis.transport_tendencies import write_csv
from ssta_model.boundary_consistency import code_records, write_json
from ssta_model.data.prepare import checksum
from ssta_model.historical_transport import load_context, verify_records
from ssta_model.modern_circulation import verify as verify_v01e

CONFIG = "configs/v01f_circulation_consistency.toml"


def paths(root):
    root = Path(root)
    cfg = tomllib.loads((root / CONFIG).read_text())
    return cfg, root / cfg["candidate_directory"], root / cfg["assessment_directory"]


def prepare(root):
    root = Path(root)
    cfg, candidate, out = paths(root)
    if out.exists():
        raise FileExistsError("V01-F evidence exists; never overwrite")
    prior = verify_v01e(root)
    before = json.loads(
        (root / cfg["reference_directory"] / "preservation_before.json").read_text()
    )
    for folder in [root / cfg["reference_directory"], candidate]:
        before.update(
            {
                str(p.relative_to(root)): checksum(p)
                for p in folder.rglob("*")
                if p.is_file()
            }
        )
    # Include existing tracked source/config/documentation as well as scientific
    # evidence; all V01-F work is new files, not edits to these protected paths.
    for name in subprocess.check_output(
        ["git", "ls-files"], cwd=root, text=True
    ).splitlines():
        before[name] = checksum(root / name)
    out.mkdir(parents=True, exist_ok=False)
    write_json(out / "preservation_before.json", before)
    write_json(
        out / "definition.json",
        {
            "configuration": cfg,
            "configuration_sha256": checksum(root / CONFIG),
            "base_commit": subprocess.check_output(
                ["git", "rev-parse", "HEAD"], cwd=root, text=True
            ).strip(),
            "code_sha256": code_records(root),
            "reference_verification": prior,
            "source_data_assessment": "Existing fixed-H source/current candidates only; no new temperature trajectory or production change",
        },
    )
    return {"preserved_files": len(before)}


def regions(data, coast_distance):
    masks = domains(data["latitude"], data["longitude"])
    yy, xx = np.meshgrid(
        data["latitude"], (data["longitude"] + 180) % 360 - 180, indexing="ij"
    )
    masks["Canadian Arctic"] = (yy >= 65) & (yy <= 85) & (xx >= -115) & (xx <= -60)
    masks["Antarctic coastal"] = (yy <= -65) & (coast_distance < 100)
    return masks


def extreme_windows(root, candidate, out, native_fields, coarse_fields):
    """Exact saved indices and bounded source/target neighbourhoods."""
    cfg, _, _ = paths(root)
    folder = out / "extremes"
    folder.mkdir(exist_ok=False)
    locations = [
        ("native_canadian", "native", "north", 78.0, 269.5),
        ("E3_canadian", "E3", "north", 78.125, 269.625),
        ("gulf_stream", "E1", "north", 36.125, 286.125),
        ("antarctic_coast", "native", "south", -76.25, 307.5),
    ]
    face_rows = []
    location_rows = []
    with (
        xr.open_dataset(root / "data/raw/mdt_cnes_cls22_global.nc") as raw,
        xr.open_dataset(candidate / "source_derivation_and_availability.nc") as rec,
    ):
        for label, kind, h, lat, lon in locations:
            routefile = (
                "supplied_" + h + "_native.nc"
                if kind == "native"
                else kind + "_" + h + "_coarse.nc"
            )
            with xr.open_dataset(candidate / routefile) as ds:
                data = arrays(ds)
            y = np.flatnonzero(data["latitude"] == lat)
            x = np.flatnonzero((data["longitude"] % 360) == lon)
            assert len(y) == len(x) == 1
            y, x = int(y[0]), int(x[0])
            fields = (
                native_fields["supplied", h]
                if kind == "native"
                else coarse_fields["supplied", h]
            )
            lam = float(data["lambda"][y, x])
            a = float(data["area"][y, x])
            H = float(data["H"][y, x])
            row = {
                "case": label,
                "hemisphere": h,
                "geometry": kind,
                "row": y,
                "column": x,
                "flat_index": int(y * data["active"].shape[1] + x),
                "latitude": lat,
                "longitude": float((lon + 180) % 360 - 180),
                "area_m2": a,
                "H_m": H,
                "lambda_s_1": lam,
                "tau_days": None if lam == 0 else 1 / lam / DAY,
            }
            for term in TERMS + ["total"]:
                row["D_" + term + "_m3_s"] = float(fields["D_" + term][y, x])
            location_rows.append(row)
            nlat = abs(data["latitude"] - lat) <= cfg["extreme_neighbourhood_degrees"]
            nlon = (
                abs((data["longitude"] - lon + 180) % 360 - 180)
                <= cfg["extreme_neighbourhood_degrees"]
            )
            ys, xs = np.flatnonzero(nlat), np.flatnonzero(nlon)
            selected = xr.Dataset(
                {
                    k: (("latitude", "longitude"), v[np.ix_(ys, xs)])
                    for k, v in {**data, **fields}.items()
                    if isinstance(v, np.ndarray) and v.shape == data["active"].shape
                },
                coords={
                    "latitude": data["latitude"][ys],
                    "longitude": data["longitude"][xs],
                },
                attrs={
                    "exact_target_row": y,
                    "exact_target_column": x,
                    "case": label,
                    "kind": kind,
                    "status": "Immutable diagnostic crop, not a candidate input",
                },
            )
            selected.to_netcdf(folder / f"{label}_target.nc")
            rlon = (raw.longitude.values + 180) % 360 - 180
            centre = (lon + 180) % 360 - 180
            sx = np.flatnonzero(
                abs((rlon - centre + 180) % 360 - 180)
                <= cfg["extreme_neighbourhood_degrees"]
            )
            sy = np.flatnonzero(
                abs(raw.latitude.values - lat) <= cfg["extreme_neighbourhood_degrees"]
            )
            patch = (
                raw[["mdt", "u", "v", "err_mdt", "err_u", "err_v"]]
                .isel(time=0, latitude=sy, longitude=sx)
                .load()
            )
            patch["u_reconstructed"] = rec.u_reconstructed.isel(
                latitude=sy, longitude=sx
            ).load()
            patch["v_reconstructed"] = rec.v_reconstructed.isel(
                latitude=sy, longitude=sx
            ).load()
            patch.to_netcdf(folder / f"{label}_source.nc")
            for direction, flux, ny, nx in [
                ("east", data["east"][y, x], y, (x + 1) % data["active"].shape[1]),
                (
                    "west",
                    -data["east"][y, (x - 1) % data["active"].shape[1]],
                    y,
                    (x - 1) % data["active"].shape[1],
                ),
                ("south", data["south"][y, x], y + 1, x),
                ("north", -data["south"][y - 1, x], y - 1, x),
            ]:
                ocean = (
                    (data["ocean"] == 1)
                    if kind == "native"
                    else data["ocean_fraction"] > 0
                )
                own = data["core"][y, x] == 1
                other = data["core"][ny, nx] == 1
                category = (
                    "known zero represented land"
                    if not ocean[ny, nx]
                    else "unknown ocean"
                    if not np.isfinite(flux)
                    else "shared internal"
                    if own and other
                    else "known artificial open"
                    if own != other
                    else "known unapplied native support"
                )
                face_rows.append(
                    {
                        "case": label,
                        "direction": direction,
                        "outward_m3_s": float(flux) if np.isfinite(flux) else None,
                        "neighbour_row": ny,
                        "neighbour_column": nx,
                        "neighbour_H_m": float(data["H"][ny, nx])
                        if np.isfinite(data["H"][ny, nx])
                        else None,
                        "category": category,
                        "neighbour_active": bool(data["active"][ny, nx]),
                        "neighbour_core": bool(other),
                    }
                )
    write_csv(folder / "face_budgets.csv", face_rows)
    write_json(folder / "locations.json", location_rows)


def analyse(root):
    root = Path(root)
    cfg, candidate, out = paths(root)
    work = out / "analysis"
    work.mkdir(exist_ok=False)
    before = json.loads((out / "preservation_before.json").read_text())
    verify_records(root, before)
    context = load_context(root)
    with xr.open_dataset(
        root / "data/processed/mean_circulation_era5_1979_2025.nc"
    ) as c:
        c = c.load()
    native = {}
    coarse = {}
    nd = {}
    cd = {}
    coasts = {}
    checks = {}
    stats = []
    beta = []
    coastal = []
    aggregation = []
    for route in ["reference", "supplied", "reconstructed"]:
        name = {
            "reference": "Reference",
            "supplied": "E1",
            "reconstructed": "Reconstructed",
        }[route]
        for h in ["north", "south"]:
            print("Decomposing", route, h, flush=True)
            with xr.open_dataset(candidate / f"{route}_{h}_native.nc") as ds:
                data = arrays(ds)
            with xr.open_dataset(candidate / f"{name}_{h}_coarse.nc") as ds:
                coarse_data = arrays(ds)
            ids = (
                np.flatnonzero(c.latitude.values >= 20)
                if h == "north"
                else np.flatnonzero(c.latitude.values <= -20)
            )
            fields, check = exact_native(data, c.u_Ek.values[ids], c.v_Ek.values[ids])
            agg, residual = aggregate_terms(data, coarse_data, fields)
            check["maximum_native_child_sum_coarse_residual_m3_s"] = residual
            checks[route + " " + h] = check
            coast = coast_fields(data)
            coastdist = coastline_distance(data)
            safe = safe_interior(
                data,
                cfg["safe_interior_cardinal_rings"],
                cfg["safe_interior_maximum_absolute_latitude"],
            )
            write_maps(
                work / f"{route}_{h}_native_decomposition.nc",
                data,
                {
                    **fields,
                    **coast,
                    "safe_interior": safe,
                    "coast_distance_km": coastdist,
                },
                {
                    "safe_interior": "Four cardinal erosion rings of complete source/active vectors; abs latitude <80 degrees; diagnostic population, not a changed model mask",
                    "land_normal_indicator": "Hypothetical one-sided H*v dot represented land-face normal times length; actual land flux remains exactly zero",
                },
            )
            write_maps(
                work / f"{route}_{h}_coarse_decomposition.nc",
                coarse_data,
                agg,
                {
                    "support": "Complete native-face children AND known coarse outer faces; actual core masks retained separately in V01-E candidates"
                },
            )
            native[route, h] = fields
            coarse[route, h] = agg
            nd[route, h] = data
            cd[route, h] = coarse_data
            coasts[route, h] = coastdist
    for route in ["reference", "supplied", "reconstructed"]:
        for h in ["north", "south"]:
            for geometry, fields, data, ref in [
                ("native", native[route, h], nd[route, h], native["reference", h]),
                ("coarse", coarse[route, h], cd[route, h], coarse["reference", h]),
            ]:
                valid = np.isfinite(fields["S_total"])
                common = valid & np.isfinite(ref["S_total"])
                new = valid & ~np.isfinite(ref["S_total"])
                dist = (
                    coasts[route, h]
                    if geometry == "native"
                    else coastline_distance(data)
                )
                for region, mask in regions(data, dist).items():
                    for pop, use in [
                        ("own", valid),
                        ("common_reference", common),
                        ("newly_supported", new),
                    ]:
                        stat = decomposition_statistics(
                            fields, data["area"], use & mask
                        )
                        stats.append(
                            {
                                "route": route,
                                "hemisphere": h,
                                "geometry": geometry,
                                "region": region,
                                "population": pop,
                                **stat,
                            }
                        )
                        if geometry == "coarse" and (mask & valid & use).any():
                            selected = mask & valid & use
                            aggregation.append(
                                {
                                    "route": route,
                                    "hemisphere": h,
                                    "region": region,
                                    "population": pop,
                                    "native_gross_up_Sv": float(
                                        fields["native_gross_up"][selected].sum() / 1e6
                                    ),
                                    "native_gross_down_Sv": float(
                                        fields["native_gross_down"][selected].sum()
                                        / 1e6
                                    ),
                                    "coarse_net_up_Sv": float(
                                        fields["coarse_net_up"][selected].sum() / 1e6
                                    ),
                                    "coarse_net_down_Sv": float(
                                        fields["coarse_net_down"][selected].sum() / 1e6
                                    ),
                                    "cancelled_each_direction_Sv": float(
                                        fields["cancelled_up_down"][selected].sum()
                                        / 1e6
                                    ),
                                }
                            )
                if geometry == "native":
                    safe = safe_interior(
                        data,
                        cfg["safe_interior_cardinal_rings"],
                        cfg["safe_interior_maximum_absolute_latitude"],
                    )
                    coast = coast_fields(data)
                    for region, mask in regions(data, dist).items():
                        for pop, use in [
                            ("safe_interior", safe),
                            ("land_adjacent", coast["land_orientation_bits"] > 0),
                            ("not_safe", valid & ~safe),
                            ("all", valid),
                        ]:
                            use = use & mask & valid
                            beta.append(
                                {
                                    "route": route,
                                    "hemisphere": h,
                                    "region": region,
                                    "population": pop,
                                    "actual_velocity_divergence_s_1": weighted_stats(
                                        fields["div_velocity"], data["area"], use
                                    ),
                                    "beta_expectation_s_1": weighted_stats(
                                        fields["beta_expectation"], data["area"], use
                                    ),
                                    "residual_s_1": weighted_stats(
                                        fields["beta_residual"], data["area"], use
                                    ),
                                }
                            )
                            coastal.append(
                                {
                                    "route": route,
                                    "hemisphere": h,
                                    "region": region,
                                    "population": pop,
                                    "exchange": decomposition_statistics(
                                        fields, data["area"], use
                                    ),
                                    "blocked_land_normal_indicator_m3_s": weighted_stats(
                                        coast["land_normal_indicator"],
                                        data["area"],
                                        use,
                                    ),
                                    "wet_inflow_Sv": float(
                                        coast["wet_inflow"][use].sum() / 1e6
                                    ),
                                    "wet_outflow_Sv": float(
                                        coast["wet_outflow"][use].sum() / 1e6
                                    ),
                                    "up_Sv": float(
                                        np.maximum(fields["D_total"][use], 0).sum()
                                        / 1e6
                                    ),
                                    "down_Sv": float(
                                        np.maximum(-fields["D_total"][use], 0).sum()
                                        / 1e6
                                    ),
                                }
                            )
    risks = []
    short = []
    graphs = {}
    transitions = []
    for h in ["north", "south"]:
        geometry = context["hemispheres"][h]["geometry"]
        diagonal = 1000 * geometry.matrix.diagonal() / geometry.mass
        diffmap = np.full(geometry.shape, np.nan)
        diffmap.ravel()[geometry.active] = diagonal[geometry.mapping]
        configurations = {}
        for name in ["Reference", "E1", "E3"]:
            with xr.open_dataset(candidate / f"{name}_{h}_coarse.nc") as ds:
                data = arrays(ds)
            configurations[name] = data
            data["connectivity"] = context["hemispheres"][h]["grid"].connectivity
            grid, report = graph_audit(data)
            graphs[name + " " + h] = report
            numerical = numerical_fields(data, grid, diffmap)
            coastdist = coastline_distance(data)
            cases, maps = short_timescales(data, coastdist, cfg["short_timescale_days"])
            short.extend(
                {"configuration": name, "hemisphere": h, **row} for row in cases
            )
            write_maps(
                work / f"{name}_{h}_risk.nc",
                data,
                {**numerical, **maps, "coast_distance_km": coastdist},
                {
                    "stiffness": "Local diagonal estimates, not coupled eigenmodes; CN sign reversal scalar threshold dt*lambda>2; max 3-day B and 1.5-day A stages"
                },
            )
            core = data["core"] == 1
            for region, mask in regions(data, coastdist).items():
                use = core & mask
                if not use.any():
                    continue
                row = {
                    "configuration": name,
                    "hemisphere": h,
                    "region": region,
                    "eligible_area_m2": float(data["area"][use].sum()),
                    "scalar_CN_sign_reversal_cells": int(
                        (use & (numerical["dt_lambda"] > 2)).sum()
                    ),
                    "scalar_CN_sign_reversal_area_m2": float(
                        data["area"][use & (numerical["dt_lambda"] > 2)].sum()
                    ),
                }
                for key, value in numerical.items():
                    row[key] = weighted_stats(value, data["area"], use)
                risks.append(row)
        for oldname, newname in [
            ("Reference", "E1"),
            ("E1", "E3"),
            ("Reference", "E3"),
        ]:
            route = "supplied" if newname != "Reference" else "reference"
            maps, rows = boundary_transitions(
                configurations[oldname], configurations[newname], nd[route, h]
            )
            transitions.extend(
                {"comparison": oldname + "_to_" + newname, "hemisphere": h, **row}
                for row in rows
            )
            ds = xr.Dataset(
                {
                    k: (
                        ("latitude", "longitude")
                        if k.startswith("east")
                        else ("south_row", "longitude"),
                        v,
                    )
                    for k, v in maps.items()
                },
                coords={
                    "latitude": data["latitude"],
                    "longitude": data["longitude"],
                    "south_row": data["latitude"][:-1],
                },
                attrs={
                    "comparison": oldname + "_to_" + newname,
                    "status": "Offline graph transitions only; no activated cells or revised boundaries",
                },
            )
            ds.to_netcdf(work / f"{oldname}_to_{newname}_{h}_transitions.nc")
    extreme_windows(root, candidate, out, native, coarse)
    write_json(work / "identity_checks.json", checks)
    write_json(work / "decomposition_statistics.json", stats)
    write_json(work / "geostrophic_consistency.json", beta)
    write_json(work / "coastal_populations.json", coastal)
    write_json(work / "short_timescales.json", short)
    write_json(work / "numerical_risks.json", risks)
    write_json(work / "graph_audits.json", graphs)
    write_csv(work / "aggregation.csv", aggregation)
    write_csv(work / "boundary_transitions.csv", transitions)
    verify_records(root, before)
    write_json(
        out / "execution.json",
        {
            "code_sha256": code_records(root),
            "preserved_files": len(before),
            "temperature_trajectories": 0,
            "configuration_sha256": checksum(root / CONFIG),
            "remapping_sensitivity": "No alternative introduced: existing saved face/coast and derivative-route diagnostics quantify unresolved geometry effects. A fine-source transport-conservative alternative needs source-scale H/wet apertures not supplied; averaging velocities alone would not establish physical consistency.",
        },
    )
    return {
        "native_decompositions": 6,
        "coarse_decompositions": 6,
        "temperature_trajectories": 0,
    }


def figures(root):
    from ssta_model.analysis.circulation_consistency_figures import (
        remapping_figure,
        run,
    )

    _, candidate, out = paths(root)
    run(candidate, out)
    remapping_figure(out)
    return out / "figures"


def completion(root):
    from ssta_model.analysis.circulation_consistency_supplement import (
        component_extrema,
        finish,
        run,
    )

    _, candidate, out = paths(root)
    run(Path(root), candidate, out, regions)
    finish(Path(root), candidate, out)
    return component_extrema(candidate, out)


def verify(root):
    root = Path(root)
    cfg, candidate, out = paths(root)
    before = json.loads((out / "preservation_before.json").read_text())
    verify_records(root, before)
    assert (
        checksum(root / CONFIG)
        == json.loads((out / "definition.json").read_text())["configuration_sha256"]
    )
    for path in (out / "analysis").glob("*_decomposition.nc"):
        with xr.open_dataset(path) as ds:
            use = np.isfinite(ds.D_total.values)
            total = sum(ds["D_" + term].values for term in TERMS)
            np.testing.assert_allclose(
                total[use], ds.D_total.values[use], rtol=1e-9, atol=1e-7
            )
            assert (
                ds.D_total.dtype == np.dtype("f8")
                and ds.S_total.attrs["units"] == "m s-1"
            )
    from ssta_model.analysis.modern_circulation import complete_children
    from ssta_model.data.preview import block_layout

    for h in ["north", "south"]:
        with (
            xr.open_dataset(candidate / f"supplied_{h}_native.nc") as native,
            xr.open_dataset(candidate / f"E3_{h}_coarse.nc") as coarse,
        ):
            nd, cd = arrays(native), arrays(coarse)
            mapping, _, _, _ = block_layout(nd["latitude"], nd["longitude"], 2)
            cd["mapping"] = mapping
            core = cd["core"] == 1
            assert np.all((cd["area"] * cd["H"])[core] > 0)
            assert np.all(
                complete_children(
                    {**nd, "active": nd["active"] == 1},
                    {**cd, "active": cd["active"] == 1},
                    nd["faces"] == 1,
                )[core]
            )
            assert np.all(cd["known_outer_faces"][core] == 1)
            from ssta_model.physics.masked_advection import WetFaces

            cd["connectivity"] = WetFaces(nd["ocean"], mapping)
            grid, _ = graph_audit(cd)
            np.testing.assert_allclose(
                grid.divergence,
                cd["divergence_m3_s"].ravel()[grid.active],
                rtol=1e-12,
                atol=1e-7,
            )
    for family in range(1, 6):
        assert list((out / "figures").glob(f"{family:02d}_*.png"))
    assert (out / "supplement/component_extrema.csv").is_file()
    assert (out / "supplement/coarse_and_coast/execution.json").is_file()
    if (out / "provenance.json").exists():
        verify_records(
            root, json.loads((out / "provenance.json").read_text())["products"]
        )
    return {
        "preserved_files_unchanged": len(before),
        "temperature_trajectories": 0,
        "decompositions": 12,
        "figure_families": 5,
    }
