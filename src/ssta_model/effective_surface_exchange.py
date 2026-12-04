"""V03-H: bounded observational formulation; no ocean integration entry point."""

import ast
import resource
import shutil
import subprocess
import tomllib
from pathlib import Path
from time import perf_counter

import numpy as np
import xarray as xr

from ssta_model.analysis.effective_surface_exchange import (
    averaging_windows,
    closure_fields,
    local_groups,
    paired_metrics,
    pooled_relationship,
)
from ssta_model.analysis.expanded_forcing import InterceptFreeDesign, anomalies
from ssta_model.analysis.historical_transport import REGION_NAMES, region_cells
from ssta_model.argo_observations import write_dataset
from ssta_model.atmospheric_forcing_characterization import read, save
from ssta_model.data.prepare import checksum
from ssta_model.expanded_annual_forcing import config as annual_config
from ssta_model.expanded_seasonal_forcing import SCALE, snapshot
from ssta_model.surface_feedback_diagnosis import observation_operators

CONFIG = "configs/v03h_effective_surface_exchange.toml"
DESTINATION = "runs/scientific_analysis/v03h_effective_surface_exchange"
REPORT = "docs/v03h_effective_surface_exchange.md"
SOURCES = [
    CONFIG,
    "src/ssta_model/effective_surface_exchange.py",
    "src/ssta_model/analysis/effective_surface_exchange.py",
    "tests/test_effective_surface_exchange.py",
    "experiments/assess_v03h_surface_exchange.py",
]
PREVIOUS = "runs/scientific_analysis/v03g_surface_feedback"


def config(root):
    return tomllib.loads((root / CONFIG).read_text())


def masks_for(lat, lon, depth):
    return {n: region_cells(lat, lon, n) for n in REGION_NAMES} | {
        "H_lt50": depth < 50,
        "H_50_150": (depth >= 50) & (depth < 150),
        "H_ge150": depth >= 150,
    }


def prepare(root, prior_log):
    out = root / DESTINATION
    if out.exists():
        raise FileExistsError("Preserve existing V03-H products/attempts")
    assert ast.literal_eval(prior_log.read_text())["verified"]
    cfg = config(root)
    other = Path(cfg["inputs"]["globetest"])
    paths = [other / cfg["inputs"][n] for n in ["sst", "surface"]]
    with xr.open_dataset(paths[0]) as s, xr.open_dataset(paths[1]) as q:
        np.testing.assert_array_equal(
            s.valid_time.values.astype("datetime64[M]"),
            q.valid_time.values.astype("datetime64[M]"),
        )
        assert s.sst.attrs["units"] == "K" and s.sst.attrs["GRIB_paramId"] == 34
        for n, p in [("avg_slhtf", 235034), ("avg_ishf", 235033)]:
            assert q[n].attrs["units"] == "W m**-2" and q[n].attrs["GRIB_paramId"] == p
    before = read(root / PREVIOUS / "preservation_before.json") | read(
        root / PREVIOUS / "integrity.json"
    )
    before.update(
        {
            str(p.relative_to(root)): checksum(p)
            for p in (root / PREVIOUS).rglob("*")
            if p.is_file() and p.name != ".DS_Store"
        }
    )
    assert (
        cfg["physics"]["gamma"]
        == tomllib.loads((root / "configs/surface_damping.toml").read_text())[
            "surface_damping"
        ]["gamma_w_m2_k"]
    )
    out.mkdir()
    save(out / "preservation_before.json", before)
    save(out / "external_inputs.json", {str(p): checksum(p) for p in paths})
    save(
        out / "preflight.json",
        {
            "configuration": cfg,
            "comparative_criteria_before_processing": cfg["decision"]["criteria"],
            "prior_verification": ast.literal_eval(prior_log.read_text()),
            "runtime_estimate_seconds": [90, 300],
            "peak_memory_estimate_bytes": 1800000000,
            "output_budget_bytes": cfg["output"]["maximum_incremental_bytes"],
            "free_bytes": shutil.disk_usage(root).free,
            "base_commit": subprocess.check_output(
                ["git", "rev-parse", "HEAD"], cwd=root, text=True
            ).strip(),
            "sibling_head": subprocess.check_output(
                ["git", "rev-parse", "HEAD"], cwd=other, text=True
            ).strip(),
            "sibling_status": subprocess.check_output(
                ["git", "status", "--short"], cwd=other, text=True
            ),
            "sibling_ignore_sha256": checksum(other / ".gitignore"),
            "atmospheric_basis_qualification": "Existing full1979–2026 annual24 basis includes held-out atmospheric dates. Only the new observational climates, regressions and pooled relationships are training-only; not independent validation of the full EOF pipeline.",
        },
    )
    assert shutil.disk_usage(root).free > cfg["output"]["maximum_incremental_bytes"] * 2
    snapshot(root, out / "execution_sources", SOURCES)
    return {"prepared": True, "preserved_records": len(before)}


def load_paired(root):
    cfg = config(root)
    with xr.open_dataset(root / cfg["inputs"]["observations"]) as d:
        joint = d.joint_support.values == 1
        cells = np.flatnonzero(joint)
        months = d.time.values.astype("datetime64[M]")
        np.testing.assert_array_equal(
            months, np.datetime64("2004-01", "M") + np.arange(180)
        )
        t = d.theta_candidate.values[:, joint]
        area = d.active_overlap_area.values[joint]
        volume = d.effective_layer_volume.values[joint]
        depth = d.H_effective.values[joint]
        yy, xx = np.meshgrid(d.latitude.values, d.longitude.values, indexing="ij")
        lat, lon = yy.ravel()[cells], xx.ravel()[cells]
    np.testing.assert_allclose(volume / area, depth, rtol=2e-13, atol=1e-10)
    other = Path(cfg["inputs"]["globetest"])
    values = np.empty((3, 180, len(cells)))
    with (
        xr.open_dataset(other / cfg["inputs"]["sst"]) as s,
        xr.open_dataset(other / cfg["inputs"]["surface"]) as q,
    ):
        from ssta_model.analysis.variability import calendar_window

        index = calendar_window(
            s.valid_time.values.astype("datetime64[M]"), "2004-01", 180
        )
        op, totals = observation_operators(root, s, cells)
        np.testing.assert_allclose(totals[0], area, rtol=2e-13, atol=1e-5)
        np.testing.assert_allclose(totals[1], volume, rtol=2e-13, atol=1e-3)
        for start in range(0, 180, cfg["analysis"]["time_chunk"]):
            ii = index[start : start + cfg["analysis"]["time_chunk"]]
            temp = (
                s.sst.isel(valid_time=ii).values.reshape(len(ii), -1).astype(float)
                - 273.15
            )
            heat = (
                q.avg_slhtf.isel(valid_time=ii).values.astype(float)
                + q.avg_ishf.isel(valid_time=ii).values.astype(float)
            ).reshape(len(ii), -1)
            for field in [temp, heat]:
                complete = np.asarray(op[0] @ np.isfinite(field).T).T
                assert np.all(complete > 1 - 1e-12), (
                    "Incomplete original paired support: diagnose, do not silently change mask"
                )
            values[0, start : start + len(ii)] = (
                op[0] @ np.where(np.isfinite(temp), temp, 0).T
            ).T
            values[1, start : start + len(ii)] = (
                op[1] @ np.where(np.isfinite(temp), temp, 0).T
            ).T
            values[2, start : start + len(ii)] = (
                op[0] @ np.where(np.isfinite(heat), heat, 0).T
            ).T
            print("V03-H original paired months", start + len(ii), flush=True)
    # Flux numerator is overlap area, not volume-weighted temperature aggregation.
    np.testing.assert_allclose(
        values[2] * SCALE / depth,
        values[2]
        * area[None]
        * 86400
        / (cfg["physics"]["rho"] * cfg["physics"]["cp"] * volume[None]),
        rtol=2e-13,
        atol=1e-16,
    )
    acfg = annual_config(root)
    pcs = {}
    for h in ["north", "south"]:
        with xr.open_dataset(root / acfg["inputs"][f"{h}_basis"]) as d:
            ii = np.flatnonzero(np.isin(d.time.values.astype("datetime64[M]"), months))
            np.testing.assert_array_equal(
                d.time.values[ii].astype("datetime64[M]"), months
            )
            pcs[h] = d.standardized_pc.values[ii]
            assert pcs[h].shape == (180, 24)
    return dict(
        s=values[0],
        sv=values[1],
        q=values[2],
        t=t,
        area=area,
        volume=volume,
        depth=depth,
        lat=lat,
        lon=lon,
        cells=cells,
        months=months,
        pc=pcs,
    )


def folds(months):
    year = months.astype("datetime64[Y]").astype(int) + 1970
    return [
        (
            np.flatnonzero((year < lo) | (year >= hi)),
            np.flatnonzero((year >= lo) & (year < hi)),
        )
        for lo, hi in [(2004, 2009), (2009, 2014), (2014, 2019)]
    ]


def timescale_assessment(data, gamma):
    result = {}
    masks = masks_for(data["lat"], data["lon"], data["depth"])
    for fold, (train, test) in enumerate(folds(data["months"])):
        target = {
            n: anomalies(data[n], data["months"], train)[0][test]
            for n in ["s", "sv", "t"]
        }
        for comparator in ["s", "sv"]:
            for kind in ["monthly", "seasonal", "annual", "local_winter"]:
                local = {}
                counts = np.zeros(len(data["area"]), int)
                for north in [True, False]:
                    use = (data["lat"] >= 0) == north
                    windows = averaging_windows(data["months"][test], kind, north)
                    ss = np.stack(
                        [target[comparator][w][:, use].mean(0) for w in windows]
                    )
                    tt = np.stack([target["t"][w][:, use].mean(0) for w in windows])
                    r = paired_metrics(ss, tt, gamma)
                    counts[use] = len(windows)
                    for name, v in r.items():
                        if name not in local:
                            local[name] = np.full(len(counts), np.nan)
                        local[name][use] = v
                rows = {}
                for region, use in masks.items():
                    if not use.any():
                        continue
                    a = data["area"][use]
                    row = {
                        "cells": int(use.sum()),
                        "sample_counts": sorted(set(counts[use].tolist())),
                    }
                    for name, v in local.items():
                        finite = np.isfinite(v[use])
                        row[name] = (
                            float(np.average(v[use][finite], weights=a[finite]))
                            if finite.any()
                            else None
                        )
                    row["ratio_of_area_mean_variances"] = (
                        row["SST_variance_K2"] / row["layer_variance_K2"]
                    )
                    row["RMS_difference_K"] = float(np.sqrt(row["difference_MSE_K2"]))
                    row["gamma_difference_RMS_W_m2"] = float(
                        np.sqrt(row["gamma_difference_MSE_W2_m4"])
                    )
                    rows[region] = row
                result[f"{fold} / {comparator} / {kind}"] = rows
    return result


def local_statistics(q, p, use):
    """Population moments under a time-by-cell mask; MSE keeps held-out bias."""
    use = np.broadcast_to(use, q.shape)
    n = use.sum(0)

    def mean(v):
        return np.sum(np.where(use, v, 0), axis=0) / n

    mq, mp = mean(q), mean(p)
    vq, vp = mean((q - mq) ** 2), mean((p - mp) ** 2)
    cov = mean((q - mq) * (p - mp))
    corr = np.divide(
        cov, np.sqrt(vq * vp), out=np.full_like(vq, np.nan), where=vq * vp > 0
    )
    return {
        "mse": mean((p - q) ** 2),
        "bias": mp - mq,
        "target_variance": vq,
        "predicted_variance": vp,
        "zero_MSE": mean(q * q),
        "correlation": corr,
    }


def record_metrics(records, key, q, p, area, masks, group, scale=1.0):
    for season, select in [("all", np.ones_like(q, bool))] + [
        (n, group // 3 == i)
        for i, n in enumerate(["winter", "spring", "summer", "autumn"])
    ]:
        local = local_statistics(q, p, select)
        for region, use in masks.items():
            if not use.any():
                continue
            a = area[use]
            row = {}
            for n, v in local.items():
                power = 0 if n == "correlation" else 1 if n == "bias" else 2
                values = (v * scale**power)[use]
                finite = np.isfinite(values)
                row[n] = (
                    float(np.average(values[finite], weights=a[finite]))
                    if finite.any()
                    else None
                )
            row["mean_absolute_local_bias"] = float(
                np.average(abs((local["bias"] * scale)[use]), weights=a)
            )
            row["variance_retention"] = (
                row["predicted_variance"] / row["target_variance"]
            )
            row["skill_vs_zero"] = 1 - row["mse"] / row["zero_MSE"]
            row["months_per_cell"] = sorted(set(select[:, use].sum(0).tolist()))
            records[f"{key} / {season} / {region}"] = row
    return local_statistics(q, p, np.ones_like(q, bool))


def residual_diagnostics(records, key, e, t, q, pc, lat, area, masks):
    ec = e - e.mean(0)
    std = np.sqrt(np.mean(ec * ec, 0))

    def corr(x):
        xc = x - x.mean(0)
        den = std * np.sqrt(np.mean(xc * xc, 0))
        return np.divide(
            np.mean(ec * xc, 0), den, out=np.full_like(std, np.nan), where=den > 0
        )

    ct, cq = corr(t), corr(q)
    for region, use in masks.items():
        if not use.any():
            continue
        a = area[use]

        def average(x):
            good = np.isfinite(x[use])
            return (
                float(np.average(x[use][good], weights=a[good])) if good.any() else None
            )

        records[f"{key} / {region}"] = {
            "residual_RMS_K": float(
                np.sqrt(np.average(np.mean(e[:, use] ** 2, 0), weights=a))
            ),
            "residual_variance_K2": float(np.average(std[use] ** 2, weights=a)),
            "mean_local_correlation_T": average(ct),
            "mean_local_correlation_Q": average(cq),
        }
    for h in ["north", "south"]:
        use = (lat >= 0) == (h == "north")
        a = area[use]
        x = pc[h] - pc[h].mean(0)
        den = np.sqrt(np.mean(x * x, 0))[:, None] * std[use][None]
        correlations = np.divide(
            x.T @ ec[:, use] / len(e),
            den,
            out=np.full((24, use.sum()), np.nan),
            where=den > 0,
        )
        signed = []
        absolute = []
        for v in correlations:
            good = np.isfinite(v)
            signed.append(float(np.average(v[good], weights=a[good])))
            absolute.append(float(np.average(abs(v[good]), weights=a[good])))
        records[f"{key} / PC_{h}"] = {
            "area_mean_signed_local_correlations": signed,
            "area_mean_absolute_local_correlations": absolute,
            "largest_absolute_area_mean_signed_correlation": float(
                max(abs(np.array(signed)))
            ),
        }


def process(root):
    started = perf_counter()
    out = root / DESTINATION
    cfg = config(root)
    if (out / "timescale_correspondence.json").exists():
        raise FileExistsError("Preserve completed/partial study")
    d = load_paired(root)
    gamma = cfg["physics"]["gamma"]
    save(
        out / "input_checks.json",
        {
            "cells": len(d["cells"]),
            "months": len(d["months"]),
            "area_m2": float(d["area"].sum()),
            "symmetric_complete_support": True,
            "physical_flux_area_to_volume_tendency_verified": True,
            "no_native_temperature_volume_weights_used_for_flux": True,
        },
    )
    save(out / "timescale_correspondence.json", timescale_assessment(d, gamma))
    print("V03-H fold-safe timescales complete before closure fitting", flush=True)
    groups = local_groups(d["months"], d["lat"], d["depth"])
    masks = masks_for(d["lat"], d["lon"], d["depth"])
    metrics = {}
    residuals = {}
    coefficients = {}
    maps = {}
    signs = {}
    for fold, (train, test) in enumerate(folds(d["months"])):
        fields = {n: anomalies(d[n], d["months"], train)[0] for n in ["s", "t", "q"]}
        pred = {n: np.empty_like(fields[n]) for n in fields}
        condition = {}
        identity = 0.0
        for h in ["north", "south"]:
            use = (d["lat"] >= 0) == (h == "north")
            design = InterceptFreeDesign(d["pc"][h], d["months"], train, 24, False)
            beta = {n: design.fit(fields[n][:, use]) for n in fields}
            for n, b in beta.items():
                pred[n][:, use] = design.predict(b)
            direct = design.fit(fields["q"][:, use] + gamma * fields["s"][:, use])
            identity = max(
                identity, float(abs(direct - beta["q"] - gamma * beta["s"]).max())
            )
            condition[h] = design.diagnostics
        assert identity < 1e-10
        rs, rt = fields["s"] - pred["s"], fields["t"] - pred["t"]
        b, bc = pooled_relationship(rs, rt, d["area"], train)
        c, cc = pooled_relationship(rs, rt, d["area"], train, groups)
        assert np.isfinite(b).all() and np.isfinite(c).all(), (
            "Unsupported pooled coefficient: diagnose, do not fill"
        )
        temperatures, exchange = closure_fields(
            fields["s"],
            fields["t"],
            pred["q"],
            pred["s"],
            pred["t"],
            gamma,
            b[0],
            c,
            groups,
        )
        for name, value in temperatures.items():
            local = record_metrics(
                metrics,
                f"{fold} / SST / {name} / K",
                fields["s"][test],
                value[test],
                d["area"],
                masks,
                groups[test],
            )
            for n in ["mse", "bias"]:
                maps.setdefault(f"SST_{name}_{n}", []).append(local[n])
            for sample, ii in [("training", train), ("heldout", test)]:
                residual_diagnostics(
                    residuals,
                    f"{fold} / {name} / {sample}",
                    fields["s"][ii] - value[ii],
                    fields["t"][ii],
                    fields["q"][ii],
                    {h: x[ii] for h, x in d["pc"].items()},
                    d["lat"],
                    d["area"],
                    masks,
                )
        for name, value in exchange.items():
            local = record_metrics(
                metrics,
                f"{fold} / Q / {name} / flux",
                fields["q"][test],
                value[test],
                d["area"],
                masks,
                groups[test],
            )
            record_metrics(
                metrics,
                f"{fold} / Q / {name} / tendency",
                fields["q"][test],
                value[test],
                d["area"],
                masks,
                groups[test],
                SCALE / d["depth"],
            )
            for n in ["mse", "bias"]:
                maps.setdefault(f"Q_{name}_{n}", []).append(local[n])
        zero = np.zeros((1, len(d["area"])))
        nonzero = np.ones_like(zero)
        _, response = closure_fields(
            zero, nonzero, zero, zero, zero, gamma, b[0], c, groups[:1]
        )
        _, zresponse = closure_fields(
            zero, zero, zero, zero, zero, gamma, b[0], c, groups[:1]
        )
        for value in zresponse.values():
            np.testing.assert_array_equal(value, zero)
        np.testing.assert_allclose(
            response["B_constant"], -gamma * b[0] * nonzero, rtol=0, atol=0
        )
        np.testing.assert_allclose(
            response["C_season_H"], -gamma * c[groups[:1]] * nonzero, rtol=0, atol=0
        )
        _, negative_response = closure_fields(
            zero, -nonzero, zero, zero, zero, gamma, b[0], c, groups[:1]
        )
        for name in ["B_constant", "C_season_H"]:
            np.testing.assert_array_equal(negative_response[name], -response[name])
        signs[str(fold)] = {
            "B_a": float(b[0]),
            "C_a": c,
            "B_feedback_Q_for_zero_PC_T_plus1": -gamma * float(b[0]),
            "C_feedback_Q_for_zero_PC_T_plus1": -gamma * c,
            "B_positive_damping": bool(b[0] > 0),
            "C_positive_damping_groups": int((c > 0).sum()),
            "zero_PC_zero_T_exact_exchange": True,
        }
        coefficients[str(fold)] = {
            "training_months": len(train),
            "heldout_months": len(test),
            "B": bc,
            "C": cc,
            "predictor_conditioning": condition,
            "maximum_adjusted_coefficient_identity_error": identity,
            "full_pressure_basis_fixed_including_heldout_atmospheric_dates": True,
        }
        print("V03-H held-out closure block", fold, "complete", flush=True)
    save(out / "heldout_metrics.json", metrics)
    save(out / "pooled_coefficients.json", coefficients)
    save(out / "unresolved_residuals.json", residuals)
    save(out / "zero_PC_sign_checks.json", signs)
    write_dataset(
        xr.Dataset(
            {n: (("fold", "cell"), np.stack(v)) for n, v in maps.items()},
            coords={
                "fold": np.arange(3),
                "cell": d["cells"],
                "latitude": ("cell", d["lat"]),
                "longitude": ("cell", d["lon"]),
                "H_m": ("cell", d["depth"]),
            },
            attrs={
                "SST_units": "MSE K2; signed prediction-minus-observation bias K",
                "Q_units": "MSE W2/m4; signed prediction-minus-observation bias W/m2",
                "conditioning": "Observed held-out layer T; not forecasting or prognostic validation",
                "gamma": gamma,
            },
        ),
        out / "heldout_error_maps.nc",
    )
    save(
        out / "analysis_complete.json",
        {
            "complete": True,
            "seconds": perf_counter() - started,
            "peak_RSS_bytes": resource.getrusage(resource.RUSAGE_SELF).ru_maxrss,
            "new_integrations": 0,
            "apparent_bytes": sum(
                p.stat().st_size for p in out.rglob("*") if p.is_file()
            ),
        },
    )
    return {"offline_complete": True, "new_integrations": 0}
