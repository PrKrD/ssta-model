"""Protected S02 experiments, reading the frozen baseline and verified S01 sources."""

import json
import os
import subprocess
import tomllib
from pathlib import Path

import numpy as np
import xarray as xr

from ssta_model.analysis.transport_tendencies import DESTINATION as S01
from ssta_model.analysis.transport_tendencies import snapshot
from ssta_model.baseline_sst import configuration, verify_baseline
from ssta_model.core.advection_acceleration import load_kernel
from ssta_model.core.preview import advance_month, diffusion_stepper
from ssta_model.data.prepare import checksum
from ssta_model.data.preview import block_faces, cache_identity
from ssta_model.data.preview_cache import load_cached
from ssta_model.data.preview_history import BASELINE_MONTHS, load_history
from ssta_model.paths import cache_root
from ssta_model.physics.masked_advection import MaskedMUSCL
from ssta_model.physics.paired_exchange import paired_exchange
from ssta_model.pinned_experiments import pinned_entries, verify_pinned

ANALYSIS = "runs/scientific_analysis/s02_historical_transport"
CONFIG = "configs/s02_historical_transport.toml"
RHO_CP = 1025.0 * 3990.0


def inventory(root):
    records = {}
    for entry in pinned_entries(root).values():
        # New S02 registrations are only published after successful completion.
        if entry["path"].parent.name.startswith("s02_"):
            continue
        for name, digest in verify_pinned(entry["path"]).items():
            records[str((entry["path"].parent / name).relative_to(root))] = digest
    return records


def verify_records(root, records):
    for name, digest in records.items():
        if checksum(root / name) != digest:
            raise ValueError(f"Protected/input file changed: {name}")


def settings(root, variant):
    config = tomllib.loads((root / CONFIG).read_text())
    sim = config["simulation"]
    if sim != dict(
        initial_month="1979-01",
        first_integrated_month="1979-02",
        last_integrated_month="1984-01",
        states=61,
        max_coupling_days=3.0,
    ):
        raise ValueError("S02 calendar/coupling differs from the approved experiment")
    p = config["experiments"][variant]
    expected = {
        "a": ("historical", "model"),
        "b": ("model", "historical"),
        "c": ("historical", "historical"),
    }
    if (p["advection_source"], p["obduction_source"]) != expected[variant]:
        raise ValueError("S02 process matrix differs")
    return {
        **configuration(root)[1],
        **p,
        "mode": "s02",
        "start_month": sim["initial_month"],
        "end_month": sim["last_integrated_month"],
        "first_integrated_month": sim["first_integrated_month"],
        "states": sim["states"],
        "scientific_storage": "float64",
        "initial_timestamp": "1979-02-01T00:00:00Z",
        "final_timestamp": "1984-02-01T00:00:00Z",
        "boundary": "Original baseline matched-control monthly linear inflow for prognostic advection; S01 endpoint boundary for prescribed transport",
        "prescription": "monthly constant, corresponding ERA5 monthly label; endpoint matched-control boundary",
    }


def load_context(root):
    if os.environ.get("SSTA_DATA_ROOT"):
        raise ValueError(
            "Mixed historical transport context requires checkout-local data"
        )
    root = Path(root)
    baseline = root / "runs/pinned_experiments/baseline_sst"
    verify_baseline(baseline)
    s01 = root / S01
    report = json.loads((s01 / "provenance.json").read_text())
    if checksum(baseline / "integrity.json") != report["baseline_integrity_sha256"]:
        raise ValueError("S01 baseline seal differs")
    verify_records(s01, report["products"])
    verify_records(root, report["sources"])
    # S01 is immutable prescribed input, not a prospective operator cache.
    archive = (
        root
        / "runs/scientific_analysis/v04b_prescribed_subsurface/execution_sources/production"
    )
    verify_records(archive, report["code_sha256"])
    history = load_history(baseline / "preparation")
    cache = cache_root(root) / "preview" / report["cache_identity"]
    manifest = json.loads((cache / "manifest.json").read_text())
    verify_records(cache, manifest["products"])
    kernel, engine = load_kernel(root / "runs/advection_kernel_cache")
    context = {
        "root": root,
        "baseline": baseline,
        "cache": cache,
        "history": history,
        "s01_provenance_sha256": checksum(s01 / "provenance.json"),
        "engine": engine,
        "hemispheres": {},
    }
    for h in ["north", "south"]:
        data, geometry, weights = load_cached(cache, h)
        with xr.open_dataset(
            root / "data/processed/mean_circulation_era5_1979_2025.nc"
        ) as src:
            ids = np.flatnonzero(
                src.latitude.values >= 20
                if h == "north"
                else src.latitude.values <= -20
            )
            data["connectivity"] = block_faces(src.isel(latitude=ids), data)
        with xr.open_dataset(baseline / f"model/{h}.nc") as source:
            baseline_data = source[
                [
                    "sst_anomaly",
                    "control_boundary",
                    "ekman_mean_gradient_forcing",
                    "paired_lambda",
                ]
            ].load()
            for k in ["latitude", "longitude", "H", "area", "core", "active"]:
                np.testing.assert_array_equal(source[k], data[k])
        with xr.open_dataset(s01 / f"{h}_diagnostics.nc") as source:
            original = source[
                [
                    "historical_tendency",
                    "historical_temperature",
                    "interior",
                    "native_index",
                    "paired_lambda",
                ]
            ].load()
            if source.historical_tendency.attrs[
                "units"
            ] != "K s-1" or source.historical_tendency.dtype != np.dtype("f8"):
                raise ValueError("S01 must contain float64 K/s tendencies")
            np.testing.assert_array_equal(source.time, baseline_data.time.values[1:])
            np.testing.assert_array_equal(source.month, BASELINE_MONTHS[1:].astype(str))
        grid = MaskedMUSCL(
            data["area"] * data["H"],
            data["core"],
            data["east"],
            data["south"],
            kernel=kernel,
            connectivity=data["connectivity"],
        )
        exchange = paired_exchange(grid, data["area"], data["H"])
        historical = MaskedMUSCL.legacy(
            data["area"] * data["H"],
            data["core"],
            data["east"],
            data["south"],
            kernel=kernel,
        )
        np.testing.assert_array_equal(grid.active, original.native_index)
        np.testing.assert_array_equal(
            original.paired_lambda, exchange["lambda"].ravel()[grid.active]
        )
        np.testing.assert_array_equal(history[h + "_pcs"][:24], data["pcs"])
        for i in range(60):
            np.testing.assert_array_equal(
                baseline_data.paired_lambda.values[i + 1], exchange["lambda"]
            )
            expected = original.historical_tendency.values[i]
            if not np.isfinite(expected).all():
                raise ValueError("S01 missing prescribed tendency inside valid support")
            field = np.full(grid.shape, np.nan)
            field.ravel()[grid.active] = original.historical_temperature.values[i]
            control = baseline_data.control_boundary.values[i + 1].ravel()
            boundary = 0.5 * (
                control[grid.native_left[grid.open]]
                + control[grid.native_right[grid.open]]
            )
            actual, _ = snapshot(
                historical, field, boundary, original.paired_lambda.values
            )
            np.testing.assert_allclose(actual, expected, rtol=1e-12, atol=1e-18)
        context["hemispheres"][h] = dict(
            data=data,
            geometry=geometry,
            weights=weights,
            baseline=baseline_data,
            original=original,
            grid=grid,
            exchange=exchange,
        )
    return context


def prescribed_month(item, settings, i):
    """i is the integrated-state index, so February is exactly 1, never 0."""
    if not 1 <= i <= 60:
        raise ValueError("No applied tendency at initialization or beyond the record")
    result = {}
    for p, name in enumerate(["advection", "obduction"]):
        if settings[name + "_source"] == "historical":
            value = np.full(item["grid"].shape, np.nan)
            value.ravel()[item["grid"].active] = item[
                "original"
            ].historical_tendency.values[i - 1, p]
            result[name] = value
    return result


def integrate(
    context,
    p,
    h,
    *,
    days=3,
    months=60,
    first=1,
    initial_state=None,
    historical_advection=None,
):
    """Advance a controlled interval; omitted options retain the original path.

    S05 may provide a complete, verified 60-month source in packed core order.
    Bounded warm starts require an explicit state at the preceding interval end.
    """
    item = context["hemispheres"][h]
    data, baseline, grid, exchange = (
        item[k] for k in ["data", "baseline", "grid", "exchange"]
    )
    prognostic_o = p["obduction_source"] == "model"
    alpha = p.get("historical_advection_weight")
    prognostic_a = p["advection_source"] == "model" if alpha is None else alpha < 1
    rate = (
        np.where(exchange["supported"], exchange["lambda"], 0) if prognostic_o else None
    )
    stepper = diffusion_stepper(
        item["geometry"], data, p["gamma_w_m2_k"], p["kappa_m2_s"], rate
    )
    if not 1 <= first <= first + months - 1 <= 60 or months < 1:
        raise ValueError("Integration interval must lie within the original calendar")
    if first != 1 and initial_state is None:
        raise ValueError("A bounded warm start requires an explicit initial state")
    if historical_advection is not None:
        historical_advection = np.asarray(historical_advection)
        if (
            historical_advection.shape != (60, len(grid.active))
            or historical_advection.dtype != np.dtype("f8")
            or not np.isfinite(historical_advection).all()
            or alpha is None
        ):
            raise ValueError("Corrected source must be complete float64 packed K/s")
    state = data["initial"].copy() if initial_state is None else initial_state.copy()
    if state.shape != grid.shape or not np.isfinite(state[data["active"]]).all():
        raise ValueError("Invalid integration initial state")
    if initial_state is None:
        np.testing.assert_array_equal(state, baseline.sst_anomaly.values[0])
    states, budgets = [state.copy()], []
    for i in range(first, first + months):
        source = prescribed_month(item, p, i)
        if alpha is not None:
            if alpha > 0:
                field = np.full(grid.shape, np.nan)
                original = item["original"].historical_tendency.values[i - 1, 0]
                field.ravel()[grid.active] = alpha * (
                    original
                    if historical_advection is None
                    else historical_advection[i - 1]
                )
                source["advection"] = field
            else:
                source.pop("advection", None)
        forcing = np.einsum(
            "k,kij->ij", context["history"][h + "_pcs"][i], data["beta"]
        )
        state, budget = advance_month(
            data,
            stepper,
            grid if prognostic_a else None,
            state,
            forcing,
            BASELINE_MONTHS[i],
            p["gamma_w_m2_k"],
            baseline.control_boundary.values[i - 1],
            baseline.control_boundary.values[i],
            max_days=days,
            ekman_mean_gradient=baseline.ekman_mean_gradient_forcing.values[i],
            paired_exchange=exchange if prognostic_o else None,
            prescribed_transport=source,
            prescribed_support=exchange["supported"],
            historical_advection_weight=alpha,
        )
        duration = float(
            (
                (BASELINE_MONTHS[i] + 1).astype("datetime64[s]")
                - BASELINE_MONTHS[i].astype("datetime64[s]")
            )
            / np.timedelta64(1, "s")
        )
        for name, value in source.items():
            use = exchange["supported"]
            expected = (
                RHO_CP
                * duration
                * np.sum(data["area"][use] * data["H"][use] * value[use])
            )
            scale = max(
                RHO_CP
                * duration
                * np.sum(abs(data["area"][use] * data["H"][use] * value[use])),
                1,
            )
            error = abs(expected - budget[f"prescribed_{name}_J"]) / scale
            if error > 1e-12:
                raise ValueError(
                    "Prescribed integrated source energy differs from volume-time integral"
                )
            budget[f"prescribed_{name}_independent_relative_error"] = float(error)
        budget["month"] = str(BASELINE_MONTHS[i])
        budgets.append(budget)
        states.append(state.copy())
    return np.array(states), budgets


def preflight(context):
    report = {
        "schema": "s02-preflight-v2",
        "masked_advection": {
            h: i["grid"].operator_identity() for h, i in context["hemispheres"].items()
        },
        "hemispheres": {},
        "configuration_sha256": checksum(context["root"] / CONFIG),
        "s01_provenance_sha256": context["s01_provenance_sha256"],
        "integration_code_sha256": {
            name: checksum(context["root"] / name)
            for name in [
                "src/ssta_model/historical_transport.py",
                "src/ssta_model/core/coupling.py",
                "src/ssta_model/core/preview.py",
            ]
        },
    }
    for variant in ["a", "b", "c"]:
        p = settings(context["root"], variant)
        for h, item in context["hemispheres"].items():
            three, budgets = integrate(context, p, h, months=2)
            one, _ = integrate(context, p, h, days=1, months=2)
            use = item["data"]["active"]
            w = item["data"]["area"][use]
            diff = three[-1, use] - one[-1, use]
            rms = float(np.sqrt(np.average(diff * diff, weights=w)))
            signal = float(np.sqrt(np.average(one[-1, use] ** 2, weights=w)))
            report["hemispheres"][variant + "_" + h] = dict(
                coupling_3_minus_1_day_rms_K=rms,
                coupling_maximum_absolute_difference_K=float(abs(diff).max()),
                one_day_state_rms_K=signal,
                range_K=[float(three[:, use].min()), float(three[:, use].max())],
                budgets=budgets,
            )
            print(
                f"Preflight S02-{variant.upper()} {h}: 3−1 day RMS {rms:.6g} K; state RMS {signal:.6g} K",
                flush=True,
            )
    return report


def run(root, *, preflight_only=False):
    root = Path(root)
    output = root / ANALYSIS
    if any(
        (root / f"runs/pinned_experiments/s02_{v}").exists() for v in ["a", "b", "c"]
    ):
        raise FileExistsError(
            "Existing S02 evidence preserved; no automatic overwrite/rerun"
        )
    context = load_context(root)
    if (output / "preflight.json").exists():
        report = json.loads((output / "preflight.json").read_text())
        before = json.loads((output / "preservation_before.json").read_text())
        verify_records(root, before)
        verify_records(root, report["integration_code_sha256"])
        for h, item in context["hemispheres"].items():
            item["grid"].require_compatible(
                {"masked_advection": report.get("masked_advection", {}).get(h)}
            )
        if (
            report["configuration_sha256"] != checksum(root / CONFIG)
            or report["s01_provenance_sha256"] != context["s01_provenance_sha256"]
        ):
            raise ValueError("Preflight inputs/configuration changed")
    else:
        before = inventory(root)
        report = preflight(context)
        output.mkdir(parents=True, exist_ok=True)
        (output / "preflight.json").write_text(
            json.dumps(report, indent=2, allow_nan=False)
        )
        (output / "preservation_before.json").write_text(json.dumps(before, indent=2))
    if preflight_only:
        return report
    for variant in ["a", "b", "c"]:
        p = settings(root, variant)
        folder = root / f"runs/pinned_experiments/s02_{variant}"
        (folder / "model").mkdir(parents=True, exist_ok=False)
        identity = cache_identity(
            {
                "parameters": p,
                "s01": context["s01_provenance_sha256"],
                "code": checksum(Path(__file__)),
                "masked_advection": report["masked_advection"],
            }
        )
        records = {}
        for h, item in context["hemispheres"].items():
            print(f"Integrating S02-{variant.upper()} {h}", flush=True)
            states, budgets = integrate(context, p, h)
            records[h] = budgets
            ds = xr.Dataset(
                {
                    "sst_anomaly": (("time", "latitude", "longitude"), states),
                    **{
                        k: (
                            ("latitude", "longitude"),
                            item["data"][k].astype("i1")
                            if k in ["active", "core"]
                            else item["data"][k],
                        )
                        for k in ["H", "area", "active", "core"]
                    },
                },
                coords={
                    "time": (BASELINE_MONTHS + 1).astype("datetime64[ns]"),
                    "month": ("time", BASELINE_MONTHS.astype(str)),
                    "latitude": item["data"]["latitude"],
                    "longitude": item["data"]["longitude"],
                },
                attrs={
                    "parameters_json": json.dumps(p),
                    "identity": identity,
                    "source_convention": "Monthly-constant ERA5-derived tendency; model states at interval ends",
                },
            )
            ds.sst_anomaly.attrs["units"] = "K"
            ds.to_netcdf(
                folder / f"model/{h}.nc",
                encoding={"sst_anomaly": {"zlib": True, "complevel": 4}},
            )
        provenance = dict(
            identity=identity,
            parameters=p,
            s01_provenance_sha256=context["s01_provenance_sha256"],
            baseline_integrity_sha256=checksum(context["baseline"] / "integrity.json"),
            engine=context["engine"],
            configuration_sha256=checksum(root / CONFIG),
            git_parent=subprocess.check_output(
                ["git", "rev-parse", "HEAD"], cwd=root, text=True
            ).strip(),
            code_sha256={
                str(f.relative_to(root)): checksum(f)
                for f in (root / "src/ssta_model").rglob("*.py")
            },
        )
        (folder / "provenance.json").write_text(json.dumps(provenance, indent=2))
        (folder / "budgets.json").write_text(
            json.dumps(records, indent=2, allow_nan=False)
        )
        (folder / "configuration.json").write_text(json.dumps(p, indent=2))
    verify_records(root, before)
    verify_baseline(context["baseline"])
    (output / "preservation_after.json").write_text(
        json.dumps({"verified_unchanged": len(before)}, indent=2)
    )
    return context
