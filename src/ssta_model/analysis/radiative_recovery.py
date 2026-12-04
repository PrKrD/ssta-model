"""Recover only missing common-footprint summaries after an empty-mask failure.

No regressions, pressure EOF fits, coefficient writes or dynamical integrations.
"""

import resource
from contextlib import ExitStack
from pathlib import Path
from time import perf_counter

import numpy as np
import xarray as xr
from scipy.sparse import load_npz

from ssta_model.analysis.circulation import ekman_pumping
from ssta_model.analysis.forcing_characterization import apply, block_operator
from ssta_model.atmospheric_forcing_characterization import read, save
from ssta_model.data.prepare import checksum
from ssta_model.expanded_annual_forcing import config as annual_config
from ssta_model.expanded_seasonal_forcing import SCALE, snapshot
from ssta_model.historical_transport import verify_records
from ssta_model.physics.ekman_mean_gradient import transport_heating
from ssta_model.radiative_forcing import (
    COMPONENTS,
    DESTINATION,
    SOURCES,
    common_statistics,
    config,
    integration_gate,
)

SOURCE = "src/ssta_model/analysis/radiative_recovery.py"


def recover(root, failed_log):
    started = perf_counter()
    out = root / DESTINATION
    if (out / "offline_complete.json").exists():
        raise FileExistsError("Preserve completed recovery")
    assert "ZeroDivisionError" in failed_log.read_text()
    if (out / "summary_recovery.json").exists():
        interrupted = out / "interrupted_recovery.log"
        assert (
            interrupted.exists()
            and "ValueError: too many values to unpack" in interrupted.read_text()
        )
        assert not (out / "common_forcing_diagnostics.json").exists()
        preserved = read(out / "summary_recovery.json")["preserved_completed_records"]
        verify_records(root, preserved)
        snapshot(root, out / "summary_continuation_sources", [*SOURCES, SOURCE])
    else:
        preserved = {
            str(p.relative_to(root)): checksum(p) for p in out.rglob("*") if p.is_file()
        }
        with (out / "interrupted_summary.log").open("x") as f:
            f.write(failed_log.read_text())
        save(
            out / "summary_recovery.json",
            {
                "reason": "Empty Antarctic edge/Black Sea common masks; empty selections now remain cells=0",
                "preserved_completed_records": preserved,
                "new_regressions": 0,
                "method": "Recover only missing source diagnostics from saved coefficients; preserve completed native coefficients, held-out metrics, covariance and checks",
                "stopped_pass_log_lifetime_seconds": failed_log.stat().st_mtime
                - failed_log.stat().st_birthtime,
            },
        )
        snapshot(root, out / "summary_recovery_sources", [*SOURCES, SOURCE])
    cfg, acfg = config(root), annual_config(root)
    other = Path(cfg["inputs"]["globetest"])
    with xr.open_dataset(
        root
        / "runs/scientific_analysis/o02_statistical_evaluation/common_grid_model.nc"
    ) as d:
        cells, area, lat, lon, depth = [
            d[k].values
            for k in ["cell", "active_overlap_area", "latitude", "longitude", "H_m"]
        ]
    weight = load_npz(
        root
        / "runs/scientific_analysis/o01_argo_fixed_layer_observations/model_volume_weights.npz"
    )[cells].tocsr()
    weight = weight.multiply(1 / np.asarray(weight.sum(axis=1))).tocsr()
    common = np.zeros((2, 4, 60, len(cells)))
    extra = {}
    for h, offset in [("north", 0), ("south", 101520)]:
        with ExitStack() as stack:

            def opened(path):
                return stack.enter_context(xr.open_dataset(path, cache=False))

            native = opened(
                root / f"data/processed/cnes_cls22_candidate/supplied_{h}_native.nc"
            )
            geo = opened(
                root / acfg["inputs"]["reference"] / f"{h}_geometry_initial.nc"
            )
            ek = opened(root / acfg["inputs"]["ekman_cache"] / f"{h}_native.nc")
            rad = opened(other / cfg["inputs"]["radiation"])
            raw = opened(other / cfg["inputs"]["surface"])
            basis = opened(root / acfg["inputs"][f"{h}_basis"])
            pc = basis.standardized_pc.values[1:61]
            months = basis.time.values.astype("datetime64[M]").astype(int) % 12
            b2 = opened(
                root / cfg["inputs"]["reference"] / "coefficients" / f"{h}_runtime.nc"
            )
            new = opened(out / "coefficients" / f"{h}_runtime.nc")
            with np.load(root / acfg["inputs"]["preview_cache"] / f"{h}.npz") as c:
                mapping = c["native_mapping"]
            olddir = "northern_hemisphere" if h == "north" else "southern_hemisphere"
            old = {}
            for n in ["turbulent", "eastward_stress", "northward_stress"]:
                p = (
                    other
                    / "backend/diagnostics/mslp_surface_regression"
                    / olddir
                    / "joint"
                    / f"{n}.nc"
                )
                extra[str(p)] = checksum(p)
                old[n] = opened(p)
            active, na = native.active.values.astype(bool), native.area.values
            shape = geo.area.shape
            dep = geo.H.values.ravel()
            wet = np.isfinite(ek.background_temperature.values)
            one = np.ones(active.shape)
            zero = np.zeros_like(one)

            def heat(x, y):
                return transport_heating(
                    *ekman_pumping(
                        x, y, native.latitude.values, native.longitude.values, ocean=wet
                    )[:2],
                    ek.gradient_east.values,
                    ek.gradient_north.values,
                )

            tx, ty = heat(one, zero), heat(zero, one)
            support = active & np.isfinite(tx) & np.isfinite(ty)
            for y0 in range(0, shape[0], 24):
                rows = np.flatnonzero(
                    np.isin(
                        mapping[:, 0] // shape[1], np.arange(y0, min(y0 + 24, shape[0]))
                    )
                )
                ys = slice(rows[0], rows[-1] + 1)
                for x0 in range(0, 1440, 240):
                    xs = slice(x0, x0 + 240)
                    aa = active[ys, xs]
                    ids = np.unique(mapping[ys, xs][aa])
                    if not len(ids):
                        continue
                    op = block_operator(mapping[ys, xs], na[ys, xs], aa, ids)
                    select = {
                        "latitude": native.latitude.isel(latitude=ys),
                        "longitude": native.longitude.isel(longitude=xs),
                    }
                    targets = {}
                    for n in ["shortwave", "longwave"]:
                        full = rad[cfg["forcing"][n]].sel(**select).values.astype(float)
                        climate = np.stack(
                            [full[months == m].mean(0) for m in range(12)]
                        )
                        targets[n] = apply(op, full[1:61] - climate[months[1:61]], aa)
                    values = {}
                    for n, var in [
                        ("latent", "avg_slhtf"),
                        ("sensible", "avg_ishf"),
                        ("eastward_stress", "avg_iews"),
                        ("northward_stress", "avg_inss"),
                    ]:
                        values[n] = (
                            raw[var]
                            .sel(**select)
                            .isel(valid_time=slice(1, 61))
                            .values.astype(float)
                        )
                    for n in ["eastward_stress", "northward_stress"]:
                        climate = old[n].monthly_climatology.sel(**select).values
                        values[n] -= climate[months[1:61]]
                    climate = old["turbulent"].monthly_climatology.sel(**select).values
                    targets["turbulent"] = apply(
                        op,
                        values["latent"] + values["sensible"] - climate[months[1:61]],
                        aa,
                    )
                    targets["ekman"] = apply(
                        op,
                        np.where(
                            support[ys, xs],
                            values["eastward_stress"] * tx[ys, xs]
                            + values["northward_stress"] * ty[ys, xs],
                            0.0,
                        ),
                        aa,
                    )
                    w = weight[:, ids + offset]
                    for j, n in enumerate(COMPONENTS):
                        beta = (b2 if n in ["turbulent", "ekman"] else new)[
                            n
                        ].values.reshape(24, -1)[:, ids]
                        common[0, j] += (w @ (targets[n] * SCALE / dep[ids]).T).T
                        common[1, j] += (w @ ((pc @ beta) * SCALE / dep[ids]).T).T
                print("Recovered source summaries", h, y0, flush=True)
    # Independent target variances match the already-completed V03-A diagnostics.
    original = (
        root
        / "runs/scientific_analysis/v03a_atmospheric_forcing_characterization/verified_analysis/common_footprint_tendency_diagnostics.nc"
    )
    with xr.open_dataset(original) as d:
        for j, n in [(0, "turbulent"), (3, "ekman")]:
            np.testing.assert_allclose(
                np.var(common[0, j], axis=0),
                d[f"{n}_target_local_variance_K2_day2"].values,
                rtol=2e-10,
                atol=2e-16,
            )
    save(out / "summary_recovery_external_inputs.json", extra)
    common_statistics(root, out, common, area, lat, lon, depth)
    metrics = read(out / "regression_metrics.json")
    gate = integration_gate(metrics, [120, 120, 120, 108, 106], True)
    save(out / "offline_gate.json", gate)
    verify_records(root, preserved)
    save(
        out / "offline_complete.json",
        {
            "complete": True,
            "new_regressions_in_recovery": 0,
            "summary_recovery_seconds": perf_counter() - started,
            "recovery_peak_RSS_bytes": resource.getrusage(
                resource.RUSAGE_SELF
            ).ru_maxrss,
            "interrupted_pass_log_interval_seconds": failed_log.stat().st_mtime
            - failed_log.stat().st_birthtime,
            "original_exact_runtime_and_peak_unavailable": True,
            "apparent_bytes": sum(
                p.stat().st_size for p in out.rglob("*") if p.is_file()
            ),
            "integration_started": False,
            "V03A_common_target_variance_crosscheck_passed": True,
        },
    )
    return gate
