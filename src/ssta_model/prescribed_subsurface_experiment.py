"""V04-B: one prescribed-source sensitivity and contemporaneous reference."""

import os
import resource
from time import perf_counter

import numpy as np
import xarray as xr

from ssta_model import b_case
from ssta_model.analysis import variability as stat
from ssta_model.analysis.prescribed_subsurface import incoming_allocation, map_incoming
from ssta_model.analysis.recovered_baseline import case_summary
from ssta_model.analysis.subsurface_anomaly import brackets, extract_samples
from ssta_model.argo_observations import write_dataset
from ssta_model.argo_potential_temperature import CONVENTION, SOURCE_S, SOURCE_T
from ssta_model.artifact_retirement import bounded_path
from ssta_model.atmospheric_forcing_characterization import read, save
from ssta_model.boundary_consistency import code_records
from ssta_model.data.argo_fixed_layer import (
    monthly_coordinates,
    normalise_source,
    pressure_depth,
)
from ssta_model.data.argo_thermodynamics import (
    aligned_historical_sources,
    potential_temperature,
)
from ssta_model.data.prepare import checksum
from ssta_model.expanded_annual_forcing import AnnualForcing, setup
from ssta_model.expanded_annual_forcing import config as annual_config
from ssta_model.expanded_seasonal_forcing import snapshot
from ssta_model.fixed_layer_baseline import MonthlyRunner, geometry_identity
from ssta_model.monthly_audit import SOURCE_NAME as SOURCE_NAME
from ssta_model.subsurface_anomaly_diagnosis import DESTINATION as PRIOR
from ssta_model.subsurface_anomaly_diagnosis import O01, geometry
from ssta_model.zero_initialized_policy import comparison

CONFIG = b_case.CONFIG
DESTINATION = "runs/scientific_analysis/v04b_prescribed_subsurface"
REPORT = "docs/v04b_prescribed_subsurface.md"
MONTHS = b_case.MONTHS
CHANGED = [
    "src/ssta_model/fixed_layer_baseline.py",
    "src/ssta_model/core/higher_order_coupling.py",
]
SOURCES = [
    CONFIG,
    "src/ssta_model/prescribed_subsurface_experiment.py",
    "src/ssta_model/analysis/prescribed_subsurface.py",
    "src/ssta_model/analysis/prescribed_subsurface_response.py",
    "experiments/run_v04b_prescribed_subsurface.py",
    "tests/test_prescribed_subsurface.py",
]


def config(root):
    return b_case.frozen_config(root)


def archive(root, phase):
    snapshot(
        root,
        root / DESTINATION / "execution_sources" / phase,
        list(code_records(root)) + SOURCES,
    )


def prepare(root, prior_log):
    out = root / DESTINATION
    if out.exists():
        raise FileExistsError("Preserve original V04-B evidence/attempts")
    raise RuntimeError(
        "Historical B preparation requires retired evidence; use the frozen revision for provenance only"
    )


def materialize(root):
    out = root / DESTINATION
    if (out / "source_processing_started.json").exists():
        raise FileExistsError("Retain partial/completed source preparation")
    assert (out / "preflight.json").exists()
    started = perf_counter()
    archive(root, "source_preparation")
    save(out / "source_processing_started.json", {"started": True})
    geom, _ = geometry(root)
    with xr.open_dataset(root / O01 / "native_overlap_geometry.nc") as d:
        rows = d.argo_cell.values
        coarse = d.computational_flat_index.values
        area = d.overlap_area.values
        h = d.native_H.values
    total = len(geom["active"])
    up = np.zeros(total)
    for hemi, off in [("north", 0), ("south", 101520)]:
        with xr.open_dataset(
            root / f"data/processed/cnes_cls22_candidate/E3_{hemi}_coarse.nc"
        ) as d:
            up[off : off + 101520] = np.where(
                d.supported.values, d.up_m3_s.values, 0
            ).ravel()
    allocated = incoming_allocation(coarse, area, geom["area"], up)
    volume = geom["area"] * geom["depth"]
    active = geom["active"]
    with (
        xr.open_dataset(root / SOURCE_T, decode_times=False) as rt,
        xr.open_dataset(root / SOURCE_S, decode_times=False) as rs,
    ):
        aligned_historical_sources(rt, rs)
        t = normalise_source(rt)
        s = rs.assign_coords(
            LONGITUDE=(rs.LONGITUDE.values.astype(float) + 180) % 360 - 180
        ).sortby(["LATITUDE", "LONGITUDE", "PRESSURE"])
        months, times, _ = monthly_coordinates(rt.TIME)
        selected = stat.calendar_window(months, "2008-02", 60)
        p = t.PRESSURE.values
        z = pressure_depth(p, t.LATITUDE.values)
        parts = [
            brackets(z[:, (rows // 360)[k : k + 50000]], h[k : k + 50000])
            for k in range(0, len(rows), 50000)
        ]
        lo, hi, f, below, valid = [
            np.concatenate([v[k] for v in parts]) for k in range(5)
        ]
        # Primary adjacent bracket only; no below-base production sensitivity.
        keys = np.stack([lo, hi]) * 52200 + rows
        unique, inverse = np.unique(keys, return_inverse=True)
        index = inverse.reshape(keys.shape)
        level, cell = unique // 52200, unique % 52200

        def field(d, name, i=None):
            a = d[name] if i is None else d[name].isel(TIME=i)
            return (
                a.transpose("PRESSURE", "LATITUDE", "LONGITUDE")
                .values.astype(float)
                .reshape(-1)[unique]
            )

        tm, sm = field(t, "ARGO_TEMPERATURE_MEAN"), field(s, "ARGO_SALINITY_MEAN")
        climate = np.zeros((12, len(rows)))
        good_all = valid.copy()
        window = np.full((60, len(rows)), np.nan)
        counts = np.zeros(len(rows), int)
        invalid = 0
        for i in range(180):
            theta, _, good = potential_temperature(
                tm + field(t, "ARGO_TEMPERATURE_ANOMALY", i),
                sm + field(s, "ARGO_SALINITY_ANOMALY", i),
                p[level],
                t.LONGITUDE.values[cell % 360],
                t.LATITUDE.values[cell // 360],
            )
            invalid += int((~good | ~np.isfinite(theta)).sum())
            a, b = theta[index]
            base, _ = extract_samples(a, b, b, f, np.ones_like(valid), valid)
            finite = np.isfinite(base)
            good_all &= finite
            counts += finite
            climate[i % 12] += np.where(finite, base, 0)
            where = np.flatnonzero(selected == i)
            if len(where):
                window[where[0]] = base
            if (i + 1) % 12 == 0:
                print("V04-B base climatology months", i + 1, flush=True)
        climate /= 15
        anomaly = window - climate[(months[selected].astype(int) % 12)]
        anomaly[:, ~good_all] = np.nan
        m, tendency, observed = map_incoming(
            coarse, allocated, anomaly, good_all, volume, active
        )
        fraction = np.divide(observed, up, out=np.full(total, np.nan), where=up > 0)
        assert np.nanmax(fraction) <= 1 + 2e-12
        np.testing.assert_array_equal(m[:, up == 0], 0)
        # Verify original V04-A support without requiring noncommuting operators
        # to reproduce each footprint after coarse aggregation.
        with xr.open_dataset(root / PRIOR / "subsurface_anomalies.nc") as d:
            cells = d.cell.values
            originalB = d.incoming.values
            original = d.base_incoming_anomaly.values[selected] * originalB
            retained = np.isin(rows, cells)
            localrows = np.searchsorted(cells, rows[retained])
            reconstructed = np.stack(
                [
                    np.bincount(
                        localrows,
                        weights=allocated[retained]
                        * np.where(good_all[retained], v[retained], 0),
                        minlength=len(cells),
                    )
                    for v in anomaly
                ]
            )
            positive = originalB > 0
            error = np.max(abs(reconstructed[:, positive] - original[:, positive]))
            scale = max(np.max(abs(original[:, positive])), 1)
            assert error / scale < 2e-12
            original_total = np.sum(original[:, positive], 1)
            direct_total = np.sum(reconstructed, 1)
            np.testing.assert_allclose(
                direct_total, original_total, rtol=2e-12, atol=1e-7
            )
        ds = xr.Dataset(
            coords={"time": times[selected], "computational_cell": np.arange(total)}
        )
        for name, value, unit in [
            ("incoming_anomaly_transport", m, "K m3 s-1"),
            ("prescribed_tendency", tendency, "K s-1"),
        ]:
            ds[name] = (("time", "computational_cell"), value, {"units": unit})
        for name, value, unit in [
            ("observed_incoming", observed, "m3 s-1"),
            ("applied_incoming", up, "m3 s-1"),
            ("coverage_fraction", fraction, "1"),
        ]:
            ds[name] = (
                ("computational_cell",),
                np.where(active, value, np.nan),
                {"units": unit},
            )
        ds["fallback_incoming"] = (
            ("computational_cell",),
            np.where(active, up - observed, np.nan),
            {"units": "m3 s-1"},
        )
        ds.attrs.update(
            source_convention=CONVENTION,
            subsurface_climate="2004-2018 calendar month,15 samples each",
            incoming_allocation="Original coarse B_up uniformly per active area; never extend observed theta over uncovered B",
            temperature_support="Complete valid adjacent brackets throughout180-month reference, fixed in time",
            geometry_reference="V02-R North then South, original area/volume/active masks",
            source_timing=config(root)["physics"]["source_timing"],
        )
        write_dataset(ds, out / "model_grid_subsurface_source.nc")
    save(
        out / "source_verification.json",
        {
            "seconds": perf_counter() - started,
            "peak_rss_bytes": resource.getrusage(resource.RUSAGE_SELF).ru_maxrss,
            "native_contributions": len(rows),
            "valid_full_record_contributions": int(good_all.sum()),
            "required_invalid_conversion_samples": invalid,
            "observed_incoming_m3_s": float(observed.sum()),
            "applied_incoming_m3_s": float(up.sum()),
            "uncovered_incoming_m3_s": float((up - observed).sum()),
            "original_v04a_covered_m3_s": float(originalB.sum()),
            "original_support_max_transport_error_K_m3_s": float(error),
            "original_support_relative_error": float(error / scale),
            "original_support_monthly_incoming_transport_K_m3_s": original_total,
            "model_grid_monthly_incoming_transport_K_m3_s": m.sum(1),
            "mapping_conserves_allocated_heat": True,
            "no_uncovered_transport_renormalization": True,
            "no_new_gross_exchange": True,
        },
    )
    return read(out / "source_verification.json")


def provider(root, h):
    cfg = annual_config(root)
    path = (
        root
        / f"runs/scientific_analysis/v03b2_expanded_annual_forcing/coefficients/{h}_runtime.nc"
    )
    from ssta_model.data.annual24 import load_pair

    basis = root / cfg["inputs"][h + "_basis"]
    pc, turbulent, ekman = load_pair(root, h, cfg["inputs"][h + "_basis"], MONTHS)
    return AnnualForcing(
        pc,
        turbulent,
        ekman,
        {
            "representation": "original_annual24_intercept_free",
            "runtime_sha256": checksum(path),
            "basis_sha256": checksum(basis),
            "historical_months": MONTHS.astype(str).tolist(),
            "no_PC_recentering": True,
        },
    )


DONOR_SHA256 = "8156d7cc93134afabe4cd8a12144b2e09b061c4c41e16f24e3515066a664ed4e"


def donor_values(d, h, shape):
    n = int(np.prod(shape))
    field = d.incoming_anomaly_transport
    bounds = MONTHS[1:].astype("datetime64[s]")
    mid = bounds + ((MONTHS[1:] + 1).astype("datetime64[s]") - bounds) // 2
    if not np.array_equal(d.time.values, mid):
        raise ValueError(
            "Donor calendar must match Feb 2008 through Jan 2013 midpoints"
        )
    if (
        h not in ("north", "south")
        or field.dims != ("time", "computational_cell")
        or field.attrs.get("units") != "K m3 s-1"
        or not np.array_equal(d.computational_cell.values, np.arange(2 * n))
        or d.attrs.get("geometry_reference")
        != "V02-R North then South, original area/volume/active masks"
    ):
        raise ValueError("Donor hemisphere layout or units mismatch")
    off = 0 if h == "north" else n
    values = field.isel(computational_cell=slice(off, off + n)).values.reshape(
        60, *shape
    )
    if not np.isfinite(values).all():
        raise ValueError("Nonfinite donor transport")
    return values


class SubsurfaceSource:
    def __init__(self, root, h, item, enabled):
        self.enabled = enabled
        self.data = item["data"]
        if h not in ("north", "south"):
            raise ValueError("Invalid donor hemisphere")
        path = bounded_path(root, DESTINATION + "/model_grid_subsurface_source.nc")
        self.m = None
        if enabled:
            if checksum(path) != DONOR_SHA256:
                raise ValueError("Unverified donor source fingerprint")
            with xr.open_dataset(path) as d:
                self.m = donor_values(d, h, self.data["active"].shape)
        self.identity = {
            "source_sha256": checksum(path),
            "enabled": enabled,
            "external_prescribed_reservoir": True,
            "uncovered_inflow_zero_anomaly_fallback": True,
        }

    def __call__(self, index):
        if self.enabled and (
            isinstance(index, (bool, np.bool_))
            or not isinstance(index, (int, np.integer))
            or not 1 <= index < len(MONTHS)
        ):
            raise ValueError("Donor interval index must be 1..60")
        active = self.data["active"]
        flux = np.full(active.shape, np.nan)
        flux[active] = (
            1025 * 3990 * self.m[index - 1][active] / self.data["area"][active]
            if self.enabled
            else 0
        )
        return {SOURCE_NAME: flux}


def production(root):
    if not all(
        os.environ.get(k) == "1" for k in ["OPENBLAS_NUM_THREADS", "OMP_NUM_THREADS"]
    ):
        raise RuntimeError("V04-B requires OPENBLAS_NUM_THREADS=OMP_NUM_THREADS=1")
    out = root / DESTINATION
    if (out / "production_started.json").exists():
        raise FileExistsError(
            "Diagnose/preserve previous production; no silent restart"
        )
    if not read(out / "source_verification.json")["mapping_conserves_allocated_heat"]:
        raise ValueError("V04-B source mapping failed allocated heat conservation")
    cfg = config(root)
    if os.environ.get("SSTA_DATA_ROOT"):
        raise ValueError("Historical B setup requires checkout-local inputs")
    forcings = {h: provider(root, h) for h in ("north", "south")}
    context, items = setup(root)
    donors = {h: SubsurfaceSource(root, h, item, True) for h, item in items.items()}
    runners = {}
    states = {}
    checks = {}
    for phase in ["control", "B0", "B1"]:
        for h, item in items.items():
            runners[phase, h] = MonthlyRunner(
                root,
                context,
                item,
                h,
                control=phase == "control",
                days=cfg["numerics"]["coupling_days"],
                b_case=b_case.resolve(
                    root, phase, h, cfg["numerics"]["coupling_days"], "native"
                ),
                configuration_path=CONFIG,
                forcing_provider=forcings[h],
                months=MONTHS,
                prescribed_source_provider=None
                if phase == "control"
                else donors[h]
                if phase == "B1"
                else SubsurfaceSource(root, h, item, False),
            )
            runners[phase, h].effective_case()
            states[phase, h] = np.where(item["data"]["active"], 0.0, np.nan)
    started = perf_counter()
    archive(root, "production")
    save(out / "production_started.json", {"started": True})
    save(
        out / "definition.json",
        {
            "configuration": config(root),
            "initialization": "All three trajectories exactly zero at2008-02-01; continuous60-month runs",
            "geometry_identity": {
                h: geometry_identity(item) for h, item in items.items()
            },
            "source_product_sha256": checksum(out / "model_grid_subsurface_source.nc"),
            "control": "Fresh continuous no-advection/no-obduction control; each completed monthly endpoint pair is supplied identically to B0 and B1",
            "source_reference_periods": config(root)["physics"],
        },
    )
    for h, item in items.items():
        data = item["data"]
        write_dataset(
            xr.Dataset(
                {
                    "temperature_anomaly": (
                        ("latitude", "longitude"),
                        np.where(data["active"], 0.0, np.nan),
                    )
                },
                coords={"latitude": data["latitude"], "longitude": data["longitude"]},
                attrs={
                    "time": "2008-02-01T00:00:00",
                    "units": "K",
                    "meaning": "Shared exact zero initial field for control, B0 and B1; no copied physical geometry",
                },
            ),
            out / f"initial_{h}.nc",
        )
    for index in range(1, 61):
        for h, item in items.items():
            previous = states["control", h]
            folder = out / "control" / h / str(MONTHS[index])
            following = runners["control", h].month(index, previous, None, None, folder)
            case_summary(folder)
            states["control", h] = following
            for phase in ["B0", "B1"]:
                initial = states[phase, h]
                folder = out / phase / h / str(MONTHS[index])
                states[phase, h] = runners[phase, h].month(
                    index,
                    initial,
                    previous,
                    following,
                    folder,
                    completed_states=index in [1, 13],
                )
                case_summary(folder)
                if index in [1, 13]:
                    ref = (
                        out / "numerical_verification" / phase / h / str(MONTHS[index])
                    )
                    r = MonthlyRunner(
                        root,
                        context,
                        item,
                        h,
                        days=cfg["numerics"]["reference_days"],
                        b_case=b_case.resolve(
                            root, phase, h, cfg["numerics"]["reference_days"], "native"
                        ),
                        configuration_path=CONFIG,
                        forcing_provider=forcings[h],
                        months=MONTHS,
                        prescribed_source_provider=donors[h]
                        if phase == "B1"
                        else SubsurfaceSource(root, h, item, False),
                    )
                    r.month(
                        index, initial, previous, following, ref, completed_states=True
                    )
                    case_summary(ref)
                    name = f"half_quarter_{phase}_{h}_{index}"
                    result = comparison(
                        root, item, h, folder, ref, name, destination=DESTINATION
                    )
                    checks[name] = {
                        "passed": result["all_passed"],
                        "failures": result["failures"],
                        "largest": {
                            k: max(v[k] for v in result["rows"])
                            for k in ["rms_K", "p99_K", "maximum_K"]
                        },
                    }
                    save(out / f"numerical_progress_{name}.json", checks[name])
                    # The inherited comparison's legacy energy list remains
                    # backward compatible; retain this added source explicitly.
                    save(
                        out / f"{name}_prescribed_source_J.json",
                        {
                            side: [
                                {
                                    "coupling_index": v["coupling_index"],
                                    "dt_seconds": v["dt_seconds"],
                                    "source_J": v.get(SOURCE_NAME + "_J", 0.0),
                                }
                                for v in read(path / "stages.json")
                                if v["operator"] == "B"
                            ]
                            for side, path in [
                                ("half_day", folder),
                                ("quarter_day", ref),
                            ]
                        },
                    )
                    if not result["all_passed"]:
                        save(
                            out / "acceptance.json",
                            {
                                "accepted": False,
                                "reason": "Original bounded numerical accuracy gate failed. Stop; no solver/tolerance changes or further variants.",
                            },
                        )
                        raise RuntimeError(
                            f"V04-B numerical acceptance failure: {name}"
                        )
            print("V04-B completed", h, index, MONTHS[index], flush=True)
    save(
        out / "numerical_acceptance.json",
        {
            "all_passed": len(checks) == 8
            and all(v["passed"] for v in checks.values()),
            "checks": checks,
            "same_control_inputs": True,
            "reference_states_not_spliced": True,
        },
    )
    save(
        out / "production_runtime.json",
        {
            "complete": True,
            "seconds_including_setup_checks_output": perf_counter() - started,
            "trajectories": ["control", "B0", "B1"],
            "monthly_intervals": 60,
            "states_each": 61,
        },
    )
    save(
        out / "monthly_state_index.json",
        {
            f"{phase}_{h}": [
                {
                    "time": "2008-02-01T00:00:00",
                    "path": str((out / f"initial_{h}.nc").relative_to(root)),
                }
            ]
            + [
                {
                    "time": str((month + 1).astype("datetime64[s]")),
                    "path": str(
                        (out / phase / h / str(month) / "states.nc").relative_to(root)
                    ),
                    "selection": "last completed endpoint",
                }
                for month in MONTHS[1:]
            ]
            for phase in ["control", "B0", "B1"]
            for h in items
        },
    )
    return read(out / "production_runtime.json")
