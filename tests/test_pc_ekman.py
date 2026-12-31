"""Original-PC selection, Ekman algebra and conservative monthly preview fluxes."""

import numpy as np
import pytest
import xarray as xr
from fastapi.testclient import TestClient

from ssta_model.analysis.circulation import OMEGA, ekman_pumping
from ssta_model.api import create_app
from ssta_model.core.preview import MonthlyInflow
from ssta_model.data.preview import preview_inputs
from ssta_model.data.wind_stress import monthly_faces, sum_faces, validate_fit
from ssta_model.forcing.historical import reconstruct_month
from ssta_model.interactive_preview import parameters
from ssta_model.physics.masked_advection import MaskedMUSCL, supported_geometry


def fit(hemisphere="north", component="eastward"):
    d = xr.Dataset(
        {
            "coefficient": (("mode", "latitude", "longitude"), np.ones((12, 4, 8))),
            "intercept": (("latitude", "longitude"), np.zeros((4, 8))),
        },
        coords={
            "mode": np.arange(1, 13),
            "latitude": [50.0, 49.75, 49.5, 49.25],
            "longitude": np.arange(8) * 45.0,
        },
    )
    d.attrs.update(
        hemisphere=hemisphere,
        target=component + "_stress",
        method="joint",
        first_month="1979-01",
        last_month="2026-10",
        n_samples=574,
        pilot=0,
        native_resolution_primary=1,
        pc_scaling="original EOF-training sample SD; regression-sample centring only",
    )
    d.coefficient.attrs["units"] = "N m-2 per EOF-training PC SD"
    d.intercept.attrs["units"] = "N m-2"
    return d


def test_source_selection_rejects_wrong_hemisphere_modes_scaling_units_and_period():
    d = fit()
    validate_fit(d, "north", "eastward", d.latitude, d.longitude)
    for key, value in [
        ("hemisphere", "south"),
        ("method", "individual"),
        ("last_month", "2025-12"),
        ("pc_scaling", "new scaling"),
        ("pilot", 1),
    ]:
        bad = d.copy(deep=True)
        bad.attrs[key] = value
        with pytest.raises(ValueError):
            validate_fit(bad, "north", "eastward")
    with pytest.raises(ValueError):
        validate_fit(d.isel(mode=slice(None, None, -1)), "north", "eastward")
    with pytest.raises(ValueError):
        validate_fit(d, "south", "eastward")
    with pytest.raises(ValueError):
        validate_fit(d, "north", "northward")
    bad = d.copy(deep=True)
    bad.coefficient.attrs["units"] = "Pa per new PC"
    with pytest.raises(ValueError):
        validate_fit(bad, "north", "eastward")
    with pytest.raises(ValueError):
        validate_fit(d, "north", "eastward", d.latitude + 1, d.longitude)


def test_stress_is_one_hemisphere_slope_sum_without_intercept_or_climatology():
    beta = np.arange(12.0)[:, None, None] * np.ones((12, 2, 4))
    pc = np.linspace(-1, 1, 12)
    result = reconstruct_month(pc, beta)
    np.testing.assert_allclose(result, (pc * np.arange(12.0)).sum())
    np.testing.assert_array_equal(reconstruct_month(np.zeros(12), beta), 0)
    assert not np.allclose(
        result, reconstruct_month(pc, beta) + reconstruct_month(pc, -2 * beta)
    )
    beta[0, 0, 0] = np.nan
    assert np.isnan(reconstruct_month(np.zeros(12), beta)[0, 0])


def test_ekman_mean_plus_anomaly_algebra_signs_cutoffs_and_stencils():
    lat = np.arange(85.0, -85.1, -5.0)
    lon = np.arange(8) * 45.0
    shape = (len(lat), len(lon))
    tx = np.full(shape, 0.1)
    ty = np.full(shape, 0.2)
    dx = np.full(shape, 0.03)
    dy = np.full(shape, -0.04)
    ocean = np.ones(shape, bool)
    ocean[4, 2] = False
    mx, my, w = ekman_pumping(tx, ty, lat, lon, ocean=ocean)
    ax, ay, aw = ekman_pumping(dx, dy, lat, lon, ocean=ocean)
    xx, yy, ww = ekman_pumping(tx + dx, ty + dy, lat, lon, ocean=ocean)
    np.testing.assert_allclose(xx, mx + ax, rtol=2e-15, atol=1e-14, equal_nan=True)
    np.testing.assert_allclose(yy, my + ay, rtol=2e-15, atol=1e-14, equal_nan=True)
    np.testing.assert_allclose(ww, w + aw, rtol=2e-14, atol=1e-20, equal_nan=True)
    assert mx[0, 0] > 0 and my[0, 0] < 0 and mx[-1, 0] < 0 and my[-1, 0] > 0
    assert np.isnan(mx[lat == 0]).all() and np.isnan(w[4, 2]) and np.isnan(w[4, 1])
    np.testing.assert_allclose(
        mx[1, 0], 0.2 / (1025 * 2 * OMEGA * np.sin(np.deg2rad(lat[1])))
    )
    zero = ekman_pumping(np.zeros(shape), np.zeros(shape), lat, lon, ocean=ocean)
    np.testing.assert_array_equal(xx, np.where(np.isfinite(mx), xx, np.nan))
    assert np.nanmax(abs(zero[2])) == 0


def test_native_face_aggregation_and_zero_anomaly_recover_mean():
    lat = 50 - np.arange(8) * 0.25
    lon = np.arange(1440) * 0.25
    shape = (len(lat), len(lon))
    H = np.broadcast_to(60 + 10 * np.cos(np.deg2rad(lon)), shape).copy()
    active = np.ones(shape, bool)
    area = np.full(shape, 1e8)
    tx = np.full(shape, 0.05)
    ty = np.full(shape, 0.03)
    mx, my, _ = ekman_pumping(tx, ty, lat, lon, ocean=active)
    u = 0.01 + mx / H
    v = 0.005 + my / H
    geom = supported_geometry(lat, area, H, u, v, active, active)
    native = {
        "latitude": lat,
        "longitude": lon,
        "H": H,
        "area": area,
        "active": active,
        "ocean": active,
        "initial": np.ones(shape),
        "following": np.ones(shape),
        "beta": np.zeros((12, *shape)),
        "pc": np.ones(12),
        **geom,
    }
    coarse = preview_inputs(native, 2)
    np.testing.assert_array_equal(
        sum_faces(geom["east"], geom["south"], lat, lon)[0], coarse["east"]
    )
    np.testing.assert_array_equal(
        sum_faces(geom["east"], geom["south"], lat, lon)[1], coarse["south"]
    )
    bx = np.stack([np.full(shape, (k + 1) * 0.0001) for k in range(12)])
    by = bx * -0.3
    east = []
    south = []
    for k in range(12):
        a, b, _ = ekman_pumping(bx[k], by[k], lat, lon, ocean=active)
        g = supported_geometry(lat, area, H, a / H, b / H, active, active)
        ef, sf = sum_faces(g["east"], g["south"], lat, lon)
        east.append(ef)
        south.append(sf)
    prepared = {
        "east_coefficient": np.stack(east),
        "south_coefficient": np.stack(south),
    }
    ef, sf = monthly_faces(prepared, np.zeros(12), coarse["east"], coarse["south"])
    np.testing.assert_array_equal(ef, coarse["east"])
    np.testing.assert_array_equal(sf, coarse["south"])
    pc = np.linspace(-0.5, 1.0, 12)
    a, b, _ = ekman_pumping(
        tx + reconstruct_month(pc, bx),
        ty + reconstruct_month(pc, by),
        lat,
        lon,
        ocean=active,
    )
    total = supported_geometry(
        lat, area, H, 0.01 + a / H, 0.005 + b / H, active, active
    )
    expected = sum_faces(total["east"], total["south"], lat, lon)
    actual = monthly_faces(prepared, pc, coarse["east"], coarse["south"])
    for first, second in zip(expected, actual):
        np.testing.assert_allclose(first, second, rtol=1e-13, atol=1e-9, equal_nan=True)
    np.testing.assert_array_equal(total["core"], geom["core"])


def test_changing_monthly_flow_rebuilds_cfl_and_preserves_uniform_tracer():
    shape = (8, 16)
    core = np.zeros(shape, bool)
    core[2:-2] = True
    volume = np.full(shape, 1e8)
    state = np.ones(shape)
    counts = []
    for strength in [100.0, 500.0]:
        east = np.broadcast_to(
            strength * (1 + 0.5 * np.sin(np.arange(16))), shape
        ).copy()
        grid = MaskedMUSCL.idealized(volume, core, east, np.zeros(shape))
        inflow = MonthlyInflow(grid, state, state)
        new, info = inflow.substep(
            state, None, None, None, 86400, offset=0, month_duration=86400, final=True
        )
        np.testing.assert_allclose(new, state, rtol=0, atol=2e-14, equal_nan=True)
        assert info["advection_max_inward_CFL"] <= 0.25 + 1e-12
        assert info["advection_relative_budget_residual"] < 1e-12
        counts.append(info["advection_substeps"])
    assert counts[1] > counts[0]


def test_api_defaults_and_invalid_process_combinations(tmp_path):
    assert parameters()["ekman_forcing"] == "mean"
    assert parameters(ekman_forcing="pc")["advection"]
    for extra in [
        {"ekman_forcing": "bad"},
        {"ekman_forcing": "pc", "advection": "no"},
        {
            "ekman_forcing": "pc",
            "advection": True,
            "obduction": True,
            "obduction_scheme": "legacy",
        },
    ]:
        with pytest.raises(ValueError):
            parameters(**extra)
    with TestClient(create_app(tmp_path)) as client:
        for body in [
            {"mode": "damping", "gamma_w_m2_k": 16, "ekman_forcing": "mean"},
            {
                "mode": "preview",
                "gamma_w_m2_k": 16,
                "advection": False,
                "ekman_forcing": "bad",
            },
            {"mode": "preview", "gamma_w_m2_k": 16, "ekman_forcing": "unknown"},
        ]:
            assert client.post("/api/run", json=body).status_code == 422


def test_exact_import_verifies_predictor_values_and_preserves_sources(
    tmp_path, monkeypatch
):
    from ssta_model.data.prepare import checksum
    from ssta_model.data.wind_stress import EXTERNAL, import_sources

    root = tmp_path / "current"
    upstream = tmp_path / "old"
    processed = root / "data/processed"
    processed.mkdir(parents=True)
    coordinates = fit().coords
    xr.Dataset(
        coords={
            "latitude": coordinates["latitude"],
            "longitude": coordinates["longitude"],
        }
    ).to_netcdf(processed / "mean_circulation_era5_1979_2025.nc")
    times = np.arange("1979-01", "2026-11", dtype="datetime64[M]").astype(
        "datetime64[ns]"
    )
    random = np.random.default_rng(42).normal(size=(574, 12))
    random -= random.mean(0)
    random /= random.std(0, ddof=1)
    for h, long in [("north", "northern"), ("south", "southern")]:
        pc = xr.Dataset(
            {"standardized_pc": (("time", "mode"), random)},
            coords={"time": times, "mode": np.arange(1, 13)},
            attrs={"scaling": "original EOF-training sample SD; no restandardisation"},
        )
        pc.to_netcdf(processed / f"{h}_pcs.nc")
        target = (
            upstream
            / f"backend/diagnostics/mslp_surface_regression/reports/{h}_pc_diagnostics.nc"
        )
        target.parent.mkdir(parents=True, exist_ok=True)
        pc.to_netcdf(target)
        for c in ["eastward", "northward"]:
            target = (
                upstream
                / f"backend/diagnostics/mslp_surface_regression/{long}_hemisphere/joint/{c}_stress.nc"
            )
            target.parent.mkdir(parents=True, exist_ok=True)
            fit(h, c).to_netcdf(target)
    for name in [
        "backend/MSLP_EOF.md",
        "backend/MSLP_SURFACE_REGRESSION.md",
        "backend/app/mslp_eof.py",
        "backend/app/mslp_surface_regression.py",
    ]:
        p = upstream / name
        p.parent.mkdir(parents=True, exist_ok=True)
        p.write_text("upstream method")
    monkeypatch.setattr(
        "ssta_model.data.wind_stress.subprocess.check_output",
        lambda *args, **kwargs: "upstream-revision\n",
    )
    before = {p: checksum(p) for p in upstream.rglob("*") if p.is_file()}
    result = import_sources(root, upstream)
    assert len(result["sources"]) == 6
    for name, record in result["sources"].items():
        assert checksum(root / EXTERNAL / name) == record["sha256"]
    for p, digest in before.items():
        assert checksum(p) == digest
    # A changed/re-signed predictor cannot be silently accepted on reimport.
    with xr.open_dataset(processed / "north_pcs.nc") as source:
        changed = source.load()
    changed["standardized_pc"] = -changed.standardized_pc
    changed.to_netcdf(processed / "north_pcs.nc", mode="w")
    with pytest.raises(AssertionError):
        import_sources(root, upstream)


def test_reused_advection_control_preserves_float64_boundary_states(
    tmp_path, monkeypatch
):
    import json

    from ssta_model import interactive_preview as module

    folder = tmp_path / "runs/interactive_damping" / ("d" * 32)
    (folder / "model").mkdir(parents=True)
    initial = np.array([[0.125, 0.875]])
    values = np.stack([initial + i * 0.010000001 for i in range(24)])
    values[1] = initial + 0.125
    data = {
        "initial": initial,
        "H": np.full((1, 2), 50.0),
        "area": np.ones((1, 2)),
        "active": np.ones((1, 2), bool),
        "latitude": np.array([40.0]),
        "longitude": np.array([0.0, 0.5]),
        "pcs": np.zeros((24, 12)),
        "beta": np.zeros((12, 1, 2)),
    }
    settings = parameters()
    dataset = xr.Dataset(
        {
            "control": (("time", "latitude", "longitude"), values.astype("f4")),
            "control_boundary": (("time", "latitude", "longitude"), values),
            "H": (("latitude", "longitude"), data["H"]),
            "area": (("latitude", "longitude"), data["area"]),
            "active": (("latitude", "longitude"), data["active"].astype("i1")),
        },
        coords={
            "latitude": data["latitude"],
            "longitude": data["longitude"],
            "month": (
                "time",
                np.arange("1979-01", "1981-01", dtype="datetime64[M]").astype(str),
            ),
        },
        attrs={"parameters_json": json.dumps(settings)},
    )
    dataset.control_boundary.attrs["origin"] = "computed-f64-v2"
    dataset.to_netcdf(folder / "model/north.nc")
    (folder / "summary.json").write_text(
        json.dumps(
            {
                "static_identity": "static",
                "control_identity": "compatible",
                "diagnostics": {"north": {"control": []}},
            }
        )
    )
    monkeypatch.setattr(
        module, "completed_runs", lambda base: [(None, folder, {"mode": "preview"})]
    )
    monkeypatch.setattr(module, "control_identity", lambda *args: "compatible")
    monkeypatch.setattr(module, "verify_result", lambda *args: True)

    def load(path, h):
        assert path == tmp_path / "runs/application_cache/preview/static"
        return data, None, None

    monkeypatch.setattr(module, "load_cached", load)
    monkeypatch.setattr(module, "diffusion_stepper", lambda *args: None)
    monkeypatch.setattr(module, "advance_month", lambda *args: (values[1], {}))
    reused = module.reusable_control(tmp_path, data, settings, "static", "north")
    np.testing.assert_array_equal(np.asarray(reused[0]), values)
    assert np.asarray(reused[0]).dtype == np.dtype("f8")
    assert reused[2]["february_bitwise_match_precision"] == "float64"
    settings["advection"] = False
    np.testing.assert_array_equal(
        module.reusable_control(tmp_path, data, settings, "static", "north")[0], values
    )
    dataset.control_boundary.attrs.clear()
    dataset.to_netcdf(folder / "model/north.nc")
    assert module.reusable_control(tmp_path, data, settings, "static", "north") is None


def test_circulation_cache_identity_and_independent_control_identity(tmp_path):
    from ssta_model.interactive_preview import control_identity, identity

    paths = [
        "core/diffusion.py",
        "core/coupling.py",
        "core/preview.py",
        "core/integration.py",
        "physics/horizontal_diffusion.py",
        "forcing/historical.py",
        "data/preview.py",
        "data/runtime.py",
        "interactive_preview.py",
    ]
    for name in paths:
        p = tmp_path / "src/ssta_model" / name
        p.parent.mkdir(parents=True, exist_ok=True)
        p.write_text(name)
    mean = parameters()
    variable = parameters(ekman_forcing="pc")
    variable["pc_ekman_identity"] = "first-source"
    assert identity(tmp_path, mean, "base", {"engine": "numpy"}) != identity(
        tmp_path, variable, "base", {"engine": "numpy"}
    )
    other = {**variable, "pc_ekman_identity": "second-source"}
    assert identity(tmp_path, variable, "base", {"engine": "numpy"}) != identity(
        tmp_path, other, "base", {"engine": "numpy"}
    )
    assert control_identity(tmp_path, mean, "base") == control_identity(
        tmp_path, variable, "base"
    )
    assert control_identity(tmp_path, mean, "base") != control_identity(
        tmp_path, parameters(gamma=10), "base"
    )
    before = control_identity(tmp_path, mean, "base")
    (tmp_path / "src/ssta_model/core/coupling.py").write_text("new control numerics")
    assert control_identity(tmp_path, mean, "base") != before


def test_changed_imported_source_rejected_before_preparing_faces(tmp_path):
    import json

    from ssta_model.data.wind_stress import EXTERNAL, prepare_faces

    external = tmp_path / EXTERNAL
    external.mkdir(parents=True)
    (external / "north_eastward.nc").write_bytes(b"changed scientific source")
    (external / "manifest.json").write_text(
        json.dumps({"sources": {"north_eastward.nc": {"sha256": "original hash"}}})
    )
    with pytest.raises(ValueError, match="identity changed"):
        prepare_faces(tmp_path, tmp_path / "cache", "base")
    assert not (tmp_path / "data/processed/pc_ekman").exists()


def test_monthly_spatial_variance_does_not_include_mean_time_variation():
    from ssta_model.analysis.time_varying_ekman import monthly_spatial_metrics

    values = np.array([[50.0, 50.0], [0.0, 2.0], [10.0, 12.0]])
    fields = {"B": values, "ERA5": values.copy()}
    result = monthly_spatial_metrics(fields, np.ones(2), np.ones(2, bool))
    assert result["B"]["mean_monthly_spatial_variance_K2"] == 1
    assert result["B"]["mean_monthly_pattern_correlation_ERA5"] == 1
    assert np.var(values[1:]) > 1
    without_initial = monthly_spatial_metrics(
        {"B": values[1:], "ERA5": values[1:]},
        np.ones(2),
        np.ones(2, bool),
        initialized=False,
    )
    assert without_initial == result
