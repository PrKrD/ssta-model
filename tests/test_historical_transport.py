"""Controlled source, replacement, calendar and budget tests for S02."""

import numpy as np
import pytest

from ssta_model.core.preview import advance_month, diffusion_stepper
from ssta_model.historical_transport import RHO_CP, prescribed_month
from ssta_model.physics.horizontal_diffusion import build_diffusion
from ssta_model.physics.masked_advection import MaskedMUSCL


def example():
    shape = (4, 8)
    data = dict(
        H=np.full(shape, 50.0), area=np.full(shape, 1e8), active=np.ones(shape, bool)
    )
    g = build_diffusion(
        np.arange(50.0, 46.0, -1),
        np.arange(0.0, 360.0, 45.0),
        data["area"],
        data["H"],
        data["active"],
        1.0,
    )
    stepper = diffusion_stepper(g, data, 0.0, 0.0)
    grid = MaskedMUSCL.idealized(
        data["area"] * data["H"], data["active"], np.zeros(shape), np.zeros(shape)
    )
    return data, g, stepper, grid


def test_constant_sources_sign_units_elapsed_time_and_ledgers():
    data, _, stepper, _ = example()
    zero = np.zeros_like(data["H"])
    dt = 28 * 86400
    for sign in [-1, 1]:
        a = np.full(zero.shape, sign * 1e-8)
        o = -0.25 * a
        state, budget = advance_month(
            data,
            stepper,
            None,
            zero,
            zero,
            "1979-02",
            0.0,
            max_days=3,
            prescribed_transport={"advection": a, "obduction": o},
            prescribed_support=data["active"],
        )
        np.testing.assert_allclose(state, dt * (a + o), rtol=1e-13)
        for key, value in [("advection", a), ("obduction", o)]:
            assert budget[f"prescribed_{key}_J"] == pytest.approx(
                RHO_CP * dt * np.sum(data["area"] * data["H"] * value)
            )
        assert budget["atmospheric_forcing_J"] == 0
        assert budget["obduction_damping_J"] == 0
        assert budget["whole_step_relative_budget"] < 1e-12


def test_replacement_support_and_missing_rejection():
    data, g, stepper, grid = example()
    zero = np.zeros_like(data["H"])
    with pytest.raises(ValueError, match="replace prognostic advection"):
        advance_month(
            data,
            stepper,
            grid,
            zero,
            zero,
            "1979-02",
            0.0,
            zero,
            zero,
            prescribed_transport={"advection": zero},
            prescribed_support=data["active"],
        )
    relax = diffusion_stepper(g, data, 0, 0, np.ones_like(zero) * 1e-8)
    with pytest.raises(ValueError, match="replace prognostic relaxation"):
        advance_month(
            data,
            relax,
            None,
            zero,
            zero,
            "1979-02",
            0.0,
            prescribed_transport={"obduction": zero},
            prescribed_support=data["active"],
        )
    mask = data["active"].copy()
    mask[:, 0] = False
    tendency = np.full_like(zero, 1e-8)
    tendency[~mask] = np.nan
    out, _ = advance_month(
        data,
        stepper,
        None,
        zero,
        zero,
        "1979-02",
        0.0,
        prescribed_transport={"advection": tendency},
        prescribed_support=mask,
    )
    np.testing.assert_array_equal(out[~mask], 0)
    tendency[1, 1] = np.nan
    with pytest.raises(ValueError, match="Missing prescribed tendency"):
        advance_month(
            data,
            stepper,
            None,
            zero,
            zero,
            "1979-02",
            0.0,
            prescribed_transport={"advection": tendency},
            prescribed_support=mask,
        )


def test_omitted_sources_unchanged_and_exact_month_alignment():
    import xarray as xr

    data, _, stepper, grid = example()
    zero = np.zeros_like(data["H"])
    a, b = advance_month(data, stepper, None, zero, zero, "1979-02", 0.0)
    c, d = advance_month(
        data, stepper, None, zero, zero, "1979-02", 0.0, prescribed_transport={}
    )
    np.testing.assert_array_equal(a, c)
    assert b == d
    values = np.stack([np.full((3, len(grid.active)), i) for i in range(1, 61)])
    item = {
        "grid": grid,
        "original": xr.Dataset(
            {"historical_tendency": (("time", "process", "cell"), values)}
        ),
    }
    p = {"advection_source": "historical", "obduction_source": "model"}
    assert np.all(prescribed_month(item, p, 1)["advection"] == 1)
    assert np.all(prescribed_month(item, p, 60)["advection"] == 60)
    with pytest.raises(ValueError, match="initialization"):
        prescribed_month(item, p, 0)


def test_s02_protected_layers_restart_and_tampering(tmp_path):
    import json

    from fastapi.testclient import TestClient

    from ssta_model.api import create_app
    from ssta_model.data.prepare import checksum
    from ssta_model.pinned_experiments import verify_pinned

    (tmp_path / "configs").mkdir()
    registration = []
    for v in "abc":
        folder = tmp_path / f"runs/pinned_experiments/s02_{v}"
        (folder / "display/tendencies/advection").mkdir(parents=True)
        (folder / "display/manifest.json").write_text(
            json.dumps({"months": ["1979-01", "1979-02"]})
        )
        np.array([np.nan], dtype="<f4").tofile(
            folder / "display/tendencies/advection/0000.bin"
        )
        np.array([1.0], dtype="<f4").tofile(
            folder / "display/tendencies/advection/0001.bin"
        )
        records = {
            str(p.relative_to(folder)): checksum(p)
            for p in folder.rglob("*")
            if p.is_file()
        }
        (folder / "integrity.json").write_text(json.dumps(records))
        registration.append(
            f'[experiments.s02_{v}]\nname="S02-{v}"\ndirectory="runs/pinned_experiments/s02_{v}/display"\nkind="sst"\nhistorical_transport=true\n'
        )
    (tmp_path / "configs/pinned_experiments.toml").write_text("\n".join(registration))
    for _ in range(2):
        with TestClient(create_app(tmp_path)) as client:
            entries = client.get("/api/experiments").json()["experiments"]
            assert len(entries) == 3 and all(
                e["pinned"] and e["available"] for e in entries
            )
            assert all(
                e["controlUrl"] == "/api/experiments/baseline_sst/manifest.json"
                for e in entries
            )
            assert (
                client.get(
                    "/api/experiments/s02_a/tendencies/advection/0000.bin"
                ).status_code
                == 200
            )
            assert (
                client.get(
                    "/api/experiments/s02_a/tendencies/advection/0001.bin"
                ).status_code
                == 200
            )
            assert client.get("/api/experiments/clear-plan").json()["count"] == 0
            assert (
                client.get(
                    "/api/experiments/s02_a/tendencies/bogus/0001.bin"
                ).status_code
                == 404
            )
    path = (
        tmp_path / "runs/pinned_experiments/s02_a/display/tendencies/advection/0001.bin"
    )
    path.write_bytes(b"damaged")
    with pytest.raises(ValueError, match="integrity"):
        verify_pinned(path.parents[2])
    with TestClient(create_app(tmp_path)) as client:
        assert (
            client.get(
                "/api/experiments/s02_a/tendencies/advection/0001.bin"
            ).status_code
            == 409
        )


def test_three_explicit_transport_configurations_have_distinct_identities():
    from pathlib import Path

    from ssta_model.data.preview import cache_identity
    from ssta_model.historical_transport import settings

    root = Path(__file__).resolve().parents[1]
    matrix = [settings(root, v) for v in "abc"]
    assert [(p["advection_source"], p["obduction_source"]) for p in matrix] == [
        ("historical", "model"),
        ("model", "historical"),
        ("historical", "historical"),
    ]
    assert len({cache_identity(p) for p in matrix}) == 3
    assert all(
        p["max_coupling_days"] == 3 and p["ekman_forcing"] == "mean" for p in matrix
    )
    assert all(
        p["end_month"] == "1984-01"
        and p["states"] == 61
        and p["mode"] == "s02"
        and p["scientific_storage"] == "float64"
        for p in matrix
    )


def test_pooled_local_spatial_and_mean_series_variance_are_distinct():
    from ssta_model.analysis.historical_transport import metrics

    model = np.array([[1.0, 3.0], [3.0, 5.0]])
    observed = 2 * model
    report, mean, std, observed_std, series = metrics(
        model, observed, model, np.array([1.0, 3.0]), np.ones((2, 2), bool)
    )
    assert report["model_mean_anomaly_K"] == pytest.approx(3.5)
    assert report["ERA5_mean_anomaly_K"] == pytest.approx(7.0)
    assert report["model_variance_K2"] == pytest.approx(1.75)
    assert report["area_mean_local_temporal_variance_model_K2"] == pytest.approx(1.0)
    assert report["mean_monthly_spatial_variance_K2"] == pytest.approx(0.75)
    assert report["regional_mean_series_variance_K2"] == pytest.approx(1.0)
    assert report["temporal_std_rms_amplitude_ratio"] == pytest.approx(0.5)
    np.testing.assert_array_equal(mean, [2.0, 4.0])
    np.testing.assert_array_equal(std, [1.0, 1.0])
    np.testing.assert_array_equal(observed_std, [2.0, 2.0])
    np.testing.assert_array_equal(series, [2.5, 4.5])
