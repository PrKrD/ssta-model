"""Repository boundaries, historical defaults and independently checked readers."""

import hashlib
import json
import os
import subprocess
import sys
from pathlib import Path
from types import SimpleNamespace

import numpy as np
import pytest
import xarray as xr

from ssta_model import artifact_retirement, file_identity, prospective
from ssta_model.data.prepare import checksum
from ssta_model.historical import monthly_defaults
from ssta_model.qualification import inputs

ROOT = Path(__file__).resolve().parents[1]


def test_import_boundary(tmp_path):
    # Exercise the supported route outside the checkout, including its observers.
    program = """
import sys
from ssta_model import headless as x
from ssta_model.qualification import inputs
from pathlib import Path
def forbidden(name):
    return name.split('.')[0] in ('experiments','tests','fastapi','matplotlib','gsw') or name in (
        'ssta_model.data.prepare','ssta_model.artifact_retirement',
        'ssta_model.historical.monthly_defaults','ssta_model.api',
        'ssta_model.interactive_preview','ssta_model.viewer_experiments',
        'ssta_model.data.preview_cache','ssta_model.fixed_layer_baseline',
        'ssta_model.long_historical_reference','ssta_model.expanded_annual_forcing')
a=x.admit(x.ROOT,'numpy',fixture=inputs,qualification=True)
h=x.run(Path.cwd(),a)
assert h.verified_prefix()==8
assert not [k for k in sys.modules if forbidden(k)]
"""
    subprocess.run(
        [sys.executable, "-B", "-c", program],
        cwd=tmp_path,
        check=True,
        env=dict(os.environ, PYTHONPATH=str(ROOT / "src")),
    )


@pytest.mark.parametrize("data", [b"", b"\x00\xff", b"x" * (2**20 + 1)])
def test_file_identity_compatibility(tmp_path, data):
    target = tmp_path / "source"
    target.write_bytes(data)
    expected = hashlib.sha256(data).hexdigest()
    for reader in (file_identity.digest, artifact_retirement.digest, checksum):
        assert reader(target) == expected
        with pytest.raises(FileNotFoundError):
            reader(tmp_path / "absent")
    for resolve in (file_identity.bounded_path, artifact_retirement.bounded_path):
        assert resolve(tmp_path, "source") == target
        with pytest.raises(ValueError):
            resolve(tmp_path, "../source")


def test_historical_defaults(tmp_path):
    from ssta_model import baseline_sst, recovered_baseline, targeted_convergence
    from ssta_model.data.preview_history import BASELINE_MONTHS
    from ssta_model.fixed_layer_baseline import MonthlyRunner
    from ssta_model.monthly import MonthlyRunner as Shared

    assert MonthlyRunner is Shared
    config = tmp_path / baseline_sst.CONFIG
    config.parent.mkdir()
    original = (ROOT / baseline_sst.CONFIG).read_bytes()
    config.write_bytes(original)
    locations = tmp_path / targeted_convergence.OLD / "north_locations.json"
    locations.parent.mkdir(parents=True)
    sites = [dict(name="historical", row=2, column=5)]
    locations.write_text(json.dumps(sites))
    item, _ = inputs("north", None)
    r = recovered_baseline.make_runner(tmp_path, {}, item, "north")
    assert type(r) is Shared and r.months is BASELINE_MONTHS and r.locations == sites
    assert r.s.gamma == 16.072239642825945 and r.days == 0.5
    config.write_bytes(original.replace(b"16.072239642825945", b"16"))
    with pytest.raises(ValueError, match="Baseline definition"):
        monthly_defaults.parameters(tmp_path)
    locations.unlink()
    with pytest.raises(FileNotFoundError):
        monthly_defaults.locations(tmp_path, "north")


def test_historical_forcing_index_and_components():
    beta = np.arange(12.0).reshape(2, 2, 3)
    scores = np.array([[0, 0], [1, -2]])
    context = dict(
        hemispheres={"south": {"data": {"beta": beta}}}, history={"south_pcs": scores}
    )
    field = SimpleNamespace(values=beta)
    item = dict(baseline=SimpleNamespace(ekman_mean_gradient_forcing=field))
    atm, ek = monthly_defaults.heating(context, item, "south", 1)
    np.testing.assert_array_equal(atm, beta[0] - 2 * beta[1])
    np.testing.assert_array_equal(ek, beta[1])


def test_historical_readers_and_rejection(tmp_path):
    from ssta_model import recovered_baseline as recovered
    from ssta_model.long_historical_reference import endpoint

    path = tmp_path / "states.nc"
    values = np.arange(12.0).reshape(2, 2, 3)
    xr.Dataset(
        {"temperature_anomaly": (("time", "latitude", "longitude"), values)}
    ).to_netcdf(path)
    for reader in (endpoint, recovered.get_state):
        np.testing.assert_array_equal(reader(path), values[-1])
    folder = recovered.production_path(tmp_path, "control", "north", "1979-02")
    folder.mkdir(parents=True)
    failure = folder / "failure.json"
    failure.write_bytes(b"{}")
    plan = tmp_path / recovered.DESTINATION / "diagnostic_resume_plan.json"
    plan.write_text(
        json.dumps(
            {
                "incomplete_months": {
                    "control/north/1979-02": hashlib.sha256(b"{}").hexdigest()
                }
            }
        )
    )
    assert (
        "resumed"
        in recovered.production_path(tmp_path, "control", "north", "1979-02").parts
    )
    failure.write_bytes(b"[]")
    with pytest.raises(AssertionError):
        recovered.production_path(tmp_path, "control", "north", "1979-02")


def test_source_and_native_paths(tmp_path, monkeypatch):
    from ssta_model.core import advection_acceleration

    monkeypatch.chdir(tmp_path)
    files = prospective.inventory(ROOT, False)
    package = Path(advection_acceleration.__file__).resolve().parents[1]
    for path in (
        package / "physics/muscl_kernel.c",
        Path(advection_acceleration.__file__),
        Path(monthly_defaults.__file__),
        Path(file_identity.__file__),
    ):
        assert (
            files[str(path.relative_to(ROOT))]
            == hashlib.sha256(path.read_bytes()).hexdigest()
        )


def test_catalogue_matches_registered_routes():
    from ssta_model.api import RunRequest
    from ssta_model.pinned_experiments import pinned_entries

    doc = (ROOT / "docs/engineering/command_catalogue.md").read_text()
    visible = pinned_entries(ROOT, visible_only=True)
    assert all(f"`{key}`" in doc for key in visible)
    assert len(pinned_entries(ROOT)) - len(visible) == 7
    recovered = visible["v02_fixed_layer_baseline"]["path"].parent.name
    assert recovered == "v02r_fixed_layer_baseline" and recovered in doc
    plan = prospective.resolve(ROOT, "numpy")
    case = plan.case("B0", "north")
    assert len(plan.order) == 240 and case.days == 0.5
    assert f"γ {case.gamma}, κ {case.kappa:g}" in doc
    assert RunRequest(gamma_w_m2_k=case.gamma).mode == "damping"
    request = RunRequest(gamma_w_m2_k=case.gamma, mode="preview")
    assert f"Preview API: {request.max_coupling_days:g}-day" in doc
    assert request.advection and request.atmospheric_forcing
    assert not request.obduction and not request.ekman_mean_gradient
    assert request.ekman_forcing == "mean"
    controls = (ROOT / "frontend/src/ui/DampingControls.ts").read_text()
    assert "max_coupling_days:3" in controls and "UI: 3-day" in doc
    assert controls.count('type="checkbox" checked') == 4


def test_independent_comparison_refuses_same_size_substitution(tmp_path):
    from ssta_model.analysis.reference_cases import verified

    path = tmp_path / "field"
    path.write_bytes(b"ref")
    expected = hashlib.sha256(b"ref").hexdigest()
    files = {}
    assert verified(tmp_path, path.name, expected, files) == path
    path.write_bytes(b"bad")
    with pytest.raises(ValueError, match="checksum mismatch"):
        verified(tmp_path, path.name, expected, {})
