"""Path-only compatibility checks; no scientific product is generated or moved."""

from pathlib import Path

import pytest

from ssta_model.core.configuration import load_configuration
from ssta_model.data.preview_cache import sources
from ssta_model.paths import (
    cache_root,
    data_root,
    interactive_root,
    pinned_root,
    processed_root,
    project_root,
    resolve_path,
    source_key,
    validation_root,
)


def test_defaults_keep_existing_layout_and_do_not_depend_on_cwd(tmp_path, monkeypatch):
    monkeypatch.delenv("SSTA_DATA_ROOT", raising=False)
    root = Path(__file__).resolve().parents[1]
    monkeypatch.chdir(tmp_path)
    assert project_root() == root
    assert processed_root() == root / "data/processed"
    assert cache_root() == root / "runs/application_cache"
    assert pinned_root() == root / "runs/pinned_experiments"
    assert interactive_root() == root / "runs/interactive_damping"
    assert validation_root() == root / "runs"
    assert resolve_path(root, "data/raw/input.nc") == root / "data/raw/input.nc"
    assert source_key(root, processed_root() / "north_pcs.nc") == (
        "data/processed/north_pcs.nc"
    )


def test_external_data_root_keeps_results_and_logical_provenance_keys(
    tmp_path, monkeypatch
):
    root = tmp_path / "checkout"
    external = tmp_path / "scientific-data"
    monkeypatch.setenv("SSTA_DATA_ROOT", str(external))
    assert data_root(root) == external
    assert resolve_path(root, "data/processed/north_pcs.nc") == (
        external / "processed/north_pcs.nc"
    )
    assert source_key(root, external / "processed/north_pcs.nc") == (
        "data/processed/north_pcs.nc"
    )
    assert pinned_root(root) == root / "runs/pinned_experiments"
    assert resolve_path(root, "runs/application_cache") == cache_root(root)
    assert resolve_path(root, "configs/baseline_sst.toml") == (
        root / "configs/baseline_sst.toml"
    )
    explicit = tmp_path / "explicit.nc"
    assert resolve_path(root, explicit) == explicit
    files = sources(root)
    assert external / "processed/north_pcs.nc" in files
    assert external / "processed/north_regression.nc" in files
    assert root / "frontend/public/data/static/manifest.json" in files


def test_configuration_override_only_relocates_data_access(tmp_path, monkeypatch):
    root = project_root()
    monkeypatch.delenv("SSTA_DATA_ROOT", raising=False)
    config = root / "configs/interactive_damping.toml"
    original = config.read_bytes()
    default = load_configuration(config, root)
    monkeypatch.setenv("SSTA_DATA_ROOT", str(tmp_path))
    overridden = load_configuration(config, root)
    for key in ["inputs", "initial_conditions"]:
        assert overridden[key]["directory"] == str(tmp_path / "processed")
        overridden[key]["directory"] = default[key]["directory"]
    assert overridden == default
    assert config.read_bytes() == original


def test_invalid_relative_overrides_and_parent_paths_fail(tmp_path, monkeypatch):
    monkeypatch.setenv("SSTA_DATA_ROOT", "relative/data")
    with pytest.raises(ValueError, match="absolute"):
        data_root(tmp_path)
    with pytest.raises(ValueError, match="cannot contain"):
        resolve_path(tmp_path, "data/../runs")


def test_relocated_raw_sources_and_historical_location_mapping(tmp_path, monkeypatch):
    from ssta_model.paths import partner_root, raw_root, stress_regression_root

    root = tmp_path / "checkout"
    external_data = tmp_path / "scientific-data"
    monkeypatch.setenv("SSTA_DATA_ROOT", str(external_data))
    assert raw_root(root) == external_data / "raw"
    assert partner_root(root) == external_data / "raw/partner_circulation"
    assert stress_regression_root(root) == (
        external_data / "raw/atmosphere/mslp_wind_stress_regression"
    )
    for original in [
        "data/temp/mean_wind_stress.npz",
        root / "data/temp/mean_wind_stress.npz",
        external_data / "temp/mean_wind_stress.npz",
    ]:
        assert (
            resolve_path(root, original) == partner_root(root) / "mean_wind_stress.npz"
        )
    for original in [
        "data/external/mslp_wind_stress_regression/north_eastward.nc",
        root / "data/external/mslp_wind_stress_regression/north_eastward.nc",
    ]:
        assert resolve_path(root, original) == (
            stress_regression_root(root) / "north_eastward.nc"
        )
    assert resolve_path(root, "data/raw/ocean.nc") == raw_root(root) / "ocean.nc"
    assert not (root / "data/temp").exists()
    assert not (root / "data/external").exists()
