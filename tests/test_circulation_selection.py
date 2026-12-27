"""Explicit runtime selection, no-op defaults and immutable candidate integrity."""

import json

import numpy as np
import pytest
import xarray as xr

from ssta_model.data.circulation_selection import select_circulation, validate_selection
from ssta_model.data.prepare import checksum
from ssta_model.physics.masked_advection import MaskedMUSCL
from ssta_model.physics.paired_exchange import paired_exchange


def test_omitted_and_explicit_original_selection_are_exact_noops(tmp_path):
    item = {"original": object()}
    assert select_circulation(tmp_path, item, "north") is item
    assert (
        select_circulation(
            tmp_path, item, "north", {"source": "maximenko", "support": "existing"}
        )
        is item
    )


@pytest.mark.parametrize(
    "options",
    [
        {"source": "unknown"},
        {"source": "maximenko", "support": "e3_complete_known_faces"},
        {"source": "cnes_cls22_supplied", "variable_ekman": True},
        {"support": "extrapolated"},
        {"blend": 0.5},
    ],
)
def test_unsupported_selections_fail_before_data_access(options):
    with pytest.raises(ValueError):
        validate_selection(options)


def test_selected_runtime_uses_saved_mask_faces_and_paired_closure(tmp_path):
    shape = (4, 6)
    native_shape = (8, 12)
    lat = np.arange(4) * -0.5 + 41.625
    lon = np.arange(6) * 0.5 + 0.125
    nlat = np.arange(8) * -0.25 + 41.75
    nlon = np.arange(12) * 0.25
    y, x = np.indices(native_shape)
    mapping = (y // 2) * 6 + x // 2
    active = np.ones(shape, bool)
    core = np.zeros(shape, bool)
    core[1:3, 2:5] = True
    original = core.copy()
    original[:, 4] = False
    area = np.full(shape, 4.0)
    H = np.full(shape, 100.0)
    east = np.ones(shape)
    south = np.zeros(shape)
    grid = MaskedMUSCL.idealized(area * H, core, east, south)
    ex = paired_exchange(grid, area, H)
    data = {
        "latitude": lat,
        "longitude": lon,
        "area": area,
        "H": H,
        "active": active,
        "core": original,
        "east": east.copy(),
        "south": south.copy(),
        "native_mapping": mapping,
    }
    item = {
        "data": data,
        "grid": MaskedMUSCL.idealized(area * H, original, east, south),
        "exchange": "original",
    }
    folder = tmp_path / "data/processed/cnes_cls22_candidate"
    folder.mkdir(parents=True)
    raw = tmp_path / "data/raw/mdt_cnes_cls22_global.nc"
    raw.parent.mkdir()
    raw.write_bytes(b"synthetic source identity only")
    ds = xr.Dataset(
        {
            k: (("latitude", "longitude"), v)
            for k, v in {
                "area": area,
                "H": H,
                "active": active.astype("i1"),
                "core": core.astype("i1"),
                "east": east,
                "south": south,
                "all_child_faces": np.ones(shape, "i1"),
                "known_outer_faces": np.ones(shape, "i1"),
                **{k: v for k, v in ex.items() if isinstance(v, np.ndarray)},
            }.items()
        },
        coords={"latitude": lat, "longitude": lon},
    )
    ds.to_netcdf(folder / "E3_north_coarse.nc")
    native = xr.Dataset(
        {
            k: (("latitude", "longitude"), v)
            for k, v in {
                "area": np.ones(native_shape),
                "ocean": np.ones(native_shape, "i1"),
                "H": np.full(native_shape, 100.0),
                "active": np.ones(native_shape, "i1"),
                "faces": np.ones(native_shape, "i1"),
                "vector": np.ones(native_shape, "i1"),
                "M_total_x": np.full(native_shape, 100.0),
                "M_total_y": np.zeros(native_shape),
            }.items()
        },
        coords={"latitude": nlat, "longitude": nlon},
    )
    native.to_netcdf(folder / "supplied_north_native.nc")
    xr.Dataset(
        {"H": native.H, "model_cell_area": native.area, "model_active": native.active}
    ).to_netcdf(folder.parent / "mean_circulation_era5_1979_2025.nc")
    manifest = {
        "source_sha256": checksum(raw),
        "products": {
            name: checksum(folder / name)
            for name in ["E3_north_coarse.nc", "supplied_north_native.nc"]
        },
    }
    (folder / "provenance.json").write_text(json.dumps(manifest))
    options = {"source": "cnes_cls22_supplied", "support": "e3_complete_known_faces"}
    selected = select_circulation(tmp_path, item, "north", options)
    np.testing.assert_array_equal(selected["data"]["core"], core)
    np.testing.assert_array_equal(selected["grid"].flux, grid.flux)
    np.testing.assert_array_equal(selected["exchange"]["lambda"], ex["lambda"])
    np.testing.assert_array_equal(data["core"], original)
    assert selected["data"] is not data
    with (folder / "E3_north_coarse.nc").open("ab") as stream:
        stream.write(b"changed")
    with pytest.raises(ValueError, match="integrity"):
        select_circulation(tmp_path, item, "north", options)
