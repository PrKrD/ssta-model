"""Explicit opt-in circulation/support selection for the array-based runtime.

No default loader, cache, physical operator or authoritative source is changed.
Selections use the existing TOML experiment architecture and immutable candidates.
"""

import json
from pathlib import Path

import numpy as np
import xarray as xr

from ssta_model.analysis.modern_circulation import complete_children
from ssta_model.data.prepare import checksum
from ssta_model.data.preview import aggregate, block_faces
from ssta_model.physics.masked_advection import MaskedMUSCL
from ssta_model.physics.paired_exchange import paired_exchange


def supplied_faces(root, hemisphere):
    """Read verified static wet support for stand-alone E3 diagnostics."""
    folder = Path(root) / "data/processed/cnes_cls22_candidate"
    manifest = json.loads((folder / "provenance.json").read_text())
    paths = [
        folder / f"supplied_{hemisphere}_native.nc",
        folder / f"E3_{hemisphere}_coarse.nc",
    ]
    for path in paths:
        if checksum(path) != manifest["products"][path.name]:
            raise ValueError(f"Unverified E3 geometry: {path}")
    with xr.open_dataset(paths[0]) as native, xr.open_dataset(paths[1]) as coarse:
        return block_faces(native, coarse)


def validate_selection(options=None):
    options = {} if options is None else options
    if set(options) - {"source", "support", "variable_ekman"}:
        raise ValueError("Unknown circulation selection setting")
    source = options.get("source", "maximenko")
    support = options.get("support", "existing")
    if type(options.get("variable_ekman", False)) is not bool:
        raise ValueError("variable_ekman must be boolean")
    if source == "maximenko" and support == "existing":
        if options.get("variable_ekman", False):
            raise ValueError("This fixed-mean selector does not select variable Ekman")
        return source, support
    if source != "cnes_cls22_supplied" or support not in [
        "existing",
        "e3_complete_known_faces",
    ]:
        raise ValueError("Unsupported source/support combination")
    if options.get("variable_ekman", False):
        raise ValueError(
            "CNES experimental selection requires fixed original mean Ekman"
        )
    return source, support


def select_circulation(root, item, hemisphere, options=None):
    """Return a separate selected item; omitted/original selection is an exact no-op."""
    source, support = validate_selection(options)
    if source == "maximenko":
        return item
    root = Path(root)
    folder = root / "data/processed/cnes_cls22_candidate"
    manifest = json.loads((folder / "provenance.json").read_text())
    raw = root / "data/raw/mdt_cnes_cls22_global.nc"
    if checksum(raw) != manifest["source_sha256"]:
        raise ValueError("Raw CNES identity differs from sealed candidate")
    name = "E3" if support == "e3_complete_known_faces" else "E1"
    filenames = [f"{name}_{hemisphere}_coarse.nc", f"supplied_{hemisphere}_native.nc"]
    fingerprints = {}
    for filename in filenames:
        actual = checksum(folder / filename)
        if actual != manifest["products"][filename]:
            raise ValueError("CNES candidate integrity failed: " + filename)
        fingerprints[str((folder / filename).relative_to(root))] = actual
    data = item["data"]
    with xr.open_dataset(folder / filenames[0]) as saved:
        for key in ["latitude", "longitude", "area", "H", "active"]:
            np.testing.assert_array_equal(saved[key].values, data[key])
        selected = {
            **data,
            **{k: saved[k].values.copy() for k in ["east", "south", "core"]},
        }
        selected["core"] = selected["core"] == 1
        core = selected["core"]
        with (
            xr.open_dataset(folder / filenames[1]) as native,
            xr.open_dataset(
                root / "data/processed/mean_circulation_era5_1979_2025.nc"
            ) as original,
        ):
            base = original.sel(latitude=native.latitude)
            selected["connectivity"] = block_faces(native, data)
            for key, other in [
                ("H", "H"),
                ("area", "model_cell_area"),
                ("active", "model_active"),
            ]:
                np.testing.assert_array_equal(native[key].values, base[other].values)
            source_data = {
                "active": native.active.values == 1,
                "area": native.area.values,
            }
            coarse_data = {**selected, "mapping": data["native_mapping"]}
            if not np.all(
                complete_children(source_data, coarse_data, native.faces.values == 1)[
                    core
                ]
            ):
                raise ValueError(
                    "Selected cell lacks complete native-child physical support"
                )
            valid = (native.active.values == 1) & (native.vector.values == 1)
            velocity = [
                aggregate(
                    native[k].values / native.H.values,
                    native.area.values,
                    data["native_mapping"],
                    core.shape,
                    valid,
                )
                for k in ["M_total_x", "M_total_y"]
            ]
            selected["diagnostic_speed_m_s"] = np.where(
                core, np.hypot(*velocity), np.nan
            )
        if not np.all(saved.all_child_faces.values[core] == 1) or not np.all(
            saved.known_outer_faces.values[core] == 1
        ):
            raise ValueError("Incomplete required physical faces in selected core")
        grid = MaskedMUSCL(
            data["area"] * data["H"],
            core,
            selected["east"],
            selected["south"],
            connectivity=selected["connectivity"],
            kernel=item["grid"].kernel,
        )
        exchange = paired_exchange(grid, data["area"], data["H"])
        for key in ["divergence_m3_s", "up_m3_s", "down_m3_s", "S_u", "lambda"]:
            np.testing.assert_array_equal(exchange[key], saved[key].values)
    return {
        **item,
        "data": selected,
        "grid": grid,
        "exchange": exchange,
        "circulation_selection": {
            "source": source,
            "support": support,
            "source_sha256": manifest["source_sha256"],
            "candidate_manifest_sha256": checksum(folder / "provenance.json"),
            "files": fingerprints,
            "mean_Ekman": "Already included exactly once in saved physical faces; no added transport",
            "boundary": "Only grid.open receives the existing prescribed reservoir",
        },
    }
