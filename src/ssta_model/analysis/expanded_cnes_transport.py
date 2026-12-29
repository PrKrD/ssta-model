"""Compact deterministic initialization and established V01-G comparison scopes."""

import numpy as np

from ssta_model.analysis.refinement import comparison as comparison
from ssta_model.analysis.refinement import independent_interior
from ssta_model.analysis.refinement import scopes as scopes


def face_ids(grid):
    return grid.axis * int(np.prod(grid.shape)) + grid.native_left


def initialization(item, e1, h, radius=3.0):
    data = item["data"]
    active = data["active"]
    shape = active.shape

    def exact(lat, lon):
        return int(np.flatnonzero(data["latitude"] == lat)[0]), int(
            np.flatnonzero(data["longitude"] == lon % 360)[0]
        )

    if h == "north":
        centres = [
            ("Canadian rapid obduction", *exact(78.125, -90.375), 1.0),
            ("Gulf Stream", *exact(36.125, -73.875), -1.0),
        ]
        target = (40.0, -40.0)
    else:
        # Locate containing coarse footprint of exact native index (225,1230).
        parent = int(data["native_mapping"][225, 1230])
        y, x = np.unravel_index(parent, shape)
        if not data["core"][y, x]:
            raise ValueError("Containing Antarctic footprint not supported")
        centres = [("Antarctic native-extreme parent", y, x, -1.0)]
        target = (-45.0, 60.0)
    # Ordinary interior nearest to a declared geographic target, on safe graph.
    interior = np.zeros(shape, bool)
    interior.ravel()[item["grid"].active] = independent_interior(item["grid"])
    yy, xx = np.meshgrid(data["latitude"], data["longitude"], indexing="ij")
    score = (yy - target[0]) ** 2 + ((xx - target[1] + 180) % 360 - 180) ** 2
    y, x = np.unravel_index(np.argmin(np.where(interior, score, np.inf)), shape)
    centres.append(("Ordinary supported interior", int(y), int(x), 1.0))
    grid = item["grid"]
    ids = face_ids(grid)
    candidates = np.flatnonzero(
        np.isin(ids, face_ids(e1["grid"])[e1["grid"].open]) & ~grid.open
    )
    for j in candidates[np.argsort(abs(grid.flux[candidates]))[::-1]]:
        native = (
            grid.native_left[j]
            if not e1["data"]["core"].ravel()[grid.native_left[j]]
            else grid.native_right[j]
        )
        y, x = np.unravel_index(native, shape)
        if all(
            (y - cy) ** 2 + min(abs(x - cx), shape[1] - abs(x - cx)) ** 2 > 49
            for _, cy, cx, _ in centres
        ):
            break
    else:
        raise ValueError("No separated newly internalized face for initialization")
    centres.append(
        (
            "Newly internalized E1 boundary",
            int(y),
            int(x),
            -0.8 if h == "north" else 0.8,
        )
    )
    rows, cols = np.indices(shape)
    state = np.where(active, 0.0, np.nan)
    records = []
    for name, y, x, amplitude in centres:
        distance = np.sqrt(
            (rows - y) ** 2 + np.minimum(abs(cols - x), shape[1] - abs(cols - x)) ** 2
        )
        patch = active & (distance < radius)
        state[patch] += amplitude * 0.5 * (1 + np.cos(np.pi * distance[patch] / radius))
        records.append(
            {
                "name": name,
                "row": int(y),
                "column": int(x),
                "latitude": float(data["latitude"][y]),
                "longitude": float((data["longitude"][x] + 180) % 360 - 180),
                "amplitude_K": amplitude,
                "radius_cells": radius,
                "active_patch_cells": int(patch.sum()),
                "core": bool(data["core"][y, x]),
            }
        )
    assert np.isfinite(state[active]).all() and np.nanmin(state) < 0 < np.nanmax(state)
    return state, records
