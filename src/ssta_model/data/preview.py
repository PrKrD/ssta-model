"""Experimental block previews: exact active volume and summed native face fluxes.

This is a coarse approximation, never a replacement for native research inputs.
No raw observation preparation, interpolation of missing currents or physics fit.
"""

import hashlib
import json

import numpy as np
from scipy.sparse import coo_matrix

from ssta_model.physics.horizontal_diffusion import DiffusionGeometry, build_diffusion
from ssta_model.physics.masked_advection import WetFaces, neighbours


def block_faces(native, data):
    """Bind the physical parent to the exact half-degree grid, including poles."""
    m, lat, lon, _ = block_layout(native.latitude.values, native.longitude.values, 2)
    if "native_mapping" in data:
        np.testing.assert_array_equal(m, data["native_mapping"])
    for key, expected in [("latitude", lat), ("longitude", lon)]:
        np.testing.assert_array_equal(expected, data[key])
    if "ocean" not in native:
        raise ValueError("Missing native wet mask")
    return WetFaces(native.ocean.values, m)


def cache_identity(specification):
    """Caller supplies all data/code fingerprints, physics, grid and time settings."""
    return hashlib.sha256(
        json.dumps(
            specification, sort_keys=True, allow_nan=False, separators=(",", ":")
        ).encode()
    ).hexdigest()


def block_layout(latitude, longitude, factor):
    lat = np.asarray(latitude)
    lon = np.asarray(longitude)
    if (
        lat.ndim != 1
        or lon.ndim != 1
        or len(lat) < 2
        or len(lon) < 2
        or not np.isfinite(lat).all()
        or not np.isfinite(lon).all()
        or not np.all(np.diff(lat) < 0)
        or not np.all(np.diff(lon) > 0)
    ):
        raise ValueError("Finite descending latitude and increasing longitude required")
    ordinary = np.flatnonzero(abs(lat) != 90)
    if len(ordinary) % factor or len(lon) % factor or factor not in [1, 2, 4, 8]:
        raise ValueError("Uniform block factors and complete longitude required")
    groups = []
    if lat[0] == 90:
        groups.append(np.array([0]))
    groups.extend(ordinary.reshape(-1, factor))
    if lat[-1] == -90:
        groups.append(np.array([len(lat) - 1]))
    row = np.empty(len(lat), int)
    for i, g in enumerate(groups):
        row[g] = i
    nx = len(lon) // factor
    mapping = row[:, None] * nx + (np.arange(len(lon)) // factor)[None, :]
    return (
        mapping,
        np.array([lat[g].mean() for g in groups]),
        lon.reshape(-1, factor).mean(axis=1),
        groups,
    )


def aggregate(values, weights, mapping, shape, valid):
    ids = mapping[valid]
    denominator = np.bincount(ids, weights=weights[valid], minlength=np.prod(shape))
    numerator = np.bincount(
        ids,
        weights=np.asarray(values)[valid] * weights[valid],
        minlength=np.prod(shape),
    )
    result = np.full(len(denominator), np.nan)
    np.divide(numerator, denominator, out=result, where=denominator > 0)
    return result.reshape(shape)


def preview_inputs(source, factor):
    """Coarsen fixed inputs on unchanged parent footprints, retaining exact polar row."""
    mapping, lat, lon, rows = block_layout(
        source["latitude"], source["longitude"], factor
    )
    shape = (len(lat), len(lon))
    n = np.prod(shape)
    valid = source["active"]

    def total(values):
        return np.bincount(
            mapping.ravel(), weights=np.asarray(values).ravel(), minlength=n
        ).reshape(shape)

    area = total(np.where(valid, source["area"], 0))
    volume = total(np.where(valid, source["area"] * source["H"], 0))
    active = area > 0
    depth = np.full(shape, np.nan)
    np.divide(volume, area, out=depth, where=active)
    result = {
        "latitude": lat,
        "longitude": lon,
        "area": area,
        "H": depth,
        "active": active,
        "active_fraction": area / total(source["area"]),
        "ocean_fraction": total(source["area"] * source["ocean"])
        / total(source["area"]),
        "mapping": mapping,
    }
    for name in ["initial", "following"]:
        result[name] = aggregate(
            source[name], source["area"] * source["H"], mapping, shape, valid
        )
    result["beta"] = np.stack(
        [aggregate(b, source["area"], mapping, shape, valid) for b in source["beta"]]
    )
    result["pc"] = source["pc"]
    result["forcing"] = np.einsum("k,kij->ij", result["pc"], result["beta"])
    east = np.full(shape, np.nan)
    south = np.full(shape, np.nan)
    for y, group in enumerate(rows):
        for x in range(shape[1]):
            columns = np.arange(x * factor, (x + 1) * factor)
            ef = source["east"][group, columns[-1]]
            sf = source["south"][group[-1], columns]
            if np.isfinite(ef).all():
                east[y, x] = ef.sum()
            if np.isfinite(sf).all():
                south[y, x] = sf.sum()
    north = np.r_[np.full((1, shape[1]), np.nan), south[:-1]]
    supported = active & (
        total(np.where(valid, source["area"] * source["core"], 0)) >= area * (1 - 1e-14)
    )
    faces = (
        supported
        & np.isfinite(east)
        & np.isfinite(np.roll(east, 1, 1))
        & np.isfinite(north)
        & np.isfinite(south)
    )
    core = faces.copy()
    for neighbour in neighbours(faces | (result["ocean_fraction"] == 0)):
        core &= neighbour
    result.update(east=east, south=south, core=core)
    return result


def projected_diffusion(source, coarse, kappa):
    """Sum native face conductance numerators with coarse centre distances.

    Retain native wet face lengths and H, replacing the fine normal distance by
    the coarse normal distance. Original polar cap remains one DOF. This avoids
    multiplying effective diffusivity by the block factor. Unresolved coastal
    connectivity within each wet block remains a preview approximation.
    """
    fine = build_diffusion(
        source["latitude"],
        source["longitude"],
        source["area"],
        source["H"],
        source["active"],
        kappa,
    )
    valid = coarse["active"]
    active = np.flatnonzero(valid)
    ids = np.full(valid.shape, -1, int)
    ids.ravel()[active] = np.arange(len(active))
    for y in np.flatnonzero(abs(coarse["latitude"]) == 90):
        if valid[y].all():
            ids[y] = ids[y, 0]
    _, first, mapping = np.unique(
        ids.ravel()[active], return_index=True, return_inverse=True
    )
    ids.ravel()[active] = mapping
    fine_to_coarse = ids.ravel()[coarse["mapping"].ravel()[fine.active]]
    _, representatives = np.unique(fine.mapping, return_index=True)
    dof_map = fine_to_coarse[representatives]
    if not np.array_equal(dof_map[fine.mapping], fine_to_coarse):
        raise ValueError("Polar DOF split")
    left, right = dof_map[fine.left], dof_map[fine.right]
    use = left != right
    pairs = np.sort(np.c_[left[use], right[use]], axis=1)
    pairs, inverse = np.unique(pairs, axis=0, return_inverse=True)
    fine_rows = fine.active[representatives] // source["active"].shape[1]
    coarse_rows = active[first] // valid.shape[1]
    fine_distance = abs(
        source["latitude"][fine_rows[fine.left]]
        - source["latitude"][fine_rows[fine.right]]
    )
    coarse_distance = abs(
        coarse["latitude"][coarse_rows[left]] - coarse["latitude"][coarse_rows[right]]
    )
    factor = source["active"].shape[1] / valid.shape[1]
    distance_ratio = (
        np.cos(np.deg2rad(source["latitude"][fine_rows[fine.left]]))
        / np.cos(np.deg2rad(coarse["latitude"][coarse_rows[left]]))
        / factor
    )
    np.divide(
        fine_distance, coarse_distance, out=distance_ratio, where=coarse_distance > 0
    )
    conductance = np.bincount(inverse, weights=(fine.conductance * distance_ratio)[use])
    left, right = pairs.T
    mass = np.bincount(mapping, weights=(coarse["area"] * coarse["H"]).ravel()[active])
    area = np.bincount(mapping, weights=coarse["area"].ravel()[active])
    ndof = len(mass)
    matrix = coo_matrix(
        (
            np.r_[conductance, conductance, -conductance, -conductance],
            (np.r_[left, right, left, right], np.r_[left, right, right, left]),
        ),
        shape=(ndof, ndof),
    ).tocsr()
    matrix.eliminate_zeros()
    entries = matrix.tocoo()
    dof_rows = active[first] // valid.shape[1]
    keep = dof_rows[entries.row] == dof_rows[entries.col]
    line = coo_matrix(
        (entries.data[keep], (entries.row[keep], entries.col[keep])), shape=matrix.shape
    ).tocsr()
    return DiffusionGeometry(
        valid.shape, active, mapping, mass, area, matrix, line, left, right, conductance
    )
