"""Preserve direct overlap and production parent pathways separately."""

from pathlib import Path

import numpy as np
import xarray as xr
from a07 import D, check
from native_a07 import G, chunks
from scipy.sparse import csr_matrix, diags

from ssta_model import atmospheric_representation as e
from ssta_model.analysis.feedback_identification import anomaly
from ssta_model.analysis.pressure_span import ALL, RAW
from ssta_model.surface_feedback_diagnosis import observation_operators


def geometry(geom):
    path = Path(e.annual_config(Path("."))["inputs"]["preview_cache"])
    parts = []
    for h, offset, start in [("north", 0, 0), ("south", 101520, 440)]:
        with np.load(path / (h + ".npz")) as file:
            mp = file["native_mapping"]
        with xr.open_dataset(
            f"data/processed/cnes_cls22_candidate/supplied_{h}_native.nc"
        ) as ds:
            ok = ds.active.values.astype(bool)
            parts.append(
                [
                    mp[ok] + offset,
                    np.flatnonzero(ok) + start * 1440,
                    ds.area.values[ok],
                    ds.H.values[ok],
                ]
            )
    parent, src, a, h = map(np.concatenate, zip(*parts, strict=True))
    area = geom["area"]
    ids = np.flatnonzero(geom["active"])
    check(np.bincount(parent, a, minlength=len(area))[ids], area[ids], rtol=1e-12)
    mat = csr_matrix((a / area[parent], (parent, src)), shape=(len(area), 721 * 1440))
    mean = geom["depth"]
    check(
        np.bincount(parent, a * h, minlength=len(area))[ids] / area[ids],
        mean[ids],
        rtol=1e-12,
    )
    cv = np.zeros(len(area))
    cv[ids] = (
        np.sqrt(
            np.bincount(parent, a * (h - mean[parent]) ** 2, minlength=len(area))[ids]
            / area[ids]
        )
        / mean[ids]
    )
    return mat, cv


def main():
    geom, cells, area, _, _, op = e.common_geometry(Path("."))
    parent, cv = geometry(geom)
    with xr.open_dataset(RAW / "era5_sst_and_sea_ice_original.nc") as ds:
        (a, v), (w, volume) = observation_operators(Path("."), ds, cells)
    check(w, area, rtol=1e-12)
    depth = volume / w
    inv = np.zeros(len(cv))
    active = geom["active"]
    inv[active] = 1 / geom["depth"][active]
    applied = (diags(depth) @ op @ diags(inv) @ parent).tocsr()
    fields = [np.zeros((n, len(w))) for n in [574, 574, 180, 574]]
    complete = np.zeros(len(w))
    wet = np.zeros(721 * 1440, bool)
    coeff = np.zeros((24, len(w)))
    with np.load(D / "native.npz") as data:
        wet[data["ix"]] = data["ok"]
    for ix, _, s, q, _ in chunks():
        for out, mat, x in zip(
            fields, [a, a, v, applied], [s, q, s[300:480], s], strict=True
        ):
            block = mat[:, ix].tocsr()
            rows = np.flatnonzero(np.diff(block.indptr))
            if len(rows):
                cols = np.unique(block.indices)
                assert np.isfinite(x[:, cols]).all()
                out[:, rows] += (block[rows] @ x.T).T
        complete += a[:, ix].sum(1).A1
    check(complete, 1, rtol=1e-12)
    for h, off in [("north", 0), ("south", 101520)]:
        z = np.load(D.parent / "a05" / (h + "_pair") / (h + ".npz"))
        ids = z["ids"] + off
        rows = z["rows"]
        pc = np.load(D.parent / "a05/pressure" / (h + ".npz"))["pc"][:, :24]
        with xr.open_dataset(G / "coefficients" / (h + ".nc")) as ds:
            beta = ds.sst_projection.values.reshape(24, -1)[:, z["ids"]]
        coeff[:, rows] = (op[rows][:, ids] @ (beta / z["depth"]).T).T * depth[rows]
        check(
            pc.T @ anomaly(fields[3][:, rows], ALL) / 573,
            coeff[:, rows],
            atol=1e-10,
            rtol=1e-9,
        )
    with (D / "matched.npz").open("xb") as file:
        np.savez(
            file,
            s=fields[0],
            q=fields[1],
            volume=fields[2],
            applied=fields[3],
            open=(a @ wet.astype(float)) > 1 - 1e-12,
            cv=cv,
            depth=depth,
        )


if __name__ == "__main__":
    main()
