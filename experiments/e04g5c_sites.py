"""Supplementary Agulhas and limiting-cell checks; no changes to 5b masks."""

import numpy as np
import xarray as xr
from e04g5b_compare import grid, limits, months
from e04g5c import CACHE, ROOT, D, admit, read, save
from e04g5c_compare import folder, verify

from ssta_model.analysis.long_reference import fronts
from ssta_model.analysis.refinement import difference_statistics


def southern(left, right):
    data, _ = grid("south")
    mask = (
        fronts(data["latitude"][:, None], data["longitude"][None, :])["Agulhas"]
        & data["active"]
    )
    cells = read(ROOT / "runs/e04g5a/limits.json")["south"]["geography"]["cells"]
    selected = np.zeros_like(mask)
    for row in cells:
        selected |= (data["latitude"][:, None] == row["lat"]) & (
            data["longitude"][None, :] == row["lon"]
        )
    assert selected.sum() == len(cells)
    out = {}
    for name in (left, right):
        verify(name)
    for month in months(right):
        with (
            xr.open_dataset(folder(left, "south", month) / "states.nc") as a,
            xr.open_dataset(folder(right, "south", month) / "states.nc") as b,
        ):
            assert len(b.time) > 1
            delta = (
                b.temperature_anomaly.values
                - a.temperature_anomaly.sel(time=b.time).values
            )
            for t, e in zip(b.time.values[1:], delta[1:], strict=True):
                out[str(t)] = [
                    difference_statistics(e, data["area"], m) for m in (mask, selected)
                ]
    return dict(
        n=len(cells),
        dates=len(out),
        failed=[t for t, v in out.items() if any(limits(x) for x in v)],
        peaks=[
            {k: max(v[i][k] for v in out.values()) for k in next(iter(out.values()))[i]}
            for i in (0, 1)
        ],
    )


def front(tag, g):
    data, masks = grid("north")
    y, x = read(D / "diagnosis.json")["cell"]
    # Active reconstructed donors on the four incident faces.
    idx = np.ravel_multi_index((y, x), g.shape)
    faces = np.flatnonzero((g.native_left == idx) | (g.native_right == idx))
    rows = []
    for m in months(tag):
        with xr.open_dataset(folder(tag, "north", m) / "states.nc") as ds:
            for t in ds.temperature_anomaly.values[1:]:
                z = t.ravel()[g.active]
                modes = []
                for f in faces:
                    k = g.donor[f]
                    i = g.axis[f]
                    left, right = g.slope_neighbours[2 * i : 2 * i + 2]
                    u, v = z[k] - z[left[k]], z[right[k]] - z[k]
                    enabled = (g.slope_y if i else g.slope_x)[k]
                    modes.append(
                        -1
                        if not enabled
                        else 0
                        if u * v <= 0
                        else int(np.argmin([2 * abs(u), 2 * abs(v), abs(u + v) / 2]))
                        + 1
                    )
                rows.append(modes)
            q = ds.temperature_anomaly.values[-1]
            a = masks["Gulf Stream"]
            jump = np.hypot(*np.gradient(q))
            peak = np.unravel_index(np.nanargmax(np.where(a, jump, np.nan)), q.shape)
    return dict(
        branches=rows[-1],
        switches=np.count_nonzero(np.diff(rows, axis=0), axis=0).tolist(),
        peak_index=list(map(int, peak)),
        peak_K_cell=float(jump[peak]),
        centre_K=float(q[y, x]),
    )


if __name__ == "__main__":
    checks = {}
    for mode, left in [("n", "n06125"), ("s", "sF"), ("a", "a06125")]:
        for key in ["BAB", "Q4", "Q6", "24500", "12500", "12250"]:
            checks[mode + key] = southern(left, mode + key)
    a, rs, _ = admit(CACHE)
    v = {
        t: front(t, rs["L0", "north"].grid)
        for t in ["n06125", "n12500", "n24500", "nBAB", "nQ4", "nQ6"]
    }
    a.verify()
    save(D / "sites.json", dict(south=checks, front=v))
