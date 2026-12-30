"""Exact shared-state checks, inherited local gates and regional decade statistics."""

from functools import lru_cache
from unittest.mock import patch

import e04g5b_compare as prior
import numpy as np
import xarray as xr
from e04g5b_compare import grid as original_grid
from e04g5d import HEMS, MONTHS, PHASES, POLICIES, ROOT, WINDOWS, D, digest, read, save

from ssta_model.analysis.fidelity import field, pool
from ssta_model.analysis.long_reference import fronts

ARMS = tuple(k for k in POLICIES if k != "F")
PAIRS = [("R", k) for k in ("D25", "D50", "D24")] + [("D25", "D50"), ("D50", "D24")]


def folder(tag, h, m, p="L0"):
    return D / tag / "output" / p / h / str(m)


def verify(tag):
    root = D / tag
    t = read(root / "trial.json")
    r = read(root / "result.json")
    assert (t["method"], t["hours"], t["target"], t["first"], t["last"]) == (
        tag[1:],
        *POLICIES[tag[1:]],
        *WINDOWS[tag[0]],
    )
    assert t["calendar"] == MONTHS.astype(str).tolist()
    for k, v in t["identity"]["artifacts"].items():
        if k.endswith(".py"):
            assert digest(ROOT / "experiments" / k) == v
    for k, v in r["reference"].items():
        assert digest(ROOT / k) == v
    assert len(r["states"]) == 4 * (t["last"] - t["first"] + 1)
    for k, v in r["states"].items():
        assert digest(root / k) == v
    return r


@lru_cache
def grid(h):
    g, masks = original_grid(h)
    masks = masks.copy()
    if h == "south":
        masks["Agulhas"] = (
            fronts(g["latitude"][:, None], g["longitude"][None, :])["Agulhas"]
            & g["active"]
        )
        selected = np.zeros_like(g["active"])
        cells = read(ROOT / "runs/e04g5a/limits.json")[h]["geography"]["cells"]
        for cell in cells:
            selected |= (g["latitude"][:, None] == cell["lat"]) & (
                g["longitude"][None, :] == cell["lon"]
            )
        assert selected.sum() == len(cells) and g["active"][selected].all()
        masks["limiting"] = selected
    return g, masks


def local(tag, arm):
    start, end = WINDOWS[tag]
    right = tag + "D50" if arm == "reset" else "l" + arm
    with (
        patch.object(prior, "grid", grid),
        patch.object(prior, "folder", folder),
        patch.object(prior, "months", lambda _: MONTHS[start : end + 1].astype(str)),
    ):
        g = prior.gate(tag + "F", right)
    save(D / (tag + arm + "-gate.json"), g)
    return {k: g[k] for k in ("worst", "regions", "first", "count", "dates")}


def shared(a, b):
    if not np.all(np.isin(b.time.values, a.time.values)):
        raise ValueError("Missing physical date")
    ref = a.sel(time=b.time)
    for k in ("latitude", "longitude", "elapsed_seconds", "temperature_anomaly"):
        np.testing.assert_array_equal(ref[k], b[k])


def exact(left, right, start, end):
    n = 0
    for m in MONTHS[start : end + 1]:
        for h in HEMS:
            for p in PHASES:
                with (
                    xr.open_dataset(folder(left, h, m, p) / "states.nc") as a,
                    xr.open_dataset(folder(right, h, m, p) / "states.nc") as b,
                ):
                    shared(a, b)
                    n += len(b.time)
    return n


def series(x):
    """Monthly anomaly of the regional mean; February-first calendar blocks."""
    x = np.asarray(x)
    years = x.reshape(-1, 12)
    cycle = years.mean(0)
    z = (years - cycle).ravel()

    def corr(k):
        a, b = z[:-k], z[k:]
        if min(a.std(), b.std()) <= 1e-14:
            return None
        return float(np.corrcoef(a, b)[0, 1])

    ac = [corr(k) for k in range(1, 13)]
    return dict(
        mean=x.mean(),
        sd=x.std(),
        seasonal=cycle.std(),
        annual=years.mean(1).std(),
        min=x.min(),
        max=x.max(),
        anomaly_sd=z.std(),
        lag=ac,
        efold_month=next(
            (k for k, r in enumerate(ac, 1) if r is not None and r <= np.exp(-1)), None
        ),
    )


def comparison(a, b, w):
    """Area-weighted distribution of local temporal variability and paired errors."""
    w = w / w.sum()
    x, y = a @ w, b @ w
    e = b - a
    sd = a.std(0)
    diff = b.std(0) - sd
    return dict(
        rms=np.sqrt(np.mean(e**2, axis=0) @ w),
        peak=np.max(abs(e)),
        bias=(y - x).mean(),
        mean_peak=np.max(abs(y - x)),
        sd=sd @ w,
        sd_change=diff @ w,
        sd_rms=np.sqrt(diff**2 @ w),
        sd_max=np.max(abs(diff)),
        variance_change=(b.var(0) - a.var(0)) @ w,
        reference=series(x),
        candidate=series(y),
    )


def reduce_rows(rows):
    def group(part):
        return pool([(dt, row) for i, dt, row in rows if i in part])

    return dict(
        full=group(range(1, 121)),
        first=group(range(1, 61)),
        late=group(range(61, 121)),
        annual=[group(range(i, i + 12)) for i in range(1, 121, 12)],
        seasonal=[group(range(i, 121, 12)) for i in range(1, 13)],
        min_corr=min(
            r["area"]["correlation"]
            for _, _, r in rows
            if r["area"]["correlation"] is not None
        ),
        variance_range=[
            func(
                r["area"]["variance_ratio"]
                for _, _, r in rows
                if r["area"]["variance_ratio"] is not None
            )
            for func in (min, max)
        ],
        peak_quantiles=np.max(
            [r["area"]["abs_error_K"] for _, _, r in rows], 0
        ).tolist(),
    )


def load_fields(h, g):
    wet = g["active"]
    arrays = {}
    for arm in ARMS:
        a = np.empty((2, 120, wet.sum()))
        for i, m in enumerate(MONTHS[1:], 1):
            tag = ("a" if i <= 12 else "l") + arm
            for j, p in enumerate(PHASES):
                with xr.open_dataset(folder(tag, h, m, p) / "states.nc") as ds:
                    assert ds.time.values[-1] == m + 1
                    for k in ("latitude", "longitude"):
                        np.testing.assert_array_equal(ds[k], g[k])
                    x = ds.temperature_anomaly.values
                    assert (
                        x.dtype == np.float64
                        and np.isnan(x[-1, ~wet]).all()
                        and np.isfinite(x[-1, wet]).all()
                    )
                    if len(x) > 1:
                        np.testing.assert_array_equal(
                            x[0, wet], a[j, i - 2] if i > 1 else 0.0
                        )
                    a[j, i - 1] = x[-1, wet]
        arrays[arm] = a
    return arrays


def analyse():
    data = {}
    regions = {}
    plots = {}
    for h in HEMS:
        g, masks = grid(h)
        wet = g["active"]
        states = load_fields(h, g)
        weights = np.load(ROOT / f"runs/e04g5b/{h}-False.npz")["weights"][
            :, wet.ravel()
        ]
        for arm, a in states.items():
            plots[h + arm + "modes"] = a[1] @ weights.T
        for kind in ("B0", "contrast", "control"):
            values = {
                k: (x[1] - x[0] if kind == "contrast" else x[int(kind == "B0")])
                for k, x in states.items()
            }
            for left, right in PAIRS:
                key = left + "-" + right + "/" + kind
                a, b = values[left], values[right]
                print(h, key, flush=True)

                def expand(x):
                    out = np.full(wet.shape, np.nan)
                    out[wet] = x
                    return out

                if kind == "B0":
                    plots[h + key] = expand(abs(b - a).max(0))
                for i, m in enumerate(MONTHS[1:], 1):
                    dt = int(
                        ((m + 1).astype("datetime64[D]") - m.astype("datetime64[D]"))
                        / np.timedelta64(1, "D")
                    )
                    row = field(expand(a[i - 1]), expand(b[i - 1]), g, m + 1)
                    row["hemisphere"] = h
                    data.setdefault(key, []).append((i, dt, row))
                for name, mask in masks.items():
                    subset = mask[wet]
                    scope = h + "/" + name + "/" + key
                    regions[scope] = comparison(
                        a[:, subset], b[:, subset], g["area"][mask]
                    )
                    if left == "R" and name in (
                        "Gulf Stream",
                        "Agulhas",
                        "full_active",
                    ):
                        plots[scope] = np.stack(
                            [
                                x[:, subset] @ (g["area"][mask] / g["area"][mask].sum())
                                for x in (a, b)
                            ]
                        )
    save(D / "monthly.json", data)
    np.savez(D / "plots.npz", **plots)
    save(D / "regions.json", regions)
    return {
        key: {
            "both": reduce_rows(rows),
            **{
                h: reduce_rows([x for x in rows if x[2]["hemisphere"] == h])
                for h in HEMS
            },
        }
        for key, rows in data.items()
    }


if __name__ == "__main__":
    for f in D.glob("*/trial.json"):
        verify(f.parent.name)
    checks = {
        "restart": exact("lD50", "rD50", 61, 62),
        "historical": exact("yH", "aR", 1, 12),
        "repeat": exact("zH", "bR", 1, 12),
        "daily": exact("aD50", "aQ6", 1, 12) + exact("lD50", "lQ6", 13, 120),
    }
    save(D / "checks.json", checks)
    save(D / "gates.json", {t + k: local(t, k) for t in "uv" for k in (*ARMS, "reset")})
    save(D / "errors.json", analyse())
