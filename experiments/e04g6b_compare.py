"""Streaming monthly evidence and signed decomposition for the paired matrix."""

from functools import lru_cache

import numpy as np
import xarray as xr
from e04g5d_compare import comparison, grid
from e04g5d_gradients import jump
from e04g6b import BASE, HEMS, MONTHS, PHASES, ROOT, D, digest, fingerprint, read

from ssta_model.analysis.fidelity import moments, pool
from ssta_model.analysis.refinement import difference_statistics, percentile

OLD = D.parent / "e04g5d"
REF = "LU64-12"
DAY = "LU64-24"
GULF = "Gulf Stream"


@lru_cache
def result(tag):
    return read((BASE if tag == "base" else D / tag) / "result.json")


@lru_cache
def historical():
    return read(OLD / "completion.json")["products"]


@lru_cache(maxsize=256)
def state(tag, h, i, p="L0"):
    key = f"{p}/{h}/{MONTHS[i]}"
    if tag in ("fine", "daily"):
        folder = "peak/uF" if tag == "fine" else ("aD24" if i <= 12 else "lD24")
        path = OLD / folder / "output" / key / "states.nc"
        assert digest(path) == historical()[str(path.relative_to(ROOT))][0]
        with xr.open_dataset(path) as a:
            assert a.time.values[-1] == MONTHS[i] + 1
            return a.temperature_anomaly.values[-1]
    path = (BASE if tag == "base" else D / tag) / (key + ".npy")
    x = np.load(path, allow_pickle=False)
    assert (
        x.dtype == np.float64 and fingerprint(x) == result(tag)["records"][key]["state"]
    )
    return x


def check_donors(tag, h, i, hours, control, donors):
    if tag.startswith("d"):
        assert i == 25 and hours in (12, 24)
        key = f"L_control/{h}/{MONTHS[i]}"
        ref = result(f"uLU64-{hours}")["records"][key]
        start = result("base")["records"][f"L_control/{h}/{MONTHS[i - 1]}"]["state"]
        assert start == ref["initial"] == control["initial"]
        assert (
            ref["dt"] == hours * 3600
            and ref["solves"] * ref["dt"] == duration(i) * 86400
        )
        assert donors == [start, ref["state"]]
    else:
        assert donors == [control["initial"], control["state"]]


def verify(tag):
    t = read(D / tag / "trial.json")
    rows = result(tag)["records"]
    assert t["method"] == tag[1:] and t["target"] == 0.5
    assert t["hours"] == (12 if tag[1:] == "S" else int(tag[-2:]))
    assert t["service"] == ("scientific" if tag[1:] == "S" else "interactive")
    assert (t["first"], t["last"]) == {
        "a": (1, 12),
        "b": (1, 12),
        "l": (1, 60),
        "u": (25, 25),
        "v": (31, 31),
        "d": (25, 25),
    }[tag[0]]
    assert len(rows) == 4 * (t["last"] - t["first"] + 1)
    for k, v in t["identity"]["artifacts"].items():
        if k.endswith(".py"):
            path = ROOT / "experiments" / k
            if (
                k == "e04g6b.py"
                and v
                == "171c2b1b7c353ac9c26a9a34fbf985043ba279f78bf9ebedebe33d1ca88a14fd"
            ):
                assert tag[0] in "uv" and not tag[1:].startswith("X")
                path = D / "first" / k
            if (
                k == "e04g6b.py"
                and v
                == "9a2b0ffe04d714bb9dd21b83b58104dfbc862da0cb7e35bd33426c396b7e7dd2"
            ):
                assert tag[0] in "uvd"
                path = D / "second" / k
            assert digest(path) == v
    for h in HEMS:
        for i in range(t["first"], t["last"] + 1):
            month = MONTHS[i]
            seconds = float(
                ((month + 1).astype("datetime64[s]") - month.astype("datetime64[s]"))
                / np.timedelta64(1, "s")
            )
            control = rows[f"L_control/{h}/{month}"]
            for p in PHASES:
                k = f"{p}/{h}/{month}"
                row = rows[k]
                if i > t["first"]:
                    assert row["initial"] == rows[f"{p}/{h}/{month - 1}"]["state"]
                elif i > 1:
                    assert (
                        row["initial"]
                        == result("base")["records"][f"{p}/{h}/{month - 1}"]["state"]
                    )
                else:
                    assert row["initial"] == result("base")["records"][k]["initial"]
                if p == "L0":
                    check_donors(tag, h, i, t["hours"], control, row["donors"])
                else:
                    assert not row["donors"]
                if tag[0] in "bl" and i <= 12:
                    other = result("a" + tag[1:])["records"][k]
                    assert row["state"] == other["state"] and row["obs"] == other["obs"]
                if tag[1:] in (REF, "S"):
                    assert row["state"] == result("base")["records"][k]["state"]
                if tag[1:] != "S":
                    assert (
                        row["solves"] * row["dt"] == seconds
                        and row["dt"] == t["hours"] * 3600
                    )
                    assert (
                        len(row["health"]) == row["solves"]
                        and row["cfl"] <= 0.5 + 1e-12
                    )
                    if p == "L0":
                        assert row["steps"] == seconds / 86400 * 12
                    health = np.asarray(row["health"])
                    assert np.isfinite(health).all()
                    assert (health[:, :3].max(axis=0) <= [0.1, 100, 1]).all()
                    if tag[1:].startswith(("LU64", "CG64")):
                        assert (health[:, :2].max(axis=0) <= [1e-10, 1e-6]).all()
                else:
                    assert row["budget"] == result("base")["records"][k]["budget"]
    return t["identity"]


def metric(x, y, g, when, weights):
    wet = g["active"]
    a = g["area"][wet]
    v = a * g["H"][wet]
    r, c = x[wet], y[wet]
    e = c - r
    assert np.isfinite(e).all() and np.isnan(y[~wet]).all()
    peak = np.unravel_index(np.nanargmax(abs(y - x)), wet.shape)

    def mean(z):
        return float(a @ z / a.sum())

    u = r - mean(r)
    z = c - mean(c)
    var = mean(u * u)
    scale = np.sqrt(var * mean(z * z))
    gx, gy = jump(x)[wet], jump(y)[wet]
    valid = np.isfinite(gx) & np.isfinite(gy)
    return dict(
        time=str(when),
        area=moments(r, c, a, 1e-14, False),
        volume=moments(r, c, v, 1e-14, False),
        max_K=abs((y - x)[peak]),
        latitude=g["latitude"][peak[0]],
        longitude=g["longitude"][peak[1]],
        percentiles=percentile(abs(e), a, [95, 99]).tolist(),
        heat=1025 * 3990 * (v @ e),
        corr=mean(u * z) / scale if scale > 1e-28 else None,
        variance=mean(z * z) / var if var > 1e-28 else None,
        fraction=[mean(abs(e) > q) for q in (0.001, 0.01, 0.05)],
        sign=mean((abs(r) > 0.1) & (r * c < 0)),
        jumps=[
            np.sqrt(np.average(d[valid] ** 2, weights=a[valid]))
            for d in (gx, gy, gy - gx)
        ],
        extrema=[c.min() - r.min(), c.max() - r.max()],
        mode=(weights @ np.nan_to_num(y - x).ravel()).tolist(),
    )


def duration(i):
    return int(
        ((MONTHS[i] + 1).astype("datetime64[D]") - MONTHS[i].astype("datetime64[D]"))
        / np.timedelta64(1, "D")
    )


def pairs(tag, h, n):
    x = np.array([[state(tag, h, i, p) for i in range(1, n + 1)] for p in PHASES])
    assert tuple(PHASES) == ("L_control", "L0")
    return {"control": x[0], "B0": x[1], "contrast": x[1] - x[0]}


def trajectory(tag, n):
    out = {}
    for h in HEMS:
        g, masks = grid(h)
        w = np.load(D.parent / "e04g5b" / f"{h}-False.npz")["weights"]
        ref = pairs("base", h, n)
        data = pairs(tag, h, n)
        if tag[1:] == DAY:
            for i in range(n):
                for p, phase in zip(PHASES, ("control", "B0"), strict=True):
                    np.testing.assert_array_equal(
                        data[phase][i], state("daily", h, i + 1, p)
                    )
        for phase, x in ref.items():
            y = data[phase]
            rows = [
                metric(a, b, g, MONTHS[i] + 1, w)
                for i, (a, b) in enumerate(zip(x, y, strict=True), 1)
            ]
            regions = {}
            for name, m in masks.items():
                a, b = x[:, m], y[:, m]
                area = g["area"][m]
                if n > 12:
                    stats = comparison(a, b, area)
                else:
                    # No persistence estimate from one annual cycle.
                    weight = area / area.sum()
                    err = b - a
                    delta = b.std(0) - a.std(0)
                    stats = dict(
                        rms=np.sqrt(np.mean(err**2, axis=0) @ weight),
                        peak=abs(err).max(),
                        bias=(err @ weight).mean(),
                        sd_change=delta @ weight,
                        sd_rms=np.sqrt(delta**2 @ weight),
                        mean_peak=abs(err @ weight).max(),
                    )
                stats["means"] = [(z @ (area / area.sum())).tolist() for z in (a, b)]
                stats["peak_p99"] = (
                    max(percentile(abs(e), area, [99])[0] for e in b - a)
                    if name == GULF
                    else None
                )
                regions[name] = stats
            out[h + "/" + phase] = dict(rows=rows, regions=regions)
    for phase in ("control", "B0", "contrast"):

        def combine(indices):
            return pool(
                (duration(i), out[h + "/" + phase]["rows"][i - 1])
                for h in HEMS
                for i in indices
            )

        out[phase] = dict(
            total=combine(range(1, n + 1)),
            years=[combine(range(i, i + 12)) for i in range(1, n + 1, 12)],
            cycle=[combine(range(i, n + 1, 12))["area"]["rms_K"] for i in range(1, 13)],
            months=[combine([i])["area"]["rms_K"] for i in range(1, n + 1)],
        )
    return out


def fine(name):
    values = {}
    for h in HEMS:
        g, masks = grid(h)
        delta = state("l" + name, h, 25) - state("fine", h, 25)
        for k, m in masks.items():
            row = difference_statistics(delta, g["area"], m)
            row["pass"] = (
                row["rms_K"] <= 0.005
                and row["p99_K"] <= 0.010
                and row["maximum_K"] <= 0.05
            )
            values[h + "/" + k] = row
    return values


def split(a, b, c, d, w):
    # a=half LU, b=daily LU, c=half candidate, d=daily candidate
    t = b - a
    s = c - a
    daily = d - b

    def rms(x):
        return np.sqrt(np.average(x * x, weights=w))

    return [rms(x) for x in (t, s, daily, d - a, daily - s)] + [
        2 * np.average(t * daily, weights=w)
    ]


def interaction(method, block, n):
    data = {}
    for h in HEMS:
        g, masks = grid(h)
        for i in range(1, n + 1):
            args = [
                state(tag, h, i)
                for tag in (
                    "base",
                    "daily",
                    block + method + "-12",
                    block + method + "-24",
                )
            ]
            for k, m in masks.items():
                data.setdefault(h + "/" + k, []).append(
                    split(*(x[m] for x in args), g["area"][m])
                )
    return data
