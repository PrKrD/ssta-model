"""E05 paired physical endpoint and dense-cadence validation."""

import numpy as np
from e05_inputs import geometry
from e05_work import D, mark, measure, read, sha
from netCDF4 import Dataset


def rms(x):
    return float(np.sqrt(np.mean(x * x)))


def errors(x, y):
    d = y - x
    return dict(
        rms=rms(d),
        relative=rms(d) / rms(x),
        bias=float(d.mean()),
        mae=float(abs(d).mean()),
        maximum=float(abs(d).max()),
        p95=float(np.percentile(abs(d), 95)),
        p99=float(np.percentile(abs(d), 99)),
        variance=float(y.var() / x.var()),
        sign=float(np.mean(np.sign(x) != np.sign(y))),
        zeros=float(np.mean(y == 0)),
        threshold=float(np.mean((abs(x) >= 0.5) != (abs(y) >= 0.5))),
        extrema=[float(y.min() - x.min()), float(y.max() - x.max())],
    )


def regions(g, m, x):
    lat, lon = np.broadcast_arrays(g["latitude"][:, None], g["longitude"][None, :])
    depth = g["H"][m]
    q = abs(g["east"][m]) + abs(g["south"][m])
    z = g["up_m3_s"][m] / (g["area"][m] * depth)
    result = dict(
        all=np.ones(m.sum(), bool),
        shallow=depth <= np.percentile(depth, 10),
        deep=depth >= np.percentile(depth, 90),
        high=abs(lat[m]) >= 60,
        coastal=g["active_fraction"][m] < 1,
        boundary=g["boundary_adjacent"][m] == 1,
        transport=q >= np.nanpercentile(q, 95),
        up=z >= np.nanpercentile(z, 95),
        weak=x.std(0) <= np.percentile(x.std(0), 10),
    )
    for k, a, b, c, d in [
        ("Gulf", 30, 45, 280, 315),
        ("Kuroshio", 30, 45, 130, 165),
        ("Agulhas", -46, -30, 10, 40),
    ]:
        result[k] = ((lat >= a) & (lat <= b) & (lon >= c) & (lon <= d))[m]
    return {k: v for k, v in result.items() if v.any()}


def stats(s):
    t = np.arange(len(s))
    return np.array(
        [
            s.mean(),
            s.std(),
            np.corrcoef(s[1:], s[:-1])[0, 1],
            np.corrcoef(s[12:], s[:-12])[0, 1],
            np.polyfit(t / 12, s, 1)[0],
            s.reshape(-1, 12).mean(0).std(),
            s.reshape(-1, 12).mean(1).std(),
            np.sum(abs(np.fft.rfft(s - s.mean())[1 : len(s) // 12]) ** 2) / len(s) ** 2,
            s.min(),
            s.max(),
        ]
    )


def assess(x, y, g, m, boxes):
    area = g["area"][m]
    vol = area * g["H"][m]
    r = errors(x, y)
    d = y - x
    r.update(
        area=rms(d * np.sqrt(area / area.mean())),
        volume=rms(d * np.sqrt(vol / vol.mean())),
        heat_J=float(abs(d @ vol * 1025 * 3990).max()),
        sd_max=float(abs(x.std(0) - y.std(0)).max()),
        corr_min=min(float(np.corrcoef(a, b)[0, 1]) for a, b in zip(x, y)),
    )
    index = np.full(m.shape, -1)
    index[m] = np.arange(m.sum())
    use = m & np.roll(m, -1, axis=1)
    i, j = index[use], np.roll(index, -1, axis=1)[use]
    a, b = x[:, i] - x[:, j], y[:, i] - y[:, j]
    r["front"] = dict(
        rms=rms(a - b),
        peak_moves=int((abs(a).argmax(1) != abs(b).argmax(1)).sum()),
        tail_change=float(
            np.mean(
                (abs(a) > np.percentile(abs(a), 99))
                != (abs(b) > np.percentile(abs(a), 99))
            )
        ),
    )
    r["regions"] = {}
    for k, u in boxes.items():
        w = area * u
        w /= w.sum()
        s = x @ w
        z = y @ w
        r["regions"][k] = dict(
            n=int(u.sum()),
            original=stats(s).tolist(),
            change=(stats(z) - stats(s)).tolist(),
            monthly=float(abs(z - s).max()),
            spectrum=float(
                np.linalg.norm(
                    abs(np.fft.rfft(z - z.mean())) ** 2
                    - abs(np.fft.rfft(s - s.mean())) ** 2
                )
                / np.linalg.norm(abs(np.fft.rfft(s - s.mean())) ** 2)
            ),
        )
    return r


def validate(h):
    g = geometry(h)
    m = g["active"] == 1

    def load(c, method):
        r = read(D / f"{h}-{c}-{method}.json")["result"]
        assert sha(r["path"]) == r["sha"]
        return np.load(r["path"])

    x, c = load("L0", "D50"), load("L_control", "D50")
    b, a = load("L0", "R"), load("L_control", "R")
    for key, v in [("L0", x), ("L_control", c)]:
        for i, p in enumerate(sorted((D.parent / "e04g6a/lS" / key / h).glob("*.npy"))):
            assert sha(p) == read(D / "sources.json")[str(p)][0]
            np.testing.assert_array_equal(v[i], np.load(p)[m])
    boxes = regions(g, m, x)
    out = {}
    for name, q in [
        ("routine", lambda v: np.rint(v / 1e-4) * 1e-4),
        ("visual", lambda v: np.rint(v / 0.01) * 0.01),
        ("single", lambda v: v.astype("f4").astype(float)),
    ]:
        y, z = q(x), q(c)
        rows = {
            k: assess(v, w, g, m, boxes)
            for k, v, w in [("B0", x, y), ("control", c, z), ("own", x - c, y - z)]
        }
        for label, left, right in [
            ("paired", x, c),
            ("numerical", x, b),
            ("controlNumerical", c, a),
            ("net", x - c, b - a),
        ]:
            delta = left - right
            parents = y - z - (q(b) - q(a)) if label == "net" else q(left) - q(right)
            rows[label] = dict(
                signal=rms(delta),
                direct=errors(delta, q(delta)),
                parents=errors(delta, parents),
                joint=errors(left, q(right) + q(delta)),
            )
        rows["holdout"] = {}
        for k, v, w in [("B0", x, y), ("control", c, z)]:
            rows["holdout"][k] = assess(v[12:60], w[12:60], g, m, boxes)
        out[name] = rows
    return out


def dense(h):
    p = D.parent / "e04g6c/V/L0" / h / "2008-02/states.nc"
    assert sha(p) == read(D.parent / "e04g6c/integrity.json")["products"][str(p)][0]
    with Dataset(p) as f:
        x = f["temperature_anomaly"][1:].filled(np.nan)
        assert len(x) == 58 and np.all(np.diff(f["elapsed_seconds"][:]) == 43200)
        meta = dict(filters=f["temperature_anomaly"].filters(), size=p.stat().st_size)
    m = np.isfinite(x[0])
    x = x[:, m]
    mu = np.zeros(len(x[0]))
    ss = mu.copy()
    for i, v in enumerate(x, 1):
        d = v - mu
        mu += d / i
        ss += d * (v - mu)
    np.testing.assert_allclose(ss / i, x.var(0), atol=1e-15)
    out = {"source": meta, "mean_endpoint": rms(x[-1] - mu)}
    for k, y in [
        ("half", x),
        ("daily", x[1::2]),
        ("dailyMean", x.reshape(29, 2, -1).mean(1)),
        ("endpoint", x[-1:]),
        ("mean", mu[None]),
    ]:
        z = y.repeat(len(x) // len(y), axis=0)
        out[k] = dict(
            bytes=y.nbytes,
            sd=rms(y.std(0)),
            max=float(y.max()),
            min=float(y.min()),
            lost_peak=float((x.max(0) - y.max(0)).mean()),
            reconstruction=rms(x - z),
            lag_day=float(np.corrcoef(z[2:].ravel(), z[:-2].ravel())[0, 1]),
            events=int((abs(z) > 0.5).sum()),
            high_power=float(np.mean(abs(np.fft.rfft(z, axis=0)[15:]) ** 2) / 58**2),
        )
    return out


if __name__ == "__main__":
    for h in ("north", "south"):
        measure(
            "cadence",
            "dense-" + h,
            lambda: dense(h),
            sha("runs/e04g6c/integrity.json"),
            __file__,
        )
        keys = {p.name: sha(p) for p in D.glob(h + "-*.json")}
        keys["geometry"] = sha("experiments/e05_inputs.py")
        measure("validation", "stats-" + h, lambda: validate(h), keys, __file__)
    mark("cadence", "verified")
    mark("validation", "verified")
