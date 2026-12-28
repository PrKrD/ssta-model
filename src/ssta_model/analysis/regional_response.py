"""A04c: matched spatial metrics, recovery gates and factorial comparisons."""

from pathlib import Path

import numpy as np

from .regional_mesh import verify

WINDOWS = {
    "month": (0, 56),
    "week1": (0, 14),
    "week4": (42, 56),
    "half1": (0, 28),
    "half2": (28, 56),
}
DAYS = [0, 1, 3, 7, 14, 21, 28]


def average(x):
    return (0.5 * (x[0] + x[-1]) + x[1:-1].sum(axis=0)) / (len(x) - 1)


def ratio(delta, base, floor=1e-8):
    return delta / base if abs(base) >= floor else None


def spatial(x, area, labels):
    w = area / area.sum()
    mean = x @ w
    v = []
    for row in labels[:3]:
        grp = np.unique(row, return_inverse=True)[1]
        mat = (grp[:, None] == np.arange(grp.max() + 1)) * w[:, None]
        total = mat.sum(0)
        y = (x @ mat) / total
        verify(y @ total, mean)
        v.append(((y - mean[:, None]) ** 2) @ total)
        verify(((x - y[:, grp]) ** 2) @ w + v[-1], ((x - mean[:, None]) ** 2) @ w)
    if np.min(np.array(v[:-1]) - np.array(v[1:])) < -1e-12:
        raise ValueError("Non-nested")
    return dict(
        mean=mean, departure=v[0], C=v[0] - v[2], C12=v[0] - v[1], C24=v[1] - v[2]
    )


def compare(m, x, ref):
    rows = []
    for q in (90, 120):
        sel = m.complete.values.astype(bool) if q == 90 else np.ones(120, bool)
        mat = m.model_map.values[sel]
        verify(mat.sum(1), 1)
        y = x @ mat.T
        other = ref @ mat.T
        for shift in range(2):
            with np.load(Path("runs/a03/primary") / f"Q{q}_{shift}.npz") as z:
                a = z["area"]
                for k, j in [
                    ("lat", "latitude"),
                    ("lon", "longitude"),
                    ("area", "area"),
                ]:
                    np.testing.assert_array_equal(z[k], m[j].values[sel])
                u = spatial(y, a, z["labels"])
                v = spatial(other, a, z["labels"])
                w = a / a.sum()
                diff = (y - other) ** 2 @ w
                fields = u | {"ref_" + k: t for k, t in v.items()} | {"ms": diff}
                for name, (i, j) in (
                    WINDOWS
                    | {f"d{d}": (2 * d, 2 * d) for d in DAYS}
                    | {f"t{i}": (i, i) for i in range(57)}
                ).items():
                    r = {
                        k: average(t[i : j + 1]) if i != j else t[i]
                        for k, t in fields.items()
                    }
                    delta = r["C"] - r["ref_C"]
                    rows.append(
                        dict(
                            q=q,
                            shift=shift,
                            window=name,
                            **r,
                            rms=np.sqrt(r["ms"]),
                            delta=delta,
                            G=ratio(delta, r["C"]),
                            relative=ratio(delta, r["ref_C"]),
                        )
                    )
    return rows


def recovery(z, c, m, x, rows):
    idx = np.searchsorted(z.ids, m.node.values)
    ref = c.hist[:, m.node.values]
    errors = {}
    for q in [90, 120]:
        use = (
            (m.model_map.values[m.complete.values.astype(bool)] > 0).any(0)
            if q == 90
            else np.ones(len(idx), bool)
        )
        for label, a in [("area", z.area[idx]), ("volume", z.v[idx])]:
            w = a * use
            w = w / w.sum()
            rms = np.sqrt(average(((x - ref) ** 2) @ w))
            base = np.sqrt(average(ref**2 @ w))
            rel = ratio(rms, base, 1e-4)
            assert rel is not None and rel < 0.01
            errors[f"Q{q}_{label}"] = dict(
                rms=rms,
                base=base,
                relative=rel,
                maximum=abs(x[:, use] - ref[:, use]).max(),
            )
    r = rows[0]
    assert (r["q"], r["shift"], r["window"]) == (90, 0, "month") and abs(
        r["relative"]
    ) < 0.01
    return errors


def decision(records, distinct):
    def get(h, k, t):
        return records[h, k, t]["C"]

    gains = {}
    time = []
    for h in (600, 900):
        for k in ("parent", "linear", "shear"):
            a, b = get(h, k, 1), get(h, k, 2)
            if min(a, b) < 1e-8:
                return dict(outcome="C", cause="floor")
            time.append(abs(a - b) / b)
            if k != "parent":
                for t in (1, 2):
                    gains[h, k, t] = 1 - get(h, "parent", t) / get(h, k, t)
    halo = max(
        abs(gains[600, k, t] - gains[900, k, t])
        for k in ("linear", "shear")
        for t in (1, 2)
    )
    recon = max(
        abs(gains[h, "linear", t] - gains[h, "shear", t])
        for h in (600, 900)
        for t in (1, 2)
    )
    low, high = min(gains.values()), max(gains.values())
    valid = (
        max(time) < 0.01
        and halo < 0.01
        and recon < 0.02
        and distinct >= 0.001
        and (low > 0.10 or high <= 0.10)
        and (low > 0 or high <= 0)
    )
    return dict(
        outcome=("A" if low > 0.10 else "B") if valid else "C",
        temporal=max(time),
        halo=halo,
        reconstruction=recon,
        distinct=distinct,
        minimum=low,
        maximum=high,
    )
