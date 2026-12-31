"""Authenticated endpoints, not another integration."""

from pathlib import Path

import numpy as np
from e05_work import D, measure, read, sha
from netCDF4 import Dataset, num2date

from ssta_model.data.scientific import verified_products


def geometry(h):
    p = list(verified_products(Path.cwd(), h).values())[1]
    with Dataset(p) as f:
        return {
            k: v[:].filled(np.nan) if v.dtype.kind == "f" else np.asarray(v[:])
            for k, v in f.variables.items()
        }


def extract(h, case, method, pins):
    g = geometry(h)
    m = g["active"] == 1
    result = []
    records = {}
    for i, month in enumerate(np.datetime64("2008-02") + np.arange(120)):
        path = Path(
            "runs/e04g5d",
            ("a" if i < 12 else "l") + method,
            "output",
            case,
            h,
            str(month),
            "states.nc",
        )
        records[str(path)] = [sha(path), path.stat().st_size]
        assert records[str(path)] == pins[str(path)]
        with Dataset(path) as f:
            v = f["temperature_anomaly"]
            a = v[-1] if v.ndim == 3 else v[:]
            a = a.filled(np.nan)
            assert a.dtype == np.float64 and np.array_equal(np.isfinite(a), m)
            for k in ("latitude", "longitude"):
                np.testing.assert_array_equal(f[k][:], g[k])
            if "time" in f.variables:
                t = f["time"]
                assert (
                    str(num2date(np.asarray(t[:]).ravel()[-1], t.units, t.calendar))[
                        :10
                    ]
                    == str(month + 1) + "-01"
                )
            result.append(a[m])
    target = D / f"{h}-{case}-{method}.npy"
    with target.open("xb") as f:
        np.save(f, result)
    return dict(path=str(target), sha=sha(target), records=records)


if __name__ == "__main__":
    source = "runs/e04g5d/completion.json"
    pins = read(source)["products"]
    for h in ("north", "south"):
        for case in ("L0", "L_control"):
            for method in ("D50", "R"):
                key = f"{h}-{case}-{method}"
                print(key, flush=True)
                r = measure(
                    "validation",
                    key,
                    lambda: extract(h, case, method, pins),
                    sha(source),
                    __file__,
                )
                assert sha(r["path"]) == r["sha"]
