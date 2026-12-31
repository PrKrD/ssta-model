"""E05 product audits, decade partial reads, and bounded predictive recovery."""

import lzma
import tempfile
import zlib
from pathlib import Path
from time import perf_counter as clock

import numpy as np
from e05_inputs import geometry
from e05_work import D, measure, read, sha
from netCDF4 import Dataset

from ssta_model.archive import pack
from ssta_model.interactive_preview import verify_result


def products():
    original = D.parent / "e04g6c"
    pins = read(original / "integrity.json")["products"]
    detail = original / "V/L0/north/2008-02"
    out = {}
    for file in [
        detail / "states.nc",
        detail / "tendencies.nc",
        D / "preview/model/north.nc",
    ]:
        if original in file.parents:
            assert pins[str(file)][0] == sha(file)
        with Dataset(file) as f:
            out[str(file)] = dict(
                size=file.stat().st_size,
                sha=sha(file),
                variables={
                    k: [
                        v.dtype.str,
                        v.size * v.dtype.itemsize,
                        v.chunking(),
                        v.filters()["complevel"],
                    ]
                    for k, v in f.variables.items()
                    if v.ndim >= 2
                },
            )
            if file.name == "tendencies.nc":
                a = np.stack(
                    [v[:].filled(np.nan) for v in f.variables.values() if v.ndim == 2]
                )
                for name, codec, decode in [
                    ("xz", lzma.compress, lzma.decompress),
                    ("deflate", zlib.compress, zlib.decompress),
                ]:
                    t = clock()
                    b = codec(a.tobytes())
                    write = clock() - t
                    t = clock()
                    c = decode(b)
                    load = clock() - t
                    assert c == a.tobytes()
                    out[name] = dict(bytes=len(b), write=write, read=load)
    out["detail"] = {p.name: p.stat().st_size for p in detail.iterdir() if p.is_file()}
    p = original / "february/feb.npz"
    assert sha(p) == pins[str(p)][0]
    t = clock()
    with np.load(p) as f:
        raw = sum(f[k].nbytes for k in f.files)
    out["prior_restart"] = dict(size=p.stat().st_size, seconds=clock() - t, raw=raw)
    p = D / "preview"
    out["preview"] = sum(q.stat().st_size for q in p.rglob("*") if q.is_file())
    t = clock()
    assert verify_result(p)
    out["preview_verify"] = clock() - t
    t = clock()
    a = np.fromfile(p / "display/frames/0005.bin", "<f4")
    out["frame"] = [a.nbytes, clock() - t]
    out["legacy"] = {}
    for d in ["combined_preview_validation", "ekman_mean_gradient_validation"]:
        for model in (D.parent / d).glob("*/model"):
            out["legacy"][str(model)] = verify_result(model.parent, legacy=True)
    receipt = Path("runs/a02/sealed/receipt.json")
    assert (
        sha(receipt)
        == "02f373b48fc902ee160b255ea463cb40df22c83e7736261a81f027a1aae0bec6"
    )
    for h in ("north", "south"):
        p = receipt.parent / (h + "_effects.npz")
        assert sha(p) == read(receipt)["files"][str(p)][0]
        with np.load(p) as data:
            step = data["step"]
            out["A02-" + h] = dict(
                nonzero=int(np.count_nonzero(step)),
                routine=int(np.count_nonzero(pack(step, "routine"))),
                single=int(np.count_nonzero(step.astype("f4"))),
                peak=float(abs(step).max()),
            )
    g = geometry("north")
    m = g["active"] == 1
    r = read(D / "north-L0-D50.json")["result"]
    assert sha(r["path"]) == r["sha"]
    x = np.load(r["path"])
    with tempfile.TemporaryDirectory(dir=D) as tmp:
        for profile in ["reference", "routine", "visual"]:
            path = Path(tmp) / "ten.nc"
            t = clock()
            with Dataset(path, "w") as f:
                for k, n in zip("tyx", (120, *m.shape)):
                    f.createDimension(k, n)
                v = f.createVariable(
                    "T",
                    pack(x[0], profile).dtype,
                    tuple("tyx"),
                    chunksizes=(1, *m.shape),
                    zlib=True,
                    complevel=1,
                )
                if profile != "reference":
                    v.scale_factor = 0.0001 if profile == "routine" else 0.01
                    v.missing_value = np.iinfo(v.dtype).min
                    v.set_auto_maskandscale(False)
                a = np.full(m.shape, np.nan)
                for i, row in enumerate(x):
                    a[m] = row
                    v[i] = pack(a, profile)
            info = dict(size=path.stat().st_size, write=clock() - t)
            j, k = np.argwhere(m)[len(x[0]) // 2]
            for tag, idx in [("series", np.s_[:, j, k]), ("complete", np.s_[:])]:
                t = clock()
                with Dataset(path) as f:
                    b = f["T"][idx].filled(np.nan)
                info[tag] = clock() - t
            assert np.array_equal(np.isfinite(b), np.broadcast_to(m, b.shape))
            info["error"] = float(abs(b[:, m] - x).max())
            out[profile] = info
    q = pack(x, "routine").astype("i8")
    residual = np.diff(q, axis=0, prepend=np.zeros_like(q[:1]))
    residual[::12] = q[::12]
    decoded = residual.reshape(10, 12, -1).cumsum(1).reshape(q.shape)
    np.testing.assert_array_equal(q, decoded)
    residual[5] += 1
    damaged = residual.reshape(10, 12, -1).cumsum(1).reshape(q.shape)
    out["corrupt_months"] = np.flatnonzero((damaged != q).any(1)).tolist()
    assert out["corrupt_months"] == list(range(5, 12))
    out["missing_skip_to_key"] = bool(
        np.array_equal(
            residual[12:].reshape(9, 12, -1).cumsum(1).reshape(-1, q.shape[1]), q[12:]
        )
    )
    wave = 4e-5 * np.sin(np.arange(120) * np.pi / 6)
    out["weak_sd"] = [float(wave.std()), float(pack(wave, "routine").std() * 0.0001)]
    return out


if __name__ == "__main__":
    measure(
        "validation",
        "products",
        products,
        [
            sha(D / "preview/integrity.json"),
            sha(D / "north-L0-D50.json"),
            sha("src/ssta_model/archive.py"),
            sha("src/ssta_model/interactive_preview.py"),
        ],
        __file__,
    )
