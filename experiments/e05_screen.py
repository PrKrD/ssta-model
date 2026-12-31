"""Matched payload screen, one temporary container at a time."""

import resource
import tempfile
from pathlib import Path
from time import perf_counter as clock

import numpy as np
from e05_work import D, atomic, mark, measure, read, sha
from netCDF4 import Dataset


def stacks():
    pins = read("runs/e04g6a/completion.json")["products"]
    files = {}
    arrays = []
    for h in ("north", "south"):
        for case in ("L0", "L_control"):
            paths = sorted(Path("runs/e04g6a/lS", case, h).glob("*.npy"))
            assert len(paths) == 60
            for p in paths:
                files[str(p)] = [sha(p), p.stat().st_size]
                assert files[str(p)] == pins[str(p)]
            arrays.append(np.stack([np.load(p) for p in paths[:12]]))
    atomic(D / "sources.json", files)
    return np.stack(arrays)


def bench(x, name):
    t = clock()
    good = np.isfinite(x)
    mask = good[:, 0]
    assert np.all(good == mask[:, None])
    step = 1.0
    z = x
    if name.startswith("f"):
        z = x.astype(name)
    if name.startswith(("q", "adaptive", "temporal", "spatial")):
        step = float(name[1:]) / 1000 if name.startswith("q") else 1e-4
        if name.startswith("adaptive"):
            step = np.nanmax(abs(x), axis=(2, 3), keepdims=True) / (
                127 if name.endswith("8") else 32767
            )
        codes = np.rint(np.where(good, x, 0) / step)
        if name == "temporal":
            codes[:, 1:] -= codes[:, :-1].copy()
        if name == "spatial":
            codes[:, :, :, 1:] -= codes[:, :, :, :-1].copy()
        limit = abs(codes).max()
        dtype = "i1" if limit <= 127 else "i2" if limit <= 32767 else "i4"
        assert limit <= np.iinfo(dtype).max
        if name not in ("temporal", "spatial"):
            codes[~good] = np.iinfo(dtype).min
        z = codes.astype(dtype)
    enc = clock() - t
    with tempfile.TemporaryDirectory(dir=D) as tmp:
        p = Path(tmp) / "trial.nc"
        t = clock()
        if name == "active":
            with p.open("wb") as f:
                np.savez_compressed(
                    f, mask=mask, **{str(i): a[:, mask[i]] for i, a in enumerate(x)}
                )
        else:
            with Dataset(p, "w") as f:
                for k, n in zip("ptyx", x.shape):
                    f.createDimension(k, n)
                kw = (
                    {}
                    if name == "raw"
                    else dict(
                        zlib=True,
                        complevel={"level4": 4, "level9": 9}.get(name, 1),
                        shuffle=name != "plain",
                        chunksizes=(1, 12, 24, 60)
                        if name == "tile"
                        else (1, 1, 141, 720),
                    )
                )
                v = f.createVariable(
                    "T", "u2" if name == "f2" else z.dtype, tuple("ptyx"), **kw
                )
                if z.dtype.kind == "i":
                    if np.ndim(step):
                        f.createVariable("scale", "f8", tuple("pt"))[:] = step[
                            :, :, 0, 0
                        ]
                    else:
                        v.scale_factor = step
                    if name in ("temporal", "spatial"):
                        f.createVariable("mask", "i1", tuple("pyx"), zlib=True)[:] = (
                            mask
                        )
                    else:
                        v.missing_value = np.iinfo(z.dtype).min
                v.set_auto_maskandscale(False)
                for i in range(12):
                    v[:, i] = z[:, i].view("u2") if name == "f2" else z[:, i]
        write = clock() - t

        def load(index):
            if name == "active":
                with np.load(p) as a:
                    y = np.full_like(x, np.nan)
                    for i, m in enumerate(a["mask"]):
                        y[i][:, m] = a[str(i)]
                    return y[index]
            with Dataset(p) as f:
                f.set_auto_maskandscale(False)
                chain = name in ("temporal", "spatial")
                b = f["T"][:] if chain else f["T"][index]
                if name == "f2":
                    b = b.view("f2")
                if b.dtype.kind != "i":
                    return b.astype(float, copy=False)
                if chain:
                    y = (
                        b.cumsum(axis=1 if name == "temporal" else 3)
                        * f["T"].scale_factor
                    )
                    return np.where(f["mask"][:][:, None], y, np.nan)[index]
                scale = (
                    np.broadcast_to(f["scale"][:][:, :, None, None], x.shape)[index]
                    if "scale" in f.variables
                    else f["T"].scale_factor
                )
                return np.where(b == f["T"].missing_value, np.nan, b * scale)

        times = {}
        for k, index in [
            ("all", Ellipsis),
            ("north", np.s_[:2]),
            ("map", np.s_[0, 9]),
            ("box", np.s_[0, :, 50:75, 50:110]),
            ("point", np.s_[0, :, 65, 80]),
        ]:
            ts = []
            for _ in range(3):
                t = clock()
                a = load(index)
                ts.append(clock() - t)
            times[k] = float(np.median(ts))
            if k == "all":
                y = a
            else:
                np.testing.assert_array_equal(y[index], a)
        assert np.array_equal(np.isfinite(y), good)
        if z.dtype == np.float64:
            assert x[good].tobytes() == y[good].tobytes()
        if name in ("temporal", "spatial"):
            np.testing.assert_array_equal(y, np.rint(x / step) * step)
        t = clock()
        sd = np.nanstd(y[:, :, mask.all(axis=0)], axis=1)
        stat = clock() - t
        d = y[good] - x[good]
        contrast = (y[::2] - y[1::2]) - (x[::2] - x[1::2])

        def rms(a):
            return float(np.sqrt(np.nanmean(a * a)))

        return dict(
            size=p.stat().st_size,
            allocated=p.stat().st_blocks * 512,
            dtype=z.dtype.str,
            encode=enc,
            write=write,
            read=times,
            sd_seconds=stat,
            rms=rms(d),
            relative=rms(d) / rms(x),
            maximum=float(abs(d).max()),
            contrast=rms(contrast),
            sd_bias=float((sd - x[:, :, mask.all(axis=0)].std(axis=1)).mean()),
            peak=resource.getrusage(0).ru_maxrss,
        )


if __name__ == "__main__":
    x = stacks()
    for name in "raw plain shuffle level4 level9 tile active f4 f2 q0.001 q0.01 q0.1 q0.25 q0.5 q1 q2 q5 q10 q50 adaptive8 adaptive16 temporal spatial".split():
        r = measure(
            "screen",
            "screen-" + name,
            lambda: bench(x, name),
            sha(D / "sources.json"),
            __file__,
        )
        print(name, r["size"], r["rms"], flush=True)
    mark("screen", "verified")
