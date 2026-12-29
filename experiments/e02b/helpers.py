"""Isolated source, schedule, output and manufactured reference probes."""

import hashlib
import sys
from pathlib import Path

import numpy as np
import xarray as xr

from ssta_model.analysis.attenuation import mode
from ssta_model.boundary_consistency import code_records
from ssta_model.core.advection_acceleration import load_kernel
from ssta_model.long_historical_reference import order
from ssta_model.physics.horizontal_diffusion import build_diffusion
from tests.portable_history import read, runners

from .common import sample, save
from .kernels import series


def polar(dx):
    # Manufactured unit depth and diffusivity, T=1-cos(colatitude), centre data.
    theta = np.deg2rad(np.arange(0, 20 + dx, dx))
    step = np.deg2rad(dx)
    lon = np.arange(0, 360, dx)
    a = np.cos(np.maximum(0, theta - step / 2))
    b = np.cos(theta + step / 2)
    area = (a - b)[:, None] * step * 6371229**2 * np.ones(len(lon))
    g = build_diffusion(
        90 - np.rad2deg(theta), lon, area, np.ones_like(area), area > 0, 1.0
    )
    t = np.broadcast_to((1 - np.cos(theta))[:, None], area.shape)
    loss = g.exchange(g.reduce(t, area.ravel()) / g.mass)
    integral = -loss[0]
    exact = 2 * np.pi * np.sin(step / 2) ** 2
    tendency = -g.expand(loss / g.mass)[:, 0]
    ref = (a + b) / 6371229**2
    return dict(
        dx=dx,
        inward=integral,
        exact=exact,
        ratio=integral / exact,
        relative_max=[max(abs(tendency[i:-1] / ref[i:-1] - 1)) for i in (0, 2)],
        cap_per_s=tendency[0],
        alternative_per_s=tendency[0] * (6371229 / 6371000) ** 2,
    )


def mutations(out):
    fixture = out / "src/ssta_model"
    fixture.mkdir(parents=True)
    p = fixture / "probe.py"
    p.write_text("x=1")
    before = code_records(out)
    p.write_text("x=2")
    assert before != code_records(out)
    # Copy to a distinct cache; never touch a mapped shared object.
    import shutil

    load_kernel(out / "native")
    shutil.copytree(out / "native", out / "bad")
    f = next((out / "bad").rglob("*.dylib"))
    f.write_bytes(f.read_bytes() + b"x")
    try:
        load_kernel(out / "bad")
    except ValueError as exc:
        assert "checksum mismatch" in str(exc)
        return True
    raise AssertionError("cache mutation missed")


def writers(out):
    rows = []
    ref = None
    for i in range(3):
        for j in range(3):
            k = (i + j) % 3
            r = runners()["L_control", "north"]
            t = np.where(r.data["active"], 0.0, np.nan)
            folder = out / f"{i}-{k}"
            y, timing = sample(
                lambda: r.month(
                    1, t, None, None, folder, completed_states=k > 0, detailed=k == 2
                )
            )
            with xr.open_dataset(folder / "states.nc") as ds:
                ds.load()
                np.testing.assert_array_equal(ds.temperature_anomaly.values[-1], y)
            with xr.open_dataset(folder / "tendencies.nc") as td:
                td.load()
            ledgers = [read(folder / (f + ".json")) for f in ("advection", "solves")]
            for records in ledgers:
                for record in records:
                    for key in (
                        "wall_seconds",
                        "diagnostics_seconds",
                        "matrix_setup_seconds",
                        "matrix_reused",
                    ):
                        record.pop(key, None)
            if ref is None:
                ref = y, td, ledgers
            np.testing.assert_array_equal(ref[0], y)
            xr.testing.assert_identical(ref[1], td)
            assert ref[2] == ledgers
            files = {
                p.name: [p.stat().st_size, 512 * p.stat().st_blocks]
                for p in folder.iterdir()
            }
            rows.append(
                dict(
                    schedule=k,
                    timing=timing,
                    files=files,
                    shape=ds.temperature_anomaly.shape,
                )
            )

    def write(z):
        target = out / f"copy{z}.nc"
        ds.to_netcdf(
            target,
            encoding={
                "temperature_anomaly": {"zlib": z, "complevel": 4}
                if z
                else {"zlib": False}
            },
        )
        with xr.open_dataset(target) as saved:
            xr.testing.assert_identical(ds, saved)

    return (
        rows,
        series({"raw": lambda: write(False), "compressed": lambda: write(True)}, 5),
        [(out / f"copy{z}.nc").stat().st_size for z in (False, True)],
    )


def run(out):
    out.mkdir()
    root = Path(".")

    def scan():
        return code_records(root)

    manifest, first = sample(scan)
    schedule, start = sample(order)
    assert len(schedule) == len(set(schedule)) == 1916

    def discover():
        return list(Path("src/ssta_model").rglob("*.py"))

    paths = discover()

    def opens():
        for p in paths:
            with p.open("rb"):
                pass

    def data():
        return [p.read_bytes() for p in paths]

    raw = data()

    def digest():
        return {
            str(p): hashlib.sha256(v).hexdigest()
            for p, v in zip(paths, raw, strict=True)
        }

    assert digest() == manifest
    times = series(
        dict(
            scan=scan,
            order=order,
            discover=discover,
            opens=opens,
            stat=lambda: [p.stat() for p in paths],
            read=data,
            digest=digest,
        ),
        5,
    )
    assert scan() == manifest and schedule == order()
    save(
        out / "source.json",
        dict(
            files=len(raw),
            bytes=sum(map(len, raw)),
            first=first,
            start=start,
            times=times,
            mutation=mutations(out),
            manifest=manifest,
        ),
    )
    save(out / "polar.json", [polar(dx) for dx in (2, 1, 0.5, 0.25)])
    save(
        out / "wave.json",
        [mode(dx, 320, 0.1, 2, 0, h, None) for dx in (40, 20, 10) for h in (6, 3)],
    )
    save(out / "writers.json", writers(out))


if __name__ == "__main__":
    run(Path(sys.argv[1]))
