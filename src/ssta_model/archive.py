"""Append-only observation batches. No archive is a numerical checkpoint."""

import json
from pathlib import Path
from tempfile import mkdtemp

import numpy as np
import xarray as xr
from netCDF4 import Dataset

from ssta_model.file_identity import digest
from ssta_model.services import Service

PROFILES = {"reference": ("f8", 0.0), "routine": ("i4", 0.0001), "visual": ("i2", 0.01)}
HEMS = ("north", "south")
SCHEMA = "SSTA-observations-1"


def pack(field, profile):
    """K, nearest even with zero offset. Most negative integer reserved for NaN."""
    dtype, step = PROFILES[profile]
    if field.dtype != np.float64 or np.isinf(field).any():
        raise ValueError("Original float64 observations required")
    if not step:
        return field
    info = np.iinfo(dtype)
    with np.errstate(over="ignore"):
        codes = np.rint(field / step)
    if np.any(abs(codes) > info.max):
        raise OverflowError("Temperature outside packing range")
    return np.where(np.isnan(field), info.min, codes).astype(dtype)


def _write(path, value):
    path.write_text(json.dumps(value, sort_keys=True, allow_nan=False))


def _read(path):
    return json.loads(path.read_text())


def _grid(f, g):
    for k, unit in [("latitude", "degrees_north"), ("longitude", "degrees_east")]:
        f.createDimension(k, len(g[k]))
        v = f.createVariable(k, "f8", (k,))
        v.units = unit
        v[:] = g[k]


def _geometry(path, g):
    with Dataset(path, "w") as f:
        _grid(f, g)
        for k, unit in [("active", "1"), ("area", "m2"), ("H", "m")]:
            v = f.createVariable(
                k,
                "i1" if k == "active" else "f8",
                ("latitude", "longitude"),
                zlib=True,
                complevel=1,
            )
            v.units = unit
            v[:] = g[k]


def _fields(path, g, meta, identity, h):
    f = Dataset(path, "w")
    try:
        _grid(f, g)
        f.setncatts(
            dict(
                Conventions="CF-1.10",
                collection_sha256=identity,
                profile=meta["profile"],
                member=meta["member"],
                hemisphere=h,
                history="Original execution snapshots; see collection.json and geometry-"
                + h
                + ".nc",
            )
        )
        f.createDimension("time", None)
        t = f.createVariable("time", "i8", ("time",))
        t.units = "hours since 1970-01-01 00:00:00"
        t.calendar = "proleptic_gregorian"
        dtype, step = PROFILES[meta["profile"]]
        for phase in meta["phases"]:
            v = f.createVariable(
                phase,
                dtype,
                ("time", "latitude", "longitude"),
                chunksizes=(1, *g["active"].shape),
                zlib=True,
                complevel=1,
                shuffle=True,
                fill_value=np.iinfo(dtype).min if step else np.nan,
            )
            v.setncatts(
                dict(
                    long_name=phase
                    + " fixed winter layer potential temperature anomaly",
                    units="K",
                    cell_methods="time: point",
                    rounding_bound_K=step / 2,
                )
            )
            if step:
                v.scale_factor = step
                v.add_offset = 0.0
            v.set_auto_maskandscale(False)
        return f
    except Exception:
        f.close()
        raise


class Collection:
    """One member, one trajectory. Keep the latest pin separately to detect truncation."""

    @classmethod
    def create(cls, path, run, *, profile="reference", cadence="monthly", member="0"):
        if profile not in PROFILES or cadence not in ("monthly", "daily", "half-day"):
            raise ValueError("Unknown observation policy")
        if run.service != Service.SCIENTIFIC and cadence != "monthly":
            raise ValueError("Dense callbacks require scientific service")
        if run.service == Service.INTERACTIVE and profile != "visual":
            raise ValueError("Interactive export is visual only")
        if not run.at_boundary:
            raise ValueError("Need a month boundary")
        run.check()
        path = Path(path)
        if path.exists():
            raise FileExistsError(path)
        stage = Path(mkdtemp(dir=path.parent, prefix=".collection-"))
        for h in HEMS:
            _geometry(stage / f"geometry-{h}.nc", run.geometry(h))
        _write(
            stage / "collection.json",
            dict(
                schema=SCHEMA,
                member=str(member),
                profile=profile,
                cadence=cadence,
                start=run.completed,
                phases=["B0"]
                if run.service == Service.INTERACTIVE
                else ["B0", "control"],
                execution=run.identity,
                geometry={h: digest(stage / f"geometry-{h}.nc") for h in HEMS},
            ),
        )
        stage.rename(path)
        return cls(path, digest(path / "collection.json"))

    def __init__(self, path, pin):
        self.path = Path(path)
        self.pin = pin
        self.verify()

    def verify(self, *, require_complete=False):
        """Check every committed byte against a trusted external tip, not staging debris."""
        root = self.path
        tip = digest(root / "collection.json")
        meta = _read(root / "collection.json")
        if meta["schema"] != SCHEMA or meta["profile"] not in PROFILES:
            raise ValueError("Unknown archive encoding")
        for h in HEMS:
            if digest(root / f"geometry-{h}.nc") != meta["geometry"][h]:
                raise ValueError("Changed geometry")
        end = meta["start"]
        blocks = []
        for i, p in enumerate(sorted(root.glob("batch-*"))):
            record = _read(p / "receipt.json")
            if (
                p.name != f"batch-{i:08d}"
                or record["previous"] != tip
                or record["start"] != end
                or record["end"] <= end
            ):
                raise ValueError("Broken observation chain")
            names = {"summary.json", "north.nc", "south.nc"}
            if (
                set(record["files"]) != names
                or {k.name for k in p.iterdir()} != names | {"receipt.json"}
                or any(digest(p / k) != record["files"][k] for k in names)
            ):
                raise ValueError("Changed observation batch")
            tip = digest(p / "receipt.json")
            end = record["end"]
            blocks.append(p)
        if tip != self.pin:
            raise ValueError("Collection pin mismatch")
        if require_complete and (
            meta["start"] != 0 or end != len(meta["execution"]["months"])
        ):
            raise ValueError("Collection does not cover the complete execution")
        self.meta, self.end, self.blocks = meta, end, tuple(blocks)
        return tip

    def append(self, run, months=1):
        """Advance from a clean boundary. On failure discard runner, not prior batches."""
        from contextlib import ExitStack

        meta = self.meta
        if _read(self.path / "collection.json") != meta:
            raise ValueError("Changed collection policy")
        if (
            type(months) is not int
            or months < 1
            or run.completed != self.end
            or not run.at_boundary
            or run.identity != meta["execution"]
            or run.completed + months > len(run.months)
        ):
            raise ValueError("Incompatible trajectory or duration")
        run.check()
        previous = (
            self.blocks[-1] / "receipt.json"
            if self.blocks
            else self.path / "collection.json"
        )
        if digest(previous) != self.pin:
            raise ValueError("Changed collection tip")
        target = self.path / f"batch-{len(self.blocks):08d}"
        if target.exists():
            raise FileExistsError(target)
        stage = Path(mkdtemp(dir=self.path, prefix=".writing-"))
        rows = {}
        grids = {h: run.geometry(h) for h in HEMS}
        with ExitStack() as stack:
            files = {
                h: stack.enter_context(
                    _fields(
                        stage / (h + ".nc"),
                        grids[h],
                        meta,
                        digest(self.path / "collection.json"),
                        h,
                    )
                )
                for h in HEMS
            }
            counts = {(phase, h): 0 for h in HEMS for phase in meta["phases"]}
            expected_count = 0
            for _ in range(months):
                month = np.datetime64(run.months[run.completed], "M")

                def store(phase, h, interval, x):
                    if meta["cadence"] == "daily" and interval % 2:
                        return
                    f = files[h]
                    i = counts[phase, h]
                    if meta["cadence"] != "monthly" and interval != (
                        i - expected_count + 1
                    ) * (2 if meta["cadence"] == "daily" else 1):
                        raise ValueError("Duplicate or missing observation")
                    stamp = (
                        int(month.astype("datetime64[h]").astype(int)) + 12 * interval
                    )
                    if not np.array_equal(np.isfinite(x), grids[h]["active"]):
                        raise ValueError("Changed observation support")
                    if phase == meta["phases"][0]:
                        f["time"][i] = stamp
                    f[phase][i] = pack(x, meta["profile"])
                    counts[phase, h] += 1

                monthly = meta["cadence"] == "monthly"
                rows[str(month)] = run.month(observe=None if monthly else store)
                days = int(
                    (
                        (month + 1).astype("datetime64[D]")
                        - month.astype("datetime64[D]")
                    ).astype(int)
                )
                if monthly:
                    for phase, h in counts:
                        store(phase, h, 2 * days, run.snapshot(phase, h))
                expected_count += {"monthly": 1, "daily": days, "half-day": days * 2}[
                    meta["cadence"]
                ]
                if set(counts.values()) != {expected_count} or any(
                    int(f["time"][-1])
                    != int((month + 1).astype("datetime64[h]").astype(int))
                    for f in files.values()
                ):
                    raise ValueError("Incomplete observation calendar")
        run.check()
        _write(stage / "summary.json", rows)
        _write(
            stage / "receipt.json",
            dict(
                previous=self.pin,
                start=self.end,
                end=run.completed,
                files={
                    k: digest(stage / k)
                    for k in ("north.nc", "south.nc", "summary.json")
                },
            ),
        )
        pin = digest(stage / "receipt.json")
        stage.rename(target)
        self.pin, self.end, self.blocks = pin, run.completed, (*self.blocks, target)
        return pin

    def summary(self, batch=-1):
        return _read(self.blocks[batch] / "summary.json")

    def open(self, hemisphere, batch=-1):
        """Lazy xarray view of a verified immutable batch; caller closes it."""
        if hemisphere not in HEMS:
            raise ValueError("Unknown hemisphere")
        ds = xr.open_dataset(self.blocks[batch] / (hemisphere + ".nc"))
        if (
            ds.attrs.get("collection_sha256") != digest(self.path / "collection.json")
            or ds.attrs.get("profile") != self.meta["profile"]
            or set(ds.data_vars) != set(self.meta["phases"])
            or any(
                v.attrs.get("units") != "K"
                or v.attrs.get("cell_methods") != "time: point"
                or v.encoding["dtype"] != np.dtype(PROFILES[self.meta["profile"]][0])
                or v.encoding.get("scale_factor", 0.0)
                != PROFILES[self.meta["profile"]][1]
                or v.encoding.get("add_offset", 0.0) != 0.0
                or v.attrs.get("rounding_bound_K")
                != PROFILES[self.meta["profile"]][1] / 2
                for v in ds.data_vars.values()
            )
        ):
            ds.close()
            raise ValueError("Invalid archive metadata")
        return ds
