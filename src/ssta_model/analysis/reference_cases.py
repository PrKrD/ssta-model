"""Authenticated V04-B month-end comparisons for V04-L and V04-J2."""

from pathlib import Path

import numpy as np
import xarray as xr

from ssta_model.analysis import variability as stat
from ssta_model.analysis.historical_transport import REGION_NAMES
from ssta_model.analysis.unreconstructed_response import common_geometry
from ssta_model.atmospheric_forcing_characterization import read
from ssta_model.data.prepare import checksum
from ssta_model.expanded_annual_forcing import CONFIG, config
from ssta_model.long_historical_reference import OUT
from ssta_model.subsurface_anomaly_diagnosis import O01, O02, OBSERVATIONS

BROOT = Path("runs/scientific_analysis/v04b_prescribed_subsurface")
SUPPORT = Path("runs/scientific_analysis/v03e_transport_boundary_diagnosis")
FROZEN = Path(OUT) / "frozen_retained_scientific_inputs.json"
FROZEN_SHA = "b788870ab9a9290bbb3acddcb4f6b5c2e29fa485eab4d8d9b8563c704f81959d"
SUPPORT_SHA = "75e2e9e590ca84df44c7f64c4263e879efb5519030c1a37bc9055958d7c84e55"
PHASE = {"B0": "B0", "B_control": "control"}
B_SEAL = "b6f95b538974ee6d57a421afb55fbb91d5944d03b8775af90353ada85ec935f7"
J_SEAL = "9af0e61f4d49942139475b823799237c896921a05f1caf9e436917e2f9062f18"
JROOT = Path("runs/scientific_analysis/v04j2_damping_sensitivity")
DATES = (np.datetime64("2008-02") + np.arange(61)).astype("datetime64[ns]")


def require(ok, message):
    if not ok:
        raise ValueError(message)


def verified(root, relative, expected, files):
    key = str(relative)
    p = root / relative
    require(
        expected
        and p.is_file()
        and not p.is_symlink()
        and not any(
            x.is_symlink() for x in p.parents if x != root and root in x.parents
        ),
        f"Missing or unbound scientific input: {key}",
    )
    digest = checksum(p)
    require(digest == expected, f"Scientific input checksum mismatch: {key}")
    files[key] = digest
    return p


def context(root, stage):
    """Authenticate input files before constructing the original O01/O02 operator."""
    files = {}
    frozen = read(verified(root, FROZEN, FROZEN_SHA, files))

    def original(name):
        return verified(root, name, frozen.get("ssta-model/" + str(name)), files)

    files[CONFIG] = checksum(root / CONFIG)
    reference = Path(config(root)["inputs"]["reference"])
    for h in ("north", "south"):
        original(reference / f"{h}_geometry_initial.nc")
        original(f"data/processed/cnes_cls22_candidate/E3_{h}_coarse.nc")
    original(Path(O01) / "model_volume_weights.npz")
    grid = original(Path(O02) / "common_grid_model.nc")
    support = read(verified(root, SUPPORT / "integrity.json", SUPPORT_SHA, files))
    for name in ["common_support_classification.nc"] + (
        ["support_contrast_maps.nc"] if stage == "primary" else []
    ):
        path = SUPPORT / name
        verified(root, path, support.get(str(path)), files)
    if stage in ("observations", "primary", "spectra", "damping"):
        original(OBSERVATIONS)
    if stage in ("primary", "damping"):
        # quadratic() uses the observational V04-A diagnostic in addition to
        # the simulated increments. It is not part of the L input freeze.
        original_a = Path("runs/scientific_analysis/v04a_subsurface_anomaly_diagnosis")
        path = original_a / "subsurface_anomalies.nc"
        verified(
            root,
            path,
            "4bd8fd184fa67461564404e46df32cc33c6177678687335b6049c6e9c93dd580",
            files,
        )
    if stage == "primary":
        j2 = read(verified(root, JROOT / "integrity.json", J_SEAL, files))
        for h in ("north", "south"):
            path = JROOT / f"analytical_{h}.nc"
            verified(root, path, j2.get(str(path)), files)
    if stage in ("observations", "damping"):
        for region in REGION_NAMES:
            slug = region.replace(" ", "_")
            for kind in (
                ["observed_basis", "Argo_A"]
                if stage == "damping"
                else ["observed_basis"]
            ):
                original(Path(O02) / f"eof_primary_{slug}_{kind}.nc")
            if region in REGION_NAMES[3:]:
                original(Path(O02) / f"pairs_{slug}.npz")
    geometry = common_geometry(root)
    geom, cells, area, groups, weights, _ = geometry
    with xr.open_dataset(grid) as d:
        require(
            len(cells) == len(np.unique(cells))
            and np.all(cells >= 0)
            and np.all(np.isfinite(d.latitude))
            and np.all(np.isfinite(d.longitude))
            and np.all(d.H_m.values > 0),
            "Invalid O02 footprint geometry",
        )
    require(
        np.all(np.isfinite(area) & (area > 0))
        and all(g.shape == cells.shape for g in groups.values()),
        "Invalid area or support",
    )
    require(
        weights.shape == (len(cells), len(geom["active"]))
        and np.all(np.isfinite(weights.data) & (weights.data >= 0))
        and np.all(weights.sum(1).A1 > 0)
        and not weights[:, ~geom["active"]].nnz,
        "Invalid volume operator",
    )
    return geometry, files


def _field(ds, dims, phase, hemisphere=None):
    require("temperature_anomaly" in ds, "Missing temperature_anomaly")
    v = ds.temperature_anomaly
    require(v.dims == dims, f"{phase}: expected dimensions {dims}")
    units = []
    for attrs in (ds.attrs, v.attrs):
        for key, value in (
            ("experiment", "V04-B"),
            ("phase", phase),
            ("case", "B_control" if phase == "control" else "B0"),
            ("hemisphere", hemisphere),
        ):
            require(
                key not in attrs or attrs[key] == value, f"{phase}: contradictory {key}"
            )
        for key in ("units", "temperature_units"):
            if key in attrs:
                units.append(attrs[key])
        require(
            "time: mean" not in attrs.get("cell_methods", ""),
            f"{phase}: monthly mean is not an endpoint",
        )
    require(units and all(u == "K" for u in units), f"{phase}: expected K units")
    return v


def resolve(root, case, geometry, *, native=False):
    """Return completed common endpoints, dependency record and optional native series."""
    require(case in PHASE, f"Unknown V04-B case: {case}")
    phase = PHASE[case]
    geom, cells, _, _, weights, _ = geometry
    files = {}
    seal = BROOT / "integrity.json"
    post = BROOT / "postseal_publication_evidence.json"
    files[str(post)] = checksum(root / post)
    require(
        read(root / post).get("integrity_manifest_sha256") == B_SEAL,
        "Unrecognised V04-B publication identity",
    )
    manifest = read(verified(root, seal, B_SEAL, files))

    def bound(path):
        return verified(root, path, manifest.get(str(path)), files)

    definition = read(bound(BROOT / "definition.json"))
    sim = definition.get("configuration", {}).get("simulation", {})
    require(
        sim.get("first_month") == "2008-02"
        and sim.get("last_month") == "2013-01"
        and sim.get("intervals") == 60
        and sim.get("initialization") == "exact_zero"
        and np.datetime64(sim.get("initial_time")) == DATES[0],
        "Wrong V04-B simulation definition",
    )
    identity = dict(experiment="V04-B", case=case, phase=phase, files=files)
    compact = BROOT / "response" / f"{case}_common_grid.nc"
    if not native and ((root / compact).exists() or (root / compact).is_symlink()):
        with xr.open_dataset(bound(compact)) as ds:
            v = _field(ds, ("time", "cell"), phase)
            require(
                "time" in ds.coords and np.array_equal(ds.time.values, DATES[1:]),
                f"{case}: wrong completed endpoints",
            )
            require(
                "cell" in ds.coords
                and np.array_equal(ds.cell.values, cells)
                and len(np.unique(cells)) == len(cells),
                f"{case}: wrong footprint order",
            )
            if "forcing_month" in ds:
                require(
                    np.array_equal(
                        ds.forcing_month.values.astype("datetime64[M]"),
                        DATES[:-1].astype("datetime64[M]"),
                    ),
                    "Wrong forcing labels",
                )
            for coord in ("latitude", "longitude"):
                if coord in ds:
                    with xr.open_dataset(root / O02 / "common_grid_model.nc") as grid:
                        require(
                            np.array_equal(ds[coord], grid[coord]), f"Wrong {coord}"
                        )
            values = v.values
            require(np.isfinite(values).all(), f"{case}: nonfinite compact values")
            return values, dict(identity, route="compact"), None
    index = read(bound(BROOT / "monthly_state_index.json"))
    parts = []
    paths = {}
    offset = 0
    for h in ("north", "south"):
        rows = index.get(f"{phase}_{h}", [])
        require(
            len(rows) == len(DATES), f"{case}: missing or incomplete {h} state index"
        )
        series = []
        paths[h] = []
        for i, (date, row) in enumerate(zip(DATES, rows, strict=True)):
            month = str(DATES[i - 1])[:7]
            path = (
                BROOT / phase / h / month / "states.nc"
                if i
                else BROOT / f"initial_{h}.nc"
            )
            require(
                row.get("path") == str(path) and np.datetime64(row.get("time")) == date,
                f"{case}: wrong phase, hemisphere or endpoint at {path}",
            )
            with xr.open_dataset(bound(path)) as d:
                dims = ("latitude", "longitude")
                v = _field(d, ("time", *dims) if i else dims, phase, h)
                require(
                    all(coord in d.coords for coord in v.dims),
                    f"{case}: missing coordinates in {path}",
                )
                lat, lon = np.meshgrid(
                    d.latitude.values, d.longitude.values, indexing="ij"
                )
                span = slice(offset, offset + lat.size)
                active = geom["active"][span]
                require(
                    np.array_equal(lat.ravel(), geom["lat"][span])
                    and np.array_equal(lon.ravel(), geom["lon"][span])
                    and np.all(lat > 0 if h == "north" else lat < 0),
                    f"{case}: wrong {h} coordinates",
                )
                if i:
                    times = d.time.values
                    require(
                        d.attrs.get("accepted") == 1
                        and d.attrs.get("month") == month
                        and d.attrs.get("forcing_month", month) == month
                        and len(times)
                        and times[-1] == date
                        and times[0] >= DATES[i - 1]
                        and np.all(times[1:] > times[:-1]),
                        f"{case}: invalid forcing month or endpoint {path}",
                    )
                    paths[h].append(str(path.parent))
                    x = v.isel(time=-1).values.ravel()
                else:
                    x = v.values.ravel()
                    require(
                        np.datetime64(d.attrs.get("time")) == date
                        and np.all(x[active] == 0),
                        f"{case}: wrong initial state",
                    )
                require(
                    np.isfinite(x[active]).all(),
                    f"{case}: nonfinite active state {path}",
                )
                series.append(np.where(active, x, np.nan))
        parts.append(np.array(series))
        offset += lat.size
    full = np.concatenate(parts, axis=1)
    values = stat.aggregate_model(weights, full, geom["active"])[1:]
    require(np.isfinite(values).all(), f"{case}: invalid mapped endpoint")
    return values, dict(identity, route="native"), (full, paths) if native else None
