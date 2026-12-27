"""Run from repository root with a new output name under runs/a02."""

import argparse
import json
import resource
import time
from pathlib import Path

import numpy as np
import xarray as xr

from ssta_model.analysis import dry_face as audit
from ssta_model.analysis import reference_cases as cases
from ssta_model.analysis.transport_coverage import wet_face_lengths
from ssta_model.core.advection_acceleration import load_kernel
from ssta_model.data.prepare import checksum
from ssta_model.fixed_layer_baseline import geometry_identity
from ssta_model.physics.paired_exchange import paired_exchange

MONTHS = [f"2012-{i:02}" for i in range(1, 13)]
HEMIS = ("north", "south")
B = cases.BROOT
ROOT = Path(".")
A01 = Path("runs/a01/sealed/audit.json")


def save(path, data):
    with path.open("x") as f:
        json.dump(data, f, indent=2, allow_nan=False, default=lambda v: v.item())


def inputs():
    geometry, files = cases.context(ROOT, "long")
    for p in [
        "physics/muscl_kernel.c",
        "analysis/modern_circulation.py",
        "analysis/transport_coverage.py",
        "data/model_inputs.py",
        "analysis/reference_cases.py",
        "analysis/era5_comparison.py",
        "analysis/historical_transport.py",
        "analysis/paint_drop_audit.py",
        "analysis/unreconstructed_response.py",
    ]:
        src = Path("src/ssta_model") / p
        files[str(src)] = checksum(src)

    def verify(path, sha):
        return cases.verified(ROOT, path, sha, files)

    def read(path):
        return json.loads(path.read_bytes())

    proof = read(
        verify(A01, "06fc3b2e236822ec403c86d5ad0ee81ae26df159290e0c7d60c919dab9c924b5")
    )
    q = Path("runs/scientific_analysis/v04q3/final/matched.nc")
    with xr.open_dataset(verify(q, proof["files"][str(q)]["sha256"])) as ds:
        np.testing.assert_array_equal(ds.cell, proof["Q_cells"])
        np.testing.assert_array_equal(ds.whole, proof["complete"])
        np.testing.assert_array_equal(geometry[1][ds.original_index.values], ds.cell)
        ids = [ds.cell.values, ds.whole.values]
        for selected in ids:
            nodes = ds.node.values[
                (ds.model_map.values[np.isin(ds.cell, selected)] > 0).any(0)
            ]
            expected = geometry[4][np.isin(geometry[1], selected)].sum(0).A1 > 0
            np.testing.assert_array_equal(np.sort(nodes), np.flatnonzero(expected))
    manifest = read(verify(B / "integrity.json", cases.B_SEAL))

    def sealed(path):
        return verify(path, manifest.get(str(path)))

    external = read(sealed(B / "external_inputs.json"))
    index = read(sealed(B / "monthly_state_index.json"))
    physics = read(sealed(B / "definition.json"))["configuration"]["physics"]
    assert physics["rho"] * physics["cp"] == audit.RHO_CP
    selections = {}
    for h in HEMIS:
        mapping = next(
            Path(k).relative_to(Path.cwd())
            for k in external
            if "/preview/" in k and k.endswith("/" + h + ".npz")
        )
        verify(mapping, external[str(mapping.resolve())])
        for month in MONTHS:
            for phase in ["B0", "control"]:
                path = B / phase / h / month / "states.nc"
                (row,) = [r for r in index[phase + "_" + h] if r["path"] == str(path)]
                assert np.datetime64(row["time"]) == np.datetime64(month) + 1
                sealed(path)
            e = read(sealed(B / "B0" / h / month / "execution.json"))
            assert not e["control"] and e["month"] == month
            s = e["source_selection"]
            assert s["support"] == "e3_complete_known_faces"
            assert selections.setdefault(h, (s, mapping, e["geometry_identity"])) == (
                s,
                mapping,
                e["geometry_identity"],
            )
            for rel in [
                "physics/paired_exchange.py",
                "physics/masked_advection.py",
                "physics/advection.py",
                "data/preview.py",
                "data/circulation_selection.py",
                "core/advection_acceleration.py",
                "core/preview.py",
                "historical_transport.py",
                "fixed_layer_baseline.py",
            ]:
                p = Path("src/ssta_model") / rel
                archived = B / "execution_sources/production" / p
                if str(archived) not in files:
                    sealed(archived)
                assert files[str(archived)] == e["code_sha256"][str(p)]
                # The production snapshot, not mutable HEAD, binds the A02 predecessor.
                files[str(p)] = checksum(p)
        for p, digest in s["files"].items():
            verify(Path(p), digest)
        verify(
            Path("data/processed/cnes_cls22_candidate/provenance.json"),
            s["candidate_manifest_sha256"],
        )
    return files, selections, geometry, ids


def restore_geometry(h, selection):
    s, mapping, expected = selection

    def load(suffix):
        (path,) = [p for p in s["files"] if p.endswith(suffix)]
        with xr.open_dataset(path) as d:
            return {k: d[k].values for k in d.variables}

    native = load(f"supplied_{h}_native.nc")
    for k in ["ocean", "active", "faces", "core"]:
        native[k] = native[k].astype(bool)
    data = audit.aggregate(native)
    saved = load(f"E3_{h}_coarse.nc")
    for key in [
        "area",
        "latitude",
        "longitude",
        "active",
        "core",
        "H",
        "east",
        "south",
    ]:
        np.testing.assert_array_equal(data[key], saved[key], err_msg=key)
    with np.load(mapping) as m:
        np.testing.assert_array_equal(m["native_mapping"], data["mapping"])
    faces = audit.oracle(native, data)
    data["known_length"] = wet_face_lengths(
        native, dict(data, native_mapping=data["mapping"])
    )
    for k, name in enumerate(("east", "south")):
        known = np.isfinite(data[name])
        np.testing.assert_array_equal(
            data["known_length"][k][known] > 0, faces[k][1][known] > 0
        )
    grid, _ = audit.grids(data, faces, None)
    exchange = paired_exchange(grid, data["area"], data["H"])
    for key in ["divergence_m3_s", "lambda", "up_m3_s", "down_m3_s"]:
        np.testing.assert_array_equal(exchange[key], saved[key])
    assert geometry_identity(dict(data=data, exchange=exchange)) == expected
    data["rapid"] = exchange["lambda"] > 1 / (30 * 86400)
    data["coast_km"] = audit.coast_distance(native, data)
    return data, faces


def main(out):
    start = time.perf_counter()
    out.mkdir(parents=True)
    files, selections, geometry, ids = inputs()
    save(out / "before.json", files)
    save(
        out / "selection.json",
        dict(
            months=MONTHS,
            endpoints=[
                str((np.datetime64(m) + 1).astype("datetime64[s]")) for m in MONTHS
            ],
            reason="Final complete forcing year, both hemispheres; 47 preceding intervals",
            geometry={h: v[2] for h, v in selections.items()},
        ),
    )
    kernel, engine = load_kernel(out / "compiler")
    rows = audit.synthetic(kernel)
    save(out / "synthetic.json", rows)
    items = []
    for h in HEMIS:
        data, faces = restore_geometry(h, selections[h])
        items.append(audit.inventory(h, data, faces, kernel, geometry, ids, out))
    audit.compare(items, MONTHS, out)
    audit.plot(items, rows, out)
    after = {p: checksum(Path(p)) for p in files}
    assert after == files
    save(out / "after.json", after)
    save(
        out / "receipt.json",
        dict(
            engine=engine,
            seconds=time.perf_counter() - start,
            peak_mac_bytes=resource.getrusage(resource.RUSAGE_SELF).ru_maxrss,
            files={
                str(p): [checksum(p), p.stat().st_size]
                for p in [*out.rglob("*"), Path(__file__), Path(audit.__file__)]
                if p.is_file()
            },
        ),
    )


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("name")
    arg = parser.parse_args().name
    if not arg.isidentifier() or not __debug__:
        raise ValueError("Use a fresh simple run name and enable assertions")
    main(Path("runs/a02") / arg)
