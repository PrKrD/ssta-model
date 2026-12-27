"""Offline E3 regression. Run from repository root with -B and a fresh run name."""

import argparse
import json
import resource
from pathlib import Path
from time import perf_counter

import a02
import numpy as np
import xarray as xr

from ssta_model.analysis import dry_face as audit
from ssta_model.core.advection_acceleration import load_kernel
from ssta_model.core.preview import MonthlyInflow
from ssta_model.data.circulation_selection import select_circulation
from ssta_model.data.prepare import checksum
from ssta_model.data.preview_cache import load_cached
from ssta_model.fixed_layer_baseline import geometry_identity
from ssta_model.physics.masked_advection import MaskedMUSCL, WetFaces
from ssta_model.physics.paired_exchange import paired_exchange

SEALED = Path("runs/a02/sealed")


def read(p):
    return json.loads(p.read_bytes())


def authenticate():
    receipt = SEALED / "receipt.json"
    assert (
        checksum(receipt)
        == "02f373b48fc902ee160b255ea463cb40df22c83e7736261a81f027a1aae0bec6"
    )
    files = {str(receipt): checksum(receipt)}
    for p, (digest, size) in read(receipt)["files"].items():
        if p.startswith(str(SEALED) + "/"):
            assert Path(p).stat().st_size == size and checksum(Path(p)) == digest
            files[p] = digest
    assert a02.MONTHS == read(SEALED / "selection.json")["months"]
    inputs, selections, _, _ = a02.inputs()
    for p, digest in read(SEALED / "before.json").items():
        if not p.startswith("src/"):
            assert inputs[p] == digest
    for p in [
        "data/raw/mdt_cnes_cls22_global.nc",
        "data/processed/mean_circulation_era5_1979_2025.nc",
    ]:
        files[p] = checksum(Path(p))
    return files | inputs, selections


def benchmark(wet, mapping, data, old, new, h):
    def measure(fn):
        fn()
        times = []
        for _ in range(11):
            start = perf_counter()
            fn()
            times.append((perf_counter() - start) * 1000)
        return dict(median_ms=np.median(times), samples_ms=times)

    args = data["area"] * data["H"], data["core"], data["east"], data["south"]
    result = dict(
        connectivity=measure(lambda: WetFaces(wet, mapping)),
        mask_bytes=new.connectivity.east.nbytes + new.connectivity.south.nbytes,
        cached_native_mask_bytes=wet.size,
    )

    def endpoint(phase):
        with xr.open_dataset(a02.B / phase / h / a02.MONTHS[0] / "states.nc") as d:
            return d.temperature_anomaly.values[-1]

    t = endpoint("B0").ravel()[old.active]
    control = endpoint("control")
    g = (MonthlyInflow(old, control, control).after,)
    dt = 0.25 / old.absolute_rate.max()
    for backend, kernel in [("numpy", None), ("c", old.kernel)]:
        for mode, conn in [
            ("legacy", old.connectivity),
            ("corrected", new.connectivity),
        ]:

            def build():
                return MaskedMUSCL(*args, connectivity=conn, kernel=kernel)

            op = build()
            result[backend + "_" + mode] = dict(
                prepare=measure(build),
                rhs=measure(lambda: op.rhs(t, g)),
                step=measure(lambda: op.advance(t, dt, lambda _: g, "muscl", cfl=0.25)),
            )
    return result


def compare_geometry(h, selection, kernel):
    d, faces = a02.restore_geometry(h, selection)
    old, ref = audit.grids(d, faces, kernel)
    _, path, identity = selection
    data, diffusion, _ = load_cached(path.parent, h)
    native = Path("data/processed/cnes_cls22_candidate") / f"supplied_{h}_native.nc"
    with xr.open_dataset(native) as n:
        wet = n.ocean.values
    before = {k: v.copy() for k, v in vars(diffusion).items() if k != "shape"}
    selected = select_circulation(
        Path("."),
        dict(data=data, grid=old, geometry=diffusion),
        h,
        dict(source="cnes_cls22_supplied", support="e3_complete_known_faces"),
    )
    new = selected["grid"]
    assert geometry_identity(selected) == identity
    for key, v in before.items():
        current = getattr(selected["geometry"], key)
        if hasattr(v, "tocsr"):
            for name in ["data", "indices", "indptr"]:
                np.testing.assert_array_equal(getattr(current, name), getattr(v, name))
        else:
            np.testing.assert_array_equal(current, v)
    for k in ["area", "latitude", "longitude", "active", "core", "H", "east", "south"]:
        np.testing.assert_array_equal(selected["data"][k], d[k])
    np.testing.assert_array_equal(selected["data"]["native_mapping"], d["mapping"])
    assert new.connectivity.ocean_sha256 == WetFaces(wet).ocean_sha256
    for k, mask in enumerate([new.connectivity.east, new.connectivity.south]):
        np.testing.assert_array_equal(mask, faces[k][1] > 0)
    ex = paired_exchange(old, d["area"], d["H"])
    for k in ex:
        np.testing.assert_array_equal(ex[k], selected["exchange"][k])
    identical = []
    for k, v in vars(old).items():
        if isinstance(v, np.ndarray) and k not in (
            "slope_x",
            "slope_y",
            "_sx",
            "_sy",
            "_q",
        ):
            np.testing.assert_array_equal(v, getattr(new, k), err_msg=k)
            identical.append(k)
    for k in ("slope_x", "slope_y"):
        np.testing.assert_array_equal(getattr(ref, k), getattr(new, k))
    changed = [
        int(np.count_nonzero(getattr(old, k) != getattr(new, k)))
        for k in ("slope_x", "slope_y")
    ]
    with np.load(SEALED / (h + ".npz")) as a:
        core = d["core"]
        eligible = np.stack([old.slope_x, old.slope_x, old.slope_y, old.slope_y])
        np.testing.assert_array_equal(eligible, a["eligible"][:, core])
        dry = (
            np.stack(
                [
                    np.roll(new.connectivity.east, 1, 1),
                    new.connectivity.east,
                    np.roll(new.connectivity.south, 1, 0),
                    new.connectivity.south,
                ]
            )
            == 0
        )
        A = dry & core & (a["neighbour_class"] == 2)
        B = np.zeros_like(A)
        B[:, core] = dry[:, core] & eligible
        C = B & (a["outward"][[1, 0, 3, 2]] > 0)
        for k, m in zip("ABC", [A, B, C], strict=True):
            np.testing.assert_array_equal(m, a[k])
        affected = a["donors"] | a["receivers"]
    # Independently identify the used traces from packed donor, axis and sign.
    changed_axes = np.stack([old.slope_x != new.slope_x, old.slope_y != new.slope_y])
    exposed = ~old.open & changed_axes[old.axis, old.donor]
    donors = old.active[old.donor[exposed]]
    receivers = np.where(old.flux > 0, old.native_right, old.native_left)[exposed]
    assert set(np.r_[donors, receivers]) == set(np.flatnonzero(affected))
    counts = [int(x.sum()) for x in [A, B, C, exposed]] + [
        len(set(donors)),
        len(set(receivers)),
    ]
    assert counts == ([6, 5, 3, 3, 3, 3] if h == "north" else [0] * 6)
    assert changed == ([2, 3] if h == "north" else [0, 0])
    result = dict(
        geometry_identity=identity,
        unchanged_packed=identical,
        unchanged_exchange=list(ex),
        unchanged_diffusion=list(before),
        changed_xy=changed,
        counts_A_B_C_packed_donors_receivers=counts,
        legacy=old.operator_identity(),
        corrected=new.operator_identity(),
    )
    item = dict(
        h=h, grid=old, ref=ref, data=d, groups=dict(affected=affected), exposed=exposed
    )
    return result, item, new, wet


def fixed_states(h, item, new):
    sealed = read(SEALED / "sensitivity.json")
    ledger = []
    rate = []
    step = []
    with np.load(SEALED / (h + "_effects.npz")) as saved:
        np.testing.assert_array_equal(saved["active_index"], new.active)
        for j, m in enumerate(a02.MONTHS):
            ab = audit.snapshot(item, m)
            ac = audit.snapshot(dict(item, ref=new), m)
            bc = audit.snapshot(dict(item, grid=item["ref"], ref=new), m)
            (original,) = [
                v for v in sealed["ledger"] if v["month"] == m and v["hemisphere"] == h
            ]
            for k in ["trace", "heat", "rate", "step"]:
                np.testing.assert_array_equal(ab[k], saved[k][j])
                np.testing.assert_array_equal(ac[k], ab[k])
                np.testing.assert_array_equal(bc[k], 0)
            assert ab["record"] == ac["record"] == original
            assert max(original["step_relative_residual"]) < 1e-12
            assert max(original["backend_step_max_K"]) <= 8 * np.finfo(float).eps * max(
                1, abs(ac["t"]).max()
            )
            ledger.append(ac["record"])
            rate.append(ac["rate"])
            step.append(ac["step"])
    pooled = {}
    for name, w in [
        ("area", item["data"]["area"][item["data"]["core"]]),
        ("volume", new.volume),
    ]:
        pooled[name] = {}
        for key, x in [("rate_K_s", np.array(rate)), ("step_K", np.array(step))]:
            # A02 selected columns by boolean indexing (column-major reduction).
            stats = audit.metrics(np.asfortranarray(x), np.broadcast_to(w, x.shape))
            expected = sealed["results"][h]["pooled"]["all"][name][key]
            assert all(expected[k] == v for k, v in stats.items())
            pooled[name][key] = stats
    return dict(
        ledger=ledger,
        legacy_to_production=pooled,
        reference_to_production_max=dict(trace_K=0, heat_W=0, rate_K_s=0, step_K=0),
    )


def main(out):
    start = perf_counter()
    out.mkdir(parents=True)
    files, selections = authenticate()
    a02.save(out / "inputs.json", files)
    kernel, build = load_kernel(out / "build")

    def production(source, data, backend):
        return MaskedMUSCL(
            data["area"] * data["H"],
            data["core"],
            data["east"],
            data["south"],
            connectivity=WetFaces(source["ocean"], data["mapping"]),
            kernel=backend,
        )

    wall = audit.synthetic(kernel, candidate=production)
    assert wall == audit.synthetic(candidate=production)
    for row in wall[4:]:
        assert row["east_K"] == row["after_K"] == row["rate_K_s"] == 0
        assert row["relative"] < 1e-12
    geometry, states, timings = {}, {}, {}
    for h in a02.HEMIS:
        geometry[h], item, new, wet = compare_geometry(h, selections[h], kernel)
        states[h] = fixed_states(h, item, new)
        timings[h] = benchmark(
            wet, item["data"]["mapping"], item["data"], item["grid"], new, h
        )
    samples = [f for s in states.values() for r in s["ledger"] for f in r["faces"]]
    assert len(samples) == 36 and sum(f["delta_K"] != 0 for f in samples) == 27
    a02.save(out / "geometry.json", geometry)
    a02.save(out / "fixed_states.json", states)
    a02.save(out / "performance.json", timings)
    a02.save(
        out / "backends.json",
        dict(
            build=build,
            wall=wall,
            exact_traces=True,
            exact_ordered_rhs=True,
            months=[
                {
                    k: r[k]
                    for k in (
                        "hemisphere",
                        "month",
                        "backend_max_K_s",
                        "backend_step_max_K",
                        "step_relative_residual",
                    )
                }
                for s in states.values()
                for r in s["ledger"]
            ],
        ),
    )
    assert all(checksum(Path(p)) == v for p, v in files.items())
    a02.save(
        out / "receipt.json",
        dict(
            seconds=perf_counter() - start,
            peak_mac_bytes=resource.getrusage(resource.RUSAGE_SELF).ru_maxrss,
            inputs_reverified=len(files),
            files={
                str(p): [checksum(p), p.stat().st_size]
                for p in [
                    *out.rglob("*"),
                    Path(__file__),
                    Path(a02.__file__),
                    Path(audit.__file__),
                ]
                if p.is_file()
            },
        ),
    )


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("name")
    arg = parser.parse_args().name
    if not arg.isidentifier() or not __debug__:
        raise ValueError("Fresh simple name and enabled assertions required")
    main(Path("runs/a02b") / arg)
