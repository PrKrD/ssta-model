"""Read-only, bounded A01b numerical check. Output JSON to stdout."""

import json
import resource
import time
from pathlib import Path

import numpy as np
import xarray as xr

from ssta_model.analysis import long_reference as long
from ssta_model.analysis import reference_cases as cases
from ssta_model.analysis import variability
from ssta_model.atmospheric_forcing_characterization import read
from ssta_model.data.prepare import checksum


def check(root):
    started = time.perf_counter()
    evidence = root / "runs/a01/sealed/audit.json"
    cases.require(
        checksum(evidence)
        == "06fc3b2e236822ec403c86d5ad0ee81ae26df159290e0c7d60c919dab9c924b5",
        "Wrong A01 evidence",
    )
    audit = read(evidence)
    hashes = {}

    def original(path):
        return cases.verified(root, path, audit["files"][str(path)]["sha256"], hashes)

    report = {"checks": {}, "stats": {}, "seconds": {}, "inputs": hashes}

    def compare(key, x, y, ids):
        np.testing.assert_equal(x.shape, y.shape)
        z = abs(x - y)
        bad = (z > 1e-12) | ~np.isfinite(z)
        report["checks"][key] = dict(
            shape=z.shape,
            maximum_K=float(z.max()),
            rms_K=float(np.mean(z**2) ** 0.5),
            over=int(bad.sum()),
            nonzero=int((z > 0).sum()),
        )
        if bad.any():
            i, j = np.argwhere(bad)[0]
            raise ValueError(f"{key}: {cases.DATES[i + 1]} {ids[j]}: {z[i, j]} K")

    geometry, files = cases.context(root, "observations")
    _, cells, area, groups, _, _ = geometry
    np.testing.assert_array_equal(cells, audit["footprints"]["cell"])
    np.testing.assert_array_equal(
        cases.DATES, np.asarray(audit["dates"], dtype="datetime64[ns]")
    )
    groups = long.groups_with_fronts(root, groups)
    hashes.update(files)
    report["seconds"]["context"] = time.perf_counter() - started
    records = long._production(root, hashes)
    parent = long.sealed_parent(root, records, hashes)
    j = Path("runs/scientific_analysis/v04j2_damping_sensitivity/response")
    stats = read(original(j / "statistics.json"))
    with xr.open_dataset(original(j / "comparison_maps.nc")) as d:
        maps = d.load()
    np.testing.assert_array_equal(maps.cell.values, cells)
    with xr.open_dataset(
        original(Path("runs/scientific_analysis/v04q3/final/matched.nc"))
    ) as d:
        q = d.load()
    np.testing.assert_array_equal(q.month.values, cases.DATES[:-1])
    np.testing.assert_array_equal(q.boundary.values, cases.DATES)
    mask = q.complete.values.astype(bool)
    ix = q.original_index.values[mask]
    np.testing.assert_array_equal(cells[ix], q.whole.values)
    np.testing.assert_array_equal(q.whole.values, audit["complete"])
    with xr.open_dataset(original(parent / "common_date_difference_fields.nc")) as d:
        delta = d.load()
    np.testing.assert_array_equal(delta.cell.values, cells)
    np.testing.assert_array_equal(delta.endpoint_time.values, cases.DATES)
    for case, phase, field in [
        ("B0", "L0", "delta_T"),
        ("B_control", "L_control", "delta_C"),
    ]:
        t = time.perf_counter()
        values, identity, _ = cases.resolve(root, case, geometry)
        report["seconds"][case] = time.perf_counter() - t
        report[case] = identity
        if case == "B0":
            t = time.perf_counter()
            native, proof, _ = cases.resolve(root, case, geometry, native=True)
            report["seconds"]["native_B0"] = time.perf_counter() - t
            report["native_B0"] = proof
            compare("compact_native", values, native, cells)
        compare(
            case + "_Q", values[:, ix], q[identity["phase"]].values[1:, mask], cells[ix]
        )
        with xr.open_dataset(parent / (phase + "_common.nc")) as d:
            np.testing.assert_array_equal(d.endpoint_time.values[348:409], cases.DATES)
            np.testing.assert_array_equal(d.cell.values, cells)
            compare(
                field,
                d.temperature_anomaly.values[349:409] - values,
                delta[field].values[1:],
                cells,
            )
        diff = abs(maps[case + "_local_variance_K2"].values - values.var(0))
        report[case]["J2_map_max_K2"] = float(diff.max())
        lrec = read(original(parent / "windows/O02_Feb2008_60" / (case + ".json")))[
            "result"
        ]["regions"]
        for key, ref in [("L", lrec), ("J2", stats[case])]:
            errors = []
            for name, row in ref.items():
                use = groups[name]
                actual = variability.amplitude(values[:, use], area[use])["summary"]
                errors.append(
                    [
                        abs(actual[k] - row[k])
                        for k in (
                            "area_mean_local_variance_K2",
                            "regional_mean_temporal_variance_K2",
                        )
                    ]
                    + [
                        abs(actual[k][0] - row[k][0])
                        for k in ("area_mean_local_acf", "regional_acf")
                    ]
                )
            report["stats"][key + "/" + case] = dict(
                groups=len(errors), maxima=np.max(errors, axis=0).tolist()
            )
    report["seconds"]["total"] = time.perf_counter() - started
    report["peak_RSS_mac_bytes"] = resource.getrusage(resource.RUSAGE_SELF).ru_maxrss
    return report


if __name__ == "__main__":
    print(json.dumps(check(Path(".")), allow_nan=False, indent=2))
