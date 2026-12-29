"""Cross-revision decoded comparison of two independently verified fixture roots."""

import json
import sys
from pathlib import Path

import numpy as np
import xarray as xr

from tests.portable_history import ORDER, read


def bits(x, y):
    if x.dtype != y.dtype or x.shape != y.shape or x.dtype != np.float64:
        raise ValueError("Non-identical precision or shape")
    np.testing.assert_array_equal(np.isnan(x), np.isnan(y))
    mask = ~np.isnan(x)
    if not np.isfinite(x[mask]).all() or x[mask].tobytes() != y[mask].tobytes():
        raise ValueError("Different finite bits")


def stable(path):
    value = read(path)
    if path.name == "performance.json":
        return {k: v for k, v in value.items() if not k.endswith("_seconds")}
    if path.name in ("advection.json", "solves.json"):
        for record in value:
            for k in ("wall_seconds", "diagnostics_seconds", "matrix_setup_seconds"):
                record.pop(k, None)
    if path.name == "execution.json":
        # Each revision separately verifies this against its own source inventory.
        value.pop("code_sha256")
    return value


def compare(original, candidate):
    def names(root):
        return {p.relative_to(root) for p in root.rglob("*") if p.is_file()}

    files = names(original)
    if names(candidate) != files:
        raise ValueError("Output membership differs")
    for key in ORDER:
        old, new = (
            read(root / "accepted" / (key + ".json")) for root in (original, candidate)
        )
        for k in ("files", "dependencies", "verification_files"):
            if set(old[k]) != set(new[k]):
                raise ValueError("Receipt membership differs")
        if old["audit"] != new["audit"]:
            raise ValueError("Physical audit differs")
    for p in sorted(files):
        if p.suffix == ".nc":
            with (
                xr.open_dataset(original / p) as a,
                xr.open_dataset(candidate / p) as b,
            ):
                xr.testing.assert_identical(a, b)
                for k, v in a.variables.items():
                    if v.dtype.kind == "f":
                        bits(v.values, b[k].values)
                        if p.name == "states.nc" and k == "temperature_anomaly":
                            bits(
                                np.diff(v.values, axis=0), np.diff(b[k].values, axis=0)
                            )
        elif p.parts[0] in ("L0", "L_control"):
            if json.dumps(stable(original / p), sort_keys=True) != json.dumps(
                stable(candidate / p), sort_keys=True
            ):
                raise ValueError(f"Scientific record mismatch: {p}")
    return len(files)


if __name__ == "__main__":
    print(compare(Path(sys.argv[1]), Path(sys.argv[2])))
