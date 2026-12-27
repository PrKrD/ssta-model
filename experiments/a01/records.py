"""Replay only the pure archived statistics body, with authenticated data and current helpers."""

import ast
from pathlib import Path

import numpy as np

from ssta_model.analysis import long_reference as lr


def replay(source, series, grid, mask, check, read, window, months):
    assert (
        lr.checksum(source)
        == "435a0e413005b9e56fd347e68444428171e9b9612ec2fb0f4a6703877ceb6750"
    )
    body = [
        f
        for f in ast.parse(source.read_text()).body
        if isinstance(f, ast.FunctionDef) and f.name == "statistical_record"
    ]
    assert len(body) == 1
    env = vars(lr).copy()
    exec(compile(ast.Module(body, []), str(source), "exec"), env)
    cells = grid.cell.values
    groups = lr.masks_for(grid.latitude.values, grid.longitude.values, grid.H_m.values)
    np.testing.assert_array_equal(mask.cell.values, cells)
    groups.update(
        fully_supported_interior=mask.fully_supported_ge100km.values.astype(bool),
        support_boundary_adjacent=mask.touches_support_interface.values.astype(bool),
    )
    groups.update(
        lr.fronts(grid.latitude.values, (grid.longitude.values + 180) % 360 - 180)
    )
    for group in lr.REGION_NAMES:
        slug = group.replace(" ", "_")
        check(Path(lr.O02) / f"eof_primary_{slug}_observed_basis.nc")
        if group in lr.REGION_NAMES[3:]:
            check(Path(lr.O02) / f"pairs_{slug}.npz")
    results = {}
    for name in ["B0", "B_control"]:
        actual = lr.json_finite(
            env["statistical_record"](
                Path("."),
                series[name],
                series["Argo_A"],
                grid.active_overlap_area.values,
                cells,
                groups,
                months,
            )
        )
        expected = read(window / (name + ".json"))["result"]
        stats = {}
        for section in expected:
            row = dict(numbers=0, changed=0, max_abs=0.0, largest_path=None)

            def compare(x, y, key):
                if isinstance(y, dict):
                    assert x.keys() == y.keys()
                    for k in y:
                        compare(x[k], y[k], key + "/" + k)
                elif isinstance(y, list):
                    assert len(x) == len(y)
                    for i, (u, v) in enumerate(zip(x, y, strict=True)):
                        compare(u, v, key + "/" + str(i))
                elif isinstance(y, (int, float)):
                    row["numbers"] += 1
                    row["changed"] += int(x != y)
                    if abs(x - y) > row["max_abs"]:
                        row.update(max_abs=abs(x - y), largest_path=key)
                else:
                    assert x == y

            compare(actual[section], expected[section], section)
            stats[section] = row
        results[name] = stats
    return results
