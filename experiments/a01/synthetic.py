"""Characterization, not desired behavior. No historical entry point or writer."""

import ast
import hashlib
import json
from pathlib import Path
from tempfile import TemporaryDirectory
from types import SimpleNamespace

import numpy as np
import xarray as xr

SOURCE = Path("src/ssta_model/analysis/long_reference.py")
ARCHIVE = (
    Path(
        "runs/scientific_analysis/v04l_long_historical_reference/execution_sources/offline_analysis"
    )
    / SOURCE
)


def exercise(source, root):
    if source == SOURCE:
        source = (
            Path(
                "runs/scientific_analysis/v04l_long_historical_reference/execution_sources/completion"
            )
            / SOURCE
        )
    assert hashlib.sha256(source.read_bytes()).hexdigest() == (
        "435a0e413005b9e56fd347e68444428171e9b9612ec2fb0f4a6703877ceb6750"
        if source == ARCHIVE
        else "15f61b9251a79f4c639b894307a60372c244b72cc4b808d973053c0b009032f5"
    )
    tree = ast.parse(source.read_text())
    functions = {n.name: n for n in tree.body if isinstance(n, ast.FunctionDef)}
    comparison = functions["compare_observations"]
    (branch,) = [
        n
        for n in ast.walk(comparison)
        if isinstance(n, ast.If) and ast.unparse(n.test) == "label == 'O02_Feb2008_60'"
    ]
    assignments = [
        n
        for n in ast.walk(comparison)
        if isinstance(n, ast.Assign)
        and ast.unparse(n.targets[0]) in ("base_signature", "sig")
    ]

    def native(root, base, phase, geom):
        return np.array([[0], [{"B0": 11, "control": 22}[phase]]]), None

    def digest(p):
        return hashlib.sha256(p.read_bytes()).hexdigest()

    root.mkdir()
    live = root / "live.py"
    live.write_bytes(source.read_bytes())
    env = dict(
        root=root,
        BROOT="runs/scientific_analysis/v04b_prescribed_subsurface",
        OUT="L",
        OBS="obs",
        O02="grid",
        out=root / "L/analysis",
        label="O02_Feb2008_60",
        geom={"active": True},
        W=None,
        load_states=native,
        stat=SimpleNamespace(aggregate_model=lambda op, x, active: x),
        xr=xr,
        Path=Path,
        checksum=digest,
        hashlib=hashlib,
        __file__=str(live),
        read=lambda p: json.loads(p.read_bytes()),
    )

    def execute(nodes):
        exec(compile(ast.Module(nodes, []), str(source), "exec"), env)

    execute([functions["signature"], functions["derived_json"]])
    for p in [
        root / "obs",
        root / "grid/common_grid_model.nc",
        root / "L/analysis/aggregate_complete.json",
        root / "L/execution_sources/offline_analysis" / SOURCE,
    ]:
        p.parent.mkdir(parents=True, exist_ok=True)
        p.write_bytes(ARCHIVE.read_bytes() if p.suffix == ".py" else b"fixture")
    results = {}
    for case in range(1, 12):
        directory = root / env["BROOT"] / "response"
        directory.mkdir(parents=True, exist_ok=True)
        for name, value in [("B0", 11), ("B_control", 22)]:
            p = directory / (name + "_common_grid.nc")
            p.unlink(missing_ok=True)
            if (
                case == 4
                or (case == 2 and name == "B0")
                or (case == 3 and name == "B_control")
            ):
                continue
            bad = name == "B0"
            value += 100 * int((case == 8 and bad) or (case == 9 and not bad))
            xr.Dataset(
                {"temperature_anomaly": (("time", "cell"), [[value]])},
                coords={
                    "time": [int(bad and case == 6)],
                    "cell": [int(bad and case == 7)],
                },
                attrs={"phase": "control" if bad and case == 5 else name},
            ).to_netcdf(p)
        if case == 10:
            live.write_text(
                source.read_text().replace(
                    "json_finite(compute())", "json_finite(compute() + 1)"
                )
            )
            assert digest(live) != digest(source)
            execute(
                [
                    f
                    for f in ast.parse(live.read_text()).body
                    if isinstance(f, ast.FunctionDef)
                    and f.name in ("signature", "derived_json")
                ]
            )
        env["models"] = {}
        execute([branch])
        selected = [int(x.item()) for x in env["models"].values()]
        j2 = Path(
            "runs/scientific_analysis/v04j2_damping_sensitivity/execution_sources/completion"
        ) / SOURCE.with_name("damping_response.py")
        assert (
            hashlib.sha256(j2.read_bytes()).hexdigest()
            == json.loads(
                Path(
                    "runs/scientific_analysis/v04j2_damping_sensitivity/integrity.json"
                ).read_text()
            )[str(j2)]
        )
        (loop,) = [
            n
            for n in ast.walk(ast.parse(j2.read_text()))
            if isinstance(n, ast.For) and ast.unparse(n.iter) == "['B0', 'B_control']"
        ]
        env["records"] = {}
        execute([loop])
        assert selected == [int(x.item()) for x in env["records"].values()]
        returned = []
        for name in ["B0", "B_control"]:
            env["name"] = name
            execute(assignments)
            cache = root / (name + ".json")
            if case in (1, 11):
                cache.write_text(
                    json.dumps(
                        dict(
                            input_signature=env["sig"],
                            result=11 if name == "B0" else 22,
                            complete=case != 11,
                            actual_implementation_sha256="wrong",
                        )
                    )
                )
            if case >= 8:
                try:
                    returned.append(env["derived_json"](cache, env["sig"], None))
                except ValueError:
                    returned.append("rejected")
        expected = {2: [22, 22], 4: [22, 22], 8: [111, 22], 9: [11, 122]}.get(
            case, [11, 22]
        )
        assert selected == expected
        if case >= 8:
            assert returned == (
                ["rejected"] * 2 if case == 10 and source == ARCHIVE else [11, 22]
            )
        results[case] = dict(selected=selected, cached=returned)
    return results


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Assertions required")
    with TemporaryDirectory() as tmp:
        print(
            json.dumps(
                {
                    str(p): exercise(p, Path(tmp) / p.parts[0])
                    for p in [SOURCE, ARCHIVE]
                },
                indent=2,
            )
        )
