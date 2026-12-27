"""Run once from repository root with -B and single-thread environment."""

import platform
import shutil
import subprocess
import tomllib
from pathlib import Path
from unittest.mock import patch

import numpy as np
import verify_a02b as check

from ssta_model import historical_transport as ht
from ssta_model.analysis import connectivity_pair as p
from ssta_model.data.prepare import checksum


def prepare():
    p.resources()
    root = Path(".")
    cfg = Path("configs/a02c.toml")
    plan = tomllib.loads(cfg.read_text())
    assert (
        subprocess.check_output(["git", "rev-parse", "HEAD"], text=True).strip()
        == plan["base"]
    )
    before = p.read(Path("runs/a02b/after.json"))
    for name, digest in before.items():
        assert checksum(name) == digest, name
    receipt = Path("runs/a02b/sealed/receipt.json")
    assert (
        checksum(receipt)
        == "72fe0d552ca83935fc370fec3629c11e7f1f8ea6b8b17fdf06a7fde1294a2f11"
    )
    for k, (sha, size) in p.read(receipt)["files"].items():
        assert checksum(k) == sha and Path(k).stat().st_size == size
        before[k] = sha
    files, sel = check.authenticate()
    before.update(files)
    geometry, files = p.cases.context(root, "observations")
    before.update(files)
    for case in ["B0", "B_control"]:
        x, record, _ = p.cases.resolve(root, case, geometry, native=True)
        before.update(record["files"])
        if case == "B0":
            y, stamp, _ = p.cases.resolve(root, case, geometry)
            np.testing.assert_array_equal(x, y)
            before.update(stamp["files"])
    build = ht.load_kernel(p.OUT / "build")
    with patch.object(ht, "load_kernel", return_value=build):
        context, items = p.b.setup(root)
    definition = p.read(p.B / "definition.json")
    assert definition["configuration"] == p.b.config(root)
    for h, item in items.items():
        assert p.b.geometry_identity(item) == definition["geometry_identity"][h]
        comparison, data, new, _ = check.compare_geometry(h, sel[h], build[0])
        assert item["grid"].operator_identity() == new.operator_identity()
        if h == "north":
            old = data["grid"]
        else:
            assert comparison["changed_xy"] == [0, 0]
    item = items["north"]
    forcing = p.b.provider(root, "north")
    source = p.b.SubsurfaceSource(root, "north", item, False)
    manifest = p.read(p.B / "integrity.json")
    for k, v in manifest.items():
        if k.startswith(
            tuple(
                str(p.B / f) + "/"
                for f in ["B0/north", "control/north", "execution_sources/production"]
            )
        ) or k == str(p.B / "model_grid_subsurface_source.nc"):
            assert checksum(k) == v, k
            before[k] = v
    for i, m in enumerate(p.MONTHS, 1):
        e = p.read(p.B / "B0/north" / m / "execution.json")
        assert (
            e["forcing_identity"] == forcing.identity
            and e["prescribed_source_identity"] == source.identity
        )
        assert (
            e["index"] == i
            and e["month"] == m
            and e["days"] == 0.5
            and not e["control"]
        )
        assert e["geometry_identity"] == definition["geometry_identity"]["north"]
        assert e["source_selection"] == item["circulation_selection"]
        assert e["configuration_sha256"] == checksum(p.b.CONFIG)
    for f in [
        cfg,
        receipt,
        Path(__file__),
        Path(check.__file__),
        Path(p.b.CONFIG),
        Path(p.b.annual_config(root)["inputs"]["north_basis"]),
        Path(
            "runs/scientific_analysis/v03b2_expanded_annual_forcing/coefficients/north_runtime.nc"
        ),
        *Path("src/ssta_model").rglob("*.py"),
    ]:
        before[str(f)] = checksum(f)
    operators = [g.operator_identity() for g in [old, item["grid"]]]
    assert [g["scheme"] for g in operators] == plan["phases"]
    return (context, item, old, forcing, source), dict(
        plan=plan,
        definition=definition,
        operators=operators,
        build=build[1],
        python=platform.python_version(),
        system=platform.platform(),
        free=shutil.disk_usage(".").free,
        inputs=before,
    )


if __name__ == "__main__":
    args, freeze = prepare()
    folder = p.OUT / "pair"
    folder.mkdir()
    p.save(folder / "declaration.json", freeze)
    print("frozen", checksum(folder / "declaration.json"), flush=True)
    p.pair(*args, folder)
    for k, v in freeze["inputs"].items():
        assert checksum(k) == v, k
    p.save(
        folder / "receipt.json",
        {str(f): checksum(f) for f in folder.rglob("*") if f.is_file()},
    )
