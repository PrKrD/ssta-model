"""Authenticated A04b offline driver. No historical output paths."""

import argparse
import resource
import shutil
import subprocess
import time
import tomllib
from pathlib import Path
from unittest.mock import patch

import a03

from ssta_model import historical_transport as ht
from ssta_model.analysis import connectivity_pair as p
from ssta_model.data.prepare import checksum
from ssta_model.physics.masked_advection import MaskedMUSCL

BASE = Path("runs/a04b")
ROOT = Path(".")
DEC = BASE / "declaration.json"


def freeze():
    cfg = Path("configs/a04b.toml")
    plan = tomllib.loads(cfg.read_text())
    assert (
        subprocess.check_output(["git", "rev-parse", "HEAD"], text=True).strip()
        == plan["base"]
    )
    seal = Path("runs/a04a/completion.json")
    assert (
        checksum(seal)
        == "b4223789c0e94087e7014877877cfa09e76b363a916963aadf2e8b3c4b46dfa1"
    )
    prev = p.read(seal)
    prior = Path("runs/a04a/declaration.json")
    assert checksum(prior) == prev["products"][str(prior)][0]
    inputs = p.read(prior)["inputs"]
    for k, (old, new) in prev["authorized_live_changes"].items():
        assert inputs[k] == old
        inputs[k] = new
    inputs.update(prev["source"])
    inputs.update({k: v[0] for k, v in prev["products"].items()})
    a03.verify(inputs)
    manifest = p.B / "integrity.json"
    assert checksum(manifest) == p.cases.B_SEAL
    for k, v in p.read(manifest).items():
        if k.startswith(
            tuple(
                str(p.B / sub) + "/"
                for sub in ["B0", "control", "execution_sources/production"]
            )
        ):
            assert checksum(k) == v, k
            inputs[k] = v
    for h in ["north", "south"]:
        provider = p.b.provider(ROOT, h)
        assert (
            provider.identity
            == p.read(p.B / "B0" / h / "2008-02/execution.json")["forcing_identity"]
        )
        for f in [
            Path(p.b.annual_config(ROOT)["inputs"][h + "_basis"]),
            Path("runs/scientific_analysis/v03b2_expanded_annual_forcing/coefficients")
            / (h + "_runtime.nc"),
        ]:
            inputs[str(f)] = checksum(f)
    for f in [cfg, seal, manifest, Path("experiments/a03.py")]:
        inputs[str(f)] = checksum(f)
    BASE.mkdir()
    a03.save(DEC, dict(plan=plan, inputs=inputs, free=shutil.disk_usage(".").free))
    print(len(inputs), checksum(DEC), flush=True)


def setup():
    build = ht.load_kernel(BASE / "build")
    with patch.object(ht, "load_kernel", return_value=build):
        _, items = p.b.setup(ROOT)
    return items, build[1]


def verify_case(item, h):
    data = item["data"]
    new = item["grid"]
    grid = MaskedMUSCL.legacy(
        data["area"] * data["H"],
        data["core"],
        data["east"],
        data["south"],
        kernel=new.kernel,
    )
    definition = p.read(p.B / "definition.json")
    assert p.b.geometry_identity(item) == definition["geometry_identity"][h]
    provider = p.b.provider(ROOT, h)
    source = p.b.SubsurfaceSource(ROOT, h, item, False)
    for i, m in enumerate(p.MONTHS, 1):
        e = p.read(p.B / "B0" / h / m / "execution.json")
        assert (
            e["index"] == i
            and e["month"] == m
            and e["days"] == 0.5
            and not e["control"]
        )
        assert e["configuration_sha256"] == checksum(p.b.CONFIG)
        assert e["geometry_identity"] == definition["geometry_identity"][h]
        assert e["source_selection"] == item["circulation_selection"]
        assert (
            e["forcing_identity"] == provider.identity
            and e["prescribed_source_identity"] == source.identity
        )
        for rel in [
            "physics/masked_advection.py",
            "physics/advection.py",
            "physics/paired_exchange.py",
            "core/preview.py",
            "core/higher_order_coupling.py",
            "core/diffusion.py",
            "fixed_layer_baseline.py",
        ]:
            key = "src/ssta_model/" + rel
            assert (
                checksum(p.B / "execution_sources/production" / key)
                == e["code_sha256"][key]
            )
    return grid, provider, source


def run(name, stage):
    from ssta_model.analysis import historical_work as work

    start = time.perf_counter()
    assert (
        checksum(DEC)
        == "8a29606b222a5d6fe52fb393984f0b08ef38d8303de76912d0a19412ca0f2596"
    )
    inputs = p.read(DEC)["inputs"]
    a03.verify(inputs)
    out = BASE / name
    out.mkdir()
    items, build = setup()
    p.save(out / "build.json", build)
    for h, item in items.items():
        g, provider, source = verify_case(item, h)
        p.save(
            out / (h + "_operators.json"),
            [g.operator_identity(), item["grid"].operator_identity()],
        )
        if stage == "dense":
            work.dense(h, item, g, provider, source, out)
        elif stage == "fixed":
            from ssta_model.analysis import historical_exposure

            historical_exposure.fixed(h, item, g, provider, out)
    a03.verify(inputs)
    p.save(
        out / "receipt.json",
        dict(
            seconds=time.perf_counter() - start,
            peak=resource.getrusage(resource.RUSAGE_SELF).ru_maxrss,
            files={str(f): checksum(f) for f in out.iterdir()},
            runner=checksum(Path(__file__)),
            work=checksum(Path(work.__file__)),
        ),
    )


if __name__ == "__main__":
    parser = argparse.ArgumentParser()
    parser.add_argument("stage", choices=["freeze", "dense", "fixed"])
    parser.add_argument("name")
    args = parser.parse_args()
    if (
        not __debug__
        or not args.name.isidentifier()
        or shutil.disk_usage(".").free < 22e9
    ):
        raise ValueError("Require assertions, fresh simple name, free space")
    if args.stage == "freeze":
        freeze()
    else:
        run(args.name, args.stage)
