"""Offline only. Run from repository root; refuse to overwrite a run."""

import argparse
import json
import shutil
import time
from pathlib import Path

from ssta_model.analysis.ecco_reconstruction import (
    OUT,
    audit,
    digest,
    reconstruct,
    require,
    save,
)
from ssta_model.analysis.ecco_statistics import analyse


def run(out):
    start = time.monotonic()
    out.mkdir(parents=True, exist_ok=False)
    require(shutil.disk_usage(out).free > 22_000_000_000, "free space")
    audit(out)
    reconstruct(out)
    analyse(out)
    from plot_v04q2b import figures

    figures(out)
    for path, sha in json.loads((out / "inputs.json").read_text())["files"].items():
        require(digest(Path(path)) == sha, path)
    require(shutil.disk_usage(out).free >= 20_000_000_000, "free space")
    require(
        sum(p.stat().st_blocks * 512 for p in out.iterdir()) < 500_000_000,
        "compact products",
    )
    sources = [
        Path(__file__),
        Path(__file__).with_name("plot_v04q2b.py"),
        *Path("src/ssta_model/analysis").glob("ecco*.py"),
        Path("src/ssta_model/data/ecco_acquisition.py"),
    ]
    save(
        out / "sources.json",
        {str(p.resolve().relative_to(Path.cwd())): digest(p) for p in sources},
    )
    save(
        out / "outputs.json",
        dict(
            files={p.name: digest(p) for p in out.iterdir() if p.is_file()},
            seconds=time.monotonic() - start,
            free=shutil.disk_usage(out).free,
            allocated=sum(p.stat().st_blocks * 512 for p in out.iterdir()),
        ),
    )


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--out", type=Path, default=OUT / "final")
    run(parser.parse_args().out)
