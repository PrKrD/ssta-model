"""Reproduce the offline matched diagnosis into a new directory."""

import argparse
import shutil
import time
from pathlib import Path

from ssta_model.analysis.ecco_comparison import analyse
from ssta_model.analysis.ecco_match import (
    OUT,
    audit,
    digest,
    match,
    read,
    require,
    save,
)


def run(out):
    start = time.monotonic()
    out.mkdir(parents=True, exist_ok=False)
    report = Path("docs/v04q3_ecco_comparative_diagnosis.md").read_text()
    (out / "declaration.md").write_text(report.split("## Results")[0].rstrip() + "\n")
    audit(out)
    print("Source, product and native gates passed", flush=True)
    match(out)
    analyse(out)
    print("Analysis complete", flush=True)
    from plot_v04q3 import figures

    figures(out)
    for k, v in read(out / "inputs.json")["files"].items():
        require(digest(Path(k)) == v, k)
    allocated = sum(p.stat().st_blocks * 512 for p in out.iterdir())
    free = shutil.disk_usage(out).free
    require(allocated < 500_000_000 and free > 20_000_000_000, "capacity")
    sources = [
        *Path("experiments").glob("*v04q3.py"),
        Path("src/ssta_model/analysis/ecco_match.py"),
        Path("src/ssta_model/analysis/ecco_comparison.py"),
    ]
    save(
        out / "receipt.json",
        dict(
            seconds=time.monotonic() - start,
            free=free,
            allocated=allocated,
            sources={str(p): digest(p) for p in sources},
            files={p.name: digest(p) for p in out.iterdir()},
            preserved=True,
        ),
    )


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--out", type=Path, default=OUT / "final")
    run(parser.parse_args().out)
