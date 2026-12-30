"""Short controlled profiles; instrumentation is not included in throughput."""

import cProfile
import pstats
import sys
import tracemalloc
from pathlib import Path
from unittest.mock import patch

import e04g6a as bench

from ssta_model.core.diffusion import DiffusionStepper
from ssta_model.physics.masked_advection import MaskedMUSCL


def main(tag):
    memory = {}

    def watch(fn, key):
        def measured(*args, **kwargs):
            if key not in memory and len(args[0].systems if key == "B" else memory):
                tracemalloc.start()
                result = fn(*args, **kwargs)
                memory[key] = tracemalloc.get_traced_memory()
                tracemalloc.stop()
                return result
            return fn(*args, **kwargs)

        return measured

    profile = cProfile.Profile()
    with (
        patch.object(DiffusionStepper, "step", watch(DiffusionStepper.step, "B")),
        patch.object(MaskedMUSCL, "step", watch(MaskedMUSCL.step, "A")),
    ):
        profile.runcall(bench.run, tag)
    stats = pstats.Stats(profile)
    rows = []
    for (file, line, name), (cc, n, t, c, _) in stats.stats.items():
        if "ssta_model/" in file or "e04g" in file or t > 0.05:
            rows.append(
                dict(
                    file=Path(file).name,
                    line=line,
                    name=name,
                    calls=n,
                    self_s=t,
                    total_s=c,
                )
            )
    bench.save(
        bench.D / tag / "profile.json",
        dict(traced_bytes=memory, rows=sorted(rows, key=lambda x: -x["self_s"])),
    )


if __name__ == "__main__":
    main(sys.argv[1])
