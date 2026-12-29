"""Run one sequential benchmark family per fresh output root (repository cwd)."""

import os
import resource
import subprocess
import sys
import time
from pathlib import Path

from .common import PLAN, save


def launch(root, level):
    root.mkdir()
    jobs = []
    if level == "a":
        for i in range(PLAN["portable_repeats"]):
            for backend in ("numpy", "c") if not i % 2 else ("c", "numpy"):
                jobs.append(("portable", backend + str(i), backend, str(i)))
    elif level == "b":
        jobs = [
            ("kernels", f"{y}x{x}", str(y), str(x), "base") for y, x in PLAN["scales"]
        ]
        jobs.extend(
            ("kernels", variant, "36", "180", variant) for variant in PLAN["variants"]
        )
    elif level == "c":
        jobs = [("kernels", h, h) for h in ("north", "south")]
    elif level == "helpers":
        jobs = [("helpers", "helpers")]
    else:
        raise ValueError(level)
    env = dict(os.environ)
    for k in (
        "OPENBLAS_NUM_THREADS",
        "OMP_NUM_THREADS",
        "VECLIB_MAXIMUM_THREADS",
        "MKL_NUM_THREADS",
        "NUMEXPR_NUM_THREADS",
    ):
        env[k] = "1"
    failures = []
    start = time.monotonic()
    for module, tag, *args in jobs:
        path = root / tag
        before = resource.getrusage(resource.RUSAGE_CHILDREN)
        tick = time.perf_counter()
        if module == "portable":
            args.append(str(tick))
        timeout = min(600, 1800 - (time.monotonic() - start))
        assert timeout > 0
        with (root / (tag + ".log")).open("x") as f:
            result = subprocess.run(
                [
                    sys.executable,
                    "-B",
                    "-m",
                    "experiments.e02b." + module,
                    str(path),
                    *args,
                ],
                env=env,
                stdout=f,
                stderr=subprocess.STDOUT,
                timeout=timeout,
            )
        after = resource.getrusage(resource.RUSAGE_CHILDREN)
        save(
            root / (tag + ".json"),
            dict(
                exit=result.returncode,
                wall=time.perf_counter() - tick,
                user=after.ru_utime - before.ru_utime,
                system=after.ru_stime - before.ru_stime,
            ),
        )
        print(tag, result.returncode, flush=True)
        if result.returncode:
            failures.append(tag)
    if failures:
        raise RuntimeError(f"Unqualified workers: {failures}")


if __name__ == "__main__":
    launch(Path(sys.argv[1]), sys.argv[2])
