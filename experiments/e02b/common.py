"""Single-process wall and CPU accounting. No production timer modifications."""

import json
import resource
import shutil
import sys
import time
from collections import defaultdict
from contextlib import contextmanager
from pathlib import Path
from statistics import median

if not __debug__:
    raise RuntimeError("E02b qualification requires active assertions")

PLAN = json.loads(Path(__file__).with_name("plan.json").read_text())


def save(path, data):
    with path.open("x") as f:
        json.dump(data, f, indent=2, allow_nan=False, default=lambda v: v.item())


def stats(values):
    m = median(values)
    return dict(
        median=m,
        mad=median(abs(x - m) for x in values),
        low=min(values),
        high=max(values),
        n=len(values),
    )


def sample(fn):
    before = resource.getrusage(resource.RUSAGE_SELF)
    start = time.perf_counter()
    result = fn()
    wall = time.perf_counter() - start
    after = resource.getrusage(resource.RUSAGE_SELF)
    peak = after.ru_maxrss * (1 if sys.platform == "darwin" else 1024)
    if peak >= 8 * 2**30 or shutil.disk_usage(".").free < 20e9:
        raise RuntimeError("Resource gate")
    return result, dict(
        wall=wall,
        user=after.ru_utime - before.ru_utime,
        system=after.ru_stime - before.ru_stime,
        peak=peak,
    )


class Clock:
    """Subtract complete child spans from their immediate parent, including recursion."""

    def __init__(self, now=time.perf_counter):
        self.now = now
        self.stack = []
        self.seconds = defaultdict(float)
        self.calls = defaultdict(int)

    @contextmanager
    def scope(self, key):
        self.stack.append([self.now(), 0.0])
        try:
            yield
        finally:
            end = self.now()
            start, children = self.stack.pop()
            span = end - start
            if self.stack:
                self.stack[-1][1] += span
            self.seconds[key] += span - children
            self.calls[key] += 1
