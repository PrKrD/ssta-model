"""Hybrid statistical-dynamical modelling of global SST anomalies."""

import sys

# Offline verification helpers still rely on assertions. Fail before any
# submodule (including a writer imported directly by a caller) can run.
if sys.flags.optimize or not __debug__:
    raise RuntimeError(
        f"ssta_model requires unoptimized Python (optimize={sys.flags.optimize}); "
        "remove -O/-OO and unset PYTHONOPTIMIZE to preserve scientific checks"
    )
