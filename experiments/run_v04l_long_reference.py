"""Resume-aware long historical reference; durable journal prevents duplicate work."""

import argparse
import os
import signal
from datetime import datetime, timezone
from time import perf_counter

from ssta_model.accepted_history import atomic_json
from ssta_model.atmospheric_forcing_characterization import read
from ssta_model.long_historical_reference import OUT, production, status
from ssta_model.paths import project_root


def interrupted(signum, frame):
    raise KeyboardInterrupt("Execution interrupted by signal " + str(signum))


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("action", choices=["production", "status"])
    p.add_argument("--resume", action="store_true")
    a = p.parse_args()
    root = project_root()
    started = perf_counter()
    command_started_UTC = datetime.now(timezone.utc)
    if a.action == "status":
        print(status(root))
    else:
        signal.signal(signal.SIGTERM, interrupted)
        try:
            result = production(root, a.resume)
        except BaseException as error:
            for path in (root / OUT / "executions").glob("*/started.json"):
                if (
                    read(path)["pid"] == os.getpid()
                    and datetime.fromisoformat(read(path)["time_UTC"])
                    >= command_started_UTC
                    and not (path.parent / "command_interrupted.json").exists()
                ):
                    atomic_json(
                        path.parent / "command_interrupted.json",
                        {
                            "error": repr(error),
                            "command_wall_seconds": perf_counter() - started,
                            "time_UTC": datetime.now(timezone.utc).isoformat(),
                            "accepted_intervals_preserved": True,
                        },
                    )
            raise
        else:
            for path in (root / OUT / "executions").glob("*/started.json"):
                if (
                    read(path)["pid"] == os.getpid()
                    and datetime.fromisoformat(read(path)["time_UTC"])
                    >= command_started_UTC
                    and not (path.parent / "command_completed.json").exists()
                ):
                    atomic_json(
                        path.parent / "command_completed.json",
                        {
                            "command_wall_seconds": perf_counter() - started,
                            "time_UTC": datetime.now(timezone.utc).isoformat(),
                        },
                    )
            print(result)
