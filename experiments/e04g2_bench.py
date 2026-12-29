"""One fresh, single-process diagnostic benchmark. Set PYTHONPATH to the target src."""

import argparse
import cProfile
import json
import resource
import time
from pathlib import Path


def run(root, out, mode, kind):
    log = out.parent / f"{out.name}-{kind}.json"
    if log.exists() or (out.exists() != (kind == "resume")):
        raise ValueError("Expected new timing and fresh output or explicit resume")
    started = time.perf_counter()
    cpu = time.process_time()
    from ssta_model import headless, prospective

    if Path(headless.__file__).resolve() != root / "src/ssta_model/headless.py":
        raise ValueError("Wrong imported checkout")
    cache = out.parent / "cache"
    pin = json.loads((out.parent / "pin.json").read_bytes())
    a = prospective.admit(
        root, "native", qualification=mode != "base", cache=cache, expected=pin
    )
    admit = time.perf_counter() - started
    events = []

    class Stop(Exception):
        pass

    def hook(event, pos):
        events.append([event, pos, time.perf_counter() - started])
        if event.startswith("computed"):
            print(out.name, pos, events[-1][-1], flush=True)
            if kind == "stop" and pos == 3:
                raise Stop

    profile = cProfile.Profile() if kind == "profile" else None
    if profile:
        profile.enable()
    execute = headless.qualify_annual if kind == "annual" else headless.qualify
    try:
        execute(out, a, hook, **({} if mode == "base" else {"reporting": mode}))
    except Stop:
        pass
    if profile:
        profile.disable()
        profile.dump_stats(str(out) + ".prof")
    summary = dict(
        wall=time.perf_counter() - started,
        cpu=time.process_time() - cpu,
        peak=resource.getrusage(resource.RUSAGE_SELF).ru_maxrss,
        events=events,
        admit=admit,
        bytes=sum(k.stat().st_size for k in out.rglob("*") if k.is_file()),
        mode=mode,
        kind=kind,
    )
    with log.open("x") as f:
        json.dump(summary, f)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("root", type=Path)
    parser.add_argument("out", type=Path)
    parser.add_argument("mode", choices=("base", "full", "daily"))
    parser.add_argument(
        "kind", choices=("short", "annual", "profile", "stop", "resume")
    )
    run(**vars(parser.parse_args()))
