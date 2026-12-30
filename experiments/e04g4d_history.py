"""Run with python -I -B; only the exact reconstructed E04f tree supplies model code."""

import hashlib
import json
import resource
import subprocess
import sys
import time
from pathlib import Path

import numpy
import scipy
import xarray

D = Path(__file__).resolve().parents[1] / "runs/e04g4d"
ROOT = D / "history"
OLD = D.parent / "e04f"
PIN = "d0355b747565f8ac92442c5202493caf79af95b76938fc1bf9962aeab9d795f8"


def main(tag):
    if not sys.flags.isolated or not __debug__ or tag not in {"sH", "yH", "zH", "wH"}:
        raise ValueError("Isolated, checked E04f invocation required")
    sys.path.insert(0, str(ROOT / "src"))
    from ssta_model import headless, prospective, representative

    manifest = OLD / "native-annual/output/inputs.json"
    assert hashlib.sha256(manifest.read_bytes()).hexdigest() == PIN
    expected = json.loads(manifest.read_bytes())["execution"]
    assert expected["source"]["revision"] == "2ccb4fc8c6d9ecd6de91f28583adfd7867995043"
    assert (
        expected["source"]["qualification_tree"]
        == "a350a9bec89f35a3ca53570aefd3fe013c9f38ab"
    )
    assert (
        subprocess.check_output(
            ["git", "-C", str(ROOT), "rev-parse", "601de0a"], text=True
        ).strip()
        == "601de0aec9533924a1d7c5dbae15292fa35f013c"
    )
    out = D / tag
    out.mkdir()
    events = []

    class EndShort(Exception):
        pass

    def hook(event, i):
        events.append([event, i, time.perf_counter() - start])
        if event.startswith("computed") and i % 4 == 3:
            print(tag, i + 1, events[-1][-1], flush=True)
            if tag == "sH" and i == 7:
                raise EndShort

    verify = representative.verify
    audit = 0.0

    def timed(*args, **kwargs):
        nonlocal audit
        start = time.perf_counter()
        result = verify(*args, **kwargs)
        audit += time.perf_counter() - start
        return result

    representative.verify = timed
    cpu = time.process_time()
    start = time.perf_counter()
    a = prospective.admit(
        ROOT,
        "native",
        qualification=True,
        cache=OLD / "newcache",
        expected=expected["native"]["implementation"],
    )
    assert json.loads(a.manifest) == expected
    setup = time.perf_counter() - start
    try:
        h = headless.qualify_annual(out, a, hook)
        assert h.count == 48
    except EndShort:
        assert tag == "sH"
    wall = time.perf_counter() - start
    modules = {
        k: v.__file__ for k, v in sys.modules.items() if k.split(".")[0] == "ssta_model"
    }
    assert all(Path(v).resolve().is_relative_to(ROOT / "src") for v in modules.values())
    assert hashlib.sha256((out / "output/inputs.json").read_bytes()).hexdigest() == PIN
    record = dict(
        wall=wall,
        cpu=time.process_time() - cpu,
        setup=setup,
        audit=audit,
        rss=resource.getrusage(resource.RUSAGE_SELF).ru_maxrss,
        events=events,
        modules=modules,
        python=sys.version,
        versions=[numpy.__version__, scipy.__version__, xarray.__version__],
        binary=expected["native"]["implementation"],
        pin=PIN,
    )
    with (out / "result.json").open("x") as f:
        json.dump(record, f)


if __name__ == "__main__":
    main(sys.argv[1])
