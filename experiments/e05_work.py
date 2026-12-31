"""Small restartable measurement records; all generated data stay under runs/e05."""

import hashlib
import json
import os
from datetime import datetime, timezone
from pathlib import Path

D = Path("runs/e05")


def sha(p):
    with open(p, "rb") as f:
        return hashlib.file_digest(f, "sha256").hexdigest()


def read(p):
    return json.loads(Path(p).read_bytes())


def atomic(path, data):
    temp = path.with_suffix(".pending")
    temp.write_text(json.dumps(data, allow_nan=False, indent=2))
    os.replace(temp, path)


def mark(stage, status, **info):
    path = D / "progress.json"
    if not path.exists():
        return
    state = read(path)
    state["stages"][stage] = status
    state["events"].append(
        dict(
            stage=stage,
            status=status,
            utc=datetime.now(timezone.utc).isoformat(),
            **info,
        )
    )
    atomic(path, state)


def measure(stage, name, job, inputs, script):
    key = dict(inputs=inputs, source=sha(script), driver=sha(__file__))
    path = D / (name + ".json")
    if path.exists():
        r = read(path)
        if r["key"] != key:
            raise ValueError("Changed measurement dependencies: " + name)
        if (D / "progress.json").exists():
            events = read(D / "progress.json")["events"]
            if not any(
                e.get("sha") == sha(path) and e.get("name") == name for e in events
            ):
                raise ValueError("Unsealed prior measurement")
        return r["result"]
    mark(stage, "running", name=name, key=key)
    try:
        result = job()
        atomic(path, dict(key=key, result=result))
        mark(stage, "completed", name=name, path=str(path), sha=sha(path))
        return result
    except Exception as e:
        mark(
            stage,
            "failed numerically"
            if isinstance(e, AssertionError)
            else "failed operationally",
            name=name,
            error=repr(e),
        )
        raise
