"""Explicit visible-history epoch; old directory discovery cannot undo a reset."""

import json
import tomllib


def history_epoch(root):
    path = root / "configs/viewer_experiments.toml"
    if not path.is_file():
        return None
    return tomllib.loads(path.read_text()).get("history", {}).get("epoch")


def current_history(root, state):
    epoch = history_epoch(root)
    return epoch is None or state.get("history_epoch") == epoch


def next_name(base, epoch, mode, advection, obduction, ekman_forcing="mean"):
    path = base / "history-sequence.json"
    prior = json.loads(path.read_text()) if path.exists() else {}
    number = prior.get("sequence", 0) + 1 if prior.get("epoch") == epoch else 1
    temporary = path.with_suffix(".tmp")
    temporary.write_text(json.dumps({"epoch": epoch, "sequence": number}))
    temporary.replace(path)
    process = (
        "Obduction"
        if obduction
        else ("Variable Ekman" if ekman_forcing == "pc" else "Mean advection")
        if advection
        else "Control"
    )
    return f"{'Preview' if mode == 'preview' else 'Native'} {number:03d} · {process if mode == 'preview' else 'Damping'}"
