"""Explicit visible-history epoch; old directory discovery cannot undo a reset."""

import json
import tomllib

from ssta_model.paths import interactive_root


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


def display_slots(root):
    """Persistent reusable 1–5 display slots, independent of scientific UUID/name.

    Caller serializes with the API publication/retention lock. Oldest-to-newest
    assigns the initial mapping; surviving UUIDs keep their previous numbers.
    A download may defer physical pruning, but only the newest five are displayed.
    """
    from ssta_model.interactive_storage import completed_runs

    base = interactive_root(root)
    candidates = [
        folder.name
        for _, folder, state in completed_runs(base)
        if state.get("mode") == "preview"
        and current_history(root, state)
        and not state.get("protected", False)
        and (folder / "display/manifest.json").is_file()
    ][:5]
    path = base / "display-slots.json"
    if not base.is_dir():
        return {}
    if path.is_symlink() or path.resolve() != path.absolute():
        raise ValueError("Refusing linked display-slot registry")
    previous = json.loads(path.read_text()) if path.is_file() else {}
    prior = (
        previous.get("slots", {})
        if previous.get("epoch") == history_epoch(root)
        else {}
    )
    slots = {}
    for run_id, number in prior.items():
        if (
            run_id in candidates
            and type(number) is int
            and 1 <= number <= 5
            and number not in slots.values()
        ):
            slots[run_id] = number
    for run_id in reversed(candidates):
        if run_id not in slots:
            slots[run_id] = next(i for i in range(1, 6) if i not in slots.values())
    record = {"epoch": history_epoch(root), "slots": slots}
    if record != previous:
        temporary = path.with_suffix(".tmp")
        if temporary.is_symlink():
            raise ValueError("Refusing linked display-slot temporary file")
        temporary.write_text(json.dumps(record, sort_keys=True))
        temporary.replace(path)
    return slots
