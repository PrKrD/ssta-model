"""Read-only, complete headless v2/v3 inspection; never resume or create a history."""

import argparse
import fcntl
from pathlib import Path

import numpy as np

from ssta_model.accepted_history import AcceptedHistory, CompactHistory, checked_path
from ssta_model.data.scientific import absolute
from ssta_model.file_identity import digest
from ssta_model.headless import LABELS, history_contract
from ssta_model.monthly_audit import read
from ssta_model.prospective import schedule
from ssta_model.representative import calendar, verify_membership


def inspect(root, expected=None):
    """Check stored identity and all committed bytes, not current-source eligibility."""
    root = absolute(root)
    out = root / "output"
    with checked_path(root, "output/writer.lock").open("rb") as lock:
        fcntl.flock(lock, fcntl.LOCK_SH | fcntl.LOCK_NB)
        manifest = checked_path(root, "output/inputs.json")
        pin = digest(manifest)
        if expected is not None and pin != expected:
            raise ValueError("Unexpected execution manifest")
        identity = read(manifest)
        annual = identity["experiment"] == "E04f"
        real = annual or identity["experiment"] == "E03d"
        version = identity.get("journal_version", 2)
        if version not in (2, 3) or (
            not real and identity["experiment"] != "headless-portable-v1"
        ):
            raise ValueError("Unsupported headless history")
        months = calendar(annual)
        if annual and (
            version != 3
            or identity["qualification"]["bounds"] != ["2008-02-01", "2009-02-01"]
            or identity["qualification"]["verification"]
            != ["B0/north/2008-02", "B0/south/2008-02"]
        ):
            raise ValueError("Incorrect annual qualification")
        order = schedule(months)
        request = identity["execution"]["request"]
        if (
            tuple(request["months"])
            != tuple(map(str, np.datetime64("2008-01") + np.arange(61 if real else 3)))
            or request["portable"] is not (not real)
            or tuple(request["order"]) != schedule(request["months"])
            or len(request["order"]) != (240 if real else 8)
            or identity["member"] != request["member"]
            or (real and tuple(identity["qualification"]["order"]) != order)
        ):
            raise ValueError("Incorrect headless schedule")
        layout = [LABELS[k.split("/")[0]] + "/" + k.split("/", 1)[1] for k in order]
        cls = CompactHistory if version == 3 else AcceptedHistory
        history = cls(
            root, out, identity, layout, history_contract(root, out, months, real)
        )
        if history.verified_prefix() != len(layout):
            raise ValueError("Incomplete history")
        verify_membership(history)
        if digest(manifest) != pin:
            raise ValueError("Manifest changed during inspection")
        return version, len(layout), pin


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--output", type=Path, required=True)
    parser.add_argument("--manifest-sha256")
    args = parser.parse_args()
    version, count, pin = inspect(args.output, args.manifest_sha256)
    print(
        f"Verified v{version}: {count} committed transactions; inputs.json SHA-256 {pin}"
    )


if __name__ == "__main__":
    main()
