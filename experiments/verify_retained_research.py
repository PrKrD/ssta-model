"""Explicit retained-input/retired-output verification, no model integration."""

import argparse
import json
from pathlib import Path

from ssta_model.artifact_retirement import (
    policy,
    v04l_capacity,
    verify_records,
    verify_required,
    verify_v04l_inputs,
)
from ssta_model.data.original_sources import verify_original_sources
from ssta_model.paths import project_root

if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument(
        "action",
        choices=["required", "v04l-inputs", "v04l-capacity", "manifest", "m04-sources"],
    )
    p.add_argument(
        "--repository", choices=["ssta-model", "globetest"], default="ssta-model"
    )
    p.add_argument("--manifest", type=Path)
    a = p.parse_args()
    root = project_root()
    sibling = root.parent / "globetest"
    if a.action == "required":
        result = verify_required(root, sibling)
    elif a.action == "m04-sources":
        result = {"verified_local_original_sources": verify_original_sources(root)}
    elif a.action == "v04l-inputs":
        result = verify_v04l_inputs(root)
    elif a.action == "v04l-capacity":
        result = v04l_capacity(root)
    else:
        if a.manifest is None:
            p.error("--manifest is required")
        data = policy(root)
        records = json.loads(a.manifest.read_text())
        required = {
            n.split("/", 1)[1]: sha
            for n, sha in data["required_inputs"].items()
            if n.startswith(a.repository + "/")
        }
        result = verify_records(
            root if a.repository == "ssta-model" else sibling,
            records,
            repository=a.repository,
            retired=data["ledger"]["entries"],
            required_records=required,
        )
    print(result)
