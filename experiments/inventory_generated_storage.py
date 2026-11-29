"""Inventory local generated outputs without modifying or deleting any run."""

import argparse
from pathlib import Path

from ssta_model.analysis.storage_inventory import inventory

if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--output", type=Path, required=True)
    inventory(Path("."), parser.parse_args().output)
