"""Bounded synthesis of retained scientific evidence; no ocean integration."""

import argparse

from ssta_model.model_adequacy import synthesize, verify
from ssta_model.paths import project_root

if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument(
        "action", choices=["synthesize", "verify"], default="synthesize", nargs="?"
    )
    print((verify if p.parse_args().action == "verify" else synthesize)(project_root()))
