"""Read-only postprocessing of the single sealed A02c pair."""

import argparse

import numpy as np

from ssta_model.analysis import connectivity_response as cr


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("name")
    name = parser.parse_args().name
    if not name.isidentifier() or not __debug__:
        raise ValueError("Enabled assertions and fresh simple name required")
    out = cr.p.OUT / name
    cr.analyse(out)
    cr.audit_pair(out)
    with np.load(cr.p.A / "north.npz") as f:
        cr.saved_times(f["all"], out)


if __name__ == "__main__":
    main()
