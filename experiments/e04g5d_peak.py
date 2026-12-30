"""Retrospective endpoint check, not an additional predeclared window."""

from unittest.mock import patch

import e04g5d as driver
import e04g5d_compare as analysis
from e04g5d import MONTHS, D, read, save

if __name__ == "__main__":
    peak = read(D / "errors.json")["R-D24/B0"]["both"]["full"]
    assert peak["time"] == str(MONTHS[25] + 1)
    root = D / "peak"
    root.mkdir()
    (root / "lR").symlink_to(D / "lR", target_is_directory=True)
    with patch.dict(driver.WINDOWS, u=(25, 25)):
        with patch.object(driver, "D", root):
            driver.run("uF")
        with patch.object(analysis, "D", root):
            # Route the fine and continuous paths explicitly.
            def route(tag, h, m, p="L0"):
                return (root if tag == "uF" else D) / tag / "output" / p / h / str(m)

            with patch.object(analysis, "folder", route):
                save(
                    root / "summary.json",
                    {k: analysis.local("u", k) for k in ("D50", "D24", "R")},
                )
