"""Private run discovery only: exercise the real nonadvecting → advecting reuse."""

import tempfile
from pathlib import Path
from unittest.mock import patch

import numpy as np
import xarray as xr
from e05_work import D, mark, measure, sha

from ssta_model import interactive_preview as preview
from ssta_model.experiment_history import history_epoch


def chain():
    root = Path.cwd()
    base = Path(tempfile.mkdtemp(dir=D, prefix="chain-"))
    paths = []
    out = {}
    for name, adv in [("original", False), ("copy", False), ("transport", True)]:
        dest = base / name
        dest.mkdir()
        with patch.object(preview, "completed_runs", return_value=paths[-1:]):
            s = preview.run_preview(root, dest, preview.parameters(advection=adv))
        assert preview.verify_result(dest, s["identity"])
        paths.append(
            (None, dest, dict(mode="preview", history_epoch=history_epoch(root)))
        )
        out[name] = dict(
            path=str(dest),
            source=s["matched_control_sources"],
            cached=s.get("cached_from"),
            static=s["static_identity"],
            seconds=s["total_seconds"],
            seal=sha(dest / "integrity.json"),
        )
    assert out["copy"]["cached"] == "original"
    for h in ("north", "south"):
        assert out["transport"]["source"][h]["run_id"] == "copy"
        with (
            xr.open_dataset(base / "original/model" / f"{h}.nc") as a,
            xr.open_dataset(base / "transport/model" / f"{h}.nc") as b,
        ):
            assert (
                a.control_boundary.values.tobytes()
                == b.control_boundary.values.tobytes()
            )
            assert np.any(
                a.control.values[:, a.active.values == 1]
                != a.control_boundary.values[:, a.active.values == 1]
            )
    return out


if __name__ == "__main__":
    result = measure(
        "integration",
        "chain",
        chain,
        [sha(preview.__file__), sha("src/ssta_model/data/preview_cache.py")],
        __file__,
    )
    mark("integration", "verified", chain=sha(D / "chain.json"))
