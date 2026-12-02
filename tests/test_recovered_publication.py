"""Eight-channel publication uses native active-area means and protected routes."""

import numpy as np
from scipy.sparse import csr_matrix

from ssta_model.data.recovered_baseline_display import aggregate


def test_active_footprint_mean_preserves_zero_and_missing():
    data = {"active": np.array([[True, False, True]])}
    weights = csr_matrix(np.diag([2.0, 5.0, 7.0]))
    item = {"north": {"data": data, "weights": weights}}
    values = {"north": np.array([[-3.0, np.nan, 0.0]])}
    area = np.asarray(weights @ data["active"].astype(float).ravel())
    result = aggregate(values, item, area)
    np.testing.assert_array_equal(result, np.array([-3.0, np.nan, 0.0]))


def test_float64_eight_channel_layout_retains_precision(tmp_path):
    array = np.arange(24, dtype=float).reshape(8, 3) / 123456789
    array[1:, 0] = np.nan
    p = tmp_path / "frame.bin"
    array.astype("<f8").tofile(p)
    restored = np.fromfile(p, dtype="<f8").reshape(8, 3)
    np.testing.assert_array_equal(restored, array)
    assert restored[4, 2] == 14 / 123456789


def test_recovered_registration_survives_clear_retention_and_restart(tmp_path):
    import json

    from fastapi.testclient import TestClient

    from ssta_model.api import create_app
    from ssta_model.data.prepare import checksum
    from ssta_model.interactive_storage import prune_completed
    from ssta_model.pinned_experiments import verify_pinned

    config = tmp_path / "configs"
    config.mkdir()
    config.joinpath("pinned_experiments.toml").write_text(
        '[experiments.v02_fixed_layer_baseline]\nname="V02"\n'
        'directory="runs/pinned_experiments/v02r_fixed_layer_baseline/display"\n'
        'kind="sst"\n'
    )
    package = tmp_path / "runs/pinned_experiments/v02r_fixed_layer_baseline"
    display = package / "display"
    display.mkdir(parents=True)
    display.joinpath("manifest.json").write_text(
        '{"format":"fixed-layer-eight-f64-v1"}'
    )
    package.joinpath("integrity.json").write_text(
        json.dumps({"display/manifest.json": checksum(display / "manifest.json")})
    )
    prune_completed(tmp_path / "runs/interactive_damping")
    for _ in range(2):
        with TestClient(create_app(tmp_path)) as client:
            entry = client.get("/api/experiments").json()["experiments"][0]
            assert entry["id"] == "v02_fixed_layer_baseline"
            assert entry["pinned"] and entry["available"]
            plan = client.get("/api/experiments/clear-plan").json()
            assert plan["count"] == 0
            assert (
                client.post(
                    "/api/experiments/clear", json={"token": plan["token"]}
                ).json()["count"]
                == 0
            )
            assert client.get(entry["manifestUrl"]).status_code == 200
    verify_pinned(display)
