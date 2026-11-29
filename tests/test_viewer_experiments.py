"""Read-only experiment catalogue/assets do not enter interactive-run retention."""

from fastapi.testclient import TestClient

from ssta_model.api import create_app


def test_catalogue_discovers_only_available_allowlisted_exports(tmp_path):
    (tmp_path / "configs").mkdir()
    (tmp_path / "configs/viewer_experiments.toml").write_text("""[experiments.pilot_b]
name="Saved pilot B"
directory="runs/pilot/display"
control="baseline"
coverage=true
[experiments.future]
name="Not finished"
directory="runs/future/display"
""")
    display = tmp_path / "runs/pilot/display"
    (display / "frames").mkdir(parents=True)
    (display / "manifest.json").write_text('{"format":"sst-comparison-f32-v4"}')
    (display / "frames/0000.bin").write_bytes(b"original frame")
    (display / "depth.bin").write_bytes(b"depth")
    sidecar = tmp_path / "runs/global_advection_timestep_review/viewer"
    sidecar.mkdir(parents=True)
    (sidecar / "coverage.bin").write_bytes(b"coverage")
    (sidecar / "response_population.json").write_text("[-1,0,1]")
    with TestClient(create_app(tmp_path)) as client:
        catalog = client.get("/api/experiments").json()
        assert len(catalog["experiments"]) == 1
        item = catalog["experiments"][0]
        assert item["controlUrl"] == "/data/era5_comparison/manifest.json"
        assert catalog["responsePopulation"] == [-1, 0, 1]
        assert (
            client.get(item["manifestUrl"]).json()["format"] == "sst-comparison-f32-v4"
        )
        assert (
            client.get("/api/experiments/pilot_b/frames/0000.bin").content
            == b"original frame"
        )
        assert client.get(item["coverageUrl"]).content == b"coverage"
        for path in ["model.nc", "request.toml", "frames/99999.bin", "../summary.json"]:
            assert client.get("/api/experiments/pilot_b/" + path).status_code == 404
        assert client.get("/api/experiments/unknown/manifest.json").status_code == 404
    assert (display / "frames/0000.bin").read_bytes() == b"original frame"


def test_missing_catalogue_keeps_api_available(tmp_path):
    with TestClient(create_app(tmp_path)) as client:
        assert client.get("/api/experiments").json() == {
            "experiments": [],
            "responsePopulation": None,
        }
