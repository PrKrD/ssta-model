"""Read-only allowlisted local scientific exports, separate from interactive runs."""

import json
import re
import tomllib
from pathlib import Path

from fastapi import HTTPException, Response
from fastapi.responses import FileResponse

from ssta_model.experiment_history import current_history, history_epoch
from ssta_model.interactive_storage import completed_runs


def install_experiment_routes(app, root):
    root = Path(root)
    sidecars = root / "runs/global_advection_timestep_review/viewer"

    def entries():
        path = root / "configs/viewer_experiments.toml"
        if not path.is_file():
            return {}
        with path.open("rb") as stream:
            config = tomllib.load(stream)
            result = (
                {}
                if config.get("history", {}).get("epoch")
                else config.get("experiments", {})
            )
        for entry in result.values():
            directory = (root / entry["directory"]).resolve()
            if not directory.is_relative_to((root / "runs").resolve()):
                raise HTTPException(500, "Experiment export must remain under runs/")
            entry["path"] = directory
        return result

    @app.get("/api/experiments")
    async def experiments(response: Response):
        response.headers["Cache-Control"] = "no-store"
        available = {
            key: entry
            for key, entry in entries().items()
            if (entry["path"] / "manifest.json").is_file()
        }
        population_path = sidecars / "response_population.json"
        population = (
            json.loads(population_path.read_text())
            if population_path.is_file() and history_epoch(root) is None
            else None
        )
        previews = []
        for _, folder, state in completed_runs(root / "runs/interactive_damping"):
            if state.get("mode") != "preview" or not current_history(root, state):
                continue
            path = folder / "display/manifest.json"
            if not path.is_file():
                continue
            manifest = json.loads(path.read_text())
            base = f"/api/results/{folder.name}"
            previews.append(
                {
                    "id": f"preview_{folder.name}",
                    "name": state.get("name", manifest["name"]),
                    "manifestUrl": f"{base}/manifest.json",
                    "controlUrl": f"{base}/control/manifest.json",
                    "coverageUrl": f"{base}/obduction_coverage.bin"
                    if manifest.get("parameters", {}).get("obduction")
                    else f"{base}/coverage.bin",
                    "obductionGammaUrl": f"{base}/obduction_gamma.bin"
                    if manifest.get("parameters", {}).get("obduction")
                    else None,
                }
            )
        return {
            "experiments": [
                {
                    "id": key,
                    "name": entry["name"],
                    "manifestUrl": f"/api/experiments/{key}/manifest.json",
                    "controlUrl": (
                        "/data/era5_comparison/manifest.json"
                        if entry.get("control") == "baseline"
                        else f"/api/experiments/{entry['control']}/manifest.json"
                    )
                    if entry.get("control") in {"baseline", *available}
                    else None,
                    "coverageUrl": f"/api/experiments/{key}/coverage.bin"
                    if entry.get("coverage") and (sidecars / "coverage.bin").is_file()
                    else None,
                }
                for key, entry in available.items()
            ]
            + previews,
            "responsePopulation": population,
        }

    @app.get("/api/experiments/{experiment}/{asset:path}")
    async def experiment_asset(experiment: str, asset: str):
        definitions = entries()
        if experiment not in definitions or not re.fullmatch(
            r"manifest\.json|depth\.bin|coverage\.bin|frames/[0-9]{4}\.bin", asset
        ):
            raise HTTPException(404, "Unknown experiment asset")
        entry = definitions[experiment]
        path = (
            sidecars / asset
            if asset == "coverage.bin" and entry.get("coverage")
            else entry["path"] / asset
        )
        if not path.is_file() or not path.resolve().is_relative_to(
            (root / "runs").resolve()
        ):
            raise HTTPException(404, "Experiment asset missing")
        return FileResponse(
            path,
            media_type="application/json"
            if asset.endswith(".json")
            else "application/octet-stream",
            headers={"Cache-Control": "no-cache"},
        )
