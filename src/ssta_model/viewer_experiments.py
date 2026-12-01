"""Read-only allowlisted local scientific exports, separate from interactive runs."""

import json
import re
import tomllib
from pathlib import Path
from threading import Lock

from fastapi import HTTPException, Response
from fastapi.responses import FileResponse

from ssta_model.experiment_history import current_history, display_slots, history_epoch
from ssta_model.interactive_storage import completed_runs
from ssta_model.pinned_experiments import group_pinned, pinned_entries, verify_pinned


def install_experiment_routes(app, root, lock=None):
    lock = lock or Lock()
    root = Path(root)
    verified = {}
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
    def experiments(response: Response):
        with lock:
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
            slots = display_slots(root)
            previews = []
            for _, folder, state in completed_runs(root / "runs/interactive_damping"):
                if (
                    state.get("mode") != "preview"
                    or not current_history(root, state)
                    or folder.name not in slots
                ):
                    continue
                path = folder / "display/manifest.json"
                if not path.is_file():
                    continue
                manifest = json.loads(path.read_text())
                base = f"/api/results/{folder.name}"
                previews.append(
                    {
                        "id": f"preview_{folder.name}",
                        "name": str(slots[folder.name]),
                        "manifestUrl": f"{base}/manifest.json",
                        "controlUrl": f"{base}/control/manifest.json",
                        "coverageUrl": f"{base}/obduction_coverage.bin"
                        if manifest.get("parameters", {}).get("obduction")
                        else f"{base}/coverage.bin",
                        "obductionGammaUrl": f"{base}/obduction_gamma.bin"
                        if manifest.get("parameters", {}).get("obduction")
                        and (folder / "display/obduction_gamma.bin").is_file()
                        else None,
                    }
                )
            pinned = []
            for key, entry in pinned_entries(root, visible_only=True).items():
                directory = entry["path"]
                error = None
                try:
                    # A read-only cached verification is invalidated by any product stat change.
                    fingerprint = tuple(
                        (str(p), p.stat().st_size, p.stat().st_mtime_ns)
                        for p in sorted(directory.parent.rglob("*"))
                        if p.is_file()
                    )
                    integrity = directory.parent / "integrity.json"
                    stamp = (
                        *fingerprint,
                        (
                            str(integrity),
                            integrity.stat().st_size,
                            integrity.stat().st_mtime_ns,
                        ),
                    )
                    if verified.get(key) != stamp:
                        verify_pinned(directory)
                        verified[key] = stamp
                except (OSError, ValueError) as failure:
                    error = (
                        str(failure)
                        + "; regenerate with "
                        + entry.get(
                            "regenerate",
                            "python experiments/run_atlantic_paint_drop.py",
                        )
                    )
                pinned.append(
                    {
                        "id": key,
                        "name": entry["name"],
                        "kind": entry.get("kind", "paint-drop"),
                        "pinned": True,
                        "available": error is None,
                        "error": error,
                        "manifestUrl": f"/api/experiments/{key}/manifest.json",
                        "controlUrl": "/api/experiments/baseline_sst/manifest.json"
                        if entry.get("historical_transport")
                        or entry.get("baseline_reference")
                        else None,
                        "coverageUrl": None,
                    }
                )
            return {
                "experiments": group_pinned(root, pinned)
                + [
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
                        if entry.get("coverage")
                        and (sidecars / "coverage.bin").is_file()
                        else None,
                    }
                    for key, entry in available.items()
                ]
                + sorted(previews, key=lambda e: int(e["name"])),
                "responsePopulation": population,
            }

    @app.get("/api/experiments/{experiment}/{asset:path}")
    async def experiment_asset(experiment: str, asset: str):
        pinned = pinned_entries(root, visible_only=True)
        definitions = {**entries(), **pinned}
        if experiment not in definitions or not re.fullmatch(
            r"manifest\.json|depth\.bin|coverage\.bin|frames/[0-9]{4}\.bin|precision/[0-9]{4}\.bin|tendencies/(?:advection|obduction|prognostic_advection|historical_advection)/[0-9]{4}\.bin|(?:historical_mean|historical_rms|cumulative_source|open_boundary|interior|maximum_a|maximum_c|transport_coverage)\.bin",
            asset,
        ):
            raise HTTPException(404, "Unknown experiment asset")
        entry = definitions[experiment]
        if experiment in pinned:
            if not entry["path"].is_dir():
                raise HTTPException(
                    404,
                    "Pinned paint-drop assets missing; "
                    + entry.get(
                        "regenerate",
                        "run python experiments/run_atlantic_paint_drop.py",
                    ),
                )
            # Verify the requested file against the immutable published integrity record.
            integrity = entry["path"].parent / "integrity.json"
            if not integrity.is_file() or integrity.resolve() != integrity.absolute():
                raise HTTPException(409, "Pinned integrity record missing or linked")
            from ssta_model.data.prepare import checksum

            record = json.loads(integrity.read_text())
            requested = entry["path"] / asset
            key = f"{entry['path'].name}/{asset}"
            if (
                requested.resolve() != requested.absolute()
                or not requested.is_file()
                or record.get(key) != checksum(requested)
            ):
                raise HTTPException(
                    409, "Pinned asset missing, linked or failed integrity"
                )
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
