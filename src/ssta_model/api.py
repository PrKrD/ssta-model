"""One local native damping or explicitly selected half-degree preview job."""

import hashlib
import json
import logging
import re
from concurrent.futures import ThreadPoolExecutor
from contextlib import asynccontextmanager
from datetime import UTC, datetime
from pathlib import Path
from threading import Lock
from time import perf_counter
from typing import Literal
from uuid import uuid4

from fastapi import FastAPI, HTTPException
from fastapi.exceptions import RequestValidationError
from fastapi.responses import FileResponse, JSONResponse
from pydantic import BaseModel, ConfigDict, Field, model_validator
from starlette.background import BackgroundTask

from ssta_model.experiment_history import (
    current_history,
    display_slots,
    history_epoch,
    next_name,
)
from ssta_model.interactive import execute_run
from ssta_model.interactive_preview import execute_preview, parameters
from ssta_model.interactive_storage import (
    RUN_ID,
    completed_runs,
    discard_failed_products,
    prune_completed,
    remove_completed,
    write_state,
)


class RunRequest(BaseModel):
    model_config = ConfigDict(extra="forbid")
    gamma_w_m2_k: float = Field(strict=True, ge=0, le=40, allow_inf_nan=False)
    mode: Literal["damping", "preview"] = "damping"
    kappa_m2_s: float = Field(
        default=1000.0, strict=True, ge=0, le=5000, allow_inf_nan=False
    )
    advection: bool = Field(default=True, strict=True)
    obduction: bool = Field(default=False, strict=True)
    ekman_forcing: Literal["mean", "pc"] = "mean"
    ekman_mean_gradient: bool = Field(default=False, strict=True)

    atmospheric_forcing: bool = Field(default=True, strict=True)
    obduction_scheme: Literal["legacy", "paired"] | None = None
    max_coupling_days: float = Field(
        default=7.0, strict=True, ge=1, le=7, allow_inf_nan=False
    )

    @model_validator(mode="after")
    def fixed_native(self):
        if self.mode == "damping" and self.model_fields_set & {
            "kappa_m2_s",
            "advection",
            "obduction",
            "ekman_forcing",
            "ekman_mean_gradient",
            "atmospheric_forcing",
            "obduction_scheme",
            "max_coupling_days",
        }:
            raise ValueError("Select preview mode to adjust diffusivity/advection")
        if self.mode == "preview":
            settings = parameters(
                self.gamma_w_m2_k,
                self.kappa_m2_s,
                self.advection,
                self.obduction,
                self.ekman_forcing,
                self.ekman_mean_gradient,
                self.atmospheric_forcing,
                self.obduction_scheme,
                self.max_coupling_days,
            )
            self.obduction_scheme = settings["obduction_scheme"]
        return self


class ClearRequest(BaseModel):
    model_config = ConfigDict(extra="forbid")
    token: str = Field(pattern=r"^[a-f0-9]{64}$", strict=True)


def create_app(root=None, execute=execute_run, preview_execute=execute_preview):
    root = Path(root or Path(__file__).resolve().parents[2]).resolve()
    base = root / "runs/interactive_damping"
    records = {
        folder.name: state
        for _, folder, state in completed_runs(base)
        if current_history(root, state)
    }
    serving = {}
    lock = Lock()
    active = None

    @asynccontextmanager
    async def lifespan(app):
        with ThreadPoolExecutor(max_workers=1) as executor:
            app.state.executor = executor
            yield

    app = FastAPI(title="Local SST simulations", lifespan=lifespan)
    from ssta_model.viewer_experiments import install_experiment_routes

    install_experiment_routes(app, root, lock=lock)

    @app.exception_handler(RequestValidationError)
    async def invalid_request(request, error):
        if request.url.path == "/api/experiments/clear":
            return JSONResponse(
                status_code=422,
                content={
                    "detail": "Clear requires only a valid confirmation token; paths and run lists are not accepted."
                },
            )
        return JSONResponse(
            status_code=422,
            content={
                "detail": "Damping must be a finite number from 0 to 40, kappa from 0 to 5000, coupling days from 1 to 7; all process switches must be boolean. Ekman circulation is mean or pc. Combined or variable obduction requires the paired face-divergence closure. Native damping mode keeps other settings fixed."
            },
        )

    def cleanup():
        try:
            for expired in prune_completed(base, set(serving) | {active}):
                records.pop(expired, None)
        except OSError:
            logging.getLogger(__name__).exception(
                "Interactive retention cleanup failed"
            )

    def release(run_id):
        with lock:
            serving[run_id] -= 1
            if not serving[run_id]:
                del serving[run_id]
            cleanup()

    def persist(folder, run_id):
        write_state(
            folder, **{k: v for k, v in records[run_id].items() if k != "run_id"}
        )

    def record(run_id):
        with lock:
            if RUN_ID.fullmatch(run_id) and (base / ".expired" / run_id).is_file():
                raise HTTPException(
                    410, "Interactive run expired under the five-run retention policy."
                )
            if run_id not in records:
                raise HTTPException(
                    404,
                    "Unknown run ID; local run status resets when the API restarts.",
                )
            result = dict(records[run_id])
            if result["status"] == "completed" and result.get("mode") == "preview":
                number = display_slots(root).get(run_id)
                if number is not None:
                    result["name"] = str(number)
            return result

    def work(run_id, folder, body):
        nonlocal active
        clock = perf_counter()
        with lock:
            records[run_id]["status"] = "running"
        try:
            if body.mode == "preview":
                preview_execute(
                    root,
                    folder,
                    parameters(
                        body.gamma_w_m2_k,
                        body.kappa_m2_s,
                        body.advection,
                        body.obduction,
                        body.ekman_forcing,
                        body.ekman_mean_gradient,
                        body.atmospheric_forcing,
                        body.obduction_scheme,
                        body.max_coupling_days,
                    ),
                )
            else:
                execute(root, folder, body.gamma_w_m2_k)
            if not (folder / "display/manifest.json").is_file():
                raise RuntimeError("Simulation produced no display manifest")
        except Exception as error:
            try:
                discard_failed_products(folder)
            except OSError:
                logging.getLogger(__name__).exception(
                    "Failed-run product cleanup failed"
                )
            with lock:
                records[run_id].update(status="failed", error=str(error))
                try:
                    persist(folder, run_id)
                except OSError:
                    logging.getLogger(__name__).exception("Could not record failed run")
                active = None
        else:
            with lock:
                records[run_id].update(
                    status="completed",
                    completed_at=datetime.now(UTC).isoformat(),
                    api_worker_seconds=perf_counter() - clock,
                )
                try:
                    persist(folder, run_id)
                    cleanup()
                except OSError:
                    logging.getLogger(__name__).exception(
                        "Could not record completion/retention; results preserved"
                    )
                active = None

    def clear_plan():
        eligible = [
            (folder.name, state.get("completed_at"))
            for _, folder, state in completed_runs(base)
            if state.get("mode") == "preview"
            and state.get("run_id") == folder.name
            and current_history(root, state)
            and not state.get("protected", False)
            and folder.name not in serving
            and folder.name != active
        ]
        ids = [run_id for run_id, _ in eligible]
        return {
            "count": len(ids),
            "token": hashlib.sha256(
                json.dumps(eligible, sort_keys=True).encode()
            ).hexdigest(),
            "run_ids": ids,
        }

    @app.get("/api/experiments/clear-plan")
    async def preview_clear_plan():
        with lock:
            return clear_plan()

    @app.post("/api/experiments/clear")
    async def clear_previews(body: ClearRequest):
        with lock:
            plan = clear_plan()
            if body.token != plan["token"]:
                raise HTTPException(
                    409,
                    "Disposable runs changed; review and confirm a fresh clear plan.",
                )
            try:
                removed = remove_completed(base, plan["run_ids"])
            except (OSError, ValueError) as error:
                raise HTTPException(409, f"Clearing stopped safely: {error}") from error
            for run_id in removed:
                records.pop(run_id, None)
            # Empty history releases every display number, including 1.
            display_slots(root)
            return {"removed": removed, "count": len(removed)}

    @app.post("/api/run", status_code=202)
    async def run(body: RunRequest):
        nonlocal active
        with lock:
            if active is not None:
                raise HTTPException(
                    409,
                    "A simulation is already queued or running. Wait for it to finish.",
                )
            run_id = uuid4().hex
            folder = base / run_id
            folder.mkdir(parents=True, exist_ok=False)
            result = {
                "run_id": run_id,
                "gamma_w_m2_k": body.gamma_w_m2_k,
                "status": "queued",
                "error": None,
                "mode": body.mode,
                "history_epoch": history_epoch(root),
                "name": next_name(
                    base,
                    history_epoch(root),
                    body.mode,
                    body.advection,
                    body.obduction,
                    body.ekman_forcing,
                ),
                **(
                    {
                        "kappa_m2_s": body.kappa_m2_s,
                        "advection": body.advection,
                        "obduction": body.obduction,
                        "ekman_forcing": body.ekman_forcing,
                        "ekman_mean_gradient": body.ekman_mean_gradient,
                        "atmospheric_forcing": body.atmospheric_forcing,
                        "obduction_scheme": body.obduction_scheme,
                        "max_coupling_days": body.max_coupling_days,
                    }
                    if body.mode == "preview"
                    else {}
                ),
            }
            records[run_id] = dict(result)
            active = run_id
            app.state.executor.submit(work, run_id, folder, body)
        return result

    @app.get("/api/status/{run_id}")
    async def status(run_id: str):
        return record(run_id)

    def completed(run_id):
        result = record(run_id)
        if result["status"] != "completed":
            raise HTTPException(409, result["error"] or f"Run is {result['status']}")
        return result

    @app.get("/api/results/{run_id}")
    async def results(run_id: str):
        return {
            **completed(run_id),
            "dataset_url": f"/api/results/{run_id}/manifest.json",
        }

    @app.get("/api/results/{run_id}/{asset:path}")
    async def asset(run_id: str, asset: str):
        if not re.fullmatch(
            r"(?:control/)?(?:manifest\.json|depth\.bin|coverage\.bin|obduction_coverage\.bin|obduction_gamma\.bin|frames/[0-9]{4}\.bin)",
            asset,
        ):
            raise HTTPException(404, "Unknown display asset")
        completed(run_id)
        with lock:
            # Recheck expiry under the deletion lock; pin through transmission.
            if (base / ".expired" / run_id).is_file():
                raise HTTPException(
                    410, "Interactive run expired under the five-run retention policy."
                )
            path = base / run_id / "display" / asset
            if not path.is_file() or path.resolve() != path.absolute():
                raise HTTPException(404, "Display asset missing or linked")
            serving[run_id] = serving.get(run_id, 0) + 1
        return FileResponse(
            path,
            background=BackgroundTask(release, run_id),
            media_type="application/json"
            if asset == "manifest.json"
            else "application/octet-stream",
        )

    return app


app = create_app()
