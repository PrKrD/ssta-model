# Interactive damping end-to-end verification

Browser: http://127.0.0.1:5176/; local Python API: http://127.0.0.1:8000. Both services were started and the complete browser-triggered workflow was exercised.

Final verified run ID: `6055b164c7a048eb876c45d8c7a26443`. The numerical input initially preserved gamma=16.072239642825945. It was changed to 10, then Run Simulation was clicked. The intercepted POST body was exactly `{"gamma_w_m2_k":10}`; a status response reported gamma=10 and running while the button was disabled. On completion the viewer automatically selected Interactive model SSTA — gamma=10 and displayed 24 monthly states on the existing 128762-cell geometry.

January 1979 is the identical observed initial state; February 1979–December 1980 provides 23 integration intervals, with the final state timestamp 1 January 1981. Bilinear H, ERA5 domain, forcing, rho=1025, cp=3990, kappa=1000 and solver settings match the existing full bilinear-H diffusion experiment. Only damping and output period/location differ. No scientific input, H product, baseline damping or historical display asset was overwritten.

Numerical integration runtime for the final run: 30.918 seconds (export/loading additional).

| Domain | Active cells | December RMS difference from default gamma (K) | Maximum December difference (K) | Max budget residual (W/m²) |
|---|---:|---:|---:|---:|
| north | 232211 | 0.08453205 | 0.32921869 | 3.79569e-09 |
| south | 274670 | 0.07862434 | 0.21868056 | 4.60924e-09 |

Native January initial fields, H and active masks match the default run exactly, including missing values. The resulting nonzero differences establish that selected damping reaches the actual solver. Both gamma=10 native runs and all prior full-run outputs remain separate. The existing historical display manifest checksum is unchanged. See [machine-readable audit](verification.json).

Browser inspection verified the interactive December 1980 frame, 24-state timeline, previous/next, play/pause state and tooltip values. At 35.25°S, 30.25°E the December interactive tooltip showed −0.056069 K. Historical and interactive selections retained their separate timeline positions; both static H layers still disabled playback. The shared browser reports hidden visibility, so visible-tab timed autoplay was not directly observed; injected-clock timing tests and manual seeking/stepping pass.

Quality checks: 69 Python tests, Ruff lint/format checks, 32 frontend tests, production build and pip dependency checks passed. The installed Starlette test client emits a deprecation warning for HTTPX, and the existing Cesium bundle-size warning remains; neither caused failures. API tests cover invalid/nonfinite/out-of-range and extra parameter input, one-active-run admission, responsive status, successful/failed/missing-input runs, unique output folders and bounded asset serving. A tiny actual child-process solver test uses two gamma values and checks the first step analytically and all 24 labels.

Implementation files: src/ssta_model/api.py (request/status/results), src/ssta_model/interactive.py (fixed request and existing solver/export), configs/interactive_damping.toml, frontend/src/data/interactive.ts, frontend/src/ui/DampingControls.ts, existing application wiring and Vite API proxy. CI installs the optional API dependencies; the scientific core has no FastAPI import or numerical changes.

Launch from repository root: install `python -m pip install -e ".[api]"`, then `python -m uvicorn ssta_model.api:app --reload`; in another terminal use `cd frontend`, `npm ci`, `npm run dev`. Full setup/contracts/limits are documented in [interactive damping](../../docs/interactive_damping.md).

Local proof-of-concept limits: one Uvicorn worker, one active simulation, in-memory status lost on restart, no recovery/run-history UI, no cancellation of backend computation when a page closes. Unique ignored output directories survive and are not automatically deleted. No remote deployment, database or additional adjustable physics was added.

## Committed validation

Commit: [fc9c31d](https://github.com/PrKrD/ssta-model/commit/fc9c31d7a1d640431eb7f9f57a04c09eeff0676d), pushed to main.

[GitHub Actions](https://github.com/PrKrD/ssta-model/actions/runs/46059656635) passed Python 3.11, Python 3.12 and frontend jobs.
