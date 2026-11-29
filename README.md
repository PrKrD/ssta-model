# SST anomaly model

A fixed, geographically varying mixed-layer SST anomaly model driven by
historical 12-mode atmospheric forcing and raw turbulent heat-flux regressions.
The primary historical simulation uses ERA5-targeted bilinear H, conservative
horizontal diffusion (kappa=1000 m²/s), damping gamma=16.072239642825945 W/m²/K,
and January 1979 ERA5 SSTA initialisation. This is retrospective comparison,
not independent forecast validation. The primary run omits advection, subduction,
seasonal H and stochastic forcing. A separate, explicitly enabled
[two-year MUSCL pilot](docs/global_muscl_advection_pilot.md) tests partial-coverage
advection on the same global grid. Its generated results have since been
retired through the documented history reset.

The Cesium application opens in **Static**, a permanent collection of fixed H,
model-domain, circulation, MUSCL and obduction diagnostics. No historical
simulation or monthly anomaly file is loaded by Static. The native research grid
remains 0.25°; existing 0.5° display geometry is unchanged.

The optional local API generates new [fast previews](docs/interactive_sst_preview.md)
with gamma, kappa and mutually exclusive control/advection/obduction through the
single **Fast 0.5° SST simulation** interface. Horizontal advection offers fixed
mean or PC-reconstructed monthly Ekman stress. Validated completions retain their
names and 24 monthly states and display **Model SSTA only** with playback;
Dataset is reserved for Static. ERA5 comparisons and matched controls remain in
scientific storage. **Advection + obduction — not yet available** explains the
missing coupled implementation and disables Run without submitting a request.
The [history reset report](docs/experiment_reset_and_static_viewer.md)
documents the retired results, preserved evidence and reproduction prerequisites.

## Start locally

Use Python 3.11+ and Node.js 22+, with the retained authoritative inputs in
`data/processed/`:

```sh
python -m pip install -e ".[dev,api,visualization]"
python experiments/export_static_viewer.py
python -m uvicorn ssta_model.api:app --reload
```

In another terminal:

```sh
cd frontend
npm ci
npm run dev
```

Open the Vite URL (normally http://127.0.0.1:5173/). Static works without the API.
To simulate, choose the ocean process, gamma and kappa, then **Run Simulation**.
Cold-cache preparation/compilation can add time. The application retains five
disposable completed runs; Static is outside retention.

## Science and reproducibility

The [primary configuration](configs/historical_surface_flux_bilinear_h.toml) is
also the historical runner's default. Generated historical and pilot results were retired in the explicit history reset.
Their [metrics, figures, hashes and definitions](docs/archive/experiment_evidence/README.md)
remain available. Rebuild the historical baseline before invoking legacy
baseline-conditioned pilots; Static and current previews do not require it.

The backward-Euler finite-volume solver uses harmonic face depths, spherical
geometry, periodic longitude, no-flux inactive boundaries and the existing
conservative polar cap. H remains geographically varying and temporally fixed:
maximum valid monthly de Boyer Montégut (2023) climatology
([DOI](https://doi.org/10.17882/91774)), density threshold 0.03 kg/m³ from 10 m.
Bilinear mapping preserves the authorised ERA5 active domain and limited polar
containing-cell values; it does not add observational resolution. rho=1025 kg/m³
and cp=3990 J/kg/K remain fixed. February 1979–October 2026 gives 573 integrated
states after January initialisation. Later observations do not enter dynamics.

Validate with `python -m pytest`, `ruff check .`, `ruff format --check .`, then
`npm test` and `npm run build` from `frontend/`. Generated science and display
assets stay Git-ignored. See [architecture](docs/architecture.md),
[scientific equations](docs/surface_flux_model.md), [ERA5 conventions](docs/era5_comparison.md),
[H reconstruction](docs/h_era5_candidate.md), [experiment commands](experiments/README.md),
[input provenance](data/README.md) and [output/retention guidance](runs/README.md).

The viewer also permanently lists two **Atlantic Paint Drop** advection-only
numerical demonstrations, with weekly snapshots over 90 days and fixed 0–1 K
colours. Reproduce with `python experiments/run_atlantic_paint_drop.py`; use
`--verify` to check existing products without integration. **Clear Experiments**
confirms a count before removing disposable previews, preserving Static, pinned
results, scientific inputs, protected evidence and active work. See the
[viewer instructions](frontend/README.md).
