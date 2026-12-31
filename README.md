# SST anomaly model

[Current state](PROJECT_STATE.md) · [Scientific provenance](PROVENANCE.md) ·
[Experiment index](docs/experiment_index.md) · [Development guidance](AGENTS.md)

## Current scientific route

For new supported research, use the [Annual Python interface](docs/engineering/command_catalogue.md#maintained-paired-year).
It defaults to scientific reporting, automatic strict Stream (D) or native
(C) transport, reusable Direct LU64 and 12 h ABA at CFL .50. Select
verification for full diagnostics or interactive for persistent 12 h steps.
[Final E04 results](docs/engineering/e04g6c_closure.md) cover both hemispheres,
February 2008–January 2009. Existing headless commands and historical case
definitions remain unchanged. [E05 collections](docs/engineering/command_catalogue.md#observation-collections)
store exact fields by default. Choose routine for qualified regional statistics
or visual for display only. Neither replaces a checkpoint.
[Storage evidence and limits](docs/engineering/e05_storage.md).

Start with the [command and ownership catalogue](docs/engineering/command_catalogue.md).
The prospective B0/control pair models **potential-temperature anomalies of
a geographically varying, fixed late-winter layer**, not skin SST. It uses
Annual24 heating, a transport-free thermal control and full wet-pairs-v2
transport with paired exchange, zero initial and incoming anomalies, and
half-day CN/ABA steps. [E03d](docs/engineering/e03d_representative_scale_qualification.md)
qualifies the separate real February–March 2008 command, not the full
five-year admission. [E04a](docs/engineering/e04a_history_verification.md) uses compact v3 receipts for
new headless journals. [E04b](docs/engineering/e04b_execution_identity_efficiency.md) binds execution inputs at admission.
Inactive damage can go undetected between full checks. Require successful
completion and verify the full history before analysis. See the catalogue
for launch and restart. [E04c](docs/engineering/e04c_monitoring_and_diagnostics.md)
shares same-stage face diagnostics without reducing monitoring coverage.
[E04d](docs/engineering/e04d_advection_optimisation.md) compiles native cell accounting.
[E04e](docs/engineering/e04e_thermal_optimisation.md) adds native thermal face and projection loops. Use a fresh build and output root.
[E04f](docs/engineering/e04f_integrated_qualification.md) separately qualifies
twelve months through January 2009 with a July restart and full audits.
[E04g-1](docs/engineering/e04g1_numerical_fidelity.md) compares those retained fields and budgets offline.
[E04g-2](docs/engineering/e04g2_diagnostic_overhead.md) reuses invariant
diagnostic work and keeps full reporting by default. Daily detail is
experimental and omits observations, not physical checks.
[E04g-3](docs/engineering/e04g3_implicit_solver.md) compares solver cost and heat-budget
error in isolated trials. Historical CG and its acceptance limits are unchanged.

[E04g-4a](docs/engineering/e04g4a_memory.md) reduces native face traffic and
full-reporting scratch without changing the annual trajectory.

[E04g-4b](docs/engineering/e04g4b_precision.md) compares experimental
precision choices. The historical reference remains float64 CG.

[E04g-4c](docs/engineering/e04g4c_simd.md) compares optional Apple Silicon
vector kernels with strict, contracted and approximate arithmetic. No new
compiler flags are required for normal runs.

[E04g-4d](docs/engineering/e04g4d_full_precision.md) compares six float64
configurations with fresh E04f years. Stream plus reusable Direct LU64
is now the preferred Annual backend; older commands retain their defaults.

[E04g-5a](docs/engineering/e04g5a_timestep.md) explains the coupling and
transport clocks. [E04g-5b](docs/engineering/e04g5b_cfl.md) tests both
together and finds a winter Gulf Stream failure at daily coupling.
[E04g-5c](docs/engineering/e04g5c_splitting.md) tests daily alternatives.
[E04g-5d](docs/engineering/e04g5d_decade.md) recommends half-day CFL 0.50
after ten continuous years; historical reproduction stays at 0.25.
[E04g-6a](docs/engineering/e04g6a_services.md) separates opt-in verification,
scientific reporting and persistent interactive advancement without changing
the numerical method. [E04g-6b](docs/engineering/e04g6b_lightweight.md)
compares 18 interactive solver and clock combinations. The seeded
predictor is experimental; retain D50 for full fidelity.

From an unoptimized Python 3.11 or 3.12 environment in the checkout:

```sh
python -m pip install -e .
python -m ssta_model.headless portable --backend numpy --output "$(pwd -P)/runs/portable-numpy"
python -m ssta_model.headless preflight --backend numpy --output "$(pwd -P)/runs/preflight-numpy"
```

Portable advances only a synthetic pair. Repeat to verify or resume that
identity. Preflight needs authenticated CNES/E3 and Annual24 products and a
fresh destination. Neither needs the viewer, Node, observations or an API.
See [architecture](docs/architecture.md) for the numerical sequence.

## Earlier models and the separate visual application

The original thermal model was a fixed, geographically varying mixed-layer SST anomaly model driven by
historical 12-mode atmospheric forcing and raw turbulent heat-flux regressions.
The primary historical simulation uses ERA5-targeted bilinear H, conservative
horizontal diffusion (kappa=1000 m²/s), damping gamma=16.072239642825945 W/m²/K,
and January 1979 ERA5 SSTA initialisation. This is retrospective comparison,
not independent forecast validation. The primary run omits advection, subduction,
seasonal H and stochastic forcing. A separate, explicitly enabled
[two-year MUSCL pilot](docs/archive/investigations/global_muscl_advection_pilot.md) tests partial-coverage
advection on the same global grid. Its generated results have since been
retired through the documented history reset.

The Cesium application opens in **Static**, a permanent collection of fixed H,
model-domain, circulation, MUSCL and obduction diagnostics. No historical
simulation or monthly anomaly file is loaded by Static. The native research grid
remains 0.25°; existing 0.5° display geometry is unchanged.

The optional local API generates new [fast previews](docs/interactive_sst_preview.md)
with seven independent controls: atmospheric heat forcing, Ekman heating, gamma,
horizontal advection, variable Ekman circulation, obduction and kappa. The viewer
defaults to the four temperature-tendency toggles enabled and variable Ekman circulation OFF; omitted API fields retain legacy defaults.
The [combined preview](docs/combined_preview.md) pairs vertical exchange with the
actual monthly horizontal face divergence, using a provisional zero-subsurface-
anomaly, net coarse-cell closure. New viewer runs use ≤3-day coupling and retain
24 monthly states; they are exploratory fixed-layer proxies, not observationally
validated SST forecasts. Numbered Model SSTA playback, Static and pinned Paint
Drops remain available. Comparisons, matched controls and budgets stay in
scientific storage.
The [history reset report](docs/experiment_reset_and_static_viewer.md)
documents the retired results, preserved evidence and reproduction prerequisites.

The permanent **📌 Baseline SST** is the [five-year notes-aligned baseline](docs/baseline_sst.md):
1 February 1979–1 February 1984, 61 states, fixed mean circulation, historical-PC
atmospheric and Ekman-gradient heating, paired net obduction, original gamma/H
and kappa=1000, with three-day coupling. Full-precision science and provenance
live under protected `runs/pinned_experiments/baseline_sst/`, outside clearing and
retention. It is a fixed-layer anomaly proxy, not exact native mean subduction or
validated surface SST. Verify with `python experiments/run_baseline_sst.py --verify`.
The interactive Run button still produces the existing two-year previews.

Alongside Static the [visible registry](configs/pinned_experiments.toml)
lists four regional Paint Drops in one collection, Baseline SST, N03 Refined
Baseline and V02 backed by **recovered V02-R**, not the rejected attempt. S02–S04 are archived
scientific experiments: all sealed states, figures, tables, provenance and display
assets remain protected, but their viewer entries are retired. The
[S05 boundary-consistency report](docs/s05_boundary_consistency.md) documents the
verified corrected sources and numerical gate that stopped its full integrations.
S05 has no viewer assets or registration. Ordinary numbered previews remain
available and disposable independently of these scientific archives.

## Start locally

Use ordinary Python (no `-O`, `-OO` or optimization environment setting).
The package rejects optimized imports to keep scientific assertions active.
For clean CI and local tests use the install line below in a fresh virtual
environment, then run `python -m pytest --collect-only -q` and
`python -m pytest -ra`. No viewer export is required for portable tests.
For a small offline [scientific smoke test](docs/engineering/e02a4_execution_and_restart.md)
from the checkout, run `python -m pytest -ra tests/test_portable_history.py`.
This uses temporary synthetic inputs, real solvers and NetCDF, not viewer
assets or retained observations. A C compiler enables the native comparison.

The [engineering register](docs/engineering/README.md) explains scope and exclusions.

For the separate legacy application use Python 3.11+ and Node.js 22+, with retained inputs in
`data/processed/`:

```sh
python -m pip install -e ".[dev,api,visualization,observations]"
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

The [historical thermal configuration](configs/historical_surface_flux_bilinear_h.toml) is
also the historical runner's default. Generated historical and pilot results were retired in the explicit history reset.
Their [metrics, figures, hashes and definitions](docs/archive/experiment_evidence/README.md)
remain available. Rebuild the historical baseline before invoking legacy
baseline-conditioned pilots; Static and current previews do not require it.

That historical backward-Euler finite-volume solver uses harmonic face depths, spherical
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

The viewer pins **📌 Static** and four regional paint drops: Atlantic, North Pacific,
South Atlantic and Southern Indian. They are five-year variable-Ekman advection-only
synthetic anomaly experiments (262 snapshots,
1 February 1979–1 February 1984). Reproduce with
`python experiments/run_atlantic_paint_drop.py`; regional generation uses
`python experiments/run_regional_paint_drop.py --region north_pacific` (also
`south_atlantic`, `southern_indian`). Add `--verify` for hash checks. The original
Atlantic evidence remains unchanged. `python experiments/audit_regional_paint_drops.py`
produces ignored per-frame diagnostics, comparison figures and bounded accuracy
checks. Source gaps and spatial coarsening limit physical interpretation; these
experiments are not the prospective B0 transport or exchange calculation.
Disposable previews occupy persistent reusable slots **1–5**. Confirmed
**Clear Experiments** removes eligible previews and releases their slots; after
clearing all, numbering restarts at 1. Pinned results and scientific inputs stay.
New previews default to fixed mean geostrophic and mean Ekman circulation; historical PCs still drive atmospheric and Ekman-gradient heating; existing API defaults and
scientific outputs remain compatible. Ordinary model-only colours use a fixed
midpoint-derived p2–p98 population; the sparse paint drop keeps a 0–1 K exception.
See the [viewer instructions](frontend/README.md).

## Repository organisation

See the [directory and dependency guide](docs/repository_structure.md) for raw and
processed inputs, caches, protected experiments, disposable previews, archived
investigations and provenance. Scientific locations and public imports are
preserved. An optional absolute `SSTA_DATA_ROOT` changes current input access,
while results and retention remain local to the checkout. Historical source
records are never rewritten to describe a later execution.

Scientific data have exactly two top-level folders: `data/raw/` for original
observations/imports/partner evidence, and `data/processed/` for validated derived
inputs. See the [verified data relocation](docs/data_directory_reorganisation.md).

Scientific equations follow the [canonical Czaja notation](docs/notation.md),
with explicit code/data mappings and dimensional corrections; model-specific
PC-variable advection and paired coarse exchange remain labelled extensions.
