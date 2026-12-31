# SST anomaly model

[Current state](PROJECT_STATE.md) · [Scientific provenance](PROVENANCE.md) ·
[Experiment index](docs/experiment_index.md) · [Development guidance](AGENTS.md)

## Current scientific route

The research model evolves **potential-temperature anomalies (K) in a
geographically varying, fixed late-winter layer**, not skin SST. It runs both
extratropical 0.5° grids with prescribed circulation, historical Annual24
heating and zero incoming subsurface anomaly. Each B0 trajectory receives
boundary donors from its own transport-free thermal control. This is a
retrospective experiment, not a forecast. [A14](docs/a14_scientific_synthesis.md)
documents the amplitude, persistence and spatial limitations.

## Run a historical experiment

Use a clean Git checkout, Python 3.11 or 3.12 without optimisation and a C
compiler. Create a virtual environment and run `python -m pip install -e .`.
Real runs require [eight authenticated CNES/E3 and Annual24 files](docs/engineering/command_catalogue.md#historical-execution)
not distributed with Git. Without them try the synthetic example below.

```python
from ssta_model.execution import Model, input_files
from ssta_model.archive import Collection

print(input_files())  # verify both sets before starting
run = Model("runs/example", start="1999-12", end="2000-02")
out = Collection.create("runs/example-fields", run)
tip = out.append(run, len(run.months))  # store tip independently
saved = Collection("runs/example-fields", tip)
saved.verify(require_complete=True)
with saved.open("north") as ds:
    print(ds.time.values, (ds.B0 - ds.control).isel(time=-1).max().item())
print(saved.summary()["2000-02"]["B0/north"]["budget"])
```

Choose new directories and inclusive months within **1979-01 to 2026-10**.
A fresh start means zero, not spin-up. Default: scientific, float64 Direct
LU64, 12 h ABA, CFL .50, strict Stream D on compatible Apple Silicon or
native C. Use verification for full diagnostics and interactive for persistent
stepping. [Configuration, benchmark, batching and restart](docs/engineering/command_catalogue.md#historical-execution)
· [E06 qualification](docs/engineering/e06_closure.md) · [Storage limits](docs/engineering/e05_storage.md).
Annual is the February 2008–January 2009 wrapper. Earlier commands retain
their own policies; see the [engineering index](docs/engineering/README.md).

## Synthetic smoke test and bounded preflight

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
