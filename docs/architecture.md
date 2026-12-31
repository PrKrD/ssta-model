# Architecture

[Current command catalogue](engineering/command_catalogue.md) · [Ownership and migrations](engineering/e03c_repository_restructuring.md)

## Maintained execution after E04

[Model](../src/ssta_model/execution.py) owns the calendar and four streams.
Annual supplies only benchmark dates. [Historical execution](engineering/command_catalogue.md#historical-execution)
passes an inclusive period to case resolution and signed extraction; the
dated adapter shares the monthly operators with bounded verification.
No historical CLI or viewer dispatch. An alternative forcing provider would
need its own admission, labels and identity, not changes to the archive.
[Examples](engineering/command_catalogue.md#maintained-paired-year) ·
[Decisions](engineering/e04g6c_closure.md)

```mermaid
flowchart TD
  A[Signed Annual24 inputs + fixed H + wet pairs] --> B[Admit both grids and control/B0 cases]
  B --> C{Resolve once}
  C -->|auto or explicit D/C| D[Stream or native + LU64 / 12 h ABA / .50]
  C -->|explicit R| R[Native CG64 / 12 h ABA / .25]
  D --> V[Verification: shared month + independent audit]
  R --> V
  D --> S[Scientific: shared month + scalar accounting]
  D --> I[Interactive: persistent half-day advancement]
  V --> F[Detailed maps and stage files]
  S --> O[Owned observations, summaries and paired restart]
  I --> T[Owned snapshot]
  S --> J[Lossless boundary checkpoint + external digest]
  J --> B
  O --> U[NetCDF batches + external tip]
  T -->|visual only| U
  U --> X[Verified xarray analysis]
```

The base case remains the authenticated reference, **not** a report of
the accelerated solver or effective CFL. Read the top-level policy with
the base cases in the run identity. [Accelerated bindings](../src/ssta_model/core/accelerated.py)
apply the qualified .50 subcycle count at the original .25 adapter call;
they do not widen the public transport bound. Stream replaces only native
RHS and accounting, not thermal face arithmetic. Its separate strict
[translation unit](../src/ssta_model/physics/stream.c) contains the 4c
float64 two-lane variant without experimental precision branches.
The native ABI checks typed extents and disjoint scratch. Runtime protection
excludes writable face bins, not physical coefficients or connectivity.

Each hemisphere and phase owns one fixed-system solver and scratch.
The stepper checks the geometry, masses, exchange, damping and matrix;
a second matrix is refused rather than reusing a stale factor. A new
trajectory rebuilds systems. Control endpoints bracket the whole month;
inflow face means are interpolated at physical RK times. No model or
numerical code depends on a file format chosen for compact observations.
Verification retains its own detailed writer and audit. Scientific
checkpoints bind calendar position and four exact endpoints to the run
identity; no sparse factors, scratch or emitted samples are restart state.

## Observation products

[Collection](../src/ssta_model/archive.py) consumes owned Model snapshots or
completed scientific callbacks, never solver scratch. A member directory
contains one immutable execution identity, two authenticated fixed grids and
ordered, atomically published batches. Each receipt binds its predecessor,
month range, unrounded service summaries and both NetCDF files. Seal the
latest digest outside the collection. Open verifies the full chain; subsequent
lazy slices presume immutable files. A separate exact checkpoint binds the
same execution policy and native build. No import from archival fields into
the model. [Usage](engineering/command_catalogue.md#observation-collections)
and [qualification](engineering/e05_storage.md).

## Historical and shared execution

**Current scientific admission:** [E03a](engineering/e03a_case_and_input_architecture.md)
binds the [paired plan](../src/ssta_model/prospective.py) to
[prepared arrays](../src/ssta_model/data/scientific.py), not to API startup,
display caches or a historical runner. [E03b](engineering/e03b_shared_scientific_runner.md)
connects [orchestration](../src/ssta_model/headless.py) to the shared
[month](../src/ssta_model/monthly.py), [monitors](../src/ssta_model/monthly_diagnostics.py),
[audit](../src/ssta_model/monthly_audit.py) and [journal](../src/ssta_model/accepted_history.py).
Preflight never advances. [E03d policy](../src/ssta_model/representative.py)
restricts the separate real command to eight transactions within the full
240-entry admission. The shared loop uses real geographic sites, not fixture
probes. Each February B0 receipt additionally binds its quarter-day history,
audit and [comparison](../src/ssta_model/analysis/refinement.py) on the same
control endpoints. Only accepted primary endpoints feed March.
[E04f](engineering/e04f_integrated_qualification.md) selects 48 transactions
through January 2009 in the same loop. Both policies bind the actual order
and bounds separately from the 240-entry admission. The annual command is
v3 only, with the same February-only refinement; histories cannot mix.

[E04g-6a](engineering/e04g6a_services.md) exposes opt-in [reporting services](../src/ssta_model/services.py)
for already admitted runners. Choose once before binding the numerical
backend. Verification uses the full month; scientific streams completed
observations and returns a scalar ledger; interactive owns the live field
and returns copies. Neither compact route issues accepted-history receipts.
All retain the numerical operators and matched control boundary clock.

[E04a](engineering/e04a_history_verification.md) pins a canonical manifest
and keeps committed state digests inside the exclusive writer. Verify active
dependencies before reading; validate each new transaction and its predecessor
without rescanning inactive history. Full checks at restart and completion
bound delayed detection. Use the [read-only verifier](../src/ssta_model/verify_history.py)
before later consumption. Historical v2 is not a v3 restart source.

[E04b](engineering/e04b_execution_identity_efficiency.md) separates
execution-scoped object and settings checks from full authentication.
Prepared fields and operator arrays are read-only during execution; solver
caches, native scratch and advancing state remain writable. Monthly provenance
comes from the original admission, not a rescan of potentially edited files.
Authenticate new external reads at use. No identity cache crosses processes.

[E04c](engineering/e04c_monitoring_and_diagnostics.md): the monthly observer consumes
the current packed MUSCL faces synchronously, never caching a native buffer
between RHS calls. Only the fixed contrast mask and weights persist with
the stage monitor. Independent replay and post-write audits do not consume
a stored face trace.

[E04d](engineering/e04d_advection_optimisation.md) keeps CFL, RK clocks and acceptance in
Python. Two checked native calls per RHS handle advancement and ordered
accounting separately. A single grid owns its writable scratch; use separate
runners for independent concurrent work. NumPy requires no native library.
[E04e](engineering/e04e_thermal_optimisation.md) attaches the admitted kernel only to
the runner's scaled diffusion geometry. Projection, expansion and ordered
face bins allocate fresh outputs. The independent graph, CSR residual,
SciPy iteration, line factor and physical acceptance remain separate.

```mermaid
flowchart LR
  A[Signed inputs and B cases] --> B[Ordered paired plan]
  B --> C[Control CN]
  C --> D[Both control endpoints]
  D --> E[Full ABA]
  C --> F[Independent monthly audit]
  E --> F
  F --> I{February real B0?}
  I -->|Yes| J[Quarter-day audit and matched comparison]
  J --> G[Verified v3 publication]
  I -->|No| G
  G --> H[Next transaction or restart]
```

For each calendar month process north then south, control before B0. The
control advances thermal diffusion, surface damping and paired atmospheric
and Ekman heating. Full dynamics bracket a 43,200 s CN step with two
21,600 s MUSCL stages using time-interpolated control inflow. Net upward
exchange adds a nonnegative implicit diagonal sink with zero incoming
anomaly. The control omits it. H, masks and support stay fixed. Sampling
and monitoring do not select physics. [File identity](../src/ssta_model/file_identity.py)
handles exact paths and byte hashes, not retirement exceptions.
[Historical defaults](../src/ssta_model/historical/monthly_defaults.py)
are loaded only for old omitted-argument calls.

## Historical and application workflows

The descriptions below are not prospective defaults.

The [N02 higher-order study](n02_higher_order_coupling.md) adds an explicit
Crank–Nicolson option to the existing sparse implicit stepper and a separate
array-only split-composition kernel. Original backward-Euler/Lie defaults are
unchanged. CN uses actual reduced old/new averages for residuals and process
ledgers; symmetric advection stages retain physical-time boundary interpolation.
Offline screening, selected refinements and scientific products are independent
of viewer/API workflows and preserve all existing scientific packages.

The [N01 baseline numerical audit](n01_numerical_convergence.md) is an offline,
bounded investigation with fixed original physical inputs and no viewer/API
dependency. Optional scalar diffusion/advection callbacks diagnose actual solver
and stage behaviour; omitted callbacks preserve original solutions and defaults.
N01 explicitly chooses CG tolerance and coupling intervals in its own runner,
retains original physical guards, and writes independent sealed scientific outputs.
The frozen baseline and stopped historical-advection sequence remain unchanged.

The [S05 boundary-consistency investigation](s05_boundary_consistency.md) reuses
S03 source reconstruction and the S02/S04 integrator through optional explicit
source/interval inputs; omitted behaviour is unchanged. Its local numerical gate
rejected full integrations. Source and bounded-preflight evidence is independent
of viewer assets. Scientific preservation reads both visible and archived pinned
registrations; only viewer routes request visible entries. Retired S02–S04 sealed
packages retain all integrity checks outside disposable preview clearing/retention.

The [S03 audit](s03_historical_transport_audit.md) and
[S04 empirical blends](s04_blended_advection.md) are independent offline scientific
workflows. The array-only `core/weighted_advection.py` scales complete MUSCL
temperature RHS evaluations and tracer ledgers while retaining the original
physical volume graph, CFL rates and full prognostic obduction. This deliberately
breaks the original full single-tracer temperature closure; actual integrated
heat budgets account for the empirical correction explicitly. Default/omitted
options remain unchanged. Read-only static audit layers and pinned monthly
blend layers reuse the existing display loaders and registry. Float64 optional
anomaly buffers support unrounded picking; no new interactive simulation request
controls, input preparation, API-dependent scientific kernel or general
experiment manager is introduced.

The scientific core remains independent of the Cesium frontend and optional
local API. Implement only processes required by the research experiment; no
general run manager, database or solver registry is introduced.

The [local damping adapter](interactive_damping.md) is optional. `api.py` handles
three request/status/result endpoints and display-file serving with one active
run. `interactive.py` applies the fixed tracked 24-month template, invokes the
existing runner in a child process and reuses the display aggregation. Active status
lives in memory; completed runs have local timestamp records and unique ignored
directories, with five-completion retention confined to interactive outputs. Scientific core
modules never import FastAPI or the adapter. Native damping remains available
through the research/API path; the viewer exposes the [half-degree preview](interactive_sst_preview.md)
with kappa and advection controls. It requests a three-day maximum over
two years. Seven days is the omitted preview API interval, not the UI policy.
The preview now supports independent temperature-tendency switches and a
[combined shared-face closure](combined_preview.md). `physics/paired_exchange.py`
derives monthly net upward/downward exchange from the same packed MUSCL face
divergence, including opens. Its nonnegative upward-volume/volume coefficient
enters the unchanged implicit diffusion step; a verified paired record is
required to use it with advection. `obduction_scheme=legacy` remains available
for old mean obduction-only requests and their source evidence. The optional nonnegative s⁻¹ diagonal in `DiffusionStepper` defaults
to None; full paired research cases supply the sink, unlike their controls. `data/obduction.py` caches
strict-complete-child, volume-weighted exchange separately from base inputs.
The coupled budget separates atmospheric forcing, surface damping, diffusion and
implicit obduction, including signed warm/cold contributions.
`interactive_preview.py` reuses the numerical kernels through array-only
`core/preview.py`; it runs a parameter-matched no-advection control before
prescribing monthly interpolated inflow. The optional [PC Ekman extension](time_varying_ekman_implementation.md)
uses `data/wind_stress.py` to import verified annual joint stress maps, match the
original PCs, and cache twelve native-summed face-transport bases per hemisphere.
The optional [Ekman mean-gradient heating](ekman_mean_gradient_forcing.md) source
uses array-only `physics/ekman_mean_gradient.py` and source-bound preparation in
`data/ekman_mean_gradient.py`. It contracts twelve original stress/PC coefficients
against strict native spherical gradients of an annual ERA5 SST surface proxy.
Supported native heat is area-summed into the preview with explicit partial-support
fractions. `core/coupling.py` adds it separately from turbulent forcing and keeps
its energy ledger distinct. It defaults off in legacy API requests but is independent of advection and
circulation variability; matched inflow controls use the same total source. No native research
configuration or authoritative scientific input is changed.
The mean-flow path remains the omitted-flag API default; the UI also starts with mean circulation; PC variability remains selectable. Variable flow rebuilds the existing MUSCL
object each month, retaining its core, limiter, RK2 and CFL policy. Compatible
new controls retain explicitly keyed float64 boundary states; old float32-only
controls are not silently treated as exact inflow. Independently estimated pumping and S_u remain diagnostics in the combined path;
its exchange instead uses the actual horizontal face divergence. See the
[scientific provenance](../PROVENANCE.md). `data/preview_cache.py` owns validated
static inputs and wet-footprint overlap to unchanged viewer geometry. Preview
results share interactive concurrency/retention; promoted scientific evidence
is protected separately. No native research configuration is changed.

## Scientific responsibilities

The 12-PC, observed-initialization and calendar-month descriptions below
refer to the original baseline. The E03a pair instead uses 24 ordered PCs,
zero initialization, half-day coupling and a dedicated prospective resolver.
Historical and interactive defaults do not select its scientific settings.

- [physics](../src/ssta_model/physics/) owns explicit physical calculations.
  `surface_flux.py` supplies heat capacity/tendency; `horizontal_diffusion.py`
  constructs symmetric conservative face exchanges, geometry, active indexing
  and polar-cap reduction from arrays, without file or xarray dependencies.
- [core](../src/ssta_model/core/) resolves TOML, orchestrates month intervals,
  checks budgets and writes output. `integration.py` retains the original
  independent-cell NumPy backward Euler kernel. `diffusion.py` solves the
  combined implicit finite-volume system using SciPy CG and longitude-line
  block preconditioning. Static geometry is reused, with matrices/factors cached
  for each calendar-month duration. No dense global matrix is formed.
- [forcing](../src/ssta_model/forcing/) reconstructs one monthly field from each
  hemisphere's original ordered 12 PCs and raw year-round turbulent maps. It
  never refits parameters, advances state or reads raw observations.
- [data](../src/ssta_model/data/) validates/loads compact scientific inputs.
  `runtime.py` checks coordinates, units, modes and masks, and can load only the
  configured observed initial month. `era5.py` independently prepares monthly
  SST climatology/anomalies; this is outside integration. Original atmospheric,
  damping and MLD preparation remains separate and is not rerun.
  `mld_rebuild.py` is a separate, explicitly invoked preparation workflow for
  proposed bilinear H and remapped source-mask comparisons. It preserves selected
  runtime products and never integrates SST; see [H rebuild](h_rebuild.md).
  `era5_h_candidate.py` reuses its source/interpolation kernels with the ERA5
  target mask and restricted polar retention; [candidate validation](h_era5_candidate.md)
  stays separate from runtime input/domain selection.
  `mean_circulation.py` separately prepares the native-grid offline circulation
  candidate using the selected H/domain and existing analysis kernels. Component
  support, shared-face budgets and the proposed obduction-only coefficient are
  explicit; this output is not a default runtime input. The optional global-grid
  pilot below consumes its supported currents only. See [preparation](mean_circulation_preparation.md).
  Runtime H selection now explicitly supports `baseline` and `era5_bilinear`.
  Original inputs/masks are validated first; the selected candidate changes H
  only, with complete active-cell coverage and exact polar-retention checks.
  Observed initialization preserves its original support intersection.
- [analysis](../src/ssta_model/analysis/) owns paired ERA5 metrics, regional series,
  native scientific figures, and the controlled with/without-diffusion comparison.
  Model and ERA5 comparisons use common finite ocean support. Analysis does not
  change simulation parameters or outputs.
- [experiments](../experiments/) provides thin runners/export commands using the
  tracked [configurations](../configs/).

The isolated [regional advection comparison](archive/investigations/advection_scheme_comparison.md)
uses array-only `physics/advection.py` for shared spherical transports, donor-cell
explicit/implicit updates and MUSCL–MC/RK2. Its analysis driver reuses the existing
forcing and diffusion kernels on a fixed two-year regional experiment, with
explicit baseline inflow and shared artificial diffusion boundaries. The
regional comparison does not enable advection in default model configurations;
no exchange/obduction is applied. Its benchmarks and generated results remain
separate from runtime inputs and historical exports.

The optional [global-grid MUSCL pilot](archive/investigations/global_muscl_advection_pilot.md) reuses
that limiter and RK2 integrator through a packed supported-face topology.
`core/advection.py` validates the prepared circulation and saved baseline inflow;
the monthly runner calls this stage only when explicitly enabled. The original
parent domain and diffusion graph remain intact. Default configurations stay
advection-disabled, while the experimental enabled configuration is restricted
to January 1979–December 1980. Coverage masks, external flux budgets and monthly
pilot results are saved separately; no substep output or exchange closure is added.
Optional shared coupling intervals reuse the same physical kernels with monthly
forcing held fixed; only monthly states are saved. The original read-only saved-experiment routes and monthly loader remain for
reproduction; the explicit history reset retires their old registrations. New
completed previews use the same unchanged geometry and bounded retention.
See the [visualisation/timestep review](archive/investigations/global_advection_visualisation_and_timestep_review.md).

Physics/forcing must not import the orchestrator, and the package must not import
experiments or frontend code. Parameter estimation/preparation is distinct from
applying fixed parameters. H is unchanged de Boyer Montégut (2023) maximum monthly
MLD, using original containing cells or the explicitly selected bilinear variant;
no seasonal depth evolution is introduced.
See [equations, geometry, conservation and solver tolerances](surface_flux_model.md)
and [ERA5 time/mask/skill conventions](era5_comparison.md).

## State and conservation

The native grid is 0.25 degrees. Active cells require ERA5 ocean, inclusive
extratropical centres, positive finite H, twelve finite coefficients and, for
observed initialization, finite January 1979 ERA5 SSTA. Missing cells stay NaN.
Initial observations are never assimilated later. February is the first forcing
month; exact interval ends/bounds are retained alongside calendar-month labels.
The independent polar cap is reduced with area-depth weights; native H and the
saved grid are retained unchanged. Residuals at the pole describe that cap volume.

The diffusion operator is a symmetric graph Laplacian with harmonic face H and
spherical face-length/centre-distance ratios. Each active shared face has equal
and opposite exchange; there is no flow through land, missing cells or artificial
tropical edges. Longitude wraps. Fully active exact poles become cap unknowns;
ambiguous partial active polar rows are rejected. Mass positivity makes the
combined backward-Euler matrix SPD. CG and independently computed physical
budgets must converge at every step or the run fails. The disabled/zero-kappa
path preserves the original numerical update exactly.

## Static visualization boundary

[data/static_viewer.py](../src/ssta_model/data/static_viewer.py) builds self-contained
fixed fields from the authoritative circulation and processed H products. It
reproduces the established half-degree geometry from original/bilinear H tile
membership, then applies validated spherical wet-footprint overlap. No simulation
or monthly ERA5 loading occurs. Native support and strict preview support are
separate. Coarse obduction uses the existing volume-weighted closure; vectors are
aggregated together before their speed is derived. Source hashes accompany assets.

The [frontend](../frontend/) defaults to the permanent non-temporal Static
collection, loads selected fields on demand, and has no date/playback controller
in that mode. Presentation adapters label source-derived diagnostics on the
half-degree viewer grid without rewriting source metadata or assets; the redundant
native core layer is hidden. Completed previews display only Model SSTA with
playback on exactly the same geometry; their Dataset selector is hidden. Result
storage still retains unchanged v4 monthly buffers, control/ERA5 differences and
budgets. The UI exposes only the fast half-degree simulation, with seven independent controls; the four temperature-tendency toggles start ON and circulation PC variability starts OFF. New viewer requests
explicitly select paired exchange and three-day coupling; legacy API defaults
retain original seven-day behaviour. Budgets retain separate atmospheric, Ekman
heating, damping, diffusion, horizontal flux/correction and vertical exchange
energies. Process switches, closure and coupling policy enter result/control
identities. The v4 display schema and source geometry remain unchanged. Preview cache
and both interactive exporters use standalone static geometry, never retired
historical results. [experiment_history.py](../src/ssta_model/experiment_history.py)
checks the tracked history epoch; older directory scans or protected records
cannot restore previous entries. New names are concise, with parameters separate.
Static is outside interactive retention. See the [reset report](experiment_reset_and_static_viewer.md).

Legacy historical and pilot exporters remain explicit research commands, with
regeneration prerequisites documented. Missing prescribed baseline inflow raises
an actionable error before a legacy pilot can use it. No scientific solver or
fixed input values were changed by the reset.

## Reproducibility and storage

The optional native MUSCL `engine = "c"` uses the same reconstruction and RK2
driver as NumPy; compilation and its source/compiler-keyed cache live in
[core/advection_acceleration.py](../src/ssta_model/core/advection_acceleration.py),
outside the numerical kernel. The headless command requires an explicit backend. Experimental
[preview preprocessing](../src/ssta_model/data/preview.py) aggregates volumes,
forcing and supported native face transports. The bounded
[performance benchmark](../experiments/benchmark_sst_performance.py) and opt-in
preview share it. The prospective route also uses its array-only block layout and projected diffusion, not a display cache. Its 0.5° specialization supplies the
opt-in interactive preview API; see [implementation](interactive_sst_preview.md).
See the measured
[performance review](sst_performance_and_fast_preview.md) for approximation,
coverage and export limitations. Coarse results are published only after an
explicit request, successful integration and checked monthly/display products.

Track definitions, source, tests and documentation. Scientific inputs live under
ignored `data/`; generated outputs, audits and figures under ignored `runs/`.
Old generated historical, pilot and interactive outputs were retired after
verified evidence archival. Their metrics, figures, configurations and numerical
product hashes remain in [the durable archive](archive/experiment_evidence/README.md);
all source/processed scientific inputs remain unchanged. Current Static and
preview paths do not require retired results. Interactive
retention remains confined to its five most recent completed runs.

Runs retain resolved configuration, original input/preprocessing hashes,
initialization identity, code revision/dirty state/source hashes, software
versions, solver settings/iterations/residuals and monthly statistics. Float64
integration is streamed to checked compressed float32 output. Numerical
conservation/convergence is separate from scientific agreement with ERA5, which
remains retrospective and not independent forecast validation.

## Pinned numerical demonstrations and disposable clearing

The offline [paint-drop driver](../experiments/run_atlantic_paint_drop.py) calls
[paint_drop.py](../src/ssta_model/paint_drop.py), reusing the unchanged preview
face transports, topology and MUSCL–MC/RK2 operator directly for one five-year PC-variable-Ekman experiment. It reads the
original 61-month PC prefix, verifies agreement with cached PCs, and does not call
surface/diffusion coupling or matched-control inflow. Zero incoming anomaly is
prescribed at supported-core open faces. The southern zero background is an
exact invariant separated by the unsupported tropical gap. Existing scientific
inputs and ordinary preview cache identities remain unchanged.

[pinned_experiments.toml](../configs/pinned_experiments.toml) independently
registers explicit hash-verified ignored five-year products under `runs/pinned_experiments/`.
The versioned `sst-paint-drop-f32-v2` manifest strictly validates the 262 elapsed-day
snapshots from 1979-02-01 to 1984-02-01; legacy v1 remains readable. Its
timeline and fixed colours are independent of unchanged normal v4 monthly validation. The same
Cesium geometry, picking and playback are reused. Pinned assets never enter the
UUID retention namespace, survive history resets, and report missing/damaged
assets explicitly.

The local API's `GET /api/experiments/clear-plan` and
`POST /api/experiments/clear` serialize with publication/retention/downloads under
the existing lock. A confirmation token binds the independently recalculated
eligible set. Only current-history, completed, unprotected preview UUID trees
without symlinks can be deleted; active/downloaded records and all shared inputs
are excluded. The UI confirms the count, refreshes the catalogue, and returns a
deleted selection to Static. This is deliberate local deletion, not hiding rows.

Display slots are reconciled under the same API lock into an atomic ignored
UUID-to-1–5 mapping. Surviving slots persist across restart; completion reuses the
vacated number, and clearing all eligibles frees slot 1. Scientific state names
and UUIDs remain intact. The visible catalogue includes Paint Drops, Baseline SST, N03 and recovered V02-R alongside Static and disposable entries.
The frontend's midpoint-colour adapter reads one saved model frame, independently
of ERA5 support, and reuses its finite population through playback and reset.
Signed symmetry and deterministic degenerate fallback are display policies;
comparison/skill masks, exporter schemas and cache identities remain unchanged.
Mean geostrophic and mean Ekman circulation are selected by default in the UI;
historical PCs remain active in atmospheric and Ekman-gradient heating; omitted legacy API flags still mean
fixed mean circulation.

Regional paint drops reuse the same `integrate`/export path in
[paint_drop.py](../src/ssta_model/paint_drop.py), with a small declarative basin
configuration and validated hemisphere-specific PC loader. Saved snapshots can
be spooled to disk; regions execute sequentially, never as simultaneous state
cubes. Existing Atlantic files are not rewritten. The read-only
[audit](../src/ssta_model/analysis/paint_drop_audit.py) independently verifies stored
hashes, interprets spherical centroids and boundary distances, and writes ignored
JSON/CSV/figures. [Accuracy checks](../src/ssta_model/analysis/paint_drop_accuracy.py)
reuse the original kernels for short CFL/native comparisons on common wet-child
footprints. Their numerical and coarsening errors are not relabelled as physical
mixing or observational skill. All four registered regions remain outside preview
retention, clearing and numbering; ordinary midpoint colours are unchanged.


## Protected five-year baseline

[baseline_sst.py](../src/ssta_model/baseline_sst.py) is a thin protected workflow
around the existing coupled preview runner and fixed tracked configuration.
[data/preview_history.py](../src/ssta_model/data/preview_history.py) reads original
61-month PC/ERA5 sequences without rebuilding fixed scientific inputs, verifies
the cached 24-state prefix, and preserves missing comparison support explicitly.
The runner accepts this explicit history/float64-storage option; ordinary API
requests remain fixed two-year previews. Calendar exports/result checks derive
length from the verified period rather than assuming 24 states. Scientific
float64 storage and float32 v4 display remain separate.

[analysis/baseline_sst.py](../src/ssta_model/analysis/baseline_sst.py) computes compact
monthly/regional/persistence and retrospective winter/all-month diagnostics; it
never changes integration parameters. A flat whole-package integrity seal reuses
the pinned asset protocol. The registry's `sst` kind selects the existing ordinary
SST/midpoint-colour loader, while paint-drop collections remain separate. The
baseline folder lies outside UUID clearing and retention. See the
[configuration and validation](baseline_sst.md).

## Canonical paths and research archive

[paths.py](../src/ssta_model/paths.py) centralises project/data/input/cache and
protected/disposable result locations, preserving all default paths and public
imports. Optional `SSTA_DATA_ROOT` affects current repository-relative data access;
absolute configured inputs remain explicit. Stable logical source keys are separate
from immutable historical execution paths. Scientific data now live only under `data/raw/` and `data/processed/`; original
imported regressions and supplied partner evidence were byte-verified into raw
subdirectories. Pinned packages remain in place. The [directory/dependency guide](repository_structure.md) documents
retained locations, cache identity implications, validation and the byte-verified
[relocation ledger](architecture_relocations.json). Historical circulation and
advection reports now have an [indexed archive](archive/investigations/README.md);
current scientific methods and their evidence remain linked and executable.

Current raw-input access and historical path translation are documented in the
[data relocation report](data_directory_reorganisation.md). No compatibility
folders or symlinks remain at the former external/temp locations.

Scientific descriptions use [Czaja-aligned notation](notation.md): mean
\(\mathbf V_{\mathrm{Ek}}\), anomalous \(\mathbf V'_{\mathrm{Ek}}\),
cell volume \(\mathcal V_i\), and turbulent-only \(F'_{\mathrm{turb}}\).
Existing code/data names remain unchanged; archived reports retain historical notation.
