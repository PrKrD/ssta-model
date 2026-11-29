# Architecture

The scientific core remains independent of the Cesium frontend and optional
local API. Implement only processes required by the research experiment; no
general run manager, database or solver registry is introduced.

The [local damping adapter](interactive_damping.md) is optional. `api.py` handles
three request/status/result endpoints and display-file serving with one active
run. `interactive.py` applies the fixed tracked 24-month template, invokes the
existing runner in a child process and reuses the display aggregation. Active status
lives in memory; completed runs have local timestamp records and unique ignored
directories, with five-completion retention confined to interactive outputs. Scientific core
modules never import FastAPI or the adapter. Native damping mode still exposes
only gamma. The explicitly selected [half-degree preview](interactive_sst_preview.md)
also exposes kappa and an advection switch, on a fixed two-year/seven-day policy.
It now offers mutually exclusive control, advection-only and
[obduction-only](obduction_only_implementation.md) processes. Combined requests
are rejected. The optional nonnegative s⁻¹ diagonal in `DiffusionStepper` defaults
to None; research configurations never supply it. `data/obduction.py` caches
strict-complete-child, volume-weighted exchange separately from base inputs.
The coupled budget separates atmospheric forcing, surface damping, diffusion and
implicit obduction, including signed warm/cold contributions.
`interactive_preview.py` reuses the numerical kernels through array-only
`core/preview.py`; it runs a parameter-matched no-advection control before
prescribing monthly interpolated inflow. `data/preview_cache.py` owns validated
static inputs and wet-footprint overlap to unchanged viewer geometry. Preview
results share interactive concurrency/retention; promoted scientific evidence
is protected separately. No native research configuration is changed.

## Scientific responsibilities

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

The isolated [regional advection comparison](advection_scheme_comparison.md)
uses array-only `physics/advection.py` for shared spherical transports, donor-cell
explicit/implicit updates and MUSCL–MC/RK2. Its analysis driver reuses the existing
forcing and diffusion kernels on a fixed two-year regional experiment, with
explicit baseline inflow and shared artificial diffusion boundaries. The
regional comparison does not enable advection in default model configurations;
no exchange/obduction is applied. Its benchmarks and generated results remain
separate from runtime inputs and historical exports.

The optional [global-grid MUSCL pilot](global_muscl_advection_pilot.md) reuses
that limiter and RK2 integrator through a packed supported-face topology.
`core/advection.py` validates the prepared circulation and saved baseline inflow;
the monthly runner calls this stage only when explicitly enabled. The original
parent domain and diffusion graph remain intact. Default configurations stay
advection-disabled, while the experimental enabled configuration is restricted
to January 1979–December 1980. Coverage masks, external flux budgets and monthly
pilot results are saved separately; no substep output or exchange closure is added.
Optional shared coupling intervals reuse the same physical kernels with monthly
forcing held fixed; only monthly states are saved. Read-only saved-experiment
API routes and a URL-aware frontend loader serve allowlisted exports on the
unchanged geometry, without replacing baseline assets or interactive retention.
See the [visualisation/timestep review](global_advection_visualisation_and_timestep_review.md).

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

[data/historical_export.py](../src/ssta_model/data/historical_export.py) reads only
saved primary bilinear-H model SST and processed ERA5/H inputs. It never integrates
physics, prepares inputs or opens retired original-H historical outputs. Shared
[comparison aggregation](../src/ssta_model/data/comparison_export.py) supplies the
existing native ocean-area weighting. One unchanged 0.5° grid, two float32 arrays
per monthly file (model, ERA5) and one static bilinear H array form the v4 contract.
The geometry preserves original/bilinear processed-H tile membership for compatibility;
original H is retained as an input, not a selectable display layer.

[frontend](../frontend/) validates those assets and caches at most three monthly
buffers plus static H. Model−ERA5 is subtraction of the two stored operands, with
missing support preserved. Model/ERA5 share fixed SST colour populations; the
difference has its own fixed symmetric population. Static H uses sequential
metre limits and disables playback while preserving the month. Geometry, picking,
timeline and controls are reused. Historical viewing needs no Python runtime.
The optional damping API runs only on explicit submission, polls status and
loads completed static results on that same geometry. Interactive v1 results with
matching geometry remain compatible across the historical v3-to-v4 change;
geometry mismatches are rejected explicitly. No scientific-resolution change occurs.

Archived multi-experiment exporters/analysis remain reproducible but write only
to ignored archive locations, never the active viewer. Their original native
runs must first be reproduced to use them; see [retirement](historical_retirement.md).

## Reproducibility and storage

The optional native MUSCL `engine = "c"` uses the same reconstruction and RK2
driver as NumPy; compilation and its source/compiler-keyed cache live in
[core/advection_acceleration.py](../src/ssta_model/core/advection_acceleration.py),
outside the numerical kernel. NumPy remains the default. Experimental
[preview preprocessing](../src/ssta_model/data/preview.py) aggregates volumes,
forcing and supported native face transports. The bounded
[performance benchmark](../experiments/benchmark_sst_performance.py) and opt-in
preview share it; the native research runner remains independent. Its 0.5° specialization supplies the
opt-in interactive preview API; see [implementation](interactive_sst_preview.md).
See the measured
[performance review](sst_performance_and_fast_preview.md) for approximation,
coverage and export limitations. Coarse results are published only after an
explicit request, successful integration and checked monthly/display products.

Track definitions, source, tests and documentation. Scientific inputs live under
ignored `data/`; generated outputs, audits and figures under ignored `runs/`.
Preserve the entire primary bilinear-H historical run. Retired original-H native
outputs have local archived metadata/metrics/figures and tracked configurations;
the active display/export/API do not require them. Specific verified removals,
source hashes and sizes are recorded in local retirement audits. Interactive
retention remains confined to its five most recent completed runs.

Runs retain resolved configuration, original input/preprocessing hashes,
initialization identity, code revision/dirty state/source hashes, software
versions, solver settings/iterations/residuals and monthly statistics. Float64
integration is streamed to checked compressed float32 output. Numerical
conservation/convergence is separate from scientific agreement with ERA5, which
remains retrospective and not independent forecast validation.
