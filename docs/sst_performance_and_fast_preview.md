# SST performance and fast-preview feasibility

> History reset (2026-11-29): this report preserves the original experiment and
> measurements. Old default-viewer, retained-output and protection statements
> describe that earlier milestone. Generated runs are now retired; important
> evidence is [archived](archive/experiment_evidence/README.md). See the
> [Static viewer and reproduction prerequisites](experiment_reset_and_static_viewer.md).

## Executive finding

The main bottleneck is repeated MUSCL reconstruction and packed-array indexing,
not atmospheric reconstruction or the implicit diffusion solver. An optional
float64 C kernel reduced the measured February 1979 global advection time from
28.35 to 11.00 seconds; the measured complete benchmark fell from 30.64 to
13.16 seconds (2.33×). Native monthly states agree within 5.33e-15 K. The
authoritative NumPy path, equations, coefficients, CFL and viewer default remain
unchanged. C acceleration is explicit opt-in, not an automatic dependency.

A conservative-input **0.5° preview is the preferred next candidate**: its
February computation suggests a two-year preview could fit approximately one
minute. A 1° prototype is substantially faster but loses more circulation
coverage and coastal detail. Neither has been validated over two years here.
One-minute full-history global advection is **not demonstrated**, even at 1°.
No new two-year or full-history simulation was run for this performance study.

## Scope, inputs and reproducibility

Every timed case integrates only February 1979, both hemispheres, from the
observed January initialization. The forcing month is `1979-02`; its saved
endpoint is **1979-03-01**, following the existing model convention. January
is initialization, not an extra integrated month. The comparison uses the same
raw 12-PC forcing, ERA5 active domain, selected bilinear fixed H, prepared mean
circulation and original baseline-conditioned inflow. The prescribed monthly
boundary is interpolated at each RK2 stage time, including shared subintervals.

Fixed parameters: γ=16.072239642825945 W m⁻² K⁻¹, κ=1000 m² s⁻¹,
ρ=1025 kg m⁻³, cₚ=3990 J kg⁻¹ K⁻¹; MC reconstruction, SSP-RK2 and CFL=0.25.
No source dataset, scientific run or production mask was changed. Hardware is
this local Apple Silicon Mac, CPython 3.11, Apple clang 14. Measurements are
single sequential runs, not statistically repeated performance estimates.

The [bounded runner](../experiments/benchmark_sst_performance.py) uses
[profiling/preparation](../src/ssta_model/analysis/performance_inputs.py),
[benchmark calculations](../src/ssta_model/analysis/performance.py) and
[coarse preprocessing](../src/ssta_model/data/preview.py). Reproduce into a new
ignored directory (existing completed measurements are protected):

```sh
.venv/bin/python experiments/benchmark_sst_performance.py --root runs/new_perf --prepare --engine numpy
.venv/bin/python experiments/benchmark_sst_performance.py --root runs/new_perf --engine c
.venv/bin/python experiments/benchmark_sst_performance.py --root runs/new_perf --engine c --factor 2
.venv/bin/python experiments/benchmark_sst_performance.py --root runs/new_perf --engine c --factor 4
.venv/bin/python experiments/benchmark_sst_performance.py --root runs/new_perf --engine c --days 7
.venv/bin/python experiments/benchmark_sst_performance.py --root runs/new_perf --engine c --factor 4 --days 7
```

`--prepare` itself profiles one native February integration; it does not run the
historical period. All cases reuse that deterministic prepared month. Outputs,
the original profiler, reference float64 arrays, input SHA-256 manifest,
kernel microbenchmarks and compact diagnostics are under
[sst_performance_study/](archive/experiment_evidence/runs/sst_performance_study).
Source fingerprints include both original baseline boundary files, PC maps,
regressions, H, mask and circulation; prepared cache files have separate hashes.
The original raw 3.8 GB atmospheric file was neither processed nor duplicated.

## Original profile and existing caches

The original cProfile pass took 34.47 s, including 4.57 s writing compressed
one-time input/reference caches. Its peak RSS was 883 MB. This cache-compression
cost is not a normal monthly model-output cost. Input loading/validation took
1.10 s, geometry 0.31 s and forcing reconstruction 0.0052 s across hemispheres.

| Profile component | Measured cumulative seconds | Interpretation |
|---|---:|---|
| Advection integration | 26.845 | Dominant cost; 1221 RK2 substeps across hemispheres |
| MUSCL RHS, 2442 calls | 25.488 | Slopes, face temperatures, gathers, scatter and budgets |
| MC slopes, 4884 calls | 6.163 | Subset of RHS, not additional time |
| RHS self time | 18.674 | Mostly array gathers, face construction and bincount/scatter |
| RK2 advance self time | 1.069 | Stage arrays, bounds and budget integration |
| Surface/diffusion | 1.251 | Includes first matrix/preconditioner assembly |
| CG | 0.978 | Subset of surface/diffusion |
| Static diffusion graph build | 0.217 | One-time setup |
| NetCDF array reads | 0.773 | Subset of input work |

CFL maxima are computed from cached rates, and the prescribed boundary vectors
are prepared once per month. Neither appears among the 45 largest profile
entries. Face reconstruction and array indexing occur inside the RHS and are
not separately timed by cProfile; Python call overhead is not isolated from
those operations. This is no evidence for optimizing the forcing or replacing
the diffusion solver. The complete profile is retained for independent review.

Already cached: static spherical face transports; packed core/face maps; slope
neighbour indices; divergence and absolute/inward transport rates; diffusion
graph and line topology; and a diffusion matrix plus LU line preconditioner for
each distinct timestep in a stepper. The old renderer already reuses static
geometry and keeps a bounded monthly frame cache. These should be retained.
Calendar months introduce several different durations, so a February-only
measurement understates first-factorization work over a longer run.

## Measured native optimization

A buffered NumPy candidate was rejected: north RHS rose from 0.00689 to
0.00868 s, and south from 0.01353 to 0.03241 s. It was not adopted. Numba was
not installed; no dependency was installed or silently required.

The optional [C kernel](../src/ssta_model/physics/muscl_kernel.c) fuses slope,
face reconstruction and accumulation loops, reuses per-instance slope/face
buffers and avoids large repeated advanced-index gathers. The Python
[loader](../src/ssta_model/core/advection_acceleration.py) uses an existing C
compiler with `-O2 -fno-fast-math -ffp-contract=off`. Compiler, flags, platform
and source hash identify its ignored binary cache. First compilation/loading
cost 1.588 s; the measured warm load was 0.00235 s, excluding compiler-version
lookup and Python process startup. There is no JIT dependency. A missing
compiler yields a clear error on explicit C selection; select NumPy instead.

To opt in for an existing reviewed native pilot configuration, set
`engine = "c"` in its `[advection]` table. Omission preserves `"numpy"`.
No existing configuration was switched. The standard-library ctypes call uses
contiguous float64 values and int64 topology; the same MC formula, RK2 driver,
stage-envelope checks, CFL, time completion and budget quadrature remain.
RHS work buffers are instance-local and a stepper must not be advanced
concurrently. Compiler portability beyond this Mac is not yet benchmarked.

| Speed measure | Result |
|---|---:|
| North isolated RHS, NumPy / C | 0.006858 / 0.002604 s (2.63×) |
| South isolated RHS, NumPy / C | 0.018037 / 0.005611 s (3.21×) |
| Global complete advection | 28.348 / 11.004 s (2.58×) |
| Whole one-month benchmark | 30.639 / 13.158 s (2.33×) |
| Native monthly NetCDF output | 0.067 / 0.042 s; too small/noisy to claim a kernel speedup |

NumPy and C used exactly 585 north and 636 south substeps. C versus the float64
reference: north area-weighted RMSE 7.11e-17 K, south 8.34e-17 K; maximum
differences 2.66e-15 and 5.33e-15 K. Differences are ordinary floating-point
accumulation roundoff, far below float32 monthly storage precision. Advection
relative budget residuals are below 1e-16 for monthly cases. The inherited
stage bounds passed. Controlled tests cover divergent open inflow, a missing
interior cell, periodic transport, constant fields and variable volumes.

## Preview construction and its limitations

Each coarse cell retains its original fine-cell footprint and wet/active area:
`A_c = Σ A_i`, `V_c = Σ A_i H_i`, `H_c = V_c/A_c`. Initial SST and prescribed
baseline SST use **mixed-layer-volume weighting**, preserving initial heat
content. Regression coefficients use active-area weighting and the unchanged
PCs, preserving integrated imposed surface heat input. H is in m, volumes in
m³, face transport in m³/s, surface forcing in W/m², and SSTA in K.
No missing H, SST or velocity is replaced by zero.

Coarse advection faces sum supported native **H×velocity×wet-face-length**
transports along each block edge. They do not multiply mean H by mean velocity.
A single unsupported contributing face keeps the coarse face missing. Opposing
fine transports can cancel in their coarse net: counterflow and fine tracer
covariance are unresolved, a real change in effective spatial dynamics.

Diffusion retains native wet face lengths and face H, sums their conductance
numerators and replaces fine normal distances with coarse centre distances.
Ordinary distances increase by the block factor; polar-neighbour distances use
the retained cap centre explicitly, and zonal distances use the coarse latitude's
cosine. The resulting symmetric conservative graph
uses the existing backward-Euler solver and κ. An initial unscaled graph
candidate was rejected because it would overstate effective diffusion; its
disposable trial results are retained separately and excluded from all tables.
Preliminary coarse cases were repeated only to correct normal-distance and zonal
cosine metrics; the final tables use the corrected inputs and operator.
Within-block coastal barriers can disappear when disconnected wet portions
share one coarse degree of freedom. This needs regional validation before use.

Exact ±90° rows are retained; the original active north polar cap remains one
diffusion degree of freedom. No polar advection is invented. Descending latitude
and cyclic increasing longitude are retained. Parent tropical edges are
preserved, not moved to a new latitude. Coarse centres are consequently offset
from the viewer's existing half-degree tiles. A future exporter needs explicit
footprint-overlap aggregation onto the **unchanged viewer geometry**, not a
direct array reshape or a shift of geographic coordinates.

Coarse core cells require supported active children and face support, plus an
exterior support ring. The original source ERA5 and native masks are untouched,
but coarse preview advection coverage is deliberately stricter:

| Resolution | North advected active area | South advected active area |
|---|---:|---:|
| Native | 66.13% | 83.62% |
| 0.5° | 60.32% | 79.78% |
| 1° | 53.46% | 74.41% |

Remaining active cells receive surface/diffusion only, as in the native pilot's
unsupported area. All active-area heat capacity is retained. This loss of
circulation coverage is a principal reason to prefer 0.5° over 1° despite speed.

## Timing, accuracy and coupling results

| Configuration | Resolution | Months integrated | Runtime s | Peak RSS MB | Global RMSE K |
|---|---:|---:|---:|---:|---:|
| Existing NumPy | 0.25° | 1 | 30.639 | 867.7 | 0.00e+00 |
| Optimized C | 0.25° | 1 | 13.158 | 821.6 | 7.88e-17 |
| C preview | 0.5° | 1 | 4.749 | 548.2 | 0.04020 |
| C preview | 1° | 1 | 1.900 | 521.2 | 0.06456 |
| C seven-day | 0.25° | 1 | 16.089 | 849.8 | 0.03118 |
| C preview seven-day | 1° | 1 | 2.047 | 553.0 | 0.06533 |

Seven-day rows above use the monthly reference to show combined temporal and spatial
difference; same-policy seven-day comparisons are given separately below.

Times include prepared-input reads, geometry/coarsening, forcing, integration,
comparison calculations and monthly output. They exclude Python startup,
first C compilation, initial input-cache preparation and provenance hashing.
Each case ran in a separate process; peak RSS includes Python, native cached
arrays and preparation temporaries, not just the coarse solver. A future static
coarse cache can reduce both startup and RAM, but that saving is not claimed
as measured. There was no parameter sweep or multi-year run.

| Monthly resolution | North RMSE K | South RMSE K | North/South correlation | North/South core response RMSE K |
|---|---:|---:|---|---|
| 0.25° | 0.00000 | 0.00000 | 1.00000 / 1.00000 | 0.00000 / 0.00000 |
| 0.5° | 0.05032 | 0.03216 | 0.99603 / 0.99774 | 0.05002 / 0.02846 |
| 1° | 0.07276 | 0.05876 | 0.99155 / 0.99234 | 0.06382 / 0.05368 |

Monthly comparisons aggregate the native reference to the identical coarse
footprint using volume weights, then use active-area weights for error and
spatial statistics. These are model-resolution differences, **not validation
against observed SST**. February is one test, and local errors exceed 1 K near
sharp fronts/boundaries even when broad spatial correlations exceed 0.99.
Hemisphere state means, variances, core and boundary errors, heat content,
substeps, CFL and budgets are recorded in each compact metrics file.

The 1° seven-day case compared with **native seven-day**, not the monthly
reference, gives north/south state RMSE 0.06006/0.04912 K and correlations
0.99422/0.99457. Its matched-control advection-response RMSE on coarse cores is
0.05022/0.04360 K, correlations 0.94431/0.97036. These comparisons use saved
float32 native endpoints, adding at most normal output-rounding error. Merely
reducing shared timestep does not restore spatially unresolved dynamics.

Native monthly versus seven-day C integration: diffusion rose from 1.160 to
2.185 s, while advection changed from 11.004 to 11.110 s. Substeps were
585→588 north and 636→636 south; boundary stage times were recalculated, while
monthly forcing was held fixed. Matched no-advection seven-day controls cost
another 1.866 s. February is exactly four seven-day pieces; other month lengths
have different durations. At 1°, monthly diffusion/advection were 0.036/0.156 s;
seven-day were 0.074/0.165 s, plus 0.057 s for matched controls. Short coupling
is affordable in this prototype.

The saved previous two-year results found operator-order sensitivity falling
from 0.03143 to 0.00745 K at seven days. This task did **not** rerun that study
or complete the interrupted three-day cases. Its one-month monthly/weekly
differences are coupled temporal sensitivity, not proof of convergence. Monthly
and weekly cases use their own matched controls. All recorded diffusion residuals
passed the existing tolerances, and advection stage envelopes and finite checks
passed; coarse seven-day relative budget residuals remained below 3.1e-16.



| Monthly case | Hemisphere | Mean SSTA K | Spatial variance K² |
|---|---|---:|---:|
| 0.25° | north | -0.239542 | 0.319607 |
| 0.25° | south | -0.006685 | 0.229923 |
| 0.5° | north | -0.239857 | 0.318861 |
| 0.5° | south | -0.006086 | 0.227813 |
| 1° | north | -0.240006 | 0.312145 |
| 1° | south | -0.005995 | 0.224391 |

In the North Atlantic (20–70°N, 80°W–0°), monthly 0.5°/1° RMSE is 0.05308/0.07080 K and correlation is 0.99561/0.99204. These statistics include boundary and unsupported-advection areas.

## Runtime estimates: not measured long runs

| Configuration | Estimated two years s | Estimated full record s |
|---|---:|---:|
| 0.25° monthly | 281.7 | 6997.4 |
| 0.5° monthly | 37.5 | 857.6 |
| 1° monthly | 6.6 | 125.2 |
| 0.25° seven-day | 307.6 | 7645.6 |
| 1° seven-day | 7.7 | 152.9 |

Estimates use measured February forcing+diffusion+advection per integrated month,
plus measured static setup/read and monthly writing; 23 integrations for the
24-state two-year sequence, approximately 573 for a full record. They exclude
independent control runs, observation reads, complete export, Python startup,
provenance hashing and additional month-specific factorization. Actual CFL,
month length, solver convergence, caches and memory pressure can change cost.
They are **feasibility estimates, not promised end-to-end execution times**.
The 0.5° two-year goal appears plausible; 1° has more margin. Neither native
advection nor the tested full-history previews have demonstrated a one-minute
end-to-end run. No 2° case was needed to assess the two-year target.

## Monthly output, export and cache isolation

Benchmarks save January initialization, a single February endpoint, matched
control, static H/area/core and compact diagnostics. No RK stages, daily states
or substeps are written. The production monthly-only convention is retained.

| Resolution | Measured two-hemisphere NetCDF MB | SST-only 24 states MB | SST-only 574 states MB |
|---|---:|---:|---:|
| 0.25° | 23.524 | 77.69 | 1858.11 |
| 0.5° | 5.929 | 19.49 | 466.18 |
| 1° | 1.517 | 4.91 | 117.37 |

NetCDF measurements include two endpoint layers, initialization and static arrays;
SST-only estimates are dense float32, without compression or container overhead.

Using the existing display aggregation on native seven-day February states took
0.0368 s total across hemispheres; writing three diagnostic layer-major arrays
took 0.0040 s (6.221 MB dense). This measures aggregation/binary IO, not a full
v4 export with observation reads, manifest validation and percentile samples.
The existing B manifest has 128762 tiles: two model/ERA5 float32
layers need 1.030 MB/frame, or 24.72 MB/24 states,
plus shared geometry and H. A response layer adds one more float32 array.
Keeping the same display grid means coarsening the solver does not automatically
reduce display-file size. Reuse the existing static geometry rather than copying
it per parameter choice.

Canonical JSON hashing is tested for ordering and parameter isolation. A real
result identity must include γ, κ, enabled physics/advection, CFL, coupling order
and interval, period and endpoint convention, native/coarse footprint and
mask/topology, H/forcing/PC/boundary/circulation hashes, code and solver versions,
engine/compiler and output schema. The benchmark binds physical configuration,
source/cache SHA-256 hashes and Python/C code fingerprints. It does not implement
a result-serving cache. It refuses existing completed benchmark directories and
checks source/cache hashes before computation. Static caching can omit γ when
it truly only changes the damping diagonal; matrix caches must include γ, κ,
dt, volumes and graph identity. Parameter changes must never reuse unrelated
simulation results. No experimental cache is enabled in the existing API.

## Storage review and interrupted work

**Zero files deleted; zero storage recovered.** A cleanup manifest records that
decision. The prior inventory's 9.482 MB exact duplicates require reference
repair before deleting paths; conditional browser profiles/dependencies total
250.913 MB, but screenshots and measurement evidence must remain. These small
savings did not justify risking provenance or spending the benchmark budget
on unrelated cleanup. All observational, partner, processed-H, circulation,
baseline, active viewer and validated MUSCL data remain protected.

Seven-day A/B/C are complete. Three-day A is complete; three-day B/C were stopped
with `KeyboardInterrupt` and remain failed/partial. Their completed monthly
states may support explicitly partial diagnostics. They are **not validated
complete experiments or restart checkpoints**: float32 output is not an exact
float64 continuation, and no resumption is claimed. No partial files were
removed or automatically restarted. The saved monthly pilot and viewer selector
from the interrupted task are preserved; the earlier
[review](archive/investigations/global_advection_visualisation_and_timestep_review.md) now states these
completion limits explicitly.

## Recommended workflow and next milestone

Retain native 0.25° NumPy as the authoritative default; offer validated explicit
C acceleration for research runs. Develop a separately labelled **0.5° preview,
seven-day coupling** next. Only the monthly 0.5° cost is measured here; its
seven-day recommendation needs a matched short validation before adoption.
Use 1° seven-day for rapid qualitative exploration when its coverage/front errors
are acceptable, with the coverage mask displayed. Neither is a silent research
replacement. A longer native experiment should wait for completion of the
previous time-convergence review, not be launched from this performance result.

Reuse the existing API's one-active-run status and unique output directory,
validated configuration, monthly export and viewer experiment selection.
Prepare fixed geometry/forcing-coefficient/transport caches once, keyed by
source and grid identities; rebuild parameter-dependent matrices as needed.
Write monthly states, validate completion and atomically publish the selectable
manifest only after a successful run. Explicitly label resolution, physics,
period, matched control and preview limitations. Preserve the baseline default.
Disposable interactive results can follow the existing explicit retention
policy; research outputs require separate user-approved cleanup.

The next milestone is a short independent 0.5° seven-day validation across a
front/coast and another season, then a footprint-aware v4 exporter and small
opt-in preview configuration. No new job platform, automatic scientific-data
deletion, viewer redesign or full-history calculation is needed first.

## Verification

Focused tests cover accelerated native equivalence, reproducibility, variable
volumes, periodic and open boundaries, constant-temperature preservation, coarse
heat/forcing conservation, missing currents, coordinate orientation, polar rows,
conservative symmetric diffusion and parameter/cache isolation. Existing solver,
API, viewer-selection and coupling tests remain intact. All native and coarse
benchmark active cells remained finite and passed the original stability/budget
checks. Diffusion budget residuals remained below 2.36e-8 W/m², within
the unchanged 1e-6 W/m² limit. Final commands and results follow.


Final checks: `pytest -q` **172 passed** (one existing Starlette/httpx
deprecation warning); `ruff check .` and `ruff format --check .` passed.
Frontend `npm test` **36 passed**; `npm run build` passed with the existing
large Cesium bundle warning. No dependency upgrades were made.
