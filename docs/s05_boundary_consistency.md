# S05 — Historical advection boundary consistency

**Stopped at the numerical gate. No five-year S05 integrations were run.**
The corrected sources reproduce S03 exactly, but three-day coupling fails the
predeclared local interpretation criteria. One day is also insufficient for
some blended cases. Two half-day solves hit the existing absolute diffusion
budget guard. Changing policy while comparing with the saved three-day S02/S04
experiments would confound timestep and boundary effects. No tolerance was
relaxed, failed trajectory accepted, reference rerun, or experiment matrix expanded.

The independent catalogue work is complete: Cesium exposes Static, the four-case
Paint Drops collection and Baseline SST. S02–S04 viewer registrations are retired;
all sealed scientific and display products remain intact and protected.

## Definition and source verification

Only the artificial inflow tracer in the historical advection source changes.
For each nonzero open face, use the average of the historical anomalies in its
two adjacent computational cells, exactly as in the saved S03 counterfactual.
The original ERA5 anomaly definition, volume mapping, grid, support, mean face
transports, MUSCL–MC reconstruction, gradient-form divergence correction,
outflow and paired lambda are unchanged. Prognostic inflow continues to use
the original interpolated matched-control temperatures.

The intended matrix in [configuration](../configs/s05_boundary_consistency.toml)
is A: alpha=1 versus S02-A, B: alpha=0.25 versus S04-B, and C: alpha=0.50 versus
S04-C, with the frozen baseline as alpha=0. Full prognostic obduction is retained.
The formulation is `(1-alpha)*A(Theta_m) + alpha*A_o_corrected`; it is empirical
and does not preserve the full original paired single-tracer temperature identity.
The source enters the existing implicit step as `rho*cp*H*alpha*A_o_corrected`.

All baseline scientific parameters, H, atmospheric/Ekman forcing, initialization,
solver tolerances, reconstruction, CFL policy and original prognostic boundary
treatment are retained. Historical sources are constant over their actual
calendar forcing months. No smoothing, demeaning, clipping or fitting is applied.

Before any bounded integration, all original products and S03 provenance were
verified and the 60 monthly corrected sources reconstructed independently.

| Check | North | South |
|---|---:|---:|
| Supported computational cells | 23,399 | 49,898 |
| Nonzero artificial open faces | 2,356 | 2,544 |
| Missing open-face months | 0 | 0 |
| Missing corrected source cells | 0 | 0 |
| Maximum difference from saved S03 source (K/s) | 0 | 0 |
| Maximum historical-tracer paired identity residual | 2.43e-15 | 8.30e-16 |

All sources are float64 K/s, with the exact original native indices, coordinates,
masks, H, cell areas, monthly labels and interval-end timestamps. Internal and
outflow face traces are bitwise unchanged at fixed historical core tracer.
The correction equals the change in direct open-inflow contributions. Physical
volumes, fluxes, divergence, CFL rates and paired exchange remain exactly unchanged.
The paired identity check applies to the historical tracer and its matching
instantaneous obduction, not to the empirically blended model equation.

## Corrected-source diagnostics

Equal-month, area-weighted supported-domain statistics, excluding initialization:

| Region | Original mean | Corrected mean | Original pooled RMS | Corrected pooled RMS |
|---|---:|---:|---:|---:|
| Global | 0.00043367 | 0.00000891 | 0.031417 | 0.027530 |
| North | 0.00101529 | -0.00000119 | 0.031910 | 0.022076 |
| South | 0.00015418 | 0.00001376 | 0.031178 | 0.029798 |
| North Atlantic | 0.00109735 | -0.00009583 | 0.042279 | 0.030335 |
| North Pacific | 0.00064050 | 0.00000407 | 0.022130 | 0.014914 |
| South Atlantic | 0.00033512 | 0.00025515 | 0.032061 | 0.029717 |
| Southern Indian | 0.00027364 | -0.00001211 | 0.041321 | 0.040394 |

All tendency units above are K/day. Pooled RMS is distinct from the area mean
of local temporal RMS/std. Both are retained in the outputs, with pooled std,
min/max, direct inflow, calendar-integrated signed/absolute contributions,
all-month and hemisphere-specific winter statistics, original interior mask,
and boundary-influenced scopes. Source change above 1e-18 K/s affects 3.1903%
of supported area-time (4.8170% north, 2.4086% south); the reconstruction-safe
interior source is unchanged. This does not imply that evolved interior states
are independent of boundaries.

North source extrema fall from [-1.69696,+3.39967] to [-1.12813,+1.24996] K/day.
South extrema change from [-0.98140,+1.39597] to [-0.98140,+0.89680] K/day.
The correction is geographically concentrated and disproportionately changes
northern source strength. A nearly zero global mean does not remove strong
local persistent sources.

At the principal cell, 36.125°N, 73.375°W:

| Quantity | Original | Corrected |
|---|---:|---:|
| Temporal mean (K/day) | 1.107691 | 0.351540 |
| May 1983 tendency (K/day) | 3.120319 | 1.152175 |
| Calendar-integrated signed source (K) | 2015.99298 | 640.14251 |
| Calendar-integrated absolute source (K) | 2276.10214 | 697.60405 |

The mean reduction is 68.3%; substantial positive accumulation remains. These
are exact prescribed-source integrals before balancing damping, diffusion and
transport, not predicted temperature changes. Every S03 representative cell and
its selected neighbourhood is retained in the source-location CSV.

## Numerical acceptance and bounded matrix

Criteria were fixed in the tracked configuration before running preflight:
area-weighted RMS <=0.005 K, p99 absolute difference <=0.01 K, and maximum
absolute local difference <=0.05 K. Three-day versus half-day matched boundary
effects must also differ by <=10% of the maximum half-day correction signal,
with a 0.05 K signal floor. These are reporting/interpretation tolerances,
not physical parameters. They address global differences of order 0.01 K and
local differences of order 0.05 K; they must not be inferred from budget closure.

For each alpha and hemisphere, compare 3, 1 and 0.5 day maximum coupling over
February–March 1979 and April–May 1983. Each comparison starts from the identical
saved original-source matched reference state immediately before its window.
The 1983 windows are warm-start perturbation tests, not corrected five-year
trajectories. Original three-day intervals are reused from saved experiments.
Both original and corrected sources are checked at the refined policies.

Assess both integrated states in each window, rather than only the final one.
Scopes include full active domain, supported transport, reconstruction-safe
interior, boundary-influenced cells and the area-weighted top decile of initial
supported temperature gradients. The strict S01/S04 gradient stencil excludes
reduced polar caps; no one-sided derivative or filled front is introduced.
Every representative cell's maximum difference is saved separately.

58 bounded two-month trajectories completed; two were rejected by the unchanged
diffusion guard. The seven completed trajectories preceding that failure were
hash-recorded and reused, never rerun. Two failed setup attempts are documented:
source-statistic weight broadcasting (no source fields written) and the frontal
diagnostic's initial polar-cap handling (no integration performed). Original
definitions and subsequent checkpoint/resumption evidence are retained.

Largest corrected differences across hemispheres/windows (K):

| Case | 3–1 day RMS | 3–1 day p99 | 3–1 day local max | 1–0.5 day local max | 3–0.5 day local max |
|---|---:|---:|---:|---:|---:|
| A, alpha=1 | 0.006021 | 0.025582 | 0.281913 | 0.044453* | 0.200702* |
| B, alpha=0.25 | 0.007387 | 0.032376 | 0.227393 | 0.055394 | 0.280061 |
| C, alpha=0.50 | 0.015296 | 0.066019 | 0.430132 | 0.123107 | 0.511318 |

Each column is its own maximum, potentially at different places/times.
*A's north April–May half-day result is unavailable, not zero. In that window,
corrected/original half-day solves failed the existing absolute diffusion budget
guard: 1.31e-6/1.40e-6 W/m² versus the 1e-6 W/m² limit. Relative residuals were
9.92e-13/9.64e-13. The CG norm stopping criterion and physical maximum-cell
budget guard are distinct; passing the former does not guarantee the latter.
Large original-source warm-start temperatures are a plausible sensitivity, but
the exact failing cell/substep was not saved and no stronger attribution is made.
No solver guard, tolerance or physics was changed to force acceptance.

Interior maximum 3–1 day discrepancies reach 0.161178, 0.197743 and 0.430132 K
for A/B/C. The issue is not confined to direct open-boundary cells. Only 23 of
55 available matched-effect signal-separation checks pass. The maximum accepted
monthly heat residual is 7.23e-12, and independent prescribed-energy relative
error is 1.92e-16; rejected solves are excluded from these accepted-budget numbers
and explicitly reported as failures. Good global energy closure establishes
neither local accuracy nor physical credibility.

S04's original **0.664456 K** endpoint discrepancy remains unchanged in its
execution evidence. This S05 study includes both intermediate and final states,
so its original-source early-window maximum can exceed that endpoint-only value.

Three-day principal comparisons are rejected. One-day refinement reduces errors
but does not pass the local criterion for B/C, and A lacks a valid complete
half-day comparison. Half-day is a candidate reference, not an established
converged policy. Quarter-day tests or solver-policy work would be a separate
numerical investigation; no automatic expansion or matched five-year reruns occur.

## Bounded scientific response — not five-year performance

The following three-day, two-month comparisons are diagnostic only because the
numerical gate failed. The 1983 samples begin from different original-source
reference trajectories for A/B/C. They cannot be pooled into five-year skill or
treated as corrected trajectories since initialization.

Global ERA5 RMSE (K), original -> corrected:

| Window | A | B | C |
|---|---|---|---|
| February–March 1979 | 0.60659 -> 0.57656 | 0.46317 -> 0.45915 | 0.49337 -> 0.48448 |
| April–May 1983 warm start | 1.20799 -> 1.11557 | 0.74678 -> 0.73715 | 0.80215 -> 0.77956 |

April–May 1983 regional RMSE (K), original -> corrected:

| Basin | A | B | C |
|---|---|---|---|
| North Atlantic | 1.92403 -> 1.59538 | 0.92682 -> 0.89737 | 1.02172 -> 0.94987 |
| North Pacific | 1.01809 -> 0.98144 | 0.85981 -> 0.85310 | 0.89530 -> 0.88050 |
| South Atlantic | 1.11786 -> 1.04219 | 0.63377 -> 0.62542 | 0.71074 -> 0.69172 |
| Southern Indian | 1.33969 -> 1.31129 | 0.57197 -> 0.56793 | 0.66418 -> 0.65572 |

All four basins also show smaller bounded three-day RMSE in the early window.
Full-precision tables retain bias, correlation, pooled variance, local temporal
variance/std, amplitude ratio and difference from baseline/matched original,
using identical finite support and the original S02 viewer-footprint estimator.
Missing hemispheric half-day solves produce unavailable comparison rows, not
silently restricted global averages. Two-sample variability estimates have very
limited meaning and are not used to select a configuration.

The principal cell starts the 1983 A window at 31.62493 K. Correcting the source
for April–May yields 16.19682 K in May at three days, versus the saved original
42.04827 K. This remains excessive, and it is not the outcome of a corrected
five-year A run. Corrected B/C May values are 0.93717/1.15761 K at three days,
but 1.11052/1.59533 K at half day. These local timestep effects are material.
Residual positive historical sources and reduced/absent prognostic horizontal
feedback are plausible contributors; the bounded comparisons do not uniquely
attribute the remaining imbalance. No new exact local integrated process budgets
are claimed, and no full S05 extrema, tails, seasonal or five-year trajectory
statistics are invented. Those requested products are gated and unavailable.

## Products, preservation and reproduction

Independent outputs: `runs/scientific_analysis/s05_boundary_consistency/`:

- `north_sources.nc`, `south_sources.nc`: complete float64 corrected/original
  tendencies, direct inflow, temporal and calendar-integrated source diagnostics.
- `source_statistics.csv`, `source_locations.csv`, `source_provenance.json`.
- `preflight_02/`: accepted bounded states, actual integrated heat budgets,
  explicit failure records, execution definitions and resumption fingerprints.
- `convergence_statistics.csv`, `convergence_locations.csv`, `preflight.json`.
- `diagnostics/`: pooled source statistics, bounded matched comparisons,
  unavailable-case records, four PNG/PDF figure sets and provenance.
- Preservation inventory, recovery checkpoint and final independent manifest.

The four figure sets show original/corrected source mean and RMS, correction
support, representative source/cumulative time series and local convergence.
No five-year temperature/gradient/tail figures, S05 viewer frames, tendency or
precision buffers, viewer manifests or Cesium registrations were generated.
The scientific-analysis namespace is outside interactive UUID clearing/retention.
There are no purported completed S05 five-year packages.

From original verified inputs and no S05 output, reproduction is:

```sh
OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 .venv/bin/python experiments/run_s05_boundary_consistency.py sources
OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 .venv/bin/python experiments/run_s05_boundary_consistency.py preflight
# Inspect all failures and local criteria before considering any full integration.
OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 .venv/bin/python experiments/analyse_s05_boundary_consistency.py
```

Existing evidence is refused rather than overwritten. The explicit
`resume-preflight` action requires a verified recovery checkpoint and retains
failed cases; it never reruns completed intervals or relaxes tolerances.
The original complete source preparation's code snapshot, preflight snapshots,
failed definitions and current reporting/verification code fingerprints coexist.
Original S01–S04 execution/publication hashes are never rewritten. Current S05
source/registry changes naturally differ from historical code snapshots; that
does not change or invalidate their unchanged product hashes. The earlier S04
display-module fingerprint discrepancy remains documented in the S04 report.

Read-only verification and tests:

```sh
.venv/bin/python experiments/run_s05_boundary_consistency.py verify
.venv/bin/python experiments/analyse_s04_blended_advection.py --verify
.venv/bin/python -m pytest -q
.venv/bin/ruff check .
.venv/bin/ruff format --check .
cd frontend
npm test
npm run build
```

The preservation inventory covers **3,058** original files across the protected
baseline, all Paint Drops cases and complete S01–S04 packages/analyses. They are
verified before and after S05. Catalogue presentation uses visible registrations
only; scientific inventories continue to include the archived registrations with
the same safe-path and hash checks. Clearing/retention remain confined to the
existing disposable interactive namespace. No files were removed from sealed
packages. Focused tests include source substitution, unchanged internal/outflow
traces/geometry, missing-data refusal, weighting, energy, calendar, original
prognostic boundaries, omitted-source behaviour, polar-cap handling and archived
package survival through restart, clearing and pruning, including tamper detection.

Actual browser checks confirm all four Paint Drops cases load, Static loads,
Baseline SST plays to state 61, ordinary preview controls remain available,
retired routes are unavailable, and no S05 registration exists. Expected 404s
from deliberately probing retired routes are not failed loads of retained entries.
The API is restarted and the simplified catalogue rechecked. No actual user
preview was deleted during verification; clearing is tested on disposable fixtures.

Final checks pass: **314 Python tests**, **74 frontend tests**, Ruff lint and
formatting (183 files), production TypeScript/Vite build, and read-only S05/S04
verification. The existing Starlette/httpx deprecation and Cesium bundle-size
advisories are non-failing. Passing software/integrity checks do not change the
explicitly rejected scientific numerical gate.

## Decision

Boundary consistency removes a demonstrable local source artefact and improves
the bounded retrospective comparisons. It leaves substantial local accumulation,
and the numerical gate prevents a defensible five-year boundary-only conclusion.
No result justifies replacing the frozen prognostic baseline. Retain it and close
the current historical-advection sequence rather than automatically expanding it.
If further work is approved, first resolve local solver/convergence robustness
and establish a timestep policy with matched original-source controls. Separate
physical investigation should address the historical surface-SST versus fixed-H
temperature mismatch and original forcing deficiencies. No forcing recalibration,
new physics, longer integration or new research branch was begun.

ERA5 remains both input and target. These empirical retrospective diagnostics
provide no independent forecast skill or robust decadal/interdecadal inference.
