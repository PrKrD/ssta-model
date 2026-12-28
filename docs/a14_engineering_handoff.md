# A14 · Scientific acceptance contract for the independent engineering review

29 December 2026 · **Ready for E01, not approval to change the model.**
[Mathematical specification](a14_model_specification.md) · [Evidence and cases](a14_scientific_synthesis.md) · [Index](a14_index.json).

The protected quantity is a fixed late-winter layer potential-temperature
anomaly T (K, warm positive), not global SST. Aim for faster or more reliable
execution of the **same experiment**. Reorganization, vectorization, storage,
checkpoint and interface choices are open for review. No silent change to
precision, scientific defaults, time interpolation, geometry, masks, support,
solver, statistics or destination of heat. A scientifically different result
requires a separately authorized experiment, not an engineering tolerance.

## Freeze before comparison

Use the A14 completion receipt for publication identity; the inspected production
tree is A13 a5f8800f325dcfa92c7d06794481341ce3f4a556. That is not the source
revision of all executions. Resolve each historical ledger, config and input
fingerprint first. Keep an independent unoptimized comparison route and hold
back acceptance cases. Prefer direct inspection by a second independent fixer,
otherwise an independent reviewer coordinating with local Codex. The author of
a change should not be its only verifier.

- [ ] **Manifest:** case, parent/control, source commit and dirty status, code,
  native kernel/build flags, environment, dependencies and versions; original
  paths and exact relocation mappings, SHA-256, sizes, axis order, longitude
  seam, units, timestamps, quality flags and provisional months. Bind raw to
  processed to run to output; distinguish input, cache and publication seals.
- [ ] **Geometry:** native 0.25° centre mask ±20° inclusive, cyclic longitude,
  bilateral clipped edges, original H, area and AH, parent mapping to 141×720
  per hemisphere, projected diffusion, cap, coast, open/core/fringe, east/south
  fluxes, native apertures and E3 hashes. Keep 6371229 m area and 6371000 m
  face radii. Unknown ocean ≠ land ≠ wet zero flow. No added ice exclusion.
- [ ] **Forcing:** original pressure basis, standardized signed scores and
  paired turbulent/stress maps per hemisphere, 574-month reference, slope-only
  application; annual12 versus Annual24 explicit. Fixed annual SST gradient,
  wind support, CNES/E3 mean and prescribed donor coverage. Positive downward
  turbulent flux and positive effective heating in W/m². γ = 16.072239642825945
  W m⁻² K⁻¹, κ = 1000 m²/s, ρ = 1025 kg/m³, cₚ = 3990 J/(kg K).
  The intended V05 γ = 16 W m⁻² K⁻¹ must never replace a benchmark.
- [ ] **Clock:** true calendar seconds, forcing month, initial boundary,
  completed endpoint, stage offsets, control endpoints, observation label,
  proxy or interval mean, time bounds, fit periods and centring. Record actual
  accepted step count, convergence, CFL, restart state and all partial ledgers.
- [ ] **Outputs:** float64 scientific fields with inactive NaNs, signed
  increments K, mean tendencies K/day, physical fluxes, volume m³, heat J,
  half-square K² m³, step and cumulative residuals, support denominators,
  quality flags and unclipped extrema. Publish display aggregation separately.

## Cases, not interchangeable fixtures

| Case | Preserve | Required use |
|---|---|---|
| [V02 failure](v02_fixed_layer_baseline.md) → [V02-R](../configs/v02r_fixed_layer_baseline.toml) | Zero Feb 1979, 60 intervals, original 12-mode, matched continuous control | Reproduce documented rejection vs fresh half-day recovery; no splicing. |
| [B0/control and B1](../configs/v04b_prescribed_subsurface.toml) | Zero Feb 2008 through Jan 2013, Annual24, control boundaries, zero vs mapped donor | Historical identity, cold/developed Feb 2008/09, full and control, donor signs. |
| [D pair](../configs/v04d_unreconstructed_atmospheric_forcing.toml) | Realized forcing, same B1 source for D1 | Forcing selector and covariance, not default or upper bound. |
| [L pair](../configs/v04l_long_historical_reference.toml) | 479 intervals, 480 boundaries from Feb 1979; Jan 1979 placeholder only | Compact endpoint, clock and continuity checks, not a requirement to regenerate archived history. |
| [A02b](a02b_muscl_connectivity_correction.md) / [A02c](a02c_connectivity_trajectory_sensitivity.md) | Historical core-only-v1 vs prospective wet-pairs-v2 | Separate baselines, never use their observed difference as optimization tolerance. |
| [O02](o02_statistical_evaluation.md), [Q](v04q3_ecco_comparative_diagnosis.md), [A12](a12_low_frequency.md) | Overlap volume mapping then area statistics, missing bands and phase conventions | Regression of interpretation as well as arrays. |

Historical playback selects the **executed** version even when current source
defaults differ. Keep [A01b](a01b_case_selection_cache_correction.md) protections
for both versions. Never substitute a control, recent file, other hemisphere
or shortened record. Require precise case membership, coordinates, mask,
calendar, phase, forcing, operator and dependency hashes. Build privately,
verify expected members and checksums, write completion last, publish atomically.
Reject stale, interrupted, extra, missing or inconsistent entries. Preserve
conflicts. Negative tests must mutate each dependency, including a changed
helper, sign, wet map, clock and build; test portable path resolution without
a sibling checkout. A moved path is not a changed scientific identity if its
approved mapping and actual bytes both agree.

## Proposed equivalence matrix

These are future checks, not A14 executions. Exact means equality of declared
identity and discrete choices. Roundoff means independently justified scaling
with machine precision and operation count, not a generic decimal tolerance.
Existing limits apply only to their original metric, normalization and scope.
E02 must preregister missing bounds and independent comparators **before**
measuring candidate differences; a temporal accuracy gate is not permission
for that much backend drift.

| Check and source finding | Class | Pass evidence / failure condition |
|---|---|---|
| E1 · selectors, sign and forcing (F04/05/11/16/19) | Exact + roundoff | Hash originals; flip corresponding EOF, score and response together, require unchanged reconstructed fields. An unpaired flip must fail identity. Check Pa/hPa, τ orientation, both hemispheres, leap days, 00/06 UTC month joins. |
| E2 · units and exchange (F17/20) | Analytic + roundoff | Uniform no-loss column: 100 W/m² for 29 days at 100 m gives 100×29×86400/(1025×3990×100) ≈ .613 K; double H halves response. Reverse flux reverses sign. Pure damping CN factor (1−rδ/2)/(1+rδ/2), r=γ/(ρcₚH). Constant tracer with same inflow and base survives arbitrary balanced divergence. Zero base instead gives −B↑T/V. Verify outgoing heat even when concentration cancels. |
| E3 · coastal transport (F10/15) | Exact geometry + roundoff | Perturb across a closed face: no v2 response across wall. Keep wet cancelling and zero-flow eligibility; invalid geometry must fail. Preserve historical exposure fixture, coast, seam, limiter extrema and SSP stage bounds. Compare NumPy/C traces, RHS and steps using [A02b bounds](a02b_muscl_connectivity_correction.md). |
| E4 · space versus time (F08/18) | Tolerance study | Reuse [ring and wet tests](a04a_numerical_attenuation.md); compare amplitude, phase, limiter counts and signed work at fixed footprint under independent refinements. Test smooth polar quadratic, integrated cap flux versus refinement and first-two-row exclusion; assess both radii. Local 25/12 example is not an integrated limit. New acceptance envelopes: E02. |
| E5 · conservation and stability (F17/20) | Original scoped gates | Half-day CN/ABA, CG rtol 1e−14, absolute-face CFL ≤.25. [V02-R](v02r_fixed_layer_baseline.md) physical residual ≤1e−6 W/m², physical relative, stage and advection relative ≤1e−10, integrated monthly relative ≤1e−8 with original scales. All active finite, cap shared, inactive NaN, no clipping. |
| E6 · accuracy and work (F08/20) | Historical + roundoff | V02-R half vs quarter day **every** original scope/common date: RMS ≤.005 K, area p99 ≤.01 K, maximum ≤.05 K. Preserve one-day Gulf Stream failure .01131908 K p99. Separately close cell/volume, external flux, upward source, downward export, split mismatch, CN midpoint loss, MC, RK remainder, cap, boundary and regional cut work. Test midpoint zero, upwind nonpositive internal residual. |
| E7 · restart/replay (F01/10/11/12) | Historical fidelity | Check uninterrupted vs resumed at month boundary, leap transition and supported intra-month cuts. Persist state, control bracket, solver schedule, time index, partial diagnostics and random state if ever applicable. No repeated energy, missed stage or viewer-driven step. Exact metadata, deterministic bytes where promised; otherwise E02 backend bounds. |
| E8 · analysis (F02/03/06/07/09/13/14/15) | Deterministic then statistical | Constant overlap, volume integral, seasonal labels, identical mask and denominator, V=R+D, Parseval, grouped covariance and paired +10 K ECCO invariance. Reproduce [A03](a03_spatial_temporal_variability.md) 1e−10 K² identity tests, [A10](a10_ecco_pairing.md) 1e−10 scaled guard only as defined there. Future distribution tests require independent replication and prespecified equivalence margins, never replace deterministic parity by a nonsignificant difference. |
| E9 · resource claim | Performance | Freeze hardware, OS, compiler, threads, precision, workload and observer/output cadence. Repeat paired cold/warm runs; report spread, wall and CPU time per simulated month, peak RSS, I/O, storage, startup and restart. Include failed cases. E02 sets meaningful thresholds; speed never waives science. |

For budgets check ΣF = B↑−B↓ in m³/s, interior antisymmetry, source energy
ΣA Q Δt exactly once and signed external anomaly transport. Compare both
absolute and scaled residuals against gross work; retain gross sides when net
is tiny. Verify conservation **and** the actual ΔΣVT²/2 separately. A backend
that preserves heat but silently increases smoothing fails.

## Evidence and scope of independent review

E01 should inspect documentation architecture and context cost: propose a
short current-authority record, indexed decisions by experiment and stable
links to immutable versions, seals, amendments and retirement registries.
Do not collapse historical documents or rewrite hash chains. Use
[retention rules](scientific_data_retention_policy.md); report compact-only,
relocated and reproducible states separately. No blanket missing-file exception.

E02 profiles and freezes comparisons; E03 consolidation, E04 optimization and
E05 storage/restart/headless/display work depend on E01 findings. E06 independently
reviews diffs, verifies held cases, unresolved deviations, benchmark distributions
and provenance before acceptance. No architecture chosen here. No engineering
stage, restoration or generator was initiated.
