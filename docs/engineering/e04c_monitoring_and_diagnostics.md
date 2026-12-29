# E04c · One face reconstruction per stage

29 December 2026 · **Outcome A** for the maintained monthly pair. [Results](e04c_results.json)
include both timing blocks, operation counts, profiles, microbenchmarks,
manifest pins, physical checks and projections. This is not a new climate run.

## Reference and scope

Before edits, authenticated [E04b](e04b_execution_identity_efficiency.md)
`ee21e6a9124e3e4fc078276d280508b7422b606e`, clean main and remote,
push [52514265769](https://github.com/PrKrD/ssta-model/actions/runs/52514265769),
4,876 local entries and completion SHA-256
`d65e6fd629309f7fc23b1fb9cdbf4d56c6f1d5f84c618112cedd3a27d8177697`.
Froze plan, [E1–E11](e02b_equivalence.json), executable Git archive, inputs
and builds separately. The candidate measurement tree was
`94366b2b0c7d84213bcbd517176d9a85b2a57405`; subsequent lint-only test
initialization and documentation do not change measured package bytes.
Distinct processes from outside both roots checked imported paths and Git blobs.
Same verified C binary (Apple clang 14, -O2, no fast math or contraction).

Only [E03d](e03d_representative_scale_qualification.md): January bracket,
original Annual24, 1 February–1 April 2008 exclusive, both 141 × 720 grids,
same active support, V01-G sites, fixed late-winter H and potential-temperature
anomalies. γ 16.072239642825945 W m⁻² K⁻¹, κ 1000 m²/s, ρ 1025 kg/m³,
cp 3990 J kg⁻¹ K⁻¹. Eight primary transactions; February B0 quarter-day
refinement against the **same half-day control endpoints**, not a new donor.
No extension, calibration or reduced monitoring.

## Computation and ownership

| Clock and calls across ten products | Inputs → work → use |
|---|---|
| Month, grid and phase | Verify forcing, paired graph, masks, solver and matched brackets; load prior accepted state. Resolve geographic sites and high mode per runner. |
| 712 coupling pieces | [C2](../../src/ssta_model/core/higher_order_coupling.py): B only for thermal control, A/2 → B → A/2 for B0, real-calendar 0.5 d (fine 0.25 d). No transport or replacement for control. |
| 944 A calls, 4,272 CFL subdivisions | Pack active core, limit by absolute face rate (0.25), split interval exactly. Interpolate control face averages at start and end of **each** subdivision. Check incoming extrema in time order, both Euler stages and RK average. |
| 8,544 RHS | Current tracer + wet-pairs-v2 signed donor graph + boundary → MC slopes and faces → advective rate from face minus local tracer. Preserve native vs NumPy accumulation order. Outward positive; separate signed divergence correction. |
| Each RHS and A return | Gross upward/downward and export/import sums; signed flux incidence and divergence per cell; SSP-RK2 half weights, cancellation bound and reconstructed increment vs actual change. These ledgers are not interchangeable with the tendency. |
| 712 B solves | Fixed forcing + Ekman, CN damping, symmetric diffusion, paired replacement with zero incoming anomaly for B0. CG rtol 1e-14, atol 0, max 500; 4,087 iterations, six factorizations, 706 reused systems uninterrupted. |
| Each B return | Actual-system sparse residual and weighted percentiles, independent physical face residual, polar projection, midpoint work and cell increments. Four exchange evaluations per B: old RHS, solved midpoint, reconstructed increment and coupling ledger. |
| 1,656 A/B returns | [Stage monitor](../../src/ssta_model/monthly_diagnostics.py): reduced-cap mass norm and mode, four-neighbour contrast, strict spherical gradient, active extrema. Record local samples and clocks even when split states are not physical endpoints. |
| Month end | Area/regional and volume statistics, signed heat, centroid, closure, tendencies, solver and stage records. Save endpoints except February B0 completed states (352 including starts). Check independent ledgers, boundary import, quadratic allocation and refinement before acceptance. |

### What changed

[NumPy](../../src/ssta_model/physics/masked_advection.py) previously reconstructed
once for advancement and once for **each** observer. It now applies the same
tendency to one local trace. Native already reconstructed once. Both observers
consume the exact current trace synchronously; the next RHS overwrites native
scratch. No grid-wide last-trace cache, borrowed arrays in receipts, cross-stage
reuse or concurrent use of one runner. [Cell accounting](../../src/ssta_model/monthly.py)
uses the four signed partitions already formed for scalar sums, without changing
binning or summation. The stage monitor builds contrast support and area weights
six times instead of 1,656, selects contrast and active temperature once per
sample, and still recomputes finite gradient support. No change to native code.

Real NumPy reconstructions **25,632 → 8,544** (51,264 → 17,088 vector MC
evaluations); native **8,544 → 8,544** kernel calls. Portable: 960 RHS per
backend, NumPy 2,880 → 960, native 960 both. No duplicate integration RHS.
Retained 34,176 observer cell bins, 42,720 observer global sums, 3,312
stage weighted means, 712 residual sorts, 5,749 profiled CSR vector products
(including setup), ten audits, two refinement reports, 120 monthly JSON and
22 dataset writes including initialization. Reduction and copy counts are
derived from measured call counts and fixed bodies, not all NumPy internals.

The gross ledgers no longer independently reconstruct faces. That was a
repeat of the same function, not an independent stencil oracle. Retain
[direct replay](../../tests/test_e04c.py), [native order and connectivity checks](../../src/ssta_model/analysis/dry_face.py),
independent matched-control import, cell delta, signed budgets and
[post-write audit](../../src/ssta_model/monthly_audit.py). In particular,
CG's internal residual cannot replace b−Bx or physical flux differences.
Expansion and re-reduction at a polar cap need not return identical bits.
Do not collapse these checks, swap weighted and unweighted means, reuse a
previous stage's extrema, or infer signed work from heat closure.

## Timing without double counting

New monthly `exclusive_integration_seconds` partitions the integration clock.
Subtract the probe inside A and the solver-record interval inside B; separately
time outer cell bookkeeping and stage samples. The remainder includes coupling,
local samples, dispatch and saved-state copies. B still includes physical
acceptance, matrix setup and sink dispatch. Legacy inclusive fields are
unchanged and **not additive**. No schema migration for old readers.

| Median seconds, repeat block | Native | NumPy |
|---|---:|---:|
| A except probe | 11.72 | 22.59 |
| A observer and quadrature | 10.19 | 10.01 |
| B except solver record | 9.56 | 9.71 |
| Solver record | 4.01 | 4.04 |
| Cell bookkeeping | 3.86 | 3.93 |
| Stage monitor | 3.79 | 4.00 |
| Other coupling | 2.92 | 2.99 |
| Integration (median of totals) | 46.06 | 57.42 |

Medians need not add. Separate research profiles used nested wall/CPU
wrappers subtracting children, with hashing charged separately. Candidate
native / NumPy seconds: boundary interpolation 0.094 / 0.098; fused C call
8.86 / —; NumPy reconstruction and flux — / 11.52 and 8.65; CG excluding
CSR vector children 5.76 / 5.70; all instrumented CSR products 1.25 / 1.22;
thermal face exchange 1.68 / 1.68; percentile sorting 3.38 / 3.37;
gradients 1.91 / 1.90; independent verification including quadratic work
3.34 / 3.35; refinement reports 8.95 / 8.66; dataset writes 5.43 / 5.44.
Do not add these to the table. Fused C slopes, flux and accumulation are
not separately timed. Zero-length calls with the same typed arguments cost
47–76 µs vs 1.88–2.04 ms full calls on candidate endpoint replay, an
interface proxy, not a pure-kernel clock. No default profiler.

Candidate profiles ran 3.19 / 1.22 s above repeat medians, including 1.90 /
1.87 s capture. These are noisy deltas, not exact instrumentation penalties.
Old native repeat profile +1.88 s; old NumPy +109.52 s during a host-rate
change: use its counts, **not** profile ratios for throughput.

## Matched performance

Apple M1, 16 GiB, Python 3.11, NumPy 1.26.4; one thread for OpenBLAS, OMP,
MKL, vecLib and NumExpr. Fresh roots and processes, serial normal trials,
warm trusted library, uncontrolled OS caches, no eviction. First block
old/new, new/old, old/new: native medians 134.35 → 133.92 s, NumPy
108.21 → 81.36 s. Large within-block host drift (even reference NumPy
199 → 106 s); native effect unresolved there. Retained all observations,
declared a whole reverse-order repeat before launching it. Below, repeat
samples in pair order, medians and median absolute deviations; no pooling.

| Backend | E04b seconds | E04c seconds | Median paired old/new ± MAD |
|---|---|---|---|
| Native | 74.31, 75.67, 73.70 | 72.85, 70.03, 71.27 | 1.034 ± 0.014 |
| NumPy | 105.80, 106.26, 106.35 | 82.95, 80.77, 82.53 | 1.289 ± 0.013 |

| Repeat medians, before → after | Native | NumPy |
|---|---:|---:|
| Complete wall s | 74.31 → 71.27 | 106.26 → 82.53 |
| CPU s | 72.57 → 69.59 | 103.93 → 80.72 |
| February loop incl. refinement s | 50.68 → 48.50 | 72.50 → 56.02 |
| Fine integration alone s | 16.83 → 15.82 | 27.44 → 19.30 |
| March loop s | 19.77 → 18.23 | 29.49 → 21.59 |
| March integration s | 17.16 → 15.60 | 26.88 → 19.02 |
| All stage monitoring s | 6.15 → 3.79 | 6.30 → 4.00 |
| Peak RSS GB (decimal) | 1.40 → 1.51 | 1.24 → 1.37 |

Native gains are modest and host-sensitive, not a guaranteed percentage.
Peak RSS varied substantially; **no memory saving claimed**. Per monitor
fixed support costs 0.53 / 0.64 MB north/south. Separate tracemalloc peaks
for one northern/southern sample rose 5.69/5.98 → 6.17/6.53 MB; holding
the selected cells longer trades peak liveness for fewer allocations.
Northern NumPy probe peak 3.56 → 3.66 MB, southern 5.32 → 5.36 MB.
Traced peaks omit some native allocations and do not measure cumulative
traffic. Median isolated NumPy RHS times fell 18.82 → 4.78 and 16.82 →
7.66 ms; native 4.09 → 3.20 and 4.86 → 4.78 ms. Five batches per process,
three processes per side; variable host rate, not global speedups.

## Equivalence and recovery

All 32 real histories independently inspected, including both fresh-process
stops after four commits, resumes and completed re-entries (4.50 / 4.41 s).
Original markers unchanged. Each trial matched E04b continuous and split
evidence on its own backend: ten products, 46,108,016 decoded values,
finite float64 bits including signed zero, masks, coordinates, clocks,
increments, tendencies, ledgers, monitoring, physical audits, quadratic work
and refinement rows. Excluded volatile timers, separately authenticated
source/build identities and cold matrix reuse only across restart.
Profile streams matched for every split state, all six cell quadratures
and both RK inputs, boundaries, traces and rates sampled every 32 substeps.
Same graph, eligible slopes, MC code and operands; no new limiter rule.

All 1,972 refinement rows/backend passed (max 0.001098 K rounded upward;
unchanged RMS 0.005, p99 0.01, max 0.05 K gates). Worst CFL 0.24117,
physical residual ≤2.373×10⁻¹⁰ W/m², cell closure ≤4.45×10⁻¹⁶ K.
A deliberately stricter cross-backend rate equality check failed in isolated
replay, not between versions. As in E03d, C accumulates right contributions
into the left sum; NumPy adds two bins. Rechecked 700 matched probes:
exact faces and C-order replay, max rate difference 1.59×10⁻²² K/s and
single-step 1.12×10⁻¹⁶ K within existing 8ε bounds. Largest saved difference
1.78×10⁻¹⁵ K, not an accumulated tolerance. No same-backend waiver.

Focused tests cover uniform/zero, signed gradients, seam, weak and reversed
flow, changing inflow, multiple CFL pieces, stale stage/overwritten buffers,
sign, omitted/duplicated contributions and mask/weight faults. Retained
[E02a interface](../../tests/test_numerical_interfaces.py), portable history,
wrong control/hemisphere, damaged proof and E03d geographic checks including
coastal, polar, strong current, steep H and rapid obduction scopes.

## Conditional implications and sampling decision

| Paired years | Native integration h old → new | NumPy integration h old → new |
|---|---:|---:|
| 1 | 0.056 → 0.051 | 0.088 → 0.062 |
| 10 | 0.561 → 0.511 | 0.880 → 0.623 |
| 50 | 2.81 → 2.55 | 4.40 → 3.11 |
| 100 | 5.61 → 5.11 | 8.80 → 6.23 |
| 250 | 14.04 → 12.77 | 22.00 → 15.57 |
| 4 × 250 serial | 56.15 → 51.07 | 87.99 → 62.26 |

March integration × 365.2425/31; unchanged CFL, iterations, machine rate
and warm systems. Separately twelve March writers add ~0.0024 h/year;
stage monitoring already inside integration costs ~0.0038 h/year.
Substituting a verified February adds its integration less 29/31 of March
and replaces a writer month, plus comparisons; no assumed frequency.
Admission (~2 s), final verification (~0.9 s here), [v3](e04a_history_verification.md)
journal work (48 transactions/year, full walks at boundaries) and
[identity](e04b_execution_identity_efficiency.md) are not free or extrapolated
as constant total cost. No long-run storage, contention, restart frequency,
stochastic workload or calendar throughput claim.

* **Every RHS/substep:** keep donor time, limiter, CFL, extrema, finite
  checks and signed quadrature. **Every split/solve:** keep physical
  increments, convergence, heat, exchange and closure. **Every completed
  step:** preserve physical clocks and verification-window comparisons.
* **Daily or monthly candidates only:** replaying 58 completed February
  states vs 29 daily samples cost 183 → 144 ms north and 271 → 116 ms south
  on the candidate. This is not all split stages. Daily summaries miss
  transient extrema, modes, gradients and overshoots; an ensemble cannot
  reconstruct them later. Even eliminating the entire March stage monitor
  would cap integration speedup near 1.08× native / 1.06× NumPy.
* **Monthly/checkpoint:** retain state, control dependencies, identities,
  receipts, signed ledgers and independent audits. **Qualification/debug:**
  full split histories and direct replay. **V04-R:** display cadence is not
  a safety clock. Isolated identical February state serialization (same
  trajectory, phase and start, not a second integration) reduced 59 samples
  to endpoint only: 24.49 → 0.44 MB north, 27.39 → 0.49 MB south, roughly
  1.1–1.2 → 0.04 s per write. Loses common-date verification and replay.
  Lightweight reporting is plausible but requires a separate science decision.
  No reduced mode, flag or trajectory adopted.

## Disposition, reproduction and rollback

[ENG-014](engineering_findings.json) corrected and verified within this
scope: matched work counts, additive clocks, direct replay, signed ledgers,
endpoint-only output experiment and real restart evidence. Nineteen verified,
four open. Reopen for changed sampling, trace lifetime, arithmetic or timing
overlap. Thermal CG, residual sort and face traversals remain E04e questions;
output and replay belong to E05/V04-R. E06 holdbacks untouched.

Local validation: 17 focused and 680 targeted tests passed; full Python
1,382 passed, same 12 retained-evidence skips and Starlette warning as E04b.
The standalone extension import repeated the earlier NumPy size warning;
both builds passed real decoded comparisons. Ruff lint/format clean (626
files). Node 22 build and 77 tests passed; the existing chunk warning and
two npm advisories (one high, one critical) remain outside this change.

Use the [catalogue](command_catalogue.md) on separate clean revisions, fresh
roots, trusted build pins and identical thread settings. Inspect each history
before consumption. Local evidence in `runs/e04c/`: declaration, trial,
instrument, compare, cross, micro, results, compact, raw logs, transitions,
integrity and publication receipt. For rollback use the pinned E04b checkout
and its own environments and history roots. Never resume across identities,
rewrite original receipts or transfer a new source hash into old evidence.

**One immediate recommendation:** authorize E04d to profile advection kernel
and data movement against this full-observer baseline. Not started.
