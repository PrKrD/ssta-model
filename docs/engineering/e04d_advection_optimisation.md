# E04d · Native advection and ordered cell accounting

29 December 2026 · **Outcome A**. The calibrated repeat block reached
**1.53×** combined advection and accounting and **1.09×** complete paired
speedup. Same-backend science was exact. These are bounded research results,
not a hardware guarantee. [Machine results](e04d_results.json) retain both
blocks, samples, dispersion, calibration, profiles, builds and projections.

## Authority and experiment

Authenticated [E04c](e04c_monitoring_and_diagnostics.md) at
`bb87c8a900bc1f1a02bc16462a93915d78430309` against main and
[push 52529442725](https://github.com/PrKrD/ssta-model/actions/runs/52529442725),
7,095 local entries, exact live transitions and completion SHA-256
`33ca3f53939c5a73af10eb9aa83cea1780f64730b20be3b7b335ceb399fc222b`.
Before source edits froze Git archive, verified input clones, replay endpoints,
trusted library and sidecar, [E1–E11](e02b_equivalence.json), rollback and plan.
Fresh interpreters checked import roots and Git inventory. Candidate source
tree `eaca452d0c1c4305551a6088dd1901aa224bf9a1`; later changes only
tests and documentation. No cross-build resume.

Only the [E03d envelope](e03d_representative_scale_qualification.md):
January forcing bracket; 1 February through 1 April 2008 exclusive; original
Annual24, both 141 × 720 grids, support, wet-pairs-v2, sites and fixed
geographically varying late-winter H. Potential-temperature anomalies,
matched control inflow, paired implicit loss, zero incoming subsurface
anomaly. γ 16.072239642825945 W m⁻² K⁻¹, κ 1000 m²/s, ρ 1025 kg/m³,
cp 3990 J kg⁻¹ K⁻¹. CN/ABA 0.5 d, CFL 0.25, CG rtol 1e-14, atol 0,
limit 500. Eight primary transactions; February B0 0.25 d verification
against the original half-day control endpoints. March endpoint-only
output, unchanged full monitoring. No E06 holdbacks or longer execution.

## What dominated

E04c's 21.92 of 46.06 integration seconds motivated the investigation,
not the speedup denominator. In the new reference profile 8,544 RHS calls
spent 20.14 s in native invocation and 21.41 s in Python observers before
outer quadrature. Ranked targets: (1) bins, gathers and allocations,
(2) MC/donor branches and repeated graph passes, (3) boundary selection
and dispatch. The first two were comparable. Small scalar overhead alone
could not explain this workload.

| Real February endpoint replay, µs/call | North | South |
|---|---:|---:|
| Original slopes incl. MC | 649 | 1,014 |
| Original faces incl. donors | 524 | 527 |
| Original tendency scatter / division | 427 / 26 | 498 / 32 |
| Left gather / gather with product | 122 / 161 | 189 / 276 |
| One weighted cell bin | 241 | 373 |
| Pack / scatter proxy | 185 / 188 | 277 / 272 |
| Interpolation / CFL max | 10 / 13 | 5 / 17 |
| RK update / finite and extrema | 34 / 32 | 59 / 50 |
| Single reduction / clearing five vectors | 21 / 34 | 30 / 57 |
| Empty typed FFI / contiguous input conversion | 48 / 0.42 | 55 / 0.39 |

First four C regions are clocked inside a separate build (means); other
isolated probes are medians, seven alternating batches of 20. Not additive.
No cycle or cache counters: irregular access, branch sensitivity and temporary
traffic are inferences from these timings, not proof of saturated bandwidth.
Candidate child-subtracted profile: kernel incl. checked wrapper 13.91 s,
observer FFI 8.16, other inner observation 1.68, RHS preparation and
reductions 2.56, interpolation 0.19, RK dispatch and bounds 2.83, outer
cell step and signed checks 1.47. Profile-only hashing 4.65 s; host drift
precludes subtracting normal times to infer exact profiling overhead.

## Selected implementation

* [C kernel](../../src/ssta_model/physics/muscl_kernel.c): same MC
  magnitude, strict positive-product test and sign; select donor once,
  use signed half slope, and accumulate the left difference while the face
  is live. **All left before all right** remains mandatory. Three full
  advancement face passes become two. Retain the trace for observation.
* [Monthly observer](../../src/ssta_model/monthly.py): one additional
  compiled face pass multiplies flux by face temperature once. Accumulate
  opposite contributions into separate bins in original packed order,
  combine bins once per cell, never derive the ledger from the tendency.
  The cell pass accumulates flux, signed divergence, positive and negative
  partitions, and retains absolute scale. Three sparse opening loops clear,
  accumulate and commit import/export bins. Multiple faces can meet one
  cell: finish its entire bin before adding it once; later visits add zero.
  Positive outward transport is export. Global sums remain in NumPy,
  preserving order and cancellation checks. Direct NumPy bins remain runnable.
* Six contiguous ledger rows and five scratch rows per A interval; reuse
  within every subdivision, gather boundary faces by sparse index. A native
  trace expires at the next RHS; reductions finish synchronously, returned
  quadrature owns its data. No cross-grid, member, stage or backend cache.
  Keep Python boundary clocks, envelope checks, SSP-RK2 half weights,
  independent cell closure and acceptance. E04c exclusive clocks unchanged.
* [Checked interface](../../src/ssta_model/core/advection_acceleration.py):
  validated extents, contiguous aligned float64/int64/bool vectors,
  writable non-overlapping outputs, bounds before indexed access and
  distinct index failures. Inputs may be read-only. The Python callable
  retains the loaded library; raw ABI now includes opening count, status
  and a second symbol. One runner per writer, no reentrant scratch sharing.
  Source, wrapper, compiler, flags and binary are pinned separately. Use
  a fresh cache; an old pin is not authority for this implementation.

944 A calls, 4,272 subdivisions and 8,544 reconstructions unchanged.
34,176 observer NumPy bins become zero on native; 42,720 scalar sums remain.
Explicit kernel crossings **increase** from 8,544 to 17,088, but remove four
bin calls per RHS plus gathered products. The observer adds a clear of 2n,
one full cell pass and sparse work; the advancement retains slopes and
division passes. Whole-subdivision fusion would duplicate time-dependent
inflow and intermediate acceptance machinery for small measured dispatch
savings, so it was not adopted.

## Screens and rejected alternatives

Both full grids, same packed states, exact slope/face/rate and ledger checks.
Screen times exclude production buffer guards unless noted. No changed-order
or reduced-precision arithmetic was promoted.

| Median µs, isolated prototypes | North | South |
|---|---:|---:|
| Pinned / left fusion alone | 1,346 / 1,246 | 2,019 / 2,195 |
| Left fusion + donor/MC selection | 822 | 1,487 |
| Separate compiled bins / original Python observer | 501 / 1,437 | 738 / 1,989 |
| Separate / fully fused kernel + bins | 1,361 / 1,412 | 2,295 / 2,196 |
| Boolean / sparse boundary selection | 95 / 10 | 54 / 4 |
| Guarded O2 / O3 / O2 restrict | 857 / 858 / 833 | 1,213 / 1,214 / 1,189 |

Bin-only prototypes exclude Python boundary preparation and global sums.
Full fusion did not win consistently and obscures stage attribution. An
int32 copy gave 796 vs 821 µs north and 1,504 vs 1,902 south in a variable
unguarded block. Retaining a second graph or changing index contracts was
not justified. A second 15-batch rotating comparison on the guarded source
found no O3 advantage and only ~2–3% from extra non-alias promises. The
first O3 harness used a nonexistent filename; retained the failed log and
rebuilt from the identical O2 source in separate directories. Apple clang
14 vectorized final division (width two), not the irregular scatter.
Kept portable serial O2, no fast math or FP contraction; no target flags.

Independent x/y slopes on disjoint outputs with a persistent worker plus
caller fell from 250/307 to 172/193 µs north/south, with 16–18 µs empty
handoff and 367/353 µs first parallel call. Repeated outputs matched;
traced peak ~10–11 vs 6 kB, excluding thread stacks. The saving is only
about 0.8 s over 8,544 calls at these rates, before integration overhead.
No parallel default, extra runtime, oversubscription or competing writes
to shared cell accumulators. No approximate arithmetic experiment. Potential
E04g questions concern memory traffic and reporting cadence, not evidence
that precision or sampling can safely change.

## Matched performance and reliability

Apple M1, 16 GiB, AC, 36–42% free memory reported at native starts; no
pmset thermal warning recorded, no frequency guarantee. One thread for
OpenBLAS, OMP, MKL, vecLib and NumExpr. Separate fresh processes, comparable
warm caches, serial trials without concurrent builds or suites. Unchanged
five-million-term integer sum before and after each trial (outside clocks),
same checksum; host load and calibration retained. No power changes or
post-hoc normalization. Times include import through final acceptance, not
subsequent independent comparison. Ratios are medians of **paired** E04c/E04d
times, not ratios of column medians.

| Block, seconds in pair order | Reference | Candidate | Paired speedup ± MAD |
|---|---|---|---|
| First, old first then alternate | 162.67, 121.46, 120.50 | 150.68, 137.67, 107.37 | 1.080 ± 0.043 |
| Reverse repeat | 128.55, 126.29, 133.28 | 118.66, 115.64, 110.97 | 1.092 ± 0.009 |

First calibration 0.246–0.562 s; one candidate slower, even the unpaired
wall medians reverse the apparent direction. Retained all trials and
declared the reverse block before repeating. Calibration 0.246–0.358 s
there; residual variability remains. Combined paired speedups were 1.57×
and 1.53× respectively. Report a modest complete gain, not a precise
portable percentage.

| Repeat medians, seconds | E04c | E04d | Paired speedup |
|---|---:|---:|---:|
| A except probe | 23.44 | 17.99 | 1.29× |
| Probe including outer quadrature | 19.73 | 9.72 | 1.97× |
| Combined A | 43.16 | 27.71 | 1.53× |
| All integration | 88.43 | 74.27 | 1.16× |
| February integration incl. refinement | 57.82 | 48.68 | 1.19× |
| March ordinary integration | 32.29 | 23.86 | 1.35× |
| March entire transaction loop | 36.71 | 28.05 | 1.31× |
| Complete CPU | 123.07 | 111.61 | 1.10× |

Fine integration alone 29.81 → 25.81 s. March paired integration ratios
1.42, 1.11, 1.35; first block 1.25, 0.91, 1.25. Thermal, output and
monitoring costs also varied despite unchanged work. Do not attribute
all month-to-month variation to this kernel.

On separately matched March-start replay (three pairs, five batches per
process), checked kernel paired speedup **1.57× north / 1.47× south**,
inner observer **2.36× / 2.73×**. Full A-step replay 1.81× / 1.27×,
including a slower southern sample. Use the complete histories above for
throughput.

### Memory and movement

North/south packed cells 44,177/66,380, faces 91,277/133,979, openings
6,460/2,617. Removing two incidence gathers and weight products avoids
materializing ~30.2 GB over the run (16 × (2 faces − openings) bytes per
RHS; logical temporary writes, **not** measured DRAM traffic). Scratch and
ledger incl. slopes and faces grow 3.56 → 5.38 / 5.32 → 8.00 MB. Observer
tracemalloc peak falls 2.58 → 0.21 / 3.76 → 0.084 MB, but full-step peak
rises 7.70 → 8.82 / 11.32 → 12.69 MB. Repeat process RSS medians 1.53 →
1.44 GB; first block 1.18 → 1.24 GB. No dependable RSS reduction claimed.
Tracemalloc excludes some native allocations.

## Scientific checks and recovery

All 18 real histories passed independent inspection. Against both continuous
and split E04c evidence each backend matched ten products and 46,108,016
decoded values: finite float64 bits including signed zero, masks, coordinates,
clocks, increments, tendencies, signed budgets, solver and monitoring records,
physical checks and quadratic work. Only timing, independently bound
implementation metadata and restart-only cold matrix reuse were separated.
Profile hashes matched all split states and per-A cell quadratures, plus both
RHS inputs, boundaries, traces and rates every 32nd subdivision. The
[direct tests](../../tests/test_e04d.py) compare slopes and every stage bin
without borrowing the native trace as proof. Retained [E04c controls](../../tests/test_e04c.py)
and [operator checks](../../tests/test_numerical_interfaces.py) cover zero,
uniform, signed and sharp anomalies, weak/reversed flow, shared open cells,
coasts, seam, limiter changes, wrong signs/times, stale or omitted work.
Real scopes retain strong current, steep H, rapid exchange, wet-pair corrections,
high latitudes and polar reductions. Invalid lengths, index widths, strides,
alignment, aliasing, masks, read-only work, bounds and wrong pins reject.
Local ASan/UBSan C smoke exercised 1,000 calls and invalid indices.

Both backends passed 1,972 refinement rows each (max 0.001098 K rounded up;
unchanged RMS 0.005, p99 0.01, max 0.05 K). Worst CFL 0.24117, physical
residual ≤2.373×10⁻¹⁰ W/m² and cell closure ≤4.45×10⁻¹⁶ K. The existing
700 cross-backend probes retained exact faces and C-order replay, maximum
rate difference 1.59×10⁻²² K/s and single-step 1.12×10⁻¹⁶ K within local
8ε bounds. C adds right terms to the left sum; NumPy reduces bins separately.
Largest saved difference 1.78×10⁻¹⁵ K, not an accumulated tolerance.

Stopped after four commits on each backend, resumed in a fresh process
and re-entered complete histories in 6.78 / 6.66 s native/NumPy. Prior
markers unchanged. [E04a](e04a_history_verification.md) v3 ordering, full
boundary checks and [E04b](e04b_execution_identity_efficiency.md) admission
remain. No unverified restart, v2 conversion or historical edits.

## Conditional throughput

March integration × 365.2425/31, same support, iterations, machine rate and
warm operators. Independent serial members. Hours, **not measured long runs**:

| Paired years | E04c integration | E04d integration | E04d A / probe | Thermal incl. records | Stage monitor | Additional writer |
|---|---:|---:|---:|---:|---:|---:|
| 1 | 0.106 | 0.078 | 0.019 / 0.010 | 0.029 | 0.007 | 0.005 |
| 10 | 1.06 | 0.78 | 0.19 / 0.10 | 0.29 | 0.07 | 0.05 |
| 50 | 5.28 | 3.90 | 0.96 / 0.51 | 1.47 | 0.35 | 0.23 |
| 100 | 10.57 | 7.81 | 1.91 / 1.02 | 2.94 | 0.71 | 0.46 |
| 250 | 26.42 | 19.52 | 4.78 / 2.55 | 7.36 | 1.77 | 1.14 |
| 4 × 250 | 105.67 | 78.08 | 19.13 / 10.18 | 29.44 | 7.08 | 4.57 |

Independent medians need not sum. Cell bookkeeping and coupling remain
inside integration; twelve March endpoint writers/year outside. Startup
and admission ~3.7 s, final check ~1.35 s here. March loop less integration
and writing ~2.8 s includes physical validation, journal, inputs and other
overhead, not a pure journal clock. Allow 48 primary transactions/year
plus complete restart/final walks; do not extend these fixed check timings
to long histories. Per substituted leap February add its measured integration
less 29/31 March, replace one writer month and account for refinement reports.
No verification cadence assumed. Different host rates explain why these
hours cannot be compared directly to E04c's previous session.

At March shares, even eliminating all remaining A work caps integration
speedup at ~1.60×; eliminating B including records ~1.61×, eliminating
only A accounting ~1.15×. Actual gains are smaller. CG, independent
residuals, percentile sorting and memory traffic now matter as much as A.

## Disposition and reproduction

Local validation: 17 focused and 697 targeted tests passed. Full suite
1,399 passed, same 12 retained-input skips and Starlette warning as E04c.
Ruff lint and formatting clean (627 files). Node 22 build and all 77 tests
passed; existing chunk-size notice and two npm advisories (one high, one
critical) remain outside this numerical change.

[ENG-014](engineering_findings.json) reverified, 19 corrected and verified,
four open. No new finding or acceptance rule. See the [catalogue](command_catalogue.md)
for launches, test environments and independent inspection. Local
`runs/e04d/` holds the declaration, old archive, builds, screen, second and
guarded prototypes, replay, calibrated trials, cross checks, results, extra
counts, raw logs, transitions and receipts. Reproduce in separate clean
revisions, fresh caches and fresh roots. Roll back via pinned E04c and
its own library and histories, never by exchanging binaries or resealing.

**One immediate recommendation:** authorize E04e to profile the CN solve,
face residuals and solver records separately against this full-monitoring
baseline. E04e has not started.
