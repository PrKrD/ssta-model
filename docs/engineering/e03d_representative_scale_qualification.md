# E03d · Representative-scale qualification

**29 December 2026 · Outcome B.** Six complete measured histories and three
interrupted histories passed. Each backend reproduced its own reference
exactly. Between backends the largest saved temperature difference was
1.78 × 10⁻¹⁵ K, not zero. The headless pair is suitable for bounded engineering
work; the current verification cost rules out treating short-run throughput
as long-history throughput.

[Machine results](e03d_results.json) · [Commands](command_catalogue.md) ·
[Acceptance](e02b_equivalence.json) · [Register](engineering_findings.json)

## Scope and independent reference

Clean main, upstream and remote agreed on [E03c](e03c_repository_restructuring.md)
4e38afa2d208baf8416d09a95b62aa53de6ff7f8. Verified [push 52474773454](https://github.com/PrKrD/ssta-model/actions/runs/52474773454),
both local seals, 4,353 completion products, 20 transitions against parent bytes
and completion SHA-256 70502947a75e100b87cb91f94b9cb19f3397d1658592d8ec086eff976eac2971.
Local runs/e03d contains the brief, plan, declaration, pinned inventory,
reference archive (707 paths), harness, trial logs, journals and release evidence.
The pre-edit declaration SHA-256 is 355c35a6e52f0bdf2789c0cc986cf6cb00be429e463e5300e1697f648f751fc9.
The candidate used the staged source tree f90d2a2b258d3f7dcefd2dcb2622f003fa8ebf36
on that parent. The final tree adds tests and documentation; verify source
bytes rather than relabelling a staged history with the publication revision.

The original CLI is preflight only. The isolated oracle.py imported only the
archived package, checked its inventory and extracted both signed pairs anew.
Its own index loop supplied arrays directly to MonthlyRunner, held the prior
control in memory, and compared accepted full states with the pinned V04-B
array estimators. It did not use the candidate history loop. Both paths use
the same numerical implementation, not independent discretizations. The
first freeze attempt flagged a fresh dylib byte digest; only that digest
differed from E03c. A new private build was frozen before stepping; both
paths verified that exact binary, flags, source and wrapper. No fallback.

January 2008 is the initial bracket, not an integrated month. The 574-month
Annual24 source clock starts January 1979. The 61 admitted labels are January
2008–January 2013, supporting 240 primary transactions; only **eight** were
scheduled per history. From zero at 1 February 2008 00:00, run north control,
north B0, south control, south B0, then repeat for March from accepted
endpoints. Stop at 1 April 00:00 exclusive. No skill inference, sensitivity,
historical replay, B1, V05 or E06 holdback. [A14](../a14_scientific_synthesis.md)
remains the scientific reference.

## Execution and physics

The [policy](../../src/ssta_model/representative.py) uses the [shared loop](../../src/ssta_model/headless.py),
real admission, solver, writer and v2 journal. The manifest separates request,
bounded order, member, controls, primary and fine cases, sites, build and source.
[Configuration](../../configs/v04b_prescribed_subsurface.toml) and all eight
CNES/E3 and Annual24 product hashes were verified, as were prepared coordinates,
masks, H, graph, paired exchange and thermal matrices. Both grids are 141 × 720,
north to south, cyclic east longitude; 60,172 / 69,193 active cells (N/S).
Fixed spatial late-winter H in m; float64 potential-temperature anomaly in K,
inactive NaN. Monthly heating is the ordered 24-mode PC contraction without
recentering or temporal smoothing. Only the matched control inflow is linearly
interpolated at RK times. An auxiliary explicit multiply/add sum was not
bitwise einsum: maximum difference 5.69 × 10⁻¹⁴ W/m² or less, within the
two 24-term dot products' forward-error bound. Repeating the actual contraction
was bitwise exact. This diagnostic did not change any acceptance limit.

ρ = 1025 kg/m³, cp = 3990 J/kg/K, γ = 16.072239642825945 W/m²/K,
κ = 1000 m²/s. Projected CN, CG rtol 10⁻¹⁴, atol zero, 500 iterations;
full ABA uses wet-pairs-v2 MUSCL, absolute-face CFL 0.25, paired implicit
obduction loss and zero incoming anomaly. Control has neither advection nor
exchange. Positive heat adds to the layer. The flux and divergence ledger
plus the implicit sink must reproduce signed import minus export minus
downward transport plus the A/B quadrature mismatch. Diffusion redistributes
heat; small signed global sums are retained, not zeroed. No clipping.

Stage monitoring keeps extrema, high modes, gradients and volume norms.
Seven original V01-G geographic sites, checked against sealed location hashes,
are resolved by coordinates on active cells. Neither the old anomaly nor
fixture sources enter science. Comparison functions moved unchanged into
[array-only refinement](../../src/ssta_model/analysis/refinement.py), with
legacy imports retained. The [monthly audit](../../src/ssta_model/monthly_audit.py)
checks calendar, stage sequence, coordinates, source energies, damping,
paired exchange, control import, heat change and cell closure. Per-product
evidence adds masks, zero donor, solver schedule, transport and signed
endpoint quadratic allocation: midpoint anomaly times each actual monthly
increment, including residual, against ΔΣVT²/2. This is not a continuous
variance-production estimate. A separate readback rechecked both sets of
ten products, forcings, sample extrema, shared cap and refinement proofs.

## Acceptance

February: 58 half-days; B0 alone repeats from the same initial state with
116 quarter-days and the **same primary control endpoints**. This isolates
full-model stepping, not independently refined coupled controls. Each B0
receipt owns the fine outputs and physical proof plus two comparison files.
March: 62 half-days and ordinary endpoint-only output. Both control months
also store endpoints only. No verification state advances the primary chain.

At each positive common time use half minus quarter, area-weighted RMS,
area-weighted absolute p99 (linear interpolation at cumulative weight
midpoints), and maximum absolute error. All nonempty original scopes,
including wet-graph interior, boundary, velocity top decile, regions and
radius-five site neighbourhoods, must individually satisfy ≤ 0.005, 0.01,
0.05 K. All 1,972 rows per backend passed. Maxima across dates and scopes:

| Grid | Scopes | RMS K | p99 K | Maximum K | Maximum location at 1 March |
|---|---:|---:|---:|---:|---|
| North | 19 | 0.00012426 | 0.00055243 | 0.00109743 | 33.125°N 135.125°E |
| South | 15 | 0.00002736 | 0.00016028 | 0.00033602 | 40.125°S 19.625°E |

North RMS and p99 peaked in the Gulf Stream at month end; south in the
ordinary interior patch after 15.5 days. No wider convergence claim.

Each history made 712 accepted solves (4,087 iterations, maximum seven),
1,656 monitored stages, 4,272 RK substeps. Across both backends maxima
rounded up: CFL 0.241167, physical residual 2.373 × 10⁻¹⁰ W/m²,
physical relative 9.947 × 10⁻¹⁵, stage 7.654 × 10⁻¹⁵, advection
2.700 × 10⁻¹⁵. Absolute monthly heat residual ≤ 18,399,232 J,
original relative ≤ 4.774 × 10⁻¹⁵, separately divided by gross absolute
process energies ≤ 2.847 × 10⁻¹⁴. Raw increment residual ≤ 1.139 × 10⁻¹² K,
maximum original tolerance ratio 0.0001264; closure including saved
numerical residual ≤ 4.45 × 10⁻¹⁶ K. These are different tests. Keep
[E02a3-OBS-01](e02a3_numerical_interface_safety.md): 0.00390625 J against
the 1 J floor still fails. No gross denominator substitutes for a failing guard.

## Equivalence, failure and deployment

Each same-backend comparison checked ten products, 46,108,016 decoded values,
coordinates, timestamps, missing masks, signed finite bits including zero,
common completed increments, tendencies, solver/advection ledgers, scientific
metadata, audits and refinement rows. Excluded timings, separately bound
revision and container identities, and cold matrix reuse only on restart.
The exact cross-backend probe failed as expected for differently grouped
sums. NumPy reduces two bins separately; C adds right contributions into the
left accumulator. On both paths' February pre-step states and March starts
(700 matched probes), [A02b](../a02b_muscl_connectivity_correction.md)
face traces and C-order replay were exact. Maximum rate difference
1.59 × 10⁻²² K/s satisfied the local 8ε absolute-rate bound; one-step
difference ≤ 1.12 × 10⁻¹⁶ K met 8ε max(1,max |T|), relative residual
< 4.39 × 10⁻¹⁵. These are matched single steps, not a new accumulated
trajectory tolerance. Controls matched exactly. The largest saved difference
was northern fine B0 at 43.125°N, 66.875°W. North February primary differences
on the six wet-pair correction cells were ≤ 8.33 × 10⁻¹⁷ K; no such southern
cells. Machine results separately cover coastal neighbours, open cells,
strong currents, |latitude| ≥ 70°, cap, top percentile upward rate and
adjacent H contrast. Empty support is null, not zero.

Both fresh-process February cuts preserved prior receipts, resumed March
and reproduced uninterrupted histories. Native also stopped after the first
control, then after linking the final receipt but before committing its head.
Re-entry re-audited and adopted the complete candidate without rerunning it.
Cold matrix setup is legitimate. Completed re-entry took 7.67 / 8.63 s
(NumPy/native). A disposable copy rejected concurrent writers, altered control,
fine tendency, comparison, receipt and prefix, changed member, order, interval,
γ, backend, binary, April and March refinement. A malformed comparison failed
closed on a missing key. Two fault-harness retries handled that exception and
moved the no-step mock below the date guard; neither advanced a state.

Clean base-only editable Python 3.11.6, unrelated cwd, explicit output and
cache. A stripped tree with only source, configuration and selected inputs
reproduced both hemispheres' admission with SSTA_DATA_ROOT for CNES; Annual24
remains checkout-relative. Missing, symlink and same-size altered files failed.
No globetest, USB archive, historical driver, test, API, viewer, observation
comparison or application preparation required. No wheel-only, alternate-root
integration or real Linux qualification. CI is not a second real-data host.

## Cost before optimization

Apple M1 arm64, eight CPUs, Darwin 22.6, Apple clang 14.0.3, NumPy 1.26.4,
SciPy 1.17.1, xarray 2026.9.0, netCDF4 1.6.5. Serial fresh processes,
single-thread variables as in the catalogue. No OS cache flush. Fresh
compilation 0.837 s separately; all measured trials reuse the trusted binary.
Timer begins before package imports through final verification, excludes
interpreter launch, external comparisons and evidence summaries. CPU includes
process user and system time, not child Git CPU. Wall samples N C C N N C:

| Backend | Wall s (a,b,c) | Median ± MAD s | CPU median s | Peak RSS max GB | History MB |
|---|---|---:|---:|---:|---:|
| NumPy | 335.42, 340.85, 325.95 | 335.42 ± 5.43 | 306.51 | 1.285 | 199.88 |
| Native | 243.44, 225.05, 227.76 | 227.76 ± 2.72 | 212.42 | 1.283 | 199.91 |

Matched ratios 1.38, 1.51, 1.43×; ratio of medians 1.47×. No speed claim
outside this host and output policy. Initial free 190 GiB, 16 GiB RAM (42%
available), 812,160 bytes per scalar field. Planned <1 GiB/history, 3 GiB RSS,
20 GiB incremental and three hours. Profile peak 1.69 GB. Evidence and
temporary environments stayed within budget.

| Median seconds, N / C | February incl. fine | March ordinary |
|---|---:|---:|
| Integration | 159.54 / 93.73 | 85.54 / 46.47 |
| Advection incl. probes | 107.01 / 43.75 | 59.46 / 21.67 |
| Thermal incl. diagnostics | 25.74 / 24.85 | 13.14 / 13.42 |
| Stage monitoring | 13.57 / 12.73 | 5.78 / 5.55 |
| Monthly output region | 13.41 / 14.64 | 1.95 / 1.70 |

Do not sum nested rows. Fine integration alone 81.16 / 47.61 s. Six first
assemblies (0.46 / 0.24 s), 706 warm reuses. Admission 3.83 / 3.82 s,
final verification 1.15 / 1.23 s. See machine samples by phase, hemisphere
and product. About 70 s outside integration and monthly output includes
startup, independent audit, refinement reports and journal, not just I/O.
Output regions include regional reductions. One separately instrumented
native interrupted segment (transactions 2–8 through precommit) subtracts
child spans: extraction 2.28 s, native load 0.097, runner construction 0.41,
forcing 0.057, monitor 17.24, independent verify 7.93, refinement reports
18.88, NetCDF 12.47, JSON dump 0.32, accept 3.29. The 27 inventories,
224 instrumented input hashes (7.22 GB, 9.04 s), source hashes (111 MB,
1.55 s), product hashes (1.94 GB, 2.47 s) are partial traffic counters.
The profile includes wrapper overhead and restart; it is not a fourth trial
or a clean estimate of instrumentation overhead.

## Scaling and conditional arithmetic

Eight transactions validate 44 receipts: n(n+3)/2 including acceptance and
final prefix. The three interrupted segments instead total 62. Each receipt
contains the full admission and bounded schedule; identity alone is about
116–119 kB. Eight warm receipt parses and reserializations took about 8–10
and 35–41 ms respectively (median of eleven batches). NumPy receipt
validations cover 532 MB primary, 193 MB state/control dependencies and
786 MB verification products, versus 200 MB stored. Logical bytes are not
physical reads. Short-run time is not dominated by receipt parsing.

Conditional ordinary-only scenario: 365.2425 days/year, two steps/day per
phase and grid, March integration scaled by days, twelve endpoint outputs,
unchanged solver iterations, masks, compression and warm operators. Add
startup and admission once per independent history; no fixed annual
verification frequency is assumed. Per substituted leap February add its
measured work less 29/31 of March integration and replace one writer month;
monthly product storage rises from about 16.4 to 179.6 MB before comparisons
and receipts. No long integration was run.

| Paired years | Integration h N / C | Writer h N / C | Native products GB | Validations | Logical traversal TB |
|---|---:|---:|---:|---:|---:|
| 1 | 0.280 / 0.152 | 0.00650 / 0.00566 | 0.197 | 1,224 | 0.00632 |
| 10 | 2.80 / 1.52 | 0.0650 / 0.0566 | 1.97 | 115,920 | 0.600 |
| 50 | 14.0 / 7.60 | 0.325 / 0.283 | 9.84 | 2,883,600 | 15.1 |
| 100 | 28.0 / 15.2 | 0.650 / 0.566 | 19.7 | 11,527,200 | 60.9 |
| 250 | 70.0 / 38.0 | 1.63 / 1.41 | 49.2 | 72,018,000 | 393 |
| 4x250 | 280 / 152 | 6.50 / 5.66 | 197 | 288,072,000 | 1.57e+3 |

One partition per member, 48 transactions/year. Estimate native ordinary
product and dependency bytes from March endpoints (one prior control or
one prior B0 and two controls). Hold admission overhead fixed and grow the
embedded execution order by ~24.5 bytes/entry, ignoring indentation changes.
Thus repeated metadata work can be cubic. At 250 years, receipts alone
would occupy ~5.08 GB and traverse ~30.5 TB; product rehashing ~295 TB and
endpoint dependencies ~67 TB. Cache behaviour, repeated admission, syncs,
hardware and future calendar policy prevent a defensible total wall forecast.
Four members are four separate chains. The [older 83.4 h](e02b_performance_baseline.md)
used historical L's inclusive 479-month average, not this solver workload,
hardware state, verification or storage contract. Even 152 native integration
hours here is conditional arithmetic, not a measured regression.

## Verification and release

Local full suite: 1,346 passed, the same 12 retained-evidence skips and
one existing Starlette/httpx deprecation as E03c. Targeted set: 644 passed
including 15 [E03d controls](../../tests/test_e03d.py), portable histories,
case and input mutations, physical and numerical guards, verification modes,
API and earlier E-series regressions. Ruff lint and formatting passed (622
files); Node 22 clean install, build and 77 tests passed. The release receipt
records push and hosted checks separately; do not infer them from local tests.
Roughly 3 GiB local evidence including environments before release verification.
The normal backend repeats and fresh-process restart timings serve different
purposes: auxiliary offline readback overlapped part of the NumPy interruption
test, not the six timed histories. Do not compare restart times as speedups.

## Decision and rollback

ENG-005/006/007 verified for the maintained scope only. ENG-008 remains
partial, ENG-014 open. Seventeen verified, one partial, five open. Keep E06
independent. Existing critical Vite and high DOMPurify advisories remain E05
work before visual restoration; no dependency changes. No A14, V05 or
historical authorization follows.

Reproduce with the [explicit commands](command_catalogue.md#bounded-real-qualification)
on matching checkout bytes. Use fresh destinations and preserve failed logs.
The local freeze, oracle, trial, compare, cross, recheck, spatial, faults and
results scripts document the evidence sequence. For rollback revert the
published change as one reviewed unit, retain both revisions and all run
evidence; never resume a v2 history with a different tree or edit old seals.

**One immediate recommendation:** authorize E04 to measure a corruption-equivalent
alternative to full-prefix revalidation first. Rank repeated source/input
hashing next, then face reconstruction and monitoring with matched output
and exact ledgers. E04 has not started.
