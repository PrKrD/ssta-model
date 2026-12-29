# E04e · Thermal optimisation

30 December 2026 · **Outcome B**. Adopt the native physical graph and
projection loops and skip the unused warm CN diagonal. Do not change
the linear solve or residual statistics. See [measurements](e04e_results.json),
[tests](../../tests/test_e04e.py) and [E04d](e04d_advection_optimisation.md).

## Reference and scope

Pinned main and remote eeea6ebb51dd5dbf05b108b88a714e22049ae998,
[push 52544727998](https://github.com/PrKrD/ssta-model/actions/runs/52544727998).
Checked both seals, all 4,178 completion products, recorded transitions
and exact Git bytes before editing. Frozen archive, plan, acceptance contract,
scientific dependencies and separate trusted build under ignored
`runs/e04e/`. Qualification tree 9f762386017ecb5b3e4cfd36e84202e8dc226415
binds the matched timings. The full suite exposed a grid-free zero-diffusion
caller. Final source tree 14a5294a809da18561b9f9bc869e080a6b844bfa adds only
the missing-grid fallback to NumPy. Both grids always existed in timed
runs. Requalified final source uninterrupted, split and re-entered on
both backends (90.96/122.03 s fresh native/NumPy, not paired estimates). Separate caches,
same compiler options, single thread, no concurrent suites during timing.
Budget 10 GiB disk, 3 GiB RSS, three hours. No E06 evidence.

Only [E03d](e03d_representative_scale_qualification.md): both 141 × 720
hemispheres, January bracket and original Annual24 forcing, February–March
2008 UTC, ending 1 April exclusive. Eight primary transactions plus February
B0 quarter-day checks with original matched control endpoints. Half-day
primary, CFL 0.25, original wet-pairs-v2, fixed late-winter H, mean flow,
open boundary interpolation, ABA, MC MUSCL and SSP-RK2 unchanged.

## Equation and independent checks

Let P expand one potential-temperature anomaly (K) per wet DOF, including
one per complete polar cap. For native areas a (m²) and volumes m=aH (m³),
A=Pᵀa, M=Pᵀm; products and division below act diagonally. T=Pᵀ(mTnative)/M.
The old field is projected, not sampled. The native increment ledger keeps
PT−Tnative, including any representation loss. A partial cap is invalid.

Each internal edge contributes c(eᵢ−eⱼ)(eᵢ−eⱼ)ᵀ to L, with c=1000 times
harmonic H times spherical face length / centre distance (m³/s). Cyclic
longitude, no polar zonal edge and no heat through dry or exterior faces.
Thus L is symmetric positive semidefinite, has a constant null mode per
component and cancels in the volume budget. −M⁻¹L is dissipative and
self-adjoint in M, not generally symmetric in ordinary coordinates.

With C=1025·3990 J m⁻³ K⁻¹, γ=16.072239642825945 W m⁻² K⁻¹,
R=Aγ/C+Pᵀ(mλ), S=Pᵀ(aQ)/C. Q is net prescribed heating (W/m²,
positive into water), including atmospheric input once and supported
Ekman heating. Control omits λ; full dynamics include the nonnegative
paired obduction sink, zero B0 incoming anomaly. Transport and subduction
are not added again. With d=43,200 or 21,600 s:

    K = M/d + (L+R)/2
    B = A⁻¹ K A⁻¹                 x = A Tnew
    b = A⁻¹ [M T/d − (L T + R T)/2 + S]
    B x = b                       x₀ = A T

K is SPD even for isolated cells by positive M/d. Congruence preserves
SPD; the line preconditioner keeps principal latitude blocks with full
diagonal. Control/full, hemisphere and d distinguish six immutable systems;
state and heating change b. The real February full replay gives conservative
κ₂ bounds 255,139 north and 704 south via twice max scaled diagonal over
min M/(d A²) (congruence of the graph bound). These are not measured
condition numbers. CN does not guarantee monotonic decay of signed modes.

[Solver](../../src/ssta_model/core/diffusion.py): SciPy CG, natural-order
SuperLU line solves, rtol 1e−14, atol 0, cap 500. A fresh CSR b−Bx remains
independent of the physical residual C[M(Tnew−T)/d + L Tav − S]/A +
γ Tav + C Pᵀ(mλ) Tav/A, Tav=(T+Tnew)/2. Limits 1e−10 relative and
1e−6 W/m² maximum, original cancellation checks and independent physical
audits unchanged. Re-expanding and re-reducing the step can change bits;
the process and coupling ledgers still reconstruct their own stage values.

## Decisions from profiling

Ranked by recurring opportunity, not setup: (1) 2,848 paired flux calls
plus 8,906 reductions and 6,178 expansions (15.44 s together in the
reference profile), (2) 4,087 preconditioner applications (10.90 s),
(3) 712 percentile sorts (7.69 s). Six LU builds took 0.12 s. Counts
include monitoring. Profiles subtract timed descendants; capture and
dispatch overhead prevent treating them as matched trial times. The
5,509 within-month CSR calls include 4,087 iteration products, 710
nonzero initial guesses and 712 fresh residuals. Exclude outer validation
and post-calibration matvecs. Two main CG dots per iteration (8,174,
algorithmic count), plus norm tests. The 1,656 monitor samples and
8,544 RHS/observer pairs remain intact.

* **A, adopted.** [Native loops](../../src/ssta_model/physics/thermal_kernel.c)
  stream each physical edge once, evaluate one difference and product and
  update two separate bins in original order before subtraction. Projection
  gathers and weights into the original cap order; expansion fills wet
  cells in a fresh NaN grid. No aliasing, mutable persistent workspace,
  changed reduction tree or borrowed live output. Only the runner's scaled
  geometry uses packed int64 face columns; NumPy and unscaled geometry
  retain independent bincounts. The checked interface validates lengths,
  layout, alignment, dtype and output ownership; C checks indices before
  access. Both translation units, wrapper and binary are pinned. Strict
  compilation, no contraction or fast math. No mandatory compiler.
* **A, retained.** Warm systems avoid constructing the unused CN diagonal
  706 times. Keep source and relaxation evaluation order. Replacing the
  RHS with 2MT/d−KT, storing reciprocal masses, using a matrix-free
  difference in CG or combining flux bins would alter rounding or the
  independent residual. A regular stencil requires special seam, cap and
  coast branches; CSR already costs only about 0.3 ms per southern replay.
  No dense solve or duplicate global factor. Line factors alone occupy
  3.62/4.17 MB as exported CSC arrays. Six systems amortise over 712 solves.
* **B, rejected.** Isolated compiled CSC triangular substitutions reduced
  February control application from 1.93 to 1.21 ms north and 1.83 to
  1.47 ms south, but changed 8,628/2,718 entries versus SuperLU. No
  production use. Starting from zero took seven iterations on both
  evolved samples and changed states. Diagonal preconditioning took
  272/13 iterations north/south, with maximum local differences
  6.11e−15/1.94e−15 K (rounded up); northern fresh relative residual
  1.0123e−14 despite successful status. These samples do not bound
  cancellation or trajectories. A changed-order solver would need an
  authorised trajectory, work and cancellation error contract, not just
  a close answer. Do not substitute recursive for true residuals.
* **Statistics.** Sort |E| with NumPy argsort, permute A identically and
  interpolate at 0.95 and 0.99 against (cumsum(A)−A/2)/sum(A).
  Rank partition took 0.23/1.15 ms versus 6.99/8.39 ms for the full
  statistic but does not compute it. Even weighted selection must preserve
  tie order, prefix and total rounding and both interpolation neighbours.
  Retain the sort. No category C approximation. Reduced precision,
  alternative accuracy targets and cheaper sampling remain outside scope.


## Evidence and timing

Separate diagnostic profiles and warmed replay, then AB BA AB and BA AB BA
(A=archive), fresh processes and authenticated caches. Complete wall starts
after identical pre-calibration (so NumPy and SciPy sparse imports are
already warm), includes model import, admission, audits, reporting and
final verification, excludes subsequent independent comparisons. Fixed
five-million integer loop plus 300 tridiagonal 65,536-vector operations,
before and after. Pre-calibration block medians were 0.256–0.260 and
0.083–0.084 s; neither explains substantial drift. AC, no reported thermal
warning, free memory 38–39% then 71–74%. No sample removal or correction.
The [results](e04e_results.json) give individual timings, CPU, RSS, setup,
control/full splits, load, calibrations, paired ratios, median and median
absolute deviation. Do not compare profile totals to uninstrumented trials.

| Metric | First block | Reversed block |
|---|---:|---:|
| Complete seconds, median old → new | 117.51 → 108.00 | 93.03 → 90.71 |
| CPU seconds | 113.16 → 105.52 | 91.26 → 89.01 |
| Peak RSS GB, decimal | 1.447 → 1.468 | 2.099 → 2.131 |
| Median paired complete speedup | 1.088× | 1.035× |
| Integration, February including refinement | 1.084× | 1.088× |
| Integration, ordinary March | 1.120× | 0.993× |
| Integration, both months | 1.096× | 1.061× |
| B step excluding solver record | 1.155× | 1.115× |
| Solver record alone | 1.021× | 0.987× |
| B step including record | 1.111× | 1.072× |
| Control thermal diagnostics (record + cell) | 1.233× | 1.148× |
| Control combined (B + cell) | 1.209× | 1.120× |
| All B + shared cell timer | 1.164× | 1.126× |

The last row includes A cell bookkeeping and excludes coupling and stage
monitoring; it is not pure B. Control isolates thermal work. No 1.5×
combined claim. The fastest block shows no dependable ordinary-month
improvement. Unchanged advection itself measured 0.936× there. The single
NumPy pair (167.57 → 131.18 s) is for equivalence, not a speed claim.

Against 20 saved systems (first and tenth steps per case), three paired
fresh replays of the **unchanged** CG gave 0.827, 0.742 and 0.991×;
no demonstrated solver gain. All reconstructed x bits matched. The initial
screen accidentally shared COO data with the tested CSR; copying before
line filtering resolved the failed oracle check. The strided wet-pair
columns failed the strict ABI until packed once. Retain both failed logs.
The isolated RHS expression in the screen is a traffic proxy, not a
scientific solve. The ordinal partition probe is not a percentile result.

February evolved state median paired exchange speedups 2.54× north and
2.56× south; reduction 2.10/2.11× and expansion 1.73/1.60×. In profiles
all paired exchanges fell 7.73 → 3.01 s. For 115,549/137,072 faces the
two packed columns cost 1.85/2.19 MB per runner. At least 24 bytes of
topology and coefficient reads per edge before state and scatter traffic;
eliminating one materialized flux write and two reads alone avoids another
24 bytes/edge logically, not a DRAM measurement. Traced exchange peaks
2.80 → 0.96 and 3.30 → 1.11 MB; two fresh DOF arrays, no stale scratch.
Indirect shared-cell writes constrain SIMD. RSS did not decrease. No
basis to trade the reference or verification for more buffer reuse.

## Qualification, recovery and reproduction

[Equivalence contract](e02b_equivalence.json) unchanged. All 22 histories
independently inspected, ten audited cases per history. Matched each
backend to its own uninterrupted and split E04d products: 46,108,016
decoded values per history, coordinates, masks, finite float64 bits
including signs, increments, tendencies, signed and quadratic budgets,
deterministic records and refinement. Exclude running times, source/build
identities checked separately and restart-dependent reuse flags. Matching
profile digests cover every RHS, x, old/new, forcing source and physical
residual plus stage and ledger traces. 201/495/16 solves took 5/6/7
iterations, none rejected. Maximum true relative residual 9.935e−15,
physical relative 9.946e−15 and maximum 2.373e−10 W/m² (upper rounding).
Native audit closure 4.45e−16 K or less; 1,972 refinement rows passed,
maximum difference 0.001098 K or less. Cross-backend controls identical;
saved full-state separation ≤1.777e−15 K, 700 direct transport checks.
No inference of arbitrary long-history tolerance.

Both backends interrupted after four receipts, resumed in a fresh process
and re-entered complete with prior markers unchanged. Native re-entry
6.48 s; NumPy 6.38 s (final source 6.71/6.43 s). Preserve v3 incremental verification and independent
v2/v3 reading; inactive corruption can wait until restart/completion.
No cross-build resume. See [commands](command_catalogue.md) for private
cache, portable pair and independent inspection. Roll back by using the
pinned archive and original build in a separate clean root, never by
editing existing evidence. Local reproduction from the frozen source:
set OMP, OpenBLAS, MKL, vecLib and NumExpr thread limits to one; use
the retained `runs/e04e/` plan, freeze, build, instrument, screen, solve,
one, real, repeat, compare, cross and results scripts with **fresh**
destinations and corresponding revision pins. Receipts bind local raw
evidence; they are not portable data downloads.

[Native negatives](../../tests/test_e04e.py) and ASan/UBSan cover
out-of-range faces, projections and invalid layout, independent outputs,
false convergence and area weighting. [Numerical interfaces](../../tests/test_numerical_interfaces.py),
[CN cases](../../tests/test_higher_order_coupling.py) and
[paired checks](../../tests/test_paired_exchange.py) retain analytical,
matrix/factor, physical and cancellation-sensitive controls. ENG-014
reverified, not reopened; 19 verified, four open. Original audit intact.
Unchanged frontend lockfile reports DOMPurify and Vite advisories and
the existing bundle-size warning; no frontend change.

## Conditional throughput, not a long run

March integration seconds × 365.2425/31 per paired year, both hemispheres
and controls. Each range spans the two block medians, not confidence
limits. Assume unchanged iteration mix, CFL, monitoring and forcing cost.

| Years or members | E04d hours | E04e hours |
|---|---:|---:|
| 1 | 0.061–0.083 | 0.061–0.076 |
| 10 | 0.606–0.828 | 0.610–0.760 |
| 50 | 3.03–4.14 | 3.05–3.80 |
| 100 | 6.06–8.28 | 6.10–7.60 |
| 250 | 15.16–20.70 | 15.26–19.01 |
| 4 × 250 serial | 60.62–82.80 | 61.02–76.03 |

Reversed candidate March: advancement/probe 4.86/2.57 s, thermal
advancement/record 4.78/2.30, shared cell 1.35, monitor 1.65, remaining
coupling 1.13. Component medians need not sum. At roughly 26% thermal
advancement, even halving it yields about 1.15× integration by Amdahl.
The results give per-component projections. Add 12 outputs/year
(1.17–1.41 s each) and reporting, audit and transaction work separately:
March loop totals 22.64–27.74 s, about 75–92 h per 1,000 years at
12 such loops/year. Do not add integration again. Excludes initial
admission (2.71–2.84 s), restart, final history scan and extra refinement
(17.18–23.31 s integration per comparable February check). Profiled
prefix checks 2.65 s and accept 0.52 s over this short pair are not
long-history constants. Seven rather than five iterations increases
iteration-dependent work by 40%; host drift and output growth also matter.

No additional exact rewrite is justified before integrated qualification.
E04g could assess changed solver order or alternative accuracy contracts;
neither is adopted. **One next action:** E04f integrated requalification
with matched calibrated runs, explicit ordinary-month variability and
full physical, restart and history checks. Not begun.
