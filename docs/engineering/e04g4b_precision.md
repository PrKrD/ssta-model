# E04g-4b · Where single precision helps, and where it costs accuracy

30 December 2026 · **Experimental result; no promotion.** The useful speedup
came from **reusing a global factorisation**, not from changing precision.
Median full-service time was 241.80 s for CG64, 212.62 s for LU64 and
212.09 s for LU32. The 0.53 s advantage of LU32 reversed on repetition;
every unrefined single-precision solve failed original physical limits.
For near-equivalent execution, LU64 remains the better research candidate.
For reference and ordinary execution keep E04g-4a CG64.

[Measurements](e04g4b_results.json) · [Reference](e04f_integrated_qualification.md) ·
[Fidelity](e04g1_numerical_fidelity.md) · [Reporting](e04g2_diagnostic_overhead.md) ·
[Solvers](e04g3_implicit_solver.md) · [Transport](e04g4a_memory.md)

## Precision map and selection

Annual24, February 2008 through January 2009, both hemispheres, thermal
control and B0, half-day ABA/CN plus quarter-day February verification,
wet-pairs-v2 MC MUSCL SSP-RK2, fixed winter H and historical
γ = 16.072239642825945 W m⁻² K⁻¹. No change to timestep, source grids,
boundary interpolation, masking, reporting, storage or scientific acceptance.
CG uses the original longitude lines, relative 1e−14, absolute zero.
All execution and diagnostic arrays are binary64 unless specified:

| Name / command | Narrow operation | What stays wide |
|---|---|---|
| CG64 / ref | None | E04g-4a reference service |
| LU64 / direct | None | Reusable MMD_AT_PLUS_A global SuperLU, zero pivot threshold |
| Store / store | Two stored slopes only | MC calculation, reconstruction and fluxes; short screen |
| MC32 / mixed | MC inputs after temperature subtraction, limiter calculation and slopes | Donor value, reconstructed face, product, rate and RK updates; CG64 |
| Face / face | MC32 plus stored faces including open boundary | Wide signed transfers; stopped in February |
| Packed / isolated | Resident tracer, volume, flux, boundary, slopes, face, rate, RK updates | Signed bins; original geometry for independent replay |
| LU32 / low | Float32 matrix copy, global factors, RHS conversion and triangular solves | Assembly, solution after promotion, physical residual and evolution |
| Refine / ir | LU32 plus one further LU32 solve for the wide residual | Residual and corrected sum |
| Defect / defect | One LU32 solve for b−Ax₀, x₀ = area × old temperature | Difference and accumulation into x₀ |
| Round / rounded | LU32 plus rounding B temperature to float32 before rescaling, MC32 transport | Wide carrier and A updates; no persistent correction |

No change to the production package. Trials explicitly opt into the
[E04g-3 driver](../../experiments/e04g3_bench.py) and [precision policies](../../experiments/e04g4b.py).
The resolved input manifest records the **base**, not a claim that the
trial ran the reference backend. Separate trial records bind policy,
adapter, solver, native source and binary; monthly provenance identifies
both precision choices. No transactions or production resume. The legacy
state-file attribute accepted=1 is required by the shared monthly reader
even for trials; it is **not history acceptance**. Trial identity and
evaluation (accepted=false, audit passed=false) govern these directories.
Never consume an isolated state file as an accepted scientific history.

## Timings and the empirical frontier

Apple M1, 16 GiB, 149 GiB free before runs; Python 3.11.6, NumPy 1.26.4,
SciPy 1.17.1. Apple clang 14.0.3, -O2,
-fno-fast-math, -ffp-contract=off, -dynamiclib, -fPIC. One thread, AC,
no thermal warnings recorded at annual starts. Fresh processes, warmed
binaries. Wall includes admission, setup, full monitoring, writes,
refinement reports, independent audits and final input verification,
not module import, compilation, journal or post-hoc comparisons. This is
the **same isolated harness** for every row, not the E04g-4a production
wall clock or an interactive benchmark. No competing test runs during
annual timings. Short order ref, mixed, direct, ir, defect, low, rounded,
face, store. First annual block ref, defect, ir, direct, rounded, low,
mixed; repeated finalists in reverse order. No speedup multiplication.

| Annual policy | Wall s: median ± MAD [range] | Integration s | Linear s | Peak RSS GB¹ | Years/day |
|---|---:|---:|---:|---:|---:|
| CG64 | 241.80 ± 2.96 [238.83,244.76] | 192.53 | 47.74 | 2.37 | 357 |
| LU64 | 212.62 ± 0.54 [212.08,213.16] | 163.66 | 18.78 | 2.32 | 406 |
| MC32 | 241.42 ± 3.37 [238.04,244.79] | 192.16 | 47.47 | 2.14 | 358 |
| Refine | 229.62 once | 180.99 | 33.99 | 2.16 | 376 |
| Defect | 224.20 ± 10.55 [213.64,234.75] | 173.88 | 18.42 | 2.25 | 385 |
| LU32 | 212.09 ± 1.69 [210.40,213.78] | 163.11 | 16.22 | 2.34 | 407 |
| Round | 213.94 once | 165.23 | 16.54 | 2.21 | 404 |

¹ Median of process peaks where repeated, decimal GB; not allocated factor
bytes. One or two observations cannot establish a capacity reduction.
The slower Defect repeat includes several unusually slow months and ~5 s
more transport than the first; keep it, cause unresolved. The short
February–March wall ranged from 67.29 (low) to 73.87 s (ref).
Rebuilt March continuation timings are not warm uninterrupted repeats.

![Component costs and first annual block](e04g4b_cost.png)

- **Algorithm effect:** LU64 2.54× linear, 1.137× end to end vs CG.
  **Precision effect:** LU32 1.16× linear vs LU64 but 1.0025× overall.
  First-block matrix setup (including reference line construction) was
  0.18 / 2.55 / 1.78 s for CG64 / LU64 / LU32. General admission ~3.75 s.
  Refine meets measured physical checks, but costs an extra solve and
  wide matvec. Its first year is slower than LU64 by 17.54 s.
- In the first LU64 year transport was 71.55 s (18.07 observer),
  implicit except record 31.78, solver report 21.17, monitor and cell
  work 24.36, other coupling 14.44. Outside integration ~48.78 including
  21.23 output. Even free linear solves would not remove these costs.
- E04g-1 nondominance on annual wall vs B0 volume NRMSE, maximum,
  contrast or worst regional RMS leaves **CG64, LU64 and LU32** in both
  the first block and the repeated subset. This is a timing frontier,
  not eligibility. LU32 loses its speed edge in the second block; LU64
  is the practical knee. Refine and MC32 are dominated in time/error.
  Including RSS can keep MC32 and Defect on the frontier, but the
  overlapping process peaks do not justify selecting on that basis.

## Numerical and physical consequences

Matched clocks, masks and interval weights from E04g-1. Volume NRMSE
is a ratio, not a percentage; the B0 and contrast RMS denominators
are 0.15413 and 0.06744 K. All 50 cases including refinements contribute
to guard counts. Error columns use the 12 main monthly endpoints per
hemisphere; February detail is separate.

| Policy | B0 NRMSE | Contrast NRMSE | Max B0 K | Peak physical W/m² | Rejected / 3,160 |
|---|---:|---:|---:|---:|---:|
| CG64 | 0 | 0 | 0 | 9.60e−10 | 0 |
| LU64 | 1.78e−14 | 1.42e−13 | 2.69e−13 | 8.63e−11 | 0 |
| Refine | 1.92e−12 | 3.30e−12 | 3.94e−11 | 8.27e−8 | 0 |
| MC32 | 5.71e−11 | 1.31e−10 | 1.07e−9 | 9.60e−10 | 0 |
| Defect | 3.88e−8 | 5.50e−8 | 1.75e−7 | 3.72e−4 | 3,160 |
| LU32 | 9.08e−6 | 1.66e−5 | 1.60e−5 | 2.33e−2 | 3,160 |
| Round | 9.08e−6 | 1.66e−5 | 1.60e−5 | 2.55e−2 | 3,160 |

![Precision frontier, growth and conservation](e04g4b_frontier.png)

The fresh CG baseline reproduced **88,815,376 decoded entries** against
native E04f including coordinates and tendencies. By comparison, earlier
NumPy B0 NRMSE was 4.71e−16; three and two fixed corrections gave
1.81e−6 and 1.33e−4 respectively. On the detailed February clock,
quarter-day sensitivity was 1.00e−4 vs LU32 1.29e−6 and Defect 5.13e−8.
These are comparison scales, not acceptance thresholds or climate skill.

LU32's area/volume RMS was 1.52/1.40 µK, volume MAE 0.724 µK, bias
−0.132 µK; control RMS 1.84 µK. Terminal B0 RMS rose to 2.20 µK,
maximum at 42.125°N, 164.125°E. Northern monthly volume p99 reached
10.13 µK. Even with minimum northern pattern correlation >0.9999999999,
variance shifted by up to 2.01e−5 fractionally. Round hardly changed
that drift. Defect cut volume RMS to 5.99 nK and terminal RMS to 7.83 nK.
The northern polar row had the largest regional volume RMS for all
thermal alternatives; Gulf Stream for MC32. See regional data for
Kuroshio, wet edges, currents, artificial boundaries, obduction and H
classes. Map colours are locally scaled; compare the colour bars.

![Terminal errors, weak forcing and update losses](e04g4b_space.png)

Original checks evaluate a **fresh float64 matvec** and independent
physical face differences, source energies, exchange pairing and actual
heat change. No numerical imbalance is assigned to a physical process.
Refine's worst true relative residual was 1.14e−12: it passed 1e−10
physical relative and 1e−6 W/m² limits, not a claim of CG convergence
to 1e−14. Defect/LU32/Round exceeded both solve limits every time,
the 1e−10 stage criterion 3,143/3,160/3,159 times, the 1e−8 month
criterion 10/49/49 times and the original scaled cell criterion in
all 50 cases. Maximum monthly local discrepancies 2.47e−6/2.13e−4/
2.11e−4 K. No February refinement failures among completed years.
Stable here does not mean physically accepted.

For main B0, sum each cell's monthly numerical residual × duration
× volume. Divide the signed sum by total active volume once (diagnostic
K per simulated year, not a trend); sum absolute cell-month energies
separately using 1025 × 3990 J m⁻³ K⁻¹. Cancellation inside a month remains.
LU32 gave −5.37e−7 K signed, 5.66e17 J gross (6.25e−6 of absolute
cell-month net change), vs Defect −1.52e−9 K, 5.92e15 J (6.53e−8)
and CG64 −1.85e−16 K, 3.86e9 J. LU32 annual signed budget residual
difference from reference −6.33e16 J is **not** its terminal heat
difference −3.58e16 J: subsequent physical tendencies also changed.
Polar-row mean absolute accumulated local imbalance was 31.4 µK for
LU32 vs 0.081 µK for Defect. Peak absolute-face CFL stayed ~0.2412.
Predeclared experimental stops retained E04g-3 bounds: nonfinite,
|T| >10 K, physical maximum >100 W/m², B or month imbalance >0.1,
A >1e−10, invalid graph, envelope or independent checks. No weakened
production reader or replacement thresholds.

## Precision inventory and isolated evidence

Ranges are nonzero absolute magnitudes on February endpoints and first
March B inputs; not annual extrema. The [screen](../../experiments/e04g4b_screen.py)
also captures control and February quarter-day systems. Raw range tuples
in the data are minimum, maximum and bytes. Fixed source fields, atmospheric
and Ekman increments, geostrophic transport, subsurface and paired
exchange terms, monitor weights and regional/heat reductions remain wide.

| Quantity | Observed span or scale | Risk |
|---|---|---|
| Tracer, slopes, tendency | 7.9e−7…1.17 K; 2.3e−8…0.324 K; 1.8e−26…8.95e−7 K/s | increment loss, limiter branches |
| Area, H, advected volume | 8.43e5…2.91e9 m²; 10.28…1213 m; 5.09e9…2.05e12 m³ | polar scaling, shallow response |
| Transport, divergence | 0.20…1.07e7 and 0.046…1.59e6 m³/s | cancellation, up/down sign |
| Atmospheric / Ekman | up to 90.1 / 188.3 W/m² | weak increments versus broad forcing |
| Scaled CN, area × T | entries 7.09e−16…1.51e−8; state up to 2.61e9 K m² | conditioning, tiny factor entries |

Float32 unit roundoff 2⁻²⁴ is not a state tolerance. Elementwise flux
conversion then wide divergence changed no sampled donor or exchange
sign, yet maximum relative divergence error was 1.26% north / 3.70%
south (p99 4.63e−5 / 5.09e−5); keep authoritative geometry wide.
Half precision cannot store these volumes or unscaled face transports
and would zero small matrix entries. Float16 round trip 253 / 386 µs
vs float32 19.6 / 25.4 µs. No low-width emulation, fast math or forced
SIMD. Native typed arrays, C float literals and fminf/fabsf/copysignf,
actual single SuperLU outputs, and NumPy stage dtype assertions verify
the execution path. No inference of vectorisation from byte counts.

### Transport

Seven alternating warm batches of 20 checked RHS calls including signed
bins, excluded from coupled timings. North / south µs: wide 877 / 1,219,
Store 867 / 1,213, MC32 899 / 1,267, Face 877 / 1,227, Packed 851 /
1,310. Packed speedup **1.03× / 0.93×**, not 2×. Slope + q + rate
storage fell from 1.79 / 2.66 MB to 0.90 / 1.33 MB; MC32 1.44 / 2.13 MB.
A single packed float32 multiply/add saved 13 / 18 µs, less than a
round trip. Converting a tracer each way logically reads/writes 24n
bytes (1.06 / 1.59 MB); resident packed probes exclude this cost.
Traced peaks in cost data measure transient Python/NumPy allocation,
not native allocator totals. Timing provides no evidence of a large
bandwidth or SIMD benefit.

No sampled zero/nonzero slope switches. MC32 nevertheless crossed adjacent
cell bounds at 2,579 / 4,130 interior faces by up to 3.38e−9 / 7.16e−10 K
vs wide ~1e−18 K. No coupled stage envelope failures; do not infer strict
local bounds from global extrema. **Face failed** first northern February:
independent interpolated control import mismatch 3.53e−10 relative
(limit 1e−12), ~9.73e10 J. Keep open donors and shared faces wide;
MC32 tests that placement. With packed products the gross local one-hour
rate discrepancy against wide flux balance was 1.99e−12 / 9.77e−13 K
volume-weighted, much larger than the signed −2.78e−14 / −1.12e−14 K.
No reason to expose this standalone path to production.

### Thermal precision

March B0 north / south, seven alternating batches of three solves.
Single line factors inside double CG 14.03 / 15.13 ms vs original
14.09 / 15.52 ms. Global LU64 5.77 / 6.13 ms, LU32 4.93 / 5.25 ms,
Defect 5.40 / 5.63 ms, Refine 10.27 / 10.83 ms. Extracted L+U arrays
including indices: 23.33 / 36.86 MB double vs 12.34 / 15.60 MB single;
1.90 / 3.03 million vs 1.48 / 1.88 million stored entries. Even the
smallest subnormal appears in U. Different fill after rounding means
this is not simply half-size storage. Annual extra estimates use SuperLU
reported nnz × value-plus-index width (314 vs 209 MB across six systems);
neither measure includes all allocator overhead. Retain the original
operator and line setup in both experiments.

E04g-3 estimated much worse northern conditioning (~123k–253k vs
345–394). On northern B0, LU32's own relative residual 2.29e−7 vs
2.39e−7 against the original operator. One wide correction reached
3.62e−13, two 2.79e−16, then stagnation near roundoff. Symmetric
diagonal scaling improved the first correction to 1.64e−13 but added
scaling and fill. South unscaled 1.33e−7 → 2.47e−14 → 1.18e−16.
Use fixed work, not an unattainable single CG tolerance. Defect avoids
rounding the entire old field: approximate the change, then add it wide.
This explains the much smaller annual error, not elimination of the
original guard failures.

### State and weak signals

[Update replay](../../experiments/e04g4b_updates.py) rounds each starting
value, adds the original increment wide and stores single. First March
probe, fixed February boundary: 156/528,960 north and 208/794,654 south
nonzero Euler increments vanished, maximum 5.36e−8 / 1.44e−8 K. Signed
mean rounding errors −7.11e−12 / +3.61e−12 K. Only 3 / 2 losses over
the complete A interval; none for B or ABA. Actual packed six-hour RK
lost 168 / 220 updates vs wide 0 / 12, maximum endpoint errors 1.94e−7 /
8.72e−8 K. In detailed February only one southern completed increment
was lost; no losses at monthly sampling. These clocks are not interchangeable.

Replaying twelve fixed monthly increments gave terminal unweighted RMS
1.51e−8 / 1.26e−8 K. Float32 high plus float32 error feedback with a
wide add reduced this to 3.44e−16 / 2.89e−16 K, but costs the same
state bytes as double plus conversions and needs **both** fields on
restart. Synthetic +2e−8 K at 1 K repeated 10,000 times disappears
entirely in single; feedback recovers 0.0002 K. Alternating signs cancel.
Neither is a century-scale forecast. Packed RK was not carried through a
year: lost updates, larger local residuals and no consistent throughput
gain. Round samples B-stage loss annually, not an all-float32 trajectory.

## Reproduction and limits

Verified clean parent 45d4f9cc3540a9985523c388519ab7a39e098b84,
E04g-4a completion SHA-256 0332e55e99733f6bab37b84c2161b1a575989f8a596d005db1d3dda40eaa7fc7,
5,982 products, live transitions and E04f pins before trials. Use the
[real admission instructions](command_catalogue.md), preserved E04f native
annual history and E04g-4a full cache/pin. Use a fresh checkout and empty
runs/e04g4b; never replace recorded evidence. Use the experimental driver
from this revision with the matched E04g-4a package. A new qualification
tree and binary receive their own identities.

```sh
export OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 OMP_NUM_THREADS=1
export VECLIB_MAXIMUM_THREADS=1 NUMEXPR_NUM_THREADS=1 MPLBACKEND=Agg
python -B experiments/e04g4b.py build
python -B experiments/e04g4b_screen.py
python -B experiments/e04g4b_updates.py
for p in ref mixed direct ir defect low rounded store; do
  python -B experiments/e04g4b.py "$p" "s$p" 2
done
# Expected independent boundary rejection; retain the partial probe.
python -B experiments/e04g4b.py face sface 2
```

Continue separately after confirming that specific stop:

```sh
for p in ref defect ir direct rounded low mixed; do
  python -B experiments/e04g4b.py "$p" "y$p" 12
  python -B experiments/e04g4b.py "$p" "r$p" 2 "s$p"
done
for p in mixed low direct defect ref; do
  python -B experiments/e04g4b.py "$p" "z$p" 12
done
python -B experiments/e04g4b_compare.py sref smixed sdirect sir sdefect slow srounded sstore yref ydefect yir ydirect yrounded ylow ymixed aggregate
python -B experiments/e04g4b_figures.py
python -m pytest -ra tests/test_e04g4b.py
```

[Comparison](../../experiments/e04g4b_compare.py) uses the E04g-1 masks,
E04g-3 weighted fields and independent audits. Annual and short summaries
include per-region and time details locally; published annual rows are
first runs, paired rows are medians, check arrays min/median/MAD/max.
March checks include an independently rebuilt cold start and are not
used for annual speed claims. Every annual policy matched its own short
run (46,108,016 decoded entries), then fresh March from hashed February
endpoints (4,270,736); all five repeats matched 88,815,376 each, plus
deterministic budgets, monitors, regions and solver records. No persistent
low-width factor or feedback crosses a restart. Serialization is float64;
promotion cannot restore lost bits. Local evidence remains under runs/e04g4b.
No historical edits, no change to ENG-014 scope or 19 verified / four open.

All 27 completed trials used the same package tree
94d08271b62596455d1fb5098e9fb230c513f581 and base native binary
999eeb6f187e772f519ecc4775d81e6d46f38f0889a1c1460b90fe32a53ec0c7.
See the [typed specialisations](../../experiments/e04g4b_native.py),
[focused tests](../../tests/test_e04g4b.py) and [plots](../../experiments/e04g4b_figures.py).
Local checks: 11 focused, 802 targeted, 1,504 full-suite passes, 12
unchanged skips, one existing Starlette warning. Ruff lint/format (658
files), frontend build and all 77 frontend tests passed. Inspected all
three figures visually.

**Carry forward:** LU64 for near-equivalent use, Refine for conservative
factor-memory qualification, Defect only as an aggressive research option.
For interactive research test Defect before raw LU32: dramatically lower
drift for a small first-block cost, no measured visual latency guarantee.
Neither passes original limits. Do not displace the four existing E04g-6
solver arms. Revisit compact slopes only with explicit bounds and a
demonstrable combined gain. **One immediate recommendation: E04g-4c**,
controlled compiler arithmetic and SIMD, not started here.
