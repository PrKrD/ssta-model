# E04g-3 · How accurately must the thermal step be solved?

30 December 2026 · [Measurements](e04g3_results.json) · [Screen](../../experiments/e04g3_screen.py) ·
[Solvers](../../experiments/e04g3_solver.py) · [Coupled benchmark](../../experiments/e04g3_bench.py) ·
[Tests](../../tests/test_e04g3.py)

**Keep production CG.** For E04g-6 carry forward global LU as the
near-equivalent option and three fixed corrections as the aggressive
research option. LU cut solve time 2.50× and wall time 1.10× with no
physical breaches. Three corrections gave 2.90× and 1.15× but violated
the original limits. Relaxed CG 1e−7 was the most conservative inexact
annual option by B0 RMS, not by physical residual or contrast. None of
these alternatives is promoted.

## One equation, different solves

The [thermal step](../../src/ssta_model/core/diffusion.py) projects to active control volumes.
Let D be diagonal summed area (m²), M diagonal summed area × winter H (m³),
C = 1025 × 3990 J m⁻³ K⁻¹, F = Σ area × applied flux / C (m³ K s⁻¹).
Positive flux heats. G is the positive [face Laplacian](../../src/ssta_model/physics/horizontal_diffusion.py)
(m³/s); each shared wet face transfers κ times face geometry times harmonic
depth times temperature difference, once with each sign. Cyclic longitude,
no diffusion across masks or external boundaries. A complete pole shares
one DOF, volume-weighted temperature and summed flux; partial caps are invalid.
R = D γ/C + Σ area × H × obduction rate. The second term is absent in control;
B0 has zero incoming subsurface anomaly, not zero outflow or zero transport.
The separate A operators still use matched half-day control brackets.

For reduced temperature T in K, M dT/dt = F − (G+R)T. With h in seconds,
K = M/h + (G+R)/2, x = D T_new (K m²), solve

    B x = b,   B = D⁻¹ K D⁻¹,
    b = D⁻¹ [M T_old/h − (G+R) T_old/2 + F].

Independent paired faces at the midpoint give E = C D⁻¹[M ΔT/h +
(G+R)T_mid − F] ≈ −C(b−Bx) in W m⁻². The unresolved increment has
scale h D E/(C M); this is not a bound on the evolved trajectory.
CG stops on its recursive norm, not this field. Fresh true norm, flux,
signed stage, month and cell checks answer different questions.

G has nonnegative difference energy. M/h is positive and R nonnegative;
congruence preserves SPD in exact arithmetic. Unscaled K is strictly
row dominant; B need not be. At half day the north has one non-dominant
row, south none; maximum stored skew 4.04e−28. Diagonal ratio bounds
κ₂ below, maximum absolute row sum divided by min((M/h+R/2)/D²)
bounds it above (ideal symmetric matrix): roughly 123,000–253,300 north,
345–394 south for B0. H spans 10.28–1213.21 and 21.37–559.53 m;
shallow or small cells change both response and scaling. Northern median
zonal/meridional off-diagonal conductance rises from 1.34 at 20–40°
to 138 at 80–90°. The 59,453/69,193 DOFs have 290,551/343,337 nonzeros.
Zero-pivot-threshold natural-order SuperLU on same-row blocks retains
the full diagonal. Only meridional off-block terms remain: their row
sum relative to the positive mass/relaxation diagonal is at most 0.0744
north, 0.0151 south. A quadratic-form bound gives preconditioned spectrum
within 1 ± that ratio, explaining fast CG and motivating fixed corrections.

Fixed geometry, κ=1000 m²/s, γ=16.072239642825945 W m⁻² K⁻¹, H,
obduction and h determine the operator, not weather or state. Reuse
already exists per stepper and method/interval with operator and matrix
checks. Don't reuse across hemispheres, control/B0 or half/quarter days.
Same physical case could share factors across forcing members; not tested.
No persistent predictor history. Reference is float64 CN, x₀ = D T_old,
line CG, rtol 1e−14, atol 0, cap 500. No change to MC MUSCL, CFL 0.25,
ABA, original split, depth, forcing or zero start.

## Experimental boundary

Verified [E04g-2](e04g2_diagnostic_overhead.md) at d8c39d71c19968c9cb2aae5c947c79d65b1c620e,
completion ec54ce50e0e68f329ab56015ba40f13a72ad2c6532b3998192191015fe945149,
both seals, [push](https://github.com/PrKrD/ssta-model/actions/runs/52600025956),
17 recorded histories and all three [E04f](e04f_integrated_qualification.md) histories.
The numerical anchor is uninterrupted native E04f, manifest
d0355b747565f8ac92442c5202493caf79af95b76938fc1bf9962aeab9d795f8.
New package qualification tree f115fc3f6414c9f984abdf88d65bd233c94ea013 on E04g-2;
use historical trees and exact pins, never substitute new source bytes.

Isolated trials use fresh directories, no production transactions, no
accepted flag, no production resume. The resolved case is the **reference**
configuration; experimental identity, actual algorithm, preconditioner,
tolerance or iteration count and null non-CG status are recorded separately.
A fresh experimental March continuation checks matching identity and both
February endpoint hashes per hemisphere, rebuilding all factors. Never
resume a partial directory. Original rejection flags, per-solve norms,
stage records, whole budget, cell failures and February refinement rows
remain available. No non-CG solve is certified as CG convergence.

Before running, fixed experimental stops at |T| > 10 K, |E| > 100 W m⁻²,
B-stage or monthly fractional imbalance > 0.1: generous runaway cutoffs,
not physical tolerances. Stop on nonfinite results, breakdown/CG failure,
advection, source, support, timing, independent ledger or tendency mismatch.
Allow finite violations of the original 1e−6 W m⁻², 1e−10 physical relative
and stage, 1e−8 monthly and scaled cell criteria **only here**, recording
each; retained closure with the numerical residual is not conservation.
The [production verifier](../../src/ssta_model/monthly_audit.py) still
rejects these. No change to reference acceptance, storage or scientific use.

## From profiles to candidates

Single-thread native runs, Python 3.11.6, NumPy 1.26.4, SciPy 1.17.1,
16 GiB Mac on AC, no recorded thermal warning in annual snapshots.
The E04g-2 175.68 s year is **not** the denominator. The fresh full
journal run took 281.25 s (220.48 integration, 60.58 implicit excluding
record, 28.88 solver record), with 48 verified transactions. Same library
as E04g-2. Host throughput changed materially; cause not isolated.
Both the production and matched experimental CG baselines reproduced
88,815,376 decoded elements each against E04f including coordinates,
tendencies and refinement. No extrapolation from historical speedups.

The isolated driver times admission through final input verification,
full observers, field output, refinement and independent audits; it excludes
imports before the timer, the production transaction journal and offline
comparisons. Baseline uses the original solver and same experimental
telemetry. Each year: 2 × (732 control + 732 B0 + 116 fine) = 3,160 solves.
229/2,915/16 reference solves took 5/6/7 iterations. Linear work averaged
15.03 ms/solve or 2.53 ms/iteration including startup. Ordinary northern
B0 median 14.07 ms, one 74.22 ms outlier despite six iterations every time.
Do not add linear time to implicit, or implicit to integration.

Instrumented warm March northern B0 replay (25 calls, separate from timings):
26.83 ms/step, 15.04 in CG including 10.41 in six line solves. Across the
step, eight CSR products cost 2.35 ms (initial, six directions, fresh check);
CG self 1.60 ms, array dot self 0.58 ms, reporting sort 6.32 ms.
Standalone probes: one reduction 0.127 ms, prepared RHS arithmetic with face
exchange 0.849, initial guess 0.025, base physical residual 0.880, algebraic
norm 0.358, expansion 0.125. Callback proxy <0.1 µs; not the opportunity.
One float64 vector is 0.48–0.55 MB; repeated vector passes and gathers matter.
Traced peak temporary allocation 7.15 MB, not process RSS. Operator signature
check ~11 ms **per admission**, not per iteration. Northern line construction
4.95 ms, factor 11.27 ms. Already amortised: all six reference setups 0.171 s.
See per-system exclusive and cumulative profiles; probes overlap and are not additive.

![Screen and stopping behaviour](e04g3_screen.png)

First actual thermal RHS after any A half-step for February and March,
both phases and hemispheres, plus both fine starts. Warm traced call then
five alternating-order timings without trace. Northern March B0 true relative
residual 0.0176 → 9.41e−5 → 6.72e−7 → 4.55e−9 → 3.34e−11 →
2.32e−13 → 2.21e−15. Starting February near unity takes seven iterations.
Median of system medians, with setup excluded:

- No preconditioner failed all five northern cases at 500. Jacobi needed
  238–339 iterations north versus 11–14 south. SPD block hybrids (principal
  longitude blocks poleward of 60–80°, diagonal elsewhere) achieved 10.68 ms
  at 75°, versus reference 15.83. Natural-order [CSC substitution](../../experiments/e04g3_lines.c)
  gave 13.00 ms with the same factors, not identical floating arithmetic.
  One diagonal predictor from the current residual saved one iteration
  south, none north (11.79 ms); no justification for saved inter-stage history.
- Global sparse LU with symmetric minimum-degree ordering took 6.19 ms.
  Before allocation, a 20 n log₂(n) separator estimate at 16 bytes/entry
  gave 302–356 MB/factor. Actual 4.32–4.40 million reported factor entries
  vs 0.29–0.34 million matrix entries, 0.31–0.57 s setup. Six factors add
  ~314 MB value/index payload vs ~23 MB copied line arrays; both retain
  original lines. Not an RSS prediction. Extra 2.27 s annual setup vs
  28.47 s saved solving suggests ~252 solves across six systems to break
  even, ignoring other costs. No benefit assumed for a cold, short preview.
- With compiled line substitution, CG at every decade 1e−14…1e−4
  dropped from seven to two worst-case iterations. At 1e−11/1e−9/1e−7/1e−4,
  worst isolated flux was ~1e−8/1.4e−6/1.9e−4/6.1 W m⁻². A combined
  1e−14 relative and 1e−6/C absolute 2-norm rule took 4–5 iterations
  (9.53 ms); it can ignore a whole tiny signal. Scaling both b and x₀ by
  1e−12 in March north gave zero steps and 4.38e−14 K error; zero input
  stayed zero. Tested 0.01×, 1× and −2× too. A relative target alone
  neither constrains local watts nor specifies accumulated heat.
- Fixed k = 1…8 Richardson updates x ← x + P⁻¹(b−Bx) avoid reductions.
  One/two/three cost 1.69/3.36/5.08 ms. Fourth and later were dominated
  in the isolated runtime–worst NRMSE view. Short coupled CG 1e−11
  passed physical checks (1.25e−12 K B0 RMS), but at 85.26 s lost to
  LU (77.13 s); CG 1e−4 lost on accuracy and time to two corrections.
  Short results include a warm-up (two corrections); ranks are descriptive.

## Full reporting: speed and consequences

| Method | Linear s (×) | Implicit¹ s | Record s | Integration s | Wall s (×) | Years/day² | Peak GiB |
|---|---:|---:|---:|---:|---:|---:|---:|
| CG 1e−14 | 47.50 (1.00) | 58.02 | 27.63 | 208.86 | 257.75 (1.00) | 335 | 2.58 |
| Direct LU | 19.03 (2.50) | 32.15 | 27.49 | 185.18 | 234.49 (1.10) | 368 | 2.69 |
| CG 1e−7 | 18.78 (2.53) | 29.59 | 27.99 | 182.18 | 232.04 (1.11) | 372 | 2.41 |
| Three | 16.40 (2.90) | 27.00 | 26.08 | 175.27 | 223.87 (1.15) | 386 | 2.48 |
| Two | 11.46 (4.14) | 22.47 | 27.13 | 182.16 | 233.50 (1.10) | 370 | 1.84 |
| One | 5.46 (8.70) | 15.74 | 25.73 | 162.70 | 210.35 (1.23) | 411 | 2.48 |

¹ Excludes solver record, includes linear solve and setup. ² 86,400/wall;
throughput conversion, not a sustained run. Admission/setup 3.73–4.34 s
before stepping across all six runs; factor construction inside
the first step. RSS includes allocator and output effects, not just factors.

| Method | Control RMS K | B0 RMS K | Contrast RMS K | Max B0 K | Max flux W/m² | Worst monthly fraction |
|---|---:|---:|---:|---:|---:|---:|
| CG 1e−14 | 0 | 0 | 0 | 0 | 9.60e-10 | 1.00e-14 |
| Direct LU | 9.85e-15 | 2.75e-15 | 9.58e-15 | 2.69e-13 | 8.63e-11 | 9.58e-16 |
| CG 1e−7 | 3.13e-7 | 6.89e-8 | 2.93e-7 | 4.63e-6 | 1.14e-2 | 8.31e-7 |
| Three | 3.45e-7 | 2.80e-7 | 1.51e-7 | 3.66e-6 | 1.17e-3 | 9.42e-7 |
| Two | 2.53e-5 | 2.05e-5 | 1.11e-5 | 2.73e-4 | 9.19e-2 | 6.85e-5 |
| One | 1.85e-3 | 1.51e-3 | 8.12e-4 | 2.14e-2 | 8.16e+0 | 5.04e-3 |

For each method the February–March replay matched 46,108,016 decoded
elements exactly; the separate March restart matched 4,270,736, including
signed bits plus deterministic budget, stage, regional, exchange, monitor
and solver records after excluding runtime/cache telemetry. Two corrections
restarted from their annual February prefix; the rest used the short run.
This tests reproducibility, not acceptance or production crash recovery.

The [E04g-1 frontier](../../src/ssta_model/analysis/pareto.py) treats
finite completed trials as evaluable, not qualified. The dotted lines
connect observed non-dominated points; zero is exact. All six lie on the
linear-time vs B0 NRMSE frontier. Two corrections, attractive in the short
screen, lost to three on annual wall and accuracy despite less linear work.
They gave 0.0919 W m⁻² peak flux. CG 1e−7 is dominated on contrast and
maximum error by three corrections. The practical knee is between LU and
three: moving to one saves only another 13.52 s and increases B0 RMS over
5,000-fold. No unique optimum across memory, strict closure and throughput.

![Annual cost](e04g3_cost.png)

![Annual frontier](e04g3_frontier.png)

The three March integration observations per method are from the short run,
year and fresh restart (cold factors). Screening order reversed for the main
years; LU followed the metadata repair and two corrections were added after
the short frontier. Reference median 15.94 s (MAD 0.05, 15.84–15.99);
LU 14.74 (1.17, 13.57–22.42); three corrections 13.59 (0.30,
13.29–14.56). Cold LU exposes setup sensitivity. Single wall observation
per year; e.g. 232 vs 234 s does not resolve a winner. Host variability,
cache state and measurement order limit small differences. The theoretical
ceiling from removing *only* reference linear work is 1.23× at fixed other
costs. Reference transport excluding observer 54.70 s, observer 29.40,
solver record 27.63, cells + monitor 24.68 and other work remain.
No observer removed; not a claim about interactive throughput.

![Regional errors, evolution and closure](e04g3_consequences.png)

The reference annual B0 and matched contrast RMS are 0.154 and 0.0674 K.
LU is effectively equivalent here, not bit-identical (E04g-1 native/NumPy
B0 difference ~7.26e−17 K). Its worst B0 error was at 37.125°S, 304.125°E.
All deliberate annual approximations fail the original solve checks; none
diverged or failed refinement. All retained the independent accounting
identity **including** unresolved heating. This is not a physical pass.

CG 1e−7 has lower B0 volume RMS than three corrections but larger maximum,
worse contrast, and a larger peak flux (0.0114 vs 0.00117 W m⁻²). Shallow
southern waters are its worst region. Three corrections concentrate in the
Gulf Stream (5.20e−7 K RMS; peak at 43.125°N, 300.125°E); northern strong
current, polar and rapid-obduction RMS are 3.24e−7, 1.66e−7 and 3.19e−8 K.
Detailed February B0 RMS 1.43e−7 K is below the ~6.27e−6 K timestep
sensitivity, not an acceptance test. Final combined B0 RMS 3.43e−7 K,
bias +1.57e−8 K, heat +1.86e15 J. Net change in signed B0 budget residual
−1.05e15 J. One correction instead reached 0.030 K monthly cell nonclosure,
8.16 W m⁻² peak, ~0.5% monthly imbalance, northern B0 p99 up to 0.00822 K,
variance change up to 2.33% and +1.04e19 J terminal heat error. Reject it
for physical use despite a minimum northern B0 pattern correlation of 0.999978.

A controlled equal-box check explains systematic error. With nondimensional
half-step damping a and exchange c, mode sign s = ±1 gives CN multiplier
r = (1−a−c(1−s))/(1+a+c(1−s)). Starting from the old state gives
rₖ = r + (1−r)[s c/(1+a+c)]ᵏ. At synthetic a=0.001, c=0.01 one
correction weakens common-mode decay by 0.99% and steepens opposite-mode
decay. After 732 steps the common-mode error per initial K is 0.00338 K
vs 3.28e−7 K at k=3. Stable does not mean unbiased; seasonal cancellation
cannot establish long-term equivalence.

## Verification

14 focused solver tests; 780 acceptance tests including those 14; 1,482
passed in the full local suite, 12 unchanged evidence-dependent skips and
one existing Starlette warning. Ruff lint and format clean (647 files).
Frontend built and 77 tests passed. These checks cover engineering
behaviour, not scientific adoption. Original documents and per-path source
hash transitions are recorded locally alongside the sealed trials.

## Reproduction and limits

Use the repository Python 3.11 environment with visualization extras, original
local inputs and verified native E04g-2 cache and pin. From the repository
root in a clean checkout with a **fresh** ignored runs/e04g3 directory:

```sh
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 MKL_NUM_THREADS=1
export VECLIB_MAXIMUM_THREADS=1 NUMEXPR_NUM_THREADS=1 MPLBACKEND=Agg
d=runs/e04g3
mkdir "$d"
cc -O2 -ffp-contract=off -fno-fast-math -shared -fPIC experiments/e04g3_lines.c -o runs/e04g3/lines.so
python experiments/e04g3_screen.py
python experiments/e04g3_profile.py
bench() { python experiments/e04g3_bench.py "$@"; }
bench fix2 warmtwo 2
for p in ref fix3 fix1 cg7; do bench "$p" "s$p" 2; done
for p in cg7 fix1 fix3 ref; do bench "$p" "y$p" 12; done
for p in ref fix3 fix1 cg7; do bench "$p" "r$p" 2 "s$p"; done
bench direct dd 2
bench direct ydirect 12
bench direct rdirect 2 dd
bench cg11 scg11 2
bench cg4 scg4 2
cp -R runs/e04g2/cache "$d/cache"
cp runs/e04g2/pin.json "$d/pin.json"
python experiments/e04g2_bench.py "$PWD" "$PWD/$d/production" full annual
bench fix2 yfix2 12
bench fix2 rfix2 2 yfix2
python experiments/e04g3_compare.py sref dd scg7 sfix3 sfix1 warmtwo scg11 scg4 yref ydirect ycg7 yfix3 yfix1 yfix2
python experiments/e04g3_results.py
python experiments/e04g3_figures.py "$d/results.json" "$d"
```

[Profile](../../experiments/e04g3_profile.py) · [CSC kernel](../../experiments/e04g3_lines.c) ·
[Comparison](../../experiments/e04g3_compare.py) · [Aggregation](../../experiments/e04g3_results.py) ·
[Figures](../../experiments/e04g3_figures.py). Do not use Python -O.
Two discarded harness starts: fine February initially received the half-day
endpoint instead of zero (initialisation rejected); direct LU had a null
CG status but the experimental checker expected zero (audit rejected).
Reran from scratch. Only the latter status check changed between the
non-direct and direct campaigns. The original source variant is sealed
locally. An earlier diagnostic pilot also reused an overwritten comparison
variable; none of those state errors entered the matched screen.

Annual endpoints use actual month durations; February detailed B0 uses all
58 positive half-day samples separately. [E04g-1](e04g1_numerical_fidelity.md)
weights each wet cell by area or winter volume, not by hemisphere count.
Series triples are volume RMS K, bias K, net heat difference J; distribution
summaries are extrema of individual volume-weighted samples, not pooled
quantiles. Timing vectors are min, median, MAD, max in seconds. Full local
details include p95/p99, pattern, variance, heat, signed budgets, location,
control and contrast by region. No observational validation, multi-decadal
claim or composite fidelity threshold. [Roadmap](../../PROJECT_STATE.md#roadmap):
E04g-4 next; no precision, integrator, lightweight or storage work started.
