# E04g-1 · Numerical fidelity and Pareto calibration

**30 December 2026 · Outcome A, analysis only.** Keep the uninterrupted
[E04f](e04f_integrated_qualification.md) native year as computational
reference. The split is exact. Backend differences are at floating-point
scale; changing the February step produces much larger, spatially concentrated
differences. **No approximate mode or universal tolerance follows.**

[Results](e04g1_results.json) · [analysis](../../experiments/e04g1.py) ·
[fields](../../src/ssta_model/analysis/fidelity.py) ·
[history](../../src/ssta_model/analysis/fidelity_history.py) ·
[Pareto](../../src/ssta_model/analysis/pareto.py) ·
[controls](../../tests/test_e04g1.py)

## Reference and replay

Before editing, checked both E04f seals, all 8,809 completion entries,
prior live-document transitions, [push](https://github.com/PrKrD/ssta-model/actions/runs/52586331827)
and clean local/upstream main 601de0aec9533924a1d7c5dbae15292fa35f013c.
Completion SHA-256 a8da75b3795ae21e0618c87fee257fe15dcbfe9c7219e76fd4ba477612051933.
The annual source was **not** that commit: parent
2ccb4fc8c6d9ecd6de91f28583adfd7867995043, qualification tree
a350a9bec89f35a3ca53570aefd3fe013c9f38ab. Verified original files including
[configuration](../../configs/v04b_prescribed_subsurface.toml), compiler
identity and retained binary against pinned manifests. Both native roots
share the execution pin; split identity also requires its separate root
and restart evidence. The NumPy pin differs. All three passed independent
v3 inspection, 48 transactions each plus two refinements. Reconstructed
geometry, transport, exchange, initial conditions, forcing and input
fingerprints matched. No annual integration was run or copied.

Use the E04f analysis environment with plotting extras, editable installation,
original inputs, immutable histories and native cache in runs/e04f. From
the checkout root, with a fresh identifier:

```sh
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 MKL_NUM_THREADS=1
export VECLIB_MAXIMUM_THREADS=1 NUMEXPR_NUM_THREADS=1 MPLBACKEND=Agg
python -B experiments/e04g1.py replay
python -m pytest -ra tests/test_e04g1.py
```

This checks the [pinned authority](e04f_results.json) before using its
manifest hashes, compares decoded products and writes only new analysis
outputs in runs/e04g1/replay. The verified run (identifier verified) took
65.87 s including plotting, 1.172 GB peak RSS, about 1.2 MiB on disk;
not a model benchmark. Full per-time statistics are in eight local JSONs
as [seconds, summary] pairs. The tracked summary omits redundant zero
regional series for self and restart. Original evidence, plan, failures,
source transitions and publication records remain local. Historical
hashes refer to original bytes, not current documentation. New package
files change future execution inventories: never resume under another identity.

The pinned annual override, not the longer parent request, sets
[1 February 2008, 1 February 2009), 366 days, 732 half days for each
hemisphere and phase. Original 141 × 720 extratropical grids; spatially
varying fixed late-winter H; zero initial anomalies; Annual24 and Ekman
heating; thermal control and full B0, wet-pairs-v2 MC MUSCL/SSP-RK2,
paired exchange, matched control boundary and zero incoming subsurface
anomaly. Float64 projected CN/ABA, diffusivity 1000 m²/s, damping
**16.072239642825945** W m⁻² K⁻¹ (not 16), CG relative 1e−14,
absolute zero, maximum 500 iterations. No physics or policy change.

## Comparison contract

1. Bind both roots to independent pins and declare the intended difference.
   Require identical physical manifests. Here only the explicit backend
   comparison removes backend descriptors and native build metadata;
   refinement selects the embedded February branch, not another forcing.
   A changed implementation or service needs its own authenticated adapter
   and declared differences, not blanket removal of source or case records.
2. Require named temperature anomaly in K, exact dimensions, latitude,
   east longitude, calendar timestamps and elapsed seconds on both complete
   declared schedules. Compare every positive common time; no interpolation.
   Reject nonfinite active values, non-NaN exterior, invalid support or
   weights. Promote decoded floating fields before subtraction. An archival
   reader must separately validate geometry and units before using these
   functions. Missing required diagnostics fail this adapter; optional
   omissions are unavailable, never evidence of zero discrepancy.
3. For each endpoint use e = candidate − native, separately for control,
   B0 and (B0 − control) formed within each run. Original refinement
   records use the opposite sign. Weights w are active A (m²) or AH (m³);
   each cap footprint contributes once with its own weight, no extra solver
   degree of freedom. With M the normalized weighted sum, report M(e),
   M(|e|), √M(e²), √M(R²), their RMS ratio and 100 times that ratio.
   RMS reference ≤1e−14 K flags an ill-conditioned denominator (null,
   configurable arithmetic convention, not a physical limit). No pointwise
   percentages or “one minus error” accuracy.
4. Sort absolute error and each absolute amplitude stably; interpolate
   p95/p99 at cumulative weight midpoints with endpoint clamping. Report
   signed extrema and the largest |e| with time and coordinates (first
   stored tie; zero locations have no interpretation). Spatial correlation
   uses weighted covariance divided by population standard deviations;
   centred RMS removes bias. Report candidate/reference standard deviation
   and squared ratio. Constant or unresolved reference spread makes both
   ratios undefined; either unresolved spread invalidates correlation.
5. For pooled RMS use Σ(dt·w·e²)/Σ(dt·w) under the square root;
   NRMSE uses Σ(dt·w·R²) instead as denominator. Pool hemispheres by
   physical weights. A monthly endpoint represents its preceding calendar
   interval, not a monthly mean or continuous trajectory. February B0
   separately uses 58 positive 43,200 s samples against every second
   21,600 s sample, checking initial equality. Only month-end control exists;
   no fine control or intra-month contrast. Never pool detailed and monthly
   clocks together. Fields stream by slice, exact replay by product;
   only small scalar records grow with sample count.
6. Reuse [E03d scopes](../../src/ssta_model/analysis/refinement.py) and
   [site neighbourhoods](../../src/ssta_model/representative.py), including
   speed top decile, artificial boundaries, fronts, currents, rapid obduction
   and high latitudes. Gulf Stream denotes the existing five-cell-radius
   site override. Add [depth classes](../../src/ssta_model/analysis/fixed_layer_depth_audit.py)
   H <50 and ≥150 m, wet four-neighbour edges (periodic longitude;
   includes support edges, not coast alone) and active pole row. Skip
   empty and duplicate whole-domain masks, not cells within them. Regions
   overlap; never add them. Regional rows summarize B0 on the indicated clock.

## Calibration

| Comparison, both hemispheres | Area RMS K | Volume RMS K | Volume NRMSE ratio | Maximum K |
|---|---:|---:|---:|---:|
| Self and July restart, monthly | 0 | 0 | 0 | 0 |
| NumPy control, monthly | 0 | 0 | 0 | 0 |
| NumPy B0, monthly | 8.066e−17 | 7.263e−17 | 4.712e−16 | 1.887e−15 |
| NumPy contrast, monthly | 8.071e−17 | 7.269e−17 | 1.078e−15 | 1.887e−15 |
| NumPy B0, detailed February | 2.750e−17 | 2.207e−17 | 3.534e−16 | 1.110e−15 |
| Quarter-day B0, detailed February | 8.391e−6 | 6.267e−6 | 1.003e−4 | 1.097e−3 |
| Quarter-day contrast, 1 March only | 1.180e−5 | 9.049e−6 | 5.752e−4 | 1.097e−3 |

Self and restart also give zero on the detailed clock. Rechecked 50
product groups and 88,815,376 decoded values, including finite signed
bits, masks, coordinates, tendencies, deterministic ledgers, independent
audits and refinement rows. Exclude runtime measurements and restart
matrix reuse only; the original sealed comparator also checked increments
and receipt dependencies. No unexplained discrepancy.

![Two independently scaled error histories](e04g1_evolution.png)

Volume RMS at monthly endpoints increased from 3.97e−17 to 9.71e−17 K,
not monotonically. North/south pooled RMS 8.22/6.78e−17 K. Maximum
hemisphere-month RMS 1.22448e−16 K; peak cell at 58.125°N, 203.625°E
on 1 February 2009. Pooled volume bias −1.06e−18 K. Reference volume
RMS: control 0.17495 K, B0 0.15413 K, contrast 0.06744 K.
These are implementation scales, not a tolerance for different algorithms.

February refinement RMS rose from 2.15 to 9.05 µK, north/south pooled
10.18/3.12 µK. Mean volume bias +0.034 µK, ending +0.067 µK.
Peak 33.125°N, 135.125°E on 1 March. Northern final volume p95/p99
7.33/40.69 µK, correlation 0.999999995 and standard deviation ratio
0.99999635. No failed stability guard or evidence of runaway growth;
neither comparison establishes long-term stability.

![Regional error and normalized signal error](e04g1_signal.png)

Gulf Stream site RMS 96.3 µK, about 15 times the combined value;
northern strong currents 30.6 µK and Kuroshio 22.8 µK. At month end the
same control cancels analytically, but B0 RMS amplitude 0.10394 K versus
contrast 0.01573 K makes the relative discrepancy **0.00871% vs 0.05752%**.
Last-bit differences arise when subtracting decoded contrasts separately.
A small global error does not guarantee local fidelity or preserve a weak
signal. This is February sensitivity, not true error or an annual fine solution.

## Heat and numerical checks

ΔQ = 1025 kg/m³ × 3990 J/(kg K) × Σ(AH·e); also divide by wet area
and sum absolute cell contributions before cancellation. At the February
refinement endpoint ΔQ = +7.932e15 J versus 1.564e17 J absolute;
north/south +81.39/+5.13 J/m². Annual backend terminal −1.500e5 J
versus 5.499e6 J absolute. Do not equate direct differences with subtraction
of independently rounded O(10²¹ J) ledger totals.

![Selected budget differences and synthetic selection](e04g1_budget.png)

The JSON gives signed sums of monthly candidate minus reference energy
terms, normalized separately by the sum of absolute reference monthly
process totals (not gross cell activity). Boundary and vertical exchange
are alternate decompositions, not extra heat. February northern damping
−6.315e14 J, advective flux +1.098e15 J, obduction +3.812e15 J against
6.464e20 J gross. Diffusion +61 J; atmospheric −720896 J despite matched
forcing, consistent with accumulation roundoff. Northern budget residual
difference +1.419e7 J and integrated decoded numerical residual difference
+1.366e7 J are distinct. Annual backend atmospheric and Ekman differences
zero; export −121344 J north, −20496 J south. See reference and candidate
guard maxima in that order. Reuse the independent source, import, cell,
paired exchange and telescope checks in E04f, not just ledger closure.
[Constant tracer and closed content](../../tests/test_masked_advection.py)
are controlled tests, not inferred from forced annual evolution.

[E03d](e03d_representative_scale_qualification.md) and E04f retained
area RMS/p99/max refinement gates 0.005/0.01/0.05 K per scope/time;
[guards](../../src/ssta_model/monthly_audit.py) CFL ≤0.25 + 1e−12,
physical maximum ≤1e−6 W/m², physical relative, stage and advection
≤1e−10, whole-step relative ≤1e−8, independent cell closure <3e−13 K,
import and source relative <1e−12. Primary observed maxima CFL 0.241167,
physical 9.60e−10 W/m², true algebraic relative 9.99e−15; annual B0
residual sums −15.00 and −1.18 MJ. Existing matched single-step 8ε
bounds are not accumulated trajectory gates. No limit replaced.

## Selection and screening

The only baseline frontier point is native self (1×, zero error).
E04f single-thread M1 wall 298.668 s including 5.217 s prefix,
integration 231.367 s, output 21.629 s, peak 2.934 GB, 361.68 MB
written, 289.28 such years/wall day. Eleven ordinary loops separately:
97.46 s advancement, 79.54 s diagnostics, 12.42 s output, 0.61 s
acceptance, 6.63 s audit. Do not add nested scopes or treat acceptance
as an isolated checkpoint-write timer. NumPy 432.132 s, 2.407 GB peak,
361.64 MB is an unpaired anchor, not a replicated race. Split changes
service; refinement changes workload. No empirical approximate frontier.

Use timing with positive repeats and matched reference median. Speedup =
reference/candidate runtime; range holds reference fixed. Pass views a
mapping keyed by immutable candidate ID, with workload (including service),
scope, status, runtime, speedup, memory, area and volume NRMSE, maximum K
and contrast NRMSE. Supply regional errors as separate objectives to frontier.
Only exact or scientifically evaluable rows enter; failed, invalid, unstable,
insufficient and incomparable remain labelled. Minimize errors and memory,
maximize speedup; also minimize runtime and memory separately. No worse on
all and strictly better on one dominates. Exact ties survive, zero is real,
missing or nonfinite is not zero. Median fronts are descriptive: reverse
ambiguous orders within variability before selecting. Synthetic A/B/D
survive error–speed, B/D resources; C dominated, E unstable, F unscorable.
No toy point predicts performance.

Synthetic tests also double amplitude (correlation 1, variance ×4), swap
cells (−1 correlation), offset all by 3 K, localize 1 K in 100 cells
(0.1 K RMS), cancel ±1 K heat, and change 101 to 102 over control 100
(<1% B0 but 100% contrast error). Drift, weak signals, missing times,
bad masks, nonfinite values, failed audit and timing noise are separate controls.

- Freeze inputs, initial state, calendar, geometry, executable/build,
  thread counts, output contract and scientific purpose. Warm once; use
  three alternating matched pairs on the same powered host, monitor heat
  and background load, report median, MAD and range. Reverse order or
  repeat only when noise could change the decision. Separate startup,
  advancement, diagnostics, output/checkpoint, audit, end-to-end, peak RSS
  and bytes. A reduced service gets its own comparison, not a free speedup.
- Screen analytical cases and an ordinary month plus February risk cases
  before annual qualification. Reject corruption, support drift, instability,
  failed convergence or physical inconsistency. Compare implementation
  changes to roundoff and deliberate approximations to local timestep
  sensitivity and signal size. Investigate disproportionate regional
  errors, persistent bias or changed conclusions; these scales are prompts,
  not pass lines. Require full year, restart and joint retest for promising
  combinations; never multiply individual speedups.
- Reference retains all gates and exact restart. Equivalent optimisations
  need existing exactness where applicable and justified arithmetic bounds
  elsewhere. Accelerated science needs purpose-specific uncertainty and
  signal evidence; exploratory displays may trade cadence or resolution
  with explicit labels, not replace restart or scientific evidence.
  One year cannot establish multidecadal drift, low-frequency variance,
  persistence, autocorrelation, spectra, stochastic ensemble behaviour,
  observational agreement or preservation of scientific conclusions.

## Storage proposal

E05 only: inventory bytes by product and field, NetCDF encoding and JSON
overhead; compare lossless compression, chunking, layout, float32 archives,
scale-offset integer packing, controlled quantisation, selective retention
and online statistics. Measure write/read cost, storage and decoded errors
together. Separate restart precision from archives: reused states and controls
feed later calculations, so downcasting them changes the experiment. Require
integrated reproducibility, restart and downstream qualification. No conversion,
retirement or retention change here.

## Verification and decision

The first acceptance invocation correctly rejected unstaged package additions
against the Git inventory. Staging restored the match without any guard change.
Final local checks: 18 focused, 748 targeted, 1,450 full-suite passes,
12 unchanged skips, one existing Starlette warning. Ruff lint and format
passed (635 files); frontend build and 77 tests passed. All three figures
were visually inspected and reproduced byte-for-byte. Local logs and
publication checks are retained under runs/e04g1.
ENG-014 gains evidence only; 19 verified within scope and four open.
**One immediate recommendation: E04g-2 — diagnostic overhead, reporting
cadence and weighted statistics optimisation.** Not started.
