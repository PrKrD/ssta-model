# E04g-4c · Paired faces beat relaxed arithmetic

30 December 2026 · Single-core arithmetic investigation, not production
qualification. [Measurements](e04g4c_results.json) · [preceding precision
study](e04g4b_precision.md) · [strict implementation](e04g4a_memory.md).

**Carry the strict two-lane transport path (stream) forward.** It matched
all 88,815,376 decoded E04f entries including coordinates, tendencies and
refinements. It saved 3.41 s per full-service year on this host. Cached
reciprocals bought another 0.97 s at median, less than stream's observed
MAD, and changed rounding. Neither warrants a new default. The important
gain came from processing consecutive incidences together and vectorising
the observer, not from relaxing IEEE assumptions.

## Matched service and separation

The reference is the E04g-4a native binary
999eeb6f187e772f519ecc4775d81e6d46f38f0889a1c1460b90fe32a53ec0c7
in the same [trial harness](../../experiments/e04g3_bench.py) as each
candidate. It uses cc -O2 -fno-fast-math -ffp-contract=off -dynamiclib
-fPIC. Numerical anchor: [uninterrupted native E04f](e04f_results.json),
manifest d0355b747565f8ac92442c5202493caf79af95b76938fc1bf9962aeab9d795f8.
February 2008–January 2009, both hemispheres, thermal control then B0
(L0), February half-day samples and quarter-day refinement. Annual24,
fixed winter H, γ 16.072239642825945 W m⁻² K⁻¹, wet-pairs-v2, MC MUSCL,
SSP-RK2, CN/ABA, original timesteps, boundaries and line-preconditioned
CG (rtol 1e−14, atol 0), full E04g-2 reporting. No reduced solver or
diagnostic service. No comparisons of wall time across historical campaigns.

- [Build and admission](../../experiments/e04g4c.py): each variant gets
  its own objects, driver expansion, vectorisation remarks, disassembly
  and library. Architecture, host, compiler, flags, header, guard and
  recorded file hashes checked before use. Build inventory and experiment
  source digests accompany the full admitted inputs in trial.json; same
  identity and hashed endpoints required on restart. The legacy
  experimental_solver provenance tag names the trial, not a change to
  the linear solver: thermal=ref and solve records establish the algorithm.
- No fast flags on link, no LTO, no fast startup object. Only libSystem
  externally linked in reference and candidates. Separate strict
  [guard](../../experiments/e04g4c_guard.c), strict ledger object,
  unmodified thermal and Python audits. FPCR zero and smallest positive
  normal times ½ = 1.1125369292536007e−308 before/after; no evidence of
  flush-to-zero or process rounding changes. Separate process per trial.
  New experimental states explicitly say accepted=0, experimental=1,
  acceptance=not a production history. The [writer](../../src/ssta_model/monthly.py)
  and [audit](../../src/ssta_model/monthly_audit.py) distinguish them from
  production. No acceptance journal. Historical readers and original
  bytes remain available at their recorded revisions. Only those status
  attributes are reconciled in memory for E04f bit comparisons.
- Check authenticated graph, valid positive volumes and finite fluxes,
  then strict tracer and boundary checks each stage. Scan slopes, faces,
  tendencies and populated bins outside experimental code. Whole-unit
  relaxed builds never calculate physical bins: recompute from shared
  faces under strict flags. Explicit intrinsics keep bins in strict
  arithmetic. Separate NumPy signed bins and endpoint reconstruction,
  cell quadrature, source energies, boundary imports, physical fluxes,
  true algebraic residuals, support, CFL, monitors and refinement retained.
  Evaluation records original failures rather than accepting a failed run.
  [Trial stops](../../experiments/e04g3_solver.py) include nonfinite or
  runaway states (>10 K), solve maximum >100 W/m², stage ratios above
  1e−10 A or 0.1 B and monthly imbalance above 0.1. Independent hard
  checks can stop earlier. These are not new scientific thresholds.

## What actually vectorised

Apple M1, 16 GiB, macOS 13.7.8, Apple clang 14.0.3
(clang-1403.0.22.14.1), arm64-apple-darwin22.6.0; sysctl confirms NEON
and FP16. 128-bit Advanced SIMD: two doubles or four singles, not a
general indexed gather/scatter machine. Python 3.11.6; one thread for
BLAS, Accelerate, OpenMP and NumExpr. All 23 trial snapshots on AC, no
thermal or performance warnings. Not pinned to a core. Pressures, load
and compiler logs retained locally. Individual build incl. driver probes
0.29–0.52 s (stream 0.36 s), libraries 33,620–33,684 bytes; not an
instruction-cache measurement. Compilation outside run time.

[Kernel screen](../../experiments/e04g4c_screen.py): real February endpoint,
warm-up then nine rotating, reversing batches of ten. Median µs including
typed calls, graph bounds and ledger. Candidate scans included, reference
has its original checks. Strict wrapper is a cost control, **not** the
production denominator. Separate RHS timings in JSON exclude ledger
execution; those aren't interchangeable when binning moves. Static counts
include vector setup such as fneg; not dynamic operations or counters.

![Compiler timings and actual vector instructions](e04g4c_kernels.png)

| Variant | North / south µs | Driver and instruction evidence |
|---|---:|---|
| ref | 1134 / 1537 | Scalar MC, face scatter and account; final division width 2, interleave 4 |
| strict / scalar | 1337 / 1828; 1336 / 1847 | Same O2, then disable loop and SLP vectorisation: four packed fdiv sites disappear |
| o3 / unroll | 1327 / 1819; 1332 / 1827 | O3, then -funroll-loops; same vector counts and no clear gain |
| native / m1 | 1332 / 1826; 1342 / 1826 | -mcpu=native and -mcpu=apple-m1 both resolve to default apple-m1 |
| standard / contract | 1377 / 1826; 1380 / 1835 | -ffp-contract=on / fast: both 2 fmadd, 1 fmsub in RHS |
| select / assoc | 1396 / 1855; 1372 / 1835 | No errno, ignore signed zeros and allow reciprocals / signed-zero and trapping relaxation plus reassociation; fdiv remains |
| fast | 1365 / 1814 | -ffast-math implies finite-only, approximation, reassociation and fast contraction; 3 fmadd, still fdiv |
| fused / inverse | 1334 / 1826; 1337 / 1826 | Explicit rate FMA only / precompute 1/V, remove fdiv |
| branch | 1559 / 2213 | Compare signs instead of product; slower, differs on underflow |
| observer / neon | 1266 / 1717; 1228 / 1654 | Disjoint scratch + width-2 account; then paired x/y MC |
| pairs / stream | 1096 / 1446; 1059 / 1399 | Also pair shared faces; then pair second right update |
| cached / quick | 1058 / 1392; 1082 / 1423 | Stream × reciprocal; then narrow MC arithmetic only |
| narrow | 1246 / 1688 | Two single lanes with conversion, no paired faces |
| nr1 / nr2 / nr3 | 1231 / 1657; 1241 / 1670; 1232 / 1650 | NEON estimate plus 1–3 reciprocal steps, scalar odd tail |

All requested variants in the matrix compiled. O3 strict unless otherwise
specified; full flags, hashes and counts in build.builds. Clang's loop
report cites unknown trip counts on early exits, unresolved scatter
bounds and unprofitable reductions. MC uses scalar comparisons and
fminnm, not a libm call. The [NEON implementation](../../experiments/e04g4c_simd.h)
gathers neighbours explicitly, selects masked slopes and upwind signs
in registers and processes two consecutive valid incidences only. No
overlapping same-bin writes, axis crossing during reconstruction, padded
loads or reassociation of left then right sums. Scalar breaks, open faces
and tails. Account uses disjoint work and sum buffers, width 2 interleave
1; sparse duplicate openings still scalar. Stream has 33 vector FP
instructions in RHS and 12 in account versus 5 and 0 in strict.

[Coverage](../../experiments/e04g4c_faces.py): 44,177 / 66,380 cells,
91,277 / 133,979 faces including 6,460 / 2,617 openings. First-pass
pairing 91.63 / 97.62%, second 95.41 / 98.67%. Filling inactive grid
points would visit 2.30 / 1.53 times the active slots for little remaining
coverage; no dense padding or new packing. Stream 11.61 / 10.44 ns per
face (23.98 / 21.08 per cell), 1.070 / 1.099× ref. Separate finite scan
195 / 287 µs; not subtracted. Reciprocal preparation 13.6 / 19.7 µs and
8 bytes per active slot per grid instance. Same double workspace otherwise.

Thermal scatter and mapped reductions stay scalar; contiguous final
subtraction vectorises 2×4. NumPy reductions, SciPy CG, sparse products
and external BLAS aren't rebuilt by these flags. No reason to expose
those verification paths to relaxed arithmetic. The observer alone cuts
about 5–6% versus the instrumented strict wrapper.

## Arithmetic and failure evidence

With (1+2⁻²⁷)(1−2⁻²⁷)−1, separate rounding gives zero, FMA the analytical
−2⁻⁵⁴. Explicit fusion changed RHS relative RMS by about 1.5e−16 and
February–March B0 NRMSE by 4.25e−16 without a clear speed advantage.
On 1,024 repeats of (1e16, 1, −1e16, 1), strict sequential accumulation
gives 1, reassociated and fast give 2,048, matching math.fsum on this
ordering only. Do not rely on that coincidence for heat accounting.
The fast finite probe still rejected Inf/NaN here despite driver assumptions;
it is not the guard. Same-sign 1e−200 slopes expose product underflow:
zero under reference semantics, nonzero under branch comparisons.
[Tests](../../tests/test_e04g4c.py) include signed zeros, nonfinite
values, odd support, mask breaks, weak and constant fields, binary64
cancellation and decoded status. No arbitrary volume floor was added.

FRECPE followed by one, two or three FRECPS/multiply pairs gave northern
relative RHS errors 1.98e−6, 8.77e−12 and 1.05e−16; southern 2.09e−6,
9.63e−12 and 1.02e−16. **nr1 and nr2 stopped** on independent cellwise
SSP-RK2 quadrature, before a completed coupled screen. Not instability
or mere bit mismatches. nr3 cost as much as ordinary vector division.
No estimate-only trajectory or promotion. Narrowing MC introduced
conversion overhead without four-lane throughput. Across twelve fixed
reference endpoints per hemisphere, no slope sign/zero changes, open
traces exact. Quick's maximum reconstructed bound excess 3.58e−9 /
3.45e−9 K (up to 2,579 / 4,395 faces above zero per endpoint) versus
3.47e−18 / 1.73e−18 K strict. This local monotonicity loss matters even
when integrated errors are small. These are sampled checks, not every
intermediate reconstruction.

## From two months to full years

Seven completed February–March screens (wall seconds): ref 75.84, stream
73.27, cached 72.85, quick 71.49, fast 74.44, fused 74.21, strict 75.17.
The apparent quick lead did **not** persist. Full years in table order,
then quick, cached, stream, ref in reverse. No profiler in timed years.
Wall includes setup, 50 cases, outputs, verification and input recheck;
not compilation, post-hoc fidelity, or a production journal. Median ±
MAD [range] in seconds, two observations except fast (one, compared
to first ref). RSS is process high water in MiB, not kernel allocation.
Years/day extrapolate identical headless jobs, not interactive latency.

| Policy | Wall | Speed | Integration | Setup | RSS | Years/day |
|---|---:|---:|---:|---:|---:|---:|
| ref | 239.49 ± 0.54 [238.95–240.03] | 1 | 190.66 | 3.88 | 1905 | 361 |
| stream | 236.08 ± 1.55 [234.53–237.63] | 1.014× | 186.75 | 4.22 | 1937 | 366 |
| cached | 235.11 ± 0.63 [234.49–235.74] | 1.019× | 186.31 | 3.89 | 1949 | 367 |
| quick | 238.65 ± 1.71 [236.93–240.36] | 1.004× | 189.60 | 3.88 | 2048 | 362 |
| fast | 247.88 | 0.968× | 199.09 | 3.89 | 2047 | 349 |

![Wall ranges and first-year decomposition](e04g4c_cost.png)

Ref exclusive integration seconds, ranked: implicit excluding recording
57.82, A excluding probe 53.94, solve recording 21.60, transport observer
18.15, other coupling 14.46, stage monitor 12.72, cell diagnostics 11.96.
Output separately 21.11. Stream cut A to 52.78 and observer to 15.08;
implicit remained 58.07. Fast moved work into strict accounting (observer
28.25); the total matters more than a faster isolated face pass. March
integration median across annual, short and cold replay was 14.74, 14.68,
14.22, 14.47 and 15.46 s respectively. The 0.36 s stream build is smaller
than one observed annual saving, but not a reason to compile at launch.
Little evidence for a reliable cached advantage over stream. Host noise,
small sample and order effects preclude strong speed rankings.

### Numerical consequences and frontier

[Comparison](../../experiments/e04g4c_compare.py) uses E04g-1 fields,
duration weights, area and fixed-volume support, sensitive regions and
Pareto implementation. NRMSE divides pooled RMS by the corresponding
reference RMS; contrast is B0 minus control. Controls were unchanged.
First-year results, including the separately sampled February B0 clock:

| Policy | Class here | B0 NRMSE | Contrast NRMSE | February NRMSE | Peak monthly B0 K |
|---|---|---:|---:|---:|---:|
| ref, stream | A | 0 | 0 | 0 | 0 |
| cached | B | 4.69e−16 | 1.07e−15 | 3.68e−16 | 2.44e−15 |
| quick | D | 5.71e−11 | 1.31e−10 | 7.96e−11 | 1.07e−9 |
| fast | D policy, B-scale differences | 4.74e−16 | 1.09e−15 | 3.57e−16 | 2.00e−15 |

![Runtime versus accuracy, seasonal growth and independent closure](e04g4c_errors.png)

Class A is observed bit equality, B numerical equivalence here, D exploratory;
nr1/2 are E at this service. No distinct C candidate justified retention.
Quick's area/volume RMS was 1.05e−11 / 8.81e−12 K, volume MAE
2.96e−12 K, bias −4.00e−15 K. Largest regional volume RMS in the Gulf
Stream; point maximum at 37.625°N, 288.125°E on 1 February 2009.
Terminal volume RMS 1.27e−11 K and heat difference −7.85e8 J.
Peak northern monthly volume p95/p99 1.75e−11 / 5.66e−11 K; minimum
pattern correlation 0.9999999999999997; fractional standard deviation
and variance changes ≤1.34e−12 and 2.68e−12. Original [comparison
scales](e04g4b_precision.md): NumPy annual 4.71e−16, three/two fixed
corrections 1.81e−6 / 1.33e−4, February timestep sensitivity 1.00e−4,
single LU 1.29e−6 and defect 5.13e−8 on that February clock. Neither
agreement nor those scales certify physical validity.

All completed years: no recorded original guard or refinement failures,
maximum absolute face CFL 0.24117, true relative algebraic residual
≤9.99e−15, independent physical maximum 9.60e−10 W/m², peak local
closure 3.654e−12 K, relative monthly imbalance ≤1.01e−14. Gross
volume-weighted B0 residual relative to absolute net tendency integrated
over the year 4.2567–4.2573e−14. Different from signed heat differences.
See years for both hemispheres, tails, regional errors, terminal states,
monthly curves and budgets. Local details retain full weighted fields.

Both first-run and paired wall/error fronts retain stream and cached;
quick is dominated, fast dominated on first-year B0 error. The paired
memory front also retains ref. Equal peak closure, solve maxima and guard
counts favour the shortest time mechanically, not greater physical
accuracy. The face-excess view uses fixed reference endpoints, not
breach counts. Stream is best exact and preferred interactive candidate;
cached is fastest conservative point. Quick is the fastest aggressive
annual option but misses local bounds without a repeatable advantage.
No case for retaining broad fast math over narrower transformations.
Keep these as opt-in research scripts, not a production dispatch matrix.

### Replay and reproduction

All five annual policies matched their own short runs (46,108,016
decoded entries each), fresh March from hashed February endpoints
(4,270,736 each) and all four annual repeats matched their first year
(88,815,376 each), including deterministic budget, region, monitor and
solve checks. No hidden arithmetic state crosses restart. No century
or cross-processor guarantee. Results arrays for checks are min, median,
MAD, max; microseconds arrays are median, MAD, min, max.

Verified parent bffffd8b38335e58aa98bf274e11ceaa12233dd2,
[E04g-4b](e04g4b_precision.md) completion SHA-256
47811b8944a1b2bfe28620668ead337e7cc1e5a162597ad6a96fcce74dbd4eab
(11,297 products), transitions and reference pins before proceeding.
Qualification tree 5b8427c78ed8aeb2d0493e9d2f0169f1fbca2c99 stages only
the two package status changes over that parent. New checkouts receive
new execution identities. Use [real inputs](command_catalogue.md),
original E04f history and E04g-4a full cache/pin. Use an empty
runs/e04g4c in a separate checkout with Apple Silicon and Apple clang;
else use the existing portable reference, not copied binaries.
Preserve partial failed trials. Run in order:

```sh
export OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 OMP_NUM_THREADS=1
export VECLIB_MAXIMUM_THREADS=1 NUMEXPR_NUM_THREADS=1 MPLBACKEND=Agg
python -B experiments/e04g4c.py build
python -B experiments/e04g4c_screen.py
python -B experiments/e04g4c_faces.py
trial() { python -B experiments/e04g4c.py "$@"; }
(
  for p in ref stream cached quick fast fused strict; do
    trial "$p" "s$p" 2 || exit 1
  done
  for p in nr2 nr1; do
    trial "$p" "s$p" 2 || echo "failed s$p"
  done
) > runs/e04g4c/short.log 2>&1
# Confirm both specific quadrature stops before continuing.
(
  for p in ref stream cached quick fast; do trial "$p" "y$p" 12 || exit 1; done
  for p in quick cached stream ref; do trial "$p" "z$p" 12 || exit 1; done
  for p in fast quick cached stream ref; do trial "$p" "r$p" 2 "s$p" || exit 1; done
) > runs/e04g4c/annual.log 2>&1
python -B experiments/e04g4c_compare.py sref sstream scached squick sfast sfused sstrict yref ystream ycached yquick yfast aggregate
python -B experiments/e04g4c_figures.py
python -m pytest -ra tests/test_e04g4c.py
```

For host context record uptime, memory_pressure -Q, pmset -g batt and
pmset -g therm before each trial. Inspect generated -###, -Rpass and
otool -tvV files in matrix; use the reference flags with -S and
-Rpass{,-missed,-analysis}=loop-vectorize separately on muscl_kernel.c
and thermal_kernel.c. [Plot source](../../experiments/e04g4c_figures.py).
Historical results unchanged; ENG-014 scope unchanged. No promotion.

Local validation: 9 focused passes (standalone NetCDF import emitted a
NumPy size warning; decoded reference comparisons and round trips
succeeded), 811 targeted, 1,513 full passes with 12 unchanged skips and
the existing Starlette warning. Ruff lint and format passed (664 files);
frontend build and 77 tests passed. All three figures inspected visually.

**One immediate recommendation: E04g-4d**, not begun. Test stream against
unmodified float64 and guarded precision arms, keeping cached as a
sensitivity check. For E04g-6 preserve all four solver arms and the
Refine/Defect distinctions; measure live responsiveness separately.
