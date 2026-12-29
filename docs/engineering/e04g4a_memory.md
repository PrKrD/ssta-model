# E04g-4a · Less traffic in full-precision transport

30 December 2026 · **A, adopt.** The same native year took **170.57 → 160.46 s**
(1.063×, 5.9% less wall time; 507 → 538 simulated years/day extrapolated).
No decoded field or deterministic scientific record changed. The improvement
is in transport and reporting, not a faster CG solve. Smaller temporaries do
**not** establish a lower process memory requirement.

[Measurements and pins](e04g4a_results.json) · [E04f reference](e04f_integrated_qualification.md) ·
[Fidelity](e04g1_numerical_fidelity.md) · [Reporting](e04g2_diagnostic_overhead.md) ·
[Solver frontier](e04g3_implicit_solver.md) · [Roadmap](../../PROJECT_STATE.md#roadmap)

## Matched service

Parent 13369c9b867fcb3501882de6d7c3e0a1cd8ca23c, clean local and remote
main at admission; checked E04g-3 completion (659db5380895389b8fc48c8d52379cf82bafc30f420bfdb7df43f72b67ea3466),
7,555 products, live transitions and earlier annual histories. Separate
parent checkout and verified inputs; new source qualification tree
04e5add2d4748fa98978a0ecdba21720e6336131. Source and library identities
differ by design; see builds and verified in the measurements. Same
Apple M1, 16 GiB, >150 GiB free before runs, Python 3.11.6, NumPy 1.26.4,
Apple clang 14.0.3, -O2 -fno-fast-math -ffp-contract=off -dynamiclib -fPIC.
New build/load 0.769 s once; both use warmed pinned libraries in fresh
processes. Wall starts before package import, includes admission, journal,
writes, fresh February refinement, independent checks and final verification.
It excludes offline comparisons and compilation. Not E04g-3's experimental
solver clock, E04f's prefix comparison or an interactive benchmark.

Single-thread settings below. Battery throughout matched campaigns, no
thermal warnings recorded; uncontrolled scheduling. Exclude the AC profile,
power-transition a1, instrumentation and restart from matched wall comparisons.
Short order B A A B B A; annual A B B A. A = parent, B = retained combination.
Short includes February and ordinary March; both scopes include two February
refinements. Median ± median absolute deviation [range], seconds:

| Scope | A | B |
|---|---:|---:|
| Short wall, 3 each | 52.01 ± 0.35 [51.31,52.36] | 49.11 ± 0.35 [48.76,49.55] |
| Short integration | 30.47 ± 0.27 [29.94,30.74] | 27.54 ± 0.13 [27.41,27.74] |
| Annual wall, 2 each | 170.57 ± 1.40 [169.16,171.97] | 160.46 ± 0.87 [159.59,161.33] |
| Annual integration | 133.93 ± 1.40 [132.53,135.33] | 123.43 ± 0.63 [122.81,124.06] |
| Annual admission incl. import | 2.27 ± 0.10 [2.17,2.38] | 2.35 ± 0.10 [2.25,2.44] |
| Annual peak RSS, decimal GB | 2.482 ± 0.039 [2.443,2.521] | 2.411 ± 0.202 [2.209,2.613] |

![Annual costs and repeats](e04g4a_year.png)

### Ranked opportunities (annual medians)

| Parent integration rank | A → B, s | Interpretation |
|---|---:|---|
| 1 Implicit except record | 36.60 → 36.98 | CG, sparse matvec, line solves and projection; solver policy held fixed |
| 2 Advance except probe | 35.94 → 35.14 | Now includes conservative bin scatter |
| 3 Transport observer | 19.26 → 12.20 | Removed a face pass, not the independent budget |
| 4 Solver record | 17.30 → 13.63 | Sorting and diagonal access |
| 5 Other coupling | 8.60 → 8.82 | Small dispersed work |
| 6 Stage monitoring | 8.45 → 8.73 | Keep full cadence |
| 7 Cell diagnostics | 7.79 → 7.93 | Keep independent reductions |

Compare **combined** transport 55.19 → 47.34 s (1.166×). Outside integration
36.63 → 37.03 s including about 13.3 s output. Transport-only short
(f00077c97da49319f36f926079240a31b6b7e7e7) took 48.98 wall, 27.93 integration,
10.33 transport and 3.84 solve reporting vs combined medians 49.11, 27.54,
10.47 and 3.10. One transport-only wall is not a ranking of the reporting
change. The combined year was measured, not inferred from component gains.

## What moved and why

![Kernel pairs and memory](e04g4a_memory.png)

North / south, real February endpoints, fixed control boundary for six-hour
probes, not a substitute for coupled forcing. Warm rotating batches (7,
20 calls, 2 intervals or 5 thermal calls per batch); two opposite-order
runs. Median of batch medians. Time and tracemalloc measured separately.
Full checked native RHS + accounting **824 → 713 / 1,122 → 1,060 µs**
(1.15× / 1.06×). South first pair regressed 1,134 → 1,149; reverse
1,111 → 972. Within the new build, bin fusion saved 74 and 73 µs south.
Whole transport interval **15.19 → 12.22 / 19.76 → 16.27 ms** (1.24× /
1.21×). No preview responsiveness claim.

- **Layout.** Of 101,520 nominal cells, 44,177 / 66,380 packed cells in
  1,210 / 454 contiguous index runs; maximum native index 100,765 / 84,168.
  91,277 / 133,979 faces, east first 45,286 / 66,792, openings 6,460 / 2,617.
  Signed 16-bit fails; even unsigned cannot represent south cells. Keep
  native offsets, counts, 6n ledger arithmetic and open-cell map wide;
  guard n and face count before signed int32 conversion (−1 exterior;
  use NumPy above the limit). Graph identity includes sparse openings.
  Keep structure of arrays: dense multiply/add 40 / 41 µs vs resident packed
  19 / 28, but gathering twice 85 / 128. Pack once per interval. C-order
  ravel gather 33 / 50 vs flat 101 / 151; scatter including copy 59 / 82
  vs 148 / 213. Transpose-and-flatten access proxy 80 / 97. Returned grid
  is a fresh C copy; no write into a temporary strided view.
- **Native screen.** Nine rotating batches of 20 raw call pairs, exact
  slopes, faces, rates, ledger and work on the sampled states. Parent
  734 / 1,017 µs; compact 702 / 970; plus scalar axis split 692 / 947;
  prepacked donor/axis 711 / 991; alternate limiter branches 707 / 973;
  restrict 688 / 945. Self-neighbours instead of mask branches 671 / 930,
  with fused bins 617 / 876. These are isolated screens, not annual
  qualifications. Retain explicit slope masks rather than depend on
  inactive stencil contents; no alias promises or extra donor table for
  marginal gains. No rolling grids, reordering or reciprocal multiplication:
  each slope already computed once, shared faces must retain left-before-right
  order, and no evidence warrants changed rounding. Keep portable C.
- **Passes.** MC masks, sign-dependent donors, prescribed face fluxes and
  open inflow/outflow unchanged. Scatter signed q×flux into two bins during
  reconstruction, independently of flux×(q−cell); complete the right rate
  pass after all left additions. Still two checked calls per RHS. Accounting
  finishes cell, vertical and repeated opening contributions. Independent
  physical audits still use retained evidence. Sparse q selection 8 / 3 µs
  vs boolean 57 / 34. No slope, boundary tracer, forcing or state is cached
  across stages. Areas, winter volume, support, connectivity and prescribed
  directions are fixed; matrix scaling is per constructed timestep system.
- **Traffic model.** With n packed cells, m faces, o openings, count four
  neighbour reads, three RHS cell-index reads per face, an axis stream
  and the old accounting reload of two indices, q and flux. Nominal
  32n+64m → 16n+12m bytes/RHS, treating axis as dense (subtract 8o for
  exterior faces); excludes common fields, stores, cached repeats and
  sparse boundary lookup. 18,960 RHS per hemisphere implies roughly
  254 GB fewer logical reads/year. Not hardware counters. The 32 MiB
  copy proxy sustained ~57 GB/s counting both sides. A packed float vector
  is 0.35 / 0.53 MB; graph array inventory excluding private fields
  15.90 / 23.51 MB before, 14.10 / 20.84 after, larger than reported
  64 KiB L1D and 4 MiB L2. This does not imply all arrays are hot or
  DRAM saturation. Access patterns, branch costs, checked dispatch and
  reductions matter. Candidate short cProfile: 8,544 RHS wrappers 6.52 s
  cumulative and accounting 1.92 s inside 11.24 s transport; about 2.8 s
  outside those wrappers. Timings include ctypes, not pure C. No privileged
  counters. Do not sum nested profile rows or compare AC to battery.
- **Ownership.** Net static saving 16n+12m−8o = 1.75 / 2.65 MB per grid
  after the private opening map. Conversion proxy 93 / 117 µs paid back
  within one interval. Keep 40n private bytes (1.77 / 2.66 MB) resident
  per warmed grid instead of reallocating; first 2n borrowed only during
  the step, reset before use and released even on error. With two advection
  grids per hemisphere, 3,388 avoided work allocations (~7.49 GB requested,
  not committed or copied). New 48n ledger and independent end states
  every interval. Warm traced peak 8.72 → 6.92 / 12.66 → 9.93 MB.
  Empty allocation/release ~0.21 µs vs zeroed 15 / 21; RK out buffers
  44 / 65 vs 46 / 68 µs did not justify lifetime complexity.
- **Thermal.** March control and B0 and February fine probes use five
  solves per runner. Projection/expansion ~80–100 µs, exchange ~0.4–0.5 ms,
  B0 weighted tails 4.22 → 3.32 / 4.99 → 3.97 ms. Tens of thousands of
  unequal-weight ties make unstable permutations material. For finite
  nonnegative binary64 without a sign bit on Darwin arm64 NumPy 1.26.4,
  sort unsigned views (no cast); matching permutations on eight sampled
  states per grid and exact tails across the year. Other platforms, signed
  zero and unsupported values keep float keys. This is measured equivalence,
  not a general tie-order guarantee. Reuse gathered weights and cumulative
  buffer; traced peak 2.38 → 1.90 / 2.77 → 2.22 MB. Cache diagonal
  extrema per matrix, read only the maximum-residual cell's diagonal.
  Keep fresh physical face and algebraic residuals.

## Scientific decision

February 2008–January 2009, historical gamma 16.072239642825945 W m⁻² K⁻¹,
fixed winter H, matched forcing, masks and wet-pairs-v2, unchanged MC
SSP-RK2, production split, line-preconditioned CG 1e−14 absolute floor zero,
full service. Independently inspected all 15 histories. Four years each:
48 transactions, 50 cases, 6,552 monitor rows, 3,160 solves, 88,815,376
decoded entries. Fresh-process stop after February then resume March:
8 transactions, 10 cases, 46,108,016 entries. Exact finite float bits,
same missing support, coordinates, tendencies, budgets, thermal tails,
monitors and refinement rows against E04f; not identical file bytes.
Exclude only bound implementation identities, timing and restart cache
reuse. No evidence migration. Control, B0 and B0−control area/volume RMS,
relative RMS, bias, maxima, all error percentiles, growth, heat differences
and sensitive-region discrepancies are zero by pointwise identity.
Maximum absolute-face CFL 0.24117, inward 0.12362, relative transport
residual 3.02e−15, physical residual 9.60e−10 W m⁻², algebraic relative
9.99e−15. No thresholds changed.

E04g-1 frontier on matched annual medians favours B for both runtime/error
and runtime/RSS; RSS ranges overlap and B has the highest single peak.
Treat RSS as unresolved, not a capacity saving. Extra resident work nearly
cancels the graph saving. Select on exactness, repeatable elapsed benefit
and simpler hot loops. ENG-014 evidence only; 19 verified within scope,
four open. No long-run climate or cross-platform bitwise guarantee.

## Reproduce

Use the [catalogue](command_catalogue.md) for verified real inputs and native
admission. In each clean checkout use a fresh branch directory (base for
parent, full for this revision), with the installed environment and script
paths from this revision. Preserve E04f and original manifests.

```sh
export OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 OMP_NUM_THREADS=1
export VECLIB_MAXIMUM_THREADS=1 NUMEXPR_NUM_THREADS=1 MPLBACKEND=Agg
root="$PWD"; export PYTHONPATH="$root/src"
export E04G4A_ROOT="$root/runs/g4a-replay"
d="$E04G4A_ROOT/full"; mkdir -p "$d"
python -B -c 'from pathlib import Path; import json,sys; from ssta_model.prospective import native; d=Path(sys.argv[1]); k,_=native(d/"cache",None); (d/"pin.json").write_text(json.dumps(k.implementation))' "$d"
python -B experiments/e04g4a_profile.py full
python -B experiments/e04g2_bench.py "$root" "$d/year" full annual
python -B experiments/e04g4a_compare.py "$d/year" "$manifest_sha256" --annual
python -B experiments/e04g4a_figures.py
python -m pytest -ra tests/test_e04g4a.py
```

Supply the externally recorded manifest SHA-256. For parent use base in
both tools, its own src and absolute script paths; compare annual metrics
from the matching checkout. Use short, profile or stop then resume with
the same output for restart (compare with --restart instead of --annual).
Figures use published JSON and write to runs/e04g4a. Summary arrays in
short, annual and screen_us are median, MAD, minimum, maximum; profiles
are calls, self and cumulative seconds. Times stores individual seconds
and bytes; probes use µs and traced bytes. Local runs/e04g4a retains raw
screens, host snapshots, builds, checks and before-images. No retirement.

Local checks: 11 focused, 791 targeted and 1,493 full-suite passes;
12 unchanged evidence skips and one existing Starlette warning. Ruff
lint and formatting passed (651 files); frontend build and 77 tests
passed. Both figures visually inspected. The [focused tests](../../tests/test_e04g4a.py)
cover wide indices, map mutation, signed zero, ties, aliasing, strided
input and poisoned scratch after failure; existing E04c/d tests replay
MC stages and ledgers independently.

**Immediate recommendation: E04g-4b.** Investigate precision of high-volume
transient transport storage first, keeping a float64 comparison and checking
limiter transitions, cancellations, residual tails and conservation. No
precision experiment here. Compiler changes, joint qualification, timestep
and lightweight solver combinations remain deferred as in the roadmap.
