# E04g-4d · Full-precision transport and solver qualification

30 December 2026 · [Results and timings](e04g4d_results.json) ·
[Factorial driver](../../experiments/e04g4d.py) ·
[Historical driver](../../experiments/e04g4d_history.py)

**Carry D, strict Stream with reusable Direct LU64, forward.** On matched
battery blocks it took 96.95 s of integration against 140.76 s for a
freshly reconstructed E04f year: **1.452×, 31.13% less time**. It was
fastest in both blocks, met the physical criteria and reproduced native
Direct results exactly. It does not reproduce CG bitwise. A (Stream + CG)
is the exact choice. Keep R (native CG) as the reproduction route and
scientific default. C (native Direct) is the simpler near-equivalent choice
without NEON. No production dispatch or numerical policy changed.

## Decision and scope

The user closes computational mixed precision here. [E04g-4b](e04g4b_precision.md)
and [E04g-4c](e04g4c_simd.md) did not demonstrate repeatable end-to-end
gains worth the complexity, lost updates, local bound changes or residual
risks on this workload and hardware. Not a general conclusion about
reduced precision. Keep temperature, intermediate stages, transport,
coefficients, geometry, matrices, factors, solutions, heat budgets,
scientific residuals, reference and restart float64. Retain compact
integer indices. No new narrow, approximate, fast-math or timestep trials.
E05 separately examines float32 archive fields, scale-offset integer
packing, controlled quantisation, lossless compression, selective retention,
output frequency and downstream scientific fidelity. No archival change.

## Direct reconstruction and matching

The [E04f record](e04f_integrated_qualification.md) was verified before
timing. Historical H uses isolated Python, a separate local clone and
exact Git index, not a reconstruction from the current solver:

- HEAD 2ccb4fc8c6d9ecd6de91f28583adfd7867995043, qualification tree
  a350a9bec89f35a3ca53570aefd3fe013c9f38ab. Publication
  601de0aec9533924a1d7c5dbae15292fa35f013c differs in 19 files, though
  no package diff. Historical module origins checked in every process.
- Exact admitted execution and output manifest SHA-256
  d0355b747565f8ac92442c5202493caf79af95b76938fc1bf9962aeab9d795f8,
  including inputs, configuration, source inventory and loaded native
  implementation. Original pinned binary
  a7f42bb8f692e6d6ec5dd91e822c56d69454e4fb7d3627cee91160d60b382220.
  Each fresh year independently inspected as 48 v3 transactions, both
  refinements included, and matched 88,815,376 decoded reference entries.
  Short H is an intentionally bounded eight-transaction verified prefix.
- Contemporary parent 296a59c1b8194fdb6a8b05914411908bdfb2b52f;
  verified E04g-4c [CI](https://github.com/PrKrD/ssta-model/actions/runs/52695119643),
  completion 539d66138e6e8d63be0cb7d37eb0ba07ed2a42479c8e61d8c35d9a3a4945bc7f,
  8,953 products and all live transitions. Native binary
  999eeb6f187e772f519ecc4775d81e6d46f38f0889a1c1460b90fe32a53ec0c7;
  Stream and Cached use the exact [4c build inventory](e04g4c_results.json).
  Both original native builds used -O2 -fno-fast-math -ffp-contract=off
  -dynamiclib -fPIC. Stream/Cached RHS O3 strict, account O2 strict.
  Separate cold compile/load probes 1.336 / 0.760 s for H / native
  (same source/build keys, different binary hashes, not used for timing);
  Stream build previously 0.36 s. No compilation charged on cache hits.
- Apple M1 arm64, 16 GiB, 139 GiB initially free, Apple clang 14.0.3.
  Both environments Python 3.11.6, NumPy 1.26.4, SciPy 1.17.1,
  xarray 2026.9.0, netCDF4 1.6.5. Thread limits below. No core pinning.
  Per-launch load, pressure and power snapshots, no reported thermal
  or performance warnings. Battery does not imply a causal speedup.

Same 141×720 grids, both hemispheres, fixed winter H, zero anomalies,
Annual24 and original Ekman treatment, paired control and B0 with
matched control endpoints, zero incoming base anomaly, wet-pairs-v2,
MC MUSCL, SSP-RK2, CFL limit 0.25, CN/ABA, diffusivity 1000 m²/s,
γ 16.072239642825945 W m⁻² K⁻¹, density 1025 kg/m³, heat capacity
3990 J kg⁻¹ K⁻¹. February 2008 through January 2009, 366 days,
732 half-days per phase per hemisphere plus two February B0 quarter-day
refinements: 3,160 solves, 18,960 transport substeps. Original full
reporting, not daily or lightweight.

## Three annual blocks, two comparable timing regimes

Warm-up February–March: H R D B C A E (seconds 91.25, 73.40, 65.62,
69.59, 68.19, 69.21, 65.30). First annual block same order on AC;
E started on AC but February took 51.94 s and March just 9.31 s as the
host transitioned to battery. Retain that observation, do not mix it
with stable blocks. Second block E A C B D R H, then six fresh March
restarts, then H R D B C A E, all on battery. Primary estimates are
medians of those last two annual blocks, not independent climate years.
Two samples cannot establish a tight confidence interval.

| Run | Transport / solver | First wall | Battery wall, in order | Median ± MAD | Integration | Peak MiB |
|---|---|---:|---:|---:|---:|---:|
| H | E04f / CG | 279.15 | 180.42, 179.79 | 180.10 ± 0.32 | 140.76 | 2313 |
| R | native / CG | 240.62 | 151.34, 157.06 | 154.20 ± 2.86 | 122.90 | 2436 |
| A | Stream / CG | 230.58 | 142.54, 145.53 | 144.03 ± 1.49 | 112.80 | 2423 |
| B | Cached / CG | 224.81 | 143.35, 144.67 | 144.01 ± 0.66 | 112.47 | 2462 |
| C | native / Direct | 213.78 | 135.14, 136.31 | 135.72 ± 0.59 | 104.48 | 2666 |
| D | Stream / Direct | 197.36 | 128.24, 128.36 | 128.30 ± 0.06 | 96.95 | 2694 |
| E | Cached / Direct | 146.82 | 128.46, 129.80 | 129.13 ± 0.67 | 97.81 | 2722 |

![Direct timings, factorial and memory](e04g4d_speed.png)

**Do not equate the wall services.** Wall runs from admission through
completion after imports and before offline comparisons. H includes its
original checkpoint publication, dependency checks and final prefix scan.
Contemporary trials include setup, full integration, outputs, independent
validation, hashes and final input recheck but **not** a production
journal. Their setup also includes runner creation; H constructs runners
after admission. The 180.10/128.30 = 1.404 wall ratio (28.76% less)
compares those different services, not a like-for-like production gain.
Use common integration (all scientific advancement, observations and
in-step checks) for cumulative acceleration. Advance below is A excluding
probe + B excluding solver reporting, including setup inside B. Timings
are direct, not historical ratios multiplied together.

| From → to | Wall ratio | Integration ratio | Advance ratio |
|---|---:|---:|---:|
| H → R | 1.168 | 1.145 | 0.990 |
| H → A | 1.250 | 1.248 | 1.116 |
| H → C | 1.327 | 1.347 | 1.313 |
| H → D | 1.404 | 1.452 | 1.474 |
| R → A / B | 1.071 / 1.071 | 1.090 / 1.093 | 1.128 / 1.134 |
| R → C | 1.136 | 1.176 | 1.327 |
| A → D / B → E | 1.123 / 1.115 | 1.164 / 1.150 | 1.321 / 1.303 |
| C → D / E | 1.058 / 1.051 | 1.078 / 1.068 | 1.122 / 1.113 |
| A → B / D → E | 1.000 / 0.994 | 1.003 / 0.991 | 1.005 / 0.992 |
| R → D | 1.202 | 1.268 | 1.490 |

Speed = from/to; saved fraction = 1 − to/from. R → D saved 16.8%
trial wall. Stream saved 10.17 s under CG and 7.42 s under Direct.
That 2.75 s difference is comparable to R's MAD; no convincing cache
interaction. Both gains survive combination. Cached replaces division
by V with multiplication by an admitted, read-only 1/V. It costs
1.69 MiB and rounding changes for 0.02 s saved under CG and 0.83 s
lost under Direct. No case for it over Stream. Architecture-specific
pairing remains useful but optional.

## Integration and independent verification

[Shared harness](../../experiments/e04g3_bench.py), [solver](../../experiments/e04g3_solver.py)
and [transport](../../experiments/e04g4c.py) remain opt-in. R and C
require no SIMD library. Unsupported SIMD fails explicitly; select R/C
rather than silently changing policy. The 4c wrapper's extra post-RHS
scan existed for unsafe arithmetic. These two strict binaries need no
relaxed-code assumption. They use the normal typed ABI, checked extents,
non-aliasing, bounded indices, finite stage inputs, valid mask and boundary,
positive geometry, ordered independent bins and strict RK quadrature.
Static checks run at setup, not every face. Stream packs only consecutive
valid incidences, preserving left-before-right order, scalar breaks and
tails. Cached locks the original volume and reciprocal to one grid.

[Separate probe](../../experiments/e04g4d_probe.py), nine rotating batches
of ten real RHS calls, north / south median µs: original 592 / 817;
Stream 600 / 784 with the additional scan and 445 / 651 integrated;
Cached 569 / 797 and 469 / 655. Standalone scan 122 / 176; graph
reverification 5,348 / 7,753. No subtraction from measured times.
Strict scan and ordinary variants matched bitwise on the probe.
Every monthly endpoint reconstructed independently with the corresponding
control: identical NumPy shared faces, including openings; maximum bound
excess at rounding scale (3.47e−18 K for D). These samples do not certify
every intermediate face.

Original line-preconditioned CG64 rtol 1e−14, atol zero versus reusable
global sparse SuperLU, MMD_AT_PLUS_A, pivot threshold zero. Same area-scaled
CN system. Each runner owns a single matrix/factor pair; same-object
checks, read-only matrix arrays and monthly operator signatures guard
reuse. A different timestep uses its own runner. Direct reports no CG
status, tolerances or iterations (iteration count zero). The existing
line factor is still constructed. Direct preparation adds 1.47 s across
six systems, included in 1.59 s total matrix setup. Exported L/U and
permutations measured after timing: 175.00 MiB Direct vs 25.15 MiB line
factors, plus the retained line preconditioners for Direct. CSR systems
23.24 MiB, selected slopes, faces, work and ledgers 25.37 MiB; no extra
Stream packing. Not allocator totals. D RSS +258 MiB vs R. A has the
lowest contemporary median RSS, though the range overlaps R. Native CG
remains the most portable reference among these arms.

[Comparison](../../experiments/e04g4d_compare.py) uses the [E04g-1
method](e04g1_numerical_fidelity.md), exact masks, duration-weighted area
and volume pools, regional supports, detailed February and ordinary monthly
endpoints. Trial products remain explicitly experimental. Recorded
threshold excursions are fatal here, not waived for direct solves.
Source energies, independent physical residuals, transport imports,
polar support, budget, stability, refinement and true algebraic checks
retained. No solve rejections, threshold breaches or refinement failures.

| Against E04f | Volume NRMSE control / B0 / contrast | February B0 | Peak physical W/m² | Peak algebraic relative |
|---|---|---:|---:|---:|
| R, A | 0 / 0 / 0 | 0 | 9.60e−10 | 9.99e−15 |
| B | 0 / 4.69e−16 / 1.07e−15 | 3.68e−16 | 9.60e−10 | 9.99e−15 |
| C, D | 5.63e−14 / 1.78428e−14 / 1.42e−13 | 1.69e−14 | 8.63e−11 | 9.09e−16 |
| E | 5.63e−14 / 1.78421e−14 / 1.42e−13 | 1.69e−14 | 8.72e−11 | 8.80e−16 |

![Annual errors and sensitive regions](e04g4d_fidelity.png)

R and A each matched all 88,815,376 decoded E04f entries after checking
the different experimental status. R/A/B matched the original 4c trials;
C matched the retained 4b Direct implementation of the E04g-3
solver study. D matched C even in deterministic observer and solve records.
B−A and E−D volume RMS 7.22e−17 and 3.86e−17 K respectively, versus
2.75e−15 K D−A. The solver explains almost all D error. No indication
that Direct is physically worse: maximum independent relative residual
1.76e−15 vs CG 9.99e−15; peak local closure 7.00e−13 vs 3.65e−12 K,
monthly relative imbalance 9.58e−16 vs 1.00e−14, gross residual relative
to integrated absolute net tendency 1.43e−14 vs 4.26e−14. Maximum
absolute face CFL 0.24117. D B0 heat-budget residual difference summed
over primary months −12.99 MJ, distinct from terminal heat difference
−7.53 MJ.

D area/volume RMS 3.47/2.75e−15 K, volume MAE 1.61e−15 K and bias
−1.77e−17 K. Terminal RMS 4.25e−15 K; peak discrepancy 2.69e−13 K at
37.125°S, 304.125°E on 1 January 2009. Northern polar row worst regional
volume RMS 1.06e−13 K. Northern peak monthly p95/p99 9.55e−15/1.88e−14 K,
south 5.44e−15/1.44e−14 K. Minimum pattern correlation 0.9999999999999997;
fractional standard deviation and variance changes ≤4.45e−15 and 8.89e−15.
D and E overlap in the seasonal plot. Compare earlier NumPy annual
4.71e−16 NRMSE and February timestep sensitivity 1.00e−4. The reference
is a numerical anchor, not truth. One year does not establish climate
equivalence.

Every contemporary run matched its short prefix (46,108,016 entries),
both annual repeats (88,815,376 each) and fresh-process March (4,270,736)
plus deterministic diagnostics. Rebuild workspaces and factors, never
resume them. Only hashed February endpoints from identical trial policy,
source, compiler/build, architecture, solver, inputs, geometry and masks
are admitted. Cross-policy rejection covered by [tests](../../tests/test_e04g4d.py).
Cold March wall R–E: 13.65, 13.16, 13.01, 13.30, 12.72, 12.94 s.
R–E here means R, A, B, C, D, E. This is bounded restart evidence,
not a new production recovery implementation.

The exact Pareto rule retains A/B/D/E on wall or advancement vs B0 error,
A/B/C/D on wall vs RSS, all on wall vs setup and D alone on wall vs
restart cost. Short wall/error favours A/E. Tiny trade-offs (B over A
by 0.02 s, E over D in the fifth significant error digit) are not
selection criteria. Prefer D without reciprocals and C where architecture
or maintenance costs outweigh the 5.5% wall saving from Stream.

## What remains and what scales

![Component timings and projections](e04g4d_costs.png)

D exclusive seconds: transport 27.69, implicit 21.07 (12.75 linear),
solve reporting 13.33, observer 9.67, coupling 9.15, monitor 8.41,
cell budgets 7.62. Outside integration: output 13.14, independent case
audits 7.24, admission and preparation 2.53, remainder 8.45 including
refinement comparisons, state reads, hashes and final input verification.
No claim that all remainder is removable. H → D saved 7.87 transport,
15.26 implicit, 9.29 observer, 3.97 solve reporting, 5.00 monitoring
and 2.70 cell seconds, offset partly by coupling. Removing *all*
transport arithmetic could at most give 1.28× trial wall; removing all
implicit work 1.20×; even zero-cost observer and solve reports only
1.22×. These counterfactuals are not proposed audit removals.

Ordinary D integration 80.896 s for 337 days, 7.35 s/month or 30.0 ms
per runner half-day (2,696 steps). A vs D linear solves average 9.43 vs
4.04 ms over the full clock. At that mix 1.47 s incremental factor setup
amortises after roughly 272 solves across six runners, not necessarily
in a brief interactive session. No UI speed claim.

| Horizon | H integration h | D integration h | D illustrative service h |
|---|---:|---:|---:|
| 1 year | 0.039 | 0.027 | 0.036 |
| 10 | 0.363 | 0.246 | 0.310 |
| 100 | 3.63 | 2.46 | 3.09 |
| 250 | 9.08 | 6.15 | 7.72 |
| 4 × 250 serial | 36.32 | 24.61 | 30.86 |

Projections, not runs. Common integration scales eleven ordinary months
by 365.2425/337, plus full-year excess over 366 ordinary days once per
started decade (conservatively charging in-step setup each window).
D ordinary-only / annual-window 250-year bounds 6.09 / 6.72 h. Service
scenario separately uses 80.896 + 7.888 output + 4.595 audit per 337
days, one 2.526 + 1.591 s cold setup per member, 14.32 s extra per
decadal detailed window net of setup, and the 8.45 s unallocated remainder
once per year. No shared factors across members. Excludes additional
long-history publication, recovery and storage scaling; not a prediction
of century-scale production throughput.

## Reproduction

Use an empty runs/e04g4d, retained [input admission](command_catalogue.md),
original E04f native-annual and newcache, E04g-4a full cache/pin,
E04g-4b ydirect and E04g-4c matrix and comparison histories on the
recorded host. Build paths and source identities matter; never overwrite
evidence. Reconstruct the historical index, then copy only verified
scientific inputs by exact relative path, verifying SHA-256 on both sides.

```sh
d=runs/e04g4d
mkdir -p "$d"
git clone --local --no-checkout . "$d/history"
git -C "$d/history" checkout --detach 2ccb4fc8c6d9ecd6de91f28583adfd7867995043
git -C "$d/history" restore --source=a350a9bec89f35a3ca53570aefd3fe013c9f38ab --staged --worktree -- .
git -C "$d/history" write-tree
python -B - <<'PY'
from pathlib import Path
from shutil import copyfile
from ssta_model.data.scientific import verified_products
from ssta_model.file_identity import digest
for h in ("north","south"):
    for k,p in verified_products(Path.cwd(),h).items():
        target=Path("runs/e04g4d/history")/k
        target.parent.mkdir(parents=True,exist_ok=True)
        if not target.exists(): copyfile(p,target)
        assert digest(p)==digest(target)
PY
export OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 OMP_NUM_THREADS=1
export VECLIB_MAXIMUM_THREADS=1 NUMEXPR_NUM_THREADS=1 MPLBACKEND=Agg
run_block() {
  for tag in "$@"; do
    (uptime; memory_pressure -Q; pmset -g batt; pmset -g therm) > "$d/$tag.host"
    case "$tag" in
      *H) python -I -B experiments/e04g4d_history.py "$tag" || return 1 ;;
      *) python -B experiments/e04g4d.py "$tag" || return 1 ;;
    esac
  done
}
run_block sH sR sD sB sC sA sE
run_block yH yR yD yB yC yA yE
run_block zE zA zC zB zD zR zH rE rA rC rB rD rR
run_block wH wR wD wB wC wA wE
python -B experiments/e04g4d_probe.py
python -B experiments/e04g4d_compare.py sH sR sA sB sC sD sE yH yR yA yB yC yD yE aggregate
python -B experiments/e04g4d_figures.py
python -m pytest -ra tests/test_e04g4d.py
```

Keep z/w host conditions comparable. Observations in y,z,w order;
times min/median/MAD/max for z,w; probe µs median/MAD/min/max. Science
from y, reproduced in z and w. [Figures](../../experiments/e04g4d_figures.py)
inspected visually. All raw products retained locally. ENG-014 evidence
extended without changing disposition or historical records.

Local checks: 6 focused, 817 targeted and 1,519 full-suite passes;
12 unchanged skips, one existing Starlette warning. Ruff lint/format
(670 files), frontend build and all 77 frontend tests passed.

**One immediate recommendation: E04g-5**, not begun. Investigate operation
count and timestep trade-offs with D and the unchanged CG reference.
E04g-6 retains CG64, Direct LU64 and experimental three- and two-correction
float64 arms (incomplete solves, not reduced precision) for execution-mode
selection and actual interactive testing.
