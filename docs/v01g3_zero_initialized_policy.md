# V01-G3 — Zero-initialized numerical policy selection

## Application-specific decision

**Provisionally use one-day Crank–Nicolson / A–B–A Strang for the intended
zero-initialized V02 configuration, with its own same-policy matched control.**
Both one-day methods pass this February gate. CN/ABA has substantially smaller
errors and the fastest passing principal timing sample. The 0.031 s difference
from one-day BE is too small to establish a general speed advantage.

Three-day CN/ABA fails the Gulf Stream p99 criterion even from zero. Three-day
BE/ABA also fails and has broader North Atlantic errors. There is no support
for adopting either three-day policy for this application.

This does not replace the [V01-G2 signed-perturbation gate](v01g2_targeted_convergence.md):
quarter-day CN/ABA remains the verified policy for those demanding fields.
One zero-initialized February does not establish accuracy with developed
anomalies, other seasons, stochastic ensembles or long integrations. A small
developed-state numerical check should accompany subsequent separately requested
scientific work. No V02 or additional historical month was started.

The sole new authoritative decision is
[`acceptance_gate.json`](../runs/scientific_analysis/v01g3_zero_initialized_policy/acceptance_gate.json).
It explicitly separates application-specific acceptance from stress-test and
long-history evidence. There is no observational validation or ERA5 skill fit.

## Fixed configuration and minimal orchestration

All four principal policies use the complete original northern and southern
computational domains, original active masks and exact V01-G CNES supplied/E3
runtime selection. H, mean Ekman transport, PC atmospheric heating, anomalous
Ekman mean-gradient heating, surface damping, conservative diffusion, horizontal
transport, paired net-coarse exchange and zero subsurface anomaly are unchanged.
Variable Ekman remains OFF. Gamma, kappa, density and heat capacity retain their
original values; no circulation, exchange, H, forcing, mask or boundary repair
was made.

Initial main and control anomalies are exactly zero on the original active
domain and NaN elsewhere. No ERA5 SST initialization or signed-perturbation
simulation was repeated. Existing eighth-day and quarter-day zero-initialized
float64 trajectories and controls are reused with verified integrity, coordinates,
initial states, active masks and unchanged V01-G2 comparison masks.

| ID | Implicit method | Splitting | Maximum days | Actual February intervals |
|---|---|---|---:|---|
| A | Crank–Nicolson | ABA | 3 | 10 × 2.8 days |
| B | Backward Euler | ABA | 3 | 10 × 2.8 days |
| C | Crank–Nicolson | ABA | 1 | 28 × 1 day |
| D | Backward Euler | ABA | 1 | 28 × 1 day |

The [configuration](../configs/v01g3_zero_initialized_policy.toml) defines this
fixed matrix. The [existing coupler](../src/ssta_model/core/higher_order_coupling.py)
needs only an explicit BE/ABA composition entry (`a2` is a composition identifier,
not an accuracy order). The [V01-G runner](../src/ssta_model/expanded_cnes_transport.py)
accepts its existing method through that scheme, records method/composition and
uses the appropriate scalar-mode diagnostic. The [V01-G2 comparator](../src/ssta_model/targeted_convergence.py)
accepts an independent destination. No solver or advection algorithm was added.

BE/ABA remains globally first order because its implicit step is first order;
ABA ordering alone does not make BE second order. Existing backward Euler kernels
and actual endpoint process ledgers are used. CN uses the existing reduced
old/new stage-average ledgers. Both use actual SSP-RK2 face quadratures,
MUSCL–MC with original donor fallback, CFL 0.25, CG rtol 1e-14 and all original
physical absolute/relative and integrated heat guards. No default policy changes.

For every principal run, the prescribed reservoir is the existing **eighth-day
zero-initialized control's float64 monthly endpoints**, with the original linear
physical-time interpolation over 28 days. Both main/reference boundaries are
identical. Intermediate control states are not substituted into a new boundary
convention. Only C receives fresh own-control integrations and end-to-end main
confirmation, two hemispheres each. There are exactly eight principal mains,
two selected controls and two selected own-control mains; no rejected policy
receives an extra own-control run.

## Accuracy and exact comparison dates

RMS ≤0.005 K, area-weighted p99 ≤0.01 K and maximum ≤0.05 K are applied separately
to every established scope and every available common completed date. Regions
include full active, E3, safe interior, artificial-boundary neighbourhood,
strong-current top decile, original geographic regions and unchanged Canadian,
Gulf Stream, Antarctic and newly internalized boundary risk scopes. Signed mean,
MAE, exact maxima/cells, regional means, volume-weighted means, rho cp sum(AHΔT),
original area-weighted gradient differences and actual cumulative process-budget
differences are retained. Initialization and intermediate split states are not
compared as completed solutions.

A/B have only **days 14 and 28** in common with the eighth-day reference. C/D
have all **28 daily endpoints**. Three-day temporal sampling is therefore much
more limited; a pass at two dates would not certify the intervening transient.
No numerical state is interpolated to manufacture additional comparison dates.

Each number below is the worst required scope across both hemispheres at the
stated date. The individual metric maxima can occur in different scopes/cells.

| Policy | Day-14 RMS / p99 / max K | Day-28 RMS / p99 / max K | All available dates pass? |
|---|---|---|---|
| A CN 3d | 0.003392 / **0.015272** / 0.016423 | 0.004355 / **0.019876** / 0.021659 | **No** |
| B BE 3d | 0.004105 / **0.016375** / 0.032334 | **0.005464 / 0.022169** / 0.049204 | **No** |
| C CN 1d | 0.000544 / 0.002167 / 0.002347 | 0.000572 / 0.002452 / 0.003874 | **Yes, all 28 days** |
| D BE 1d | 0.001452 / 0.006032 / 0.011977 | 0.001923 / 0.007991 / 0.018085 | **Yes, all 28 days** |

Across all available dates, C worst scope RMS/p99/max are
**0.00068024 / 0.00365488 / 0.00425183 K**. D gives
**0.00192262 / 0.00799102 / 0.01808524 K**. CN therefore has materially more
accuracy margin at essentially equal measured principal cost.

A's two failures are Gulf Stream p99, days 14 and 28. Its maximum is
−0.0216587 K at **35.625°N, 74.375°W**, day 28. B has 13 failed North
scope/date rows, including North Atlantic, strong-current and artificial-boundary
scopes and full-active p99 at day 28. Its maximum is +0.0492039 K at
**42.625°N, 50.875°W**, day 28; the same location gives D's +0.0180852 K maximum.
C's maximum is −0.00425183 K at **36.125°N, 74.375°W**, day 16. South comparisons
pass for all four policies. No failed result is hidden by pooled-time statistics.

### Own-control confirmation

C with its own one-day control passes all daily scopes in both hemispheres.
North worst RMS/p99/max are **0.00068027 / 0.00365511 / 0.00425206 K**;
South gives **0.00010338 / 0.00049394 / 0.00101646 K**.

Changing only C's boundary from the common eighth-day control to its own one-day
control adds at most **0.000016049 K North / 0.000005912 K South**. These effects
are reported separately; the principal main-integration comparison does not
silently combine control and main policy differences. The reused quarter-day
comparison/history has its original quarter-day control, which is labelled
explicitly rather than portrayed as another frozen-reservoir principal run.

## Relaxation, oscillatory modes and dissipation

The Canadian target is the original **78.125°N, 90.375°W** cell, row 24,column 539.
Its complete solutions evolve monotonically from zero under all four policies;
there is no large imposed signed transient. At day 28:

| Target anomaly K | Reference .125d | CN 3d | BE 3d | CN 1d | BE 1d |
|---|---:|---:|---:|---:|---:|
| Canadian Arctic | −0.00405558 | −0.00479947 | −0.00631413 | −0.00415852 | −0.00496651 |

Backward Euler makes the local Canadian forced anomaly more negative, despite
its stronger damping of homogeneous modes. At day 28 the hemisphere-wide
volume-weighted square-norm amplitude ratios to the reference are CN 3d
**1.000275 / 1.000138**, BE 3d **0.990879 / 0.993214**, CN 1d
**1.000031 / 1.000016**, BE 1d **0.996681 / 0.997544** (North/South). These support
extra BE numerical dissipation in the global forced fields, while demonstrating
that local amplitudes need not all decrease. Smaller forced amplitudes or
stronger damping do not establish better physical accuracy.

BE's scalar relaxation amplification is positive and tends to zero with growing
stiffness; CN's can approach −1. For the existing approximate North sparse mode,
three-day CN/BE first-B amplifications are **−0.999450 / 0.0001376**; one-day
values are **−0.998460 / 0.0003851**. Actual North mode projections remain only
~3.29e−11 K for CN and ~1.64e−11 K for BE. This global mode is dominated by polar
stiffness and is not a unique Canadian detector. South actual maximum projections
span approximately 9.62e−7…3.40e−6 K; they are not uniformly smaller for BE under
affine forcing and split transport.

Completed local histories, actual A/B stages, extrema, neighbouring-cell contrast,
gradient and mode diagnostics were inspected. No material unexplained persistent
numerical ringing was identified for this zero-initialized month. Principal
stage extrema are **−2.107569…0.742910 K**. BE's formal stiff-mode suppression
provides no demonstrated practical advantage over passing one-day CN here;
three-day errors remain substantial and one-day BE is less accurate. Sparse-mode
signs, tiny projections or absence of a domainwide checkerboard cannot alone
certify convergence. Coupling, advection/reconstruction, implicit diffusion and
relaxation all contribute; this experiment does not uniquely attribute the Gulf
Stream failures to one operator. No states or rates were clipped or smoothed.

## Physical budgets and continuity

All 12 integrations pass the original physical acceptance guards and maintain
finite active float64 states with NaNs outside. Original fixed-volume E3 graph,
shared-face cancellation, paired D=B_up−B_down, geometry and source identities
are the same verified runtime selection; raw/candidate/thermal input hashes and
unchanged scope masks are checked before reuse. No new water source or artificial
boundary deposition into adjacent fringe cells is introduced.

| Maximum across accepted new runs | Measured | Original limit |
|---|---:|---:|
| Implicit physical residual W/m² | 1.380e−10 | 1e−6 |
| Implicit physical relative residual | 1.060e−14 | 1e−10 |
| Actual split-stage heat relative residual | 6.206e−15 | 1e−10 |
| Integrated heat relative residual | 2.956e−15 | 1e−8 |
| Advection heat relative residual | 1.190e−15 | 1e−10 |
| Actual absolute-face CFL | 0.245552 | 0.25 |

Maximum absolute integrated residual is **1.50733e7 J** on the corresponding
large physical heat/work scale. BE endpoint and CN stage-average source/damping/
diffusion/obduction quadratures are explicitly checked. Actual SSP-RK2 signed
external export/import, up/down contributions and finite split mismatch are
retained and reproduce the original process ledger. Independent prescribed
energies use the real 28-day February duration. Budget closure does not imply
temporal accuracy: rejected A/B also close their budgets.

## Computational cost and limitations of timing evidence

All runs use `OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1`. Main loop times include
the same StageMonitor, ProbeGrid quadratures, physical solver diagnostics,
ledgers and stage snapshots; loading, source archiving and NetCDF export are
outside these timings. No performance optimization or timing-repeat matrix ran.

| Principal, both hemispheres | Main s | Implicit s | Advection s | A+B monitor s | Coupling intervals | Advective substeps |
|---|---:|---:|---:|---:|---:|---:|
| A CN 3d | 4.459 | 0.539 | 3.557 | 0.251 | 20 | 1260 |
| B BE 3d | 4.264 | 0.563 | 3.387 | 0.226 | 20 | 1260 |
| C CN 1d | 5.497 | 1.155 | 3.461 | 0.593 | 56 | 1288 |
| D BE 1d | 5.528 | 1.202 | 3.489 | 0.612 | 56 | 1288 |

Mean/max CG iterations North/South: A **9.5/10, 9.2/10**; B **11.6/12, 11.3/12**;
C **7.107/8, 7.071/8**; D **8.429/9, 8.179/9**. BE needs more iterations at
these intervals, offsetting some simpler implicit arithmetic. Solver-diagnostic
overhead is included in implicit time and separately recorded, not double counted.

The separate selected own-control measurement costs **8.956 s main +2.491 s
control**, both hemispheres. Its main CG counts and advective substep counts are
identical to principal C, but all major operator/monitor wall times are larger
(by roughly 1.6×). This is observed timing variability across separate executions,
not evidence that tiny boundary changes require more numerical work. Its cause
is not established; no timing was replaced or repeated to disguise it.

The reused V01-G2 quarter-day sample costs **12.498 s main +5.671 s control**.
It uses equivalent instrumentation and scientific workload but was measured in
an earlier execution, so it is not a controlled same-host-state timing pair.
Using the selected **own-control** measurement gives an approximate **1.40× main
speedup**, **1.59× combined speedup** (about **37.0% combined time reduction**).
Principal C versus the historical quarter main alone would give 2.27×, but that
more optimistic ratio is not substituted for the measured end-to-end comparison.
C and D principal times differ by only 0.031 s (~0.6%); the accuracy advantage,
not a robustly established speed difference between methods, favours C.

Linear duration extrapolation from the selected own-control sample gives:

- **Five years /1,826 days:** main **584 s (9.73 min)**, control **162 s (2.71 min)**,
  combined **746 s (12.44 min)**.
- **75 years /365.25 days per year:** main **8,762 s (2.43 h)**, control
  **2,437 s (0.68 h)**, combined **3.11 h**.

These are estimates, excluding loading/export/analysis, future output policy,
seasonality, developed-field changes and host variation. No five-year or
multidecadal integration was run; the estimates are not long-run measurements.

## Products, preservation and verification

Independent outputs are under
[`runs/scientific_analysis/v01g3_zero_initialized_policy/`](../runs/scientific_analysis/v01g3_zero_initialized_policy/):
full-precision completed/stage states, actual process budgets/quadratures,
configuration, reference SHA-256 records, exact common times, all per-scope/date
statistics and physical comparisons, failed-case evidence, stage/ringing reviews,
CG/CFL/performance, final gate and integrity manifest. There are only three figure
families (PNG/PDF): accuracy by method/interval; cost and accuracy–cost trade-off;
Canadian/Gulf/Antarctic anomaly histories and risk differences.

The inherited preservation inventory contains 6,087 files. **6,084 remain
unchanged**, covering all earlier scientific products and decisions, original
baselines, Paint Drops, S01–S05, N01–N04, V01/V01-G/G2, sources/candidates, caches,
configurations, provenance and execution evidence. Three original source files
are explicitly extended (coupler, runner, comparison destination); their original
hashes are retained and changes reported separately. Old all-source verifiers
expect their original source versions. The V01-G3 read-only verifier checks all
old products and every other original file, and explicitly reports these three
source changes. No original execution fingerprint is rewritten.

Byte-identical source snapshots and manifests matching every new execution's
recorded package hashes are retained under `execution_sources/`; later reporting
additions have separate final hashes. Large generated files stay Git ignored.
No frontend, catalogue or Cesium changes were made.

Software verification: **407 full Python tests pass**, with one existing
non-failing Starlette/httpx deprecation; Ruff lint/format pass (247 Python files).
Focused tests cover BE/ABA ordering, actual endpoint heat accounting and
first-order affine relaxation, plus the existing CN/ABA, calendar, reference,
mask and transport tests. Read-only scientific preservation and manifest checks
pass. No scientific guard or numerical criterion was weakened.

The [thin driver](../experiments/verify_v01g3_zero_initialized_policy.py) exposes
principal, own-control, report, seal and read-only verify. Existing completed
evidence should be checked without rerunning integrations:

```sh
OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 .venv/bin/python experiments/verify_v01g3_zero_initialized_policy.py verify
```

The provisionally selected V02 policy is **CNES supplied/E3, zero initialization,
CN/ABA maximum one day, SSP-RK2 MUSCL–MC, CFL0.25, CG rtol1e-14, own one-day
float64 control, original physical-time interpolation and original guards**.
The signed stress-test reference remains quarter-day CN/ABA. Accuracy after
substantial anomalies develop requires further bounded evidence during later
scientific work; this task does not initiate that work or V02.
