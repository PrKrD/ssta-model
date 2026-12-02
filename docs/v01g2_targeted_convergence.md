# V01-G2 — Targeted early-time numerical convergence

## Decision

**The declared bounded numerical gate passes for quarter-day (six-hour) CN/ABA.
Recommend this exact experimental configuration for V02. Half-day coupling is
not supported by the finer check. V02 has not been started.**

The sole authoritative decision is
[`acceptance_gate.json`](../runs/scientific_analysis/v01g2_targeted_convergence/acceptance_gate.json).
This is numerical verification of the approved CNES/E3 configuration, not
observational or physical validation. The earlier [V01-G](v01g_expanded_cnes_transport.md)
failed gate and provisional pooled report remain unchanged.

Use supplied CNES-CLS2022 geostrophic circulation, E3 complete-known-face support,
fixed original late-winter H, original mean Ekman, PC atmospheric and anomalous
Ekman heating, gamma/kappa/rho/cp, conservative diffusion and paired net-coarse
vertical exchange with zero incoming subsurface anomaly. Keep variable Ekman OFF.
Use Crank–Nicolson, A–B–A Strang, maximum coupling **0.25 days**, SSP-RK2
MUSCL–MC with original directional fallback, advective CFL **0.25**, CG relative
tolerance **1e-14**, and every original physical acceptance guard. Production
boundaries must use the corresponding float64 quarter-day matched control and
original monthly physical-time interpolation. Default numerical policies and
original reference products are unchanged.

## Bounded experiment and reuse

Only February 1979 was integrated, on the complete existing northern/southern
computational domains. No ERA5 skill comparison, source preparation, new method,
physics adjustment, long run, Cesium change, V02 or V03 was performed.

Before changes, the original V01-G read-only verification passed. A 5,722-file
preservation inventory was recorded. Exact saved signed initial fields and
locations, circulation selection, candidate/source hashes, half-day North G3
and its control were verified before reuse. Risk masks are the unchanged V01-G
five-cell neighbourhoods; established full-active, E3, safe-interior, artificial
boundary, strong-current and geographic scopes are all retained. Initialization
is excluded from comparisons.

1. **A:** New quarter-day G3 North, first three days, compared with existing
   half-day states at every completed half-day endpoint.
2. **B:** The day-0.5 p99 was close enough to the threshold that finite-reference
   uncertainty could change the decision. One authorized eighth-day three-day
   run therefore followed, with the same boundary. No sixteenth-day run occurred.
3. **C:** Quarter/eighth-day signed G3 and G2 were confirmed through February in
   both hemispheres at every common quarter-day endpoint (112 dates). The early
   North G3 states were continued from day 3, rather than rerun. Each selected
   forced candidate was also run with its own fresh quarter-day control.
4. **D:** After C passed, zero-initialized G3 in both hemispheres was compared at
   quarter/eighth-day policies using fresh same-policy controls for each.

A/B and North G3 fixed-boundary C use the existing half-day control's original
monthly endpoints. South G3 fixed-boundary C uses the existing one-day control's
monthly endpoints. Both members of each pair use identical reservoirs. G2 uses
its original explicit zero external reservoir. The prescribed boundary remains
linear in physical time over all 28 February days; intermediate control states
are not substituted into a different interpolation convention.

The existing [V01-G runner](../src/ssta_model/expanded_cnes_transport.py), solver,
ProbeGrid SSP-RK2 quadratures, CN stage-average ledgers, StageMonitor, forcing,
geometry and original comparison estimators are reused. Optional start/stop
arguments in the [coupler](../src/ssta_model/core/higher_order_coupling.py) select
completed endpoints of the original month schedule. They do not shorten the
month or change boundary clocks. Source checks use the actual accepted duration.
Continuation is bitwise identical to an uninterrupted controlled test. Every
actual stage and completed state is retained in float64.

## Early Canadian transient and finite-reference uncertainty

Criteria at **each scope and each common completed date** remain RMS ≤0.005 K,
area-weighted p99 ≤0.01 K, maximum ≤0.05 K. Pooled-time statistics do not decide
acceptance. Intermediate A/B stages are inspected separately.

| Canadian risk comparison, day 0.5 | RMS K | p99 K | Maximum K | Gate |
|---|---:|---:|---:|---|
| Half − quarter day | 0.00158208 | 0.00965673 | 0.01017113 | Pass, marginal p99 |
| Quarter − eighth day | 0.00033827 | 0.00199097 | 0.00207787 | Pass |
| Half − eighth day | 0.00191879 | **0.01164770** | 0.01224900 | **Fail** |

The failed half/eighth maximum is −0.012249 K at **78.125°N, 90.375°W**,
row 24,column 539, **1 February 1979 12:00**, precisely the original target.
Half-day is therefore rejected despite its half/quarter pair passing.
Quarter-day is the longest supported candidate and has the suitably finer
comparison; it is not selected merely because it is the finest run.

At day 0.5 Canadian observed orders for RMS/p99/max are **2.226/2.278/2.291**;
at day 1 they are **2.074/2.077/2.077**. Conditional Richardson estimates of
remaining eighth-day error at day 0.5 are RMS **0.0000920 K**, p99
**0.000517 K**, max **0.000533 K**. Day-1 p99 estimate is **0.000352 K**.
These are evidence of approximately second-order early convergence, not an
assumed order or a certified error bound. Quantiles/maxima can move between
cells, and three finite resolutions do not establish exact truth. The eighth-day
solution remains uncertain; the margin of the quarter/eighth results supports
this bounded decision without an automatic finer matrix.

## February confirmation

Values below are maxima of each metric over all declared scopes and all common
dates; the individual maxima need not occur at the same date or cell.

| Signed fixed-boundary case | Maximum scope RMS K | Maximum scope p99 K | Maximum local K |
|---|---:|---:|---:|
| G2 North | 0.00048369 | 0.00324398 | 0.00343533 |
| G2 South | 0.00010445 | 0.00052727 | 0.00052727 |
| G3 North | 0.00047250 | 0.00303091 | 0.00320729 |
| G3 South | 0.00008816 | 0.00029064 | 0.00032827 |

All pass, including early, later and monthly-end dates. G3 Gulf Stream worst
p99/max are **0.00303091/0.00320729 K** on day 0.5; Antarctic risk worst
p99/max are **0.00029064/0.00030487 K** on day 0.5. Newly internalized boundaries
pass in both hemispheres (G3 maximum **0.00020788 K** North, **0.00032827 K**
South). Exact per-date RMS, MAE, signed mean, p99, maximum/cell, regional heat,
gradient and integrated process differences are preserved in comparison JSONs.

Changing only the selected main model's boundary from the common reservoir to
its own quarter-day control changes the field by at most **0.000003053 K** North
and **0.000029967 K** South over February. Own-control candidate versus the
finer common-boundary reference also passes every criterion: maximum local
**0.00320729/0.00033209 K** North/South. These boundary effects are reported
separately from main-integration error. They are small here, not assumed absent
for future configurations.

| Zero-initialized forced, own controls | Maximum scope RMS K | Maximum scope p99 K | Maximum local K |
|---|---:|---:|---:|
| North | 0.00008790 | 0.00055937 | 0.00112522 |
| South | 0.00000477 | 0.00002306 | 0.00011463 |

Both pass all 112 common dates and established scopes. Main and control start
at exactly zero on unchanged active cells, NaN elsewhere. The Canadian scope's
largest local difference is **0.000004960 K**, at day 28. Its selected target
anomaly evolves smoothly to **−0.00406054 K**, versus **−0.00405558 K** at eighth
day. This success does not erase the failed signed half-day test.

## Stiffness, structure and actual budgets

The minimum local obduction timescale remains ~1.007223 days. Strong implicit
diffusion/relaxation, noncommuting coupled transport, nonlinear reconstruction,
large initial anomaly gradients and prescribed reservoirs all participate.
The fixed-boundary experiments isolate main timestep effects from control
changes, but do not identify a unique operator as the cause. A scalar local
relaxation estimate is not a substitute for the coupled solutions.

The original unforced three-day Arctic target collapsed from 1 K to 0.003661 K
at day 2.8 and rebounded to 0.041475 K at day 5.6. The quarter/eighth-day G2
targets decrease monotonically at all 112/224 completed endpoints: day 0.5
**0.480382/0.483542 K**, day 1 **0.284474/0.285976 K**, day 3
**0.0849843/0.0851034 K**. Forced signed targets likewise decrease monotonically;
quarter/eighth day-1 values are **0.401303/0.402094 K**. Refinement removes the
observed rapid decay/rebound in these completed local histories.

No material persistent numerical ringing was identified in these bounded
trajectories using local histories, actual-stage extrema, original roughness,
gradients and sparse-mode diagnostics. Across new stages, extrema are
**−2.371048…0.999353 K** (signed initialization also contains +1 K), maximum
neighbour contrast **0.325193 K**, maximum contrast RMS **0.010466 K**, maximum
gradient RMS **0.087346 K/100 km**, sparse high-mode projection **7.916e−7 K**.
These contrasts include the deliberately localized initial perturbations. A
small global-mode projection or absence of a broad checkerboard alone does not
certify local accuracy; the per-date finer comparisons supply that evidence.
Sign changes within split stages are not interpreted as simultaneous physical
solution errors. No clipping, smoothing, rescaling or recentering was used.

| Maximum across new accepted integrations | Measured | Original limit |
|---|---:|---:|
| Implicit physical residual W/m² | 2.897e−9 | 1e−6 |
| Implicit physical relative residual | 1.001e−14 | 1e−10 |
| Actual split-stage heat relative residual | 3.076e−13 | 1e−10 |
| Integrated heat relative residual | 6.896e−14 | 1e−8 |
| Actual advection heat relative residual | 5.695e−15 | 1e−10 |
| Absolute-face advective CFL | 0.241167 | 0.25 |

Maximum absolute integrated heat residual is **4.31227e7 J**, on the much larger
recorded physical heat/work scale. Every original guard passes. Actual face
SSP-RK2 import/export and up/down quadratures, CN old/new-average damping and
obduction, signed heat content, and split mismatch U_A−U_B are retained. No
finite split mismatch is silently forced to zero. Independent prescribed-source
energies use actual elapsed days, including continuation segments. Original
fixed-volume/shared-face water identities and graph remain the verified V01-G
configuration. Heat closure is distinct from temporal accuracy.

## Measured computational cost

All integrations used `OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1`. Actual loop
times include monitoring; loading and NetCDF output are excluded.

| Both hemispheres, February | Main seconds | Control seconds |
|---|---:|---:|
| V01-G signed G3, three day | 6.741 | 1.008 |
| V01-G signed G3, one day | 8.791 | 2.497 |
| Selected signed G3, quarter day, own control | 11.350 | 5.562 |
| Zero initialized, quarter day | **12.498** | **5.671** |
| Zero initialized, eighth day | 21.449 | 10.956 |

The new quarter/eighth first-three-day North loops cost **0.673/1.219 s**;
North continuation segments cost **5.082/8.660 s**. Their sums are segmented
measurements with repeated setup, not an uninterrupted benchmark.

Quarter day has 112 coupling intervals/implicit solves per hemisphere and
672 actual advection substeps per hemisphere; eighth day has 224 and 896.
Zero quarter-day main implicit/advection operator totals are **4.218/4.320 s**,
with A/B monitoring **1.774/0.905 s**. Its control implicit/monitor totals are
**4.066/0.828 s**. Solver diagnostics consume **1.362/1.297 s** main/control,
already included within implicit operator time, so they must not be double
counted. Remaining loop work includes stage-ledger and snapshot bookkeeping.
Zero quarter-day main CG means North/South are **5.161/5.098**, maximum 6;
eighth-day main mean/max are 5/5. Full operator, diagnostic and A/B monitor
seconds and CG statistics are in `runtime_assessment.json` and per-case
`performance.json`. Quadrature overhead is included in measured advection
operator time, not independently isolated. Previous signed G3 workloads share
the graph, domain, initialization and instrumentation but controls and host
conditions differ; single timings do not establish universal speedups.

Linear extrapolation of zero-initialized quarter-day February timing gives an
**estimated** five-year main **815 s (13.6 min)** plus control **370 s (6.2 min)**,
about **19.7 min combined** for 1,826 days. Optional 75-year estimate is about
**4.94 h combined**, assuming 365.25 days/year. These exclude future output,
loading/analysis, seasonal changes and host variability. Neither long integration
was run; no optimization work was undertaken.

## Products, integrity and software verification

All independent generated products are under
[`runs/scientific_analysis/v01g2_targeted_convergence/`](../runs/scientific_analysis/v01g2_targeted_convergence/):
byte-identical copies/references to signed initials, float64 main/control/stage
states, exact masks and physical times, actual ledgers, per-date comparisons,
conditional-order estimates, local histories, performance, resolved configuration,
execution fingerprints and integrity manifests. Large products remain ignored.
The three figure families are Canadian histories, per-date convergence with
Arctic close-ups, and confirmation/heat/runtime summary (PNG and PDF). Historical
three/one-day curves retain their original own controls and supply context;
they are not the principal fixed-boundary comparisons.

**5,720 original protected files remain unchanged.** This includes every prior
scientific product, source dataset, cache, signed initial, original execution
record, provenance manifest and all baseline/Paint Drops/S01–S05/N01–N04/V01
products covered by the inherited inventory. Two original source files are
intentionally extended: the coupler and V01-G runner. Their old hashes remain
in original evidence and the new preservation inventory; current hashes and
explicit differences are recorded separately. Original execution fingerprints
are not rewritten to claim they used this new code. The original all-source
V01-G verifier expects those old source bytes and therefore is not the current
source-verification command. The V01-G2 verifier checks all original products
and every other original file, while explicitly reporting these two changes.
Early new executions preceded continuation/report additions; source evolution
is audited without replacing their recorded hashes. Exact intermediate source
snapshots were not captured, a reproducibility limitation; final source and
original base commit are recorded.

The first full test run found a non-scientific untracked Finder `data/.DS_Store`
file violating the existing directory-layout test. Its bytes/hash were preserved
in the new housekeeping record, and the test was rerun without weakening it.
Supplemental comparison gradient-of-difference diagnostics were labelled K/100 km
while stored in K/m; all original comparison JSONs are preserved with an explicit
factor-1e5 erratum in `diagnostic_units_erratum.json`. The current reporter and
unit regression check use the corrected conversion. The authoritative supplemental gradient-magnitude comparisons reuse
original area weighting and correct units. Neither diagnostic enters acceptance.

Software checks: **403 full Python tests pass**, including 14 targeted tests;
one existing Starlette/httpx deprecation warning remains. Ruff lint and format
checks pass (243 Python files). Relevant tests cover calendar endpoint clocks,
independent source energy, invalid endpoints, bitwise continuation, forced
matched-control selection and exact per-date acceptance. Frontend/browser checks
are not applicable because this task changes no frontend or Cesium behavior.

The [thin driver](../experiments/verify_v01g2_targeted_convergence.py) has explicit
quarter/eighth/confirm/zero/report/seal/verify actions. Completed evidence is
read-only verified with:

```sh
OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 .venv/bin/python experiments/verify_v01g2_targeted_convergence.py verify
```

No scientific inputs are regenerated. Existing outputs are not overwritten.
The remaining physical uncertainties of supplied circulation, fixed H, coastline,
paired net-coarse exchange, external reservoirs and forcing remain those accepted
for V01-G. February numerical success does not establish other-season accuracy,
75-year stability or observational skill. The exact quarter-day configuration
is suitable to begin a separately requested V02; this task does not launch it.
