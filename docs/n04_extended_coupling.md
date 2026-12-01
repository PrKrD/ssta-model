# N04 — Extended coupling interval and computational efficiency

**Retain three-day CN/ABA.** None of the five longer policies passes the existing
RMS <=0.005 K, area-weighted p99 <=0.01 K and local maximum <=0.05 K targets in
the February–March 1979 screen. Five days saves only 11.2% in matched production
runtime while nearly doubling the allowed p99 error. Fifteen days is not
acceptable. No confirmation, new matched-control/end-to-end, five-year or
multidecadal integration was performed. N03 and default numerical policies remain.

## Fixed definition and bounded execution

The [configuration](../configs/n04_extended_coupling.toml) predeclares maximum
coupling intervals 5, 7.5, 10, 15 and 30 days, both hemispheres, first index 1,
existing interpretation targets, two paired production timing repeats and a
1.05 minimum meaningful speedup for any conditional confirmation. That speed
threshold is an execution-routing choice, not a physical parameter or relaxed
accuracy target. Thirty days is an exploratory upper limit.

Use the original N03/N02 CN implicit block, A–B–A Strang composition,
MUSCL–MC/SSP-RK2 advection, CFL 0.25, CG rtol 1e-14, maximum 500 iterations,
absolute/relative physical guards 1e-6 W/m² and 1e-10, monthly heat guard 1e-8
and additional split-stage guard 1e-10. No numerical-core source changes occur.
Only the maximum coupling duration varies. Mean circulation, original PCs and
both heat sources, fixed geographically varying late-winter H, masks, volumes,
paired prognostic obduction and all physical constants remain unchanged.
No advection subcycling was artificially reduced and no field was clipped.

Ten new full-precision main trajectories cover February–March 1979 only, starting
from the exact original saved January initialization. Principal inflow uses the
**original saved float64 backward-Euler matched control**, interpolated at the
actual physical RK stage times, exactly as N02. N03's new control is not used.

Eight existing N02 references (0.125, 0.25, 1 and 3 days, both hemispheres) are
hash-verified against preserved N02 products. Their initial arrays, coordinates,
calendar, float64 K storage, CN/ABA method, solver tolerance and original physical
settings agree. Fixed H, masks, flow and paired lambda are independently checked
by the reused original context loader. No reference or scientific source is
regenerated. The eighth-day reference remains finite: existing quarter-minus-
eighth maximum is 0.00053842 K in this window, not an exact error bound.

Two three-day **instrumentation repeats**, without redundant state archives,
recover every existing N02 saved state bit for bit. They calibrate the same full
instrumentation used for longer policies. Eight further production-style timing
repetitions likewise recover all corresponding saved states bitwise, with scalar/
stage diagnostics disabled equally and mandatory numerical guards retained.
These are timing repetitions, not extra policies or long scientific experiments.

## Actual calendar durations

Each month uses n=ceil(month duration / maximum duration), then delta=T/n.
Monthly forcing discontinuities are never crossed. Per hemisphere:

| Maximum days | February count | February actual days | March count | March actual days |
|---|---:|---:|---:|---:|
| 3 | 10 | 2.8 | 11 | 2.818182 |
| 5 | 6 | 4.666667 | 7 | 4.428571 |
| 7.5 | 4 | 7 | 5 | 6.2 |
| 10 | 3 | 9.333333 | 4 | 7.75 |
| 15 | 2 | 14 | 3 | 10.333333 |
| 30 | 1 | 28 | 2 | 15.5 |

Every actual A(dt/2), B(dt), A(dt/2) group retains offsets t, t and t+dt/2.
A and B each cover exactly the physical month; durations are not summed into a
false elapsed 2T. Three-/fifteen-/thirty-day maxima are not uniform timestep
refinement ratios, and no convergence order is inferred from them.

## Accuracy decision

Reuse N02's native full-active, supported, reconstruction-safe interior,
boundary-influenced, strongest-current, frontal and four regional masks, physical
area weighting and estimators. All policies are assessed against eighth-day CN
and separately against three-day CN. Initialization is excluded. Both individual
monthly endpoints **and** pooled two-month norms must pass in every scope and
hemisphere. Consequently this table's worst RMS/p99 can exceed N02's pooled
summary without changing a target or reference. Columns may attain their worst
values in different masks or months.

The runtime/speedup columns below use identical **full instrumentation**, summed
over both hemispheres for the two-month window. Production timings follow below.

| Maximum days | RMS K | p99 K | Local max K | Core s | Speedup | Budget checks | Accuracy |
|---|---:|---:|---:|---:|---:|---|---|
| 3 | 0.001548 | 0.007430 | 0.016647 | 3.751 | 1.000 | Pass | Pass |
| 5 | 0.004143 | 0.019100 | 0.049477 | 3.007 | 1.248 | Pass | Fail p99 |
| 7.5 | 0.009003 | 0.043608 | 0.116234 | 2.669 | 1.405 | Pass | Fail all |
| 10 | 0.015620 | 0.072878 | 0.168760 | 2.464 | 1.522 | Pass | Fail all |
| 15 | 0.034159 | 0.157341 | 0.359510 | 2.309 | 1.624 | Pass | Fail all |
| 30 | 0.096913 | 0.416281 | 0.904586 | 2.153 | 1.742 | Pass | Fail all |

At five days, RMS and local maximum pass, but p99 fails; neither a global RMS nor
model–ERA5 errors justify relaxing this target. The worst local errors are in
supported northern interiors during February, saved 1 March 1979: five days
0.049477 K at 41.125°N, 49.875°W; fifteen days 0.359510 K at 41.625°N, 48.375°W;
thirty days 0.904586 K at 41.625°N, 47.875°W. Location/date rows are retained for
all scopes and both reference definitions.

Precision benchmarks against the same finite eighth-day reference pass: quarter-
day worst RMS/p99/max are 0.00002077/0.00007050/0.00053842 K; one-day values are
0.00026117/0.00116173/0.00427160 K. No new fine reference was run.

Bulk agreement can mask substantial local errors:

| Maximum days | Worst hemispheric full-active pooled RMS K | Largest absolute monthly basin-mean difference K |
|---|---:|---:|
| 3 | 0.000353 | 0.0000146 |
| 5 | 0.000908 | 0.0000455 |
| 7.5 | 0.001909 | 0.0001170 |
| 10 | 0.003244 | 0.0002283 |
| 15 | 0.006991 | 0.0005819 |
| 30 | 0.023283 | 0.0017683 |

These are potentially useful large-scale trade-offs for a separately authorized
future ensemble question, especially five days. They do not validate an ensemble
policy, variance/covariance preservation, rare events or long-run statistics.
No longer interval is recommended for the present strict scientific comparisons.

## Stiff modes, gradients and numerical guards

Existing N03's deterministic sparse approximate high mode and N02's roughness
stencil are sampled after **every actual A and B split stage**, together with
strict spherical-gradient RMS, extrema and volume-weighted anomaly-square norm.
This includes internal states between the saved monthly endpoints. No new solver
or isolated numerical experiment is introduced. Forced anomaly energy need not
decrease, and anomaly sign changes alone do not prove instability.

The tiny northern projection alternates with magnitude about 2.61e-8 K at every
policy. The southern initial coefficient is 8.3359e-4 K. Its final B-stage value
changes from +2.5894e-6 K at three days to -7.6271e-6 at five, -4.2802e-4 at
fifteen and -6.4908e-4 K at thirty days. Long CN intervals retain substantially
more oscillatory stiff content; thirty days retains about 78% of that initial
coefficient's magnitude versus about 0.31% at three days. This is one approximate
mode, not a bound or unique causal attribution of all trajectory errors.

Thirty-day discrepancy maps show pronounced alternating cell-scale structure.
Monthly neighbour-contrast RMS rises by **35.6% north / 20.2% south**, and maximum
neighbour contrast by **32.4% / 89.6%**, relative to the same three-day monthly
endpoint. Gradient RMS rises by at most 4.89%/2.71%. These are material grid-scale
distortions despite finite, bounded anomalies. Fifteen-day contrast RMS changes
are smaller (3.80%/2.77%), yet its local/percentile errors and retained stiff
oscillations still make it unacceptable. Spatial splitting error, limiter effects
and different implicit damping interact; the single-mode diagnostic cannot
ascribe the entire 0.36–0.90 K discrepancy to stiffness alone.

No unbounded anomaly growth occurs. Across all policies' internal accepted
states, temperatures remain within approximately -3.786 to 4.458 K. No physical
solve fails or retries. All **116 fully instrumented implicit solves** and
**136 additional production-style solves** pass the unchanged mandatory guards.
The independent verification checks actual calendar counts, CN averaged work,
summed integrated stage/monthly process budgets and prescribed atmospheric/
Ekman energies, along with finite state support and original physical geometry.

Instrumented maxima are 3.992e-10 W/m² absolute physical residual, 9.814e-15
physical norm-relative residual, 1.033e-14 monthly heat relative residual,
1.418e-14 split-stage relative residual, face CFL 0.249888 and independent
source-energy relative discrepancy 5.863e-17. A closed heat budget establishes
accounting, not temporal accuracy. Numerically accepted trajectories are
retained even when their **policy** fails scientific interpretation targets.

## Actual computational benefit

Single-thread settings are `OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1`. Core timing
excludes input loading, sparse mode construction, initial monitor sample and
NetCDF/JSON writing. All policy timing rows use the same enabled diagnostics;
observer time is measured separately and subtracted from raw A-wrapper time.
Matrix setup is included in implicit time, not added twice.

| Maximum days | Implicit solves | Actual CFL substeps | Implicit s | Advection s | Setup s | Diagnostics s | Mean / max CG |
|---|---:|---:|---:|---:|---:|---:|---|
| 3 | 42 | 1176 | 0.870 | 1.917 | 0.077 | 0.772 | 9.00 / 9 |
| 5 | 26 | 1142 | 0.611 | 1.800 | 0.074 | 0.474 | 10.73 / 11 |
| 7.5 | 18 | 1136 | 0.478 | 1.780 | 0.072 | 0.327 | 12.11 / 13 |
| 10 | 14 | 1134 | 0.411 | 1.760 | 0.070 | 0.230 | 13.43 / 14 |
| 15 | 10 | 1126 | 0.336 | 1.763 | 0.071 | 0.162 | 14.80 / 16 |
| 30 | 6 | 1124 | 0.266 | 1.755 | 0.070 | 0.097 | 18.67 / 22 |

Fewer B solves do not remove the advective CFL requirement. Three to thirty days
reduces solves by 85.7%, but CFL steps by only 4.4%; advection occupies about
81.5% of the thirty-day instrumented runtime. Larger intervals also require more
CG iterations. Cost does not scale inversely with maximum coupling duration.

The predeclared production benchmark uses the least-error longer policy when
none passes, for timing only. Two repetitions, with reversed policy order and
both hemispheres, disable scalar/stage diagnostics identically. Means over the
global two-month workload are **2.996297 s at three days** and **2.661241 s at
five days**, giving **1.125902× speedup / 11.182% runtime reduction**. Every
repetition reproduces the saved full-precision scientific states bit for bit.
The production speedup of 1.126 is below the instrumented 1.248 (19.85%
instrumented runtime reduction), partly because reducing stage counts also
reduces diagnostic work. The production definition's legacy field
`same_diagnostics=false` denotes diagnostic collection being off in both cases;
each recorded performance has `diagnostics=false`, and the summary explicitly
records `matched_diagnostics=true`. No mismatched diagnostic settings are timed.

The five-day speed gain exceeds the routing threshold but **accuracy fails**.
Thus the confirmation gate is closed: no April–May 1979/1983 reruns and no new
same-policy control/end-to-end test. Existing three-day N02 multi-window and N03
continuous evidence remains the support for retaining that policy.

### Runtime extrapolations, not long integrations

Using matched production-style two-month main timings:

| Policy | Five-year main only | Thirty-year main only | Seventy-five-year main only |
|---|---:|---:|---:|
| Three days | 1.498 min | 8.989 min | 22.472 min |
| Five days, fails accuracy | 1.331 min | 7.984 min | 19.959 min |

These assume comparable hardware, single thread, mean-flow geometry, solver/
CFL cost and state behaviour; exclude preparation, output and long-run memory
changes. They are illustrative extrapolations from a short fixed-boundary window,
not measured future runtime or evidence of acceptable long-run accuracy.

For **including matched controls**, N03's separately measured continuous
three-day model+control loops total 130.418 s (2.174 min) for five years; scaling
that actual workload gives 13.042 min for thirty and 32.604 min for seventy-five
years. Its boundary and diagnostic settings differ from N04's timing window.
Do not combine unmatched timing populations. Longer-policy matched-control
totals are **not measured or claimed**: screening failed, so running those
controls was not authorized. CSV estimates also retain every instrumented
policy's explicitly labelled main-only extrapolation.

## Products, preservation and reproduction

All new outputs are independent under `runs/scientific_analysis/n04_extended_coupling/`:

- `definition.json`, input/reference/preservation fingerprints and exact configuration;
- `screen/`: ten float64 three-state trajectories, original CN stage/monthly work,
  scalar solves, full A/B monitor records and decomposed performance;
- `assessment/`: eighth-day/three-day comparisons, individual endpoints, signed
  and absolute means, p99/max locations/dates, regional means, gradient and
  heat-content differences, actual integrated process-work differences and maps;
- `production_timing/`: eight exact-state timing repetitions, mandatory budgets,
  matched diagnostic settings and the closed confirmation decision;
- `diagnostics/`: policy table, mode/texture summaries, labelled runtime estimates
  and exactly four PNG/PDF figure families: discrepancy; runtime/speedup;
  accuracy/cost; representative spatial differences plus internal stiff modes.

An initial analysis attempt stopped at CSV export because the optional bitwise-
identity field was present only on three-day performance rows. The partial
attempt and log are preserved under `assessment_attempt_01/`; optional fields
were normalized and analysis completed separately. Its already-complete four
scientific CSV tables match the final versions byte for byte. No integration
was repeated to correct this reporting error.

A pre-run N03 integrity check passes. All **4,110** inventoried original baseline,
Paint Drops, S01–S05, N01–N03, cache/input and provenance files remain unchanged,
including the current catalogue. Original execution fingerprints and seals are
retained. The original screen-execution source snapshot matches its recorded hash; all
its pre-existing function/class syntax trees match the final runner exactly.
Later timing/read-only verification/report additions have separate fingerprints. Existing source/result evidence is never rewritten to match final code.
No frontend/API, Cesium asset, physical source, default setting or old package
changes occur. All generated outputs remain Git ignored and protected by their
own integrity manifests, outside interactive clearing/retention.

On a new workspace with exact existing verified inputs and no N04 outputs:

```sh
OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 .venv/bin/python experiments/run_n04_extended_coupling.py prepare
OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 .venv/bin/python experiments/run_n04_extended_coupling.py screen
OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 .venv/bin/python experiments/analyse_n04_extended_coupling.py analyse
OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 .venv/bin/python experiments/run_n04_extended_coupling.py benchmark
OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 .venv/bin/python experiments/analyse_n04_extended_coupling.py finish
```

For these completed outputs, use only the read-only command:

```sh
OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 .venv/bin/python experiments/run_n04_extended_coupling.py verify
```

Missing inputs are blockers, never replacement-source preparation triggers.
Existing stage directories refuse overwrites. Relevant focused tests, **362 full
Python tests**, Ruff lint and formatting pass. Frontend/browser work is unnecessary
and was not performed. The existing Starlette/httpx deprecation is non-failing.

N04 is complete as a practical policy decision: **three days is the longest
currently defensible tested interval under the retained targets**. Five days
might motivate a separately approved fast-ensemble investigation, but its modest
speed benefit and failed p99 target do not justify changing future matched-policy
scientific comparisons now. No ensemble validation, further interval search,
new numerical method, N03 replacement or S06 work is undertaken.
