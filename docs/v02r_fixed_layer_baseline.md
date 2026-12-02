# V02-R — recovered fixed-layer temperature baseline

V02-R completes the intended five-year V02 baseline with **Crank–Nicolson,
A–B–A Strang splitting, maximum coupling 0.5 days**, SSP-RK2 MUSCL–MC,
advective CFL 0.25 and CG relative tolerance 1e-14. It starts exactly at zero
on 1 February 1979 and ends on 1 February 1984: 60 real-calendar integrations,
61 monthly states, with a fresh continuous same-policy matched control.

The original [stopped V02](v02_fixed_layer_baseline.md) remains independently
**failed** at its one-day developed-state accuracy gate. Its products and gate
were preserved. No one-day state was spliced into the recovered trajectory.
No eighth-day fallback, additional five-year candidate, new solver, physical
parameter change, ERA5 skill analysis or V03 experiment was performed.

## Configuration and scope

The independent definition is [the V02-R configuration](../configs/v02r_fixed_layer_baseline.toml).
Execution began from verified main `2e809d1cb69f250ee5ed0de34fc67f65ddf3f979`.
The prognostic variable is fixed-layer temperature anomaly **Θ′**, not strictly
SST. CNES-CLS2022 supplied geostrophic velocities and E3 complete-known-face
transport support retain **92.630156%** coverage. Original active temperature
support, fixed geographically varying late-winter H, original mean Ekman
transport, atmospheric PC heating, anomalous Ekman mean-gradient heating,
conservative diffusion, represented impermeable coasts and artificial external
reservoirs are unchanged. Variable Ekman circulation is OFF. Paired net-coarse
vertical exchange uses zero incoming subsurface anomaly.

Constants remain ρ=1025 kg/m³, cp=3990 J/(kg K), γ=16.072239642825945 W/(m² K),
κ=1000 m²/s. Geometry identities and CNES source/candidate hashes match V02.
The definition retains the original shared-default parameter record for context;
actual execution policy is recorded separately in configuration and every monthly
execution record. Default preview numerical settings are unchanged.

## Bounded recovery and confirmation

Half-day recovery reused the original V02 state at 1 February 1980 and its
one-day control boundary endpoints. The saved original quarter-day reference
was reused. Both complete hemispheres were integrated through the real 29-day
February. Every original comparison scope was checked at all **58 common
completed half-day endpoints**, excluding initialization. Thresholds apply to
each scope/date independently: RMS ≤0.005 K, area-weighted p99 ≤0.01 K,
maximum absolute local difference ≤0.05 K.

| Comparison and hemisphere | Largest RMS K | Largest p99 K | Largest local absolute difference K |
|---|---:|---:|---:|
| Recovery, North | 0.000392926 | 0.00218014 | 0.00251512 |
| Recovery, South | 0.0000306030 | 0.000160746 | 0.000522091 |
| Own-trajectory confirmation, North | 0.000393158 | 0.00222037 | 0.00257817 |
| Own-trajectory confirmation, South | 0.0000306223 | 0.000160867 | 0.000522103 |

All 1,102 northern and 870 southern scope/date rows passed in each comparison.
The worst recovery p99 uses 21.8% of its limit, supporting half-day coupling
without the conditional quarter/eighth fallback. The reference is finite,
not exact truth. Indicative Gulf Stream p99 refinement orders at elapsed days
10, 11, 12 and 29 are 2.695, 2.586, 1.648 and 1.704; these variable local
ratios support refinement but do not establish universal exact second order.

The original one-day failure was **12 February 1980 00:00**, Gulf Stream risk
scope: RMS 0.00186547 K, p99 **0.01131908 K**, maximum **0.01329937 K** at
36.625°N, 73.875°W, original row107/column572. For recovery at that same date,
the half-minus-quarter scope RMS is 0.000321263 K, p99 **0.00161616 K**,
maximum 0.00176275 K at that same cell. The original failure is not reclassified.

The recovered trajectory's own February 1980 checkpoint used its actual
half-day-developed initial state and fresh half-day control endpoints. Its
quarter-day confirmation passed all original scopes/dates; its fine trajectory
was never spliced into production. The remaining 47 months continued at the
same selected policy.

## Conservation, accounting and numerical monitoring

All original physical, water-continuity, source-energy, stage-average,
cellwise and monthly integrated heat-budget checks passed. Stored increments
use the actual CN old/new stage average and SSP-RK2 quadratures, rather than
instantaneous endpoint estimates. Original cell volume geometry and shared-face
transport remain unchanged. Finite saved active states and NaN inactive support
are checked independently.

| Main trajectory maximum | Measured | Original limit |
|---|---:|---:|
| Physical solver residual W/m² | 2.869e-10 | 1e-6 |
| Physical relative residual | 8.957e-15 | 1e-10 |
| Split-stage relative heat residual | 1.383e-14 | 1e-10 |
| Advection relative heat residual | 4.357e-15 | 1e-10 |
| Monthly integrated relative heat residual | 1.384e-14 | 1e-8 |
| Actual absolute-face CFL | 0.241167 | 0.25 |
| Cellwise closure tolerance ratio | 0.000224278 | 1 |

Maximum cellwise closure residual was 9.825e-13 K; actual residual and cap
projection terms are retained explicitly. Main CG maximum was7 iterations;
monthly mean counts ranged6.000–6.071. No anomaly clipping, smoothing,
recentering, tolerance relaxation or method substitution was used.

Actual internal-stage extrema span **−2.10555 to +3.75438 K** (North February1979
minimum, North March1983 maximum). Maximum neighbouring-cell contrast is
**0.453351 K**, gradient RMS **0.150195 K/100km**. The existing approximate sparse
stiff-mode projection reaches **5.37407e-5 K** (South October1980); northern
projections remain of order1e-11 K. Full five-year stage envelopes and completed
half-day local histories show forced seasonal/interannual evolution without
identified material unexplained persistent ringing or runaway growth. Actual
A/B stage excursions are retained; they are not confused with completed-state
oscillations. These diagnostics and the bounded checkpoint do not establish
universal future local accuracy or remove CN's stiff-mode limitation.

### Preserved diagnostic interruption

The first attempt at North May1979 stopped after15.5 completed days on a
**diagnostic summation cancellation assertion**. Separately accumulated gross
up/down contributions were 150161116193.38123 and150137027222.08813 K m³.
Their difference disagreed with the directly accumulated signed result by
6.70403242111206e-5 K m³, a relative2.783e-12 against the small net. This was
not a physical solver/budget failure.

The minimal observer correction checks the directly signed RK quadrature with
unchanged rtol1e-12/atol1e-9, preserves gross values and their discrepancy, and
also checks a floating-point summation bound. At the reproduced event, signed
error is exactly0 and the gross cancellation bound is0.0048009299482373955 K m³.
No physical kernel or scientific acceptance tolerance changed.

The original failed May execution/failure records remain under the ordinary
month path. Only that incomplete main month was retried from the unchanged
April checkpoint, using the already completed half-day May control. Accepted
May main output is under `resumed/model/north/1979-05/`; the explicit
`diagnostic_resume_plan.json` identifies it. Earlier completed months were
reused. The path resolver is shared by analysis, publication and verification.
Original execution sources, resumed execution sources and final reporting
sources have distinct fingerprints; old fingerprints were not rewritten.

## Scientific evolution and actual heat transfers

Global here means the **modelled extratropical active domain**, not the whole
ocean. Heat content is ρcpΣ(A H Θ′), with original physical areas and volumes.
Signed, positive, negative and absolute contents are saved independently.

| Completed endpoint | Positive heat 10²¹ J | Negative heat 10²¹ J | Signed heat 10²¹ J | Spatial RMS K |
|---|---:|---:|---:|---:|
| 1 March1979 | 3.796 | −3.716 | 0.0801 | 0.1480 |
| 1 February1980 | 6.294 | −6.257 | 0.0372 | 0.1571 |
| 1 February1981 | 9.216 | −10.909 | −1.6933 | 0.2965 |
| 1 February1982 | 7.750 | −7.906 | −0.1559 | 0.1975 |
| 1 February1983 | 9.250 | −8.629 | 0.6206 | 0.2401 |
| 1 February1984 | 6.325 | −7.248 | −0.9228 | 0.1805 |

The final absolute anomaly content is1.35730e22 J. Final area mean is
+0.0102321 K, volume mean−0.00782467 K, and weighted p01/p50/p99 are
−0.437142/+0.012964/+0.455198 K. Their different signs/values reflect differing
area, volume and signed weighting. Final extrema are−0.772605/+1.28759 K.

| Actual cumulative implemented contribution | 10²¹ J |
|---|---:|
| Atmospheric heating | +7.62354 |
| Anomalous Ekman mean-gradient heating | −8.61197 |
| Surface damping | +3.35143 |
| Horizontal diffusion | approximately0 (1875.5 J rounding residue) |
| Horizontal advective flux term | −2.86863 |
| Horizontal divergence correction | +1.54333 |
| Paired vertical exchange term | −1.96055 |

Their sum reproduces signed final heat content, with recorded cumulative
numerical residual−8.03912e7 J on the much larger physical work scale. Surface
damping's positive **signed** contribution means relaxation of net cold anomaly;
it is not evidence of an independent warming source. Conservative diffusion
can redistribute substantial local heat despite almost-zero global signed total.

Signed boundary import is−7.22829e21 J and export−4.35966e21 J: net import is
−2.86863e21 J. Combined physical transport is **−3.28585e21 J**. Equivalently it
is net boundary import minus actual down-A anomaly departure4.16394e20 J plus
retained finite split mismatch **−8.25446e17 J**. This identity avoids counting
boundary flux or divergence correction twice. Actual up-A/up-B ledgers are
1.959729e21/1.960554e21 J; their finite stage-temperature difference is retained,
not forced to cancel. Subducted anomaly leaves the modelled layer; there is no
prognostic subsurface anomaly reservoir. Signed negative anomalies can reverse
the sign of otherwise outward/removal terms. Regional advective and diffusive
cross-boundary contributions remain in the original regional ledgers.

Initial forcing produces spatial warm/cold structure from zero, including a
strong early cold North Atlantic pattern. By the final state, a coherent warm
midlatitude North Atlantic and mixed North Pacific/Southern Ocean structures
remain. Atmospheric and Ekman sources have large, opposing cumulative signed
contributions; horizontal redistribution, diffusion, vertical relaxation and
external reservoirs modify the resulting patterns. Actual interval-mean local
advection ranges−0.221823…+0.123033 K/day and vertical exchange
−0.169656…+0.223327 K/day over the run; their large individual values often
compensate. They do not imply equally large accumulated anomalies. Definitive
process isolation belongs to V03, not causal inference from correlations.

| Geographic regional mean series,60 endpoints | Mean K | Temporal std K | Lag1 correlation | Descriptive AR1 e-fold months |
|---|---:|---:|---:|---:|
| North Atlantic | +0.04182 | 0.06948 | 0.8746 | 7.46 |
| North Pacific | −0.05043 | 0.06670 | 0.8581 | 6.54 |
| Gulf Stream risk scope | +0.00892 | 0.22314 | 0.7487 | 3.46 |
| South Atlantic | −0.00515 | 0.03065 | 0.7225 | 3.08 |
| Southern Indian Ocean | −0.01585 | 0.04328 | 0.9013 | 9.62 |

These are raw pairwise lag correlations without detrending/seasonal removal;
short, forced, five-year samples do not provide robust decadal persistence.
North/South pooled space-time variance is0.0618784/0.0253565 K²; area-weighted
local temporal variance is0.0471167/0.0204252 K², and mean local temporal std
is0.182088/0.131164 K. Pooled variance includes spatially persistent mean
structure and is distinct from local temporal variability and regional-mean std.
Initialization is excluded. Northern DJF/southern JJA integration-month endpoint
samples each contain15 values; their spatial RMS is0.290266/0.169051 K.

The first month already generates sizeable anomalies, while annual heat/RMS
and regional trajectories continue to change and sometimes reverse. Continuing
initial-condition adjustment cannot be separated from evolving forcing in this
single realization. No arbitrary spin-up duration or stationary equilibrium is
claimed, and no period was discarded to make the result appear equilibrated.

## Measured cost

Both thread settings were1. The figures below sum accepted monthly loops across
both hemispheres; they include existing observers. Output is timed separately.

| Workload | Loop s | Implicit s | Advection s | Cell diagnostics s | A/B monitors s | Output s |
|---|---:|---:|---:|---:|---:|---:|
| Full60-month recovered main | 892.791 | 175.232 | 527.072 | 47.728 | 105.411 | 34.683 |
| Full60-month fresh control | 274.554 | 176.484 | 0 | 33.658 | 36.878 | 28.561 |
| Initial half-day February recovery | 11.253 | 2.240 | 6.640 | 0.591 | 1.320 | 6.400 |
| Own-trajectory quarter-day confirmation | 14.814 | 3.924 | 6.509 | 1.107 | 2.423 | 11.449 |

Accepted main+control loops total **1167.345 s (19.46 minutes)**, plus63.243 s
output. The failed unsaved partial May loop's wall time is unavailable and is
explicitly excluded; these totals are not total session elapsed time. Solver
diagnostics51.445/52.678 s for main/control are already inside implicit time,
not an additional cost. Main and control each use7304 hemisphere coupling
intervals; main has87648 CFL substeps. Recovery has116 intervals/1392 substeps;
confirmation232/1392. Scientific verification, analysis and the six main figure
families took79.312 s; the later compact full-trajectory monitor review is
additional reporting work. Cesium publication took34.179 s.

Original stopped V02 measured183.670 s main+39.276 s control for13 months,
not five years. V01-G3's selected zero-start own-control February measurement
was8.956+2.491 s with different coupling, diagnostics and host state. Those
unmatched workloads and the earlier12.44-minute extrapolation are context,
not controlled speed benchmarks. No timings were substituted or rerun.

## Publication, outputs and verification

Scientific outputs are under
[`runs/scientific_analysis/v02r_fixed_layer_baseline/`](../runs/scientific_analysis/v02r_fixed_layer_baseline/).
They include native float64 main/control61-state NetCDFs, original monthly
states/tendencies/increments, physical and regional ledgers, all recovery and
confirmation evidence, monitors/local histories, exact execution source archives,
configuration/geometry identities, runtime summaries, final acceptance gate and
integrity provenance. Six figure families are saved as PNG/PDF under `figures/`;
family6 also contains the full-trajectory observer review. Publication uses
[`runs/pinned_experiments/v02r_fixed_layer_baseline/`](../runs/pinned_experiments/v02r_fixed_layer_baseline/).
Generated data remain Git ignored.

Open the local Cesium viewer at `http://127.0.0.1:5173/` and select
**📌 V02 — Fixed-Layer Temperature Baseline**. Its eight layers are temperature
anomaly (K), atmospheric heating, anomalous Ekman heating, surface damping,
horizontal advection, vertical exchange, horizontal diffusion and net tendency
(all K/day). All61 states are available; the final endpoint is1 February1984.
Tendencies are actual preceding-real-month means; initial tendencies are NaN,
explicitly unavailable. Native scientific values and eight-channel display
values are float64; picking uses unrounded display aggregates.

Display aggregation reuses original wet-footprint overlap with the actual
active-temperature area denominator. E3 support is explicit: unknown transport
outside E3 is not interpreted as physically zero circulation. Cells without
active temperature support remain missing. Fixed symmetric per-layer scales
use the area-weighted99.5th percentile of absolute values over60 completed
intervals. Approximately0.5% of area-time lies outside each scale; exact limits,
finite-value and per-frame saturation fractions are stored in manifest
`display_scales`. Scientific and picking values are never clipped.

The catalogue adds only recovered V02; Static retains Maximenko provenance,
all four Paint Drops, original Baseline SST and N03 remain. S02–S04 stay archived.
The package is outside disposable preview retention and is protected by the
existing pin registry and integrity checks. Ordinary interactive preview remains
available with its original defaults.

Final verification comprises the full Python suite, numerical/publication
protection tests, Ruff lint/format, frontend/TypeScript tests and production
build, read-only scientific/pinned integrity checks, and actual browser layer,
initialization, final-state playback, picking, date switching, clear and restart
checks. Detailed results are in `software_verification.json`,
`browser_verification.json` and `final_readonly_verification.json`.
The existing Vite large-chunk advisory and third-party Starlette/httpx warning
are retained; neither is a failed check.

### Preservation and fingerprint disclosure

The pre-task inventory contains7453 files. Eight declared source/catalogue files
change as part of this task; **7444 original files remain byte-identical**.
One further file, original V01-G Finder `.DS_Store`, changed independently:
original SHA256 `b96ac158076b622a1328deb23c59eac52c13a0cb6a79de1279ccbe02b714412a`,
current SHA256 `67ea5eaccdd8535573bfffef05eb7c4a71f9b698127785d24550af7618cc355d`.
It is10244-byte desktop metadata, absent from original scientific integrity
manifests. It was left untouched and the original inventory was not rewritten.
The exact exception is recorded in `incidental_metadata_changes.json`; verification
requires both old inventory and current hash to match that record. There is no
blanket exclusion of scientific changes. All original scientific products,
failed gates and execution fingerprints remain unchanged.

Actual recovery, initial production and resumed production sources remain
independently archived and hash-verified. Later analysis, verification, frontend,
tests and documentation additions have final publication fingerprints in the
new provenance. Original publication-time hashes are retained even where later
verification/reporting source was extended. The final verifier checks these
relationships without pretending all phases used the final source tree.

Read-only repeat verification (does not integrate, regenerate or overwrite):

```sh
OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 \
  .venv/bin/python experiments/run_v02r_fixed_layer_baseline.py verify
```

## Acceptance and remaining limitations

The authoritative V02-R gate accepts the supported half-day policy, its own
checkpoint, continuous five-year main/control trajectories, physical/cellwise
budgets and protected publication. It is suitable as the **numerically verified
experimental reference for V03** within this configuration and tested numerical
scope. It does not replace the original baseline or default policies, and it
does not retroactively accept stopped one-day V02.

Mathematical conservation, bounded numerical verification and physical validity
are separate. No observational validation or ERA5 SST calibration/skill claim
was performed. Remaining limitations include surface geostrophic velocity
throughout H, unresolved bathymetry, coastal source/geometry consistency,
geostrophic divergence residuals, net-coarse exchange, artificial prescribed
external reservoirs, zero incoming subsurface anomaly, SST-derived damping and
background-gradient approximations, finite comparison references, CN stiff-mode
behaviour and the short, adjusting five-year record. No V03/S06 work began.
