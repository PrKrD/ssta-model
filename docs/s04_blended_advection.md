# S04 — Empirical blended advection sensitivity

> Viewer status after [S05](s05_boundary_consistency.md): S04 Cesium entries are
> retired. All scientific and sealed display assets remain protected and unchanged.
> Viewing instructions record the original publication, not current visibility.

The three approved five-year blends are complete, with 61 float64 states each
and eight Cesium layers. Retaining prognostic transport sharply suppresses
S02-A's large boundary response. Nevertheless, **none of the tested positive
weights improves global or requested-basin all-month RMSE over the baseline**.
Increasing variance is not equivalent to improving realistic variability.
The baseline remains the reference; no alpha is promoted as an optimal closure.

## S03 gate and experiment definition

The [completed S03 audit](s03_historical_transport_audit.md) preceded all S04
implementation/integration. Its gate found no unresolved implementation, unit,
alignment, replacement or conservation error. It identified a large persistent
source and direct artificial-inflow contribution. Those physical deficiencies
were deliberately preserved for this controlled sensitivity experiment.

[The configuration](../configs/s04_blended_advection.toml) fixes alpha=0.10,
0.25 and 0.50. The frozen baseline is alpha=0, and the saved S02-A trajectory is
alpha=1. Only bounded two-month endpoint checks were rerun, not the complete
five-year endpoint experiments. All cases retain the original January 1979
initialization, February 1979–January 1984 real-calendar integrations, 0.5°
computational geometry, fixed geographically varying late-winter H, original
active and transport masks, mean circulation, historical turbulent-PC forcing,
anomalous Ekman heating, gamma=16.072239642825945 W/(m² K), kappa=1000 m²/s,
rho=1025 kg/m³, cp=3990 J/(kg K), zero subsurface anomaly, ≤3-day coupling and
original numerical tolerances. Velocity PC variability remains OFF.

Using the [canonical notation](notation.md), the empirical equation is

```text
dTheta_m/dt = (F_turb + Q_Ek - gamma Theta_m)/(rho cp H)
             + D(Theta_m) - lambda_obd Theta_m
             + (1-alpha) A(Theta_m) + alpha A(Theta_o).
```

Theta variables denote anomalies. A is the unchanged discrete gradient-form
MUSCL operator, not a NumPy gradient. The historical field is the existing ERA5
surface proxy. Alpha is a prescribed dimensionless sensitivity weight, not an
independently estimated physical constant. Obduction is never blended.

## Numerical treatment and energy interpretation

The exact S01/S02 historical tendency, computational mapping and full supported
domain are reused. It remains constant during each corresponding forcing month,
with the original endpoint matched-control boundary convention. It is not
demeaned, smoothed, boundary-corrected or clipped. Its only rescaling is alpha.

The known historical contribution enters the existing implicit surface/diffusion
step as `rho cp H * alpha * A_o`, W/m² of effective transport source. Prognostic
advection follows the existing split, with each MC/SSP-RK2 RHS evaluated on its
actual evolving stage tracer and multiplied by `(1-alpha)`. The **entire**
gradient-form tendency and both its external-flux and divergence-correction
ledgers are weighted. No beginning-of-month model tendency is held constant.

The [array-only adapter](../src/ssta_model/core/weighted_advection.py) retains
physical face fluxes, volumes, divergence and the original conservative CFL rates.
The weighting changes temperature tendency, not physical water circulation.
The original paired lambda and full implicit prognostic obduction remain intact.
The original monthly control boundaries are linearly interpolated in physical
substep time. Alpha=0 bypasses weighting and prescribed injection; alpha=1
bypasses prognostic advection and recovers S02-A's source treatment.

The blended horizontal tendency plus full obduction does **not** preserve the
original full single-tracer temperature identity. Physical volume geometry is
verified independently; actual integrated heat budgets explicitly include the
weighted prognostic flux/correction, weighted prescribed source, full prognostic
obduction, turbulent forcing, Ekman heating, damping and diffusion. The two
`weighted_*_advection_J` fields are summary aliases of those ledgers, not extra
energies to add a second time.

Prescribed energy is checked independently both against volume × original
historical source × alpha × elapsed seconds and against alpha times S02-A's
saved source energy. No tolerance was relaxed.

| Blend | Maximum relative monthly heat residual | Maximum advective-stage residual | Independent source-energy error |
|---|---:|---:|---:|
| 0.10 | 1.53e-12 | 7.26e-16 | 1.10e-16 |
| 0.25 | 1.21e-12 | 5.17e-16 | 7.00e-17 |
| 0.50 | 2.16e-12 | 3.54e-16 | 7.00e-17 |

Both two-month endpoints recover the original saved reference trajectories
**bit for bit**, in both hemispheres. All active full-run states are finite.

### Timestep sensitivity is a material limitation

February–March 1979, three-day minus one-day endpoint differences:

| Alpha | North RMS / maximum absolute difference (K) | South RMS / maximum absolute difference (K) |
|---|---|---|
| 0.10 | 0.004107 / 0.119365 | 0.003300 / 0.077560 |
| 0.25 | 0.005947 / 0.297805 | 0.006369 / 0.142165 |
| 0.50 | 0.010187 / 0.664456 | 0.012204 / 0.242970 |

Low domain RMS does not bound local splitting error. The **0.664456 K** local discrepancy
is substantial, especially for quantitative frontal/boundary interpretation.
The cases retain the requested common three-day policy and conservation checks,
but **local quantitative timestep convergence is not established**. There is no
full five-year one-day comparison, no clipping and no extra integration beyond
the approved matrix and bounded preflight. Numerical energy closure must not be
confused with accuracy or physical credibility. Future local claims require
additional controlled timestep assessment.

## Global results on the S02 comparison geometry

All statistics exclude initialization and weight months equally. Full-domain
statistics reuse S02's original full-precision viewer wet-footprint comparison,
including its reference ERA5 anomalies. Winter is DJF north/JJA south, 15 samples
per hemisphere. Separate supported-interior statistics use S01's unchanged
computational mask and volume-mapped ERA5 proxy. These geometries are reported
separately rather than silently mixed.

| Alpha | All-month RMSE (K) | Bias (K) | Weighted correlation | Pooled variance (K²) | Temporal amplitude ratio |
|---|---:|---:|---:|---:|---:|
| 0, baseline | 0.617922 | 0.179265 | 0.369947 | 0.063556 | 0.408668 |
| 0.10 | 0.628116 | 0.181946 | 0.333781 | 0.064379 | 0.412408 |
| 0.25 | 0.646754 | 0.186391 | 0.270104 | 0.069053 | 0.428671 |
| 0.50 | 0.692492 | 0.195364 | 0.147631 | 0.094231 | 0.501151 |
| 1, S02-A | 0.976980 | 0.235536 | 0.023471 | 0.515644 | 1.075820 |

| Alpha | Winter RMSE (K) | Bias (K) | Weighted correlation | Pooled variance (K²) | Temporal amplitude ratio |
|---|---:|---:|---:|---:|---:|
| 0 | 0.541637 | 0.162131 | 0.409787 | 0.074261 | 0.519590 |
| 0.10 | 0.553107 | 0.164808 | 0.372372 | 0.074976 | 0.523676 |
| 0.25 | 0.573955 | 0.169256 | 0.306818 | 0.079589 | 0.541287 |
| 0.50 | 0.624385 | 0.178242 | 0.180259 | 0.105152 | 0.620239 |
| 1 | 0.926795 | 0.219615 | 0.049804 | 0.532823 | 1.277530 |

The amplitude ratio is the square root of the area-mean local model temporal
variance divided by its ERA5 counterpart, not the square root of pooled variance.
Area means of local standard deviations, pooled variance, mean monthly spatial
variance, regional-mean series variance and raw lag correlations are retained
separately. Global winter series variance is unavailable because the hemispheres'
winters are not simultaneous. These short-record lag statistics are descriptive.

Interior all-month RMSE follows 0.61523, 0.62548, 0.64445, 0.69224 and 0.96167 K
as alpha increases. The degradation therefore persists on the interior mask;
this mask cannot exclude boundary influence accumulated in evolved states.

## Regional results

All-month RMSE (K), same regional definitions as S01/S02:

| Region | 0 | 0.10 | 0.25 | 0.50 | 1 |
|---|---:|---:|---:|---:|---:|
| North Atlantic | 0.70992 | 0.72328 | 0.74752 | 0.80720 | 1.32965 |
| North Pacific | 0.74978 | 0.75869 | 0.77429 | 0.80892 | 0.97019 |
| South Atlantic | 0.57824 | 0.59418 | 0.62333 | 0.69324 | 1.00627 |
| Southern Indian Ocean | 0.52820 | 0.54280 | 0.57080 | 0.64583 | 1.13482 |

All four requested basins worsen with the tested positive blends. Pattern/timing
agreement also generally degrades. South Atlantic correlation, for example,
changes from +0.1631 at alpha=0 to +0.0834, −0.0309 and −0.1575 at the three
blends. The endpoint correlation is −0.0663, showing that regional response need
not be monotonic even where global RMSE is monotonic. Local improvements are not
excluded by these aggregate results; they do not justify promoting a weight.

## Extremes, gradients and nonlinear response

The following use actual computational-grid states and original cell areas,
not viewer averages that could dilute a local maximum. Initialization is excluded
for comparability; the common initialized range remains −3.8021 to +4.4581 K.
Thus maxima over all 61 states can differ from these 60-integration maxima.

| Alpha | Integrated minimum / maximum (K) | Gradient RMS (K/100 km) | Area-time fraction above 3 K | Above 5 K | Above 10 K |
|---|---|---:|---:|---:|---:|
| 0 | −3.2809 / +4.1397 | 0.06565 | 3.8048e-5 | 0 | 0 |
| 0.10 | −3.3197 / +4.1452 | 0.07166 | 4.0233e-5 | 0 | 0 |
| 0.25 | −3.3827 / +4.4124 | 0.10121 | 4.7861e-5 | 0 | 0 |
| 0.50 | −3.5033 / +5.1013 | 0.20599 | 1.0018e-4 | 3.3224e-7 | 0 |
| 1 | −16.5344 / +42.0483 | 0.86571 | 9.5518e-3 | 2.7732e-3 | 2.6504e-4 |

Exceedances mean `abs(anomaly)>threshold` and use equal-month area-time weights.
The 3/5/10 K values are illustrative diagnostics, not universal physical-validity
criteria. Spatial derivatives reuse the strict spherical diagnostic from S01;
they do not replace the MUSCL transport operator. Full-active computational and
interior/boundary gradient statistics are explicitly separate from the
baseline-compatible viewer temperature metrics. Unsupported gradients stay missing.

Area-weighted absolute p99 anomalies are 0.8505, 0.8547, 0.8717, 1.0221 and
2.9380 K. Signed p1/p5/p50/p95/p99 are in `extremes.csv`; quantiles use an
interpolated midpoint weighted empirical CDF. Global and hemispheric extrema
include dates, indices and supported/interior/direct-boundary classifications.

At the original S03 cell, May 1983 temperatures are 0.9027 K (baseline),
0.9437, 1.0858 and 1.8492 K (blends), compared with 42.0483 K in S02-A.
The largest anomaly anywhere shifts: alpha=0/0.10 peaks in March 1983 near
40.125°N, 124.875°W, outside transport support; alpha=0.25/0.50 peaks in April
1983 near 42.625°N, 60.875/61.375°W on artificial open-core boundaries. Thus
retaining feedback suppresses the original extreme but does not establish
boundary independence or remove all amplified tails.

The actual response differs from
`(1-alpha)*Theta_baseline + alpha*Theta_S02-A` by global all-month RMS
**0.06334, 0.15537 and 0.29375 K** at the three intermediate weights;
interior values are 0.07272, 0.17920 and 0.34241 K. The nonlinear MC operator,
evolving tracer, modified transport feedback and split source treatment preclude
assuming linear trajectory superposition. This diagnostic does not uniquely
attribute nonlinearity to one of those mechanisms.

## Cesium

Choose one of the three individual protected entries:

- **📌 S04-A — Alpha 0.10 · 10% Historical**
- **📌 S04-B — Alpha 0.25 · 25% Historical**
- **📌 S04-C — Alpha 0.50 · 50% Historical**

The existing collection selector is designed for Paint Drops and cannot express
nested case plus layer selection. Individual pins avoid unnecessary restructuring.
Each case offers Model anomaly, ERA5 anomaly, Difference from baseline,
Difference from ERA5, Total blended advection, Weighted prognostic advection,
Weighted historical advection and Prognostic obduction.

The displayed total is formed from its displayed components on common support,
so their numerical sum is exact even after float32 tendency export. Scientific
NetCDF totals likewise equal the sum of float64 weighted components. Historical
layers show the actual alpha-weighted monthly source; prognostic layers are
instantaneous saved-state diagnostics with original endpoint inflow. They are
not the actual RK-integrated monthly process ledger. Initialization has missing
tendencies. Compatible experiment/layer switches preserve the selected month;
a layer absent from the destination falls back to Model while retaining the date.

The shared original anomaly scale (about ±0.5564 K), differences (±3.204 K),
advection family (±0.1080 K/day) and obduction (±0.02042 K/day) remain fixed.
Colour saturation is not data clipping. Additional **float64 anomaly/reference
buffers** retain unrounded values for all four anomaly/difference layers and
picking, alongside the unchanged v4 format. The value is a float64 wet-footprint
aggregate, not an unaggregated computational-cell measurement. Real globe
picking displayed, for example, `0.11011235547468169 K`. No automatic frame
rescaling or wide-range mode was introduced; full values are accessible by picking
and in the scientific files. Baseline/S02 assets remain unchanged.

**📌 S03 — Transport Audit** exposes eight static summary layers: historical
advection mean/RMS, cumulative prescribed source, mean artificial-inflow
contribution, interior fraction, transport coverage, and maxima of S02-A/C
viewer anomalies. These have no monthly timeline. Partial supported overlap is
retained in source summaries and identified by the coverage layer; the maximum
layers are maxima of the original full-precision viewer aggregates over the 60
integrated states, not raw native extrema.

## Outputs, verification and reproduction

Protected packages: `runs/pinned_experiments/s04_{a,b,c}/` and
`runs/pinned_experiments/s03_audit/`. These are outside UUID retention/clearing.
The scientific model files, four saved-state tendency fields, gradient fields,
resolved configurations, budgets, provenance, preflight and display assets are
sealed. Generated analysis lives in
`runs/scientific_analysis/s04_blended_advection/`: full-precision comparison and
spatial NetCDFs, statistics/regions/extremes/gradients/boundary/nonlinear/local-series
CSVs, descriptive lag JSON, nine PNG/PDF figure sets and verification evidence.
The S03 directory contains its separate full-precision audit and seven figure sets.
Large generated outputs remain Git ignored.

From a workspace with the exact original inputs and no existing S03/S04 outputs:

```sh
OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 .venv/bin/python experiments/audit_s03_historical_transport.py
# Complete and assess the S03 findings document before proceeding.
OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 .venv/bin/python experiments/run_s04_blended_advection.py --preflight-only
# Inspect endpoint recovery and BOTH RMS and local timestep differences.
OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 .venv/bin/python experiments/run_s04_blended_advection.py
OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 .venv/bin/python experiments/analyse_s04_blended_advection.py
```

Existing products are refused, not overwritten. Read-only verification:

```sh
.venv/bin/python experiments/analyse_s04_blended_advection.py --verify
.venv/bin/python -m pytest -q
.venv/bin/ruff check .
.venv/bin/ruff format --check .
cd frontend
npm test
npm run build
```

The full suite passes **307 Python tests** and **74 frontend tests**; Ruff and the
production build pass. Existing non-failing Starlette/httpx deprecation and
Cesium bundle-size advisories remain. Focused checks cover exact weighting of
RHS and correction, original physical geometry/CFL, actual evolving RK stages,
both bounded endpoints, identical-tracer identity, full prognostic obduction,
source energies, missing support, calendar alignment, float64 values, exact
component display sums, static audit semantics and pinned restart/clear protection.

Actual browser checks loaded all 24 S04 case/layer combinations at frame 61 and
all eight static S03 fields. Dates, units, weights, fixed limits, unavailable
initial tendencies and compatible-month switching were checked. Real foreground
native playback reached the final state for every blend; no clock emulation was
needed. Real globe picking confirmed unrounded float64 values. The API was
restarted and protected entries rechecked. Static, Paint Drops, baseline and S02
remain functional. The original **1,862** protected/source-analysis files were
verified unchanged before and after the task. Baseline and S02 were not rerun
apart from the expressly required bounded endpoint tests.

### Finalization provenance audit

The interrupted task was finalized without rerunning preflight or any integration.
Preflight stdout now reports both RMS and maximum absolute local differences;
a formatting-only test checks the 0.664456 K case without advancing the model.
The read-only S04 verifier passed again, including all package/product hashes
and all 1,862 original protected files. The existing Cesium catalogue confirms
the static S03 audit and all three S04 registrations are available and pinned.

Original execution and publication provenance remains unchanged. The saved S04
preflight and each run record contain five execution-code hashes: the historical
integration driver, preview orchestration, coupling and weighted-advection kernel
still match exactly. The runner hash differs solely because of the final stdout
formatter: removing that helper and restoring the previous print expression
reproduces the recorded SHA-256 exactly. The publication snapshot matches 90 of
93 Python source fingerprints. Its other two differences are the S04 analysis
module (the subsequently added spatial-statistics export/helper) and display
module (extended read-only verification). Removing the spatial helper and its
call reproduces the recorded analysis hash exactly. The display module's current
hash differs from the publication snapshot and is retained as a discrepancy;
the original source text for that snapshot is not stored in the product package.
Successful product integrity checks do not imply that every current source hash
matches the historical snapshot. No recorded hash was replaced to make it match.
Separate finalization evidence under `runs/finalization/` records both recorded
and current hashes and final check results, without resealing scientific products.

Implementation: [S04 runner](../src/ssta_model/blended_advection.py),
[weighted adapter](../src/ssta_model/core/weighted_advection.py),
[analysis](../src/ssta_model/analysis/blended_advection.py),
[figures](../src/ssta_model/analysis/blended_advection_figures.py),
[display/verification](../src/ssta_model/data/blended_advection_display.py),
and thin [integration](../experiments/run_s04_blended_advection.py) /
[analysis](../experiments/analyse_s04_blended_advection.py) commands.
Existing coupling/preview orchestration accepts the optional explicit weight;
omitted-option behaviour is unchanged. Frontend changes are conditional layer,
static-loader and value-precision support; ordinary simulation request controls
remain unchanged. See the [S03 report](s03_historical_transport_audit.md) for audit
implementation and findings.

## Recommendation and limitations

Retain the baseline. Preserving prognostic advection is valuable for preventing
runaway prescribed-source accumulation, but the tested blends do not improve
aggregate agreement or anomaly timing. Selecting alpha solely by variance would
ignore poorer correlation, bias, regional errors, timestep sensitivity and
boundary effects. No weight resolves the original model deficiencies.

The next investigation should address source/boundary consistency and the
surface-to-fixed-layer observation mismatch, with bounded local timestep tests
before quantitative frontal claims. No boundary fix, source demeaning/smoothing,
blended obduction, recalibration, new physical process or longer integration was
implemented. The ERA5 record is both input and comparison target: this is an
empirical retrospective sensitivity study, not independent predictive validation
or a physically derived closure. Five years cannot establish robust decadal or
interdecadal performance, and closed global heat budgets do not establish
physical credibility.
