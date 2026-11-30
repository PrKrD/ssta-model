# Obduction-only SST damping: implementation and first experiment

> History reset (2026-11-29): this report preserves the original experiment and
> measurements. Old default-viewer, retained-output and protection statements
> describe that earlier milestone. Generated runs are now retired; important
> evidence is [archived](archive/experiment_evidence/README.md). See the
> [Static viewer and reproduction prerequisites](experiment_reset_and_static_viewer.md).

## Executive summary

The fast 0.5° preview now supports three separate cases: **control**, **horizontal
advection only**, and **obduction only**. Combined advection/obduction requests
are rejected. Obduction is a nonnegative spatially varying diagonal sink in the
existing implicit surface/diffusion solver. No explicit stiff update, clipping,
retuning, new circulation preparation or subsurface temperature state was added.
Native research configurations and the historical viewer default are preserved.

One default January 1979–December 1980 C experiment completed. Its API worker
took **16.09 s**; browser request to first monthly frame received took **18.12 s**,
including preparation checks, control compatibility checks, integration, output,
export, completion validation, polling and manifest/frame loading. Automatic
rendering was confirmed. The under-minute target was achieved with prepared
caches. No MUSCL calculation was invoked. A verified existing no-ocean-process
control was reused; it was not reintegrated over two years.

The calculation is numerically stable, but the fastest coefficients are **not
temporally resolved accurately by seven-day backward Euler**. This is an
exploratory sensitivity experiment, not a physically validated exchange closure.
Global obduction-minus-control RMS is **0.08847 K**; spatial variance decreases,
while global ERA5 RMSE slightly worsens (**0.55178→0.55520 K**). These two-year
hindcast metrics do not validate decadal ocean exchange.

## Equations, reservoir and scope

The supplied convention is used exactly:

\[
S_u=-w_{\mathrm{Ek}}-\nabla_h\cdot(H\mathbf v_{\mathrm{geo}}),\quad
\lambda_{obd}=\max(-S_u,0)/H,\quad
\partial_t\Theta'|_{obd}=-\lambda_{obd}\Theta'.
\]

Positive Sᵤ is downward subduction; outgoing water carries the mixed-layer
anomaly, so it adds no independent local temperature tendency in this closure.
Negative Sᵤ is incoming obduction. Its assumed subsurface anomaly is **zero**,
meaning climatological anomaly, not water at 0°C. There is no subsurface memory,
re-emergence or evolving reservoir. Updated A. Czaja budget notes were not located
in the project/old backend or the targeted local notes search; this report does
not invent or attribute additional details to them.

Case C integrates

\[
\partial_t\Theta'=(F'_{\mathrm{turb}}-\gamma\Theta')/(\rho_oc_oH)
 + H^{-1}\nabla_h\cdot(\kappa H\nabla_h\Theta')-\lambda_{obd}\Theta'.
\]

Defaults remain γ=16.072239642825945 W m⁻² K⁻¹, κ=1000 m²/s,
ρₒ=1025 kg/m³ and cₒ=3990 J/(kg K). The original standardized historical PCs,
raw year-round turbulent regression maps, fixed ERA5-targeted bilinear H,
observed January initialization, active wet areas and diffusion graph are reused.
January is initialization at 1 February, followed by 23 integrated intervals;
December 1980 ends at 1 January 1981. Monthly forcing is constant within each
Gregorian calendar month. All three cases retain the seven-day maximum shared
interval convention; no Strang split or full-history simulation is introduced.

| Case | Advection | Obduction | Temperature calculation |
|---|---|---|---|
| A — control | Off | Off | Original implicit surface/diffusion |
| B — advection only | On | Off | Existing MC/SSP-RK2 and parameter-matched inflow |
| C — obduction only | Off | On | Implicit surface/diffusion plus diagonal exchange |

## Source provenance and verification

Input: [mean_circulation_era5_1979_2025.nc](../data/processed/mean_circulation_era5_1979_2025.nc),
**53,090,675 bytes**, SHA-256
`75491b510183ea102b00a9e60b0a2473c32eaae6f344f34ef63f2bba90c21bfd`.
It remains unchanged. Its 721×1440 grid has descending latitude and cyclic
0.25° longitude. Relevant float64 variables are `S_u` (m/s), `H` (m),
`lambda_obd` (s⁻¹), `gamma_obd` (W m⁻² K⁻¹) and `model_cell_area` (m²),
with independent `model_active` and `valid_S_u` byte masks. The saved closure
metadata explicitly states the zero-anomaly reservoir assumption.

Preparation checks saved λ against `max(-S_u,0)/H` and saved Γ against
`1025*3990*H*lambda_obd` on declared support, with relative tolerance 2e-14.
Declared invalid/nonfinite source support fails validation. Both hemispheres
reproduce the native totals: **321,622 supported active cells**, maximum λ
**2.99207e-6 s⁻¹**, maximum Γ **3695.984 W m⁻² K⁻¹**, minimum positive timescale
**3.86825 days**, and about **21.80%** of supported native area exceeding surface γ.
Unsupported values remain distinct from physically zero λ.

The product combines **1979–2025 equal-month mean ERA5 stresses**, declared
**1992–2002 Maximenko/Niiler geostrophy** and fixed climatological maximum MLD
from de Boyer Montégut (2023). These are noncoeval fixed-background diagnostics.
No raw data, regression, velocity, pumping or total-subduction preprocessing was
rerun. Geostrophic subduction and Ekman pumping are not added again elsewhere.
Model areas retain the existing R=6371229 m convention; source circulation
diagnostics retain their documented R=6371000 m convention.

## Coarse coefficient and strict support

[data/obduction.py](../src/ssta_model/data/obduction.py) reuses the existing block
mapping and volume-consistent H. For a completely supported coarse active cell:

\[
V_c=\sum_iA_iH_i,\quad A_c=\sum_iA_i,\quad
\lambda_c=\frac{\sum_i A_i\max(-S_{u,i},0)}{V_c},\quad
\Gamma_c=\rho_oc_oH_c\lambda_c.
\]

The positive incoming part is formed **before** aggregation. Averaging signed Sᵤ
and then taking its negative part would cancel distinct inflow/outflow and give
the wrong closure. Ordinary arithmetic averaging of λ also violates the volume
weighting. The tested formula conserves `Σ V λ` over retained fully supported
blocks, hence integrated exchange for a block-uniform anomaly. It cannot retain
unresolved fine-scale covariance between incoming exchange and temperature.

Every active native child must have valid source information. A single missing
active child makes the entire coarse coefficient unsupported. The numerical
solver explicitly omits that new contribution while retaining its original SST
equation and diffusion connections. The physical coefficient stays NaN there;
the saved support/unsupported/zero/positive masks record why it was omitted.
Inactive land contributes no volume and is not counted as a missing active child.

| Hemisphere | Active coarse cells | Supported cells | Supported area, million km² | Active area supported | Supported physical-zero cells | Positive cells | Unsupported active cells |
|---|---:|---:|---:|---:|---:|---:|---:|
| North | 60,172 | 26,162 | 59.135 | 66.685% | 7,685 | 18,477 | 34,010 |
| South | 69,193 | 52,810 | 117.248 | 84.032% | 13,331 | 39,479 | 16,383 |
| Total | 129,365 | 78,972 | **176.383** | **77.291%** | 21,016 | 57,956 | 50,393 |

Native supported area is 179.685 million km² (78.738% of active area). Strict
coarse support loses 3.301 million km², **1.84% of native supported area**, or
1.45 percentage points of model active area. This loss is reported, not repaired
by weakening the criterion. All original active-model volume remains simulated.
Poles and unsupported high latitudes receive original physics; no exchange or
velocity is extrapolated. Spatial support is broader than the advection core
because it does not require its additional exterior MUSCL rings.

## Distribution and extreme coefficients

Statistics use active wet area weights. Timescale percentiles include **positive
λ only**; zero λ has infinite damping time and missing λ is unknown. Long-tail
timescale means are not representative.

| Coarse quantity | North | South |
|---|---:|---:|
| Maximum λ, s⁻¹ | 1.96580e-6 | 1.22308e-6 |
| Maximum Γ, W m⁻² K⁻¹ | 3146.01 | 922.78 |
| Area-weighted Γ median / p95 / p99, W m⁻² K⁻¹ | 2.16 / 57.31 / 155.79 | 4.64 / 81.10 / 179.48 |
| Minimum positive timescale, days | 5.888 | 9.463 |
| Positive-timescale weighted p5 / median / p95, days | 94.8 / 883.1 / 13342.5 | 85.2 / 629.1 / 10256.1 |
| Supported area Γ > surface γ | 17.51% | 26.17% |
| Supported area with positive λ | 69.09% | 73.92% |

Across hemispheres, **23.27%** of supported coarse area exceeds surface γ.
Aggregation lowers the extreme λ/Γ, but positive-part aggregation makes many
mixed-sign blocks weakly obducting; a broader positive area is not evidence that
the source gained more physical inflow. Native/coarse comparisons include both
averaging and strict-support loss, not a pure smoothing experiment.

The largest coarse λ occurs at **77.125°N, 356.625°E**, timescale 5.888 days,
Γ=3138.90 W m⁻² K⁻¹. The maximum Γ of 3146.01 is a separate location, since H
also varies. Children of the maximum-λ block have H slopes up to **6.39 m/km**
and are only **two native-grid distance units** from missing ocean velocity
support near the northern source boundary. These are grid-index distances, not
kilometres. The southern maximum λ at **44.625°S, 68.125°E** has source H slope
up to 0.99 m/km and nearest missing-ocean-velocity distance 12.17 native units.
Large gradients/source-edge diagnostics remain scientific concerns; none was
clipped, smoothed or rescaled. Coefficient/support maps are linked below.

## Implicit implementation and unchanged research path

[DiffusionStepper](../src/ssta_model/core/diffusion.py) accepts optional
`additional_rate` in s⁻¹, defaulting to None. The supported applied λ is copied
and frozen per stepper. On each reduced degree of freedom its diagonal gains
`Σ 𝒱_i λ_i` (m³/s), alongside `𝒱/dt + A*gamma/(rho_o*c_o)`. This is equivalent to
adding Γθ in surface heat-flux units, while retaining surface γ separately.
The face graph, κ, matrix scaling, CG and preconditioner construction are unchanged.
Nonnegative λ preserves symmetry and positive definiteness. The pole reduction
uses the same native volume weights; no new polar treatment is introduced.

Each requested γ/κ/rate creates a new stepper; only identical durations reuse
factors inside that stepper. Matrix caches cannot outlive a changed diagonal.
The no-additional-rate branch executes the original numerical expressions.
Tests recover disabled/zero-rate results bitwise, and the actual registered
control's February output matches the current no-ocean solver bitwise in float32.
Native configurations never pass a rate. No native obduction run was performed.

Obduction is solved together with forcing, surface damping and diffusion at
the **new implicit temperature**. There is no explicit exchange stage. Advection
is rejected when an exchange rate is supplied to the preview coupling adapter.

## Temporal stability versus accuracy

For isolated damping, exact remaining fraction is `exp(-dt/tau)`; backward Euler
retains `1/(1+dt/tau)`. The table covers seven elapsed days. The three-day policy
uses three equal 7/3-day intervals, consistent with the existing ceiling rule.

| Timescale, days | Exact fraction | Seven-day BE | At most three-day BE |
|---|---:|---:|---:|
| 4 | 0.173774 | 0.363636 | 0.251932 |
| 7 | 0.367879 | 0.500000 | 0.421875 |
| 30 | 0.791890 | 0.810811 | 0.798753 |
| 90 | 0.925170 | 0.927835 | 0.926087 |
| 365.25 | 0.981018 | 0.981195 | 0.981077 |
| 1e8 (very weak) | 0.999999930 | 0.999999930 | 0.999999930 |

For a four-day timescale, seven-day BE retains **109% more of the anomaly than
the exact remaining amount**, an absolute error of 0.190 K per 1 K initialization.
At the actual strongest coarse rate (τ≈5.89 days), the retained fractions are
about 0.457 versus exact 0.305: materially too little decay. Stability alone
does not solve this. Three-day stepping improves it but is not exact either.

Only **0.00214% of supported coarse area** has τ<7 days. Nevertheless fast tails
and sharp gradients matter locally. Actual-input February runs with seven- and
three-day maximum intervals give active-area RMS differences **0.00557 K north,
0.00479 K south**. Over Γ>surface-γ areas the RMS is 0.00840/0.00699 K, with
maximum local differences **0.0720/0.1121 K**. Four seven-day pieces versus ten
2.8-day pieces cover the identical February duration, initial state and forcing.
The full two-year case deliberately retains requested seven-day integration;
no full three-day run or numerical-method switch was made.

The decision was to permit one **exploratory** C experiment, not to certify
quantitative hotspot tendencies. Further short-window three-/one-day convergence
checks are needed before quantitative use of the fastest rates. Reducing the
step is the direct available remedy; exact isolated decay does not justify
silently splitting off a different sink integrator from coupled diffusion.

## Discrete heat budget

The monthly accumulator separately records atmospheric forcing, air–sea damping,
horizontal diffusion and obduction at every implicit substep. The new term is

\[
\Delta E_{obd}=-\rho_oc_o\sum_{steps}\Delta t\sum_i\mathcal V_i\lambda_i\Theta'^{new}_i.
\]

Warm and cold signed subterms are stored independently and sum to this total.
Cold relaxation **adds anomalous heat toward zero**; it is not a new positive
temperature source that grows a warm anomaly. Isolated tests damp both signs
and reduce the quadratic anomaly measure. Shared diffusion face exchanges cancel
over each complete hemisphere. The full domain includes unsupported cells.

| Integrated term, 23 months | North, 10²¹ J | South, 10²¹ J |
|---|---:|---:|
| Atmospheric forcing | +1.38136 | +4.24129 |
| Air–sea damping | +6.02169 | −2.11859 |
| Obduction, net | +2.81207 | −5.39588 |
| Obduction warm-anomaly removal | −2.01929 | −11.20928 |
| Obduction cold-anomaly relaxation | +4.83136 | +5.81340 |
| Total heat-content change | +10.21512 | −3.27319 |

Net horizontal diffusion is numerical roundoff (~1.5e3/5.8e3 J). Maximum monthly
whole-step relative residual is **8.81e-13**, versus the unchanged 1e-8 limit;
maximum pointwise solver residual is **1.21e-8 W/m²**, below 1e-6. These budgets
use float64 implicit states, not rounded monthly output. Float32 files cannot
independently reproduce that residual precision. No tolerance was weakened.

## Two-year matched comparison

The default run is `5a39b570607c4560a59400da439eaa08`. The registered previous
control in [obduction_only.toml](../configs/obduction_only.toml) is the protected
preview `55fe4fae816a4600b1231ef030bc617a`. Reuse checks its file hashes, source
static identity, γ/κ/ρ/cₒ, resolution, dates/coupling, coordinates, H, area, active
mask and initialization, plus a fresh **single February** compatibility check.
All 24 saved control states in C match that prior control bitwise. Neither its
fields nor its original experiment were modified. If a compatible control is
unavailable, the existing no-ocean preview is computed with selected parameters.

Metrics below use common coarse active-ocean support, area weights and equal
weighting of the **23 integrated months**, excluding initialized January. ERA5
is independently area-aggregated from the same existing native observed inputs.
Comparisons retain the established convention: model month-end versus that
calendar month's ERA5 mean, not two identical instantaneous observations.

| Area | C−A RMS K, north / south | ERA5 RMSE A→C K, north | ERA5 RMSE A→C K, south |
|---|---|---|---|
| All active | 0.07555 / 0.09579 | 0.67669→0.68425 | 0.45491→0.45453 |
| Obduction supported | 0.08838 / 0.10368 | 0.63973→0.64959 | 0.47461→0.47405 |
| Interior, four coarse-cell support rings removed | 0.08461 / 0.10604 | 0.65100→0.65964 | 0.48454→0.48317 |
| Unsupported, original local physics only | 0.03868 / 0.02973 | 0.74517→0.74881 | 0.33257→0.33343 |
| Strong, Γ>surface γ | 0.15947 / 0.15166 | 0.67999→0.70004 | 0.48493→0.48171 |
| Weak positive Γ | 0.06407 / 0.07851 | 0.64044→0.64796 | 0.46387→0.46549 |

Unsupported and supported-zero cells **can differ from control through unchanged
diffusion**; this does not mean a missing coefficient was activated. Their direct
obduction sink is absent. The near-support-boundary response (within two coarse
grid distance units, ignoring nonactive land) is 0.09263/0.07726 K RMS; the
interior response remains substantial. The effect is not confined to edge cells.

Mean spatial variance falls **0.07620→0.05758 K² north (−24.43%)** and
**0.08429→0.05431 K² south (−35.57%)**. Mean monthly spatial correlation against
ERA5 changes 0.35326→0.35803 north and 0.46381→0.44649 south. Global area-weighted
ERA5 RMSE worsens 0.55178→0.55520 K despite the very small southern RMSE decrease.
Lower variance and one basin's lower RMSE are not independent physical validation.

Area/time mean anomalies A→C are −0.08759→−0.06608 K north and
+0.03314→+0.01620 K south. In the 30–60° Atlantic, 80°W–0° window, means change
−0.21287→−0.15614 K north and −0.10035→−0.06012 K south; response RMS is
0.11358/0.10460 K. The Kuroshio window (30–50°N, 130°E eastward to the dateline)
has response RMS 0.08461 K; the Southern Ocean 40–60°S has 0.12608 K.

Positive-anomaly amplitude, averaged over **all** active area/months, changes
0.05838→0.05251 K north and 0.12799→0.09351 K south. Negative-anomaly magnitude
changes 0.14597→0.11859 and 0.09485→0.07731 K. Conditional warm/cold populations
are not silently changed between models. Under time-varying forcing, an individual
cell need not have smaller absolute SST at every instant, despite the damping sign.

## Interface, export and performance

Start the existing API and Vite service:

```sh
.venv/bin/python -m uvicorn ssta_model.api:app --host 127.0.0.1 --port 8000
```

```sh
cd frontend
npm run dev
```

Open http://127.0.0.1:5173/, select **Fast 0.5° interactive preview**, choose
**Obduction only** under **Ocean process**, keep or adjust γ/κ and press **Run
Simulation**. The interface explains the zero-subsurface-anomaly assumption.
The old advection boolean remains accepted by the API, defaulting obduction off.
New requests use `advection:false, obduction:true`; `true,true` is rejected at
request validation, configuration construction and preview coupling. Native
damping requests cannot enable exchange.

Completed C runs appear in the existing experiment selector. Views include model,
ERA5, model−ERA5, **Obduction response — model minus matched control**, reference
fixed H, supported area and equivalent Γ. Response colors remain zero-centred;
coefficient colors are sequential with W m⁻² K⁻¹ labels. Coefficient NaNs remain
missing; physically zero Γ remains zero. Partial display tiles show the mean
over supported overlap only, alongside the separate support fraction. Color
percentiles do not clip scientific coefficients or modify the field.

The existing wet-footprint spherical overlap exporter, v4 two-layer frames,
coordinates, coastline geometry, camera and timeline are reused. This does not
shift coarse centres onto the reference grid. Static H remains the existing
native-H reference display; coarse simulation H is in NetCDF. Browser inspection
verified Γ/support, December response **+0.010955 K at 35.25°N, 15.25°E**,
playback, and switching to the original MUSCL pilot and back. Historical baseline
is still the initial selection. Only monthly states are saved, never RK/daily fields.

| Full default C component | Measured seconds |
|---|---:|
| Existing static-cache validation | 0.059 |
| Obduction-cache validation | 0.053 |
| Load/setup | 0.085 |
| Control verification/retrieval, including short compatibility checks | 2.043 |
| Obduction-only integration | 8.919 |
| Monthly scientific output | 0.823 |
| Display export | 1.762 |
| Complete child including integrity work | 14.531 |
| API worker through validation/publication | 16.090 |
| Browser POST start to first frame response end | **18.125** |

The browser automation's final status-text lookup was ambiguous, but the page
completed normally. Actual network resource timings (22576.4→40701.3 ms) measure
the last row; subsequent screenshot/state inspection confirms automatic rendering.
No second run was launched to recover that timing. These are prepared-cache
measurements, not a cold-machine guarantee. The earlier advection-only model
integration took 36.57 s; C integration is substantially cheaper (8.92 s), and
reusing the control also reduces end-to-end cost. The obsolete timing key
`advection_model` is retained as an alias in summaries; C additionally records
`obduction_model` and `advection_kernel_invoked:false` with zero advection substeps.

Peak child RSS is **595.9 MB**. Run products are about **115 MB**, including
self-contained copied control/display assets; the base static cache (~65 MB) and
source-bound obduction extension (**5.69 MB**) are shared. No new dependencies were added.
The default C run is promoted to protected scientific evidence. Existing bounded
interactive retention applies only to disposable runs; research/baseline/source
files remain outside deletion scope.

The obduction extension identity includes circulation SHA-256, base grid/input
identity, complete-child support/preprocessing version, closure and code hash.
The full run identity additionally includes enabled processes, γ/κ, seven-day
policy, period, numerical/export code, environment versions and existing inputs.
Changing surface γ never changes prepared λ. Result reuse validates complete
monthly/display products; changed parameters or diagonals cannot reuse incompatible
results/factors. Existing C MUSCL acceleration remains exclusive to advection-only.

## Scientific limitations and readiness

**Physical assumptions:** zero subsurface anomaly removes ocean memory and cannot
represent re-emergence. Empirical surface γ may already include ocean-related
variability, creating possible feedback overlap; it was not subtracted or refitted.
Background wind, geostrophy and H are noncoeval. Extreme rates near H gradients
and Maximenko boundaries are diagnostic candidates, not observed exchange truths.
Missing vertical exchange is explicitly omitted over unsupported model regions.

**Numerical approximations:** block-uniform temperature and positive-inflow
aggregation lose fine-scale covariance; coarse support is stricter. Seven-day BE
under-resolves fastest decay and monthly forcing is piecewise constant. There is
no native obduction SST reference, so no new native-vs-coarse C accuracy claim.
Spherical display overlap is a visualization operation; budgets use scientific
coarse volumes and implicit temperatures, not separately averaged display fields.

The implementation is ready for **controlled numerical/physical sensitivity
tests**, not unqualified physical adoption or decadal inference. Next work should
test short-window timestep convergence and sensitivity to source-boundary/strong-H
gradient regions without silently altering the candidate. Combined horizontal
advection plus obduction remains blocked pending a separate review of discrete
transport divergence, vertical exchange and support consistency.

## Reproduction and evidence

```sh
.venv/bin/python experiments/validate_obduction_only.py
.venv/bin/python experiments/analyse_obduction_only.py 5a39b570607c4560a59400da439eaa08
.venv/bin/python -m pytest -q
.venv/bin/ruff check .
.venv/bin/ruff format --check .
cd frontend
npm test
npm run build
```

The validation command audits coefficients and runs only February seven-/three-day
checks. The analysis command reads an already completed run. Neither reruns the
two-year experiment or circulation preparation. Generated data/diagnostics are
ignored under [obduction_only_validation/](archive/experiment_evidence/runs/obduction_only_validation).
See [coefficient/support maps](archive/experiment_evidence/runs/obduction_only_validation/coefficient_support.png),
[December SST/response maps](archive/experiment_evidence/runs/obduction_only_validation/december_sst_response.png),
[viewer coefficient](archive/experiment_evidence/runs/obduction_only_validation/viewer_coefficient.png) and
[viewer response](archive/experiment_evidence/runs/obduction_only_validation/viewer_response.png).

Focused tests cover sign/units, conservative weighting, strict missing support,
zero-rate equivalence, warm/cold decay, analytic BE accuracy, immutable rate and
matrix caches, symmetry/positivity, heat closure, leap/calendar intervals,
process forwarding/rejection, coefficient missing-versus-zero display and matched
response. Existing research and preview regressions are retained. Final test
results: **193 Python tests passed**, **40 frontend tests passed**; production
build, Ruff lint/format and `git diff --check` passed. Existing Starlette/httpx
deprecation and Cesium bundle-size warnings remain unrelated. Current-source
identity and per-file integrity were rechecked against the completed C run;
its unchanged exact configuration is eligible for cached reuse. The source
circulation SHA-256 was rechecked unchanged after all diagnostics.
