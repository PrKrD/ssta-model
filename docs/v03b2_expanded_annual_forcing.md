# V03-B2 — Expanded year-round atmospheric forcing sensitivity

This is one controlled sensitivity to **24 atmospheric pressure PCs per
hemisphere and year-round, explicitly intercept-free turbulent/stress slopes**.
The [V03-B seasonal rejection](v03b_expanded_seasonal_forcing.md) is preserved.
It does not promote annual24 to a default or authorize a stochastic generator.

The continuous five-year model and fresh control completed. Annual24 increases
area-weighted local temperature variance by **39.67%**, but still reproduces
only24.64%/20.14% of Argo A/B variance. EOF concentration decreases modestly;
local persistence and excess spatial coherence are largely unchanged. Annual24
is a suitable **opt-in candidate for subsequent controlled experiments**, not
an observationally validated replacement or a default promotion. Original physical
and bounded-accuracy tolerances pass; the separately diagnosed observer
roundoff-scale correction is documented below.

The [configuration](../configs/v03b2_expanded_annual_forcing.toml) retains
[V02-R](v02r_fixed_layer_baseline.md) physics/numerics and
[O02](o02_statistical_evaluation.md) evaluation conventions, with the
[V03-A](v03a_atmospheric_forcing_characterization.md) source definitions,
[M01](m01_storage_cleanup_completion.md) retention guidance and
[fixed-layer notation](notation.md).
Independent products are under
[the V03-B2 directory](../runs/scientific_analysis/v03b2_expanded_annual_forcing/).

## Authoritative forcing and runtime application

The existing read-only V03-B verifier passed before preparation:11,802 preserved
records,47 sealed records and unchanged sibling Git state. Its accepted24-mode
pressure EOFs/eigenvalues/standardized PC histories and five-block conditional
reconstruction evidence were reused by reference. No EOF, cross-validation,
PC-distribution/covariance/lag/spectral study or rejected seasonal coefficient
production was repeated.

Historical PCs retain January1979–October2026 sample-SD normalization, ddof1,
and the saved signs, dates and mode ordering. Materialize only full-record
annual24 fits from the original latent/sensible heat flux and eastward/northward
stress data. Reuse the verified uncentred QR design: slopes directly minimize
`||Y-X beta||²` without fitting a constant, seasonal coefficient selection,
predictor/target seasonal recentering, amplitude calibration or regularization.
Targets use their full-record calendar-month climatologies. The runtime
reintroduces neither those climatologies nor an intercept.

Native coefficients are compressed float64 maps packed on the original active
native cells, with native flattened indices and immutable geometry references.
They include latent, sensible, independently fitted turbulent sum, eastward
stress, northward stress and derived Ekman-gradient heating. The original
12-PC products remain. Only turbulent and Ekman coefficient maps are retained
additionally on the computational grid for runtime use. There are no raw-data,
pressure-EOF, V02-R geometry or Argo copies and no monthly forcing cubes.

Native-to-computational aggregation uses the original physical active-area
weights. Derive Ekman heating using the unchanged native stress-to-transport
kernel, Coriolis cutoff, fixed background temperature gradient and native heating
support before aggregation. Omitted support retains the original full active-area
denominator; it is not interpreted as measured zero transport. Fixed H, polar
thermal reduction, source signs and physical constants are unchanged.

The array forcing kernel now accepts any nonempty, matching mode dimension.
Default input loaders still require their existing12 modes; the ordinary model
configuration remains unchanged. The opt-in provider exposes `sources(pc)` for
externally supplied finite, dimensionless vectors. It applies fixed maps directly
without recentering the realization or changing ocean kernels. Zero PCs give
**exactly zero turbulent and Ekman heating on active support**; inactive cells
retain the original missing-value convention.

Independent computational-grid OLS versus aggregated native slopes agrees within
4.27e−14 W/m² per PC. Independent direct runtime field contractions agree within
1.14e−13 W/m². Independently fitted turbulent slopes match latent+sensible within
2.31e−14 W/m² per PC. Actual integrated-source checks additionally apply the
original volume-weighted shared-polar thermal reduction.

On the unchanged228.207065 million km² physical model support during
February1979–January1984, population local temporal variances reproduce V03-B:

| Source diagnostic | V02-R annual12 | V03-B2 annual24 |
|---|---:|---:|
| Turbulent heat-flux variance retained | 30.34% | 40.82% |
| Turbulent fixed-H tendency variance retained | 22.22% | 32.73% |
| Anomalous Ekman tendency variance retained | 44.71% | 61.37% |
| Combined tendency variance retained | 28.89% | 40.49% |

Annual24 reconstructed turbulent–Ekman covariance is9.33676e−7 K²/day² on this
support/sample, versus8.51612e−7 for annual12. Original-target covariance is
9.83537e−7. Flux covariance is40.8357 W²/m⁴ versus55.1365 in the target. Combined
variance includes **twice** covariance; component variances are not simply added.
The24-annual held-out turbulent tendency skill21.25% versus14.79% and7.58% MSE
improvement are reused V03-B results, not rerun or independent ocean validation.

## Controlled integration and bounded verification

Both model and fresh matched no-advection/no-obduction boundary control start
exactly at zero on1February1979. The new control uses the new turbulent and
Ekman forcing with the original damping/diffusion. Its own float64 endpoints
provide the original physical-time interpolation for artificial inflow; no
V02-R external temperature histories are reused.

Retain fixed geographically varying late-winter H, CNES/E3 mean circulation,
mean advection, paired net-coarse subduction/obduction and zero incoming
subsurface anomaly. Constants remain rho1025 kg/m³, cp3990 J/(kg K),
gamma16.072239642825945 W/(m² K), kappa1000 m²/s. Variable Ekman anomaly advection
is OFF. Half-day CN/ABA, SSP-RK2 MUSCL–MC, CFL0.25, CG rtol1e−14, all original
absolute/relative physical and monthly budget guards remain.

Bounded half-day versus quarter-day checks use the actual zero initial state
for February1979 and the actual half-day-developed state for February1980.
Both resolutions use identical newly computed half-day-control endpoints, as
in V02-R's policy confirmation. Compare every shared completed half-day endpoint
in all original supported/fringe/regional/risk scopes, excluding initialization.
Original per-scope/date thresholds are RMS≤0.005 K, area-weighted p99≤0.01 K
and maximum absolute local difference≤0.05 K. A failing gate stops production;
there is no solver selection, fallback matrix or reference-state splicing.

The runner's opt-in source callback leaves its default source path intact.
A separate completed-state storage option retains only physical completed
coupling endpoints for those two verification months, not full A/B-stage arrays.
Original monitors, local histories, stage-average/source-energy quadratures,
cellwise closure and compact physical ledgers remain. Float64 actual integrated
process contributions are stored in the existing interval-mean K/day format
with real-calendar durations, independently of snapshot tendencies.

The first month and both early quarter-day comparisons completed successfully.
A reporting interruption then occurred when a second hemisphere attempted to
create the same append-only status filename. It was **not a physical or accuracy
failure**. All accepted model/control/reference files were hash-verified and
retained; neither the month nor either reference was rerun. A separate resume
plan and source archive identify the bookkeeping correction. Unique per-check
progress files and a final four-check acceptance replace that repeated-write
attempt, while its original northern status record and failure log remain.

All four bounded comparisons passed, at every original scope and common
completed half-day endpoint (56 dates in February1979,58 in February1980):

| Window / hemisphere | Largest RMS K | Largest area-weighted p99 K | Largest local absolute difference K |
|---|---:|---:|---:|
| Early North | 0.000306259 | 0.00171762 | 0.00215144 |
| Early South | 0.0000235471 | 0.0000725074 | 0.000901608 |
| Developed North | 0.000129780 | 0.000633870 | 0.00157034 |
| Developed South | 0.0000353398 | 0.000120477 | 0.00138752 |

### Diagnosed observer cancellation, not a relaxed physical guard

South October1980 stopped after20.5 completed days at the additional gross/signed
quadrature roundoff assertion. Direct signed quadrature equalled the physical
kernel's value **exactly**:782,311,763.8964975 K m³. Separately accumulated signed
up/down spatial sums differed from that value by−2.7656555e−5 K m³, just outside
the diagnostic estimate2.7625237e−5. The up/down sums were1.2317843e9 and4.4947255e8;
their apparent absolute scale was1.6812569e9 K m³.

Mixed-sign temperature anomalies cancel **inside** each spatial sum. Its
floating-point error must scale with `sum(abs(divergence * temperature))`,
not `abs(sum(...))`. The measured native absolute scale is2.7828203e12 K m³;
the same original operation-count multiplier gives a0.0457254 K m³ error bound.
No arbitrary tolerance multiplier is introduced. The original spatial-net bound
and its discrepancy remain in the evidence and new observer records.

A narrow diagnostic replay reproduced the original assertion and re-raised it,
without accepting a trajectory. The controlled recorded-case test verifies that
the native-absolute bound covers cancellation while an incorrect direct signed
quadrature still fails the unchanged rtol1e−12/atol1e−9 assertion. Original solver,
absolute/relative physical-budget, cellwise, CFL and half/quarter accuracy limits
are unchanged. No physical update, source, parameter, clipping or recentering
changed; the corrected quantity is the observer's derived floating-point scale.

The incomplete South October month alone was retried from its unchanged September
model checkpoint using the already accepted new-control September/October endpoints.
Its original failed directory remains; accepted output is under
`resumed/model/south/1980-10/`, selected by the explicit recovery plan. Every
completed month and reference was reused. Original, diagnostic-replay and resumed
execution sources/logs remain distinct. The replay and discarded incomplete
fragment are additional computational cost, not additional scientific experiments.

## O02-matched response analysis

Use the exact original sparse overlap-volume operator,22,052 O01-T common
footprints, active-overlap areas, basin definitions, original Argo A/B windows,
sampling ranges, observed EOF basis and saved stratified spatial pairs.
V02-R and annual24 use the same60 completed integration-month endpoints,
excluding initialization. Argo A/B remainFebruary2008–January2013 and
February2013–January2018: statistical comparison of noncoeval samples, not
matched-period forecast skill. The previously qualified mapped source convention
and flagged observational estimates remain as in O02.

Reuse original O02 baseline/Argo summary statistics and EOF patterns/eigenvalues;
compute only the new trajectory's corresponding products. Leading-pattern
similarity uses weighted spatial matching and1/3/5-dimensional principal
subspaces. Project new temperature anomalies onto the unchanged2008–2018
observed basis, which includes A/B and is not an independent holdout. No
cross-period temperature PC-time correlations or Argo tuning occur.

Local variance uses population1/N after each footprint's temporal mean removal;
pooled raw space-time variance and regional-mean variance remain distinct.
Repeat the own-window calendar-month-removal comparison and exclude-first12
initial-adjustment sensitivity on identical model/Argo samples. H bins remain
<50,50–150,≥150 m. Persistence uses O02's pairwise Pearson lag estimator;
coherence uses its original within-basin pairs and physical-area-product weights.
All conclusions are about the **combined** turbulent/stress forcing upgrade.
Offline source substitutions do not isolate their dynamical effects.

## Stochastic readiness and retained physical limitations

The original48-dimensional V03-B diagnostics remain unchanged. With constant
regression beta, forcing covariance can still vary seasonally through
`Cov(F | month) = beta Cov(PC | month) betaᵀ`; year-round slopes do not impose
year-round-constant forcing variance. The supplied-PC interface does not make
future realizations Gaussian, independent, white or automatically mean zero.
No stochastic generator was fitted.

Raw turbulent flux remains a proxy that may contain ocean-driven exchange and
overlap with separate damping. Radiation, feedback adjustment, prescribed
zero subsurface inflow, artificial reservoirs, fixed H, unresolved frontal
processes and surface-proxy background gradients retain their earlier physical
limitations. Greater source amplitude cannot by itself validate the model or
guarantee improved temperature persistence/spatial complexity.

## Cost, preservation and completion

Preflight estimated3 GB outputs,3.5 GB peak memory and roughly5 minutes coefficient
preparation plus20–25 minutes model/control integration and bounded checks.
Selected coefficient preparation actually took180.129 s. Original source bytes
for the two opt-in extensions were archived before editing; all original
scientific records and V03-B's rejection are preserved. Historical execution
hashes are never rewritten to match the new live source tree.

## Central temperature comparison

The table uses unchanged O02 support:22,052 footprints and191.618811 million km²
of active-overlap area. “Global” in machine-readable results means these common
modelled extratropics, not the whole global ocean. Time weighting is equal monthly
samples. Initialization is excluded. Argo windows are noncoeval with the models.

| Quantity on common support | V02-R | V03-B2 annual24 | Argo A | Argo B |
|---|---:|---:|---:|---:|
| Area-mean local temporal variance K² | 0.031961 | **0.044641** | 0.181189 | 0.221601 |
| Area-mean local temporal std K | 0.15818 | **0.18701** | 0.37177 | 0.41012 |
| Pooled raw space-time variance K² | 0.041567 | 0.056288 | 0.205086 | 0.248824 |
| EOF1 absolute eigenvalue K² | 0.009838 | 0.011685 | 0.018887 | 0.028004 |
| EOF1 variance fraction | 30.78% | 26.18% | 10.42% | 12.64% |
| First-five EOF variance fraction | 77.22% | **73.74%** | 35.94% | 38.16% |
| First-five observed-basis projected variance K² | 0.004924 | 0.006141 | 0.031875 | 0.060113 |
| Mean local lag1 correlation | 0.8081 | **0.8093** | 0.5759 | 0.5959 |
| Combined-domain regional-mean lag1 correlation | 0.8011 | 0.8343 | 0.8269 | 0.9037 |
| North Atlantic400–800 km coherence | 0.7444 | 0.7547 | 0.4610 | 0.4843 |

Local temporal variance, pooled variance and variance of a regional mean are
different estimators. The18.18% increase in sqrt(area-mean local variance) is
not the same statistic as the area-mean local std in the table. Annual24's
standard-deviation amplitude ratio to Argo is0.496/0.449, versus0.420/0.380 for
V02-R. Substantial amplitude loss remains.

The original six overlapping Argo five-year windows span0.18119–0.22747 K²
combined local variance. Annual24 remains below every one of them. Those windows
are descriptive sampling context, not independent confidence intervals.

## Regional, geographical and depth dependence

| Region: area-mean local variance K² | V02-R | V03-B2 | Argo A | Argo B |
|---|---:|---:|---:|---:|
| North | 0.05236 | 0.07415 | 0.23282 | 0.30487 |
| South | 0.02149 | 0.02948 | 0.15467 | 0.17883 |
| North Atlantic | 0.04075 | 0.06426 | 0.24943 | 0.30052 |
| North Pacific | 0.06445 | 0.08465 | 0.24407 | 0.32921 |
| South Atlantic | 0.01691 | 0.02187 | 0.20662 | 0.26404 |
| Southern Indian | 0.02666 | 0.03586 | 0.20108 | 0.20395 |
| H<50 m | 0.08153 | 0.12621 | 0.17976 | 0.23920 |
| 50≤H<150 m | 0.03391 | 0.04852 | 0.18898 | 0.22718 |
| H≥150 m | 0.02107 | 0.02486 | 0.15994 | 0.20429 |

Variance rises over82.81% of common area, rather than by a uniform scalar
amplitude factor. It remains lower than Argo on94.74%/97.61% of area, compared
with96.87%/99.13% for V02-R. Variance-pattern correlations improve modestly to
0.339/0.336 from0.302/0.310. Ratio/difference maps retain the full values and
unchanged support, with no amplitude clipping.

Shallow-H variance rises about55%, deep-H variance only18%. Deep-H variance
still amounts to15.5%/12.2% of Argo A/B. The large deep-layer deficit survives;
this is not evidence to retune H, damping or diffusivity. The combination of
fixed heat capacity, dynamical filtering, forcing structure and sampling remains
inseparable in these geographical associations.

## Distributions, structure and persistence

Common-support raw p01/p99 change from−0.614/+0.468 K to−0.718/+0.558 K,
versus−1.233/+1.210 and−1.258/+1.465 in Argo. Area-time fraction with|Theta′|>1 K
rises from0.271% to0.369%, still well below3.655%/5.103%. Common-support sampled
extrema are−2.243/+4.608 K, versus V02-R−1.939/+3.366 K. These limited samples
and mapped observational flags do not establish rare-event probabilities.
Raw area-time mean changes from−0.00845 to+0.00778 K; no recentering was applied
to the prognostic trajectory to remove that change.

Absolute leading-mode energies increase, while first-five fractional concentration
falls only3.48 percentage points. Strong concentration persists. Global five-mode
subspace mean cos² relative to Argo A/B is0.105/0.124, versus V02-R0.127/0.120:
there is no uniform structural improvement. Basin similarities are mixed, e.g.
North Atlantic0.396/0.342, North Pacific0.389/0.360, South Atlantic0.417/0.248.
The annual24–V02-R global score is0.632. Full1/3/5-mode angles, spatial matching,
spectra and retained new patterns are saved; mode ordering/signs are not treated
as physical identities.

Variance projected on the fixed first-five observed directions rises24.7% in
absolute terms,0.004924→0.006141 K². Its **fraction** of total model variance
falls15.41%→13.76%, and it remains far below Argo0.03188/0.06011 K². A lower
fraction therefore does not mean less absolute projected energy, nor does the
absolute increase establish observational validation.

Mean local lag1 persistence is effectively unchanged,0.808→0.809, and remains
much greater than0.576/0.596. The combined regional mean becomes more persistent
(0.801→0.834); that statistic is distinct from local persistence and lies between
Argo A/B regional values. All regional/local lags1–12 retain original pair counts.
No AR(1), decadal persistence or independent-PC-time skill claim is made.

|400–800 km temperature coherence | V02-R | V03-B2 | Argo A | Argo B |
|---|---:|---:|---:|---:|
| North Atlantic | 0.744 | 0.755 | 0.461 | 0.484 |
| North Pacific | 0.781 | 0.785 | 0.475 | 0.512 |
| South Atlantic | 0.816 | 0.795 | 0.414 | 0.360 |
| Southern Indian | 0.805 | 0.804 | 0.333 | 0.334 |

Only South Atlantic coherence decreases noticeably; every model basin remains
far more coherent than the mapped observations. More atmospheric predictors
thus help amplitude and slightly broaden the temperature EOF spectrum without
resolving persistence or spatial smoothing. This is a combined turbulent/Ekman
forcing response, not separate dynamical attribution to either mechanism.

Own-window calendar removal gives global variances0.02940/0.04106/0.16360/0.20248
K² for V02-R/annual24/Argo A/B. Excluding the first12 months gives
0.03271/0.04564/0.18174/0.21653 K². The major amplitude conclusion survives both
limited sensitivities. The latter does not establish a stationary spun-up state;
initial adjustment and time-varying historical forcing cannot be separated here.

## Integrated budgets and numerical findings

Actual full-domain signed contributions (10²¹ J), integrated over the same60
months. Sources can have nonzero five-year means despite full-training monthly
anomaly means being zero; a finite historical subset need not be mean zero.

| Actual model contribution | V02-R | Annual24 |
|---|---:|---:|
| Turbulent atmospheric forcing | +7.62354 | +17.29202 |
| Anomalous Ekman-gradient heating | −8.61197 | −4.62994 |
| Surface damping | +3.35143 | −4.96037 |
| Horizontal advective flux | −2.86863 | −1.45453 |
| Horizontal divergence correction | +1.54333 | +1.30620 |
| Paired vertical exchange | −1.96055 | −8.06253 |
| Conservative horizontal diffusion | approximately0 | approximately0 |
| Signed final heat-content change | −0.92285 | −0.50916 |

Damping's sign changes because the state changes, not because gamma changed.
These signed terms cannot be interpreted as variance-production terms. Actual
boundary import/export are−3.25506/−1.80053e21 J: their difference gives the
−1.45453e21 J advective flux. Down-A anomaly departure is6.75574e21 J and
retained split mismatch−5.95584e17 J. Thus boundary net import−down-A+split
mismatch is−8.21087e21 J, equal to flux+divergence correction+vertical exchange.
The mismatch is not forced to zero or counted twice. Signed anomaly transport
can be negative even when its physical volume flow is outward/inward.

All240 accepted monthly model/control cases pass original solver, CN stage-average,
independent source-energy, cellwise, CFL and monthly heat-budget checks. Maxima
across both trajectories are2.385e−9 W/m² physical residual (limit1e−6),
1.003e−14 relative physical residual (1e−10),2.758e−13 stage-relative heat residual
(1e−10),4.401e−15 advection-relative residual (1e−10),1.508e−13 monthly relative
heat residual (1e−8), CFL0.241167 (0.25), and cellwise tolerance ratio0.001115 (1).

Independent state/process continuity agrees within1.78e−15 K using the original
verification tolerance. Twenty-four actual model/control source comparisons at
February1979, February1980 and January1984 agree within1.25e−16 K/day after the
original polar reduction. Runtime input/configuration/geometry identities and
all archived monthly execution-source versions verify.

Model internal-stage extrema are−2.375…+4.929 K; the separate control spans
−2.874…+6.267 K. Model maximum neighbour contrast is0.56359 K and gradient RMS
0.18531 K/100km. The existing approximate stiff-mode projection reaches
1.20067e−4 K, still small compared with resolved anomalies. Bounded accuracy
checks and full-trajectory finite/physical monitors passed; these descriptive
envelopes do not remove CN's stiff-mode limitation or establish universal future
local accuracy. No anomaly was clipped, smoothed or physically recentered.

## Measured costs, products and verification

| Measured workload | Seconds |
|---|---:|
| Selected native/runtime coefficient preparation | 180.129 |
| Accepted60-month model loops, both hemispheres | 696.716 |
| Fresh60-month matched-control loops | 205.239 |
| Four bounded quarter-day reference loops | 28.995 |
| Model/control output writes | 45.599 |
| O02-matched response analysis and four figure families | 16.464 |

Accepted model+control loops total901.955 s (15.03 minutes). Timings include
existing observers and are not controlled speed comparisons with V02-R.
Discarded incomplete-fragment work and its diagnostic replay were not fully
instrumented and are explicitly excluded from accepted-loop totals. The final
continuation invocation's636.290 s includes setup/revalidation but excludes
earlier accepted work, so it must not be called total task runtime. Implementation,
test, hashing and review time is additional.

Retained products occupy approximately1.85 GB before final sealing, below the
3 GB estimate; finalization and the publication receipt record exact later bytes.
Memory was estimated at3.5 GB; polled production RSS was roughly1.0–1.4 GB,
which is not an instrumented peak. Raw inputs, pressure EOFs, geometry and Argo
records remain references. No full forcing cubes, rejected seasonal products,
fold coefficient maps, full internal stages or Cesium assets were created.

The61-state monthly index references explicit shared zero initial fields and
each phase/hemisphere's60 float64 accepted endpoints; it avoids a redundant full
trajectory cube. Actual interval-mean process fields, integrated ledgers, scalar
monitors, completed numerical-check states, authoritative packed native slopes,
runtime slopes, original failed attempts and source archives remain independently
available. The South October recovery path is explicit in that index.

Exactly four PNG/PDF figure families are retained in
[the response directory](../runs/scientific_analysis/v03b2_expanded_annual_forcing/response/):
[1: amplitude](../runs/scientific_analysis/v03b2_expanded_annual_forcing/response/figure_1.png),
[2: EOF energy/concentration](../runs/scientific_analysis/v03b2_expanded_annual_forcing/response/figure_2.png),
[3: persistence/coherence](../runs/scientific_analysis/v03b2_expanded_annual_forcing/response/figure_3.png),
[4: regional evolution/physical budgets](../runs/scientific_analysis/v03b2_expanded_annual_forcing/response/figure_4.png).
Spatial ratio maps, all regional/depth statistics, full spectra, subspace/projection
results and distributions are retained as compact NetCDF/JSON products.

**465 Python tests pass**, with Ruff lint and formatting checks for287 Python
files. The existing Starlette/httpx deprecation warning remains. No frontend
code or default configuration changed. Original V02-R, O01/O01-T, O02, V03-A,
V03-B, atmospheric inputs and protected products are preserved. Two live source
files intentionally differ from historical whole-tree fingerprints: the generic
forcing dimension and opt-in monthly-runner/observer extensions. Their original
bytes were archived before editing, final changes are declared, and every
historical execution archive retains its original hashes. Historical seals are
not rewritten to conceal those expected live-source discrepancies.

```sh
# Existing products: read-only integrity and preservation verification.
.venv/bin/python experiments/run_v03b2_annual_forcing.py verify
```

Annual24 is a better supported atmospheric reconstruction and a useful retained
candidate for subsequent explicitly authorized controlled experiments. It
partly reduces the temperature variance deficit and modestly reduces EOF
concentration, while leaving major amplitude, local-persistence and spatial-
coherence discrepancies. It is not a cure, causal attribution to individual
sources, independent ocean validation or an automatic new default. No radiation,
feedback adjustment, regularization, stochastic generation, parameter tuning,
additional ocean sensitivity or V03-C was undertaken.
