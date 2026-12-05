# V04-D — Unreconstructed historical atmospheric forcing sensitivity

**Atmospheric PC reconstruction is a material, partial bottleneck, not the sole
origin of the deficiencies.** Unreconstructed forcing increases local temperature
variance by53.97% without incoming subsurface anomalies and36.97% with them.
Local persistence, spatial coherence and EOF concentration decrease, but remain
excessive. Deep-H variability barely improves when the prescribed subsurface
source is included. Observed-basis projected variance and EOF subspace agreement
**worsen**; additional spatial complexity does not establish the correct patterns.

The fresh control, D0 and D1 completed all60 intervals and61 endpoints; all eight
bounded accuracy comparisons and360 independent monthly audits pass. Recommend
**one bounded subsequent assessment of how a statistical atmospheric
representation can retain the measured missing variability and signed
covariances**, with the unresolved forcing–feedback qualification. No new modes,
residual fit, stochastic generation or further sensitivity is executed. The
historical driver is not promoted, and existing defaults/references remain intact.

## Controlled question and immutable references

Test whether the pressure-PC representation materially limits temperature
amplitude, spatial structure, EOF complexity, persistence and deep-H variability.
Use [the configuration](../configs/v04d_unreconstructed_atmospheric_forcing.toml),
retaining the updated Czaja fixed-layer architecture and [notation](notation.md).
Context is [V03-A](v03a_atmospheric_forcing_characterization.md),
[V03-B](v03b_expanded_seasonal_forcing.md),
[V03-B2](v03b2_expanded_annual_forcing.md),
[V03-C](v03c_temperature_variability_budget.md),
[V03-D](v03d_zero_diffusion.md), [V03-F](v03f_radiative_forcing.md),
[V03-G](v03g_surface_feedback.md), [V03-H](v03h_effective_surface_exchange.md),
[V04-A](v04a_subsurface_anomaly_diagnosis.md),
[V04-B](v04b_prescribed_subsurface.md),
[V04-C](v04c_statistical_subsurface_memory.md),
[O01-T](o01t_argo_potential_temperature.md),
[O02](o02_statistical_evaluation.md),
[V02-R](v02r_fixed_layer_baseline.md) and [M01](m01_storage_cleanup_completion.md).
Their original evidence and rejection/acceptance decisions remain unchanged.

One prognostic fixed-layer temperature, fixed geographically varying late-winter
H, CNES/E3 mean advection, paired vertical exchange, subduction departure of
the existing anomaly, original artificial horizontal boundaries, γ=16.072239642825945
W/(m² K), κ=1000 m²/s, rho1025 kg/m³ and cp3990 J/(kg K) are unchanged.
Half-day Crank–Nicolson/A–B–A, CFL0.25, CG rtol1e−14 and original absolute/
relative physical and numerical acceptance guards are retained. No runtime solver
or prior source file is modified. No variable Ekman advection, radiation,
statistical memory, extra prognostic temperature or seasonal H is introduced.

Use exactly 1 February 2008–1 February 2013, 60 calendar intervals and61 endpoints,
all starting from exactly zero. B0/B1 are the existing contemporary V04-B
annual24 trajectories, reused by reference. D0 supplies original unreconstructed
ERA5 turbulent/Ekman targets with zero incoming subsurface anomaly; D1 adds
exactly B1's saved prescribed source. A single fresh raw-ERA5 no-advection/
no-obduction control retains damping/diffusion and supplies the same physical-time
boundary interpolation to D0 and D1. Earlier controls are not reused for those
boundaries. B0 and B1 are never rerun.

## Original source targets, support and conservation

Reuse globetest's original read-only ERA5 file
`backend/data/3fa99ca792816ec2a9b65bf822235b4a.nc`,574 consecutive months
January1979–October2026,721×1440 native0.25° coordinates. Actual metadata verifies:

| Variable | Parameter | Units and sign |
|---|---:|---|
| `avg_slhtf` | 235034 | Monthly mean latent flux, W/m², downward positive |
| `avg_ishf` | 235033 | Monthly mean sensible flux, W/m², downward positive |
| `avg_iews` | 235041 | Monthly mean eastward stress, N/m² |
| `avg_inss` | 235042 | Monthly mean northward stress, N/m² |

Subtract the **existing saved574-month calendar climatologies** from the original
joint surface-regression products, with checked1979-01/2026-10/574-sample metadata.
These target climatologies are independent of whether12 or24 pressure modes are
used. Do not subtract an experiment-period mean, fit new coefficients, add an
intercept, calibrate amplitude or convert mean rates into accumulations.
Independent full-record climate checks at one retained point per native tile
match exactly; original fingerprints and target-preparation code are retained.

Calculate native anomalous Ekman heating with the original linear operator:
`Mx'=tau_y'/(rho*f)`, `My'=-tau_x'/(rho*f)` and
`Q_Ek'=-rho*cp*(Mx'*gx+My'*gy)` W/m². Retain the original rotation constant,
10–85° cutoff, wet mask, strict finite-gradient support and original fixed
background SST-gradient proxy. No evolving anomaly gradient is used; mean
advecting circulation remains unchanged. Independent direct formula checks
match the original unit-stress linear response. Unsupported native heating
contributes zero to the original full active-area denominator, with no partial
support inflation.

Aggregate native heat by original physical active area. Signed native-to-coarse
heat-rate sums agree within1.02e−14 relative error. Native annual24 slopes
aggregate **exactly** to the existing computational coefficient maps, checking
recovery of the original reconstructed representation through the same supplied
source interface. Preserve `86400*Q/(rho*cp*H)` K/day scaling and the shared-polar
one-thermal-degree-of-freedom projection, which conserves volume-weighted heat.
Focused tests verify zero and signed responses, real date selection, missing
support rejection, weighting, fixed-H units and polar conservation.

Retain only the60-month float64 computational source fields (108,140,744 bytes
combined), their coordinates/support flags and references to immutable geometry.
No raw archive, native full-record forcing cube, pressure EOF or prior trajectory
is duplicated. D1 reads V04-B's `model_grid_subsurface_source.nc` directly,
SHA256 `8156d7cc93134afabe4cd8a12144b2e09b061c4c41e16f24e3515066a664ed4e`.
Its original partial-coverage incoming allocation and zero-anomaly fallback remain
unchanged, with the full original relaxation sink. The Argo in-situ/PSS78
thermodynamic qualification, flagged mapped sub-freezing estimate and noncommuting
native-H/coarse/footprint mapping limitations are not corrected or concealed.

## Contemporary atmospheric reconstruction losses

Use exactly February2008–January2013 on the original O02 volume operator,
common support and physical-overlap-area statistical weights. Apply the linear
operator to tendencies before their moments. Population variance centres each
local60-month record; signed source means retain the original climate reference.

| Tendency component | Target variance | Annual24 variance | Residual variance | Reconstruction/residual covariance |
|---|---:|---:|---:|---:|
| Turbulent | 3.37086e−5 | 1.20524e−5 | 2.17773e−5 | −6.05243e−8 |
| Ekman | 7.90664e−6 | 4.93299e−6 | 3.00091e−6 | −1.36337e−8 |
| Combined | 4.28061e−5 | 1.88931e−5 | 2.45838e−5 | −3.35408e−7 |

All entries are K²/day². Verify `target=reconstruction+residual` and
`var(target)=var(reconstruction)+var(residual)+2cov` independently; the largest
area-mean identity residual is order1e−22 K²/day². Annual24 retains44.14% of
combined variance on these contemporary months;1979–1984 statistics are not
substituted. Turbulent/Ekman signed covariance, correlations with the unchanged
mapped B1 source, regional/H variance, local/regional persistence, full distance/
direction pair bins, absolute EOF spectra, three-month/annual variability and
native W/m² moments are retained in the compact forcing diagnostics.

The raw combined tendency mean is−0.00053725 K/day versus annual24−0.00001074
K/day. Five-year means need not vanish under the full-record climate. This
low-frequency/mean representation difference is retained rather than silently
removed. Variance and signed heat-content response must be interpreted separately.

## Physical qualification and evaluation policy

Raw turbulent ERA5 exchange contains both atmospheric influences and
ocean-temperature-dependent exchange. Explicit gamma is retained for the
controlled comparison. Bypassing the PC reconstruction also changes the
magnitude and structure of retained feedback-related variability; it does not
solve [V03-G/H's forcing–feedback separation](v03g_surface_feedback.md).
This is a diagnostic historical sensitivity, not uniquely identified atmosphere-only
forcing, a permanent architecture or a rigorous upper bound on attainable
agreement. Additional forcing variance need not produce proportional temperature
variance or improve observations.

Combined forcing's local monthly lag1 is0.0302 target,0.0613 annual24 and0.0990
residual; regional-mean lag1 is0.1822/0.4580/0.2798. Leading EOF energies are
3.81814e−6/2.67608e−6/1.54275e−6 K²/day², with explained fractions
8.92%/14.16%/6.28%. At400–800 km, target/annual24 correlations are
0.648/0.737 North Atlantic,0.652/0.806 North Pacific,0.645/0.803 South Atlantic
and0.626/0.823 Southern Indian. These forcing statistics establish lost amplitude
and spatial complexity, without predicting the temperature response.

Shallow/middle/deep combined target variances are1.87191e−4/4.79810e−5/1.24457e−5
K²/day², versus annual24 7.71396e−5/2.05362e−5/7.86707e−6.
Three-month target/annual24 variances are1.47147e−5/7.00550e−6 K²/day²
(19 complete windows); annual values are3.37077e−6/1.72914e−6 (four complete
calendar years). Turbulent/Ekman covariance is+5.95403e−7 target and+9.53863e−7
annual24 K²/day²; regional signs differ.

Covariance of combined forcing with the **actual unchanged coarse prescribed
subsurface tendency after observation mapping** is−1.22147e−6 target,
+7.86250e−8 annual24 and−1.30009e−6 residual K²/day². This material sign/structure
change reinforces the forcing–feedback qualification: raw exchange and
subsurface forcing cannot be treated as independent source variances.

Compare B0/B1/D0/D1 and Argo A using the unchanged22,052 O02 footprints,
physical-volume temperature operator, physical-area weights, regions/H bins,
observed EOF basis and spatial pair selections. Exclude initialization. Model
month-end states differ in temporal meaning from mapped monthly Argo estimates;
B1/D1 also use Argo-conditioned prescribed sources. Do not call this independent
predictive validation or infer robust decadal/interdecadal spectra from five years.

Retain local temporal variance, mean local standard deviation and RMS local
variability as distinct estimators; regional-mean variance, raw/centred anomaly
distributions, all12 local/regional ACF lags, all distance/direction bins,
absolute EOF energies/fractions, basis projections/subspace agreement and native
roughness/checker diagnostics. Evaluate calendar-anomaly removal, first-year
exclusion, fully supported interior and support-boundary-adjacent sensitivities
without changing the primary support.

Finite contrasts are D0−B0, D1−B1, B1−B0, D1−D0 and
`(D1−D0)−(B1−B0)`. They do not provide a unique additive causal variance
decomposition. The atmospheric change also changes the independent horizontal
boundary-control history; actual signed imports/exports and control statistics
must accompany local-heating interpretation.

Use actual saved integrated increments and exact calendar durations for
V03-C endpoint quadratic allocations, at zero and fixed local temporal-mean
references. Apply the linear observation operator before forming products.
Report native/common and area/volume normalizations distinctly, in K²;
signed physical heat ledgers are in J. Monthly endpoint allocations are not
instantaneous variance production or a decomposition of time-mean variance.

## Central contemporary temperature comparison

All values use the same60 completed endpoints,22,052 original footprints and
population local temporal variance. EOF1 is one mode; EOF5 is the first five
combined. Projected variance uses O02's original five-pattern observed basis.
RMS variability is the square root of the area-mean local variance, distinct
from the area mean of local standard deviations. Regional variance refers to
the single area-mean time series, not pooled space/time variance.

| Metric | B0 | B1 | D0 | D1 | Argo A |
|---|---:|---:|---:|---:|---:|
| Local variance, K² | 0.042920 | 0.053469 | 0.066085 | 0.073237 | 0.181189 |
| Local variance / Argo A | 23.69% | 29.51% | 36.47% | 40.42% | 100% |
| Mean local standard deviation, K | 0.184928 | 0.207720 | 0.232445 | 0.246448 | 0.371770 |
| RMS local variability, K | 0.207172 | 0.231234 | 0.257069 | 0.270623 | 0.425663 |
| Regional-mean variance, K² | 0.00059819 | 0.00062029 | 0.00083084 | 0.00094485 | 0.00102579 |
| Mean local lag1 | 0.7935 | 0.8104 | 0.7398 | 0.7473 | 0.5759 |
| Regional-mean lag1 | 0.9253 | 0.9232 | 0.9122 | 0.9229 | 0.8269 |
| Leading EOF energy, K² | 0.012167 | 0.013641 | 0.013466 | 0.014170 | 0.018887 |
| Leading EOF fraction | 28.35% | 25.51% | 20.38% | 19.35% | 10.42% |
| EOF5 fraction | 73.95% | 70.94% | 57.53% | 56.72% | 35.94% |
| Observed-basis projected variance, K² | 0.010986 | 0.013837 | 0.010412 | 0.012017 | 0.031875 |
| Local-variance-pattern correlation | 0.2429 | 0.5153 | 0.2651 | 0.4438 | 1 |
| Five-EOF subspace mean squared cosine | 0.2286 | 0.3042 | 0.1847 | 0.2166 | 1 |
| Signed area/time mean anomaly, K | +0.003166 | −0.005686 | −0.087551 | −0.096411 | −0.035325 |

D0/D1 mean-local-standard-deviation ratios are62.52%/66.29% of Argo A; RMS
variability ratios60.39%/63.58%. Regional-mean variance reaches81.00%/92.11%,
while local variance remains much lower. Leading absolute EOF energies reach
71.30%/75.02% of Argo A, but projected variance falls from34.47%→32.66% without
subsurface source and43.41%→37.70% with it. Full regional/H ratios, projected
components, absolute EOF spectra and subspace angles are retained in
[the response products](../runs/scientific_analysis/v04d_unreconstructed_atmospheric_forcing/response/).
Do not equate a less concentrated spectrum with recovery of observed spatial modes.

| Region / H group, local variance K² | B0 | B1 | D0 | D1 | Argo A |
|---|---:|---:|---:|---:|---:|
| North Atlantic | 0.070531 | 0.096599 | 0.087566 | 0.106676 | 0.249427 |
| North Pacific | 0.084015 | 0.091757 | 0.116011 | 0.118976 | 0.244066 |
| South Atlantic | 0.026878 | 0.041428 | 0.039654 | 0.049717 | 0.206617 |
| Southern Indian Ocean | 0.026514 | 0.039474 | 0.051134 | 0.060861 | 0.201085 |
| H<50 m | 0.090870 | 0.094763 | 0.183764 | 0.186340 | 0.179761 |
| H50–150 m | 0.048689 | 0.057234 | 0.075781 | 0.081150 | 0.188979 |
| H≥150 m | 0.021705 | 0.038506 | 0.026282 | 0.038846 | 0.159940 |
| Fully supported ≥100 km interior | 0.041887 | 0.053542 | 0.060112 | 0.067963 | 0.189648 |
| Support-interface-adjacent | 0.049951 | 0.053687 | 0.108892 | 0.111531 | 0.125640 |

D0/D1 shallow variance is102.23%/103.66% of observed, middle40.10%/42.94%,
and deep16.43%/24.29%. Deep D1−B1 is only0.000339 K² (**0.88%**), despite a
large global atmospheric effect. Variance increases over77.93%/68.07% of common
area and moves closer to Argo A over72.48%/62.47%. The corresponding interior
closer fractions73.68%/62.63% show that gains are geographically widespread,
although boundary-adjacent variance gains are disproportionately large.
North Atlantic D1 improves local variance error over only44.02% of area;
regional aggregate gains do not imply improvement everywhere.

## Persistence, distance dependence, distributions and numerical texture

Mean local ACF values through12 months (groups of four successive lags):

| Record | Lags1–4 | Lags5–8 | Lags9–12 |
|---|---|---|---|
| B0 | .7935,.6073,.4532,.3305 | .2215,.1145,.0341,−.0231 | −.0664,−.1086,−.1247,−.1452 |
| B1 | .8104,.6352,.4932,.3764 | .2732,.1710,.0875,.0238 | −.0285,−.0780,−.1063,−.1382 |
| D0 | .7398,.5242,.3626,.2422 | .1473,.0523,−.0103,−.0623 | −.0974,−.1320,−.1516,−.1617 |
| D1 | .7473,.5368,.3805,.2624 | .1702,.0805,.0169,−.0392 | −.0789,−.1166,−.1400,−.1578 |
| Argo A | .5759,.3625,.2617,.1932 | .1373,.0928,.0534,.0192 | −.0057,−.0364,−.0737,−.1166 |

Early-lag persistence improves, but remains excessive. Later-lag negative
correlations are not uniformly closer to Argo. D1's regional lag1 barely changes
from B1. Every12-lag regional series and its actual59→48 pair counts, including
all regions/H bins, are retained in
[statistics.json](../runs/scientific_analysis/v04d_unreconstructed_atmospheric_forcing/response/statistics.json).
This is descriptive five-year persistence, not robust decadal inference.

Original area-product-weighted, common-footprint spatial pair correlations:

| Basin / record | 0–100 km | 100–200 | 200–400 | 400–800 | 800–1600 | 1600–3200 |
|---|---:|---:|---:|---:|---:|---:|
| North Atlantic B0 | .9937 | .9707 | .8930 | .7396 | .4213 | .0356 |
| North Atlantic B1 | .9902 | .9606 | .8672 | .6921 | .3664 | −.0162 |
| North Atlantic D0 | .9842 | .9517 | .8500 | .6683 | .3462 | .0140 |
| North Atlantic D1 | .9827 | .9457 | .8363 | .6450 | .3330 | .0084 |
| North Atlantic Argo A | .8849 | .7562 | .5852 | .4610 | .2330 | .0050 |
| North Pacific B0 | .9927 | .9791 | .9243 | .8004 | .5203 | .1162 |
| North Pacific B1 | .9869 | .9691 | .9001 | .7684 | .4848 | .0880 |
| North Pacific D0 | .9782 | .9448 | .8271 | .6476 | .4092 | .1124 |
| North Pacific D1 | .9757 | .9418 | .8190 | .6447 | .3977 | .1079 |
| North Pacific Argo A | .8779 | .7913 | .6023 | .4754 | .2860 | .0401 |
| South Atlantic B0 | .9902 | .9707 | .9088 | .8036 | .5462 | .1059 |
| South Atlantic B1 | .9814 | .9489 | .8535 | .7116 | .4584 | .1161 |
| South Atlantic D0 | .9752 | .9331 | .8072 | .6448 | .3847 | .0449 |
| South Atlantic D1 | .9719 | .9216 | .7865 | .6145 | .3736 | .0706 |
| South Atlantic Argo A | .8754 | .7456 | .5276 | .4143 | .2463 | .0460 |
| Southern Indian B0 | .9924 | .9716 | .9068 | .7666 | .4686 | .0240 |
| Southern Indian B1 | .9853 | .9503 | .8562 | .6894 | .4000 | .0311 |
| Southern Indian D0 | .9700 | .9257 | .7905 | .6139 | .3331 | −.0030 |
| Southern Indian D1 | .9674 | .9151 | .7642 | .5728 | .3044 | .0037 |
| Southern Indian Argo A | .8662 | .7072 | .4597 | .3326 | .1843 | .0294 |

Spatial excess decreases substantially, especially beyond200 km, but remains
large at shorter distances; the longest bins do not improve uniformly.
Directional results retain the original supported selections in every bin.
For example North Atlantic400–800 km zonal/meridional correlations change
B0 .8573/.6425→D0 .7646/.5819 and B1 .8073/.6052→D1 .7396/.5607,
versus Argo .5078/.4154. Both directional excesses remain. Native0.5° neighbour
statistics are kept separate from these1° Argo-footprint statistics.

D0/D1 raw p01/p99 are−.8916/+.6516 K and−.9329/+.6829 K, versus
B0−.6633/+.6471, B1−.7450/+.7185 and Argo−1.2325/+1.2105 K.
The gain is not symmetric warming/cooling-tail recovery: means shift colder,
and D1's p99 decreases. Area/time fractions |Θ′|>1 K are .7504%/.9158%, versus
.3037%/.5153% B0/B1 and3.655% observed. Common-footprint extrema are
D0−2.9804/+3.0542 K and D1−3.1728/+3.0585 K, versus Argo−7.3182/+7.7584 K.

Native monthly extrema reach−5.2891/+3.1176 K D0 and−5.2866/+3.1217 K D1.
The cold extreme is February2010 at35.125°N,283.625°E,H31.334 m; warm extremes
are January2009 at20.125°N,88.625°E,H16.460 m. These are native model values,
not like-for-like validation against smoothed observational extremes.
Raw/temporally centred adjacent RMS contrasts rise B0 .02383/.02175→
D0 .04768/.04407 K and B1 .03318/.03134→D1 .05154/.04809 K.
Maximum2×2 checker contrast rises from .2455/.2467 to .5856/.5860 K.
This statistic includes frontal curvature and prescribed-source texture; it is
not alone proof of ringing. Original numerical guards and bounded refinement
checks identify no material numerical acceptance failure. No clipping, filtering,
diffusivity change or new texture threshold is introduced.

## Factorial effects, controls and actual boundary exchange

| Global local-variance contrast | K² |
|---|---:|
| D0−B0: atmospheric representation, zero subsurface | +0.023164 |
| D1−B1: atmospheric representation, prescribed subsurface | +0.019767 |
| B1−B0: subsurface with annual24 | +0.010549 |
| D1−D0: subsurface with unreconstructed forcing | +0.007152 |
| Interaction: (D1−D0)−(B1−B0) | −0.003397 |

The subsurface variance increase is24.58% with reconstructed atmosphere and
10.82% with unreconstructed atmosphere. Its dynamical importance remains,
but its effect depends on the atmospheric representation. Finite statistical
interaction can arise from signed covariance even in a linear state response;
it is not proof of a unique nonlinear mechanism. Complete analogous contrasts
for amplitude, regional variance, all ACF lags, EOF energies/fractions, projected
variance, spatial bins/directions, distributions, roughness and process budgets
are retained, without an additive causal interpretation.

The annual24/raw controls have local variance .060342/.091003 K² (+50.81%),
mean local lag1 .8459/.8003, leading EOF fraction28.58%/21.52% and regional
lag1 .9286/.9485. Even the raw control retains only50.23% of observed local
variance, while its regional-mean variance is147.06% of observed. Full D0 is
27.38% less variable than its control; B0 is28.87% less variable than its
control. These compare combined circulation, paired exchange and associated
boundary effects; they do not isolate individual transport processes.

| Actual signed boundary ledger, 10²² J | B0 | B1 | D0 | D1 |
|---|---:|---:|---:|---:|
| Imported anomalous heat | −0.10282 | −0.10282 | −4.18016 | −4.18016 |
| Exported anomalous heat | −0.29154 | −0.38281 | −3.26266 | −3.35353 |
| Net boundary flux: import−export | +0.18872 | +0.27999 | −0.91751 | −0.82664 |

Exports retain the original signed outgoing-anomaly convention: exporting cold
anomalies need not be a heat loss. Identical imports within each D/B pair confirm
the shared external control. The large cross-representation import change shows
why D−B cannot be attributed entirely to local heating. Absolute sums of monthly
signed imports are .76670×10²² J annual24 and4.18016×10²² J raw; these include
monthly/hemispheric cancellation and are explicitly not unavailable within-face
absolute exchange integrals. Original signed monthly ledgers remain available.

## Actual physical and quadratic budgets

Actual cumulative, zero-reference, common-footprint, area-normalized endpoint
allocations (K²), using the saved integrated increments:

| Process | B0 | B1 | D0 | D1 |
|---|---:|---:|---:|---:|
| Turbulent heating | +.423555 | +.421517 | +.887248 | +.847111 |
| Anomalous Ekman heating | +.190851 | +.188516 | +.189880 | +.191700 |
| Surface damping | −.379959 | −.455978 | −.637211 | −.693438 |
| Mean advection | +.020503 | −.013292 | +.057247 | +.031904 |
| Obduction relaxation | −.193540 | −.344026 | −.308771 | −.438078 |
| Incoming subsurface heating | 0 | +.312877 | 0 | +.280934 |
| Horizontal diffusion | −.044050 | −.082737 | −.147789 | −.173052 |
| Numerical residual | −1.45e−15 | +5.16e−16 | −1.49e−15 | +2.55e−17 |

Extra turbulent allocation is accompanied by larger damping/diffusion losses;
Ekman allocation changes little. Generalized vertical allocation is−.031149 K²
B1 and−.157143 D1, despite an identical prescribed source. Its incoming allocation
falls because the temperature trajectory/covariance changes. The original
allocation is not a prediction of variance gained by adding/removing a process.
Native/common, area/physical-volume, zero/temporally centred versions and monthly/
regional/H summaries are retained. Maximum quadratic reassembly error is
6.22e−15 K² for D0 and5.77e−15 D1. Volume-weighted K² is a quadratic
temperature measure, not physical heat content.

Signed native turbulent source energy is−1.76422×10²² J B0/B1 versus
−9.90020×10²² J D0/D1; Ekman energy is+2.33767×10²² versus+2.02516×10²² J.
Incoming subsurface energy is exactly the same−8.19868×10²¹ J for B1 and D1.
Final physical anomaly heat changes are+3.16699e20/−3.53359e20/−8.28829e21/
−8.95872e21 J for B0/B1/D0/D1. D1's signed surface-damping heat is positive
(+5.35728×10²² J), warming a cold mean, while its quadratic damping allocation
is negative. Signed heat, mean anomalies and quadratic allocations must not be
conflated. Globally conservative diffusion redistributes heat while reducing
the quadratic measure. Every separate signed process ledger is retained.

Removing calendar means gives B0/B1/D0/D1 variances .040215/.050157/.059823/
.066484 K²; excluding the first year gives .045341/.055854/.067836/.074873.
Doing both gives .041763/.051316/.059497/.065768, versus Argo .157698 K².
The gain survives both sensitivities and is not solely first-year adjustment;
the variance deficit remains. Fully supported interior gains likewise persist,
so the effect is not solely a support-boundary artifact. The primary mask stays
unchanged; no boundary correction or new sensitivity is implemented.

## Scientific decision and one subsequent action

1. **Amplitude:** PC reconstruction is a material partial bottleneck; gains are
   large, but D1 still misses59.58% of observed local variance.
2. **Spatial correlation:** reconstruction contributes to excessive coherence;
   bypassing it helps across most distances/directions, without removing the
   large short/intermediate-distance excess or improving every longest bin.
3. **EOF structure:** excessive concentration improves, but observed pattern
   alignment and projected variance worsen. Correct spatial variability has not
   been recovered merely by adding residual variance.
4. **Persistence:** local early-lag excess improves modestly; regional persistence
   remains high. A weakly persistent raw source still produces highly persistent
   controls, so PC reconstruction is not the sole origin of temperature memory.
5. **Deep H:** the remaining deficit is not primarily resolved by bypassing PCs,
   especially with the incoming source (D1−B1<1% deep variance change).

Recommend **one bounded offline assessment of a statistical atmospheric
representation that retains the relevant unreconstructed variability**, using
the measured regional/H amplitudes, spatial structure, temporal behaviour and
signed turbulent/Ekman/subsurface covariances as constraints. Explicitly retain
the raw-exchange/feedback ambiguity and the observed-pattern deterioration;
more pressure modes or larger forcing variance alone are not justified remedies.
No such fit, residual-noise model or V05 generation begins here.

Fixed-layer inertia/effective damping, unresolved exchange and internally
generated ocean memory remain plausible contributors, supported descriptively
by persistent controls and weak deep-H response, not causally isolated by this
experiment. This is not authorization for another physical sensitivity.
Keep annual24/κ1000 as the current experimental reference, V02-R as the original
accepted reference and V04-B as prescribed-source evidence. Do not promote the
unreconstructed historical forcing or reopen prior rejected closures.

## Acceptance, resources and publication

All360 monthly cases independently pass original physical/heat/source guards.
All eight early/developed comparisons pass on58/56 shared half-day endpoints
in their original scopes; reference trajectories are not spliced into production.

| Check | Maximum measured | Original limit |
|---|---:|---:|
| Half/quarter-day RMS, K | .000764575 | .005 |
| Area-weighted p99, K | .004311572 | .01 |
| Maximum local absolute difference, K | .007246546 | .05 |
| Physical solver residual, W/m² | 1.706e−9 | 1e−6 |
| Physical relative residual | 9.996e−15 | 1e−10 |
| Split-stage relative heat residual | 1.319e−13 | 1e−10 |
| Advection relative heat residual | 3.151e−15 | 1e−10 |
| Monthly relative heat residual | 2.870e−14 | 1e−8 |
| Absolute-face CFL | .241167 | .25 |
| Cellwise closure tolerance ratio | .0003714 | 1 |
| Independent source-energy relative error | 6.713e−16 | 1e−12 |

Independent prescribed-increment error is1.33e−15 K/day and saved state-update
reassembly error1.11e−14 K. Reassembly includes the explicitly retained numerical
residual; it is not a claim of zero actual solver closure residual. The maximum
saved raw cellwise closure residual is3.96e−12 K. The audit log
retains inactive-zero-area division warnings from its masked flux conversion;
all active values, source identities and physical guards pass. No original
execution log, failed/partial evidence or manifest is rewritten.

Preflight estimates:90–300 s source preparation,1800–3000 s integrations and
checks,2.5 GB peak memory, expected total2.6 GB and strict4 GB output allowance,
comparable to V04-B's2.274 GB. Source preparation took178.079 s with790,315,008
bytes peak RSS; forcing diagnostics took70.786 s. All539 Python tests and
repository Ruff lint/format checks pass both before production and for the final
post-production reader (334 files). Response analysis took76.676 s.
Production, including setup/checks/output, took**3030.850 s (50.51 min)**,
slightly above the3000 s upper estimate: control389.465 s, D0 1208.123 s,
D1 1212.810 s and quarter-day checks120.627 s; their sum excludes small setup/
bookkeeping overhead. No completed integration is repeated. Final retained output
is approximately2.4 GB, below the4 GB allowance; final read-only verification
returns exact apparent bytes. This remains comparable to the original V04-B
allowance, with more spatially complex fields and the required verification evidence.
The existing Starlette/httpx deprecation warning is unrelated.

Results are under [the V04-D directory](../runs/scientific_analysis/v04d_unreconstructed_atmospheric_forcing/).
Retain full-precision monthly endpoints, actual process increments, signed
physical ledgers, bounded numerical checks, source fingerprints, immutable
execution-phase archives and compact analyses. At most three figure families.
No Cesium publication. Globetest is read-only; M01 retention applies. Only small
source, tests, configuration and final documentation are published by explicit
Git paths. No V05 generation or additional experiment is authorized here.

The initial accepted V04-C read-only chain is retained in preflight. Final V04-D
verification freshly hashes all**27,928 inherited records**, original external
inputs, exact forcing inputs, new integrity records and every execution-phase
archive, including production and the independent auditor. The flattened
accepted chain preserves prior original-source archives and acceptance records;
older scientific analyses are not repeated. Globetest HEAD/status/ignore bytes
are checked unchanged. No historical manifest or execution-source hash is
rewritten, and no earlier scientific product is regenerated. Production source
snapshots are distinct from the later analysis/publication reader snapshots;
the latter add native-extremum/geographical summaries and avoid repeating prior
scientific processing during preservation verification. Three PNG/PDF figure
families accompany the compact products. The final Git commit is linked in the
append-only publication receipt and completion message.
