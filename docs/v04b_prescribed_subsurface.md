# V04-B — Controlled prescribed subsurface anomaly experiment

**Nonzero incoming anomalies materially affect the ocean response, especially
in deep H, but do not resolve the model's statistical discrepancies.** B1 raises
local temporal variance by **24.58%**, and deep-H variance by **77.40%** relative
to its contemporary B0 reference. Spatial coherence and EOF concentration decrease
and geographical variance agreement improves. Local persistence worsens, while
substantial amplitude deficits remain.

All three trajectories, eight bounded numerical comparisons, the independent
360-case scientific audit and three figure families completed successfully.
This is an **observation-conditioned sensitivity**, not independent predictive
validation or a self-contained ocean-memory closure. Recommend a bounded offline
assessment of a parsimonious self-contained subsurface representation before
V05, with persistence and atmosphere–subsurface covariance as explicit constraints.
No memory representation is fitted, implemented or integrated here, and the
prescribed Argo source is not promoted to a production closure.

## Scope and unchanged reference

Use the [V04-B configuration](../configs/v04b_prescribed_subsurface.toml), keeping
one prognostic fixed-layer temperature anomaly, geographically varying but
time-independent late-winter H, original annual24 intercept-free turbulent and
anomalous Ekman forcing, CNES/E3 mean circulation, paired exchange, uniform
γ=16.072239642825945 W/(m² K), κ=1000 m²/s, rho1025 kg/m³ and cp3990 J/(kg K).
Half-day Crank–Nicolson/A–B–A, CFL0.25, CG rtol1e−14, all physical guards and
the original artificial horizontal boundary convention remain unchanged.
No additional prognostic temperature, evolving H, radiation, stochastic fit,
memory fit, parameter tuning, tropical extension or Cesium publication is added.

Context follows the updated25November2026 Czaja notes and
[notation](notation.md), [V04-A](v04a_subsurface_anomaly_diagnosis.md),
[V03-B2](v03b2_expanded_annual_forcing.md),
[V03-C](v03c_temperature_variability_budget.md),
[V03-E](v03e_transport_boundary_diagnosis.md),
[V03-G](v03g_surface_feedback.md), [V03-H](v03h_effective_surface_exchange.md),
[V02-R](v02r_fixed_layer_baseline.md),
[O01](o01_argo_fixed_layer_observations.md),
[O01-T](o01t_argo_potential_temperature.md),
[O02](o02_statistical_evaluation.md) and
[M01](m01_storage_cleanup_completion.md).
V03-H's closure rejection, radiation rejection, all previous acceptance decisions
and the original V02-R reference are preserved.

## Three contemporaneous trajectories and calendars

The experiment runs continuously from1February2008 to1February2013,
60 real-calendar intervals February2008–January2013 and61 endpoints.
All three trajectories start from **exactly zero anomalies**, with a shared
explicit float64 zero field per hemisphere and separate subsequent histories.

- Fresh control: annual24 turbulent/Ekman forcing, damping and diffusion;
  no advection, obduction relaxation or incoming subsurface source.
- B0: full annual24 model, zero incoming subsurface anomaly.
- B1: identical full model, adding the prescribed incoming anomaly source.

The continuous fresh control is independent of both main models. Each month's
new control endpoints supply the **same** original physical-time boundary
interpolation to B0 and B1. No1979–1984 boundary temperature history is reused.
Control and main months are advanced in the established monthly workflow;
the control has no feedback from either main state.

Annual24 coefficient maps and standardized historical PCs are reused exactly,
selecting their actual2008–2013 calendar months. Atmospheric anomalies retain
their original1979–October2026 reconstruction reference. Subsurface anomalies
retain the2004–2018 calendar-month reference. **Neither source is recentered
over the five-year experiment.** Five-year signed source means therefore need
not vanish. Month-end model states differ temporally from mapped monthly Argo
estimates; no interpolation makes those observational meanings identical.

## Native-H extraction and model-grid source

V04-A's saved footprint anomalies and effective rates are diagnostic quantities,
not computational-grid boundary conditions. Reuse its native overlap ledger,
original pressure levels and thermodynamic methodology to reconstruct **only**
the required base samples. There are no regenerated fixed-layer integrals,
pressure EOFs, atmospheric fits or three-dimensional converted archives.

Reconstruct original historical RG absolute temperature and Practical Salinity
as static mean plus anomaly; apply `SA_from_SP` and `pt0_from_t` at original
source pressure/latitude/longitude before interpolating potential temperature
to each native geographically varying H. Require finite adjacent recorded
bracket samples and no shallow/deep extrapolation or missing-interval bridge.
The same qualified in-situ/PSS78 interpretation,0-dbar potential-temperature
reference and mapped-data caveats as O01-T apply. Provider certification of these
exact historical files is not inferred. The flagged June2007 shallow mapped
sub-freezing estimate remains unmodified; no clipping or silent mask correction
is applied to either inherited observational product.

Use all649,536 retained native overlap contributions, not only contributions
touching O02's complete fixed-layer comparison footprints. Require complete
valid base support over all180 reference months for each retained contribution;
its monthly climatology has15 samples. Of these,540,223 contributions qualify.
The broader candidate extraction encounters3,216,600 missing/invalid required
level/month conversion inputs outside this complete support; affected contributions
are excluded, never converted into observed zeros. This does not revise O01-T
or V04-A's original support/acceptance. A bounded monthly pass retains only
twelve native base climatologies and the60 required base-sample months in
memory; only compact computational-grid source/coverage products are saved.

For native overlap j in coarse cell i, adopt exactly V04-A's explicit
area-proportional **net incoming** approximation:

`b_j = B_up_i * A_overlap_j / A_active_i`

`M_b_i = sum_valid(b_j * Theta_b_prime_j)` in K m³/s,

`f_b_i = M_b_i / V_i` in K/s,

`Q_b_i = rho * cp * M_b_i` in W.

The solver receives the equivalent prescribed heat flux `Q_b_i/A_active_i`
in W/m². Original coarse B_up, B_down, λ=B_up/V, H, area, volume, face transports
and support masks are unchanged. This assumes uniform incoming transport per
coarse active area; it does not invent native gross exchange or resolve an
ocean subduction pathway. Native H sampling, incoming transport, cell volume
and statistical physical-area weights remain distinct.

The covered incoming transport is **807.786162 Sv of926.437715 Sv,87.192711%**.
This is2.433199 Sv more than V04-A's805.352963 Sv because valid base samples can
exist outside its whole-layer common footprint support. There is no new gap
filling or observational extrapolation. Uncovered118.651552 Sv retains the
original **zero incoming anomaly modelling assumption**, with the original
relaxation sink retained over the entire applied incoming volume.

Do not divide the valid source sum by observed volume and extend the resulting
temperature over uncovered incoming volume. Saved observed/applied/fallback
incoming transport and coverage fractions distinguish missing observations,
known absent applied inflow and zero observed anomalies.

On V04-A's original support, reconstruction matches its saved anomaly transport
to1.16415e−8 K m³/s maximum and1.67061e−15 relative error; summed incoming anomaly
heat transport is conserved before and after mapping. After coarse reduction,
the original physical-volume observation operator need not reproduce each
footprint-level local-base diagnostic: those operations do not commute. Their
difference is quantified separately, not required to vanish: on the original
positive-incoming footprints and matched 60 months, the RMS difference is
**0.000814884 K/day**, with **0.079082955 K/day maximum local difference**.
The latter is a material local representation limitation, despite conserved
total allocated heat transport. It is not a solver error and is not concealed
by requiring only global integral agreement.

There are 37,198 fully covered, 1,088 partially covered and 13,652 uncovered
positive-incoming computational cells. Cells with any observational coverage
occupy 80.892430 million km²; the area-equivalent sum of area times coverage
fraction is 79.855643 million km². These differ from incoming-volume weighting.

| Computational group | Applied incoming Sv | Covered incoming Sv | Coverage |
|---|---:|---:|---:|
| North | 338.991 | 273.218 | 80.60% |
| South | 587.446 | 534.568 | 91.00% |
| North Atlantic | 173.014 | 157.368 | 90.96% |
| North Pacific | 87.210 | 76.453 | 87.67% |
| South Atlantic | 120.290 | 113.769 | 94.58% |
| Southern Indian Ocean | 195.091 | 193.684 | 99.28% |
| H < 50 m | 23.742 | 8.515 | 35.86% |
| H 50–150 m | 401.210 | 338.661 | 84.41% |
| H ≥ 150 m | 501.486 | 460.611 | 91.85% |

Coverage bins use computational H; statistical bins below use original O02
footprint-effective H. The small shallow-H response cannot be attributed solely
to thermal inertia: its source coverage is much lower than deep-H coverage.

## Matched statistical response

Reuse all 22,052 original O02 footprints, original physical-volume aggregation,
active-overlap-area statistical weights, region definitions, saved spatial pairs
and observed EOF basis. Statistics exclude initialization and use the 60 completed
endpoints; equal monthly samples and population normalization 1/N are retained.
Each local record is temporally centred for variance/EOF/ACF calculations.
Pooled raw anomaly distributions retain their distinct spatial and temporal
mean differences. Global means the common extratropical support, not the whole
ocean. Argo A is the unchanged February 2008–January 2013 record.

| Metric | B0 contemporary reference | B1 prescribed subsurface | Argo A |
|---|---:|---:|---:|
| Area-mean local temporal variance, K² | 0.042920 | 0.053469 | 0.181189 |
| Deep-H local variance, K² | 0.021705 | 0.038506 | 0.159940 |
| Regional-mean temporal variance, K² | 0.00059819 | 0.00062029 | 0.00102579 |
| Leading EOF energy, K² | 0.012167 | 0.013641 | 0.018887 |
| Leading EOF explained fraction | 28.35% | 25.51% | 10.42% |
| Variance projected onto original five-pattern observed basis, K² | 0.010986 | 0.013837 | 0.031875 |
| Mean local lag1 correlation | 0.7935 | 0.8104 | 0.5759 |
| Regional-mean lag1 correlation | 0.9253 | 0.9232 | 0.8269 |
| Local-variance-pattern correlation with Argo A | 0.2429 | 0.5153 | 1 |
| Raw area/time mean anomaly, K | +0.003166 | −0.005686 | −0.035325 |
| Common-footprint minimum / maximum, K | −2.144 / +2.450 | −2.392 / +2.477 | −7.318 / +7.758 |

The leading fraction is **one mode**, not the sum of the leading five. The
observed-basis projection uses O02's existing basis, distinct from refitting an
Argo-A-only basis. Five-mode subspace mean squared cosine with the Argo A EOFs
improves from 0.2286 to 0.3042; this remains partial structural agreement.
B1 retains only 29.51% of observed local variance, versus 23.69% for B0.
Deep-H fractions are 24.08% versus 13.57%. The new source reduces the deficit,
without explaining most of it. Variance remains lower than observed over 92.49%
of common area, versus 93.88% in B0.

| Region / H group | B0 local variance K² | B1 local variance K² | Argo A K² | B1 change |
|---|---:|---:|---:|---:|
| North | 0.075801 | 0.089523 | 0.232815 | +18.10% |
| South | 0.026030 | 0.034949 | 0.154670 | +34.26% |
| North Atlantic | 0.070531 | 0.096599 | 0.249427 | +36.96% |
| North Pacific | 0.084015 | 0.091757 | 0.244066 | +9.21% |
| South Atlantic | 0.026878 | 0.041428 | 0.206617 | +54.14% |
| Southern Indian Ocean | 0.026514 | 0.039474 | 0.201085 | +48.88% |
| H < 50 m | 0.090870 | 0.094763 | 0.179761 | +4.28% |
| H 50–150 m | 0.048689 | 0.057234 | 0.188979 | +17.55% |
| H ≥ 150 m | 0.021705 | 0.038506 | 0.159940 | +77.40% |

At 400–800 km, original area-product-weighted pair correlations decrease in all
four basins, but still substantially exceed Argo A:

| Basin | B0 | B1 | Argo A |
|---|---:|---:|---:|
| North Atlantic | 0.7396 | 0.6921 | 0.4610 |
| North Pacific | 0.8004 | 0.7684 | 0.4754 |
| South Atlantic | 0.8036 | 0.7116 | 0.4143 |
| Southern Indian Ocean | 0.7666 | 0.6894 | 0.3326 |

Additional spatial complexity is supported by this reduction, broader EOF energy
distribution and better variance geography. It does not imply correct stochastic
structure. Local persistence worsens in every H bin: shallow 0.7392→0.7450,
middle 0.7951→0.8103, deep 0.7953→0.8181, versus observed 0.5665/0.6000/0.5108.
Regional-mean persistence changes little and remains high. All 12 local/regional
lags and regional absolute EOF spectra are retained, without an AR1 or memory fit.

Raw p01/p99 expand from −0.663/+0.647 K to −0.745/+0.719 K, versus observed
−1.233/+1.210 K. The area-time fraction |Θ′| > 1 K increases from 0.304% to
0.515%, versus 3.655% in Argo A. Native monthly extrema remain about −2.62 to
+2.62 K in B0 and −2.62 to +2.56 K in B1. These are distinct from aggregated
footprint extrema. The largest local B1−B0 difference is 1.97266 K; its weighted
RMS is 0.10147 K and signed mean −0.00885 K. No anomaly was clipped or filtered.

Native adjacent raw/centred difference RMS increases from 0.02383/0.02175 K to
0.03318/0.03134 K. The maximum monthly 2×2 checker contrast changes only from
0.24553 to 0.24667 K; its RMS includes frontal curvature and is not by itself a
ringing test. The original refinement/physical criteria identify no material
numerical failure. Greater roughness is recorded rather than automatically
classified as physically richer variability.

## Limited evaluation sensitivities

Fully supported ≥100 km interior local variance rises from 0.041887 to 0.053542
K² (+27.83%), compared with Argo A 0.189648 K². Interface-adjacent footprints
rise from 0.049951 to 0.053687 K² (+7.48%), versus 0.125640 K². Thus the effect
is not confined to artificial support interfaces; the original primary mask is
unchanged and no boundary correction is inferred or implemented.

Removing each record's own calendar-month means gives B0/B1/Argo A variances
0.040215/0.050157/0.163598 K². Excluding the first year gives
0.045341/0.055854/0.181744 K²; doing both gives
0.041763/0.051316/0.157698 K². The amplitude increase persists. These use identical
remaining dates and masks across comparators; the aggressive four/five-sample
monthly climatologies also remove some genuine interannual variability.

## Actual source accounting and numerical acceptance

The implicit sink remains `-lambda*Theta_prime`. A separately named
`incoming_subsurface_heating` increment supplies `lambda*Theta_b_prime` on
covered transport, with zero-source fallback elsewhere. The new source is held
constant for each mapped calendar month, using the existing implicit prescribed
source quadrature. Its signed independent heat integral is calendar duration
times `rho*cp*sum(M_b)`; no implicit-stage doubling occurs.

The opt-in interface adds source increments, stage/month heat ledgers in J,
cellwise closure and physical exchange records. The reservoir is **externally
prescribed**: no simulated subsurface heat is debited and no internal conservation
claim is made. Shared-polar thermal reduction is retained. The control explicitly
rejects an obduction-source provider.

Focused tests check partial coverage without renormalization, signed conservative
mapping, missing support, zero applied inflow, zero anomaly recovery, correct
positive/negative heating, equality of local/incoming anomalies, real-calendar
source heat, original volume geometry and bitwise recovery of the original
zero-source operator. Before production,522 full Python tests and50 focused
tests pass; the existing Starlette/httpx deprecation warning is unrelated.

Bounded half-day versus quarter-day checks use the actual early February2008
zero state and actual developed February2009 state for both B0 and B1 in both
hemispheres. Each comparison uses identical fresh half-day control endpoints
and monthly prescribed sources. Compare every shared completed half-day endpoint
in the original scopes, excluding initialization. Thresholds remain RMS≤0.005 K,
area-weighted p99≤0.01 K and maximum local difference≤0.05 K. Quarter-day states
are never spliced into production. All eight comparisons passed. The largest
RMS, p99 and local absolute difference over all original scopes and completed
dates were 0.000401876, 0.002322058 and 0.006861853 K. Early February 2008 has
58 common half-day endpoints; developed February 2009 has 56, reflecting the
actual leap/non-leap calendars.

The independent saved-output audit passed all **360 accepted monthly cases**.
Original source/geometry fingerprints, dates, all eight comparison state hashes,
exact zero fields and 61-entry state indices were checked. Independent source
increment error is at most 1.33e−15 K/day, and signed source-energy relative error
6.72e−16. Saved state-update reassembly error is at most 7.11e−15 K; this is
distinct from the actual solver residual retained in the physical ledger.

| Numerical / physical check | Maximum measured | Original limit |
|---|---:|---:|
| Physical solver residual W/m² | 2.862e−9 | 1e−6 |
| Physical relative residual | 1.001e−14 | 1e−10 |
| Split-stage relative heat residual | 3.522e−13 | 1e−10 |
| Advection relative heat residual | 4.679e−15 | 1e−10 |
| Monthly relative heat residual | 1.694e−13 | 1e−8 |
| Absolute-face CFL | 0.241167 | 0.25 |
| Cellwise physical closure tolerance ratio | 0.0009972 | 1 |
| Independent prescribed-source energy error | 6.72e−16 | 1e−12 |

Maximum raw cellwise closure residuals are 1.67e−11 K control, 1.34e−12 K B0
and 2.99e−12 K B1. Shared-polar projection and actual CN stage-average accounting
are retained. No tolerance, solver policy, diffusion or transport was adjusted.

## Actual integrated exchange and quadratic budgets

Use the actual saved process increments, converting interval-mean K/day back to
K with exact calendar durations. Verify the state identity and V03-C endpoint
identity independently. Apply the linear observation operator to states and
increments **before** quadratic multiplication. The following are cumulative
zero-reference, common-footprint, area-normalized allocations in K²:

| Process | B0 | B1 |
|---|---:|---:|
| Turbulent heating | +0.423555 | +0.421517 |
| Ekman heating | +0.190851 | +0.188516 |
| Surface damping | −0.379959 | −0.455978 |
| Mean advection | +0.020503 | −0.013292 |
| Obduction relaxation | −0.193540 | −0.344026 |
| Incoming subsurface source | 0 | +0.312877 |
| Combined vertical contribution | −0.193540 | −0.031149 |
| Horizontal diffusion | −0.044050 | −0.082737 |
| Numerical residual | −1.45e−15 | +5.16e−16 |

The combined vertical endpoint sink is about 84% weaker, even though the
relaxation allocation alone becomes more negative as the trajectory changes.
In deep H it changes from −0.143838 K² to −0.024917 K², combining B1 relaxation
−0.354445 and incoming +0.329528 K². This supports a dynamically important
omitted source, not an assumption that the observed cancellation is reproduced.
Surface damping and diffusion become stronger quadratic sinks; advection changes
its net allocation and cannot be interpreted as a fixed local damping rate.

About each trajectory's fixed local temporal mean, the combined vertical
allocations are −0.146855 K² B0 and −0.010879 K² B1. Native physical-volume-weighted
zero-reference values are −0.158241 and −0.026008 K². Area and volume normalization,
native and aggregated quantities, and both reference choices remain separate.
The maximum discrete quadratic closure error is 7.55e−15 K². These measures
are not physical heat content, instantaneous variance production or a decomposition
of time-averaged local variance. Monthly allocation can conceal sub-month
cancellation; no unavailable within-month covariance is reconstructed.

The actual covariance of monthly integrated source and relaxation increments
divided by exact days is weaker than V04-A's sampled observational relationship.
On its original positive-incoming footprint support and the same 60 months:

| Monthly tendency statistic, K²/day² | B1 simulated integrated means | V04-A sampled observed fields |
|---|---:|---:|
| Incoming variance | 2.41698e−5 | 2.85609e−5 |
| Relaxation variance | 3.52647e−6 | 2.26722e−5 |
| Signed incoming/relaxation covariance | −5.16773e−6 | −2.37257e−5 |
| Combined variance | 1.73608e−5 | 3.78188e−6 |

The sum includes **twice the signed covariance**. Actual combined exchange
tendency variability increases substantially compared with B0's sampled-on-that-
support relaxation variance 1.53639e−6 K²/day²; it is not reduced to the observed
diagnostic residual. Source remapping also does not commute, as quantified above.
These are population covariances of monthly means, not instantaneous stage
covariances or causal identification of a subsurface pathway.

Integrated physical heat ledgers tell a different, dimensioned story. Incoming
heat is **−8.19868e21 J** in B1 over this five-year period, consistent with its
unrecentered source reference. Atmospheric and Ekman inputs are identical in
both models, −1.76422e22 and +2.33767e22 J. Obduction relaxation contributes
−6.60025e21 J B0 and −1.98374e21 J B1; combined with incoming, B1 vertical
exchange is −1.01824e22 J. Net surface damping heat changes from +4.52150e19 to
+4.43053e21 J because damping heats a cold anomaly, while still weakening its
quadratic magnitude. Negative source heat can positively reinforce cold anomalies;
its J sign must not be confused with the K² allocation above.

Artificial horizontal boundary net heat input changes from +1.88717e21 to
+2.79994e21 J. Directional signed import is identical, −1.02821e21 J, because
the prescribed control is identical; signed export changes from −2.91538e21 to
−3.82814e21 J. These are signed anomalous heat components, not nonnegative
absolute heat magnitudes. The model response alters export without changing
the imposed reservoir history. No separate boundary experiment is implied.

## Retention and provenance

Preflight estimated90–240 s source preparation,1600–2200 s integrations/checks,
2.5 GB peak memory and<4 GB outputs. Actual source preparation took21.232 s,
peak RSS1,880,621,056 bytes. Measured accepted-loop costs are:

| Workload | Seconds |
|---|---:|
| Fresh matched control, both hemispheres | 230.588 |
| B0 full model, both hemispheres | 773.300 |
| B1 full model, both hemispheres | 783.219 |
| Eight bounded quarter-day reference cases | 65.765 |
| Monthly/checkpoint output writes | 94.436 |
| Full production invocation including setup, checks and output | 2029.849 |
| Statistical/budget analysis before figure rendering | 36.540 |

Production took 33.83 minutes. Observer costs are included in accepted-loop
times; these are not controlled solver-performance benchmarks. Implementation,
testing, figures and preservation hashing add overhead. At finalization the
scientific directory occupies approximately 2.27 GB apparent storage, below the
4 GB estimate; read-only verification reports the exact final byte count.

Outputs are independent under
[the V04-B directory](../runs/scientific_analysis/v04b_prescribed_subsurface/).
Retain the losslessly compressed float64 computational-grid source and coverage,
61 full-precision endpoints per trajectory/hemisphere, actual integrated process
increments, compact physical/numerical ledgers, statistics, at most three figure
families, provenance and integrity evidence. Geometry, raw Argo, annual24 maps,
pressure histories and existing observational products are reused by reference.
No full atmospheric forcing cube, raw copy or Cesium product is written.
The three PNG/PDF families are [variance/depth](../runs/scientific_analysis/v04b_prescribed_subsurface/response/figure_1.png),
[persistence/coherence/EOFs](../runs/scientific_analysis/v04b_prescribed_subsurface/response/figure_2.png)
and [exchange/coverage/extremes](../runs/scientific_analysis/v04b_prescribed_subsurface/response/figure_3.png).

The final **523-test Python suite** and Ruff lint/format checks pass (324 Python
files). New and existing focused checks passed before production; 28 focused
source/quadratic analysis tests passed afterward. The pause checkpoint's source,
critical-product and saved-log fingerprints matched on resumption. No completed
source preparation, simulation, analysis or scientific audit was repeated.

The initial existing V04-A read-only verification succeeded before modifications.
Two live runtime files have declared opt-in extensions. Their original bytes
were archived **before editing**, and all historical expected hashes remain
unchanged. Final preservation checks verify those original bytes against the
inherited hashes, new execution/publication source bytes against their own
manifests, every other inherited record at its original path and all unique
external input fingerprints. A historical live-source hash mismatch is not
silently treated as matching new code. Original manifests and execution sources
are never rewritten. Globetest remains read-only.

## Implication for subsequent development

The deep-H response, better variance geography, reduced spatial coherence and
less concentrated EOF spectrum make the omitted subsurface source worth a
bounded **self-contained statistical formulation assessment before V05**. That
assessment should confront the worsened persistence and measured signed
atmosphere/subsurface/exchange relationships, not fit a source simply to inflate
temperature variance. It is a recommendation requiring subsequent authorization;
no fitting, generator, delayed pathway or further integration is performed.

Shared Argo profiles supply both the prescribed base anomalies and evaluated
layer temperatures. Agreement is therefore conditioned on observations and their
correlated errors, not independent prediction. Fifteen reference years cannot
establish interdecadal memory. Unknown native inflow partition, incomplete
coverage, the substantial local remapping difference, mapped vertical/horizontal
smoothing, thermodynamic source qualification, monthly-mean versus endpoint
timing, zero initialization and unresolved surface-feedback assumptions remain.
The experiment demonstrates sensitivity under the retained model and mapping;
it does not identify an internally generated memory mechanism or validate a
long-timescale production closure. Annual24 with the existing physical settings
remains the working reference, and all previous accepted/rejected evidence is
preserved.
