# A14 · What does the fixed winter layer explain?

29 December 2026 · **Outcome B: qualified scientific reference ready for independent E01 review.**

## Executive summary

A deep layer needs more heat than a shallow one to warm by a degree. Currents
move its anomalies, and water entering from below can change their temperature.
The model lets us measure how those processes interact under specified weather.
It does **not** simulate the sea surface everywhere. It evolves a fixed-depth
layer whose depth varies geographically, outside the tropics.

The historical model produces fluctuations that are **too small locally,
too similar across space and too persistent from month to month**. Over the
matched five years, B0 retains 23.69% of mapped Argo local variance, equivalent
to 48.67% on the root-variance scale. In one North Atlantic box the model
gets much closer to the variance of the regional average while missing most
of the differences within the box. It can therefore look convincing at one
scale and perform poorly at another.

The pressure reconstruction removes substantial heating variability. Giving
the model more complete historical forcing or a measured proxy for incoming
water helps some statistics, but neither resolves the deep deficit. Switching
off damping while changing the flux can overshoot badly. These are useful
negative results: they rule out a simple amplitude remedy. They do not tell
us what fraction of the ocean discrepancy comes from each mechanism.

[Mathematical reference and masks](a14_model_specification.md) ·
[Engineering contract](a14_engineering_handoff.md) · [Research design](a14_future_research_design.md) ·
[Indexed genealogy, quantitative ledger and A13 trace](a14_index.json).

## Question and evidence standard

*Hybrid Statistical-Dynamical Modelling of Global Sea Surface Temperature
Anomalies* asks how weather and circulation shape persistent upper-ocean
anomalies. The operational question is narrower: **given observed-derived
monthly weather and a prescribed circulation, how much fixed-layer potential
temperature variability, structure and memory can the model reproduce, and
which controlled substitutions change that answer?** No salinity or global
surface prediction is claimed.

The [declaration](../configs/a14.toml) separates mathematical identities,
verified code, historical measurements, controlled changes, associations,
conditional interpretations, unidentified hypotheses and proposals. Preserve
failures; a controlled difference identifies the effect of that substitution
on those outputs, not the cause of the observed discrepancy. All comparisons
below use the [support index](a14_model_specification.md) IDs. Repeated
observations, calibration overlap, mapping and the finite record qualify every
historical score. This is retrospective evidence, not independent prediction.

## Performance

### M · Matched extratropics

[Common table](v04k_model_adequacy.md) and [history pair](v04l_long_historical_reference.md).
Feb 2008–Jan 2013, same 22,052 footprints, original supplied anomalies, 60
completed endpoints vs monthly mapped estimates. Centre each series in time,
no linear detrend. V is area mean of population temporal variances (K²);
R is temporal variance of the area mean. Ratios divide V by Argo A V or
take the square root of that quotient, **not** the mean of local SDs.
Lag one is the area mean of local monthly correlations.

| Case | V K² | V ratio | SD ratio | Lag one | R K² |
|---|---:|---:|---:|---:|---:|
| Argo_A | 0.181189 | 1.0000 | 1.0000 | 0.5759 | 0.00102579 |
| B0 | 0.042920 | 0.2369 | 0.4867 | 0.7935 | 0.00059819 |
| B_control | 0.060342 | 0.3330 | 0.5771 | 0.8459 | 0.00067370 |
| B1 | 0.053469 | 0.2951 | 0.5432 | 0.8104 | 0.00062029 |
| F0 | 0.060720 | 0.3351 | 0.5789 | 0.7635 | 0.00086496 |
| D0 | 0.066085 | 0.3647 | 0.6039 | 0.7398 | 0.00083084 |
| D1 | 0.073237 | 0.4042 | 0.6358 | 0.7473 | 0.00094485 |
| J1 | 0.258461 | 1.4265 | 1.1943 | 0.8419 | 0.02340906 |
| J2-L | 0.060058 | 0.3315 | 0.5757 | 0.8274 | 0.00086936 |
| J2-H | 0.033841 | 0.1868 | 0.4322 | 0.7623 | 0.00045506 |
| L0 | 0.044352 | 0.2448 | 0.4948 | 0.7965 | 0.00058939 |
| L_control | 0.062930 | 0.3473 | 0.5893 | 0.8487 | 0.00065047 |

B0 and B1 have Annual24 and respectively zero and prescribed mapped incoming
anomalies. D0 and D1 repeat that donor contrast with raw turbulent and wind
targets. F0 uses realized joint F72. J1 changes radiation and feedback together;
J2-L/H separately impose γ of 8/24. These start at zero in February 2008.
L0 and L_control instead have 348 prior months from February 1979. Each
transport-free control keeps its own forcing, damping and diffusion and feeds
the matched boundary; removing transport also removes paired exchange and
reservoir advection. No control is a pure geostrophic ablation.

R can approach the observed value while V is small because adjacent anomalies
cancel less on averaging. North Atlantic 400–800 km pair correlation is .740
for B0 vs .461 for Argo A ([V04-K](v04k_model_adequacy.md), area-product
weighted pairs), but spatial correlation of their variance maps across O
is only .243. Neither is a correlation of the time-matched regional series.

| M subset, local K² | Argo A | B0 | L0 |
|---|---:|---:|---:|
| North | .232815 | .075801 | .079234 |
| South | .154670 | .026030 | .026434 |
| H <50 m | .179761 | .090870 | .092996 |
| 50–<150 m | .188979 | .048689 | .050186 |
| ≥150 m | .159940 | .021705 | .022883 |
| Gulf Stream | .508228 | .162186 | .172573 |
| Extension | .912264 | .115197 | .118077 |
| Kuroshio | .617673 | .056767 | .055853 |
| Agulhas | .424188 | .041652 | .041966 |
| Fully supported interior | .189648 | .041887 | .043493 |
| Support boundary adjacent | .125640 | .049951 | .050860 |

The Southern Hemisphere deficit is not just a missing northern current.
Nor does excluding the interface recover the interior. These are conditional
subsets, not mutually exclusive contributions. L0 closes only .852% of the
original deep gap: (L0−B0)/(Argo−B0) using unrounded variances. It changes
both initial and reservoir history. Its increase includes twice the covariance
of B0 with the history increment, not simply additional independent variance.

### Q · Why a box average is insufficient

[Spatial decomposition](a03_spatial_temporal_variability.md) · [seasonal table](v04q3_ecco_comparative_diagnosis.md).
Use the same months but the Q120 clipped area, B0 monthly proxy and each
product's own five-year monthly climate. For local anomalies x, subtract
the weighted box mean to get departures d. Since weighted d sums to zero,
V = R + D, where D is area mean temporal variance of d. D includes gradients,
not just eddies.

| Q120 K² | V | R | D |
|---|---:|---:|---:|
| Argo | .432469 | .094125 | .338343 |
| B0 proxy | .094083 | .075730 | .018353 |
| ECCO monthly | .161218 | .110589 | .050629 |

B0/Argo retains 80.46% of R but 5.42% of D (23.29% on the SD scale).
The departure gap accounts for 94.56% of the local gap **by identity, not
cause**. Pooled departure r = .069, MSE .345865 K²; 1 − MSE/D_observed =
−.022 against zero departures. Correcting amplitude alone cannot locate
anomalies. Q90 complete-only D retention is about .051; Q120 endpoints
give .060. DJF/MAM/JJA/SON local K² on Q120 are .122/.144/.078/.033 B0
vs .532/.291/.312/.594 Argo. No season fixes the mismatch. Separately,
S on O gives mean local SST–layer r .641 in winter and .461 in summer
([A07](a07_air_sea_feedback.md)); even winter is not identity.

[Figure 1 · Spatial decomposition, K²](../runs/a14/space.png)

### T · Memory is not power

[A12](a12_low_frequency.md) matched 2004–18. Population local variance,
equal monthly index, positive one-sided rectangular bins after local mean
removal, no primary detrending. Correlation divides a covariance by SDs:
scaling a persistent sequence down leaves its normalized memory unchanged.
Loss of rapid variations can also increase lag correlation.

| T, 1° | Argo K² | L0 K² | L0/Argo variance | SD ratio |
|---|---:|---:|---:|---:|
| Faster than annual | .095583 | .008973 | .094 | .306 |
| 1–7 years inclusive | .069670 | .029020 | .417 | .645 |
| Longer than 7 years | .040709 | .013244 | .325 | .570 |

Slow power occupies .258 of L0 total .051237 vs .198 of Argo .205962 K²,
yet is smaller in absolute terms. [A03](a03_spatial_temporal_variability.md)
finds fast deficits of .08661, .03758 and .02007 K² at 1°, 4° and 8°
after identical aggregation; the 8° slow gap remains .02192. Resolution
matters, but broad anomalies are missing too. The two slow bins represent
15 and 7.5 years. Deep control slow variance ratio 1.025 becomes 1.257
with joint detrending; a near match is not validation. Five slow bins in
479 model months add no observations. [Figure 2 · Absolute band power](../runs/a14/time.png).

## Mechanisms and component decisions

Read each row left to right: current mechanism and purpose, evidence for and
against explanatory power, then status and the minimum reason to reconsider.
Unless identified as a controlled change, evidence is diagnostic. Effects
do not transfer automatically outside the stated case.

| Component and purpose | Evidence and scope limit | Decision and reconsideration condition |
|---|---|---|
| T and fixed H: exchange layer and heat capacity | S transfer is seasonal. [V04-N](v04n_fixed_layer_depth_sensitivity.md) containing-cell H widened the original deep M gap by 1.17% of that gap. Not a test of seasonal entrainment. | Retain T and bilinear winter H. Seasonal isolation and re-emergence are plausible, unquantified; a different state needs its own observation operator and budget. |
| Pressure maps: compress shared weather | [A05](a05_atmospheric_basis_and_truncation.md) 574-month calibration: P24 retains 91.12/92.94% weighted N/S pressure variance, but only 18.271/43.955 (mK/day)² combined local O tendency variance and 22.02% of raw 1°–4° contrast. Flux-equivalent retention 50.81% differs from tendency retention. | Keep Annual24 as historical comparator. Reconsider joint maps in V05 against blocked tendency and contrast scores; no oracle fraction inferred. |
| Atmospheric amplitude and timing | D0 exceeds B0 and reduces lag one, but still misses most variance; F0 intermediate. [A05c](a05c_constrained_pressure_regularization.md) constrained gain .288 contrast points vs uniform ridge missed one-point screen. Monthly averaging can alias within-month feedback. | Keep realized forcing and direct compression as sensitivities. Require held space-time spectra and transfer tests, not variance inflation. |
| Heat loss and radiation | J2-L increases amplitude but lengthens memory; J2-H reduces both. J1 overshoots, variance-pattern r .036. [V03-F](v03f_radiative_forcing.md) failed held combined prediction. [A07](a07_air_sea_feedback.md) same-layer blocked flux MSE gain only .95% (471.55 vs 476.08 W²/m⁴, O 2004–18 training calendars; Q90 worsens). | Uniform γ is a simplifying closure, not causal. Reject J1 as reference. Revisit only with independently defensible feedback and radiation treatment. |
| Mean transport and boundaries | B_control already weak. Adding the full transport package further lowers V; interior remains weak. [V03-E](v03e_transport_boundary_diagnosis.md) local interface artifacts do not establish global cause. | Retain CNES/E3 and matched reservoirs conditionally. Require matched depth-integrated transport and boundary tests before changing them. |
| Variable circulation and shear | [H/H2](v04h2_coeval_surface_reference.md) surface constraints do not recover vertical covariance. [I/I2](v04i2_anomalous_transport_representativeness.md) large conditional heating but poorer residual with augmentation. [A08](a08_transport_sampling.md) 8° paired r .030; sampling can reverse projection. | No added geostrophic source or transport multiplier. Require colocated depth, velocity and gradient constraints. Horizontal subgrid covariance also unknown. |
| Vertical exchange and donors | [V04-O](v04o_vertical_exchange_adequacy.md) verifies pairing, not rates. [A09](a09_donor_work.md) on 19,177 complete positive-import footprints (2004–18, own calendars), mapped donor lowers area RMS .00487379→.00196585 K/day, 59.7% relative to zero at fixed rates. B1 increases deep V 77.40% over B0 but closes only 12.15% of its gap. | Retain net paired closure and zero as named limit. B1/D1 use shared Argo, not forecasts; [memory candidate](v04c_statistical_subsurface_memory.md) not accepted. Validate actual crossing water and rates separately. |
| Physical diffusion | [V03-D](v03d_zero_diffusion.md) κ=0 increased full local variance 7.90% vs V03-B2 on 1979–84 endpoints, exposed interface contrasts. Not the M run. | Keep κ for reference, not as measured truth. Reconsider with scale-selective mixing and boundary evidence. |
| Transport numerics and resolution | [A04a](a04a_numerical_attenuation.md) 320 km translation retains 43.0% of initial spatial variance on 40 km cells at 30 days vs 89.6% at 20 km. [A04b](a04b_historical_numerical_attenuation.md) mean endpoint limiter removal magnitude 21.11% of diffusion work, not variance gap. [A04c](a04c_regional_spatial_refinement.md) February 2009 Q90 primary contrast gain −.0513% relative to fine. | Retain verified coupling; prospective wet connectivity, historical legacy. Require spatial as well as time refinement before claiming recovered structure. |
| Initialization and preconditioning | L pair shows limited deep M recovery; strong local effects can cancel. | Zero for historical identity, not a spin-up rule. Test convergence of distributions under future forcing. |
| Mapping and timing | [A06](a06_observational_uncertainty.md) Q departure amplitude closure needs .566 K independent noise SD, not an estimated error. Proxy/endpoint differences do not erase deficit. | Retain O01-T qualified benchmark, calendar sensitivities and separate clocks. Independent maps or split profiles needed for truth attribution. |
| Finite record | [A11](a11_finite_record.md): five-year refits, repeated selection and shared products; 3,125 ordered single-year resamples only 126 multisets. | Keep ranges descriptive. Require new held evidence for comparative generalization, longer comparable observations for slow skill. |

**What can be attributed?** Representation loss is directly measured upstream;
forcing and donor sensitivity are demonstrated downstream. Prehistory and
tested interpolation are weak standalone repairs. No aggregate causal fraction
is identified. On M, (D1−B1)−(D0−B0) = −.003397 K² using local variances.
Covariance alone makes variance nonadditive. D1 closes 21.9% of the B0
gap overall, 12.4% deep and 107.4% shallow ([audit reconciliation](a13_audit_register_closure.md)).
Do not sum separate gap closures.

[Q3](v04q3_ecco_comparative_diagnosis.md) B0 atmospheric–Ekman covariance
+.00472 K² exceeds grouped surface–ocean +.003629; other cross-pairs net
−.001091. This does not identify independent ocean noise. [A10](a10_ecco_pairing.md)
Q120 local net ECCO ocean midpoint work changes +.002725 to +.002753
K²/interval with pairing; the horizontal ranking against B0 reverses.
Refitted one-year omissions span −.00214 to +.00850. All five February phases supply 99.997% of
the correction bound. Preserve valid reconstructed states, not a robust
positive process sign or independent Argo validation.

## Genealogy and reference choices

The [machine index](a14_index.json) gives parent/comparator, question, change,
held framework, evidence, interpretation, status and reproduction class per
branch. Parent means scientific lineage, not permission to reuse a cache.
[V04-K's detailed register](v04k_model_adequacy.md) supplies the early rows:
legacy SST and H → S01–05 transport, rejected blends and boundary gate →
N01–04 coupling → V01/E/F/G/G2/G3 supported circulation → failed V02 →
fresh V02-R. O01/T/O02 establish a different observation target. V03-A–H
test pressure, seasonal rejection, Annual24, work, mixing, support, radiation
and feedback. V04-A–J2 add donor, raw and compressed weather, transport
diagnoses, DUACS, flux and damping. These are not a common leaderboard.
The compact continuation is below.

| Study | Parent or comparison | Question and change | Result and boundary |
|---|---|---|---|
| [BASELINE](baseline_sst.md) | Task 2B | Five years from Jan 1979 ERA5 anomaly; mean flow and paired exchange | Protected legacy baseline; not zero-start V02-R |
| [V04K](v04k_model_adequacy.md) | v04b–j2 | Single winner? Joint comparison | No multi-metric repair; Reused A window |
| [V04L](v04l_long_historical_reference.md) | v04b | Cold start? Develop both runs from 1979 | Small deep recovery; Changes reservoir too |
| [V04M](v04m_fixed_layer_depth_audit.md) | v04l | H feasible? Rebuild alternative off-line | Linked test feasible; Not physical validation |
| [V04N](v04n_fixed_layer_depth_sensitivity.md) | v04b | Interpolation? Containing-cell H and dependencies | Deep gap wider; Not seasonal H |
| [V04O](v04o_vertical_exchange_adequacy.md) | v04n | Exchange realistic? Inspect paired rates and donor | Closure yes; magnitude unverified; Net coarse only |
| [V04O1](v04o1_oleander_eligibility.md) | v04o | Independent profiles? Frozen Oleander intersection | No target hits; No retargeting |
| [V04P](v04p_ecco_feasibility.md) | v04o | Independent budget feasible? ECCO pilot | Native closure feasible; Model assisted |
| [V04Q1](v04q1_ecco_experimental_design.md) | v04p | Which hypothesis? Freeze region, cuts and signs | Mixed alternative allowed; Design only |
| [V04Q2A](v04q2a_ecco_acquisition.md) | v04q1 | Inputs complete? Authenticate 363 objects | Inventory complete; Not a result on physics |
| [V04Q2B](v04q2b_ecco_reconstruction.md) | v04q2a | States recoverable? Reconstruct three cuts | Native ledgers close; Cut sensitive |
| [V04Q3](v04q3_ecco_comparative_diagnosis.md) | v04q2b | Where is mismatch? Match B0 and Argo | Mixed discrepancies; Raw work qualified by A10 |
| [A01](a01_historical_result_identity.md) | v04l | Case identity? Compare arrays | Published cases match; Not every rebuild |
| [A01B](a01b_case_selection_cache_correction.md) | a01 | Fallback safe? Fail closed and hash cache | Routing corrected; Not retroactive |
| [A02](a02_dry_face_connectivity.md) | v04q3 | Dry leakage? Audit connectivity | Three pathways; Not heat flow through land |
| [A02B](a02b_muscl_connectivity_correction.md) | a02 | Prevent leakage? Directional wet masks | Wall tests pass; Prospective |
| [A02C](a02c_connectivity_trajectory_sensitivity.md) | a02b | Historical reach? B0 paired replay | Small footprint effect; Not all histories |
| [A03](a03_spatial_temporal_variability.md) | v04q3 | Scale deficit? Split local variance | Departures deficient; Proxy clocks |
| [A04A](a04a_numerical_attenuation.md) | a03 | Spatial loss? Translation controls | Strong scale dependence; Manufactured |
| [A04B](a04b_historical_numerical_attenuation.md) | v04b | Work in history? Replay retained stages | Net removal; Two dense months |
| [A04C](a04c_regional_spatial_refinement.md) | a04b | Recover contrast? Regional refinement | No material monthly gain; One interval |
| [A05](a05_atmospheric_basis_and_truncation.md) | v04e | Predictability? Separate P72 and F72 | Pressure loss persists; Not oracle |
| [A05B](a05b_pressure_regularization.md) | a05 | Regularize? Blocked ridge comparison | Conditional trade-offs; No adoption |
| [A05C](a05c_constrained_pressure_regularization.md) | a05b | Recover contrasts? Constrain scores | Increment too small; Repeated folds |
| [A06](a06_observational_uncertainty.md) | a03 | Mapping error? Bound required error | Large discrepancy survives; No independent truth |
| [A07](a07_air_sea_feedback.md) | v03g | Causal damping? Lag and epoch controls | Conditional only; Prescribed SST |
| [A08](a08_transport_sampling.md) | v04i2 | Residual interpretable? Scale and wave tests | Aliasing possible; Not real error estimate |
| [A09](a09_donor_work.md) | v04o | Donor effect? Fixed-rate work | Substantial sensitivity; Shared profiles |
| [A10](a10_ecco_pairing.md) | v04q3 | Invariant work? Pair heat and volume | Rank reversal; No unique attribution |
| [A11](a11_finite_record.md) | a10 | Inference robust? Refit, enumerate and split | Intervals descriptive; Few independent years |
| [A12](a12_low_frequency.md) | v04l | Long skill? Matched spectra and precision | Two slow bins; Model years not observations |
| [A13](a13_audit_register_closure.md) | a01–a12 | Audit complete? Reconcile all twenty | Qualified closure; No physical promotion |

**A · Historical:** V02-R recovered numerical benchmark, B0 contemporary
comparison, L0 history, their own controls, Q for regional diagnosis only.
**B · Prospective:** preserve A01b selection/cache checks in all modes,
wet-pairs-v2 for corrected work. [A02c](a02c_connectivity_trajectory_sensitivity.md)
found a saved B0 maximum .00849249 K but no O02 footprint above 1e−6 K.
Not a retrospective replacement or universal bound.
**C · Proposed:** keep this physical framework and a chronological Annual24
control before stochastic alternatives. Preserve γ = 16.072239642825945 W m⁻² K⁻¹
through E benchmarks and historical replay; intended V05 γ = 16 W m⁻² K⁻¹
is a separate convention, not a fitted improvement.
**D · Unresolved:** weather law, residual structure, feedback separation,
independent donor physics, polar convergence and production duration.

## Dissertation claims and viva

A defensible dissertation can explain **where the model fails and what the
tests exclude**, without claiming successful SST prediction. Suggested arc:
motivation → fixed-volume derivation → mapped observations → conservation and
resolution tests → scale-dependent failure → controlled mechanisms → conditional
statistical forcing design → limits on long-period inference → next evidence.

| Examiner question / claim | Evidence and confidence | Defensible answer; avoid |
|---|---|---|
| Why SST? | F01, S; measured association | Title is motivation; name the fixed layer and extratropics. Not summer SST skill. |
| Can water cross fixed H? | F17, volume identity | Replacement balances divergence without moving H. Not seasonal entrainment. |
| Why no direct export cooling? | F20, tracer identity | Local heat and water leave together. Do not delete exported heat. |
| Is feedback doubled? | F04, A07; conditional | SST enters prescribed weather; overlap possible, no proven second simulated derivative. |
| Persistent yet weak? | F09, T; historical | Correlation is normalized. Do not equate slow share with absolute energy. |
| What did controls remove? | F06, M; intervention | Remove the transport package, not wind heating. Not a current-only effect. |
| Is the block range a confidence interval? | F14, A11; diagnostic | Refits and few years limit coverage. No calibrated 95% claim. |
| What share is eddies? | F06, A08; unidentified | No unique fraction. A residual is not a measured flux. |
| Independent ECCO confirmation? | F03/13, Q; conditional | Shared hydrography and model constraints. State evidence, not independent truth. |
| Conservation without structure? | F08/10/20, A04; verified | First moment can close while gradients decay. No global attribution. |
| Why randomize? | F05, A05; proposal | Test distributions and memory; new time scores cannot enlarge fixed forcing maps. |
| What about decades? | F09, A12; unresolved | Study assumed laws in long simulations. Two bins cannot establish ocean skill. |

## Integrity and decision

Original audit SHA-256 `4d107860b125379d95809caaa34f25387af9c2859f026ed4f88c15900ad3ccde`;
A13 publication `a5f8800f325dcfa92c7d06794481341ce3f4a556`. Its Outcome B,
all twenty dispositions and action limits remain in the [unchanged layer](a13_closure.json).
F01/F13/F15/F17 are specified, not promoted to validation. Two full identity
passes cover 22,066 inputs; only state and provenance change among them.
V04-K compact tables additionally match their own integrity record.
[Local ledger](../runs/a14/evidence.json) and [figure code](../experiments/a14_evidence.py)
preserve exact values and selections. [M02](m02_artifact_retirement.md),
[M03](m03_external_scientific_archival.md) and [M04](m04_globetest_retirement.md)
limit native reproduction; compact results do not certify every rebuild.
No restoration, simulation, model change or later stage. Document checks
verify transcription and identity, not causation. **Next: E01**, not started.
