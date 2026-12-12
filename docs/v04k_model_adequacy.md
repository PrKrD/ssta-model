# V04-K — Consolidated model adequacy, uncertainty and research direction

## Executive decision

Retain original gamma16.072239642825945 W/(m² K), annual24 as working atmospheric
reference, V02-R numerical/physical reference, CNES/E3 mean and single geographically
varying fixed late-winter H. No alternative reference, spatial damping, residual
forcing or added mechanism is promoted. Complete-flux replay and anomalous
geostrophic integration branches remain closed/deferred on their existing evidence.
The original project title, *Hybrid Statistical–Dynamical Modelling of Global Sea
Surface Temperature Anomalies*, is broader than the implemented **extratropical
fixed-layer potential-temperature anomaly** target. Neither word global nor SST
should conceal that distinction.

**Exactly one next action:** under separate authorization, produce one unchanged-
physics longer historical B0 reference **and its equally long matched boundary
control**, then compare their2008–2013 segment with the already-retained zero-
initialized B0/control. No such integration or preparatory physical implementation
is performed here. This fundamental initial-condition/finite-window question has
higher current value than another mechanism, gamma fit or spatial map.

The five-year deep-H deficit is real for these finite initialized comparisons.
It is **not yet identified as a stationary coupled-model deficiency**. The local
memory diagnostics, lack of a controlled current long/warm history and limitations
of deleting one year make a longer controlled reference necessary before that
stronger interpretation. This does not claim that initialization explains the
whole deficit or that a longer run will repair it.

## Scope, evidence and acceptance meanings

This milestone reads accepted reports/configurations and compact authoritative
products through J2. J and J2 completion/publication proofs were verified; J2
HEAD5fccd41ef4fe818d3d5474c56682f2ad428cd145 and remote main matched at preflight.
J2's16refinements,480physical cases and608software tests are reused, not repeated
scientific computations. [Definition](../configs/v04k_model_adequacy.toml).
New work is JSON synthesis, local analytical diagnostics, registers and up to
three figure families. No ocean integration, acquisition, fitting, forcing
re-estimation, observed-target reconstruction or physical/default change.
Processing estimate60–300s,peak<1GB,output<100MB,excluding preserved external data.

Four acceptance levels must remain separate:

1. **Numerical acceptance:** original stability, convergence and physical ledger
   tolerances pass for a particular discretized experiment.
2. **Physical consistency:** signs, dimensions, shared faces and mass/heat pairing
   are internally consistent; this does not establish correct parameter values.
3. **Statistical adequacy:** variance, persistence, geographical patterns, distance
   coherence and mode structure must be considered separately; no composite score.
4. **Independent validation:** prescribed historical PCs, shared Argo sources and
   common MDT information do not constitute independent predictive evidence.

## Scientific experiment lineage

This matrix synthesizes actual contrasts and decision status; a rejected
approximation is not evidence that the underlying process is unimportant.
Report links contain original execution/configuration references; the machine
matrix includes exact report fingerprints, config links and retained-product
references. Historical recommendations for V05 are dated statements, superseded
by current user scope and the present decision, not automatic authorization.

| Report / question | Actual change and control | Quantitative or bounded finding | Limitation | Status |
|---|---|---|---|---|
| [h_sensitivity](h_sensitivity.md): Does fixed-H interpolation matter? | Containing-cell B versus bilinear C; same diffusion and observed Jan1979 initialization,573 intervals | Small hemispheric ERA5 changes; local redistribution and slightly larger Labrador variability | Diffusion-only legacy SST proxy; not present transport/Argo target sensitivity | Historical diagnostic; bilinear H retained |
| [s01_transport_tendencies](s01_transport_tendencies.md): What transport terms are represented? | Offline native transport/tendency diagnosis | Separates geostrophic/Ekman transport and pumping | Native diagnostic exchange differs from coarse paired exchange | Diagnostic |
| [s02_historical_transport](s02_historical_transport.md): Can historical transport integrate? | Historical transport candidate versus boundary controls | Original candidate and numerical limits retained | Legacy boundary/numerical policy, not current validation | Historical evidence only |
| [s03_historical_transport_audit](s03_historical_transport_audit.md): Why did early transport fail? | Conservative and numerical source audit | Identified transport/boundary representation limitations | Not a calibrated physical circulation | Diagnostic |
| [s04_blended_advection](s04_blended_advection.md): Do empirical transport blends help? | Scaled tracer RHS on fixed volume transport | Empirical changes do not preserve full single-tracer closure | Not mass-consistent replacement physics | Not retained reference |
| [s05_boundary_consistency](s05_boundary_consistency.md): Can consistent boundaries pass gates? | Matched boundary preflight | Local numerical gate rejected full integration | A rejected numerical configuration is not absent transport physics | Rejected candidate, failed evidence preserved |
| [n01_numerical_convergence](n01_numerical_convergence.md): Are split steps accurate? | Bounded timestep/solver audit | Separated physical guards and temporal accuracy | Accuracy does not determine physical parameters | Numerical evidence |
| [n02_higher_order_coupling](n02_higher_order_coupling.md): Does CN/ABA improve accuracy? | Manufactured/analytic higher-order tests | Accepted optional CN and symmetric composition | Default preservation; no observational validation | Numerical infrastructure retained |
| [n03_refined_baseline](n03_refined_baseline.md): Can refined reference be recovered? | Bounded refinements | Saved reference and convergence evidence | Problem-specific accuracy | Numerical reference evidence |
| [n04_extended_coupling](n04_extended_coupling.md): Is extended coupling reliable? | Stage and developed-state checks | Preserved stage/quadrature/physical accounting | Not a parameter-adequacy proof | Numerical evidence |
| [v01_transport_verification](v01_transport_verification.md): Is paired transport conservative? | Uniform tracer/shared-face checks | Mass/heat identities verified | Zero incoming anomaly remains a closure | Physical consistency retained |
| [v01e_modern_circulation](v01e_modern_circulation.md): Does modern mean circulation cover the domain? | CNES supplied-reference preparation | Modern source and supported face geometry retained | Surface rather than observed layer mean | Candidate/source evidence |
| [v01f_circulation_consistency](v01f_circulation_consistency.md): Do coverage choices preserve closure? | Boundary/face consistency alternatives | Complete-known-face support distinguishes missing transport | Coverage is not velocity accuracy | E3 support retained |
| [v01g_expanded_cnes_transport](v01g_expanded_cnes_transport.md): Can expanded CNES support run? | E3 complete-known-face transport | 92.630156% transport coverage in accepted lineage | Active fringe remains thermally forced without E3 transport | Mean CNES/E3 retained |
| [v01g2_targeted_convergence](v01g2_targeted_convergence.md): Are targeted intervals converged? | Bounded temporal refinements | Targeted convergence evidence retained | Not all trajectories certified by one check | Numerical diagnostic |
| [v01g3_zero_initialized_policy](v01g3_zero_initialized_policy.md): Which zero-start numerical policy? | One-day schemes at February gate | One-day CN/ABA provisional only | Developed-state V02 subsequently failed | Superseded by V02-R half-day |
| [v02_fixed_layer_baseline](v02_fixed_layer_baseline.md): Does one-day baseline pass developed checks? | Zero-start five-year intended trajectory | Failed original developed-state numerical gate | Do not splice failed states into recovered run | Failed, preserved |
| [v02r_fixed_layer_baseline](v02r_fixed_layer_baseline.md): Can baseline pass unchanged guards? | Fresh zero-start reference/control with half-day CN/ABA | 60intervals/61states1979–84; bounded checks accepted | Noncoeval with Argo; numerical acceptance not physical validation | Accepted numerical/physical reference |
| [o01_argo_fixed_layer_observations](o01_argo_fixed_layer_observations.md): What is the observed target? | Native-H physical-volume integration of mapped profiles | Original overlap operator and support retained | Mapped profiles/thermodynamic conventions require qualification | Observation operator retained |
| [o01t_argo_potential_temperature](o01t_argo_potential_temperature.md): Are temperature conventions compatible? | Mean-plus-anomaly T/SP conversion to potential temperature0dbar | 180months2004–2018;22,052 common footprints retained | Historical conventions conditional; mapped subfreezing sample retained | Qualified observational candidate |
| [o02_statistical_evaluation](o02_statistical_evaluation.md): Is V02-R statistically adequate? | 1979–84 model versus ArgoA/B and six windows | Local variance0.031961 versus coeval-window ArgoA0.181189K² | Noncoeval; overlapping windows not confidence intervals | Method accepted, adequacy not established |
| [v03a_atmospheric_forcing_characterization](v03a_atmospheric_forcing_characterization.md): What variability is represented? | Offline original forcing reconstruction audit | Pressure reconstruction and cross-source covariance diagnosed | Conditional reconstruction is not atmosphere-only identification | Diagnostic |
| [v03b_expanded_seasonal_forcing](v03b_expanded_seasonal_forcing.md): Do seasonal24 regressions improve forcing? | Seasonal expanded predictor fits versus original | Seasonal candidate rejected; no production promotion | More modes/seasonality not automatically more skill | Rejected candidate |
| [v03b2_expanded_annual_forcing](v03b2_expanded_annual_forcing.md): Does annual24 alter temperature? | Annual24 versus annual12 with fresh controls | Local temperature variance+39.67% in original1979–84 contrast | Insufficient amplitude; persistence/coherence remain excessive | Working atmospheric reference, not default validation |
| [v03c_temperature_variability_budget](v03c_temperature_variability_budget.md): Where is variability lost? | Accepted full/control states and actual increments | Controls already too persistent/coherent; transport further reduces variance | Combined circulation/exchange/boundary contrast, not separate ablations | Diagnostic |
| [v03d_zero_diffusion](v03d_zero_diffusion.md): Is diffusion the main deficit? | Kappa0 full/control versus1000 | Variance rises modestly; deep deficit persists; boundary texture grows | Operator-removal limiting case, not fitted kappa | Not promoted;1000 retained |
| [v03e_transport_boundary_diagnosis](v03e_transport_boundary_diagnosis.md): How much is boundary/support implicated? | Original interior and interface classifications | Boundary effects and unsupported fringe distinguished | No independent external reservoir validation | Diagnostic, original masks retained |
| [v03f_radiative_forcing](v03f_radiative_forcing.md): Does reconstructed radiation help? | Radiative forcing sensitivity diagnostics | Rejected radiative representation retained as negative evidence | Rejection does not show real radiation is unimportant | Rejected representation |
| [v03g_surface_feedback](v03g_surface_feedback.md): Is SST feedback separable? | Lag estimator audit and conditional forcing overlap | Gamma16.072239642825945 reproduced; mean local SST/layer correlation0.5546 | SST feedback not fixed-layer feedback; spatial spread not mean uncertainty | Closure unverified, no replacement |
| [v03h_effective_surface_exchange](v03h_effective_surface_exchange.md): Can exchange closure be inferred? | Season/H-aware offline exchange comparisons | Conditional closure evidence, not prognostic validation | Observed SST conditioning and predictor mismatch | Not promoted |
| [v04a_subsurface_anomaly_diagnosis](v04a_subsurface_anomaly_diagnosis.md): Are incoming anomalies negligible? | Original base profiles and applied incoming transport | Nonzero mapped base anomalies on qualified support | Incomplete support and transport weighting | Diagnostic |
| [v04b_prescribed_subsurface](v04b_prescribed_subsurface.md): Does prescribed base anomaly matter? | B1 versus contemporary B0 and matched control | Global variance+24.58%;deep+77.40% | Argo-conditioned source/fallback, worse persistence; not independent hindcast | Sensitivity retained, source not promoted |
| [v04c_statistical_subsurface_memory](v04c_statistical_subsurface_memory.md): Can history-only closure replace observations? | Predefined held-out A/M/AM alternatives | M improves tendency MSE13.78%, fails joint covariance/structure adequacy | History mapping and coupled predictor mismatch | No closure promoted |
| [v04d_unreconstructed_atmospheric_forcing](v04d_unreconstructed_atmospheric_forcing.md): Is PC reconstruction limiting? | D0/D1 raw atmosphere versus B0/B1 | D0 variance0.066085;D1 0.073237K²;deep D1−B1 only0.88% | Changed matched reservoirs and surface feedback ambiguity | Diagnostic, annual24 retained |
| [v04e_atmospheric_representation](v04e_atmospheric_representation.md): Can joint representation retain relevant forcing? | Offline F72 versus pressure reconstruction | F72 candidate targets joint atmospheric tendency variability | Forcing fit not temperature adequacy | Bounded F experiment authorized historically |
| [v04f_f72_historical_forcing](v04f_f72_historical_forcing.md): Does F72 improve actual temperatures? | F0 versus B0,D0 with fresh control | Local variance about0.06072K²; deep/structural deficits remain | Not independent atmosphere/temperature validation | F72 not promoted |
| [v04g_observed_heat_budget](v04g_observed_heat_budget.md): What observed budget is unexplained? | Mapped state operators on179midpoint intervals | Large intermediate/deep residual and mean-advection contribution | Lifted gradients, temporal quadrature and shared observations | Diagnostic, no residual forcing |
| [v04g2_transport_representativeness](v04g2_transport_representativeness.md): How faithful is residual mapping? | R+A algebra; perfect-model native/lifted snapshot/increment contrasts | ResidualB RMS0.028933→0.015960K/day when evaluated A omitted | Algebraic omission not physical ablation; smooth models not observed error bound | Mapping limitations demonstrated |
| [v04h_depth_dependent_circulation](v04h_depth_dependent_circulation.md): Does relative shear alter surface-through-H? | Conditional Argo shear correction to CNES reference | Layer−surface vector RMS5.165mm/s;speed ratio0.96751 | Absolute reference unverified; shallow support48.28% | Mean retained, no production correction |
| [v04h2_coeval_surface_reference](v04h2_coeval_surface_reference.md): Does coeval DUACS reference matter? | Daily regional DUACS→180monthly means; same H/shear support | 5479unique dates; substantial monthly velocity anomalies | Shared MDT, processing/epoch confounding; variance not heat transport | Mean branch closed; source foundation retained |
| [v04i_anomalous_geostrophic_transport](v04i_anomalous_geostrophic_transport.md): Can observed geostrophic anomalies explain residual? | Offline variable-H paired source/observed residual contrasts | Large conditional sources worsen matched residual diagnosis | Depth products and observation gradients not identified true heating | No integration or additive source promotion |
| [v04i2_anomalous_transport_representativeness](v04i2_anomalous_transport_representativeness.md): Are large source scales numerical artifacts? | Native/footprint paired benchmarks and direct-gradient examples | Independent source reproduced1.35e−15K/day; direct gradients do not collapse scale | No full observational error bound or absolute 3D transport closure | Anomalous-geostrophic integration branch deferred/closed |
| [v04j_complete_flux_replay](v04j_complete_flux_replay.md): Does complete realized flux repair adequacy? | J1 links raw radiation addition and explicit gamma0, fresh control | Variance0.258461 versusArgo0.181189;patternr0.03622;native−39/+35K | Not factorial damping contrast; fixed historical realized flux lacks response to modelT | Negative multi-metric result; branch closed |
| [v04j2_damping_sensitivity](v04j2_damping_sensitivity.md): Was uniform gamma sensitivity overlooked? | Gamma8/B0gamma16.07224/gamma24; identical annual24 maps, each matched control | Variance0.060058/0.042920/0.033841;deep low case only15.80%observed | Low gamma worsens persistence/pattern; high gamma increases spatial distance coherence | No coefficient/map promotion; J3 deferred |

## Consistent contemporary comparison

All contemporary rows retain original O02 physical-volume observation mapping,
22,052 footprints, original overlap-area statistical weights, population local
centred covariance, original effective-H bins and spatial pairs. Global below
means **common extratropics**, not tropical/global-ocean validation. Equal monthly
statistical weights are unchanged. Model samples are actual60completed month-end
states for February2008–January2013; mapped Argo monthly estimates are not identical
temporal averages. Saved observed EOF basis2008–2018 is not the five-year self-EOF.
Overlapping Argo/B0/control metrics from J and J2 were independently checked equal
before merging. Missing family/record combinations remain absent, not zero.
No quantity was silently reweighted, interpolated, detrended or standardized.

| Record | Local variance K² | /Argo | Regional variance K² | Local lag1 | Regional lag1 | Geographical variance-pattern r | Signed mean K |
|---|---|---|---|---|---|---|---|
| Argo_A | 0.181189 | 100.00% | 0.00102579 | 0.57593 | 0.82694 | 1.00000 | -0.035325 |
| B0 | 0.042920 | 23.69% | 0.00059819 | 0.79354 | 0.92530 | 0.24293 | +0.003166 |
| B1 | 0.053469 | 29.51% | 0.00062029 | 0.81042 | 0.92317 | 0.51532 | -0.005686 |
| F0 | 0.060720 | 33.51% | 0.00086496 | 0.76349 | 0.92212 | 0.25166 | -0.083542 |
| D0 | 0.066085 | 36.47% | 0.00083084 | 0.73978 | 0.91218 | 0.26511 | -0.087551 |
| D1 | 0.073237 | 40.42% | 0.00094485 | 0.74731 | 0.92293 | 0.44376 | -0.096411 |
| J1 | 0.258461 | 142.65% | 0.02340906 | 0.84193 | 0.99647 | 0.03622 | -0.350057 |
| J2-L | 0.060058 | 33.15% | 0.00086936 | 0.82742 | 0.94487 | 0.18636 | +0.002178 |
| J2-H | 0.033841 | 18.68% | 0.00045506 | 0.76227 | 0.90869 | 0.27734 | +0.003293 |
| B_control | 0.060342 | 33.30% | 0.00067370 | 0.84586 | 0.92865 | 0.39204 | +0.011359 |
| F_control | 0.080878 | 44.64% | 0.00155715 | 0.81858 | 0.95483 | 0.45559 | -0.115545 |
| D_control | 0.091003 | 50.23% | 0.00150848 | 0.80030 | 0.94852 | 0.50087 | -0.121183 |
| J_control | 0.465624 | 256.98% | 0.10005670 | 0.91325 | 0.99912 | 0.14167 | -0.566777 |
| J2-L_control | 0.092004 | 50.78% | 0.00091413 | 0.88320 | 0.94381 | 0.35201 | +0.016069 |
| J2-H_control | 0.045429 | 25.07% | 0.00052353 | 0.81223 | 0.91439 | 0.41227 | +0.008829 |

| Record | H<50 variance K² | H50–150 | H≥150 | EOF1 absolute K² | EOF1 fraction | Observed5projection K² | 5EOF subspace cos² |
|---|---|---|---|---|---|---|---|
| Argo_A | 0.179761 | 0.188979 | 0.159940 | 0.018887 | 0.10424 | 0.031875 | 1.00000 |
| B0 | 0.090870 | 0.048689 | 0.021705 | 0.012167 | 0.28348 | 0.010986 | 0.22860 |
| B1 | 0.094763 | 0.057234 | 0.038506 | 0.013641 | 0.25511 | 0.013837 | 0.30421 |
| F0 | 0.161136 | 0.069639 | 0.024982 | 0.013492 | 0.22220 | 0.010879 | 0.20742 |
| D0 | 0.183764 | 0.075781 | 0.026282 | 0.013466 | 0.20377 | 0.010412 | 0.18475 |
| D1 | 0.186340 | 0.081150 | 0.038846 | 0.014170 | 0.19348 | 0.012017 | 0.21664 |
| J1 | 1.425873 | 0.283583 | 0.058936 | 0.122172 | 0.47269 | 0.045072 | 0.19694 |
| J2-L | 0.135918 | 0.069630 | 0.025271 | 0.017470 | 0.29088 | 0.016027 | 0.21877 |
| J2-H | 0.067778 | 0.037840 | 0.019060 | 0.009263 | 0.27371 | 0.008299 | 0.23070 |
| B_control | 0.120698 | 0.065058 | 0.040635 | 0.017246 | 0.28581 | 0.015315 | 0.20580 |
| F_control | 0.202214 | 0.090109 | 0.041948 | 0.018783 | 0.23224 | 0.013935 | 0.17513 |
| D_control | 0.237517 | 0.102522 | 0.042967 | 0.019584 | 0.21521 | 0.013017 | 0.14608 |
| J_control | 2.089011 | 0.530527 | 0.105804 | 0.314017 | 0.67440 | 0.068276 | 0.14039 |
| J2-L_control | 0.192461 | 0.100301 | 0.057975 | 0.034098 | 0.37062 | 0.026628 | 0.20426 |
| J2-H_control | 0.086487 | 0.048613 | 0.032088 | 0.012584 | 0.27701 | 0.010762 | 0.20515 |

### Distinct spatial metrics and persistence

Variance-pattern correlation compares **where local variance is large**, not
pairwise temperature correlation versus distance. Temporal persistence is a third
quantity. J2 shows why none can stand in for another: gamma24 improves patternr
and early temporal persistence but increases400–800km pair correlations in all
four principal basins; gamma8 does the opposite for those distance correlations
while worsening patternr and temporal persistence. Longer-distance/directional
changes are not universally monotone. All models retain substantial coherence
excess. Original basin/directional/interior/boundary arrays are retained in the
machine comparison, not replaced by a single displayed North Atlantic bin.

| Record | NA400–800 all | Zonal | Meridional |
|---|---|---|---|
| Argo_A | 0.46100 | 0.50785 | 0.41543 |
| B0 | 0.73961 | 0.85726 | 0.64250 |
| B1 | 0.69208 | 0.80727 | 0.60525 |
| F0 | 0.72551 | 0.82904 | 0.63029 |
| D0 | 0.66832 | 0.76461 | 0.58190 |
| D1 | 0.64496 | 0.73959 | 0.56067 |
| J1 | 0.71998 | 0.79847 | 0.63371 |
| J2-L | 0.72903 | 0.85664 | 0.63071 |
| J2-H | 0.74540 | 0.85706 | 0.64894 |
| B_control | 0.76317 | 0.87445 | 0.65452 |
| F_control | 0.72760 | 0.83401 | 0.62576 |
| D_control | 0.64917 | 0.75471 | 0.55437 |
| J_control | 0.79374 | 0.84940 | 0.72121 |
| J2-L_control | 0.76644 | 0.88108 | 0.65313 |
| J2-H_control | 0.76173 | 0.86983 | 0.65645 |

B1 has the highest geographical variance-pattern correlation among these tested
full models, but is Argo-conditioned and too persistent. J1 supplies much more
absolute EOF/projected energy, not correspondingly accurate modes, and has
unacceptable drift/extremes. J2-H improves early local persistence relative to B0,
not enough to match observations, and lowers amplitude. There is no single winner
and no fitted composite score or metric weighting is introduced.

### Distributions, extremes, native texture and robustness

All original full distributions, means, tails, regional/H statistics and native
neighbour/checker diagnostics are retained by reference in comparison_products.
Native texture is a solver-grid statistic, not Argo-footprint spatial correlation.
A missing native record in a source family is explicitly unavailable there; it
is not assigned zero texture. J1 native−39.083/+35.223K anomalies occur in the
original unsupported active transport fringe; its control is similarly extreme.
These are not absolute water temperatures and were not clipped or removed from
the primary target. The negative structural J1 result survives original interior
and calendar/first-year sensitivities, so it is not solely those extremes.

| Record | Common min K | Common max K | Calendar removed variance | First year excluded | Both | Original interior |
|---|---|---|---|---|---|---|
| Argo_A | -7.31817 | 7.75836 | 0.163598 | 0.181744 | 0.157698 | 0.189648 |
| B0 | -2.14411 | 2.44960 | 0.040215 | 0.045341 | 0.041763 | 0.041887 |
| B1 | -2.39223 | 2.47657 | 0.050157 | 0.055854 | 0.051316 | 0.053542 |
| F0 | -2.93764 | 2.70957 | 0.055195 | 0.062781 | 0.055540 | 0.056065 |
| D0 | -2.98039 | 3.05416 | 0.059823 | 0.067836 | 0.059497 | 0.060112 |
| D1 | -3.17279 | 3.05849 | 0.066484 | 0.074873 | 0.065768 | 0.067963 |
| J1 | -8.16028 | 23.18409 | 0.245193 | 0.212552 | 0.196707 | 0.188362 |
| J2-L | -2.49621 | 2.98654 | 0.057165 | 0.062335 | 0.058489 | 0.057753 |
| J2-H | -1.92782 | 2.23293 | 0.031293 | 0.035936 | 0.032580 | 0.033339 |
| B_control | -3.71765 | 2.85594 | 0.057472 | 0.062430 | 0.058773 | 0.059477 |
| F_control | -4.30346 | 3.03409 | 0.074939 | 0.082909 | 0.075067 | 0.075712 |
| D_control | -4.92823 | 3.45652 | 0.084118 | 0.092576 | 0.083347 | 0.084574 |
| J_control | -10.77393 | 26.81573 | 0.446648 | 0.352782 | 0.331399 | 0.377682 |
| J2-L_control | -4.82031 | 3.22840 | 0.088787 | 0.090325 | 0.086385 | 0.090101 |
| J2-H_control | -3.11381 | 2.59528 | 0.042727 | 0.047876 | 0.044397 | 0.045033 |

### Sampling context and noncoeval baseline

O02's original1979–84 V02-R local variance0.031961K² is separate from the coeval
B0-era comparisons above. It must not be ranked as a same-period physical change.
Original observed five-year windows2008…2013 give combined local variance
0.18119–0.22747K²; ArgoB0.22160 differs appreciably from ArgoA0.18119. Modern132-
month and full180-month contexts give0.225972 and0.205962K². These ranges describe
record-dependent variability, **not confidence intervals**, independent samples
or uncertainty bounds on model error. Window overlap and small effective sample
sizes matter. O02 sampling dates, regional statistics and sensitivities are
retained exactly in dedicated machine products; no windows are invented here.


### Regional variance and retained native diagnostics

| Record | North Atlantic | North Pacific | South Atlantic | Southern Indian | Gulf Stream | Extension | Kuroshio | Agulhas |
|---|---:|---:|---:|---:|---:|---:|---:|---:|
| Argo_A | 0.249427 | 0.244066 | 0.206617 | 0.201085 | 0.508228 | 0.912264 | 0.617673 | 0.424188 |
| B0 | 0.070531 | 0.084015 | 0.026878 | 0.026514 | 0.162186 | 0.115197 | 0.056767 | 0.041652 |
| B1 | 0.096599 | 0.091757 | 0.041428 | 0.039474 | 0.231110 | 0.243719 | 0.079154 | 0.066248 |
| F0 | 0.083953 | 0.106374 | 0.036111 | 0.044640 | 0.175693 | 0.127952 | 0.076815 | 0.053070 |
| D0 | 0.087566 | 0.116011 | 0.039654 | 0.051134 | 0.189516 | 0.143025 | 0.087166 | 0.061963 |
| D1 | 0.106676 | 0.118976 | 0.049717 | 0.060861 | 0.255840 | 0.234560 | 0.100090 | 0.076125 |
| J1 | 0.396262 | 0.370716 | 0.128599 | 0.197989 | 0.564534 | 0.377634 | 0.227170 | 0.175769 |
| J2-L | 0.093693 | 0.123322 | 0.035292 | 0.034153 | 0.209503 | 0.140814 | 0.067394 | 0.052644 |
| J2-H | 0.056748 | 0.064045 | 0.021896 | 0.021835 | 0.131874 | 0.097927 | 0.048683 | 0.035071 |

All regional values above are area-mean local variance inK², distinct from regional-mean time-series variance retained for each group in machine products.

| Record | Native minimum K | Native maximum K | Normalized neighbour contrast | Mean monthly checker RMS K |
|---|---:|---:|---:|---:|
| B0 | -2.620668 | 2.622576 | 0.075164 | 0.002582 |
| B1 | -2.620655 | 2.556648 | 0.097996 | 0.003727 |
| F0 | -4.644202 | 2.981004 | 0.087332 | 0.003887 |
| D0 | -5.289143 | 3.117649 | 0.117360 | 0.005082 |
| D1 | -5.286644 | 3.121712 | 0.122718 | 0.005663 |
| J1 | -39.082869 | 35.222709 | 0.096721 | 0.014810 |
| J2-L | -3.198256 | 3.076751 | 0.073780 | 0.003167 |
| J2-H | -2.409705 | 2.424324 | 0.076448 | 0.002298 |

## Physical conclusions and covariance qualifications

- **Atmospheric representation:** annual24 increases variance over annual12;
  rawD0/D1 and F72 recover some lost variability and reduce some coherence.
  Deep/structure deficits remain and mode correspondence can worsen. Reconstruction
  loss is demonstrated, not the sole bottleneck or atmosphere-only identification.
- **Feedback:** J2 isolates the prescribed uniform coefficient conditional on
  fixed annual24 maps. Gamma8 raises global variance39.93% but worsens temporal
  persistence/patternr; deep variance reaches only15.80%observed. Gamma24 lowers
  variance21.15%, improves some pattern/persistence metrics, not distance coherence.
  No tested coefficient resolves principal deficiencies. J1 instead links raw
  radiation with gamma0 and changing state/reservoir; it cannot isolate gamma.
  Realized historical flux is not a prognostic feedback on model temperature.
- **Diffusion:** kappa0 is a dynamical limiting contrast, not an optimized physical
  diffusivity. Modest variance increase and stronger coastal texture do not resolve
  deep-H structure. Keep1000; no further parameter rescue.
- **Mean transport/exchange:** full versus transport-free controls measures their
  combined effects plus altered boundary coupling. Controls themselves are too
  persistent/coherent. Paired exchange must retain positive upward inflow and
  shared horizontal mass divergence. Neither algebraically deleting a diagnosed
  advection term nor reading a quadratic allocation is a physical ablation.
- **Subsurface:** B1−B0 demonstrates an important conditional contribution,
  especially deepH, but source/target share Argo and coverage/fallback qualifications.
  Rejected statistical memory approximations do not establish an unimportant
  interior; zero incoming anomaly remains an acknowledged closure limitation.
- **Budgets and boundaries:** actual signed damping heat can be positive (J2-L
  +8.33591e20J) or negative (J2-H−7.32102e20J) despite positive gamma. Their imported
  anomaly heat differs−4.65888e21 versus−8.31379e19J with fresh matched reservoirs.
  B0 signed import about−1.0282e21J is neither held fixed nor an observational truth.
  Actual source energies are equal in the controlled bracket, so this is not a
  hidden forcing-amplitude adjustment. Signed heat is not quadratic variance.
- **Finite response:** Var(J2-L)=0.042920130+0.003948844+0.013188625;
  Var(J2-H)=0.042920130+0.001341796−0.010420516 K². Signed covariance is essential.
  Actual integrated endpoint-midpoint quadratic allocations reassemble finite
  changes but are not independent causal contributions to temporal variance.
- **Observed residual:** G/G2 demonstrates strong evaluated-advection dependence
  and mapping/quadrature limitations (RMS0.028933→0.015960K/day for R+A), not a
  physically consistent alternative circulation or quantified missing forcing.
  Smoother perfect-model tests cannot bound sharper observed-gradient errors.
- **Circulation representativeness:** H's5.165mm/s conditional shear RMS and H2's
  coeval reference/velocity variability do not independently validate absolute
  depth-average currents or heat transport; shared MDT and product/epoch differences
  persist. Velocity variance alone is not thermal-transport importance.
- **Anomalous geostrophic transport:** I/I2 reproduces large diagnosed scales,
  including direct-gradient examples; unfavorable residual covariance/vertical
  and operator uncertainty blocks source promotion. This closes that proposed
  integration, not the physical importance of anomalous ocean transport.

## Fundamental governing-assumption audit

Systematic controlled uniform-gamma sensitivity had been overlooked until J2,
despite substantial investigation of more complicated mechanisms. Numerical
verification and an empirical coefficient source did not close that scientific
gap. This motivates the register **before more physical complexity**, rather
than assuming all fundamental choices have already been dynamically tested.
Theoretical identities, user-fixed architecture, empirical closures/prescribed
fields and discretionary numerical/experimental choices are deliberately separate.
A successful implementation/physical-sign test is not a dynamical parameter
sensitivity or proof of parameter adequacy. No row implies authorization to alter
an untested assumption; the final single next action has priority.

| Term/field/condition | Category | Physical justification/current implementation | Has sensitivity been dynamically tested? | Uncertainty/identifiability | Variance/structure/persistence/low-frequency consequences | Further investigation |
|---|---|---|---|---|---|---|
| Single fixed-layer Theta | Framework/user architecture | Czaja fixed late-winter prism; one prognostic layer, not SST | No controlled architecture alternative | Seasonal SST/layer mismatch; not surface temperature validation | Changes all variance/memory and physical target | Retain; do not add layers before initialization audit |
| H(x) | Framework fixedness; empirical prescribed depth | Maximum climatological MLD; ERA5-target bilinear selected H; volume=A*H | Legacy573-month diffusion-only containing-cell/bilinear comparison; NO fully coupled H/Argo-target sensitivity | MLD definition/interpolation/coverage; not a free amplitude multiplier | Heat capacity, gamma/H, heating/H, H*u_geo, Ekman/H, divergence/exchange, harmonic-H diffusion and observation volumes all change | Not next; any future alternative requires coherent transport/exchange/target reconstruction |
| rho=1025,cp=3990 | Physical constant approximations | Fixed seawater heat capacity scaling | No targeted dynamic sensitivity | Small constitutive approximation versus much larger closure/initialization ambiguity | Together scale heat capacity/source/relaxation and budgets | No present evidence prioritizes tuning constants |
| gamma=16.072239642825945 | Empirical closure | Positive reliable primary SST-leading turbulent lag1, area-weighted extratropical estimate | YES J2 gamma8/24 full/control; J1 is linked radiation/gamma change, NOT isolated | SST feedback not fixed-layer feedback; spatial spread not mean confidence interval; source overlap | Variance/persistence compete; distance coherence and pattern correlation respond differently | Retain original; J3 deferred, no optimum or fit |
| Atmospheric turbulent forcing | Empirical prescribed reconstruction | Annual24 intercept-free pressure-PC maps and historical PCs; downward-positive W/m2 | YES annual12/24, rawD0/D1, F72F0 with matched controls | Target contains feedback; fold reconstruction not independent future forcing | Reconstruction suppresses amplitude/complexity; reservoir also changes | Keep annual24 fixed in next initialization comparison |
| Radiative exchange | Omitted forcing/closure choice | No radiation in reference; J1 adds rawSW/LW and removes gamma | Linked J1 only for complete realized replay; no isolated current positive-gamma radiation trajectory | Realized flux has historical SST feedback and does not respond to modelT | Can raise variance but cause drift/extremes; not a missing-source correction by fiat | Closed replay branch; no new radiation implementation |
| Anomalous Ekman heating | Framework term with empirical forcing/background | -rho*cp*M_Ek_prime dot grad(background); separate from mean-flow anomaly advection | Retained in controlled trajectories; no isolated accepted current full-model on/off attribution | Stress reconstruction, background gradient, missing covariance; not an air-sea flux | H-scaled heating, patterns and signed source covariance | Retain; no duplicate Ekman transport source |
| Background temperature gradient | Prescribed empirical proxy | Original annual ERA5 surface climatological gradient for Ekman; not measured layer mean | No isolated current dynamical background-gradient sensitivity; I2 offline examples | Epoch/surface-depth mismatch; variable-H averaging and differentiation do not commute | Heating amplitude/direction and low-frequency covariance | Unresolved; keep fixed for fundamental initialization test |
| Mean geostrophic velocity | Prescribed empirical field | CNES surface reference extended through fixedH; E3 supported faces | No physically isolated accepted current mean-replacement trajectory; H/H2 offline shear/anchor audits | No independent absolute layer current; MDT/epoch/vertical covariance | Advection, divergence, exchange, boundaries and spatial redistribution | Retain CNES/E3; mean-replacement branch closed for now |
| Mean Ekman transport | Theoretical closure with prescribed stress | Coriolis-based depth-integrated transport; mean velocity M/H | No isolated current dynamical sensitivity | Stress mean/Coriolis/support and vertical distribution | H-dependent horizontal transport, pumping and paired divergence | Retain; no tropical extension or arbitrary multiplier |
| Horizontal anomaly advection | Governing process plus numerical representation | Shared outward volume faces, conservative MUSCL-MC/RK2 | Combined full/control comparisons; legacy blends are NOT clean physical ablations | Mean through-H proxy, solver-native0.5deg support and boundaries | Redistribution and variance/pattern/persistence through correlations | Do not infer independent causal variance from quadratic allocation |
| Paired vertical exchange | Mass consistency plus empirical coarse closure | D=sumF;Bup=maxD,0;Bdown=max(-D,0);lambda=Bup/(AH) | Full/control changes it with advection; no isolated consistent rate change | Net coarse exchange loses unresolved gross exchange; diagnosticSu is not same quantity | Relaxation, source covariance, low-frequency memory | Retain mass pairing and positive upward sign, no free exchange tuning |
| Subduction tracer export | Governing mass/tracer identity | Downward exported anomaly equals cell anomaly, -Bdown*Tcell | Analytical uniform-tracer/face tests; not an independent fitted parameter | Unknown unresolved pathways are outside this closure | Conservation and transport covariance | No independent sign/scale sensitivity justified |
| Incoming base anomaly | Boundary/interior empirical closure | Reference zero anomaly; B1 prescribed Argo at originalH with original fallback | YES B1 versusB0 (conditional observed source) | Incomplete incoming support and shared observational target; no self-contained prognostic interior | Deep variance gain but persistence/covariance limitations | Zero retained as limitation; rejected statistical closure not reopened |
| Horizontal kappa=1000 | Empirical subgrid closure | Conservative div(kappa*H*gradT)/H with harmonic faceH | YES V03D kappa0 limiting full/control | Zero case not calibrated physical diffusivity; resolution/closure dependence | Smooths spatial structure and damps quadratic measure; deep deficit persists | Retain1000; no further tuning before initialization assessment |
| Artificial inflow reservoir | Discretionary boundary methodology | Fresh parameter/forcing-matched no-advection/no-obduction control; physical-time endpoint interpolation | Reservoir changes with forcing/gamma; not independently isolated history choice | No independent open-ocean boundary truth; conditional external heat supply | Signed imports, coherence and long-history response | Next reference must have equally long matched reservoir; do not hold incompatible boundary histories |
| Coasts, periodic seam and pole | Geometry plus numerical boundary choices | Impermeable represented coasts, periodic longitude, volume-reduced shared polar thermal DOF | Analytical/numerical checks, no isolated physical boundary-geometry sensitivity | Source resolution/coastal gaps and shared-cap representativeness | Local extremes/gradients and spatial support | Retain and audit; no domain changes |
| Active mask/E3 fringe | Prescribed coverage and computational policy | Original thermally active domain larger than known-face E3 transport support | Offline original interior/fringe sensitivities; no clean new dynamical mask ablation | Primary observations include partial support; restricted samples not representative of all domain | Fringe drift/extremes (especiallyJ1), altered mixing and coherence | Keep original primary support and explicit interior checks |
| Initial Theta=0 | Discretionary experimental initial condition | Exactly zero1Feb2008 in contemporary60-interval experiments | No controlled current warm/long-history versus zero pair; old observed initialization used different model | Unknown true initial layer and reservoir state; short windows confound memory | Transient variance suppression or drift; long modes may survive first-year deletion | YES highest-priority longer controlled history/initialization comparison |
| Five-year evaluation window | Discretionary sampling choice | 60equal-weight completed endpoints; no monthly-mean invention | First-year/calendar/interior offline sensitivities; no longer accepted current reference trajectory | Stationarity, low-frequency realization and spin-up not separately identified | Sample variance, EOFs and long lags depend strongly on finite record | YES same next initialization/history comparison; no interdecadal skill claim now |
| Anomaly-reference conventions | Empirical statistical definition | Forcing full1979–2026calendar climates; Argo2004–2018; local window centring for variances | Existing climate-offset diagnostics, no retuned trajectory reference | Zero in different climatologies is not same historical state; forcing five-year mean may be nonzero | Signed drift/heat and low-frequency power; recentering removes real anomalies | Retain references unchanged; distinguish from equilibration in next history assessment |
| O01 physical-volume operator | Observation definition plus mapping approximation | Sum native overlap A*H for profile-layer target; statistical weights then overlap AREA | Offline constant/integral and G2 perfect-model roundtrip/native/lifted tests, no target alteration | Mapped1deg profiles, subgridH, incomplete vertical support; gradients not recoverable at native resolution | Variance smoothing, gradient/covariance errors and depth attribution | Keep fixed; no new observed target or interpolation |
| Argo thermodynamic/profile assumptions | Empirical observation conventions | Qualified mean+anomaly T/SP, potentialT referenced0dbar, original no-gap/extrapolation rules | O01-T controlled conversion; no new observational product | Mapped cold outlier, sparse coverage and unquantified errors; salinity not an added prognostic state | Observed target variance/structure, shared source-validation dependence | Record unresolved; do not invent error bounds |
| Monthly endpoints versus observations | Sampling/operator approximation | Actual model month ends versus mapped monthly Argo estimates | G2 snapshot versus finite-interval operator/quadrature benchmarks | Monthly average products omit within-month covariance and intermediate states | Gradient, tendency, high-frequency variance and apparent residual | Keep meanings explicit; no relabelling or interpolation |
| CN/ABA,dt0.5d,CFL0.25,CG1e-14 | Discretionary verified numerical choices | Accepted half-day split diffusion/damping and explicit transport with original guards | YES N01–N04,V02 failure/recovery and bounded checks for later cases | Numerical convergence does not establish physical parameters or equilibrium | Controls truncation/solver error, not observational adequacy | Retain; focused gates for any later authorized integration |
| Unresolved anomalous ocean transport | Missing physical-process hypothesis | Not implemented in reference; I/I2 offline paired/gradient benchmarks | No authorized dynamical anomalous-geostrophic integration | Observed source scale/covariance and vertical/reference dependence unresolved | Could alter structure/memory, but no demonstrated model variance gain | Integration deferred/branch closed; not evidence mechanism unimportant |

## Initial-condition memory and finite-window assessment

For local rate a=gamma/(rho cp H), deterministic initial error decays exp(−at).
Separately a_eff=a+lambda uses the **existing** supported obduction coefficient,
not an invented transport rate. These omit horizontal transport, diffusion,
open-boundary history and coupled modal/non-normal behaviour; neither supplies
an upper/lower bound or an equilibration time of the full model. Unknown initial
error amplitude prevents translating fractions into actual K error.

Diagnostic summaries below use original solver-active area and **computational
H** bins; they are not silently pooled with observation-effective-H statistics.
The10% reporting threshold is descriptive, not a physical acceptance criterion.
The exact historical duration of each trajectory remains unchanged; analytic
one/five-year displays use365.2425days/year only as a labelled time convention.

| Deep group | Local rate | Mean initial fraction1yr | 5yr | Area>10%after5yr | Stationary finite-window OU factor | Zero-start OU factor |
|---|---|---|---|---|---|---|
| north | surface | 0.58080 | 0.09469 | 29.38% | 0.50848 | 0.44798 |
| north | surface_plus_obduction | 0.36998 | 0.04930 | 14.81% | 0.66257 | 0.61381 |
| south | surface | 0.55995 | 0.07241 | 25.50% | 0.52935 | 0.46674 |
| south | surface_plus_obduction | 0.38816 | 0.04130 | 13.91% | 0.65208 | 0.59958 |

The final two columns illustrate **expected demeaned continuous-window variance
relative to an infinite-record stationary local OU variance**, under unit white
forcing. They are not actual annual24 predictions, observation correction factors
or permission to divide model variance by a number. For x=aT, the stationary
factor is1−2(x−1+exp(−x))/x²; zero-start factor additionally accounts for the missing
initial covariance. Independent numerical integration of the analytical covariance
tests the formula. Finite-window demeaning itself suppresses slow-mode variance,
even in a stationary process; zero initialization is an additional distinction.
This calculation does not produce synthetic model states or integrate an ocean.

Original first-year exclusion leaves large deficits and preserves sensitivity
ordering, but evaluates only48months of the same trajectory, not a new equilibrated
initial-condition ensemble. In deep local relaxation regimes a year is not many
e-foldings. Deleting the first year also changes the historical forcing realization
and removes genuine anomalies, so its result cannot identify spin-up bias alone.
Whole-window centring removes each local mean, not all transient drift or unknown
initial memory. Calendar removal from five values/month removes some genuine
interannual variability and likewise is not equilibration evidence.

Zero initialization sets anomaly relative to model/forcing conventions, **not an
observed historically neutral ocean**. A nonzero mean of a five-year forcing
segment against its full-record climatology can represent real historical low-
frequency forcing, a reference offset, or both. It must not be silently recentered
to eliminate drift. Argo's2004–2018 anomalies, forcing1979–2026 calendars and each
comparison's local time means have different roles. Neither matching means nor
high persistence establishes stationary variability.

**Decision:** initial-condition and finite-window sensitivity remain unresolved
for the actual coupled model. Longer matched historical evidence is required
before interpreting the observed deep-H variance discrepancy as stationary.
This qualifies the interpretation, not the saved deficit, and does not invalidate
the already accepted controlled finite-history differences.

## H is simultaneously dynamics and target, not an amplitude knob

The fixed late-winter layer follows Czaja's exchange/thermal-memory framework,
not a seasonal mixed layer or measured SST. Empirical H is the maximum monthly
MLD climatology, with selected interpolation and polar/support rules. It controls:
AH thermal inertia; F/(rho cp H) and gamma/(rho cp H); H*u_geo depth-integrated
transport; mean Ekman velocityM/H; transport divergence and Bup/(AH) exchange;
conservative harmonic-H diffusion; and native overlap A*H, profile integration
limits, observed layer temperature and observation-effective H. Changing H without
rebuilding those linked quantities is not a clean physical sensitivity.

A genuine older H-representation sensitivity **was** integrated: containing-cell
versus ERA5-target bilinear H with diffusion, same observed January1979 initialization
and573interval forcing. Its small hemispheric changes/local redistribution are
not a current-circulation H experiment. It did not rebuild the later O01/Argo
fixed-layer target or test current CNES/E3 transport pairing. Thus 'H has never
been tested dynamically' would be false, while 'current coupled H adequacy has
been validated' is also unsupported. Any future H alternative must be physically
justified and reconstruct transport/exchange/observational target consistently.
V04-K changes none of them and does not introduce seasonal H.

## Uncertainty and identifiability register

| Uncertainty | Evidence class | Current conclusion | What can reduce it |
|---|---|---|---|
| Observational representativeness | Conditional | O01/O02 physical-volume support known; mapping smoothing/frontal/coastal errors not bounded | Existing retained support/window comparisons reduce some sampling ambiguity; independent profile/error data needed for complete bound |
| Temperature/salinity conventions | Conditional | O01-T qualified potentialT preserves original source and cold mapped outlier | Existing source audit only; improved conventions/validation require independent metadata/observations |
| Fixed-layer versus SST | Strongly supported distinction; unresolved closure | V03G winter/summer discrepancies; layer is not surface | Existing paired diagnostics; a different physical target requires user architecture decision, not relabelling |
| Observation lift and horizontal gradients | Strongly supported diagnostic error; true error unresolved | G/G2 mapping and I2 variable-H derivative noncommutation | Retained perfect-model evidence cannot bound sharper observed gradients; depth-resolved constraints needed |
| Monthly temporal meaning | Strongly supported mismatch | Model endpoints and observation monthly estimates differ | Existing interval/snapshot benchmarks help; unknown submonthly covariance not reconstructed |
| Anomaly references and drift | Conditional | Forcing, Argo and local-window climates differ; no finite-window source recentering | Existing raw means/references can be audited without integrating; effects on long-history model remain untested |
| Atmosphere/feedback separation | Unresolved | SST-linked turbulent target and predictor overlap; realized flux not responding to modelT | No independent atmosphere-only identification or fitted fixed-layer gamma from current evidence |
| Uniform-gamma adequacy | Strongly supported negative result within bracket | J2 demonstrates sensitivity, no tested uniform coefficient resolves deficiencies | Not uncertainty of a globally optimal gamma; no further fit or J3 implementation |
| Subsurface source support | Conditional | Original coverage/fallback and Argo conditioning; B1 not independent predictive validation | Existing masks/covariance help; self-contained interior closure would need new constraints/architecture authorization |
| Mean circulation reference/vertical structure | Conditional | H/H2 modest relative shear does not independently validate absolute layer transport | Shared MDT/reference epoch and missing depth products require independent constraints for absolute validation |
| Artificial boundaries | Unresolved physical validity, verified accounting | Matched reservoirs/imports exact numerically but external history is model-conditioned | Long matched history can test initialization dependence; independent boundary truth not currently available |
| Unsupported active fringe | Strongly supported local issue | Original interior checks and J1 extreme anomalies | Existing products separate influence; no primary mask replacement or general representativeness guarantee |
| Unresolved ocean processes | Unresolved | Residual and source benchmarks do not uniquely identify missing physics | Requires physically identified products/closure, not residual fitting or new complexity by default |
| Finite historical sample | Strongly supported limitation | Five model years,15Argo years,47.8forcing years have different spectral resolution | Existing O02 windows are descriptive dependent ranges, not confidence intervals; longer current reference needed |
| Initial-condition memory | Unresolved actual coupled effect; local sensitivity demonstrated | Known H/gamma/lambda permit slow local modes; first-year exclusion does not prove equilibrium | New authorized controlled history comparison necessary to separate from stationary deep deficiency |
| Low-frequency adequacy | Unsupported as validation | Neither monthly deficit nor high persistence identifies realistic decadal spectrum | Need equilibrated length-converged model spectra, independent holdout and uncertainty before decadal claims |
| Predictive independence | Unsupported for conditioned experiments | Argo-derived prescribed base source and target share data; historical forcing prescribed | Need independent temporal/observational holdout and coupled closure validation; none invented here |
| H structural uncertainty | Unresolved for current coupled target | Legacy interpolation sensitivity exists, not physically consistent H/transport/Argo-target experiment | Any future alternative requires coherent all-term and target rebuild; no H amplitude tuning |
| Numerical versus physical acceptance | Strongly supported distinction | Strict guards and convergence pass while statistics fail | Existing tests bound numerical errors only; no physical adequacy inferred |

## Readiness for the original research objective

| Use | Readiness | Minimum missing evidence |
|---|---|---|
| A Controlled mechanism investigations | Suitable with strict conditional controls and numerical gates | Keep consistent boundaries/geometry; separate parameter/physical effects from initialization and sampled history |
| B Historical fixed-layer reconstruction | Conditional experimental reconstruction, not validated general hindcast | Initialization/history assessment, coeval independent targets and documented observation/forcing errors |
| C Statistical atmospheric forcing generation | Representation diagnostics available; stochastic production NOT ready/authorized | Validated joint source temporal/spatial/cross covariance and feedback interpretation, independent held-out performance; not merely more EOFs |
| D Credible decadal/interdecadal temperature variability | Not established | Longer equilibrated current-physics reference, length/window-converged spectra, independent holdout and sampling/structural uncertainty; forcing record alone is insufficient |
| E Interpreting layer anomalies as SST | Not generally defensible | Separate season/H-dependent surface-layer relation and target validation; do not relabel fixed-layer prognostic state |

Monthly amplitude/structure deficits are demonstrated for the tested finite
histories; they do not mathematically prove deficient decadal spectra. Conversely,
excess local/regional persistence may reflect artificial memory, slow transients
or coherent forcing; it does not supply credible low-frequency variance. The
574-month forcing record contains only a few realizations at interdecadal periods,
while Argo's180months and the ocean's60states are still more restrictive. Existing
forcing band-power/slab-response studies (V04-E/I/J2) are conditional descriptive
spectra, not validated coupled decadal responses. A fifteen-year Argo spectrum
cannot resolve robust interdecadal statistics. No spectral confidence intervals
or hypothetical low-frequency observations are invented here.

A defensible progression requires known initialization influence on common dates,
adequate model record length and consistent spectral estimators, explicit removal
versus retention of trends/references, independent observational/temporal tests,
and a stated fixed-layer rather than SST target. Even a longer historical reference
would not by itself validate stochastic forcing or interdecadal climate skill.


### Retained spectral evidence, not inferred decadal skill

V04-E uses574monthly samples,12samples/year, one-sided boxcar periodograms,
local temporal mean removal but no linear detrend. Its prescribed bands are
0<f<1/7,1/7≤f≤1,1<f≤6cycles/year; the >7year band contains only six Fourier bins.
Leakage, trends and nonstationarity remain. Five-year trajectory spectra have
no resolved >7year band: an empty band is unresolved, not zero physical power.
Full-record common-footprint combined forcing local lag1 is0.0805annual24,
0.0796F72 and0.0765target, while regional lag1 is0.2494,0.6489 and0.6126.
These differ from short overlap statistics and distinguish local persistence
from regional coherent low-frequency behavior. Source regional variance
8.296893e−8annual24 versus4.349308e−7F72 and4.464961e−7target(K/day)² shows
that reconstruction loss is not frequency-neutral; it does not identify a
validated ocean decadal response. J2's full-record gain/phase and local slab
response are likewise not coupled-model equilibration or spectral validation.

## One bounded next research action, not executed

**One long-history B0 reference/control pair using unchanged physics and source
maps**, from1February1979 to1January2019 (479monthly intervals,480endpoints),
using the existing1979–2018 subset of retained annual24 PCs. Start from exactly
zero1979 in both, retain original gamma/H/kappa/CNES/E3/zero-base anomaly and
numerics. Its2008–2013 segments are compared with already-retained B0/control,
not a rerun or gamma sweep. This tests the joint internal-and-boundary historical
initialization dependence; it does not isolate those two pathways separately.
The2004–2018 Argo overlap then supports multiple declared windows of the same
long reference. Fixed source maps/reference climates must not be refitted or
recentered to make results agree.

- **Question/value:** are the deep finite-window deficits and excess memory
  substantially conditional on restarting the model and its reservoir at zero
  in2008, before adding mechanisms to explain a possibly transient discrepancy?
- **Minimum inputs:** existing annual24 maps/full PCs, original geometry/H/mean
  transport and references, existing B0/control and O02/Argo; no acquisition or
  observational target rebuild. Original bounded numerical checks are required
  for the later authorized run, not replaced by this synthesis.
- **Planning resources:** extrapolating J2's3464s for two5yr pairs gives about3.8h
  for one40yr pair before conservative overhead; plan4–8h,about3GB RAM and20–30GB
  retained float64 states/actual budgets. This is a prospective estimate, not
  execution evidence or approval to run it here.
- **Progression condition:** consistent numerical gates and common-date full/control
  differences establish whether initialization is small relative to the reported
  gaps and descriptive observed window variation; evaluate variance, patterns,
  persistence, means, depth and spectra jointly, with criteria declared before
  execution. No arbitrary percentage is fitted here as an acceptance threshold.
- **Stopping/narrowing condition:** if established history removes much of the
  apparent deficiency, stop stationary attribution based on five-year restarts
  and narrow conclusions to initialized sensitivities until baseline adequacy is
  reassessed. If deficits persist after demonstrable history/length stability,
  narrow claims to a qualified fixed-layer mechanism model rather than starting
  an indefinite complexity/tuning sequence or automatic V05. If no stable
  interpretation emerges, report low-frequency readiness unresolved.

This ranks the three original strategic directions: retain architecture for a
qualified low-frequency question **conditionally**, do not add a physical mechanism
without identification, and keep the SST/fixed-layer target distinction explicit
without changing the user-selected architecture. Spatial damping J3 remains
deferred. No recommended investigation, spin-up, warm start, stochastic generation,
parameter optimization or physical implementation is executed by V04-K.

## Reproducibility and preservation

[Retained compact products](../runs/scientific_analysis/v04k_model_adequacy/) include
44-row experiment matrix, complete retained-family comparison values and exact
source-by-record references, assumption and uncertainty registers, original O02
window context, analytical local-memory factors and source SHA256 inventory.
Missing family/record statistics remain explicitly unavailable. No trajectories
or large archives were copied. Exact predecessor maintained documents are
archived and authorized successor hashes recorded in K's own version ledger;
no historical manifest, execution, failure or publication receipt is rewritten.
Globetest is read-only. Focused formula tests, software/style checks and final
preservation/publication outcome are recorded in the local completion receipt.
Only explicit intended research source/configuration/test/report and maintained
documents are published; all generated products and local receipts stay ignored.
