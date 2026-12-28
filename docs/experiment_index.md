# Experiment and decision index

[Current authority](../PROJECT_STATE.md) · [Methods](../PROVENANCE.md) ·
[Original chronology](archive/pre_e00/README.md) · [Frozen A14 ledger](a14_index.json)

Follow a row to the report for the exact configuration, dates, evidence
and failure history. Order follows development within themes, not commit
timestamps. Parents denote a comparison or question, not reused state.
Unnumbered labels describe work; they are not new experiment IDs.
The first 85 A14 records are cross-indexed here, not a second source of
numerical truth. Later stages do not invalidate earlier negative results.

**H** historical development or diagnostic; **R** accepted reference for
the stated purpose only; **C** corrected implementation; **S** retained
sensitivity, not adoption; **X** rejected or failed proposal; **I**
inconclusive mechanism; **L** documented limitation; **D** deferred;
**M** maintenance. R never means verified ocean skill. Reports are tracked;
bulk output is not implied. M02 = selected bulk retired, M03 = external
archive dependencies, reset = earlier compact evidence only. See
[retention](../PROVENANCE.md#evidence) before attempting reproduction.

Jump to [origins](#origins-and-prototypes), [transport](#s-series-and-numerical-development),
[recovery](#circulation-and-recovery), [observations](#observation-operators),
[forcing](#forcing-and-process-tests), [matched experiments](#matched-experiments-and-diagnoses),
[long history and ECCO](#history-depth-and-independent-comparisons),
[audit](#independent-scientific-audit) or [maintenance](#maintenance-and-preservation).

## Origins and prototypes

| Record and report | Parent / question | Intervention or diagnostic | Result and limit | Status |
|---|---|---|---|---|
| [Surface · flux model](surface_flux_model.md) | notes · What can a motionless layer do? | Heating, damping and conservative diffusion | Thermal reference; No horizontal transport | H |
| [Sst · comparison](era5_comparison.md) | surface · Does it track SST? | ERA5 proxy comparison | Retrospective association; Shared products, not validation | H reset |
| [H reconstruction](h_rebuild.md) | Layer definition | Maximum then remap | Source mask and corner support matter | H |
| [ERA5 target](h_era5_candidate.md) | H reconstruction | Transfer to ERA5 water | Bilinear field selected, not new resolution | R |
| [Partner files](archive/investigations/partner_circulation_audit.md) | Early circulation | Audit signs and arrays | Source uncertainties; no silent adoption | I |
| [MDT recovery](archive/investigations/circulation_reconstruction.md) | Partner files | Rebuild geostrophy | Legacy gradients limited by support | H |
| [Stress hypotheses](archive/investigations/eof_wind_stress_investigation.md) | Atmospheric EOFs | Test regression lineage | Cannot identify mean wind this way | I |
| [Mean stress](archive/investigations/era5_mean_stress_verification.md) | Stress hypotheses | Check supplied rates | Direct source resolves mean branch | R |
| [Mean preparation](mean_circulation_preparation.md) | MDT and mean stress | Combine transports | Legacy Maximenko is not CNES | H |
| [Scheme comparison](archive/investigations/advection_scheme_comparison.md) | Regional tracer | Compare advection methods | Numerical evidence, not observational skill | H |
| [Pilot review](archive/investigations/global_advection_visualisation_and_timestep_review.md) | MUSCL pilot | Display and time checks | Coupling and storage limits; reset | H |
| [Interactive damping](interactive_damping.md) | Surface preview | Vary damping | Exploration only; reset | H |
| [Fast preview](sst_performance_and_fast_preview.md) | Native model | Coarsen for interaction | Not research time policy; reset | H |
| [Interactive SST](interactive_sst_preview.md) | Preview | Expose controls | Historical interface, not a forecast | H |
| [Circulation · physical sensitivity audit](circulation_physical_sensitivity_audit.md) | mean circulation preparation · Are diagnosed rates physical? | Inspect shear and gradients | Extreme rates sensitive to representation; Not a calibration | H |
| [Pilot · muscl advection pilot](archive/investigations/global_muscl_advection_pilot.md) | flow · Can advection be included? | Two-year MUSCL pilot | Exploratory transport; Not paired reference | H reset |
| [Obduction · only implementation](obduction_only_implementation.md) | surface · Can replacement act alone? | Implicit diagonal sink | Stable isolated option; No paired advection | H reset |
| [Step audit · sensitivity and timestep audit](obduction_sensitivity_and_timestep_audit.md) | up · Is seven-day coupling accurate? | Step sensitivity | Exploration only; Local accuracy inadequate | H reset |
| [Variable wind · varying ekman implementation](time_varying_ekman_implementation.md) | pilot · Can wind vary velocity? | Monthly reconstructed stress | Optional preview; Not selected mean flow | H |
| [2A · mean gradient forcing](ekman_mean_gradient_forcing.md) | surface · Does wind act on the mean gradient? | Separate effective heating | Retained in baseline; Surface proxy gradient | H |
| [2B · preview](combined_preview.md) | 2a · Can heat and water be paired? | Add joint coarse advection and exchange | Fixed-volume preview; Not native subduction | H |
| [Atlantic Paint Drop](archive/pre_e00/model_data_and_process_provenance.md#114-regional-expansion-and-read-only-numerical-audit) | Advection only | Five-year synthetic tracer | Pinned numerical test, not thermal validation | H |
| [North Pacific Paint Drop](archive/pre_e00/model_data_and_process_provenance.md#114-regional-expansion-and-read-only-numerical-audit) | Advection only | Five-year synthetic tracer | Pinned numerical test, not thermal validation | H |
| [South Atlantic Paint Drop](archive/pre_e00/model_data_and_process_provenance.md#114-regional-expansion-and-read-only-numerical-audit) | Advection only | Five-year synthetic tracer | Pinned numerical test, not thermal validation | H |
| [Southern Indian Paint Drop](archive/pre_e00/model_data_and_process_provenance.md#114-regional-expansion-and-read-only-numerical-audit) | Advection only | Five-year synthetic tracer | Pinned numerical test, not thermal validation | H |
| [Baseline · sst](baseline_sst.md) | Task 2B · Can prescribed flux and damping drive a slab? | Five years from Jan 1979 ERA5 anomaly at 1 Feb; mean flow, paired exchange and both heat sources; up to three-day coupling | Protected initial comparison, not zero-start V02-R; Surface proxy initialization, not observed layer or accepted temporal convergence | H |
| [H comparison · sensitivity](h_sensitivity.md) | surface · Does fixed-H interpolation matter? | Containing-cell B versus bilinear C; same diffusion and observed Jan1979 initialization,573 intervals | Small hemispheric ERA5 changes; local redistribution and slightly larger Labrador variability; Diffusion-only legacy SST proxy; not present transport/Argo target sensitivity | S |

## S series and numerical development

| Record and report | Parent / question | Intervention or diagnostic | Result and limit | Status |
|---|---|---|---|---|
| [S01 · transport tendencies](s01_transport_tendencies.md) | h · What transport terms are represented? | Offline native transport/tendency diagnosis | Separates geostrophic/Ekman transport and pumping; Native diagnostic exchange differs from coarse paired exchange | H |
| [S02 · historical transport](s02_historical_transport.md) | s01 · Can historical transport integrate? | Historical transport candidate versus boundary controls | Original candidate and numerical limits retained; Legacy boundary/numerical policy, not current validation | H |
| [S03 · historical transport audit](s03_historical_transport_audit.md) | s02 · Why did early transport fail? | Conservative and numerical source audit | Identified transport/boundary representation limitations; Not a calibrated physical circulation | H |
| [S04 · blended advection](s04_blended_advection.md) | s03 · Do empirical transport blends help? | Scaled tracer RHS on fixed volume transport | Empirical changes do not preserve full single-tracer closure; Not mass-consistent replacement physics | X |
| [S05 · boundary consistency](s05_boundary_consistency.md) | s04 · Can consistent boundaries pass gates? | Matched boundary preflight | Local numerical gate rejected full integration; A rejected numerical configuration is not absent transport physics | X |
| [N01 · numerical convergence](n01_numerical_convergence.md) | s05 · Are split steps accurate? | Bounded timestep/solver audit | Separated physical guards and temporal accuracy; Accuracy does not determine physical parameters | H |
| [N02 · higher order coupling](n02_higher_order_coupling.md) | n01 · Does CN/ABA improve accuracy? | Manufactured/analytic higher-order tests | Accepted optional CN and symmetric composition; Default preservation; no observational validation | H |
| [N03 · refined baseline](n03_refined_baseline.md) | n02 · Can refined reference be recovered? | Bounded refinements | Saved reference and convergence evidence; Problem-specific accuracy | H |
| [N04 · extended coupling](n04_extended_coupling.md) | n03 · Is extended coupling reliable? | Stage and developed-state checks | Preserved stage/quadrature/physical accounting; Not a parameter-adequacy proof | H |

## Circulation and recovery

| Record and report | Parent / question | Intervention or diagnostic | Result and limit | Status |
|---|---|---|---|---|
| [V01 · transport verification](v01_transport_verification.md) | n04 · Is paired transport conservative? | Uniform tracer/shared-face checks | Mass/heat identities verified; Zero incoming anomaly remains a closure | H |
| [V01-E · modern circulation](v01e_modern_circulation.md) | v01 · Does modern mean circulation cover the domain? | CNES supplied-reference preparation | Modern source and supported face geometry retained; Surface rather than observed layer mean | H |
| [V01-F · circulation consistency](v01f_circulation_consistency.md) | v01e · Do coverage choices preserve closure? | Boundary/face consistency alternatives | Complete-known-face support distinguishes missing transport; Coverage is not velocity accuracy | R |
| [V01-G · expanded cnes transport](v01g_expanded_cnes_transport.md) | v01f · Can expanded CNES support run? | E3 complete-known-face transport | 92.630156% transport coverage in accepted lineage; Active fringe remains thermally forced without E3 transport | R |
| [V01-G2 · targeted convergence](v01g2_targeted_convergence.md) | v01g · Are targeted intervals converged? | Bounded temporal refinements | Targeted convergence evidence retained; Not all trajectories certified by one check | H M03 |
| [V01-G3 · zero initialized policy](v01g3_zero_initialized_policy.md) | v01g2 · Which zero-start numerical policy? | One-day schemes at February gate | One-day CN/ABA provisional only; Developed-state V02 subsequently failed | H |
| [V02 · fixed layer baseline](v02_fixed_layer_baseline.md) | v01g3 · Does one-day baseline pass developed checks? | Zero-start five-year intended trajectory | Failed original developed-state numerical gate; Do not splice failed states into recovered run | X M03 |
| [V02-R · fixed layer baseline](v02r_fixed_layer_baseline.md) | v02 · Can baseline pass unchanged guards? | Fresh zero-start reference/control with half-day CN/ABA | 60 intervals/61 states 1979–84; bounded checks accepted; Noncoeval with Argo; numerical acceptance not physical validation | R |

## Observation operators

| Record and report | Parent / question | Intervention or diagnostic | Result and limit | Status |
|---|---|---|---|---|
| [O01 · argo fixed layer observations](o01_argo_fixed_layer_observations.md) | v02r · What is the observed target? | Native-H physical-volume integration of mapped profiles | Original overlap operator and support retained; Mapped profiles/thermodynamic conventions require qualification | R |
| [O01-T · argo potential temperature](o01t_argo_potential_temperature.md) | o01 · Are temperature conventions compatible? | Mean-plus-anomaly T/SP conversion to potential temperature0dbar | 180 months2004–2018; 22,052 common footprints retained; Historical conventions conditional; mapped subfreezing sample retained | R |
| [O02 · statistical evaluation](o02_statistical_evaluation.md) | o01t · Is V02-R statistically adequate? | 1979–84 model versus Argo A/B and six windows | Local variance 0.031961 versus noncoeval Argo A 0.181189 K²; Noncoeval; overlapping windows not confidence intervals | R |

## Forcing and process tests

| Record and report | Parent / question | Intervention or diagnostic | Result and limit | Status |
|---|---|---|---|---|
| [V03-A · atmospheric forcing characterization](v03a_atmospheric_forcing_characterization.md) | v02r · What variability is represented? | Offline original forcing reconstruction audit | Pressure reconstruction and cross-source covariance diagnosed; Conditional reconstruction is not atmosphere-only identification | L |
| [V03-B · expanded seasonal forcing](v03b_expanded_seasonal_forcing.md) | v03a · Do seasonal24 regressions improve forcing? | Seasonal expanded predictor fits versus original | Seasonal candidate rejected; no production promotion; More modes/seasonality not automatically more skill | X M02 related diagnostics |
| [V03-B2 · expanded annual forcing](v03b2_expanded_annual_forcing.md) | v03b · Does annual24 alter temperature? | Annual24 versus annual12 with fresh controls | Local temperature variance +39.67% in original 1979–84 contrast; Insufficient amplitude; persistence/coherence remain excessive | R M02 related diagnostics |
| [V03-C · temperature variability budget](v03c_temperature_variability_budget.md) | v03b2 · Where is variability lost? | Accepted full/control states and actual increments | Controls already too persistent/coherent; transport further reduces variance; Combined circulation/exchange/boundary contrast, not separate ablations | L |
| [V03-D · zero diffusion](v03d_zero_diffusion.md) | v03b2 · Is diffusion the main deficit? | Kappa 0 full/control versus 1000 | Variance rises modestly; deep deficit persists; boundary texture grows; Operator-removal limiting case, not fitted kappa | S M02 |
| [V03-E · transport boundary diagnosis](v03e_transport_boundary_diagnosis.md) | v03d · How much is boundary/support implicated? | Original interior and interface classifications | Boundary effects and unsupported fringe distinguished; No independent external reservoir validation | L |
| [V03-F · radiative forcing](v03f_radiative_forcing.md) | v03b2 · Does reconstructed radiation help? | Radiative forcing sensitivity diagnostics | Rejected radiative representation retained as negative evidence; Rejection does not show real radiation is unimportant | X |
| [V03-G · surface feedback](v03g_surface_feedback.md) | v03a · Is SST feedback separable? | Lag estimator audit and conditional forcing overlap | Gamma 16.072239642825945 reproduced; mean local SST/layer correlation 0.5546; SST feedback not fixed-layer feedback; spatial spread not mean uncertainty | L |
| [V03-H · effective surface exchange](v03h_effective_surface_exchange.md) | v03g · Can exchange closure be inferred? | Season/H-aware offline exchange comparisons | Conditional closure evidence, not prognostic validation; Observed SST conditioning and predictor mismatch | L |

## Matched experiments and diagnoses

| Record and report | Parent / question | Intervention or diagnostic | Result and limit | Status |
|---|---|---|---|---|
| [V04-A · subsurface anomaly diagnosis](v04a_subsurface_anomaly_diagnosis.md) | o02 · Are incoming anomalies negligible? | Original base profiles and applied incoming transport | Nonzero mapped base anomalies on qualified support; Incomplete support and transport weighting | H |
| [V04-B · prescribed subsurface](v04b_prescribed_subsurface.md) | v04a · Does prescribed base anomaly matter? | B1 versus contemporary B0 and matched control | Global variance +24.58%; deep +77.40%; Argo-conditioned source/fallback, worse persistence; not independent hindcast | S |
| [V04-C · statistical subsurface memory](v04c_statistical_subsurface_memory.md) | v04b · Can history-only closure replace observations? | Predefined held-out A/M/AM alternatives | M improves tendency MSE 13.78%, fails joint covariance/structure adequacy; History mapping and coupled predictor mismatch | X |
| [V04-D · unreconstructed atmospheric forcing](v04d_unreconstructed_atmospheric_forcing.md) | v04b · Is PC reconstruction limiting? | D0/D1 raw atmosphere versus B0/B1 | D0 variance 0.066085; D1 0.073237 K²; deep D1−B1 only 0.88%; Changed matched reservoirs and surface feedback ambiguity | S |
| [V04-E · atmospheric representation](v04e_atmospheric_representation.md) | v04d · Can joint representation retain relevant forcing? | Offline F72 versus pressure reconstruction | F72 candidate targets joint atmospheric tendency variability; Forcing fit not temperature adequacy | H |
| [V04-F · F72 historical forcing](v04f_f72_historical_forcing.md) | v04e · Does F72 improve actual temperatures? | F0 versus B0,D0 with fresh control | Local variance about 0.06072 K²; deep/structural deficits remain; Not independent atmosphere/temperature validation | S M02 |
| [V04-G · observed heat budget](v04g_observed_heat_budget.md) | v04d · What observed budget is unexplained? | Mapped state operators on 179 midpoint intervals | Large intermediate/deep residual and mean-advection contribution; Lifted gradients, temporal quadrature and shared observations | L |
| [V04-G2 · transport representativeness](v04g2_transport_representativeness.md) | v04g · How faithful is residual mapping? | R+A algebra; perfect-model native/lifted snapshot/increment contrasts | Residual B RMS 0.028933→0.015960 K/day when evaluated A omitted; Algebraic omission not physical ablation; smooth models not observed error bound | L |
| [V04-H · depth dependent circulation](v04h_depth_dependent_circulation.md) | v04g2 · Does relative shear alter surface-through-H? | Conditional Argo shear correction to CNES reference | Layer−surface vector RMS 5.165 mm/s; speed ratio0.96751; Absolute reference unverified; shallow support48.28% | I |
| [V04-H2 · coeval surface reference](v04h2_coeval_surface_reference.md) | v04h · Does coeval DUACS reference matter? | Daily regional DUACS→180 monthly means; same H/shear support | 5479 unique dates; substantial monthly velocity anomalies; Shared MDT, processing/epoch confounding; variance not heat transport | I M03 |
| [V04-I · anomalous geostrophic transport](v04i_anomalous_geostrophic_transport.md) | v04h2 · Can observed geostrophic anomalies explain residual? | Offline variable-H paired source/observed residual contrasts | Large conditional sources worsen matched residual diagnosis; Depth products and observation gradients not identified true heating | I |
| [V04-I2 · anomalous transport representativeness](v04i2_anomalous_transport_representativeness.md) | v04i · Are large source scales numerical artifacts? | Native/footprint paired benchmarks and direct-gradient examples | Independent source reproduced 1.35e−15 K/day; direct gradients do not collapse scale; No full observational error bound or absolute 3D transport closure | I |
| [V04-J · complete flux replay](v04j_complete_flux_replay.md) | v04d · Does complete realized flux repair adequacy? | J1 links raw radiation addition and explicit gamma 0, fresh control | Variance0.258461 versus Argo0.181189; pattern r 0.03622; native−39/+35K; Not factorial damping contrast; fixed historical realized flux lacks response to model T | X M02/M03 |
| [V04-J2 · damping sensitivity](v04j2_damping_sensitivity.md) | v04b · Was uniform gamma sensitivity overlooked? | Gamma 8/B0 gamma 16.07224/gamma 24; identical annual24 maps, each matched control | Variance0.060058/0.042920/0.033841; deep low case only 15.80%observed; Low gamma worsens persistence/pattern; high gamma increases spatial distance coherence | S M02 |

## History depth and independent comparisons

| Record and report | Parent / question | Intervention or diagnostic | Result and limit | Status |
|---|---|---|---|---|
| [V04-K · model adequacy](v04k_model_adequacy.md) | v04b–j2 · Single winner? | Joint comparison | No multi-metric repair; Reused A window | L |
| [V04-L · long historical reference](v04l_long_historical_reference.md) | v04b · Cold start? | Develop both runs from 1979 | Small deep recovery; Changes reservoir too | R M03 |
| [V04-M · fixed layer depth audit](v04m_fixed_layer_depth_audit.md) | v04l · H feasible? | Rebuild alternative off-line | Linked test feasible; Not physical validation | H |
| [V04-N · fixed layer depth sensitivity](v04n_fixed_layer_depth_sensitivity.md) | v04b · Interpolation? | Containing-cell H and dependencies | Deep gap wider; Not seasonal H | S |
| [V04-O · vertical exchange adequacy](v04o_vertical_exchange_adequacy.md) | v04n · Exchange realistic? | Inspect paired rates and donor | Closure yes; magnitude unverified; Net coarse only | I |
| [V04-O1 · oleander eligibility](v04o1_oleander_eligibility.md) | v04o · Independent profiles? | Frozen Oleander intersection | No target hits; No retargeting | X |
| [V04-P · ECCO feasibility](v04p_ecco_feasibility.md) | v04o · Independent budget feasible? | ECCO pilot | Native closure feasible; Model assisted | H |
| [V04-Q1 · ECCO experimental design](v04q1_ecco_experimental_design.md) | v04p · Which hypothesis? | Freeze region, cuts and signs | Mixed alternative allowed; Design only | H |
| [V04-Q2a · ECCO acquisition](v04q2a_ecco_acquisition.md) | v04q1 · Inputs complete? | Authenticate 363 objects | Inventory complete; Not a result on physics | H |
| [V04-Q2b · ECCO reconstruction](v04q2b_ecco_reconstruction.md) | v04q2a · States recoverable? | Reconstruct three cuts | Native ledgers close; Cut sensitive | H |
| [V04-Q3 · ECCO comparative diagnosis](v04q3_ecco_comparative_diagnosis.md) | v04q2b · Where is mismatch? | Match B0 and Argo | Mixed discrepancies; Raw work qualified by A10 | L |

## Independent scientific audit

| Record and report | Parent / question | Intervention or diagnostic | Result and limit | Status |
|---|---|---|---|---|
| [A01 · historical result identity](a01_historical_result_identity.md) | v04l · Case identity? | Compare arrays | Published cases match; Not every rebuild | H |
| [A01b · case selection cache correction](a01b_case_selection_cache_correction.md) | a01 · Fallback safe? | Fail closed and hash cache | Routing corrected; Not retroactive | C |
| [A02 · dry face connectivity](a02_dry_face_connectivity.md) | v04q3 · Dry leakage? | Audit connectivity | Three pathways; Not heat flow through land | L |
| [A02b · muscl connectivity correction](a02b_muscl_connectivity_correction.md) | a02 · Prevent leakage? | Directional wet masks | Wall tests pass; Prospective | C |
| [A02c · connectivity trajectory sensitivity](a02c_connectivity_trajectory_sensitivity.md) | a02b · Historical reach? | B0 paired replay | Small footprint effect; Not all histories | S |
| [A03 · spatial temporal variability](a03_spatial_temporal_variability.md) | v04q3 · Scale deficit? | Split local variance | Departures deficient; Proxy clocks | L |
| [A04a · numerical attenuation](a04a_numerical_attenuation.md) | a03 · Spatial loss? | Translation controls | Strong scale dependence; Manufactured | L |
| [A04b · historical numerical attenuation](a04b_historical_numerical_attenuation.md) | v04b · Work in history? | Replay retained stages | Net removal; Two dense months | L |
| [A04c · regional spatial refinement](a04c_regional_spatial_refinement.md) | a04b · Recover contrast? | Regional refinement | No material monthly gain; One interval | S |
| [A05 · atmospheric basis and truncation](a05_atmospheric_basis_and_truncation.md) | v04e · Predictability? | Separate P72 and F72 | Pressure loss persists; Not oracle | L |
| [A05b · pressure regularization](a05b_pressure_regularization.md) | a05 · Regularize? | Blocked ridge comparison | Conditional trade-offs; No adoption | I |
| [A05c · constrained pressure regularization](a05c_constrained_pressure_regularization.md) | a05b · Recover contrasts? | Constrain scores | Increment too small; Repeated folds | I |
| [A06 · observational uncertainty](a06_observational_uncertainty.md) | a03 · Mapping error? | Bound required error | Large discrepancy survives; No independent truth | L |
| [A07 · air sea feedback](a07_air_sea_feedback.md) | v03g · Causal damping? | Lag and epoch controls | Conditional only; Prescribed SST | L |
| [A08 · transport sampling](a08_transport_sampling.md) | v04i2 · Residual interpretable? | Scale and wave tests | Aliasing possible; Not real error estimate | L |
| [A09 · donor work](a09_donor_work.md) | v04o · Donor effect? | Fixed-rate work | Substantial sensitivity; Shared profiles | L |
| [A10 · ECCO pairing](a10_ecco_pairing.md) | v04q3 · Invariant work? | Pair heat and volume | Rank reversal; No unique attribution | L |
| [A11 · finite record](a11_finite_record.md) | a10 · Inference robust? | Refit, enumerate and split | Intervals descriptive; Few independent years | L |
| [A12 · low frequency](a12_low_frequency.md) | v04l · Long skill? | Matched spectra and precision | Two slow bins; Model years not observations | L |
| [A13 · audit register closure](a13_audit_register_closure.md) | a01–a12 · Audit complete? | Reconcile all twenty | Qualified closure; No physical promotion | L |
| [A14 · Integrated synthesis](a14_scientific_synthesis.md) | A13 | Specify model and tests | Outcome B; E01 recommended before later E00 insertion | R |

## Maintenance and preservation

| Record and report | Parent / question | Intervention or diagnostic | Result and limit | Status |
|---|---|---|---|---|
| [Initial cleanup](repository_cleanup.md) | Local workspace | Review retention | Later retirement supersedes A/B policy | M |
| [Historical retirement](historical_retirement.md) | Initial cleanup | Preserve compact evidence | No guarantee of full native rerun | M |
| [Storage cleanup](local_storage_cleanup.md) | Local products | Inventory and disposition | Use recorded scope only | M |
| [History reset](experiment_reset_and_static_viewer.md) | Viewer history | Separate static view and retired runs | Compact evidence retained | M |
| [Input relocation](data_directory_reorganisation.md) | Raw and prepared inputs | Record path changes | Preserve original hashes | M |
| [Repository layout](repository_structure.md) | Project paths | Separate historical investigations | Original execution references remain | M |
| [Notation review](notation.md) | Czaja notes | Check PDF and dimensions | Flux scaling and drift clarified | M |
| [M01 plan](m01_storage_cleanup_plan.md) | Storage audit | Specify retention | Plan not execution | M |
| [M01](m01_storage_cleanup_completion.md) | M01 plan | Record executed scope | Protect scientific dependencies | M |
| [M02](m02_artifact_retirement.md) | V04-L storage gate | Ledger-controlled deletion | 2,494 exact retirements | M |
| [M03](m03_external_scientific_archival.md) | Retained bulk | Relocate to archive | 3,990 records; transfer user-confirmed | M |
| [M04](m04_globetest_retirement.md) | M03 | Consolidate exact inputs | Retired sibling not a runtime dependency | M |
| [E00](e00_documentation_migration.md) | A14 | Archive and reorganize documentation | One current provenance; historical layouts retained | M |

## Deferred work

**D** · E01 independent review comes next, not started. E02–E06 are
conditional; V04-R, V05 and long integrations remain proposals in the
[current sequence](../PROJECT_STATE.md#roadmap). Older next-action
paragraphs, including earlier S06 and V06 labels, are not authorizations.
