# Experiment and decision index

[Current authority](../PROJECT_STATE.md) · [Methods](../PROVENANCE.md) ·
[Original chronology](archive/pre_e00/README.md) · [Frozen A14 ledger](a14_index.json)

Follow a row to the report for the exact configuration, dates, evidence
and failure history. Order follows development within themes, not commit
timestamps. Parents denote a comparison or question, not reused state.
Unnumbered labels describe work; they are not new experiment IDs.
All 85 A14 genealogy records are cross-indexed here, not a second source of
numerical truth. Later stages do not invalidate earlier negative results.

**H** historical development or diagnostic; **R** accepted reference for
the stated purpose only; **C** corrected implementation; **S** retained
sensitivity, not adoption; **X** rejected or failed proposal; **I**
inconclusive mechanism; **L** documented limitation; **D** deferred;
**M** maintenance. R never means verified ocean skill. Reports are tracked;
bulk output is not implied. M02 = selected bulk retired, M03 = external
archive dependencies, M06 = selected exact copies retired with local donors,
reset = earlier compact evidence only. See
[retention](../PROVENANCE.md#evidence) before attempting reproduction.

Jump to [origins](#origins-and-prototypes), [transport](#s-series-and-numerical-development),
[recovery](#circulation-and-recovery), [observations](#observation-operators),
[forcing](#forcing-and-process-tests), [matched experiments](#matched-experiments-and-diagnoses),
[long history and ECCO](#history-depth-and-independent-comparisons),
[audit](#independent-scientific-audit) or [maintenance](#maintenance-and-preservation).

## Origins and prototypes

| Record and report | Parent / question | Intervention or diagnostic | Result and limit | Status |
|---|---|---|---|---|
| [Surface flux model](surface_flux_model.md) | Notes · What can a motionless layer do? | Heating, damping and conservative diffusion | Thermal reference; no horizontal transport | H |
| [SST comparison](era5_comparison.md) | Surface · Does it track SST? | ERA5 proxy comparison | Retrospective association; shared products, not validation | H reset |
| [H reconstruction](h_rebuild.md) | Layer definition | Maximum then remap | Source mask and corner support matter | H |
| [ERA5 target](h_era5_candidate.md) | H reconstruction | Transfer to ERA5 water | Bilinear field selected, not new resolution | R |
| [Partner files](archive/investigations/partner_circulation_audit.md) | Early circulation | Audit signs and arrays | Source uncertainties; no silent adoption | I |
| [MDT recovery](archive/investigations/circulation_reconstruction.md) | Partner files | Rebuild geostrophy | Legacy gradients limited by support | H |
| [Stress hypotheses](archive/investigations/eof_wind_stress_investigation.md) | Atmospheric EOFs | Test regression lineage | Cannot identify mean wind this way | I |
| [Mean stress](archive/investigations/era5_mean_stress_verification.md) | Stress hypotheses | Check supplied rates | Direct source resolves mean branch | R |
| [Mean preparation](mean_circulation_preparation.md) | MDT and mean stress | Combine transports | Legacy Maximenko is not CNES-CLS22 | H |
| [Scheme comparison](archive/investigations/advection_scheme_comparison.md) | Regional tracer | Compare advection methods | Numerical evidence, not observational skill | H |
| [Pilot review](archive/investigations/global_advection_visualisation_and_timestep_review.md) | MUSCL pilot | Display and time checks | Coupling and storage limits; reset | H |
| [Interactive damping](interactive_damping.md) | Surface preview | Vary damping | Exploration only; reset | H |
| [Fast preview](sst_performance_and_fast_preview.md) | Native model | Coarsen for interaction | Not the research time-step policy; reset | H |
| [Interactive SST](interactive_sst_preview.md) | Preview | Expose controls | Historical interface, not a forecast | H |
| [Circulation · physical sensitivity](circulation_physical_sensitivity_audit.md) | Mean circulation preparation · Are diagnosed rates physical? | Inspect shear and gradients | Extreme rates sensitive to representation; not a calibration | H |
| [MUSCL advection pilot](archive/investigations/global_muscl_advection_pilot.md) | Circulation · Can advection be included? | Two-year MUSCL pilot | Exploratory transport; not the paired reference | H reset |
| [Obduction-only implementation](obduction_only_implementation.md) | Surface · Can replacement act alone? | Implicit diagonal sink | Stable isolated option; no paired advection | H reset |
| [Obduction time-step sensitivity](obduction_sensitivity_and_timestep_audit.md) | Obduction · Is seven-day coupling accurate? | Step sensitivity | Exploration only; local accuracy inadequate | H reset |
| [Time-varying Ekman implementation](time_varying_ekman_implementation.md) | Pilot · Can wind vary velocity? | Monthly reconstructed stress | Optional preview; not the selected mean flow | H |
| [2A · mean-gradient forcing](ekman_mean_gradient_forcing.md) | Surface · Does wind act on the mean gradient? | Separate effective heating | Retained in baseline; surface proxy gradient | H |
| [2B · combined preview](combined_preview.md) | 2A · Can heat and water be paired? | Add joint coarse advection and exchange | Fixed-volume preview; not native subduction | H |
| [Atlantic Paint Drop](archive/pre_e00/model_data_and_process_provenance.md#114-regional-expansion-and-read-only-numerical-audit) | Advection only | Five-year synthetic tracer | Pinned numerical test, not thermal validation | H |
| [North Pacific Paint Drop](archive/pre_e00/model_data_and_process_provenance.md#114-regional-expansion-and-read-only-numerical-audit) | Advection only | Five-year synthetic tracer | Pinned numerical test, not thermal validation | H |
| [South Atlantic Paint Drop](archive/pre_e00/model_data_and_process_provenance.md#114-regional-expansion-and-read-only-numerical-audit) | Advection only | Five-year synthetic tracer | Pinned numerical test, not thermal validation | H |
| [Southern Indian Paint Drop](archive/pre_e00/model_data_and_process_provenance.md#114-regional-expansion-and-read-only-numerical-audit) | Advection only | Five-year synthetic tracer | Pinned numerical test, not thermal validation | H |
| [Baseline SST](baseline_sst.md) | Task 2B · Can prescribed flux and damping drive a slab? | Five years from 1 February 1979 using the January ERA5 anomaly; mean flow, paired exchange and both heat sources; up to three-day coupling | Protected surface-proxy initialization, not observed layer temperature or zero-start V02-R; temporal convergence not established | H |
| [H interpolation sensitivity](h_sensitivity.md) | Surface · Does fixed-H interpolation matter? | Containing-cell B versus bilinear C; same diffusion and January 1979 initialization, 573 intervals | Small hemispheric changes but local redistribution and slightly greater Labrador variability; legacy SST proxy, not a transport or Argo test | S |

## S series and numerical development

| Record and report | Parent / question | Intervention or diagnostic | Result and limit | Status |
|---|---|---|---|---|
| [S01 · transport tendencies](s01_transport_tendencies.md) | H comparison · What transport terms are represented? | Offline native transport/tendency diagnosis | Separates geostrophic/Ekman transport and pumping; native diagnostic exchange differs from coarse paired exchange | H |
| [S02 · historical transport](s02_historical_transport.md) | S01 · Can historical transport integrate? | Historical transport candidate versus boundary controls | Original candidate and numerical limits retained; legacy boundary/numerical policy, not current validation | H |
| [S03 · historical transport audit](s03_historical_transport_audit.md) | S02 · Why did early transport fail? | Conservative and numerical source audit | Identified transport/boundary representation limitations; not a calibrated physical circulation | H |
| [S04 · blended advection](s04_blended_advection.md) | S03 · Do empirical transport blends help? | Scaled tracer RHS on fixed volume transport | Empirical changes do not preserve full single-tracer closure; not mass-consistent replacement physics | X |
| [S05 · boundary consistency](s05_boundary_consistency.md) | S04 · Can consistent boundaries pass gates? | Matched boundary preflight | Local numerical gate rejected full integration; this does not rule out transport physics | X |
| [N01 · numerical convergence](n01_numerical_convergence.md) | S05 · Are split steps accurate? | Bounded timestep/solver audit | Separated physical guards and temporal accuracy; accuracy does not determine physical parameters | H |
| [N02 · higher-order coupling](n02_higher_order_coupling.md) | N01 · Does Crank–Nicolson with symmetric splitting improve accuracy? | Manufactured/analytic higher-order tests | Optional scheme accepted; defaults preserved; no observational validation | H |
| [N03 · refined baseline](n03_refined_baseline.md) | N02 · Can refined reference be recovered? | Bounded refinements | Saved reference and convergence evidence; problem-specific accuracy | H |
| [N04 · extended coupling](n04_extended_coupling.md) | N03 · Is extended coupling reliable? | Stage and developed-state checks | Preserved stage/quadrature/physical accounting; not a parameter-adequacy proof | H |

## Circulation and recovery

| Record and report | Parent / question | Intervention or diagnostic | Result and limit | Status |
|---|---|---|---|---|
| [V01 · transport verification](v01_transport_verification.md) | N04 · Is paired transport conservative? | Uniform tracer/shared-face checks | Mass/heat identities verified; zero incoming anomaly remains a closure | H |
| [V01-E · modern circulation](v01e_modern_circulation.md) | V01 · Does modern mean circulation cover the domain? | Prepare supplied CNES-CLS22 velocities | Source and supported faces retained; surface velocities are not measured layer means | H |
| [V01-F · circulation consistency](v01f_circulation_consistency.md) | V01-E · Do coverage choices preserve closure? | Boundary/face consistency alternatives | Complete-known-face support distinguishes missing transport; coverage is not velocity accuracy | R |
| [V01-G · expanded CNES-CLS22 transport](v01g_expanded_cnes_transport.md) | V01-F · Can expanded CNES-CLS22 support run? | E3 complete-known-face transport | E3 covers 92.630156% of active thermal area; fringe retains thermal forcing without E3 transport | R |
| [V01-G2 · targeted convergence](v01g2_targeted_convergence.md) | V01-G · Are targeted intervals converged? | Bounded temporal refinements | Targeted convergence evidence retained; not all trajectories certified by one check | H M03 |
| [V01-G3 · zero-start policy](v01g3_zero_initialized_policy.md) | V01-G2 · Which zero-start numerical policy? | One-day schemes at February gate | One-day Crank–Nicolson (ABA) provisional only; developed-state V02 subsequently failed | H |
| [V02 · fixed-layer baseline](v02_fixed_layer_baseline.md) | V01-G3 · Does one-day baseline pass developed checks? | Zero-start five-year intended trajectory | Failed original developed-state numerical gate; do not splice failed states into recovered run | X M03 |
| [V02-R · fixed-layer baseline](v02r_fixed_layer_baseline.md) | V02 · Can baseline pass unchanged guards? | Fresh zero-start reference/control with half-day Crank–Nicolson (ABA) | 60 intervals, 61 states (1979–84); numerical checks passed, not physical validation or a coeval Argo comparison | R |

## Observation operators

| Record and report | Parent / question | Intervention or diagnostic | Result and limit | Status |
|---|---|---|---|---|
| [O01 · Argo fixed-layer observations](o01_argo_fixed_layer_observations.md) | V02-R · What is the observed target? | Native-H physical-volume integration of mapped profiles | Original overlap operator and support retained; mapped profiles/thermodynamic conventions require qualification | R |
| [O01-T · Argo potential temperature](o01t_argo_potential_temperature.md) | O01 · Are temperature conventions compatible? | Reconstruct temperature and practical salinity; convert to potential temperature referenced to 0 dbar | 180 months, 2004–2018; 22,052 common footprints retained; source conventions conditional, mapped subfreezing estimate flagged | R |
| [O02 · statistical evaluation](o02_statistical_evaluation.md) | O01-T · Is V02-R statistically adequate? | 1979–84 model versus Argo A/B and six windows | Local variance of 0.031961 K² versus 0.181189 K² for noncoeval Argo A; overlapping windows are not confidence intervals | R |

## Forcing and process tests

| Record and report | Parent / question | Intervention or diagnostic | Result and limit | Status |
|---|---|---|---|---|
| [V03-A · atmospheric forcing characterization](v03a_atmospheric_forcing_characterization.md) | V02-R · What variability is represented? | Offline original forcing reconstruction audit | Pressure reconstruction and cross-source covariance diagnosed; conditional reconstruction is not atmosphere-only identification | L |
| [V03-B · expanded seasonal forcing](v03b_expanded_seasonal_forcing.md) | V03-A · Do 24-mode seasonal regressions improve forcing? | Seasonal expanded predictor fits versus original | Seasonal candidate rejected; extra complexity did not establish greater skill | X M02 related diagnostics |
| [V03-B2 · expanded annual forcing](v03b2_expanded_annual_forcing.md) | V03-B · Does Annual24 alter temperature? | Annual24 versus Annual12 with fresh controls | Local variance rose 39.67% in the 1979–84 comparison; amplitude still low, persistence and coherence excessive | R M02 related diagnostics |
| [V03-C · temperature variability budget](v03c_temperature_variability_budget.md) | V03-B2 · Where is variability lost? | Accepted full/control states and actual increments | Controls already too persistent/coherent; transport further reduces variance; combined circulation/exchange/boundary contrast, not separate ablations | L |
| [V03-D · zero diffusion](v03d_zero_diffusion.md) | V03-B2 · Is diffusion the main deficit? | Full and control runs at κ = 0 versus 1000 m²/s | Modest variance increase; deep deficit persists and boundary contrasts grow; limiting case, not fitted κ | S M02 |
| [V03-E · transport boundary diagnosis](v03e_transport_boundary_diagnosis.md) | V03-D · How much do boundaries and support matter? | Original interior and interface classifications | Boundary effects and unsupported fringe distinguished; no independent external reservoir validation | L |
| [V03-F · radiative forcing](v03f_radiative_forcing.md) | V03-B2 · Does reconstructed radiation help? | Radiative forcing sensitivity diagnostics | Rejected radiative representation retained as negative evidence; rejection does not show real radiation is unimportant | X |
| [V03-G · surface feedback](v03g_surface_feedback.md) | V03-A · Is SST feedback separable? | Lag estimator audit and conditional forcing overlap | Configured γ = 16.072239642825945 W m⁻² K⁻¹ reproduced to roundoff; mean local SST–layer correlation 0.5546; feedback need not transfer and spatial spread is not mean uncertainty | L |
| [V03-H · effective surface exchange](v03h_effective_surface_exchange.md) | V03-G · Can exchange closure be inferred? | Season/H-aware offline exchange comparisons | Conditional closure evidence, not prognostic validation; observed SST conditioning and predictor mismatch | L |

## Matched experiments and diagnoses

| Record and report | Parent / question | Intervention or diagnostic | Result and limit | Status |
|---|---|---|---|---|
| [V04-A · subsurface anomaly diagnosis](v04a_subsurface_anomaly_diagnosis.md) | O02 · Are incoming anomalies negligible? | Original base profiles and applied incoming transport | Nonzero mapped base anomalies on qualified support; incomplete support and transport weighting | H |
| [V04-B · prescribed subsurface](v04b_prescribed_subsurface.md) | V04-A · Does prescribed base anomaly matter? | B1 versus contemporary B0 and matched control | B1 raised area-weighted local variance by 24.58% across sampled extratropical footprints and 77.40% for H ≥ 150 m relative to B0. Argo-conditioned with fallback; worse persistence, not an independent hindcast | S |
| [V04-C · statistical subsurface memory](v04c_statistical_subsurface_memory.md) | V04-B · Can history-only closure replace observations? | Predefined held-out A/M/AM alternatives | M reduced incoming-tendency MSE by 13.78% but failed joint covariance and structure tests; history mapping and coupled predictors differ | X |
| [V04-D · unreconstructed atmospheric forcing](v04d_unreconstructed_atmospheric_forcing.md) | V04-B · Is PC reconstruction limiting? | D0/D1 raw atmosphere versus B0/B1 | Local variance: D0 0.066085 K², D1 0.073237 K². Deep D1 variance exceeded B1 by only 0.88%; reservoirs changed and feedback remains ambiguous | S |
| [V04-E · atmospheric representation](v04e_atmospheric_representation.md) | V04-D · Can joint representation retain relevant forcing? | Offline F72 versus pressure reconstruction | F72 candidate targets joint atmospheric tendency variability; forcing fit not temperature adequacy | H |
| [V04-F · F72 historical forcing](v04f_f72_historical_forcing.md) | V04-E · Does F72 improve actual temperatures? | F0 versus B0 and D0 with a fresh control | Local variance about 0.06072 K²; deep and structural deficits remain; not independent validation | S M02 |
| [V04-G · observed heat budget](v04g_observed_heat_budget.md) | V04-D · What observed budget is unexplained? | Mapped state operators on 179 midpoint intervals | Large intermediate/deep residual and mean-advection contribution; lifted gradients, temporal quadrature and shared observations | L |
| [V04-G2 · transport representativeness](v04g2_transport_representativeness.md) | V04-G · How faithful is residual mapping? | R + A algebra and perfect-model native versus lifted comparisons | Budget B residual RMS fell from 0.028933 to 0.015960 K/day on omitting evaluated advection; algebraic omission, not physical removal or an observed error bound | L |
| [V04-H · depth-dependent circulation](v04h_depth_dependent_circulation.md) | V04-G2 · Does relative shear alter surface-through-H? | Conditional Argo shear correction to CNES-CLS22 | Layer-minus-surface vector RMS of 5.165 mm/s; RMS speed ratio of 0.96751; shallow support of 48.28%; absolute reference unverified | I |
| [V04-H2 · coeval surface reference](v04h2_coeval_surface_reference.md) | V04-H · Does coeval DUACS reference matter? | Daily regional DUACS data to 180 monthly means on matched H and shear support | 5,479 unique dates; substantial velocity anomalies, not heat transport; shared MDT and processing/epoch differences | I M03 |
| [V04-I · anomalous geostrophic transport](v04i_anomalous_geostrophic_transport.md) | V04-H2 · Can observed geostrophic anomalies explain residual? | Offline variable-H paired source/observed residual contrasts | Large conditional sources worsen matched residual diagnosis; depth products and mapped gradients do not establish true heating | I |
| [V04-I2 · anomalous transport representativeness](v04i2_anomalous_transport_representativeness.md) | V04-I · Are large source scales numerical artifacts? | Native/footprint paired benchmarks and direct-gradient examples | Maximum reproduction error of 1.35 × 10⁻¹⁵ K/day; direct gradients retain large source scales; no full error bound or absolute 3D closure | I |
| [V04-J · complete flux replay](v04j_complete_flux_replay.md) | V04-D · Does complete realized flux repair adequacy? | J1 added realized radiation and set γ = 0 W m⁻² K⁻¹ with a fresh control | Variance of 0.258461 K² versus Argo variance of 0.181189 K²; variance-pattern r = 0.03622; native temperature anomalies of approximately −39 and +35 K. Joint change, no response to model T | X M02/M03 |
| [V04-J2 · damping sensitivity](v04j2_damping_sensitivity.md) | V04-B · How sensitive is the result to uniform damping? | γ = 8, 16.072239642825945 (B0) and 24 W m⁻² K⁻¹; identical Annual24 maps, matched controls | Local variances of 0.060058, 0.042920 and 0.033841 K², respectively. Low γ: deep variance only 15.80% of observed variance, worse persistence and pattern. High γ: greater spatial coherence | S M02 |

## History depth and independent comparisons

| Record and report | Parent / question | Intervention or diagnostic | Result and limit | Status |
|---|---|---|---|---|
| [V04-K · model adequacy](v04k_model_adequacy.md) | V04-B–J2 · Single winner? | Joint comparison | No multi-metric repair; reused A window | L |
| [V04-L · long historical reference](v04l_long_historical_reference.md) | V04-B · Cold start? | Develop both runs from 1979 | Small deep recovery; changes reservoir too | R M03 |
| [V04-M · fixed-layer depth audit](v04m_fixed_layer_depth_audit.md) | V04-L · H feasible? | Rebuild alternative offline | Linked test feasible; not physical validation | H |
| [V04-N · fixed-layer depth sensitivity](v04n_fixed_layer_depth_sensitivity.md) | V04-B · Interpolation? | Containing-cell H and dependencies | Deep gap wider; not seasonal H | S |
| [V04-O · vertical exchange adequacy](v04o_vertical_exchange_adequacy.md) | V04-N · Exchange realistic? | Inspect paired rates and donor | Net coarse exchange closes; physical magnitude unverified | I |
| [V04-O1 · Oleander eligibility](v04o1_oleander_eligibility.md) | V04-O · Independent profiles? | Frozen Oleander intersection | No target hits; no retargeting | X |
| [V04-P · ECCO feasibility](v04p_ecco_feasibility.md) | V04-O · Independent budget feasible? | ECCO pilot | Native closure feasible; model assisted | H |
| [V04-Q1 · ECCO experimental design](v04q1_ecco_experimental_design.md) | V04-P · Which hypothesis? | Freeze region, cuts and signs | Mixed alternative allowed; design only | H |
| [V04-Q2a · ECCO acquisition](v04q2a_ecco_acquisition.md) | V04-Q1 · Inputs complete? | Authenticate 363 objects | Inventory complete; not a result on physics | H |
| [V04-Q2b · ECCO reconstruction](v04q2b_ecco_reconstruction.md) | V04-Q2a · States recoverable? | Reconstruct three cuts | Native ledgers close; cut sensitive | H |
| [V04-Q3 · ECCO comparative diagnosis](v04q3_ecco_comparative_diagnosis.md) | V04-Q2b · Where is mismatch? | Match B0 and Argo | Mixed discrepancies; raw work qualified by A10 | L |

## Independent scientific audit

| Record and report | Parent / question | Intervention or diagnostic | Result and limit | Status |
|---|---|---|---|---|
| [A01 · historical result identity](a01_historical_result_identity.md) | V04-L · Case identity? | Compare arrays | Published cases match; not every rebuild | H |
| [A01b · case selection and cache correction](a01b_case_selection_cache_correction.md) | A01 · Fallback safe? | Fail closed and hash cache | Routing corrected; not retroactive | C |
| [A02 · dry-face connectivity](a02_dry_face_connectivity.md) | V04-Q3 · Dry leakage? | Audit connectivity | Three pathways; not heat flow through land | L |
| [A02b · MUSCL connectivity correction](a02b_muscl_connectivity_correction.md) | A02 · Prevent leakage? | Directional wet masks | Wall tests pass; prospective | C |
| [A02c · connectivity trajectory sensitivity](a02c_connectivity_trajectory_sensitivity.md) | A02b · Historical reach? | B0 paired replay | Small footprint effect; not all histories | S |
| [A03 · spatial and temporal variability](a03_spatial_temporal_variability.md) | V04-Q3 · Scale deficit? | Split local variance | Departures deficient; proxy clocks | L |
| [A04a · numerical attenuation](a04a_numerical_attenuation.md) | A03 · Spatial loss? | Synthetic wave translation without physical diffusion | Strong grid dependence at 320 km wavelength; not a historical deficit estimate | L |
| [A04b · historical numerical attenuation](a04b_historical_numerical_attenuation.md) | V04-B · Work in history? | Replay retained stages | Net removal; two dense months | L |
| [A04c · regional spatial refinement](a04c_regional_spatial_refinement.md) | A04b · Recover contrast? | Regional refinement | No material monthly gain; one interval | S |
| [A05 · atmospheric basis and truncation](a05_atmospheric_basis_and_truncation.md) | V04-E · Predictability? | Separate P72 and F72 | Pressure loss persists; not an oracle | L |
| [A05b · pressure regularization](a05b_pressure_regularization.md) | A05 · Regularize? | Blocked ridge comparison | Conditional trade-offs; no adoption | I |
| [A05c · constrained pressure regularization](a05c_constrained_pressure_regularization.md) | A05b · Recover contrasts? | Constrain scores | Increment too small; repeated folds | I |
| [A06 · observational uncertainty](a06_observational_uncertainty.md) | A03 · Mapping error? | Bound required error | Large discrepancy survives; no independent truth | L |
| [A07 · air–sea feedback](a07_air_sea_feedback.md) | V03-G · Causal damping? | Lag and epoch controls | Conditional only; prescribed SST | L |
| [A08 · transport sampling](a08_transport_sampling.md) | V04-I2 · Residual interpretable? | Scale and wave tests | Aliasing possible; not an observational error estimate | L |
| [A09 · donor work](a09_donor_work.md) | V04-O · Donor effect? | Fixed-rate work | Substantial sensitivity; shared profiles | L |
| [A10 · ECCO pairing](a10_ecco_pairing.md) | V04-Q3 · Invariant work? | Pair heat and volume | Rank reversal; no unique attribution | L |
| [A11 · finite record](a11_finite_record.md) | A10 · Inference robust? | Refit, enumerate and split | Intervals descriptive; few independent years | L |
| [A12 · low-frequency variability](a12_low_frequency.md) | V04-L · Is slow variability resolved? | Mean local spectral power versus power of the regional mean | Only two matched bins beyond seven years; model years do not extend observations | L |
| [A13 · audit register closure](a13_audit_register_closure.md) | A01–A12 · Audit complete? | Reconcile all twenty | Qualified closure; no physical promotion | L |
| [A14 · Integrated synthesis](a14_scientific_synthesis.md) | A13 | Specify model and tests | Outcome B; E01 originally recommended before E00 and E00b were inserted | R |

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
| [M06](m06_exact_duplicates.md) | E06 and owner review of M06a | Exact local duplicates only | 123,339 paths retired; 12,081 donors retained. No numerical-only retirement or transfer | M |
| [E00](e00_documentation_migration.md) | A14 | Archive and reorganize documentation | One current provenance; historical layouts retained | M |
| [E00b](e00b_documentation_corrections.md) | E00 | Verify scientific wording and proofread the index | Clarified the SST proxy, circulation sources, wavelength and spectral order; no model or result changes | M |

## Engineering qualification

| Stage | Predecessor | Scope | Decision | Status |
|---|---|---|---|---|
| [E01](engineering/README.md) | E00b | Independent engineering audit | Outcome C; 23 findings open at closure, no historical invalidation demonstrated | M |
| [E02a-1](engineering/e02a1_verification_hardening.md) | E01 | Register, CI recovery and verification hardening | Same-commit publication gate; see report and completion receipt | M |
| [E02a-2](engineering/e02a2_case_and_input_qualification.md) | E02a-1 | B/control admission, forcing, cache and clock checks | Outcome B; six scoped corrections, three partial; no integration | M |
| [E02a-3](engineering/e02a3_numerical_interface_safety.md) | E02a-2 | State, exchange and inflow guards | Outcome B; ENG-011–013 verified on bounded numerical routes | M |
| [E02a-4](engineering/e02a4_execution_and_restart.md) | E02a-3 | Portable monthly pair, output and journal restart | Outcome B; ENG-003/010 scoped verification, ENG-005 partial | M |
| [E02b](engineering/e02b_performance_baseline.md) | E02a-4 | Portable profile, scaling, authenticated isolated kernels and equivalence | Outcome B; ENG-008/014 measured, open; no global throughput claim | M |
| [E03a](engineering/e03a_case_and_input_architecture.md) | E02b | Paired admission, prepared science, source and schedule identity | Outcome B; ENG-005–009 partial, synthetic integration only | M |
| [E03b](engineering/e03b_shared_scientific_runner.md) | E03a | Shared headless runner, portable restart and real preflight | Outcome B; both backends exact against matched reference, quadratic prefix verification retained | M |
| [E03c](engineering/e03c_repository_restructuring.md) | E03b | Historical defaults, file identity, [command ownership](engineering/command_catalogue.md) | Outcome B; ENG-009 scoped verification, matched histories and preflight only | M |
| [E03d](engineering/e03d_representative_scale_qualification.md) | E03c | Two real months, both hemispheres and backends, matched refinement and v2 restart | Outcome B; exact same-build histories, representative costs, long-prefix limits | M |
| [E04a](engineering/e04a_history_verification.md) | E03d | Compact v3, incremental acceptance, delayed inactive detection; same bounded pair | Outcome B; linear receipt visits, admission costs remain | M |
| [E04b](engineering/e04b_execution_identity_efficiency.md) | E04a | Execution-scoped identity, static inputs and matched real trials | Outcome B; ENG-008 verified for new headless runs, full boundary checks retained | M |
| [E04c](engineering/e04c_monitoring_and_diagnostics.md) | E04b | Stage-local face reuse, fixed monitor support and exclusive timing | Outcome A; ENG-014 verified, full monitoring retained | M |
| [E04d](engineering/e04d_advection_optimisation.md) | E04c | Native face loop, compiled cell bins and calibrated matched trials | Outcome A; same-backend exact, 1.53× combined in repeat block | M |
| [E04e](engineering/e04e_thermal_optimisation.md) | E04d | Native thermal faces and projection, solver screening | Outcome B; exact same-backend qualification, unchanged CG | M |
| [E04f](engineering/e04f_integrated_qualification.md) | E03d / E04e | Direct equivalence, annual full-precision baseline and July restart | Outcome A; 48 primary transactions, 1.52× direct native wall speedup | M |
| [E04g-1](engineering/e04g1_numerical_fidelity.md) | E04f | Offline numerical fidelity and Pareto calibration | Exact restart; February contrast NRMSE 0.0575% at endpoint; no production change | M |
| [E04g-2](engineering/e04g2_diagnostic_overhead.md) | E04f / E04g-1 | Exact diagnostic reuse and cadence | Native year 1.071× full; 1.160× with reduced detail, exact states | M |
| [E04g-3](engineering/e04g3_implicit_solver.md) | E04f / E04g-1–2 | Full-reporting implicit solver frontier | Reused LU and inexact corrections evaluated; no scientific default change | M |
| [E04g-4a](engineering/e04g4a_memory.md) | E04f / E04g-1–3 | Packed native transport and full reporting | Four years and February restart exact; memory and timing trade-offs measured | M |
| [E04g-4b](engineering/e04g4b_precision.md) | E04f / E04g-1–4a | Mixed precision and residual refinement | Seven annual policies; retain float64, report experimental guard failures | M |
| [E04g-4c](engineering/e04g4c_simd.md) | E04f / E04g-1–4b | Compiler, vector lanes and arithmetic | Nine annual runs; strict paired faces outperform broad fast math. No promotion | M |
| [E04g-4d](engineering/e04g4d_full_precision.md) | Reconstructed E04f / E04g-1–4c | Full-precision transport × solver | 21 annual runs; Stream + Direct LU64 1.452× common integration vs E04f. Computational precision closed at float64 | M |
| [E04g-5a](engineering/e04g5a_timestep.md) | E04f, N and V evidence, E04g-4d | Calendar cost, stability and clock sensitivity | Two-month coupled and fixed-control screens; isolated transport only above 0.25. No adoption | M |
| [E04g-5b](engineering/e04g5b_cfl.md) | E04g-5a, V02, E04f | Coupled clocks, transport and stiff-mode tests | Daily fails developed Gulf Stream; half-day 0.50 experimental only | M |
| [E04g-5c](engineering/e04g5c_splitting.md) | N02, V02, E04g-5b | Recover daily frontal accuracy? | Two thermal solves recover gates; 12 h/.50 preferred, 18 h retired | M |
| [E04g-5d](engineering/e04g5d_decade.md) | E04f, E04g-5b/c | Does acceleration preserve decade statistics? | D50 recommended, Q6 shared states exact, daily winter p99 failure repeats | M |
| [E04g-6a](engineering/e04g6a_services.md) | E04f, E04g-5d | What does reporting cost? | Identical sampled D50 states; scientific 1.91× and interactive 2.28× integration | M |
| [E04g-6b](engineering/e04g6b_lightweight.md) | E04g-6a, E04g-5d | How much does an inexact solve save? | SX1-12 saves 22.7% annual integration; daily frontal errors persist. Stress testing only | M |
| [E04g-6c](engineering/e04g6c_closure.md) | E04g-4d, 5d, 6a/b | Can maintained services recover qualified behaviour? | Adopt annual D/C LU64-12/.50; preserve historical CG64. E04 closed | M |
| [E05](engineering/e05_storage.md) | E04g-1, 5d, 6a–c; E01 | How small can observation products be? | Qualified exact, routine and visual collections; exact relocated restart. ENG-021–023 resolved within scope | M |
| [E06](engineering/e06_closure.md) | E01–E05 | Can the maintained pair support continuous historical research? | 574 selectable months; five-year reference parity, leap restart and independent heating checks. Engineering closed within scope; ENG-024 to V04-R | M |

## Deferred work

**D** · U01 and subsequent stages in the [current sequence](../PROJECT_STATE.md#roadmap)
are not started. Older next-action paragraphs, including earlier S06 and V06
labels, are not authorizations.
