# V04-I — regional anomalous geostrophic heat-transport diagnosis

**Completed offline after explicit upward-sign clarification,11December2026. No integration, acquisition, production source/circulation replacement, parameter fit, Git publication or V05.**

## Scientific decision

Anomalous geostrophic transport is **large enough to matter in this diagnostic**, spatially concentrated along the Gulf Stream/extension and high observed-variance-deficit cells. Its layer-gradient vector product is0.13951K/day RMS and its paired observed-state difference0.16503K/day on299 matched budget footprints. Deep-H values remain substantial. These magnitudes alone do not establish a correct missing model source.

**Do not recommend a historical integration yet.** The consistent footprint reference residual RMS0.11727K/day becomes0.19818K/day with the paired anomalous term; local residual variance increases185.59%. Three-month aggregation also worsens it. First-order footprint reconstruction, exchange switches, unresolved depth covariance and observation mapping remain material limitations. This is negative evidence against treating the present diagnosed field as a validated additive source, not proof anomalous ocean transport is physically unimportant.

**Exactly one next action:** a bounded regional native-versus-footprint paired snapshot benchmark using existing2008–2013 B0/D0 temperature states and the existing DUACS surface transport anomalies, testing background-gradient and face-reconstruction representativeness before any historical integration. Known native temperatures provide an operator control, not new independent observations; smoother model gradients still cannot bound observed-gradient errors. Do not execute it automatically.

## Context, preservation and explicit sign clarification

Read repository guidance, current state/cumulative provenance, updated Czaja notes/canonical notation, V04-A/D/F/G/G2/H/H2. Retain original CNES/E3 mean circulation, annual24, original rho/cp/gamma/kappa and single geographically varying fixed late-winter layer. G2/H/H2 completion receipts/seals and exact document predecessors verified; the previously sealed legacy chain is reused rather than rerunning preservation work or ocean/hydrographic calculations unnecessarily. Supplied DUACS daily archive and processed monthly/H shear products are used by reference, not duplicated or downloaded again.

Initial supplied conservative formula had a negative upward-inflow sign, inconsistent with required constant-state preservation. The original failed counterexample, pending-gate report/config/document snapshots and preflight status remain immutable. The user explicitly confirmed **positive** upward inflow, stating that the minus sign was erroneous and this restores intended existing physics. Explicit confirmation governs the repeated minus-marked display in that message; no further clarification was needed. Authoritative equations:

```text
D = sum(F_out); B_up=max(D,0); B_down=max(-D,0)
V*tendency = -sum(F_out*T_face) + B_up*T_base - B_down*T_cell
           = -sum(F_out*(T_face-T_cell)) + B_up*(T_base-T_cell)
```

A uniform face/cell/base temperature therefore gives zero for arbitrary divergence. The erroneous minus sign would give−2B_upT (−120K m³/s for D=3m³/s,T=20°C). The failed example is illustrative, not a physical parameter or ocean experiment. Sign correction and user reasoning are recorded in [clarification](../runs/scientific_analysis/v04i_anomalous_geostrophic_transport/upward_sign_clarification.json). No governing physics, numerical tolerance or acceptance criterion changed.

## Data, support and background gradients

Domain30–50N,80–40W,January2004–December2018. Start with H2’s404 matched cells and180 monthly velocity fields. Primary surface and relative-shear anomalies use local2004–2018 calendar climatologies; conditional layer anomaly is their sum, not an independence assumption. Corresponding volume-transport anomalies are H_eff times transport-equivalent velocity, preserving original native-H-before-area aggregation from H2. Full-record-mean layer departures retain the seasonal cycle as one sensitivity. Full monthly3D shear was not retained: no exact depth-resolved anomalous heat product is claimed.

Time-independent background is the temporal mean of existing authoritative O01-T **absolute potential-temperature** monthly fields. These were reconstructed absolute T/SP before nonlinear conversion and native-H integration; we do not average raw anomaly profiles or rerun GSW. The original in-situ ITS90/PSS78 interpretation, flagged mapped observations, GSW/source-domain qualifications and shared-input dependence remain. V04-A base_area climatologies averaged over calendar months supply physical absolute mean base temperature, and base_area_anomaly supplies observed base anomalies; zero anomaly is never zero absolute base temperature.

Strict central spherical1° gradients use original R=6371000m and neighbouring finite absolute layer fields; no unknown gradient is zero-filled. All404 horizontal cells have finite layer/proxy/effective-H sensitivity gradients. Additional corrected H full-wet geometry, known original surface-ocean paths and four complete velocity faces retain304 paired cells; full G/subsurface/diffusion reference-budget support retains299. Their area is74.0539% of H2 matched area. Intermediate177cells,66.3670% original H2 intermediate area; deep122cells,89.5483% H2 deep area. The single original shallow cell has no matched paired budget support: no shallow population inference.

Shared-face widths require full original rectangular wet footprints; unknown boundaries do not become impermeable walls. Boundary-ring cells may supply known tracer/transport values to interior faces, but their incomplete divergence is not an accepted output. Canonical physical exchange fields are masked to304 complete-face cells. Subsurface bathymetric connectivity is not independently established by the original surface-ocean path screen. Pair support counts precede the extra299-cell reference-budget intersection.

Primary product and predefined sensitivities:

```text
f_layer = -u_layer_prime · grad(Theta_mean) * 86400       [K/day]
f_surface = -u_surface_prime · same grad(Theta_mean) * 86400
f_SST_proxy = -u_surface_prime · original model SST proxy gradient * 86400
```

Original SST gradient components are taken from the established native Ekman/background cache and volume-weighted with original A_jH_j before footprint aggregation; this is a common-resolution proxy sensitivity, not exact native covariance of anomaly velocity with gradients. No gradient, velocity or source amplitude is fitted.

A gradient of variable-H layer mean is **not** the vertically averaged gradient on common depth/pressure surfaces. For an ideal single column:

```text
grad(Theta) = (1/H)*integral_0^H grad(theta) dz + (theta_base-Theta)*grad(H)/H
```

One predefined gradient sensitivity subtracts the latter term using effective H and available physical layer/base means. This is an approximate footprint/native-H-mixture correction, not proof of the exact common-depth gradient. It does not evaluate−H⁻¹∫u′(z)·grad(theta_bar(z))dz: full monthly3D shear and consistent depth-resolved covariance remain unavailable. Primary/surface/proxy/corrected-gradient contrasts use identical support.

## Conservative paired transport and source separation

Reference mean transport is the original CNES-based H-weighted geostrophic transport plus identical already-depth-integrated mean Ekman transport, aggregated with original geometry. No DUACS mean anchor or H mean-shear correction silently changes that reference. Only primary anomalous **geostrophic** layer transport H*u′ is added. Existing anomalous Ekman heating remains a separate unchanged atmospheric source, not duplicated as anomalous velocity transport.

Neighbouring centred transports are averaged onto one shared east/north face and multiplied by actual spherical face length; each internal flux enters two cells with opposite signs. Original A,V=A*H remain. All contrasts use the same first-order **upwind donor** face tracer. This is a conservative1° footprint diagnostic, not E3’s native/coarse MUSCL operator or a production candidate. It can introduce substantial numerical mixing at sharp fronts. No unknown horizontal inflow tracer history is substituted.

A: evaluate P(M_ref+M′,Theta_bar,Tbase_bar)−P(M_ref,Theta_bar,Tbase_bar), holding physical background layer/base temperatures fixed. B: repeat with Theta_bar+Theta′ and Tbase_bar+Tbase′ using the observed calendar anomalies. These latter states are physically referenced background-plus-anomaly states, not full seasonal absolute temperatures. Interaction is actual B−A, not an assumption that all processes superpose linearly.

Each contrast retains (i) conservative horizontal flux contribution, (ii) D*T_cell divergence correction, (iii) upward relaxation B_up*(T_base−T_cell). Their sum gives gradient-form advection plus upward relaxation and agrees with the conservative equation. Opposing horizontal/divergence terms can be individually much larger than their sum; adding their variances independently would be wrong. Donor direction and B_up/B_down switches are evaluated from the **total reference-plus-anomaly transport**, not max(D′,0). Up/down signs change in41.93896% of paired-core month-cells. Actual state-interaction and switch effects are retained; they are not silently linearized.

Background/state total uncentred monthly signed area means are−0.029731/−0.030437K/day; RMS local temporal means0.046901/0.049943K/day. Thus zero-mean transport anomalies do not give zero-mean nonlinear paired products. Twelve calendar means and signed full means are saved before removal. Removing local product calendar climatologies supplies consistent anomaly tendencies; it is not fitted residual forcing. Maximum remaining calendar means are6.66e−17/1.11e−16K/day. Aligned interval means can remain small nonzero values because durations and endpoints are unequal.

## Magnitudes and signed covariance on matched support

All tables below use299 common cells and179 actual midpoint intervals unless a depth/regime subset is named. Weights are original physical areas and actual interval durations. Heat-flux equivalence is Q=rho*cp*H*f/86400 W/m² (rho1025,c_p3990), an equivalent fixed-layer source, not a measured air–sea flux. These are **interval** RMS values, different from unfiltered180-month source RMS used in spectra/mean-separation products.

| Term | Signed mean K/day | RMS K/day | Equivalent RMS W/m² |
|---|---:|---:|---:|
| geo_layer_vector | 4.00913e-06 | 0.139512 | 772.802 |
| geo_surface_layer_gradient | 3.15708e-06 | 0.140068 | 776.054 |
| geo_shear_vector | 8.52049e-07 | 0.003217 | 19.251 |
| geo_surface_SST_proxy | 1.42642e-05 | 0.140342 | 741.961 |
| geo_variable_H_gradient_sensitivity | 1.39548e-05 | 0.160388 | 908.932 |
| geo_seasonal_inclusive | 8.34693e-06 | 0.142801 | 790.207 |
| paired_background_total | -6.00088e-06 | 0.138056 | 776.065 |
| paired_state_total | -2.13923e-05 | 0.165029 | 951.530 |
| paired_state_interaction | -1.53915e-05 | 0.094830 | 575.807 |
| paired_state_horizontal | 9.48791e-05 | 0.962321 | 6174.850 |
| paired_state_divergence | -0.000111712 | 0.938170 | 6031.202 |
| paired_state_exchange | -4.55901e-06 | 0.046718 | 294.442 |
| raw_turbulent | -0.000617406 | 0.006144 | 32.948 |
| raw_ekman | 2.22972e-05 | 0.003908 | 17.822 |
| annual_turbulent | -1.18086e-05 | 0.003923 | 22.324 |
| annual_ekman | 0.000102331 | 0.003063 | 14.186 |
| G_gamma | -2.53249e-06 | 0.002145 | 11.174 |
| G_advection | -2.11232e-05 | 0.087018 | 476.614 |
| G_exchange | -6.71055e-06 | 0.011425 | 65.243 |
| G_incoming | -1.04402e-06 | 0.013367 | 74.273 |
| observed_tendency | 2.90837e-05 | 0.033396 | 207.837 |

Original G advection/exchange/incoming above are retained comparison components, not added a second time to the new paired reference. Existing raw/annual atmospheric anomaly-reference qualifications remain: the new source is2004–2018 calendar-centred while raw forcing retains original1979–2026 climates. No atmospheric source is silently refitted/recentred to improve the result.

| Group | Paired-budget cells | Vector RMS K/day | Paired background RMS | Paired observed-state RMS |
|---|---:|---:|---:|---:|
| Region | 299 | 0.139512 | 0.138056 | 0.165029 |
| H_50_150 | 177 | 0.167702 | 0.164946 | 0.193847 |
| H_ge150 | 122 | 0.083311 | 0.085310 | 0.110817 |
| Gulf_Stream | 85 | 0.145332 | 0.141006 | 0.179666 |
| Extension | 142 | 0.153768 | 0.150233 | 0.177267 |
| gradient_below_median | 170 | 0.036811 | 0.047382 | 0.067592 |
| gradient_above_median | 129 | 0.211657 | 0.206359 | 0.242788 |
| current_quartile_1 | 64 | 0.036037 | 0.040533 | 0.052148 |
| current_quartile_2 | 69 | 0.062480 | 0.067172 | 0.082923 |
| current_quartile_3 | 80 | 0.110789 | 0.120145 | 0.138272 |
| current_quartile_4 | 86 | 0.232770 | 0.223275 | 0.268365 |

No comparison implies these large conditional values are validated actual heating. Deep heating is smaller in K/day than intermediate here but remains substantial, with large equivalent W/m² through H. Vector shear contribution is0.003217K/day RMS versus surface-only0.140068; its signed surface/shear covariance is−8.29547e−5(K/day)². Surface variance0.01961874, shear variance1.03496e−5 and combined0.01946318 satisfy exact signed reassembly. Shear modestly reduces primary vector variance, not an independent extra variance fraction.

Maps place strong gradients/heating along the Gulf Stream and extension, not uniformly throughout the region. Original CNES-speed area quartiles and unweighted median gradient-magnitude regimes were defined independently of residual outcomes. Exact retained original O02 North Atlantic distance/direction pairs are intersected with these cells; new sources and all atmospheric/damping/advection/exchange/incoming/temperature comparisons retain directional spatial correlations, local/regional persistence and nominal-monthly spectra. Unsupported bins are not assigned a measured correlation.

Primary vector local lag1/lag12 correlations0.60316/−0.06228; paired state0.56719/−0.05603, regional paired state0.68589/−0.05113. These are sample lag covariances normalized by full-record squared deviations, not fitted decorrelation times. Regional means show strong spatial cancellation: primary vector regional variance1.53498e−5(K/day)² versus local variance0.0194632. Full component local/regional variance, mean, RMS and spectral arrays are authoritative machine products, not inferred from plots.

Signed covariance of paired-state source with raw turbulent is9.4390e−7, raw Ekman−1.32326e−5, annual turbulent−1.36393e−5, annual Ekman−1.49890e−5, original mean advection−0.00190815, exchange+0.00014115 and incoming−0.00016788 (K/day)². It is not independent of existing sources. Covariance with observed temperature is**−0.0137507K²/day**, versus primary vector+0.00109647K²/day: the observed-state paired interaction is not demonstrated reinforcement of warm/cold anomalies. Shared Argo inputs mean neither sign is independent physical validation.

### Concentration in existing model variance deficits

Use immutable original F O02 variance maps (February2008–January2013,60states); deficits are Argo_A minus B0/F0/D0 local variance, without rerunning trajectories. Full15-year source-variance versus B0 deficit area-weighted correlations are0.74424 vector,0.72708 paired background,0.74289 paired state. Restricting source months to the matching60 calendar labels gives0.70001/0.67247/0.68955. Existing month-end model states and monthly Argo estimates remain different observations; this is a geographical association, not a skill/cause test.

Upper-half B0-deficit cells contain97.48% of area-weighted vector-source variance,95.84% paired-background and95.36% paired-state variance. F0/D0 associations are similar and retained separately. The split uses the unweighted median deficit among matched cells, not a tuned region. Large gradients/velocities and observed variance can co-locate mechanically; concentration does not prove that adding the source will correct deficits or independently validate its amplitude. G2’s smoother model fields cannot bound mapping error for much stronger observed gradients.

## Actual G alignment and operator-consistent residual comparison

Use G’s179 actual monthly-midpoint gaps and exact duration weights, with identical intersected cells/dates. New monthly products use the original duration-weighted adjacent-month rule. The footprint reference and augmentation use identical product quadrature. G’s existing state-operator terms used trapezoidal snapshots; these remain unchanged as comparison products. Monthly DUACS averages times mapped monthly temperature products omit unresolved submonthly covariance; no exact instantaneous interpolation or finite-interval native ocean budget is claimed.

First compare against original G B residual: new paired-state covariance+0.00158529(K/day)² is appreciable but far smaller than source variance needed for reduction. Products labelled G_residual_minus_* are explicitly **scale-only algebraic comparisons**, not a consistent replacement of G’s E3/MUSCL operator. Original G residual is never silently relabelled the augmented reference.

Construct the internally matched footprint budget using observed tendency minus unchanged raw turbulent, raw anomalous Ekman, original G gamma/diffusion and the new footprint **reference** paired anomaly operator with observed physical-base anomalies. This replaces original G advection+exchange+incoming together, not one term independently. Then hold all other terms/geometry fixed and subtract the calendar-centred **actual paired transport difference B**. Algebraically R_aug=R_ref−f_new. Both use the same reference CNES transport and available base fields; no fitted source amplitude.

| Group | Original G B RMS | Footprint reference RMS | Augmented RMS | Reference local variance | Augmented local variance | Cov(R_ref,f_new) |
|---|---:|---:|---:|---:|---:|---:|
| Region | 0.098082 | 0.117275 | 0.198181 | 0.01375140 | 0.03927282 | 0.00085621 |
| H_50_150 | 0.114466 | 0.137383 | 0.230907 | 0.01887092 | 0.05331351 | 0.00156637 |
| H_ge150 | 0.067709 | 0.079680 | 0.137735 | 0.00634864 | 0.01897015 | -0.00017069 |
| Gulf_Stream | 0.123275 | 0.151514 | 0.230003 | 0.02295143 | 0.05289653 | 0.00116716 |
| Extension | 0.095645 | 0.112282 | 0.206529 | 0.01260663 | 0.04265182 | 0.00068850 |

For the region, source variance0.02723383(K/day)² and signed covariance0.00085621 give:

```text
Var(R_aug) = Var(R_ref) + Var(f_new) - 2 Cov(R_ref,f_new)
          = 0.01375140 + 0.02723383 - 2*0.00085621
          = 0.03927282 (K/day)^2
```

Maximum grouped variance-identity error2.78e−17. All five named groups worsen; deep signed covariance is negative,−0.00017069(K/day)². This is actual diagnosed negative evidence, not an acceptance failure requiring tuning. Do not scale source/velocity/gradients to make the covariance favourable.

Three-month sensitivity sums the existing nonoverlapping three constituent midpoint intervals with actual durations, not a newly fitted smoother. Regional vector/source RMS0.11024/0.12872K/day; footprint residual RMS0.08698→0.15077K/day, so worsening persists. Effective-H gradient sensitivity increases primary vector RMS0.13951→0.16039K/day, three-month0.11024→0.12617; it does not remove the excessive scale. Surface-SST proxy and seasonal-inclusive sensitivities are separately retained (0.14034/0.14280K/day on primary matched intervals). On the original G residual, explicitly scale-only subtraction gives RMS0.15181K/day for the primary vector and0.16804 for the effective-H sensitivity; these are not operator-consistent closures. Their signed covariance and variance identities are retained in gradient_residual_sensitivity.json. These controls do not establish a complete uncertainty bound.

## Frequency overlap and slab-response scale

Unwindowed, demeaned rFFT uses nominal12monthly samples/year, with exact one-sided Parseval weights, separate from actual-day finite-interval budget weights. Source monthly spectra and component-wide179-interval spectra are distinguished; the latter use nominal monthly frequency only as a scale diagnostic. Removing calendar climatologies creates exact annual harmonics/notches in the180-month spectra, not physically measured absence of energy at those frequencies. No spectral peak is tuned or used to generate stochastic forcing.

Primary vector monthly variance bands: longer-than7yr0.00155566,1–7yr0.00640029,subannual0.02196878(K/day)²; paired state0.00196777/0.00882942/0.03434928. The15-year record provides only about two longest-band Fourier bins, not robust interdecadal statistics. Monthly-to-interannual power overlaps the original fixed-layer response; it does not demonstrate a useful dynamical model response.

Use established slab_gain with original H,gamma16.072239642825945 and optionally existing applied V04-A obduction rates, not the new anomalous face exchange. No coupled equation or ocean trajectory is integrated. Standalone spectral response variances are239.68/90.44K² for primary vector (gamma-only/+existing obduction),322.88/127.12K² paired state. Their unrealistically large local temperature scales are **not forecasts**, and show why an unmodified additive-source experiment is not yet defensible. Local slab filtering omits redistribution/advection/state-dependent feedback and is not the coupled ocean.

Signed filtered annual24 covariance is retained: primary vector−0.33102/−0.15928K² and paired state−0.57160/−0.25676K². Combined filtered variances are calculated from complex summed responses, not independent source-variance addition; signed reinforcement with atmospheric forcing is not presumed. Diagnostic variance gains cannot be interpreted as model gains.

## Acceptance, limitations and exactly one next action

Demonstrated: large conditional intermediate/deep heating, front/deficit concentration, modest shear correction, material state interaction/exchange switching, exact conservation/temperature/variance accounting and an **increased**, not reduced, matched residual. Not demonstrated: exact−H⁻¹∫u′grad(theta_bar)dz, observed absolute3D currents, a closed residual, an observational uncertainty bound or an accepted production source.

No additional physical parameter, layer, stochastic generator, current scaling, mean-circulation investigation or global acquisition is introduced. Existing physical/numerical settings and annual24 remain. No automatic integration recommendation: face reconstruction and variable-H/depth-gradient representativeness must be controlled first. Minimum information for a true3D product would include monthly depth-resolved velocity/reference and matching depth-resolved mean-temperature gradients/covariance and vertical-exchange constraints; retained layer integrals alone cannot provide it. This is a limitation, not authorization for new data.

**One next action remains the bounded native-versus-footprint paired snapshot benchmark described in the decision.** Use already saved regional model states/DUACS surface anomalies and strict matched wet geometry to isolate operator/mapping error; no new trajectory or acquisition. It would test diagnostic fidelity, not validate observed transport. Do not execute it here.

## Verification, provenance and products

Eleven focused tests cover vector-product units/sign, constant-temperature preservation for positive/negative/zero divergence, variable volumes, shared-face conservation, gradient/conservative identity, variable-H correction, exchange-direction switching, calendar centring, true midpoint/three-month alignment, unknown tracer support and signed covariance reassembly. Full software suite589 tests passes, retaining the existing Starlette/httpx warning. Full Ruff lint/format covers362 files. Original failed-sign acceptance probe is retained alongside the explicit clarification and passed physical identities; no tolerance was relaxed.

Resource estimate180–900s,1.5GB memory,150MB compact products, at most three figure families. Main numerical phase5.828s; supplemental analyses/rendering/tests/hashing are outside that timer. Exact final storage in completion receipt. Daily DUACS, raw hydrography and existing trajectories are referenced, not copied/recomputed. Three figure families are visually inspected; the first rendering’s near-zero vector mean panel was replaced with the physically relevant uncentred paired-background mean, preserving the original rendering as review evidence. Spectral annual notches and unsupported-mask display warnings are not hidden numerical data changes.

Canonical statistics are `statistics_with_explicit_units.json`: original generic estimator keys in the nested heat-flux block carried K/day suffixes although values were already W/m²; the canonical companion corrects labels only, with original hashes retained. Observed-temperature entries similarly carry K/K² rather than generic tendency suffixes; the intermediate labelled version is preserved. Canonical physical D/B/S_u/lambda is `physical_exchange_support.nc`, masked to paired_core304. Partial-divergence scratch buffers outside core in the original tendency dataset are **not physical known divergence or zero boundary flow**. No accepted-support values/masks or results changed. Explicit dimensional/support accounting records the original data/statistics hashes; these are schema qualifications, not relaxed acceptance.

Final verification checks G2/H/H2 seals/receipts, immutable sign-preflight and parent inventories, scientific input fingerprints, exact historical document versions/current hashes, own seal and read-only globetest. Only fixed exact predecessor versions can explain maintained-document changes; scientific mismatches remain failures. No commit/push/publication. Required state and cumulative provenance record the correction, results, negative evidence and rationale.

- [Configuration](../configs/v04i_anomalous_geostrophic_transport.toml), [thin CLI](../experiments/diagnose_v04i_transport.py), [reusable calculations](../src/ssta_model/anomalous_geostrophic_transport.py).
- [Results](../runs/scientific_analysis/v04i_anomalous_geostrophic_transport/): authoritative tendencies, gradients, masks, true interval weights, shared faces, canonical physical exchange, dimensional statistics, uncentred means/climates, signed covariances, original-pair structure, deficit association, spectra/response, numerical/software/physical and preservation receipts.
- [Figure1](../runs/scientific_analysis/v04i_anomalous_geostrophic_transport/figures/figure_1_currents_gradients_heating.png): currents, gradients and heating; [Figure2](../runs/scientific_analysis/v04i_anomalous_geostrophic_transport/figures/figure_2_regimes_and_structure.png): depth/regime and time/frequency structure; [Figure3](../runs/scientific_analysis/v04i_anomalous_geostrophic_transport/figures/figure_3_exchange_and_residuals.png): interaction, switches and matched residuals. PNG/PDF;98th-percentile display clipping only, statistics untrimmed. Grey/absent points are unsupported, not zero.

**V04-I complete; stop. No ocean integration, new acquisition, circulation replacement, fitted forcing, Git publication or V05.**
