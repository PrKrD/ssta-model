# V04-J — complete historical surface heat-flux replay

**Scientific execution and accounting complete12December2026. J1 is rejected as a reference-quality or prognostic forcing configuration. Publication of J and completed unpublished G2/H/H2/I/I2 is explicitly authorized and required; exact final commit/push outcome is recorded in the ignored completion receipt.**

## Decision and one next action

Complete prescribed surface flux plus no **additional explicit** gamma greatly increases temperature variance, but **does not substantially improve the multi-metric response**. Global local variance overshoots, shallow/intermediate variance is excessive, deep variance remains deficient, signed drift and regional coherence grow, persistence/EOF concentration worsen, and geographical variance agreement collapses. Interior amplitude can be close to Argo while structure/persistence remain wrong. More variance is not an unqualified improvement.

Retain annual24 as the experimental atmospheric reference, V02-R as accepted numerical/physical reference, and original CNES/E3 mean circulation/fixed-H architecture. Do not promote J1 to a stochastic or independently predictive reference; do not infer that gamma should be removed from a prognostic formulation. Accept I2’s anomalous-geostrophic deferral and close that branch without another benchmark, attenuation or acquisition.

**Exactly one next action:** prepare a consolidated, dissertation-ready multi-metric adequacy/uncertainty synthesis of the completed reference and sensitivities before deciding on V05 or further physical integrations. Do not start it automatically; no further parameter-tuning experiment is proposed here.

## Context and controlled definition

Read repository guidance/current state/cumulative provenance, updated Czaja notation, V03-F/G/H, V04-B/D/F/G and I/I2. Completed unpublished G2/H/H2/I/I2 evidence and exact predecessors verified. Original scientific products/configurations and source implementations remain unchanged. V03-F’s rejected pressure-based radiation extension is not retroactively accepted: J uses **realized raw** radiation, not that failed predictive reconstruction.

Exactly one new full trajectory **J1** and one fresh matching transport-free **control**,1February2008 zero initialization through1February2013.60 real-calendar intervals (February2008–January2013),61 retained endpoints each, both hemispheres. Eight bounded early/developed quarter-day windows are numerical checks, not factorial/full alternate trajectories. No B0/B1/F0/D0/D1 or prior control is rerun.

Closest comparison D1 supplies exact raw unreconstructed turbulent flux and fixed-background-gradient anomalous Ekman heating, prescribed B1/D1 incoming anomalies, original mean CNES/E3 advection, mass-balanced paired exchange, H/A/V/support/rho1025/cp3990/kappa1000 and artificial boundaries. Exactly two linked thermal changes:

1. Add raw net downward shortwave and longwave anomalies from the existing verified V03-F ERA5 source.
2. Disable the **additional explicit gamma term** for J1 and its fresh control only.

```text
Qnet_prime = Qlatent_prime + Qsensible_prime + Qshortwave_prime + Qlongwave_prime
surface tendency = Qnet_prime/(rho*cp*H)
V*dTdt = -sum(Fout*Tface) + Bup*Tbase - Bdown*Tcell
D=sum(Fout); Bup=max(D,0); Bdown=max(-D,0)
```

Physical surface feedback is not absent. Prescribed realized ERA5 exchange already contains dependence on historical SST, but **does not respond to J1’s evolving temperature**. A mismatch between modeled fixed-layer temperature and historical SST can therefore produce large drift. This is diagnostic replay of observed thermal boundary conditions, not independent predictive/stochastic atmospheric forcing or a mathematical upper bound on attainable variability. J1−D1 cannot uniquely identify omitted-damping versus added-radiation effects: both change together, and state/boundary history also respond.

The experiment-local ReplayRunner constructs a new gamma0 implicit operator through the accepted factory; original kernel/default files and global gamma16.072239642825945 remain unchanged. Original CN/ABA half-day method, CFL0.25, CG rtol1e−14 and all physical/numerical tolerances are preserved. No clipping, imposed heat-content correction or temperature projection is added; original shared-polar thermal DOF/accounting remains.

## Sources, physical scaling and pre-integration evidence

Exact D1 north/south monthly turbulent/Ekman cubes and exact V04-B model_grid_subsurface_source.nc match their original seals byte-for-byte. The latter retains original observed-profile coverage, local-base allocation approximation and missing-anomaly **zero incoming-anomaly fallback**. It is not observed zero outside coverage; no incoming-transport renormalization occurs. Absolute base water is not assigned0°C. No new acquisition.

Radiation source is the original verified `globetest/backend/data/2378ba0bac1d7c7c0b8ba0d0eb0a1b0b.nc`, read-only and fingerprint-matched to V03-F. Variables avg_snswrf/avg_snlwrf, W m⁻², original downward-positive net signs (longwave anomaly may have either sign). All574 source months January1979–October2026 and the60 replay months are verified. Preserve original calendar climates and signed finite-window means; no five-year recentering or drift suppression.

Monthly raw radiation minus the original full-calendar climate is aggregated with native physical active area and the original native-to-model mapping, then divided by model area to supply W/m². Original fixed-layer volume/cap scaling converts flux once through rho*cp*H. Active source values are complete; inactive zero-area divisions yield missing inactive values, not physical active zeros. Native/coarse radiation integrals are checked at original tolerances; actual integrated source audits verify physical scaling and shared polar accounting. Zero source fields yield exactly zero tendency.

The control is generated afresh with **J thermal forcing and diffusion, no horizontal transport or paired exchange**. It is not D1’s reservoir. Its float64 monthly endpoints supply the original physical-time boundary interpolation for J1. Source identities and original masks/calendar conventions are retained.

Pre-integration comparison on original O02 common physical area (actual month-day statistical weights):

| Group | D1 atmospheric RMS K/day | J1 atmospheric RMS | Added radiation RMS | Omitted damping on D1 endpoints RMS |
|---|---:|---:|---:|---:|
| Global | 0.006650 | 0.007430 | 0.001918 | 0.001450 |
| H_lt50 | 0.014054 | 0.015477 | 0.003764 | 0.004407 |
| H_50_150 | 0.007034 | 0.007895 | 0.002086 | 0.001451 |
| H_ge150 | 0.003559 | 0.003876 | 0.000811 | 0.000392 |
| North Atlantic | 0.008711 | 0.009400 | 0.001726 | 0.001817 |
| North Pacific | 0.008071 | 0.009071 | 0.002305 | 0.001826 |
| South Atlantic | 0.005320 | 0.005906 | 0.001516 | 0.000917 |
| Southern Indian Ocean | 0.006365 | 0.007159 | 0.001706 | 0.001322 |

Here atmosphere includes the unchanged anomalous Ekman heating. Complete **net surface** flux itself is turbulent+SW+LW, with Ekman separately identifiable. Signed local/regional variances, full signed source covariance matrices and equivalent fixed-layer W/m² are retained. The exact variance identity for D1 atmospheric+added radiation includes signed covariance; sources are not independent. Omitted explicit damping is evaluated offline on **existing D1 endpoints**, not an isolated coupled causal effect or J1’s actual missing feedback. Actual D1 damping energy is separately retained in the heat-budget comparison.

## Numerical and physical acceptance

All eight original early/developed half-versus-quarter-day checks passed. Reference quarter-day states never replace production half-day states. Limits unchanged: RMS0.005K,p990.01K,maximum0.05K.

| Case | Max RMS K | Max p99 K | Max absolute K |
|---|---:|---:|---:|
| control_north_1 | 0.00001428 | 0.00006654 | 0.00011504 |
| J1_north_1 | 0.00051595 | 0.00220503 | 0.00408519 |
| control_south_1 | 0.00000105 | 0.00000487 | 0.00002013 |
| J1_south_1 | 0.00020526 | 0.00072351 | 0.00730380 |
| control_north_13 | 0.00000476 | 0.00002544 | 0.00014144 |
| J1_north_13 | 0.00121379 | 0.00640640 | 0.00722097 |
| control_south_13 | 0.00000114 | 0.00000448 | 0.00003267 |
| J1_south_13 | 0.00038509 | 0.00157001 | 0.01446160 |

All240 hemisphere-month/trajectory cases have independent actual source-energy and cellwise increment audits. Maximum monthly update closure1.24345e−14K, below unchanged3e−13K. Maximum source-energy relative error5.50967e−16, below1e−12. Actual explicit surface-damping increments/budgets are exactly zero in J1/control. Actual integrated process fields, physical heat-content change, polar redistribution, shared-face and artificial-boundary import/export remain recorded without imposing conservation after the fact.

Execution is numerically/accounting accepted, **not physically/statistically accepted as a reference**. Excessive drift and anomalies below are genuine negative results and are not clipped, re-centred or rescued. No new post-hoc amplitude or support threshold hides them.

## Original O02 temperature response

Reuse original physical-volume observation operator, Argo A and common22,052footprint support/statistical definitions. “Global” means the original modeled extratropical domain, not planetary ocean heat uptake. Exclude initialization only; compare60 actual model month-end states to mapped monthly Argo estimates (different temporal measurements), using original calendar-removal, first-year-exclusion and interior sensitivities. Principal-basin original pair definitions and observed EOF templates remain unchanged. Model endpoints are not relabelled monthly means.

| Record | Global local variance K² | Shallow H<50 | Intermediate50–150 | Deep≥150 | Local lag1 | Regional-mean variance K² | EOF1 fraction | Variance-pattern corr |
|---|---:|---:|---:|---:|---:|---:|---:|---:|
| Argo_A | 0.181189 | 0.179761 | 0.188979 | 0.159940 | 0.5759 | 0.001026 | 0.1042 | 1.0000 |
| B0 | 0.042920 | 0.090870 | 0.048689 | 0.021705 | 0.7935 | 0.000598 | 0.2835 | 0.2429 |
| B1 | 0.053469 | 0.094763 | 0.057234 | 0.038506 | 0.8104 | 0.000620 | 0.2551 | 0.5153 |
| F0 | 0.060720 | 0.161136 | 0.069639 | 0.024982 | 0.7635 | 0.000865 | 0.2222 | 0.2517 |
| D0 | 0.066085 | 0.183764 | 0.075781 | 0.026282 | 0.7398 | 0.000831 | 0.2038 | 0.2651 |
| D1 | 0.073237 | 0.186340 | 0.081150 | 0.038846 | 0.7473 | 0.000945 | 0.1935 | 0.4438 |
| J1 | 0.258461 | 1.425873 | 0.283583 | 0.058936 | 0.8419 | 0.023409 | 0.4727 | 0.0362 |
| J_control | 0.465624 | 2.089011 | 0.530527 | 0.105804 | 0.9133 | 0.100057 | 0.6744 | 0.1417 |

J1 global local variance increases**252.91%** over D1, but overshoots Argo by about42.65%. Shallow variance is about7.93times observed; intermediate about1.50times. Deep variance rises51.72% over D1 but is only36.85% of observed. Greater aggregate variability is not the correct depth distribution.

Principal basins/fronts show the same need for multiple metrics:

| Group | Argo variance | D1 variance | J1 variance | Argo/D1/J1 local lag1 |
|---|---:|---:|---:|---|
| North Atlantic | 0.249427 | 0.106676 | 0.396262 | 0.5900 / 0.7698 / 0.8831 |
| North Pacific | 0.244066 | 0.118976 | 0.370716 | 0.6212 / 0.7531 / 0.8547 |
| South Atlantic | 0.206617 | 0.049717 | 0.128599 | 0.5562 / 0.7201 / 0.8044 |
| Southern Indian Ocean | 0.201085 | 0.060861 | 0.197989 | 0.5050 / 0.7396 / 0.8228 |
| Gulf_Stream | 0.508228 | 0.255840 | 0.564534 | 0.3494 / 0.7368 / 0.8324 |
| Extension | 0.912264 | 0.234560 | 0.377634 | 0.4809 / 0.7223 / 0.7792 |
| Kuroshio | 0.617673 | 0.100090 | 0.227170 | 0.4358 / 0.6428 / 0.7445 |
| Agulhas | 0.424188 | 0.076125 | 0.175769 | 0.4114 / 0.6405 / 0.7535 |

Gulf Stream/Indian amplitudes can become close to observed while persistence remains far too high. Frontal boxes are predefined geographical diagnostics, not tuned boundaries; their masks/metrics are retained. Across other fronts/deep regimes deficits remain. No prior comparison model or control was reintegrated.

### Drift, distributions, extremes and native texture

| Record | Signed common-support mean K | p01 K | p99 K | Common minimum K | Common maximum K |
|---|---:|---:|---:|---:|---:|
| Argo_A | -0.035325 | -1.232550 | 1.210458 | -7.318174 | 7.758365 |
| D1 | -0.096411 | -0.932919 | 0.682873 | -3.172794 | 3.058494 |
| J1 | -0.350057 | -3.162223 | 1.081877 | -8.160278 | 23.184087 |
| J_control | -0.566777 | -4.193292 | 1.595387 | -10.773928 | 26.815727 |

Native J1 extremes reach **−39.08287/+35.22271K anomalies**, both January2013, at68.625N77.625E(H18.215m) and47.625N70.375W(H13.802m). Both are in the **original unsupported active transport fringe**, where diffusion/thermal forcing remain but E3 advection/exchange is absent. The fresh control has essentially identical native extremes. These are scientifically excessive anomalies, not observations or absolute water temperatures; no field is clipped and no new primary mask discards them. Full native/footprint distributions, histogram out-of-range mass and locations are retained.

The undamped realized-flux replay exposes severe drift in those original shallow/fringe thermal DOFs. It is not a robust physical climate. Interior sensitivity below is predeclared, not an after-the-fact replacement of original support. Relative native texture remains overly smooth even as absolute roughness grows: normalized centred-neighbour contrast J1/D1=0.09672/0.12272; mean2×2checker RMS0.014810/0.005663K. Do not mistake increased fine-scale amplitude for correct geographical texture.

### Persistence, coherence and EOF correspondence

Global local lag1 grows0.74731→0.84193 versus Argo0.57593; regional-mean variance0.00094485→0.0234091K² versus observed0.00102579. Thus regional coherence/low-frequency drift are excessive. Original distance/direction correlations (all/zonal/meridional, primary/interior/boundary) are retained; the North Atlantic distance curves remain far too coherent, not a new selected pair sample.

EOF1 absolute energy/fraction: Argo0.018887K²/0.10424,D1 0.014170/0.19348,J1 0.122172/0.47269. More energy is concentrated in an overly dominant mode. Original saved **2008–2018** observed-basis projection (132months, distinct from five-year Argo self-EOFs) captures five-mode absolute variance0.012017K² D1→0.045072J1, but captured fractions0.16409→0.17438 and five-mode subspace mean-squared cosine**0.21664→0.19694** do not establish better pattern correspondence. Absolute projected energy alone is misleading when total variance and drift inflate.

### Predefined robustness

| Treatment | Argo local variance K² | D1 | J1 |
|---|---:|---:|---:|
| calendar_removed | 0.163598 | 0.066484 | 0.245193 |
| first_year_excluded | 0.181744 | 0.074873 | 0.212552 |
| first_year_excluded_calendar_removed | 0.157698 | 0.065768 | 0.196707 |
| interior | 0.189648 | 0.067963 | 0.188362 |

Calendar-removal/first-year exclusion do not make persistence/coherence adequate. On the original fully-supported≥100km interior, amplitude is nearly exact (J1/Argo variance ratio0.99322), but pattern correlation is only**0.15681** versus D1**0.51050**, and interior regional lag1≈0.9922 versus observed≈0.8222. Thus the negative multi-metric result is not solely a few shallow/fringe outliers. All primary native fields and original common support remain unmodified.

## Actual signed heat budgets and finite response

Radiation/turbulent direct source increments are linearly identifiable within the actually applied constant monthly source. Their sum matches actual net-surface increments; separate native-area source energies are independently checked against actual solver ledgers. Surface-component endpoint-midpoint half-square allocations sum to the original framework’s combined source allocation to8.88e−16K² (zero reference),3.89e−16(temporal-mean reference). They are not independent variance gains or unresolved within-month production.

Global signed direct surface energies, identical for J1 and fresh control: turbulent−9.90020e22J,shortwave−2.01317e21,longwave−2.98365e21,net−1.03999e23. Anomalous Ekman+2.02516e22J is unchanged from D1; prescribed incoming−8.19868e21J also unchanged. Actual additional explicit damping J=0; D1’s realized damping budget was+5.35728e22J (it warmed negative anomalies). This budget difference is not an isolated temperature-response attribution.

J1 signed heat-content change−3.95306e22J versus D1−8.95872e21 and fresh control−8.37472e22. J1 paired sink contribution+9.58212e22,horizontal advective flux−7.13222e22,divergence correction+2.79163e22J; global diffusion is roundoff-scale, not a projected global conservation constraint. Full actual source/sink/quadrature/heat ledgers and the existing finite-interval quadratic allocation framework are retained, including explicit numerical residuals and split A/B quadrature differences. No artificial heat-content adjustment is imposed.

Artificial-boundary import/export are signed anomaly-heat quantities: J1−2.36625e23/−1.65302e23J versus D1−4.18016e22/−3.35353e22. Negative values are not absolute unsigned water-energy transports. Fresh-control linear physical-time interpolation independently predicts actual incoming energy with maximum relative error3.61435e−16. Therefore changed imposed thermal exchange changes the reservoir itself; J1−D1 is not a fixed-boundary contrast. Outgoing model heat and state also respond. Control comparisons and incoming-energy differences distinguish this pathway diagnostically, without an unauthorized boundary-only factorial integration.

Exact finite response on original common support:

```text
Var(J1)=Var(D1)+Var(J1-D1)+2Cov(D1,J1-D1)
       =0.073236615+0.143034687+0.042189532
       =0.258460834 K^2
```

Signed J1−D1 mean−0.253646K,RMS difference0.667094K,regional difference variance0.0204518K². Signed covariance is retained for depth/basins/fronts and control differences; no linear superposition of separate radiation/feedback temperature responses is asserted. Background source, evolving state, incoming-boundary control and process allocation all change together.

## Interpretation, limitations and next boundary

Historical thermal boundary forcing and additional explicit feedback treatment materially affect response amplitude and drift, but complete prescribed realized exchange is **not a cure** for the deficient spatial/temporal structure. Deep-H variance remains far below observed; shallow/intermediate and regional variability can overshoot badly. Remaining deficiencies are consistent with some combination of fixed-layer thermal-memory/closure inadequacy, unresolved ocean processes, artificial-boundary/support limitations and forcing/observation uncertainty; this single linked contrast cannot identify unique causes.

The result neither validates the existing gamma magnitude nor supports removing it from a prognostic atmospheric model. Realized ERA5 net exchange belongs to a historical ocean state; it does not supply feedback to the simulated state. Incoming Argo anomalies are also observation-conditioned with coverage/fallback qualifications, and Argo validation shares H/mapping/temperature assumptions. J1 is neither independent predictive validation nor a mathematical upper bound on achievable variability. Five years does not establish interdecadal statistics.

**No J1 reference promotion, gamma estimation, amplitude/temperature clipping, source recentering, parameter rescue or anomalous geostrophic forcing.** Keep annual24/V02-R/CNES-E3, close the I2 branch and this bounded complete-flux replay question. The one next action is the adequacy/uncertainty synthesis stated above; it is not started. No V05.

## Verification, retained products and publication

Production1769.535s (29.49min), including setup, bounded checks, output and audits; source prep/analysis/hashing/publication excluded. Estimate1800–3600s production,90–300s sources,2.5GB peak,4GB incremental storage. Exact final storage in completion receipt. No measured memory claim is invented. All full-precision states, actual monthly increments/energies, controls and bounded references are retained. Only source/response postprocessing recovered from a missing constant import; no model interval or response-statistics trajectory was rerun. Phase source archives preserve actual frozen production and subsequent analysis versions.

597full tests (including595predecessor tests) and focused source tests pass; original Starlette/httpx warning retained. Full Ruff lint/format369files. Exact inherited package/source/config/dataset/snapshot checks and final preservation precede publication; maintained-document changes use only exact archived/Git predecessors. Globetest remains read-only. Scientifically adverse drift/performance is reported, not confused with numerical/accounting-gate failure or rescued to obtain approval.

User explicitly authorizes publication of completed G2/H/H2/I/I2 plus J to **PrKrD/ssta-model**, existing upstream branch, with explicit-path staging, no datasets/runs/receipts/caches/credentials/unrelated changes and no forcepush/rewrite/reset/stash. Historical reports/receipts saying “unpublished/no publication” describe their original execution dates and remain unchanged; this dated authorization/publication accounting supersedes that status later, not their findings. Final exact commit SHA(s), branch, sanitized remote, remote confirmation, working-tree status and success/blocker are in the ignored completion receipt. Publication is part of task completion, not an optional recommendation.

- [Configuration](../configs/v04j_complete_flux_replay.toml), [driver](../experiments/run_v04j_complete_flux.py), [replay implementation](../src/ssta_model/complete_flux_replay.py), [response calculations](../src/ssta_model/analysis/complete_flux_response.py).
- [Results](../runs/scientific_analysis/v04j_complete_flux_replay/):61endpoints/60intervals eachJ1/control,8bounded checks, independent month audits, source comparisons/covariance and separate energies, physical/quadratic ledgers, boundary-transmission proof, all metrics/sensitivities, exact inputs/phase sources/document versions, final verification and completion/publication receipt.
- [Figure1](../runs/scientific_analysis/v04j_complete_flux_replay/figures/figure_1_flux_and_heat_budgets.png):sources/budgets; [Figure2](../runs/scientific_analysis/v04j_complete_flux_replay/figures/figure_2_variance_and_depth.png):variance/depth (full-range log display, no clipping); [Figure3](../runs/scientific_analysis/v04j_complete_flux_replay/figures/figure_3_persistence_and_EOF.png):persistence, coherence,EOFs. Three inspected families,PNG/PDF; original renderings retained.

**Scientific execution complete; complete the authorized verified publication and stop.**
