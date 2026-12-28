> **Current authority, 29 December 2026: [A14](docs/a14_scientific_synthesis.md), Outcome B.** E01 next, not started. Earlier status banners are historical.

> **Current authority: A13, 29 December 2026.** Outcome B; A14 next, not begun. See [closure](docs/a13_audit_register_closure.md) and the dated roadmap below. Earlier “latest” labels are historical.

> **Latest: V04-O offline analysis (26 December 2026).** Fixed-volume pairing passes; absolute rates remain observationally unidentified and the zero incoming anomaly matters thermally. See the [V04-O report](docs/v04o_vertical_exchange_adequacy.md).

> **V04-N completed (26 December 2026).** The controlled containing-cell H pair passed all numerical gates but widened the original deep variance deficit. The bilinear production representation remains unchanged. See the [V04-N report](docs/v04n_fixed_layer_depth_sensitivity.md).

> **V04-L completed (12 December 2026):** the original historical pair, all 1,916 accepted cases/24 refinements, offline assessment and 629-test final software suite are complete. Initialization history closes only 0.852% of the original deep-H variance gap; principal adequacy deficiencies persist. No reference promotion or V05. Publication outcome is bound to the local completion receipt and verified upstream commit.

> **Historical M02 maintenance update (superseded by completed V04-L below;12December2026):** eligible cleanup completed; V04-L storage gate now passes, but its scientific work is incomplete and remains unstarted/unpublished. See the M02 retirement report and retained local receipt.

# Project state and scientific handover

**Updated:**12December2026. **V04-K synthesis base:**
`5fccd41ef4fe818d3d5474c56682f2ad428cd145` (published through V04-J2).
No new ocean trajectory was run for K. Exact K publication and verification
outcome is in its local completion receipt; older execution bases remain in
original reports and immutable archives.
This is the maintained entry point for current scientific decisions. Detailed
reports, original acceptance gates, execution archives and integrity manifests
remain authoritative evidence; this summary does not replace or rewrite them.
**Historical position (12December2026,V04-L resource preflight; superseded by completion below):** K accepted; one unchanged-
physics long-history reference/control is authorized but NOT started. Storage
gate failed:22.43GBfree versus23.57GBrequired including explicit10GBsystem
headroom. Need safe capacity before restart infrastructure/production acceptance.
No deletions, relocations, altered physics or new integrations. K/J2 findings and
original references remain retained; Lpreflight work is uncommitted.
[Storage preflight and safe resume plan](docs/v04l_long_historical_reference.md).

## 1. Research objective and scope

Recorded master's project title: **Hybrid Statistical–Dynamical Modelling of
Global Sea Surface Temperature Anomalies** ([project provenance](docs/model_data_and_process_provenance.md)).
The current physical target is more precise than that historical title: the
anomaly of temperature averaged over a fixed late-winter ocean layer, not SST.

The objective is to understand how atmospheric variability, thermal inertia,
mean ocean circulation and interior exchange generate upper-ocean temperature
variability, ultimately on decadal/interdecadal timescales. A low-dimensional
statistical atmospheric representation drives a simplified dynamical ocean:
less complexity than a coupled general-circulation model, with interpretable
physical budgets and the eventual prospect of long stochastic realizations.
Historical experiments first test physical/statistical adequacy. Five-year ocean
trajectories and 15-year Argo records do **not** establish interdecadal skill.

The [updated Czaja notes](runs/notation_standardisation/notes.txt), dated
25 November 2026, motivate this fixed-layer framework. [Canonical notation](docs/notation.md)
records the inspected PDF identity, dimensional corrections and code mappings.
The source PDF is not tracked; retained text/rendered pages are local evidence.
The [original PDF](data/raw/notes/MLheat-subduction-updated.pdf) now resides in the
permitted raw-data tree after the specifically authorized 6 December relocation;
its original SHA-256 and all bytes are unchanged. [Relocation accounting](docs/model_data_and_process_provenance.md#27-authorized-notes-relocation-and-v04-f-publication-completion-6-december-2026)
preserves the prior path and verification evidence.

**Explicit user decisions:** one prognostic fixed-layer temperature; geographically
varying but time-independent late-winter H; no independent prognostic SST or
second ocean temperature, seasonal-H model or vertical turbulence model.
Salinity modelling is optional and not implemented as a prognostic state.
Tropical/equatorial extension is deferred. Avoid arbitrary tuning and unnecessary
empirical complexity. Prioritize physical understanding, temperature variance and
spatial structure before stochastic generation. Preserve all earlier evidence.

## 2. Governing equations: theory versus implemented model

With H>0, z=0 at the surface and z=−H at the base, potential-temperature target θ,

\[
\Theta=H^{-1}\int_{-H}^{0}\theta\,dz,\qquad
\Theta'=\Theta-\overline\Theta.
\]

This defines the conceptual anomaly, not an additional simulated mean state.
Operational source/observational calendar references differ and are specified below.
The retained model's continuum-form tendencies are

\[
\partial_t\Theta'=
\frac{F'_{\rm turb}+Q'_{\rm Ek}-\gamma\Theta'}{\rho_oc_oH}
-\overline{\mathbf v}\cdot\nabla_h\Theta'
+\frac1H\nabla_h\cdot(\kappa H\nabla_h\Theta')
+\lambda(\Theta'_b-\Theta'),\qquad
\overline{\mathbf v}=\mathbf v_{\rm geo}+\overline{\mathbf V}_{\rm Ek}/H,
\]
\[
Q'_{\rm Ek}=-\rho_oc_o\mathbf V'_{\rm Ek}\cdot\nabla_h\overline\Theta.
\]

| Term | Meaning and units |
|---|---|
| Θ′, Θ′b | Layer and incoming subsurface anomalies, K; positive warm. Θ′b=0 is **not** water at 0°C. |
| F′turb | Prescribed raw latent+sensible heat-flux reconstruction, downward-positive W m⁻²; contains SST-related feedback. |
| Q′Ek | Anomalous wind-driven transport of the fixed mean-temperature gradient, W m⁻²; not an air–sea heat flux. |
| −γΘ′ | Effective surface damping, W m⁻²; an SST-derived coefficient applied approximately to the fixed-layer anomaly. |
| Mean advection | Transports existing anomalies; velocity m s⁻¹, Ekman depth-integrated transport m² s⁻¹. Not local damping. |
| Diffusion | Conservative geographically varying-H operator, κ in m² s⁻¹; not simply κ∇²Θ′. |
| Applied exchange | λ≥0 in s⁻¹ on supported incoming transport; present self-contained reference has Θ′b=0. |

Every RHS tendency is K s⁻¹; multiply by 86400 for K/day. Heat rate is
ρₒcₒ times volume-temperature rate (W); integrated physical heat ledgers are J.
Quadratic anomaly diagnostics are K², **not heat content**.

In Czaja's theory, Sᵤ is downward-positive subduction (m s⁻¹), negative for
obduction; wEk is upward-positive. Sᵤ=−∇h·(H vgeo+V̄Ek), and exchange is
(Sᵤ/H)(Θ′−Θ′b). Subduction has Θ′b=Θ′: local departure adds no separate
relaxation in gradient form. Obduction can import a distinct subsurface anomaly.
The broad theoretical atmospheric F′ includes radiative/Ekman effects; our
narrower F′turb does not. Radiation and variable-Ekman anomaly advection are OFF.
The background gradient uses an equal-12-month ERA5 **surface** climatology
proxy, not an observed mean fixed-layer temperature. No anomalous geostrophic
heat-transport source is currently represented.

**Actual paired finite-volume approximation:** outward face flux Fᵢf is m³ s⁻¹,
Dᵢ=Σf Fᵢf, volume 𝒱ᵢ=AᵢHᵢ, Bup=max(Dᵢ,0), Bdown=max(−Dᵢ,0),
Sᵤ,paired=−Dᵢ/Aᵢ and λᵢ=Bup/𝒱ᵢ. Thus outward divergence requires upward
replacement. At one instantaneous state the implemented advection/exchange obeys

\[
-\sum_fF_{if}(\Theta'_f-\Theta'_i)+B_{up,i}(\Theta'_b-\Theta'_i)
=-\sum_fF_{if}\Theta'_f+B_{up,i}\Theta'_b-B_{down,i}\Theta'_i.
\]

Divide by 𝒱ᵢ for K s⁻¹. Subduction departure is already included: adding a
second local sink would double-count it. Positive parts are taken **after coarse
aggregation**; unresolved gross upward/downward exchange can cancel. This is
face-consistent coarse **net** exchange, not the native theoretical Sᵤ field or
observed ventilation. Unsupported transport remains unknown, although the applied
operator there omits advection/exchange; active temperature cells still evolve.
Split stages use their actual tracer/quadrature and separate ledgers, so the
instantaneous identity does not imply exact cancellation between split stages.
See [V01-F](docs/v01f_circulation_consistency.md), [V01](docs/v01_transport_verification.md)
and [notation](docs/notation.md). Notes Eq.8 needs heat-capacity scaling;
Eq.17's effective velocity needs division by H; neither printed omission is adopted.

## 3. Configuration and reference hierarchy

| Quantity | Retained scientific configuration |
|---|---|
| Constants | ρₒ=1025 kg m⁻³; cₒ=3990 J kg⁻¹ K⁻¹; γ=16.072239642825945 W m⁻² K⁻¹; κ=1000 m² s⁻¹. |
| H | Maximum valid monthly de Boyer Montégut 2023 climatology; density threshold 0.03 kg m⁻³ from 10 m. ERA5-targeted mask-aware bilinear native mapping; fixed in time. |
| Domain/geometry | Native inputs 0.25°; nominal 0.5° computational grid, 141×720 per hemisphere, original ≥20°/≤−20° native-centre selection and coastline. Coarse latitude centres ±20.125°…±89.625°, plus shared ±90° caps; 129,365 active cells. |
| Circulation | Supplied CNES-CLS22 mean geostrophic u/v + original 1979–2025 mean ERA5 Ekman transport; E3 complete-known-face support, 92.630156% of active area. Surface currents approximate fixed-layer transport. |
| Atmospheric reference | Annual24: 24 standardized MSLP PCs per hemisphere, year-round intercept-free turbulent/stress slopes; no amplitude tuning, seasonal switching or generated PCs. |
| Vertical exchange | Paired face-derived λ, Θ′b=0 in the self-contained reference. Argo-prescribed incoming anomalies are a separately qualified diagnostic source. |
| Boundaries | Periodic longitude, represented impermeable land and no-flux inactive diffusion edges; artificial open transport faces use their own matched-control external tracer. Shared polar thermal constraint remains. |
| Matched control | Same forcing, damping and diffusion; no mean advection or paired exchange. Its float64 endpoints supply physical-time interpolation of artificial inflow; not interchangeable with unsupported prognostic cells. |
| Integrator | Opt-in half-day Crank–Nicolson/A–B–A Strang: A is MUSCL–MC/SSP-RK2 advection, B implicit sources/damping/diffusion/exchange; harmonic face H. Real calendar months, shortened coupling to fit month exactly. |
| Numerical policy | Maximum 0.5 day; advective CFL≤0.25; CG rtol=1e−14. Bounded early/developed checks against 0.25 day; RMS≤0.005 K, area-weighted p99≤0.01 K, local max≤0.05 K, per declared scope/date. |
| Physical guards | Original absolute solver residual 1e−6 W m⁻² and relative 1e−10; split/advection relative heat limits 1e−10; monthly integrated limit 1e−8. Cellwise closure/polar diagnostics retained; see original acceptance records. |
| Initialization/calendar | V02-R/V03-B2: exactly zero on 1 Feb 1979, 60 monthly intervals through Jan 1984, 61 endpoints ending 1 Feb 1984. B0/B1/D0/D1: analogous zero start 1 Feb 2008 through 1 Feb 2013. |
| References of anomalies | Atmospheric 1979–Oct2026 calendar climatologies; mean Ekman/background SST 1979–2025 conventions. Argo layer/base anomalies use Jan2004–Dec2018 local calendar means. No experiment-period forcing recentering. |

| Name | Authority and present status |
|---|---|
| V02-R | **Original accepted numerical/physical experimental reference**, original annual12 pressure forcing; [config](configs/v02r_fixed_layer_baseline.toml), [report](docs/v02r_fixed_layer_baseline.md). Acceptance is numerical, not observational validation. |
| Annual24 | **Current opt-in experimental atmospheric reference**, established by V03-B2; [config](configs/v03b2_expanded_annual_forcing.toml). Does not replace V02-R or application defaults. |
| F72 | **V04-F tested; not promoted:** 72 joint modes/hemisphere (144 total), historical observed-heating projections. Useful amplitude recovery, but worse observed EOF correspondence, shallow regional excess and unresolved deep-H variability. Retain as diagnostic alternative, not a default or independent atmospheric source. [F72 source](configs/v04e_atmospheric_representation.toml), [controlled response](docs/v04f_f72_historical_forcing.md). |
| Prescribed Argo source | V04-B B1 / V04-D D1 diagnostic sensitivity, not a self-contained production ocean-memory closure. [Definition](configs/v04b_prescribed_subsurface.toml). |
| Frozen baseline / N03 | Original ERA5-initialized Maximenko baseline and its CN/ABA refinement remain protected separate references. Earlier three-day numerical recommendations concern that configuration, not today's CNES/E3 policy. |

## 4. Principal datasets and authoritative products

Paths below are existing local sources/products; large files are ignored and
availability elsewhere is not guaranteed. Follow preparation reports/manifests,
not a fresh download, substitute dataset or automatic regeneration.

| Dataset / coverage / resolution | Role, current paths and qualifications |
|---|---|
| ERA5 MSLP `msl`, Jan1979–Oct2026 predictor record, 0.25° original grid | [V03-B inputs](configs/v03b_expanded_seasonal_forcing.toml) identify `../globetest/backend/data/2374cdda86a09cf96f159388ce2d78e1.nc`; separate hemispheric EOFs/standardized PCs. Wider raw history is not the production training window. |
| ERA5 latent/sensible heat flux and stresses, Jan1979–Oct2026, 574 monthly means, 0.25° | [Raw source](../globetest/backend/data/3fa99ca792816ec2a9b65bf822235b4a.nc): `avg_slhtf`, `avg_ishf` W m⁻² downward-positive; `avg_iews`, `avg_inss` N m⁻². Reuse original monthly climatologies and wet-gradient Ekman transform; mean rates, not accumulations. [V04-D preparation](docs/v04d_unreconstructed_atmospheric_forcing.md). |
| Mean wind stress, Jan1979–Dec2025, 564 equal-month samples | Original mean Ekman circulation; [prepared circulation](data/processed/mean_circulation_era5_1979_2025.nc), [provenance](docs/mean_circulation_preparation.md). Different averaging period from atmospheric regressions. |
| ERA5 SST `sst`, Jan1940–Oct2026 raw, 0.25° | [Raw SST](data/raw/78c42a1ddf5ba77c929fd589ff5d3c61.nc), [processed anomalies](data/processed/north_era5_ssta.nc) and southern counterpart: Jan1979–Oct2026 against 1979–2025 calendar climatology. Surface proxy, legacy initialization/comparison/background, not measured fixed-layer Θ. [Preparation](docs/era5_comparison.md). |
| ERA5 land–sea fraction, original 0.25° mask | [Processed mask](data/processed/era5_ocean_mask.nc), ocean `lsm<0.5`; original active support/January1979 validity intersection retained even for later zero-initialized runs. Full classified-cell areas, not fractional coastal weights; no evolving coastline. |
| de Boyer Montégut 2023 monthly MLD climatology, 1° | [Raw H source](data/raw/mld_dr003_ref10m_v2023.nc); [selected north H](data/processed/north_surface_h_era5_bilinear.nc), southern counterpart. 2023 is the release, not an observation year; underlying observation-year span is not independently verified here. Maximum of 12 maps and mapping do not add observational resolution. [H preparation](docs/h_era5_candidate.md). |
| CNES-CLS22 MDT/supplied geostrophic u/v, 1993–2012 mean, 0.125° | [Raw CNES](data/raw/mdt_cnes_cls22_global.nc), [derived support](data/processed/cnes_cls22_candidate/). Source label 2003 is representative, not instantaneous; no Mediterranean/Black Sea coverage. `err_u/v` units say m, not m/s: unresolved metadata, not valid velocity error bars. [V01-E](docs/v01e_modern_circulation.md). |
| Legacy Maximenko/Niiler MDT, nominal 1992–2002, 0.5° | Earlier baseline circulation, cm→m and geostrophic differentiation; actual source path and sparse epoch qualification in [mean-circulation report](docs/mean_circulation_preparation.md). Preserve; not the CNES/E3 candidate. |
| Surface feedback diagnostic, Jan1979–Oct2026, 0.25° SST/sea-ice/flux inputs | ERA5 `sst`/`siconc` and turbulent mean rates; original SST-leading lag-covariance turbulent diagnostic supplies reliable positive extratropical area-mean γ; [V03-G audit](docs/v03g_surface_feedback.md). SST feedback is not automatically fixed-layer feedback or independent of raw turbulent regressions. |
| RG2019 Argo T/SP, Jan2004–Dec2018, 180 monthly 1° maps, 58 levels 2.5–1975 dbar | [Raw temperature](data/raw/RG_ArgoClim_Temperature_2019.nc), [salinity](data/raw/RG_ArgoClim_Salinity_2019.nc). O01-T reconstructs mean+anomaly under qualified in-situ/PSS78 interpretation, GSW converts to potential temperature at 0 dbar **before** native-H integration. Provider convention remains uncertified; mapped sub-freezing estimate remains flagged. [O01-T](docs/o01t_argo_potential_temperature.md). |
| Fixed-layer observational reference | [O01-T product](data/processed/argo_fixed_layer/potential_temperature/argo_fixed_layer_potential_temperature.nc), [O01 operator/overlap](runs/scientific_analysis/o01_argo_fixed_layer_observations/). Native-H physical-volume integration then aggregation; 22,052 common 1° footprints. No interpolation of Argo to finer model cells. O02 A=Feb2008–Jan2013, B=Feb2013–Jan2018. |
| Atmospheric basis products | Original annual12 [processed inputs](data/processed/); annual24 [V03-B bases](runs/scientific_analysis/v03b_expanded_seasonal_forcing/) and [V03-B2 coefficients](runs/scientific_analysis/v03b2_expanded_annual_forcing/coefficients/); exact hemispheric paths in its config, including north `verified_offline` versus south `verified_analysis`. [F72 basis/coordinates](runs/scientific_analysis/v04e_atmospheric_representation/) are separate. |
| Subsurface anomaly product | [V04-A](runs/scientific_analysis/v04a_subsurface_anomaly_diagnosis/) interpolates potential temperature at **native H before mapping**, valid adjacent vertical brackets, no deep extrapolation. [Applied B1 source](runs/scientific_analysis/v04b_prescribed_subsurface/model_grid_subsurface_source.nc) has only 60 months; original incoming-transport coverage 87.192711%, explicit zero-anomaly uncovered fallback with full relaxation sink. Not exact observed gross inflow. |

The feedback audit records provisional ERA5T labels in Sep–Oct2026 and an ERA5
SST input transition near Sep2007 without homogenization; preserve these source
qualifications rather than assuming a stationary certified record.

O01-T loses no original support; anomaly conversion RMS=0.0002516 K and mean
local variance change=−0.09382%. This small sensitivity does not certify absolute
source conventions. Physical area weights, volume weights and incoming-transport
weights have different roles; do not exchange them or hide missing support.

## 5. Completed experiment register

Execution success is separate from accepting a proposed scientific change.
Historical recommendations below are dated decisions, not current authorization.
Identifiers are grouped only where the linked reports distinguish their stages.

| ID | Question / principal finding | Decision / authoritative report |
|---|---|---|
| Frozen baseline | Five-year notes-aligned mean-flow/paired-exchange baseline, Jan1979 ERA5 initialization, three-day BE/Lie; substantial variance deficit. | Preserve frozen reference; [baseline](docs/baseline_sst.md). |
| S01 | Transport operator on model versus historical SST differs materially. | Supported controlled diagnostic, not a replacement; [S01](docs/s01_transport_tendencies.md). |
| S02 A–C | Prescribed historical transport increases variance but worsens ERA5 agreement; local extremes up to 52.14 K. | Executed, not adopted; [S02](docs/s02_historical_transport.md). |
| S03 | Extreme-source audit found persistent imposed sources/artificial inflow, no invalidating unit/calendar/conservation error. | Audit complete; [S03](docs/s03_historical_transport_audit.md). |
| S04 A–C | Positive advection blends fail to improve global/basin RMSE. Local three-day/one-day discrepancy reaches **0.664456 K** at α=0.50. | No blend adopted; [S04](docs/s04_blended_advection.md). |
| S05 | Boundary-consistent sources reproduce audit, but numerical gate fails; no five-year integrations. | Historical-advection sequence closed, not a successful boundary-only sensitivity; [S05](docs/s05_boundary_consistency.md). |
| N01 | Original baseline timestep/robustness assessment: material three-day local error. | Bounded half-day BE recommendation, finite references; [N01](docs/n01_numerical_convergence.md). |
| N02 | Higher-order methods: three-day CN/ABA better tested accuracy/cost for the old baseline. | Explicit numerical option, CN stiff-mode limitation; [N02](docs/n02_higher_order_coupling.md). |
| N03 | Continuous refined old baseline changes pooled variance only 0.20%; deficit persists. | Completed numerical reference for that configuration, not observational improvement; [N03](docs/n03_refined_baseline.md). |
| N04 | Longer coupling screen fails retained accuracy criteria. | Retain three days for that baseline; [N04](docs/n04_extended_coupling.md). |
| V01 | Verify volume/heat transport, diffusion and paired exchange. | Mathematical accounting passes; physical coverage/reservoir limits remain; [V01](docs/v01_transport_verification.md). |
| V01-E/F | Supplied CNES coverage and physical boundary/continuity audit. | Independent CNES/E3 candidate justified, not automatically a baseline; [E](docs/v01e_modern_circulation.md), [F](docs/v01f_circulation_consistency.md). |
| V01-G/G2/G3 | Expanded support gate fails coarse timesteps; quarter-day passes signed stress tests; zero-start one-day only provisionally passes early window. | Application-specific policies, not universal convergence; [G](docs/v01g_expanded_cnes_transport.md), [G2](docs/v01g2_targeted_convergence.md), [G3](docs/v01g3_zero_initialized_policy.md). |
| V02 / V02-R | V02 one-day developed-state gate fails after 13 months. Independent half-day recovery completes five years and own control. | V02 rejected/stopped; V02-R accepted numerical reference; [V02](docs/v02_fixed_layer_baseline.md), [V02-R](docs/v02r_fixed_layer_baseline.md). |
| O01 / O01-T | Native-H Argo observation operator; source-temperature convention unresolved, then qualified potential-temperature conversion with tiny anomaly sensitivity. | O01 not certified potential temperature; O01-T qualified comparator; [O01](docs/o01_argo_fixed_layer_observations.md), [O01-T](docs/o01t_argo_potential_temperature.md). |
| O02 | Fixed-layer statistical evaluation establishes variance deficit, excess persistence/coherence and EOF concentration. | Methodology accepted, model not observationally validated; [O02](docs/o02_statistical_evaluation.md). |
| M01 A/B | Storage audit and individually approved cleanup; 16 disposable actions, ~10.025 GB immediate filesystem recovery. | Complete; no automatic deletion/history rewrite; [plan](docs/m01_storage_cleanup_plan.md), [completion](docs/m01_storage_cleanup_completion.md). |
| V03-A | Annual12 combined tendency retains 28.89%; turbulent tendency 22.22%, excess coherence. | Forcing deficiency demonstrated; [V03-A](docs/v03a_atmospheric_forcing_characterization.md). |
| V03-B | Seasonal24 worsens held-out generalization; annual24 lowers turbulent tendency MSE 7.58%. | Seasonal proposal rejected; annual24 candidate supported; [V03-B](docs/v03b_expanded_seasonal_forcing.md). |
| V03-B2 | Annual24 five-year/control experiment increases local temperature variance 39.67%; major deficits remain. | Current opt-in forcing reference, no default promotion; [V03-B2](docs/v03b2_expanded_annual_forcing.md). |
| V03-C | Actual-increment quadratic budgets; controls already deficient, circulation/exchange/boundaries reduce variance further. | Offline diagnosis, not separate process ablation; [V03-C](docs/v03c_temperature_variability_budget.md). |
| V03-D | κ=0 modestly increases variance, exposes severe support-interface contrasts; deep-H deficit remains. | Limiting case, not physical adoption; [V03-D](docs/v03d_zero_diffusion.md). |
| V03-E | Interface artifacts predominantly local at κ=1000 for evaluated statistics; exclusion does not fix global deficits. | Retain original support/boundaries/κ; indirect global causal effects unresolved; [V03-E](docs/v03e_transport_boundary_diagnosis.md). |
| V03-F | Radiation partly reconstructible; combined held-out MSE increases 0.0520%. | Offline gate fails, **no radiation integration**; [V03-F](docs/v03f_radiative_forcing.md). |
| V03-G/H | SST-feedback overlap measurable; fixed-layer substitution unsupported. Constant closure worsens held-out SST; season/H complexity unjustified. | Retain effective γ/raw-flux approximation, no closure replacement; [G](docs/v03g_surface_feedback.md), [H](docs/v03h_effective_surface_exchange.md). |
| V04-A | Observed base anomalies appreciable on applied obduction support. | Prescribed-source sensitivity justified, no self-contained memory identified; [V04-A](docs/v04a_subsurface_anomaly_diagnosis.md). |
| V04-B | B1 versus contemporaneous B0: variance +24.58%, deep-H +77.40%, local persistence worse. | Argo-conditioned sensitivity only; [V04-B](docs/v04b_prescribed_subsurface.md). |
| V04-C | History-only memory closure improves source MSE 13.78% but fails covariance/structure adequacy; atmosphere-only/joint alternatives worse. | No memory closure adopted; zero incoming retained as limitation; [V04-C](docs/v04c_statistical_subsurface_memory.md). |
| V04-D | Raw historical atmospheric targets improve variance/complexity but not observed EOF alignment; deep-H remains deficient. | Diagnostic raw forcing not promoted; [V04-D](docs/v04d_unreconstructed_atmospheric_forcing.md). |
| V04-E | Prescribed PR/F rank comparison, signed spectra and saved-response analysis. F72 retains much more forcing variability but still excessive coherence. | Offline complete; F72 proposed for one controlled comparison, no dynamics/stochastic generation; [V04-E](docs/v04e_atmospheric_representation.md). |
| V04-F | F72 historical control/F0: local variance +41.47%, 76.84% of D0−B0 gain; EOF alignment worsens, deep persistence unchanged and regional shallow excess. | Scientific execution complete, numerical/physical accepted; no reference promotion. Full software verification passes after the authorized notes relocation; final preservation/publication receipts retained. [V04-F](docs/v04f_f72_historical_forcing.md). |
| V04-G | Observed midpoint budgets: raw-budget residual RMS .02893 K/day, deep .02983; mean-advection/mapping dominate, surface/subsurface alternatives modest. | Offline diagnosis complete, not causal closure; exact native budget not identified. Conditional V04-H requires independent velocity and uncertainty constraints. [V04-G](docs/v04g_observed_heat_budget.md). |
| V04-G2 | G residual algebra and B0/F0/D0 perfect-model observations separate spatial lifting from endpoint quadrature; depth-mean current proxy remains unverified. | Complete offline; synthetic errors are not observed-error bounds/corrections. One reference-anchored layer-current assessment proposed before anomalous transport attribution. [G2](docs/v04g2_transport_representativeness.md). |
| V04-H | Monthly2004–2018 GSW relative geostrophy, native-H conditional transports,24-site vertical heat covariance and restricted shared-face exchange. | Complete offline; surface epoch/reference uncertainty remains. No production replacement/integration. [H report](docs/v04h_depth_dependent_circulation.md). |

Protected Paint Drops are four five-year advection-only synthetic tracer tests,
not physical anomaly validation; [viewer/baseline context](docs/baseline_sst.md).
S02–S04 scientific/display evidence remains protected despite retired registrations.

## 6. Current comparable scientific performance

**Contemporary comparison only:** B0=annual24/zero incoming; B1=annual24/prescribed
Argo incoming; D0=unreconstructed turbulent+Ekman/zero incoming; D1=same raw
atmosphere+unchanged B1 source. Models integrate Feb2008–Jan2013, all from zero,
with fresh forcing-matched controls. V04-F adds F0=F72/zero incoming over the
identical dates and geometry. Statistics exclude initialization: 60
month-end states versus Argo A monthly mapped estimates for the same nominal
months. B1/D1 are observation-conditioned, not independent validation.

All following figures use original O02 volume aggregation, 22,052 symmetric
common footprints and active-overlap-area weights. Population local variance
centres each footprint in its window, with no primary detrending/seasonal removal.
“Global” means **common extratropics**, not the global ocean. Region-mean variance
and pooled space–time variance are different quantities. [V04-D tables](docs/v04d_unreconstructed_atmospheric_forcing.md)
are authoritative; O02's 1979–1984 V02-R versus modern Argo is a different comparison.

| Metric | B0 | B1 | D0 | D1 | Argo A |
|---|---:|---:|---:|---:|---:|
| Mean local variance, K² | .042920 | .053469 | .066085 | .073237 | .181189 |
| H<50 m variance, K² | .090870 | .094763 | .183764 | .186340 | .179761 |
| H50–150 m variance, K² | .048689 | .057234 | .075781 | .081150 | .188979 |
| H≥150 m variance, K² | .021705 | .038506 | .026282 | .038846 | .159940 |
| Regional-mean variance, K² | .00059819 | .00062029 | .00083084 | .00094485 | .00102579 |
| Mean local monthly lag1 | .7935 | .8104 | .7398 | .7473 | .5759 |
| Regional-mean monthly lag1 | .9253 | .9232 | .9122 | .9229 | .8269 |
| Leading EOF fraction | 28.35% | 25.51% | 20.38% | 19.35% | 10.42% |
| First-five EOF fraction | 73.95% | 70.94% | 57.53% | 56.72% | 35.94% |
| Observed-five-pattern projected variance, K² | .010986 | .013837 | .010412 | .012017 | .031875 |
| Five-EOF subspace mean cos² | .2286 | .3042 | .1847 | .2166 | 1 |
| North Atlantic spatial correlation, 400–800 km | .7396 | .6921 | .6683 | .6450 | .4610 |
| North Pacific spatial correlation, 400–800 km | .8004 | .7684 | .6476 | .6447 | .4754 |

D1 recovers 40.42% of overall Argo A variance, ~103.66% shallow, 42.94% middle
and 24.29% deep. Its deep variance is only 0.88% above B1. Raw forcing improves
amplitude and reduces coherence/EOF concentration but **worsens observed-pattern
projection/subspace agreement**. More spatial complexity is not necessarily the
right structure. Controls already have excessive persistence/coherence; their
comparison measures circulation+paired exchange+boundary treatment jointly.


**V04-F contemporary addition (6 December 2026):** original B0/D0/Argo statistics
are reused by reference; F0 and its own matched control are the only new runs.
See the [full report](docs/v04f_f72_historical_forcing.md) for all bins/directions,
12-lag ACFs, EOF energies/projections, actual process ledgers and sensitivities.

| Comparable local variance K² | B0 | F0 | D0 | Argo A | F0 / Argo |
|---|---:|---:|---:|---:|---:|
| Common extratropics | .042920 | .060720 | .066085 | .181189 | 33.51% |
| H<50 m | .090870 | .161136 | .183764 | .179761 | 89.64% |
| H50–150 m | .048689 | .069639 | .075781 | .188979 | 36.85% |
| H≥150 m | .021705 | .024982 | .026282 | .159940 | 15.62% |

F0 recovers 76.84% of D0−B0's aggregate variance gain, with local lag1
.76349 versus B0 .79354, D0 .73978 and Argo .57593. But five-EOF subspace mean
cos² worsens B0 .22860→F0 .20742 (D0 .18475); observed-five-pattern projected
variance decreases .010986→.010879 K² (Argo .031875). Reduced EOF concentration
is not recovery of observed patterns. Spatial correlation improves only modestly:
North Atlantic 400–800 km .73961→.72551, versus D0 .66832 and Argo .46100.

Shallow local variance does not overshoot in aggregate, but its regional-mean
variance reaches **151.63%** of Argo; intermediate regional variance 113.19%.
Deep local variance improves only .00327644 K² (+15.10%) and deep lag1 is nearly
unchanged (.79532→.79402, Argo .51082). Deep regional variance worsens from
21.64% to 13.97% of observed. F72 is an informative compact historical alternative,
**not promoted** under the broad, deep-H-prioritized criteria. Annual24 remains
the working experimental reference; no further atmospheric rank/weight search.

The F72 control already has deficient local variance (.080878 K² aggregate,
.041948 deep), and the full trajectory reduces deep variance further. The
F0−B0 variance identity is .06071951=.04292013+.03353909−.01573970 K²; its
signed covariance materially offsets response variance. Artificial-boundary net
heat flux changes +1.88717e21→−8.16824e21 J. Neither additive source variances
nor exclusively local-heating attribution explains the full response. Actual
J ledgers and finite-interval K² allocations remain distinct.


**V04-G is an offline observed-state diagnosis, not new ocean performance.**
January2004–December2018 provides180 mapped monthly midpoints and179 real-calendar
intervals (29.5–31 days). The original22,052 O02 footprints remain unchanged;
extra complete-coverage/operator-stencil restrictions retain18,513 footprints,
86.49% of common area. Deep coverage is92.99%, but shallow36.60% and boundary-
adjacent only3.13%: those restricted groups must not be generalized.

| Diagnostic RMS K/day | Common supported | H<50m | H50–150m | H≥150m |
|---|---:|---:|---:|---:|
| Observed change | .014218 | .012418 | .014214 | .014302 |
| A annual24+gamma, zero incoming | .028632 | .015018 | .028392 | .029678 |
| B raw+gamma, zero incoming | .028933 | .016402 | .028745 | .029827 |
| C raw without extra gamma | .028708 | .015521 | .028483 | .029708 |
| B plus qualified incoming | .028280 | .016203 | .028080 | .029191 |
| B plus raw net radiation | .028979 | .016796 | .028799 | .029848 |

Deep B residual is11.43 times raw atmospheric tendency RMS, and its three-gap
RMS remains .021762 K/day. Mean-advection RMS .025107 deep dominates the mismatch.
Two defensible observed-state lifts change the deep residual field by .007079
K/day RMS; exact native tracer/transport is not observationally identifiable.
Residual variance can exceed observed tendency variance because signed covariances
are retained; these are not additive missing-process fractions. Equivalent deep
flux313 W/m² is a cellwise fixed-H scale, not measured missing surface heating.

The matched59-sample2008–2013 North Atlantic400–800km correlation is .09766 for
B residual versus .73991/.74870/.69728 for B0/F0/D0 temperatures on the same
footprints. Residual variance associates with mean speed (r=.62365), partly
mechanically because diagnosed advection enters the residual. Surface-feedback,
radiation and subsurface alternatives do not remove the dominant mismatch;
reference matching reduces signed mean, not RMS. Formal physical attribution
needs velocity/layer representativeness and observational error covariances.
See [V04-G](docs/v04g_observed_heat_budget.md) for all budgets, covariance, support,
spatial/directional bins, five-year blocks and limited sensitivities. During G,
no V04-H or V05 began; the engineering800MB storage estimate was exceeded (~1.12GB) with
all original evidence retained and no scientific criterion changed.


**V04-G2 adds diagnostic-fidelity evidence, not a new trajectory.** On G's unchanged
18,513-footprint/179-interval support, algebraically omitting evaluated mean
advection lowers B residual RMS .028933→.015960 K/day (.029827→.015938 deep).
Omitting its complete paired contribution gives .015229/.015151. These are R+A
and R+A+exchange identities with signed covariance, **not** physical circulation
ablations or evidence to scale/remove mean flow.

Perfect-model observations use the original61 endpoints/60 true calendar intervals
of B0/F0/D0. Primary-lift artificial budget RMS is .000619/.000878/.001129 K/day;
deep .000522/.000616/.000793. At identical snapshot dates, deep primary advection
errors .000454/.000539/.000636 are about33–35% of native tendency RMS. Actual
saved half-day nodes at two checkpoints reduce the remaining deep advection
error to1.12–2.38e-6 K/day, versus2.85–5.04e-4 from monthly endpoint sampling there.

These scales do not explain away G and are not an observational uncertainty bound.
Observed same-support1° deep gradients are roughly6–9 times stronger than these
models; observed round-trip RMS .04695 K versus model .00299–.00501 K. Native
reconstruction loss is larger than projected round-trip error (deep primary
.00725/.00857/.01139 K), so round-trip cancellation must not be mistaken for fidelity.

The implemented native transport exactly equals H*u_geo(surface)+mean(V_Ek),
but the CNES source has no depth dimension; neither layer-mean velocity nor
vertical velocity–temperature-gradient covariance is certified. Existing mapped
T/SP profiles support conditional relative-shear diagnostics through native H
in inspected basin samples, **not absolute velocity without a reference**.
This was the G2 next proposal; it was subsequently explicitly authorized and
completed as V04-H below, without immediate anomalous forcing or integration. [Full G2 report](docs/v04g2_transport_representativeness.md).

**V04-H is an offline circulation assessment, not a new temperature trajectory.**
It reconstructs absolute paired RG T/SP monthly before GSW SA/CT and dynamic
height at2.5–1250 dbar, with common-pressure spherical gradients before original
native-H integration. Existing CNES1993–2012 anchors Argo2004–2018 at2.5dbar:
conditional, not independently observed absolute velocity. Preserve the O01-T
T/SP convention/flagged-map qualifications;236,504 of66,492,180 converted
samples are outside the GSW funnel, retained without clipping. Conservative
contiguous-profile/neighbour/ocean-path support retains19,211 footprints,
89.2384% original area (shallow48.28%,deep93.72%).

Global signed layer-minus-surface differences are east−3.874/north−0.053mm/s;
vector RMS5.165mm/s, RMS-speed ratio0.96751, mean direction difference5.80°,
centred vector correlation0.99901. Shallow/mid/deep velocity RMS differences
5.571/5.334/4.666mm/s do not increase monotonically. Transport RMS differences
0.2589/0.5220/1.2458m²/s do increase with H; this is not proof of increasing
relative velocity bias. Weak-current angle/ratio tails are larger. Kuroshio/
extension RMS correction8.990mm/s exceeds the broad Southern Ocean belt4.361;
resolved1° smoothing limits narrow-front interpretations. Static-versus-monthly
thermodynamic processing changes integrated correction0.1045mm/s RMS globally.
Relative-shear monthly vector std3.404mm/s is not full absolute-current variability.

On24 independently reference-selected basin/H examples, fixed mean velocity
and native-column potential-temperature anomalies give surface-to-layer flux
RMS differences0.301–21.699% of reference, additional vertical covariance
0.0485–5.381% of layer-mean flux RMS (0.03745–2.51497MW/m). Neither is local
heating or a subtraction from G residuals. Independent covariance and O01-T
anomaly identities pass at1.88e−13K m²/s and1.31e−14K respectively.

Shared-face1° diagnostics retain17,401 footprints,81.18% area; unchanged mean
Ekman is added once. RMS ΔS_u1.2513e−6m/s, restricted upward total751.947→
735.442Sv. These are not global ventilation or E3 production results; any future
horizontal change must change paired divergence/exchange consistently. An initial
nominal-analytical-area full-wet flag yielded zero support; an explicit correction
uses original authoritative native overlap areas at unchanged tolerance. Old
zero-support attempts and main monthly velocity/statistics bytes are preserved;
the corrected support companion and canonical divergence are named in the report.

Decision: no immediate ocean integration or circulation promotion. One bounded
next action is a coeval monthly DUACS2004–2018 ugos/vgos/adt surface-reference
comparison, North Atlantic30–50N/80–40W, roughly0.1–0.2GB subset (not acquired).
Shared MDT means it is not independent absolute validation; depth-resolved
reference velocities remain necessary for that. H does not establish missing
anomalous geostrophic heat transport. [Full H report](docs/v04h_depth_dependent_circulation.md).

**Forcing losses depend on period/operator.** During the 1979–1984 V03-B2 native
comparison, combined tendency variance retention rises from annual12 28.89% to
annual24 40.49% (turbulent flux 40.82%, turbulent tendency 32.73%, Ekman tendency
61.37%). On 2008–2013 O02 footprints it is 44.14%: target/P combined variance
4.28061e−5/1.88931e−5 (K/day)². Target/annual24 covariance with actual mapped B1
incoming tendency is −1.22147e−6/+7.86250e−8 (K/day)²: sources are not independent.

**V04-E is separate full-record forcing evidence**, not new ocean performance:
1979–Oct2026, 574 samples, physical-area joint K/day norm without cellwise
standardization, training-only climates/bases in five original held-out blocks.
PR/F project observed held-out heating: spatial capacity, **not pressure forecast skill**.
Native combined full-record variance retained: P 37.25%, PR48 76.85%, F72 79.66%;
F72 combined held-out MSE is 55.92% lower than P. Full-record common-footprint
retention is 82.41%, a different operator. F72 improves basin coherence but leaves
excess; deep-H Ekman MSE is 1.2% worse overall, 8.3% worse in the first block.

Full-record band retention P→F72 is 21.9→87.7% (>7 yr), 38.2→75.4% (1–7 yr),
38.1→80.1% (subannual). Local slab response uses rₛ=γ/(ρₒcₒH), optionally +λ,
and |G(ω)|²=1/(ω²+r²), with exact day/second conversion. This excludes horizontal
transport, boundaries and nonzero subsurface covariance; it does not predict D0/D1.
Only six Fourier bins exceed seven years: no robust interdecadal inference.
The F48 heat-flux-norm sensitivity favors deep H but sacrifices shallow tendency
power; no weights/ranks were selected by Argo temperature agreement.

Saved-response covariance identities show that δsub,D−δsub,B is only 1.44% RMS
of the B subsurface response (maximum local difference .056849 K). The global
variance interaction −.00339696 K² is dominated by twice-covariance change
−.00340115, versus response-variance change +.00000419 K². Do not interpret a
smaller variance gain as disappearance of the subsurface response or assume exact
superposition with the nonlinear limiter. Actual integrated physical ledgers and
V03-C endpoint quadratic allocations are retained, not replaced by snapshot tendencies.

## 7. Unresolved questions, demonstrated evidence and closed alternatives

| Issue | What is established versus still hypothetical |
|---|---|
| Intermediate/deep-H deficit | Demonstrated even with raw atmosphere and prescribed subsurface anomalies; improved forcing alone is insufficient. G/G2 find large operator-conditioned mismatch; smoother-model benchmark errors are not an observation bound. Mean layer-velocity representativeness, mapping and missing processes remain unseparated. |
| Persistence/coherence | Demonstrated in both full models and atmosphere-forced controls. Mean circulation/exchange is not their sole origin; monthly prescribed forcing and large thermal inertia are plausible contributors, not uniquely isolated causes. |
| Atmospheric representation | Pressure PCs omit major amplitude/frequency/spatial variability. F72 improves historical capacity and some dynamical amplitude/coherence statistics, but V04-F finds worse observed EOF correspondence, shallow regional excess and unresolved deep-H variability. No reference promotion; missing source variance is not additive temperature variance. |
| Forcing–feedback separation | Raw turbulent exchange overlaps SST feedback; γ is SST-derived. V03-G/H do not support replacing the effective fixed-layer closure. Neither raw targets nor regressions uniquely identify atmosphere-only forcing. |
| Subsurface variability/memory | Omitted base anomalies are appreciable; prescribed source changes response. Inflow mapping is approximate and incomplete; V04-C closures fail joint adequacy. Prescribed Argo fields are not autonomous generated ocean memory or resolved subduction pathways. |
| Time-varying ocean heat transport | Anomalous geostrophic advection of the mean field and/or layer anomalies is a plausible missing mechanism, **not established by existing budgets**. G2 quantifies the mechanical evaluated-advection role and mapping/quadrature errors. V04-H now quantifies conditional surface-through-H differences and selected vertical covariance; absolute velocity/reference uncertainty remains. This is not evidence identifying anomalous advection. No anomalous-transport execution. |
| Artificial boundaries | Sharp support-interface limitation predominantly local with κ=1000 for evaluated statistics; substantial reservoir heat exchange and indirect global effects remain. Do not infer it explains the global deficit or silently repair support. |
| Observations | SST versus layer-temperature mismatch, monthly maps versus model endpoints, smoothing, 15-year sampling and Argo convention/flagged-estimate qualifications persist. No pointwise noncoeval SST/Argo validation or parameter tuning is justified. |
| Numerics | Accepted finite-reference gates and heat budgets do not prove exact convergence/physical realism. CN stiff modes, nonlinear advection dissipation, support gradients, coarse net exchange and polar representation remain limits. |

Do not reopen by default: S02–S05 prescribed/blended historical transport;
N04 longer timesteps; V03-B seasonal24; V03-F radiation inclusion; V03-G/H
feedback-adjusted/season-H closures; V03-D κ=0 as production; V04-C statistical
memory. Each has its preserved rejection or diagnostic status. No gamma/κ tuning,
new layers, radiation retry or growing EOF-rank search is authorized by this summary.

## 8. Roadmap and authorization boundary

| Stage | Current position / condition |
|---|---|
| V04-E | Complete and published at the inspected commit. Qualified F72 recommendation and historical basis retained. |
| V04-F | Scientific execution/analysis complete: fresh F72 control and F0 only, original gates pass. No F72 reference promotion; bounded atmospheric representation investigation closed. The layout blocker is resolved by the authorized byte-preserving notes relocation; full software verification passes. [Report](docs/v04f_f72_historical_forcing.md). |
| V04-G | Complete: qualified offline residual diagnosis; material mapping uncertainty, no unique causal missing source, no physical/default change. [Report](docs/v04g_observed_heat_budget.md). |
| V04-G2 | Complete offline representativeness diagnosis using only saved products; no new model/circulation. [Report](docs/v04g2_transport_representativeness.md). |
| V04-H | Complete offline; subsequent coeval surface-reference assessment H2 also complete. Conditional layer velocity remains unvalidated; mean circulation retained and mean investigation closed for now. [Report](docs/v04h_depth_dependent_circulation.md). |
| V04-H2 | Complete offline: daily DUACS to180 verified monthly fields; coeval anchor and conditional variability. Subsequent V04-I now complete with negative residual evidence; no circulation replacement. [Report](docs/v04h2_coeval_surface_reference.md). |
| V04-I | Complete offline: conditional heating significant, but paired observed-state augmentation increases residual variance; no integration/source recommendation. The proposed snapshot benchmark is now completed as V04-I2; integration/source remain deferred. [Report](docs/v04i_anomalous_geostrophic_transport.md). |
| V04-I2 | Complete offline. Large heating persists with direct gradients/native MUSCL, substantial local geometry/exchange disagreement. **Defer source/integration pending physical depth/gradient/exchange constraints; no automatic tuning or acquisition.** [Report](docs/v04i2_anomalous_transport_representativeness.md). |
| V04-J | Scientific replay complete; execution/accounting accepted, multi-metric response rejected as reference. No stochastic promotion. Exact scoped publication outcome/SHAs in completion receipt. One next action: consolidated adequacy/uncertainty synthesis, not started. [Report](docs/v04j_complete_flux_replay.md). |
| A13 | Independent scientific audit register closure. |
| A14 | Integrated scientific synthesis and model specification. |
| E01 | Independent repository architecture and engineering audit. |
| E02 | Performance profiling, reference benchmarks and numerical equivalence criteria. |
| E03 | Repository restructuring, consolidation and maintainability. |
| E04 | Computational kernel and simulation performance optimisation. |
| E05 | Storage, checkpointing, restart, headless execution and visualisation interfaces. |
| E06 | Independent engineering verification and acceptance. |
| V04-R | Restoration of the interactive visual simulation and scientifically faithful historical replay. |
| V05 | Stochastic atmospheric forcing development. |
| Subsequent stages | Long integrations, ensembles, scientific analysis and dissertation preparation. |
| V06 | Long-timescale reference model deferred; no accepted decadal/interdecadal reference trajectory yet. |
| S06 onward | Later scientific sensitivities, conditional on an established reference and explicit experiment authorization. Earlier N03 recommendation does not override subsequent CNES/E3 configuration decisions. |

## 9. Maintenance, repository navigation and minimal verification

- [configs/](configs/) holds tracked experiment definitions; select the exact ID,
  not generic defaults. [experiments/](experiments/) provides thin commands;
  [src/ssta_model/](src/ssta_model/) contains reusable physics, forcing, core,
  data and analysis code. [Architecture](docs/architecture.md) separates science
  from the optional API and [Cesium frontend](frontend/); offline V03/V04 has no new Cesium publication.
- [docs/](docs/) holds authoritative dated reports. [data/raw/](data/raw/) and
  [data/processed/](data/processed/) hold ignored immutable imports and prepared
  inputs; [paths](src/ssta_model/paths.py) handles current access/relocations.
- [runs/scientific_analysis/](runs/scientific_analysis/) holds accepted products,
  decisive failures, source archives, ledgers and integrity seals.
  [Pinned experiments](runs/pinned_experiments/) are protected; disposable
  previews/caches have distinct retention. Do not regenerate outputs to view them.
- [M01 retention](docs/m01_storage_cleanup_completion.md): retain full-precision
  monthly states, actual integrated increments, compact budgets/verification,
  necessary coefficients and failures; reuse raw inputs/geometry by reference.
  Estimate resources first; no automatic historical deletion or new cleanup system.
- Numerical changes need focused tests, Python suite and Ruff; frontend changes
  also need its tests/build. The V04-E receipt records 548 passing Python tests,
  Ruff on 339 files and preservation of 34,473 inherited/1,016 sealed records.
  Those are past V04-E results. V04-F has nine passing focused tests and Ruff
  lint/format passing on 344 files. The first full run (552 passes, one existing
  layout failure) remains preserved; following the authorized PDF relocation,
  the unchanged failed test passes and the full suite has **553 passes**. No
  scientific/numerical tolerance or test was relaxed.
- Authorized documentation maintenance changes the old live-path fingerprints
  for the cumulative provenance and agent instructions. Original bytes remain
  retrievable at the inspected commit; [the dated hash-accounting note](docs/model_data_and_process_provenance.md#25-evidence-navigation-known-gaps-and-ongoing-maintenance)
  records exact paths/hashes. A legacy full-chain check will flag these versions;
  account for them explicitly, never rewrite old manifests or ignore mismatches.
- Current V04-G2 read-only verification (potentially expensive hashing; no integration):
  `OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 .venv/bin/python experiments/diagnose_v04g2_transport.py verify`.
  It checks exact d306445/857309c/5808f42 predecessor documents and explicit current
  AGENTS/provenance/state versions, never exempting scientific paths. The older
  V04-F verifier remains unchanged and is not claimed to accept later live documents.
  The legacy V04-E verifier is unchanged and still diagnoses its historical live
  document versions literally.
  See [V04-E's final log](runs/scientific_analysis/v04e_atmospheric_representation/final_readonly_verification.log)
  and [publication receipt](runs/scientific_analysis/v04e_atmospheric_representation/publication_receipt.json).
  Original per-experiment verify commands remain in their reports. A discrepancy
  requires diagnosis, never rewriting execution hashes or accepting failed gates.
- Keep sibling [globetest](../globetest/) read-only; preserve its existing changes.
  Use explicit Git paths; never force-add scientific data. On macOS, retry apparent
  missing-tool failures through the normal outside-sandbox approval flow before
  diagnosing installation. No new scientific/preservation audit is needed merely
  to add documentation; verify the Git diff is isolated and links resolve.

**Documentation qualifications:** older README/data overview sections describe
historical settings/availability. The cumulative provenance record now preserves
that lineage with dated supersession notes and research history through V04-H;
use its documentation hierarchy rather than treating old defaults as the current
experimental policy. CNES error units and Argo conventions remain unresolved
scientific metadata qualifications. V04-F now has a controlled definition/report,
accepted scientific execution, resolved layout-blocker evidence and final
software/preservation/publication receipts in its retained product directory.

V04-G verification:19 focused checks and559 full Python tests pass (the existing
Starlette/httpx warning retained); Ruff lint/format on348 files. The initial
source-I/O and masked-reassembly failures, recoveries and estimate overrun remain
in its execution evidence. Final preservation/publication identities are retained
with the [V04-G products](runs/scientific_analysis/v04g_observed_heat_budget/).

V04-G2:19 focused and565 full Python tests pass; Ruff lint/format covers352 files.
V04-H:10 focused and575 full tests pass. Monthly shear processing198.760s,
peak714,801,152bytes; estimate600–1800s/2.5GB/300MB excluded later hashing.
Exact final disk use, software/preservation receipts and H source/document
archives are in its results directory. G2 remains unpublished and unmodified;
H uses its sealed completion as the versioned predecessor, with narrowly scoped
exact historical live-document accounting. No Git publication was authorized.
Original model increments/paired identities remain within unchanged guards.
Timer-import/profile-normalizer failures and the metadata-only monthly RMS label
correction are preserved with unchanged original values/records. Final documents
and code are archived by exact bytes in its retained output directory. No new
Git commit/push is part of this investigation request.

## 10. Mandatory cumulative research-provenance maintenance

**User decision recorded 5 December 2026:** read both this file and
[docs/model_data_and_process_provenance.md](docs/model_data_and_process_provenance.md)
before substantial research work. Update **both** as part of completing every
experiment or material methodological change, without waiting for another request.
An experiment is **not fully documented until both reflect its findings and decisions**.

| Record | Purpose |
|---|---|
| PROJECT_STATE.md | Concise living scientific/technical state, current assumptions and next action. |
| [Cumulative provenance](docs/model_data_and_process_provenance.md) | Principal historical research, methodological reasoning and data/process record for the master's dissertation. |
| Individual experiment reports | Detailed scientific/technical evidence and acceptance decisions. |
| Configurations and source code | Exact settings and implemented behaviour, including opt-in versus defaults. |
| Execution archives/manifests | Actual executions, source/input fingerprints, recoveries and reproducibility verification. |
| Git history | Versioned changes and corrections; commit dates do not establish execution dates. |

Neither research document overrides underlying scientific evidence. Update this
summary only in affected sections; add an incremental chronological entry or dated
correction to cumulative provenance. Record, as applicable:

- Verified date and experiment ID, scientific question/motivation, relevant
  theory/literature and significant user-directed research decisions.
- Data sources/versions/variables/processing, references, physical/statistical
  assumptions and methodological/numerical changes.
- Comparisons and principal quantitative results with periods, units, support and
  estimators; interpretation and limitations, including negative findings.
- Acceptance, rejection or deferral and rationale; changed accepted assumptions,
  unresolved questions and revised next action.
- Authoritative reports, configurations, code, Git references and execution evidence.

Distinguish demonstrated results, hypotheses, proposed work and authorized work;
original theory from approximations; numerical checks from observational validation;
historical prescribed sources from self-contained stochastic representations.
Do not silently revise historical conclusions: explain dated corrections or
superseding decisions with evidence. Update this file's date/inspected commit.
Minor engineering without scientific relevance may use a brief record or Git
history; do not clutter provenance with routine implementation noise. No new
automation system is needed. Stop at the authorized task boundary, before V04-F
in this documentation-only update.


### V04-H2 acquisition gate — 7 December 2026 (not complete)

User authorized one regional monthly DUACS acquisition/offline comparison only.
G2/H completion receipts/seals and exact predecessor versions verified; existing
unpublished research preserved. Exact monthly catalogue version202411 advertises
only sla, not authorized ugos/vgos/adt. Closed-stdin subset dry run stops at
Copernicus authentication before size estimation or download. Both credential
access and variable availability must be resolved; no alternate daily/global
archive or reconstructed currents substituted. No raw download, new numerical
results, hydrographic rerun, circulation change, integration or publication.
Annual24/current circulation retained. Local interactive authentication is needed;
credentials must not enter research logs or tracked files. H2 remains incomplete,
not a negative scientific result; V04-I is not started/recommended on missing data.
[Blocked preparation report](docs/v04h2_coeval_surface_reference.md).


### V04-H2 completion — 11 December 2026: supersedes blocked acquisition status

The user supplied five daily DUACS regional NetCDF subsets, actual dataset
cmems_obs-sl_glo_phy-ssh_my_allsat-l4-duacs-0.125deg_P1D_202411, product008_047,
DOI10.48670/moi-00148. All files/metadata/units/coordinates/fingerprints verified;
5,479 consecutive dates, four leap days, no overlaps/gaps. Raw originals retained
unchanged. No additional downloads/authentication. The7December blocked catalogue/
dry-run and exact predecessor document/config/report bytes remain immutable.
This explicit user decision supersedes the monthly acquisition gate, not evidence.

Monthly arithmetic means of daily mapped analyses use actual Gregorian bounds,
finite counts and no zero fill. All180 months verified;41,146 always-complete
cells and10,054 always-missing, no partial cell-months. Missing coast/ice cannot
be distinguished from this subset's variables; no error variable is supplied.
Nominal0.125° is not effective observational resolution. Shared CNES-CLS22 MDT
prevents independent absolute validation; ADT is above the operational geoid,
sla+mdt. Midnight daily analyses are not relabelled certified daily means.

Strict native-contributor bilinear support, native-H weighting before aggregation,
all180months and retained H shear give404/524 original regional footprints,
77.3069% candidate area. No extrapolation/renormalization. Original physical
A/V/H unchanged. Shallow bin has only one cell: no population inference. CNES/
DUACS surface and conditional layer means separate anchor from identical shear;
anchor RMS23.530mm/s, signed east−0.367/north−0.506mm/s, mean angle13.37°,
RMS speed ratio0.98166, transport RMS difference3.4398m²/s. Shear correction
6.850mm/s or0.9485m²/s remains modest; DUACS layer/surface RMS ratio0.98156,
deep0.96424. Epoch mismatch is not uniquely isolated from product/MDT/processing.

Primary calendar-month anomalies use2004–2018 local climates; full-record mean
departures retained separately. Local area-mean surface/shear/layer RMS225.055/
6.576/224.232mm/s; signed vector covariance−2.06485e−4m²/s², variance identity
passes9.71e−17m²/s². Seasonal-inclusive surface RMS231.811mm/s; seasonal vector
variance5.74% of total. Annual-mean departure RMS92.226mm/s, not decadal skill.
Regional area-mean anomaly RMS4.357mm/s is distinct from typical local variability.
Lag1–12, depth/current/regime statistics and all monthly absolute/anomaly fields
retained. Exact H calendar alignment/monthly integrated shear reused, no full3D
monthly shear invented. Full monthly source preserved in processed-data layout.

Retain current circulation/annual24; close mean representativeness for now.
Recommend only one bounded V04-I **offline** Gulf Stream/extension anomalous
depth-integrated geostrophic transport acting on mean-temperature gradients,
with mapping controls, variable-H geometry and conservative paired exchange.
Velocity variance alone establishes neither heat importance nor G residual
closure. No new heat source, V04-I/V05, integration, tuning or publication.

Three focused/578 full tests pass; existing Starlette warning. Independent monthly
checks include leap Februaries; two inspected figure families, metadata/inventory,
strict seals and exact document-version accounting retained. Monthly processing
13.106s,peak592,986,112bytes, below estimate120–600s/1.5GB; other phases separate.
Globetest read-only, G2/H preserved. Exact final software/preservation receipts,
source archives and storage accounting in resumed results. [Full report](docs/v04h2_coeval_surface_reference.md).


### V04-I preflight — 2026-12-11T07:46:02.309470+00:00: exchange-sign acceptance conflict

User authorized the regional offline anomalous-geostrophic investigation.
G2/H/H2 completion evidence and exact predecessors verified; H2 outputs and raw
files preserved, no hydrographic rerun or additional acquisition. Preliminary
404gradient/304cardinal-neighbour availability counts are not final support.
The supplied conservative formula has minus B_up*T_base, conflicting with
constant-temperature preservation and upward relaxation. Since D=B_up-B_down,
a uniform temperature yields -2*B_up*T instead of zero; controlled upward-flow
case fails exactly. Proposed +B_up*T_base restores both constant-state and
gradient-plus-relaxation identities, consistent with existing notation/V04-A.
Clarification requested; no answer or scientific sign change presumed. V04-I
is incomplete at a genuine numerical/specification acceptance gate. No heating,
residual augmentation or scientific decision reported, no integration/replacement/
parameter changes/publication. Annual24/CNES/E3 retained. Exact predecessor
document bytes and new hashes explicitly accounted for; old manifests unchanged.
[Preflight report](docs/v04i_anomalous_geostrophic_transport.md).


### V04-I completion — 11 December 2026: supersedes pending sign gate

The user explicitly confirmed positive upward inflow in the conservative and
gradient forms. Original failed counterexample and preflight snapshots retained.
This restores intended existing physics, not a new closure. G2/H/H2 retained.
No ocean/hydrographic rerun, raw duplication/acquisition, fitted amplitude or
production change. Background theta uses authoritative absolute O01-T fields,
base absolute climatology/anomalies V04-A, exact original geometry/H2 shear.
Primary calendar velocity anomalies; full-mean seasonal sensitivity separate.

404 horizontal cells,304 complete corrected-wet paired faces,299 matched G/base/
diffusion budget cells (74.05% H2 area);177 intermediate,122 deep, no shallow
paired population. Same CNES reference transport plus unchanged mean Ekman;
positive B_up*T_base and negative B_down*T_cell, same upwind face tracer all
contrasts. No unknown inflow substitution or zero absolute base temperature.
Paired background A, observed anomaly-state B and actual B-A interaction retained.
Up/down direction switches41.94% paired-core month-cells; B_up anomaly is not
max(D_prime,0). Uncentred means/climates retained before source anomaly centring.

Matched interval vector/surface-only/shear RMS0.139512/0.140068/0.003217K/day;
paired background/state/interaction0.138056/0.165029/0.094830K/day. Equivalent
vector/state flux772.80/951.53W/m², conditional diagnostic, not measured flux.
Intermediate/deep vector0.167702/0.083311; paired state0.193847/0.110817K/day.
SST-proxy/effective-H corrected/seasonal sensitivities0.140342/0.160388/0.142801.
Depth-mean gradient approximation is not exact depth-resolved u_prime*gradtheta;
full monthly3D shear absent. Shared Argo mapping/gradient uncertainty persists.

Actual G midpoint gaps/durations retained. Original G B RMS0.098082 is a separate
E3/MUSCL comparison, not the new footprint reference. Consistent fixed-other-term
footprint budget RMS0.117275→0.198181; local variance0.01375140→0.03927282,
+185.59%, exact identity error2.78e−17. Source variance0.02723383 and
Cov(R_ref,f_new)=0.00085621; deep covariance negative−0.00017069(K/day)².
Three-month RMS0.086985→0.150769; no tuning to rescue negative evidence.
Pair source covariance with observed temperature−0.013751K²/day, vector+0.001096;
source/state exchange effects do not establish reinforcement. Surface/shear
heating covariance−8.29547e−5(K/day)² retained and reassembled, not independent
variance fractions. Strong horizontal/divergence cancellation must remain paired.

Heating/variance-deficit association is high (vector/B0 correlation0.7442, matched
60source months0.7000;97.48% variance weight in upper-half deficit cells), not
independent causal validation. Spatial directional original O02 pairs, source/
comparison covariance, local/regional persistence and monthly/interannual spectra
retained. Slab response uses original gamma/H and optional applied obduction;
very large239.68/90.44K² vector scale is not a forecast or additive model gain.
Signed filtered atmospheric covariance/combined response retained.15years not
interdecadal validation; no stochastic generation.

Decision: significant conditional source, not a validated implementation; no
historical integration recommendation. One next proposal only: regional native-
versus-footprint paired snapshot benchmark on existing2008–2013 B0/D0 fields and
DUACS surface anomalies, controlling face/gradient representativeness. No execution
or new data. Exact3D product would additionally need matched depth-resolved
velocity/reference/mean-gradient/vertical-exchange information, not assumed here.

Eleven focused/589 full tests pass; original Starlette warning. Ruff362 files;
three inspected figure families. Units-labelled canonical statistics and strictly
masked physical D/B/S_u/lambda companion preserve original numerical arrays;
noncore partial-face scratch arrays are not accepted known divergence. Full
schema accounting retained without scientific-value/support changes. Main phase
5.828s within estimate180–900s/1.5GB/150MB; other phases separate. Exact final
source/document versions, input hashes, parent/preflight inventories, software/
preservation proofs and storage in completion receipt. No commit/push or V05.
[Full report](docs/v04i_anomalous_geostrophic_transport.md).


### V04-I2 completion — 11 December 2026

Six focused/595 full tests pass, original Starlette warning; Ruff365files.
Unpublished G2/H/H2/I and exact predecessor document versions preserved. No
trajectory, global hydrography or raw DUACS archive rerun/duplicated. Source
inputs and120saved B0/D0north endpoint files pinned by original fingerprints.
Actual0.5° E3 solver-native grid distinguished from0.25° source geometry and1°
footprints. Endpoint/month-mean pairing is an approximate snapshot, not an actual
integrated budget. Canonical I statistics and strictly masked exchange reused.

Independent monthly source re-aggregation with nativeAH weights reproduces I
vector products to1.35e−15K/day under original metric precision. Float64
spherical-metric sensitivity6.65e−8K/day cannot explain scale. Signed zonal/
meridional RMS0.09048/0.16089, combined0.17448K/day, covariance−0.00181534;
variance reassembly exact. Heating variance associates more strongly with B
background gradients (r0.7409) than current RMS(0.4056), alignment association
−0.0783; correlated factors are not independent causal attribution.

Monthly reconstructed absolute T/SP→SA/pt0 before averaging on16selected
examples/77halo profiles only; common-pressure horizontal gradients BEFORE
original native-H integration. All16supported. Surface-uniform heating RMS
A_SST/B_layer/C_direct/D_effectiveH=0.20089/0.22377/0.26140/0.26290K/day.
These are selected-example comparisons, not population estimates. Common-pressure
is not exact common-depth; full3Dvelocity×gradient not claimed. Uniform horizontal,
vertically stratified variable-H test gives zero direct advection but nonuniform
layer means. No double gradient correction or omission of paired exchange.

284matched footprints,70.64%H2area,167intermediate/117deep, no shallow inference;
allpass changed-donor two-ring halo. Original E3meanfaces plus surface-only
DUACS geostrophic anomalies; original mean Ekman unchanged, no duplicated anomaly.
Same physical background/base information, positive B_up*T_base, zero known
model incoming ANOMALY only, not zero absolute base. Unknown faces/tracers remain
missing. N1MUSCL/N2native donor/P1foot donor background RMS0.16428/0.17035/
0.16936K/day. N1−N2/N2−P1/N1−P1 RMS0.03230/0.07548/0.08275: material local
errors, not overall scale collapse. B0total0.16312/0.16845/0.16706;D0total
0.16852/0.17307/0.17035. Geometry/mapping/exchange is a mixed contrast, not
uniquely separable observational error. E3/Argo faces do not coincide, so no
invented conservative cut-face aggregation.

Projected native/P1upward-rate anomaly RMS2.5292e−7/4.7031e−7s−1; background
vertical contribution RMS0.03324/0.06320K/day. Mean weighted native contributor
switch fraction36.96%versus footprint event42.93%, different event definitions.
Exchange from TOTAL flow, not max(Dprime,0); volume/heat/boundary identities pass.
State interaction N1/P1RMS B0 0.01672/0.02017,D0 0.02523/0.02628K/day.
Known-state projection/lift loss0.009587/0.016309K; native MUSCL tendency
sensitivity0.007918/0.012717K/day. Smoother states cannot bound observed errors.
Signed two/three-way covariance and exact contrast reassembly retained.

On intersected284cells/60labels, original I monthly observed-state source RMS
0.20516K/day, G midpoint residual scale0.09242; not identical temperature/time
operators. No synthetic error subtraction from observed residual, no favourable
operator selection. I's worsened residual unchanged. Decision: no integration/
production source approval. Exactly one next action is deferral pending physical
depth-resolved transport/background-gradient and vertical-exchange constraints;
no automatic data acquisition, another tuning exercise or V05. Old failed
precision/encoding/normalization and test attempts retained; corrected tests
apply unchanged tolerances to NET tendency/reference invariance, not separately
cancelling flux parts. Exact final evidence, software/preservation/storage receipt
and two inspected figure families retained. [Full report](docs/v04i2_anomalous_transport_representativeness.md).


### V04-J authorized replay — 12 December 2026, execution in progress

The user closes the anomalous-geostrophic branch at I2's deferral decision and
authorizes exactly J1 plus a fresh matched transport-free control, Feb2008–Jan2013,
zero at1Feb2008. Reuse D1raw turbulent/Ekman forcing and the exact B1/D1incoming
source, coverage and original missing-anomaly fallback unchanged. Include existing
raw net SW/LW anomalies and disable ADDITIONAL explicit gamma only for this
realized historical complete-flux replay. These deliberately linked changes are
not a factorial causal separation. Physical feedback is not absent: realized
ERA5flux embeds historical SST dependence but does not respond to J1temperature.
No reference promotion or stochastic/predictive validation follows.

Radiation source/calendars/units and native-area aggregation pass; original
1979–Oct2026calendar climates/finite-window means retained, no drift suppression.
On original common support D1/J atmospheric RMS0.006650/0.007430K/day; added
radiation0.001918, omitted explicit damping evaluated on existing D1endpoints
0.001450K/day. Both hemispheres' early control/J half-versus-quarter checks pass.
Full execution, developed checks, independent budgets and final response remain
in progress; no completion claim. CNES/E3mean,H,rho,cp,kappa,CFL/CG/CN-ABA and
physical tolerances unchanged. Runtime gamma0 constructed experiment-locally,
original implementation files untouched. No new acquisition, geostrophic forcing,
extra full/factorial trajectory, fitted coefficient or V05.

After Jcompletion and ALL checks, user explicitly authorizes scoped chronological
commits and normal push of accumulated G2/H/H2/I/I2 plus J to PrKrD/ssta-model.
Datasets/runs/receipts/caches/credentials/unrelated changes excluded. No forcepush,
rewrite/reset/stash or publication before acceptance; exact publication outcome
will be recorded in the local completion receipt. Source and I2predecessor
fingerprints and exact pre-J maintained-document bytes are retained.


### V04-J completion — 12 December 2026 (supersedes in-progress entry)

Exactly J1+fresh control,zero1Feb2008,60real-calendar intervals/61endpoints.
All8early/developed half-versus-quarter comparisons pass unchanged thresholds.
240hemisphere-month case audits, max cellwise closure1.24345e−14K, source-energy
relative error5.50967e−16; full597tests,369Ruff files, original Starlette warning.
Production1769.535s, no old trajectory rerun. Original D1raw turbulent/Ekman and
B1/D1subsurface source bytes preserved, including coverage and original missing-
anomaly zero fallback; no renormalization. Raw radiation source V03-Fverified,
netdownward signs,574month climates1979–Oct2026,original masks/native-area and
physical-volume/cap scaling; no recentering/drift suppression. Only linked changes
rawSW/LW addition and experiment-local additionalgamma0, no default/kernel edit.

Realized ERA5exchange embeds historical SST feedback but is independent of J1T;
physical feedback is not absent and no futuregamma removal is implied. J1 is a
historical diagnostic, not independent predictive/stochastic validation or upper
bound. Linked changes/state/fresh boundary history preclude factorial causation.

J1global local variance0.258461 vsD1 0.073237 andArgo0.181192; shallow1.42587
vsobserved0.17976,intermediate0.28358vs0.18898,deep0.05894vs0.15994. Mean
−0.35006K vsD1−0.09641/Argo−0.03532. Localacf1 .84193vs.74731/.57593;
regionalvariance.023409vs.000945/.001026; EOF1fraction.47269vs.19348/.10424.
Globalvariancepattern.03622vsD1.44376. Native extreme anomalies−39.08287/
+35.22271K in original unsupported activefringe, no clipping/remasking. Interior
amplitude ratio.99322is nearobserved, but patterncorrelation.15681vsD1.51050and
regionalpersistence remains excessive. Calendar/firstyear/interior sensitivities
retained. Do not equate aggregate variance gain with a useful model improvement.

Actual signed net-surface energy−1.03999e23J(turbulent−9.90020e22,SW−2.01317e21,
LW−2.98365e21); Ekman+2.02516e22and incoming−8.19868e21unchangedfromD1.
J1damping0;D1actual damping+5.35728e22becauseθnegative. Heat-contentchange
J1−3.95306e22vsD1−8.95872e21J. Artificialboundaryimport/exportJ1−2.36625e23/
−1.65302e23vsD1−4.18016e22/−3.35353e22J; actualnewcontrolpredictsimports
within3.61e−16relative. No boundary-only temperature attribution without a new
factorial experiment. Source splits/quadratic sum errors≤8.88e−16K²; actual
finite response .0732366+.1430347+.0421895=.2584608K² retains signed covariance.

RejectJ1promotion;retainannual24/V02-R/CNES/E3and singlefixedH. Remainingdepth/
spatial/persistence errors implicate a combination of thermal-response/closure,
unresolvedocean and forcing/observation/support limitations, not a uniquely fitted
parameter. Close anomalousgeo atI2decision and this bounded complete-flux question.
Exactlyone nextaction is consolidated dissertation-ready adequacy/uncertainty
synthesis before V05/further integrations; not started. PublicationG2–Jexplicitly
authorized with explicitpaths, no datasets/runs/localreceipts/caches/credentials,
no force/rewrite/reset/stash. Historical unpublished receipts remain immutable;
dated publication accounting supersedes status, not findings. FinalcommitSHAs,
branch/remote/remoteconfirmation/worktreestatus in ignored Jcompletionreceipt.
[Full report](docs/v04j_complete_flux_replay.md).

## V04-J2 — authorized controlled damping sensitivity (12 December 2026; in progress)

The user postpones V04-K to isolate the uniform damping sensitivity confounded by
V04-J's linked radiation/gamma change. Exactly two B0-matched trajectories at
8 and 24 W/m²/K, each with a fresh matched transport-free control, are authorized.
B0/control and all prior products are reused unchanged. No gamma fitting, spatial
map, radiation, subsurface source or reference promotion. Preflight verifies the
published J head and its completion proofs; exact predecessor maintained documents
are archived under the J2 output tree. Analytical transfer/timescale diagnostics
and empirical source fingerprint verification completed before integration.
Production and bounded numerical checks are in progress; no findings or acceptance
are asserted yet. See the J2 report when finalized. V04-K/J3/V05 not started.

## V04-J2 completion — 12 December 2026

The controlled gamma8/24 bracket, each with a fresh matched control, completed
60actual intervals/61endpoints; B0/control untouched. Lower gamma raises local
variance0.042920→0.060058K² but worsens local lag1(.79354→.82742) and variance
pattern correlation(.24293→.18636). Stronger gamma reduces variance0.033841K²
while modestly improving lag1(.76227)/pattern(.27734). Deep low-gamma variance
0.025271 remains only15.80% of Argo0.159940. No full-model aggregate shallow
overshoot; the low-gamma shallow control does overshoot. Absolute EOF/projected
energy, structure, means/drift, native extremes, covariance and robustness retained.
Surface damping's actual signed heat can be positive: J2-L+8.33591e20J; J2-H
−7.32102e20J. Independent480case/source/damping/boundary audits and16refinement
checks pass;608tests/lint/373file format checks pass. Production3463.873s.

This materially qualifies prior amplitudes as gamma-conditional, without resolving
model inadequacy or validating SST-derived fixed-layer feedback. Original uniform
value16.072239642825945 and source fingerprint verified, not re-estimated.
Spatial reliable positive coverage76.47%/77.96% north/south with incomplete
computational coverage; spatial spread is not mean uncertainty. No map/fallback
or coefficient fit. Exactly one next action: postponed V04-K assessment, not
started. No bracket extension, new reference, J3 or V05. Annual24/V02-R/CNES/E3
and fixed H retained; geostrophic/complete-flux branches remain closed.

Exact pre-J2/in-progress document versions are archived with explicit successor
hash accounting; all historical evidence unchanged. Initial folder-creation
failure preceded any state/integration and remains preserved. Scientific source
frozen during production; independent analysis source retained before plotting-only
unused-variable cleanup. Three inspected figure families; no trajectory repeated.
Final read-only preservation/publication evidence and exact commit/upstream state
are recorded in the ignored J2completion receipt. User authorizes normal explicit-
path publication only; generated data/runs/receipts/caches/credentials excluded.
[Complete J2 report](docs/v04j2_damping_sensitivity.md).

## V04-K — consolidated adequacy and uncertainty assessment,12 December2026

Completed offline synthesis through verified/published J2, including44major
lineage rows,26governing-assumption entries and19uncertainty entries. No new
ocean integration, acquisition, parameter fit, physical/default change or V05.
Retain originalgamma16.072239642825945,annual24,V02-R,CNES/E3 and fixedH; J3
deferred, complete-flux/anomalous-geostrophic integration branches closed.

J2's controlled sensitivity is distinct from J1's linked radiation/gamma change.
Gamma8 raises variance0.042920→0.060058K² but worsens temporal persistence and
variance-patternr; gamma24 lowers variance0.033841K² and improves those metrics
while increasing400–800km distance coherence. No tested uniform coefficient
resolves principal inadequacies. Spatial correlation, geographical variance
pattern correlation, temporal persistence and local surface/obduction relaxation
are different quantities. SST feedback is not established fixed-layer feedback.
The late systematic damping investigation motivates an explicit fundamental
assumption audit, not another automatic complexity or tuning sequence.

Bounded local analytical diagnostics show deep computational-H unit initial
fractions after1yr about0.581north/0.560south(surface) and0.370/0.388 including
existingobduction; after5yr14.81%/13.91%deep area still exceeds10%initial amplitude
with obduction. These are local illustrative decay fractions, not actual K errors,
coupled equilibration times or full-model bounds. OU finite-window calculations
separate stationary window-demeaning suppression from zero-start covariance, not
a correction to observed/model variance. Existing first-year exclusion does not
prove stationarity. Deep finite-history deficiency remains demonstrated; its
stationary interpretation is unresolved.

Historical573-month diffusion-only containing-cell/bilinearH dynamics WERE tested;
no consistent current CNES/E3 transport/exchange/Argo-targetH sensitivity has been
performed. H changes thermal inertia, heating/damping, geostrophic transport,
Ekman velocity, paired exchange, diffusion and observed target simultaneously.
It is not an amplitude knob. Fixed-layer temperature is not generally SST, and
common extratropics is not global-ocean validation. Five-year monthly failure
does not establish decadal failure; excessive persistence does not establish
correct low-frequency variability. O02 dependent six-window range0.18119–0.22747K²
is descriptive context, not a confidence interval.

Exactly one next action: separately authorize one unchanged-physics1979–2018
long-history B0/reference-control pair,479intervals/480endpoints, compare its
2008–2013 segment with retained zero-startB0/control and declared Argo windows.
This tests joint internal/reservoir history dependence before attributing the
deep deficit to stationary missing physics. Prospective4–8h/3GBRAM/20–30GBoutput
uses existing inputs; it is NOT executed or prepared physically here. Progression
requires numerical acceptance and common-date/length stability across variance,
patterns,persistence,drift and depth; otherwise narrow claims rather than launch
an indefinite mechanism sequence or automatic stochastic generation.

Exact predecessor maintained-document versions and original scientific evidence
are preserved with explicit Ksuccessor accounting; no historical seal rewritten.
Final software/preservation/publication and exact commit outcome are recorded
in K's ignored completion receipt. [Complete K report](docs/v04k_model_adequacy.md).

## V04-L authorized; production blocked at storage preflight —12December2026

K accepted/published at466cd2862ef92ca8693ab46ddd6bf40827271c76 verified. User
authorizes exactly one479interval/480endpoint B0-equivalent full/control pair,
zero1Feb1979 through1Jan2019, unchanged original physics and annual24 maps/PCs.
All60originalB0overlap forcing fields were checked byte-for-byte numerically
identical in both hemispheres; full574month PC continuity/map identity verified.
No refit/recentering, new acquisition or integration. Positive upward sign and
original tolerances unchanged.24bounded checks predeclared at6months; restart-safe
production implementation/tests remain required before execution.

Storage gate failed: measured 22.430GBfree versus
23.570GBrequired planning capacity,
shortfall1.140GB. Existing float64NetCDFs already losslessly
compressed; measured normal/detailed/reference sizes underpin the forecast.
The requirement explicitly includes25%output contingency,0.75GBanalysis,0.5GB
working space,0.1GBmetadata and separate10GBshared-system headroom. These are
engineering allowances, not scientific thresholds. Prospective4–8h/3GBRAM remains
an estimate, not V04-L execution evidence. Safe plan: at least30GBfree, or a
separately authorized spacious output destination; no research deletion/relocation,
precision loss or reduced retention. K's rough20–30GBoutput estimate is refined
by measured per-case accounting, without changing scientific acceptance.

No L0/L_control interval started; no scientific result, restart acceptance or
publication claimed. Exact pre-L maintained documents archived. Partial preflight
configuration/report and both maintained-document updates remain uncommitted;
publication is deferred until successful scientific completion. Original K/J2 and
all older evidence retained. No next investigation, physical changes or V05.
[Preflight report](docs/v04l_long_historical_reference.md).

## M02 authorized artifact retirement —12December2026

Completed exact-path cleanup of2,494reproducible generated files: V03D,F0,J1/J2
bulk states/increments and30sibling seasonal/annual diagnostics. Logical18.210GB,
allocated18.219GB; immediate shared-filesystem free-counter increase
17.919GB, later observed41.011GBavailable. Counter changes
are measured,not assumed unique APFS extents; no extra deletions inferred.
All45,366mandatory retained fingerprints and45raw inputs verify; B0/control,
B1/D0/D1,V02-R,annual24,O01/O01-T/O02,K/L,geometry and source versions retained.
DUACS daily data retained because exact remote subset recovery is unverified.
No raw input,scientific source,compact finding,manifest/receipt,Git object or
current application asset removed. Original sibling producer77d5394 recovered
from exact completion hashes; bounded original-source/numerical checks pass.
Seven strict retirement tests,23API/retirement checks,11sibling tests and both
Git integrity checks pass. Original findings/completion records remain immutable;
current retired-output status is not falsely labelled fully retained.

The original V04-L23.570GBcapacity requirement now passes, but L remains
incomplete/unstarted; restart-safe implementation and scientific acceptance are
pending. No model integration,new acquisition,parameter fit or V05. L's existing
uncommitted draft content is preserved exactly and is excluded from M02 staged
document variants. Globetest source/HEAD/dirty.gitignore state unchanged; no
sibling Git publication. Exact M02 publication and remaining L status are in
the local maintenance completion receipt.
[Retirement report](docs/m02_artifact_retirement.md);
[retention policy](docs/scientific_data_retention_policy.md).

## V04-L resumed after M02 — production preparation accepted,12December2026

Original479interval/480endpoint B0-equivalent full/control pair remains authorized
with unchanged physics,forcing,geometry and thresholds. M02 publication/source
proofs and actual B0 source/geometry loader verified; current capacity≈41.5GB
passes the original23.570GBrequirement including10GBheadroom,using frozen
pre-retirement measurements. No retired artifacts restored or additional cleanup.

The strict broad M02 inventory command FAILED on six exact present.DS_Store files
in retired V03D/F0/J1/J2folders. All45,360other required inventory records match;
no missing retained files or changed scientific inputs. Current files are identified
as Apple Desktop Services Store with Bud1headers,archived with exact old/new SHA
pairs. Writer was not observed. These are not Lscientific inputs. Old manifests
and strict verifier remain unchanged/failed for this discrepancy; no blanket
exemption or false fully-retained inventory claim. Exact incidental accounting is
separate from M02's authorized retirement records and scientific input verification.

Restart implementation passes625software tests(including8focused journal/calendar
cases),lint/384file format checks. Exclusive writer,fsynced no-clobber atomic
accepted-case receipts,exact endpoint/dependency/source/config hashes,contiguous
global control/full ordering,adoption of complete auditable unaccepted candidates
without rerun,and preservation/recovery only of incomplete output are implemented.
Truncated unaccepted JSON/NetCDF can be archived; genuine physical/numerical failures
stop without automatic rescue. Current status/progress and per-invocation process/
interruption receipts support separate closeout. No accepted interval may overwrite.

Production source/configuration archived and frozen. All24predeclared half/quarter
checks remain1979-02,1980-02,1990-02,2000-02,2008-02,2018-02,both trajectories/
hemispheres. Trailing and cumulative10/20/30year spectral comparisons are declared
before response inspection. Production is about to start; no scientific findings,
refinement acceptance or final completion is asserted yet. Globetest read-only
again; no new data,parameters,physical mechanism or V05.


## V04-L completed — historical memory and finite-window assessment, 12 December 2026

The original detached writer completed naturally; no second writer, ocean rerun,
new physics/data, cleanup or retired-output restoration. Exactly 479 real-calendar
intervals/480 endpoints per trajectory, fresh L_control and L0, zero 1 February
1979 through 1 January 2019. Annual24/full standardized PCs, gamma16.072239642825945,
kappa1000, fixed H/CNES-E3, positive upward pairing and all guards unchanged.
All 60 B0-overlap source fields reproduce exactly in both hemispheres; original
1979 first-month accepted-reference endpoint parity is exactly zero in all four cases.
The forcing maps use information beyond2018: conditional reconstruction,not forecast.

All1916receipt-chain/source/config/state/dependency proofs verify and24bounded
half/quarter checks pass. Worst RMS/p99/max0.000846959/0.004767132/0.005959201K.
Maximum physical residual2.9521e-9Wm-2,cell closure2.4148e-15K,CFL0.2411666;
actual source/damping/paired/global/polar/boundary audits pass unchanged limits.
Final629tests,lint and388file format checks pass. Production command11984.812s;
sampled maximumRSS901169152bytes is not lifetime peak. Original storage estimates
and M02 gate resolution are retained separately; final measured storage is in the
local resource/receipt files. No Loutputs retired.

Actual developed1February2008 native area RMS relative zero is0.248127K(full)
and0.302660K(control),falling after12/24/36/60intervals to
0.040007/0.009123/0.002892/0.000742K(full); control remains0.008518K at60.
Deep native full difference0.15325→0.001329K. All61common dates,selected native
maps,area/volume/heat/distributions,H/basin/front/interior/boundary/fringe results
retained. Combined internal+boundary history,not unique pathway attribution or
pointwise monotonic decay. Local surface/obduction analytical curves are descriptive,
not full coupled equilibration bounds. No1979independence claim from one history.

Primary same-date globalvariance B0→L0=0.042920→0.044352K² versusArgo0.181189;
deep0.021705→0.022883 versus0.159940. Deep originalgap0.138234K² decreases by
0.001178K²(0.852%); remaining0.137057K². Globalgap closure1.04%,local lag1
0.793537→0.796457 versusArgo0.575925; variance-patternr0.242935→0.232551.
Regional variance/ACF,distance/directional coherence and EOF energies/fractions/
projection/principal-angle metrics remain separate. No multi-metric repair:
first-year/calendar/interior sensitivities and all six five-year/full180/modern132
Argo windows retain deep underenergy. Window ranges are dependent descriptive
context,not confidence intervals. Fixed-layer target is not SST; actual model
month-endpoints are not relabelled monthly observation means.

Exact signed covariance identity:0.0429201301+0.00235279408−0.000920857894
=0.0443520663K². Actual initial heat plus integrated ledger differences closes
δT/δC histories to1.002e-14/3.777e-14scaled error. No independent process-variance
attribution. Boundary imported anomaly-heat difference−2.03290e21J is retained.

Full479localvariance0.052893/0.086300K²(L0/control),>7yr power0.012483/0.032506,
1–7yr0.031082/0.044104,subannual0.009328/0.009690. Full >7yr only5positivebins;
Argo180 only2;60monthband unresolved(null/NaN). L0 >7yr primary/detrended
0.012483/0.010917K²; trailing10yr0.013077/0.005313. Period/length/trend sensitivity
matters. Matched180monthArgo/L0 >7yr0.040709/0.013244K²,1–7yr0.069670/0.029020,
subannual0.095583/0.008973. No40model/15Argo power validation or robustinterdecadal
claim; excessive persistence does not establish realistic low-frequency variability.
Signed source/response cross-spectra use actual appliedK/day increments and retain
negative regional terms/covariance. Annual Argo notches reflect full-record calendar
anomaly construction,not missing observations or physical spectral gaps.

Prepared offline drafts reused after production. A long-control EOF Gram-rank
reconstruction failure was preserved and recovered with analysis-only direct SVD,
**same**original reconstruction/trace/orthogonality guards; no integrator changes,
extra forcing modes or tolerance weakening. Completed prior products unchanged;
exact executing-source archives/sidecar account for legacy envelope metadata.
Three figure families retained and visually inspected.

Preservation qualification:all45360nonincidental retained fingerprints match,
no required scientific-input absence/change. Six exact present Apple.DS_Store
metadata mismatches remain separately fingerprinted/archived; original broadM02
inventory is **not** falsely called passing. Original strict verifier/manifests,
M02exact retirement registry/classes/ledger and prior findings remain unchanged.
Globetest read-only,originalHEAD/dirty.gitignore unchanged. Exact live-document
versions include blockedL,K,M02working/published forks,preimplementation,in-progress
and final successors; no scientific hash exemptions.

**Exactly one next action,recommended only:** bounded offline current-framework
fixed-H representation uncertainty feasibility audit using retained late-winter
containing-cell/bilinear depth information and Argo support. Quantify coupled
inertia,forcing/damping,transport/Ekman,exchange,diffusion and observation-target
consequences before deciding whether a coherent sensitivity is justified. NoH
amplitude fitting,seasonalH,target rebuild,implementation or newtrajectory in that
audit. Legacydiffusion-only H sensitivity exists; currentcoupled/Argo-target
sensitivity remains unresolved. This fundamental assumption takes priority over
reopening closed mechanisms. **Not executed/authorized here.** Retain annual24,
originalgamma/H/CNES-E3,V02-R and one fixed-layer architecture; noV05.

[Completed V04-L report](docs/v04l_long_historical_reference.md). Explicit-path
publication includes only intended source/config/tests/report/maintained records;
ignored completion receipt records exact remote/branch/SHA/synchronization and
working-tree outcome after publication verification. No automatic L0promotion.


Final measured resource observation (2026-12-12 15:47:29 UTC): retained V04-L
logical **10,063,642,937 bytes (10.064 GB)**, allocated **10,168,614,912 bytes
(10.169 GB)** over 31,655 distinct regular-file inodes; actual filesystem free
**30,121,177,088 bytes (30.121 GB)**. This observation includes analysis/figures
and archives then present; tiny later closeout receipts add metadata. Allocated
bytes are not unique reclaimable APFS extents. No output was retired or deleted.

Final exact successor-version ledger: `authorized_document_versions_completed.json`
under the retained V04-L output; preceding closeout ledgers remain immutable.


## V04-M completed — fixed-layer interpolation feasibility, 13 December 2026

Accepted completed/published V04-L at6216ba01143d74547af30441db5eb58af6d90dd8;
L0/L_control remain long-history diagnostic evidence. No model state advanced,
new acquisition, retired-output restoration, cleanup, production geometry/target
replacement or parameter fit. Annual24,V02-R,original gamma/kappa/CNES-E3 and
single fixed-layer architecture retained.

Read-only reconstruction verifies exact native coordinates and both original H
preparation routes: source positive monthly maximum first, then containing-cell
or ERA5 mask-aware bilinear mapping, then physical-area coarse aggregation.
Polar containing-value retention and original masks unchanged; these operations
are not interchangeable with interpolating monthly fields before maximization.
Original H source/criterion, units, months, masking and SHA are retained in the
new audit. The contrast is interpolation/representation only, not a complete H
uncertainty interval or validation of a fixed late-winter layer.

Native relative H RMS6.0393% north/5.0719% south; no active depth or E3 core
support lost/gained. Local tails/fronts remain. Computational exchange-sign
changes7.2501%/10.6714% of core area carry only2.7736%/5.7846% of original gross
exchange; medians are slow but a fast local tail exists. Gross upward exchange
338.991→372.916Sv north and587.446→713.529Sv south. Harmonic-conductance relative
RMS4.4956%/3.7381%; symmetric Laplacian Frobenius change4.1579%/2.6063%; mass-
normalized diagonal relative RMS2.2824%/1.2861%. Original shared-face construction,
positive upward pairing and constant-tracer identities pass. No independent
exchange scaling or alternative production geometry was installed.

Retained-forcing-conditioned effective-H local slab energy has area-mean relative
change+0.2414% globally/−0.07875% deep (relative-change RMS2.3517%/2.9509%).
These omit coupled transport/diffusion and are not predicted model variances or
gap corrections. Absolute effective-H change versus L0 variance-gap spatial
correlation0.112784 is descriptive, not causal. Deep underenergy alone does not
implicate H. J2/B1/B0/D0/D1,Argo window variability and L matched spectral evidence
remain contextual; near-agreement of deep control >7yr power with Argo is NOT
validated skill: matched180months has only two such Fourier bins.

Alternative native-overlap target feasibility loses4original footprints
(1.34241e10m²),gains5candidates on existing overlaps; paired observed-volume sum
2.5623969211e16→2.5611156933e16m³. Original no-deep-extrapolation,complete-profile,
pressure/depth and qualified historical ITS-90/PSS78 conventions retained.
Six predeclared original-depth×front/nonfront sample profiles remain complete;
full180month potential-temperature anomaly target RMS differences0.000361–
0.012888K. Deterministic minimum-ID sampling is all southern,not a hemispheric
or extreme-value bound. All-footprint feasibility tests finite T/SP/brackets;
full alternative-product GSW acceptance remains a future linked reconstruction
gate. No complete alternative target or EOF was built. Alternative-H dynamics
cannot consistently be judged against original-H Argo as the same quantity.

**Exactly one recommended next action, not authorized/executed:** a separately
approved B0-matched60month containing-H full/control sensitivity with fully linked
transport,exchange,diffusion,own matched reservoir and reconstructed qualified
Argo target,compared with retained bilinear B0/control on declared common support
and explicit support changes. Justified by localized circulation/exchange
robustness,not expected repair of variance deficits. No longer-history extension
or arbitrary H scaling. MLD climatology/criterion,late-winter definition,depth-
representative currents and structural fixed-layer limitations remain unresolved.

Original preliminary products remain immutable. Separately versioned products
correct area_m2 metadata on original-volume sums to m³ without changing numbers.
Failed initial target-mask argument/log retained; corrected audit reproduces H
exactly. Compact products/two inspected figure families stay below500MB. Final
631tests pass; lint/format/preservation/publication are bound in the local
completion receipt. All45360nonincidental M02-required hashes and same exact six
accounted non-scientific .DS_Store versions verify; old broad inventory is not
claimed passing. All2149sealed L evidence files verify. Exact predecessor and
successor maintained documents are preserved; no old manifest rewritten.

[Final V04-M audit](docs/v04m_fixed_layer_depth_audit.md). Normal explicit-path
commit/push outcome and exact remote SHA reside in the local V04-M completion
receipt. No recommended investigation has started.

## M04 completed — standalone scientific workspace, 25 December 2026

The user confirmed verified M03 USB transfer and local staging deletion.
The complete remaining Globetest checkout, including its original Git history
and local .gitignore modification, was streamed directly to a separate USB
archive, read back and checked against the original. Thirteen original
ERA5, EOF, joint-regression and legacy circulation files moved by
same-filesystem rename; seven sources already had byte-identical local
copies. Current B0/control, Annual24, CNES/E3, both fixed H representations,
Argo T/SP, observation operators and V04-L aggregate context remain local.

With the sibling hidden and USB reads denied, the scientific loaders and
original constant-tracer checks passed, along with 632 Python tests, 77
frontend tests, Ruff and Git integrity checks. Only then was remaining local
Globetest removed, with **17,366,728,704 bytes** of measured immediate storage
recovery. No scientific parameters, numerics or outcomes changed. V04-N
dependencies are available locally; V04-N itself remains unstarted and the
linked geometry and alternative observation target still require their own
scientific gates. See the [M04 report](docs/m04_globetest_retirement.md).

## V04-N completed — controlled fixed winter depth sensitivity, 26 December 2026

The local V04-N dependency gate passed with Globetest retired and the USB
offline. One containing-cell-H full/control pair was run from zero on
1 February 2008 through the January 2013 forcing interval. The original
bilinear B0/control, Annual24 flux maps/PCs, physical constants and
observational source products remain unchanged. The linked alternative
geometry and 180-month target were qualified before integration. Original
O01-T anomalies reproduce within 1.78 × 10⁻¹⁴ K; the primary comparison
intersects to 22,048 original O02 footprints after four alternative losses
and five gains outside the paired original population.

All 240 monthly branch/hemisphere cases and eight bounded refinements passed.
On the fixed original target/operator the containing-cell full model widens
the original-deep variance gap by 1.17% of that gap; the matched deep variance
ratio drops from 13.57% to 12.55%. Excessive persistence improves slightly,
but spatial variance-pattern agreement declines. The finite-window allocation
is consistent with linked exchange/advection changes as the main deep
response; it is not an isolated causal inference. No production replacement
or new sensitivity is authorized. The single recommended next action is an
offline observational evaluation of the existing paired exchange closure in
deep and rapid-obduction regimes. [V04-N report](docs/v04n_fixed_layer_depth_sensitivity.md).

## V04-O — Offline vertical-exchange adequacy, 26 December 2026

The original bilinear-H E3 closure reproduced its exact paired mass and
constant-tracer identities. The 304-cell matched North Atlantic comparison
found 32.00→29.20 Sv mean upward transport (CNES surface to DUACS with
relative shear), and 13.65→11.89 Sv in 122 deep cells. The mean monthly
positive transport for DUACS plus shear is 113.21 Sv, showing a strong
positive-part averaging effect, not an independently measured missing term.
Neither product independently validates absolute transport at fixed H.

At unchanged rates on the qualified V04-A E3 footprint proxy, including the
observed incoming anomaly reduces upward-weighted deep tendency RMS from
0.01527 to 0.00555 K/day and shifts covariance with the layer from −0.005077
to −0.000053 K²/day. This challenges the zero-anomaly thermal approximation,
not the magnitude of the underlying rate. Only three deep rapid footprints
qualify in that thermal subset. No new integrations, production changes,
downloads or archive restores. Retain the reference and qualify one
independent absolute velocity/stratification matchup before developing the
closure further. [V04-O report](docs/v04o_vertical_exchange_adequacy.md).

## V04-O1 — Bounded Oleander eligibility, 27 December 2026

The supplied Oleander subset samples 12 original Atlantic deep E3 cells
on one 2018 trajectory, but no deep <7-day or <30-day cells and no frozen
nearby slower controls. None falls in February 2008–January 2013. Other
deep profiles bracket native H but cannot substitute for the target
populations, and a line cannot validate two-dimensional divergence.
No-go; close the Oleander investigation for this pilot.
[V04-O1 report](docs/v04o1_oleander_eligibility.md).

## V04-P — ECCO fixed-layer feasibility, 27 December 2026

Metadata-only conditional go: native ECCO V4r4 diagnostics and exact
February 2008 boundary snapshots are catalogued (nine objects, 174,931,367
bytes), but the capped PO.DAAC probe returned HTTP 401. No science bytes
were transferred and no numerical pilot ran. Authenticate the frozen
package before evaluating native closure and fixed-H discretisation.
ECCO is a conditional model-assisted benchmark, not independent validation.
[V04-P report](docs/v04p_ecco_feasibility.md).

## V04-P — Numerical ECCO pilot completed

The nine user-supplied native V4r4 granules resolved the metadata-phase
authentication stop. February 2008 fixed-H bookkeeping on 195 subpolar
cells gives fractional-reference RMS heat and volume residuals of
4.72e−5 W/m² and 2.45e−12 m/s. Adjacent staircase choices change
individual transport terms appreciably; small discrete residuals do not
validate a physical midcell cut. GO for a regional model-assisted
comparison, with common anomaly conventions and cut sensitivity. No
additional acquisition or subsequent experiment.
[V04-P report](docs/v04p_ecco_feasibility.md).

## V04-Q1 — Regional ECCO design, 27 December 2026

Freeze February 2008–January 2013 for actual B0/control increments and
common seasonal anomalies. CMR corrects P: no 1 January 2018 endpoint
in either native snapshot family. L common states remain available, not
native monthly arrays. Conditional on Earthdata access and separate Q2
authorization: 354 new objects, 8,438,430,408 payload bytes. No download,
integration, attribution result or change to the reference.
[Design and gates](docs/v04q1_ecco_experimental_design.md).

## V04-Q2a — Native ECCO package verified, 27 December 2026

All 363 frozen Q1 objects retained locally: nine reused, 354 downloaded
(8,438,430,408 science bytes). March 2008 authentication pilot passed;
second pass confirmed every file and catalogue revision. Acquisition only:
no attribution, model change or authority to start Q2b.
[Verification and receipts](docs/v04q2a_ecco_acquisition.md).

## V04-Q2b — Regional native reconstruction, 27 December 2026

All 363 objects reverified offline; February pilot reproduced. All 180
month/cut gates pass on 195 cells. Fractional endpoint regional variance
0.102968 K² versus area mean of local variances 0.171836 K². Spatial
averaging and vertical representation affect compensation; five years
cannot identify feedback. GO for the preregistered comparison, not
authorization. No Q3, model change or download.
[Report and sealed products](docs/v04q2b_ecco_reconstruction.md).

## V04-Q3 — Matched ECCO diagnosis, 28 December 2026

On 120 footprints B0 retains 21.8% of Argo local variance, ECCO 37.3%;
the regional-mean B0 gap is uncertain. Both have positive surface–ocean
covariance. ECCO local reinforcement and B0 relative removal contrasts
do not clear correction sensitivity. No identifiable extension. Recommend
C, V05 with unchanged physics; not initiated.
[Diagnosis and receipt](docs/v04q3_ecco_comparative_diagnosis.md).

## A01 — Historical identity reconciliation, 28 December 2026

**V05 postponed** by user decision, superseding the Q3 scheduling recommendation.
[A01](docs/a01_historical_result_identity.md) confirms F11's missing-B0 substitution
and stale-cache risk in V04-L, with the same selection defect in J2. No historical
substitution detected: native B0 matches its compact product exactly; independent
control, both L differences and Q3 complete endpoints agree within 1e-12 K.
Deep variance gap closure remains 0.852%. Recommendation A: prospective correction
only, not implemented or authorized. No follow-on investigation initiated.
[External findings register](docs/a01_findings.json); other findings not adjudicated.

### 2026-12-28 — A01b: F11 resolved prospectively

The user subsequently authorized [A01b](docs/a01b_case_selection_cache_correction.md).
Both L and J2 now authenticate the requested B phase before reuse; isolated v2
stages require complete, dependency-bound products. Native B0 and both L
difference fields match exactly; zero Q3 violations at 1e-12 K; both baseline
arms match all 16 groups in both studies for the checked statistics. A01
stands. Retired L/J2 inputs still prevent full native rebuilds. No historical
migration, restoration, model run or scientific change. A02 recommended only;
V05 postponed. [Change receipt](runs/a01b/completion.json).

### 2026-12-28 — A02: F10 confirmed; production unchanged

[Dry-face audit](docs/a02_dry_face_connectivity.md): three northern E3
fluxes use a disconnected neighbour. On 12 developed B0 endpoints the
audit-only mask changed 27/36 traces. Area RMS Δadvection was 0.1083% of
original across the core but 66.85% on the six exposed cells. No immediate
or isolated-step O02/Q3 changes. Accumulated effects unknown. Recommendation
C: bounded paired sensitivity after correction; neither action initiated.
F08/F20 context only. F11 remains resolved; V05 postponed.

### 2026-12-28 — A02b: F10 corrected prospectively

[Production verification](docs/a02b_muscl_connectivity_correction.md) supersedes
A02's implementation status only. Wet-pairs v2 removes two northern x and
three y slopes without changing physical transport. All 36 candidate samples
and isolated steps match the A02 reference exactly. Retained executions
remain legacy; accumulated impact pending A02c. F11 remains resolved, F08
and F20 open. No follow-on started; V05 postponed.

### 2026-12-28 — A02c: F10 historical impact bounded for B0

[Paired sensitivity](docs/a02c_connectivity_trajectory_sensitivity.md):
all 60 northern legacy endpoints, retained dense states, tendencies and
budgets matched exactly. Corrected peak 0.00849249 K at the Netherlands
donor; northern core area RMS 6.964e−6 K. Four O02 footprints exceeded
1e−8 K; Q3 changed at roundoff. No change in tested variance conclusions.
Keep legacy results identified; use v2 prospectively. L0, B1 and other
trajectories were not repeated. Recommendation A; no A03/A04/V05 started.

## 2026-12-28 — A03 completed; A04 not started

[Offline decomposition](docs/a03_spatial_temporal_variability.md) on original
legacy states confirms Q3 B0 proxy departure variance retention 5.42%,
94.56% of the local gap in departures (minimum 90.69% across ten omissions),
pooled r .069 and skill −.022 with ambiguous sign. The regional result is
not general. L180 retains 9.39% of mapped subannual power (deep 5.07%).
Prioritise 1–2 and 2–4° fast losses, with 4–8° and slow controls, for A04.
No attribution, operator or production change. V05 remains postponed.

## 2026-12-28 — A04a completed; no historical follow-on started

[Analytical and synthetic audit](docs/a04a_numerical_attenuation.md):
wet-pairs-v2 reproduces the external rings with exact C/NumPy and wet
legacy agreement. At 320 km, 0.1 m/s, 30 days, 40→20 km grid refinement
raises common 80 km contrast power by 52.06% of fine without diffusion
and 45.81% with κ=1000; time changes below 1%. Smooth oblique patch
flags without diffusion, not with it. Signed heat closes despite substantial
half-square loss. F08/F20 supported synthetically, historical importance
unknown. A04b exposure work recommended only. No production changes;
V05 postponed.

## 2026-12-28 — A04b historical exposure

[Report](docs/a04b_historical_numerical_attenuation.md) · [receipt](runs/a04b/completion.json).
Legacy B0 MC internal half-square work was negative at 60/60 endpoints
per hemisphere; net removal 21.11% of prescribed diffusion work overall,
15.21% on Q3 contributors. All 228 independent half-day replays exact.
Both Q3 state and applied source passed the spatial screen. F08/F20
advanced, historical variance attribution still open; F10/F11 unchanged.
Bounded Q3 refinement justified before A05, not authorized or begun.
V05 postponed; no production or historical product change.

## 2026-12-28 — A04c completed: no material February gain

[Report](docs/a04c_regional_spatial_refinement.md) · [receipt](runs/a04c/completion.json).
Both legacy recovery gates passed at 600/900 km. Matched corrected Q90
1°–4° time-mean contrast .0019112523 → .0019102722 K² at 600 km,
12 h linear (−.05131% of fine). All eight primary comparisons negative
and small; week one −2.58%, final week +1.69%. Secondary supports change
the sign, not materiality. Less MC removal accompanied more physical
diffusion work. Outcome B: A05 atmospheric basis/truncation next, not
started. No inference of multiyear recoverable variance, production
change or V05 authorization.

## 2026-12-28 — A05 atmospheric basis and truncation (F05)

[Offline audit](docs/a05_atmospheric_basis_and_truncation.md), base e055c81.
Annual24 retains 91.12/92.94% of pressure variance north/south but
41.57% of O02 combined tendency power and 22.02% of 1°–4° contrast.
P72 raises these to 56.50/35.10%; held skill 33.72→38.52% misses the
5-point gain gate, and supplementary held contrast skill declines.
Joint F72 is target compression. Local filtering does not erase the loss
or measure historical temperature recovery. Outcome B: recommend one
blocked turbulent-slope shrinkage test at fixed P72, not authorized or
started. No production, trajectory, A06 or V05 change.

## 2026-12-28 — A05b regularization (F05)

[Report](docs/a05b_pressure_regularization.md). A05's proposed test is
now complete. All five nested fits chose eigenvalue ridge λ=10. Combined
1°–4° held contrast skill 8.84→16.51% vs P72, but uniform shrinkage
already reaches 15.93%. Local skill 38.52→29.36%, thermal 16.96→14.88%.
Decision D: conflicting objectives. Recommend one constrained inner
selection test with unchanged grid and local/thermal safeguards, not
authorized or begun. No production change; V05 remains deferred.

## 2026-12-28 — A05c constrained regularization (F05)

[Report](docs/a05c_constrained_pressure_regularization.md). Constrained
selection chose M4 λ=1 throughout. P72→Joint held contrast 8.84→16.66%,
local 38.52→38.99%, thermal 16.96→17.58%. Advantage over constrained
uniform ridge only .288 points (<1); just 36.11% combined variance
retained. Outcome C closes this regularization investigation without
production change. Preserve M4 for synthesis; recommend A06 observational
uncertainty only, not begun. V04-R historical visualization and scientific
replay remains planned after the audit series and before deferred V05.

## 2026-12-28 — A06 observational uncertainty (F03)

[Report](docs/a06_observational_uncertainty.md). Outcome A for the historical
mapped target: B0/L0 retained 23.69/24.88% local and 9.49/9.39% fast
variance. Q120 mean/departure 80.46/5.42%; complete cells 79.82/5.08%.
Vertical, calendar and support checks preserve the principal deficits.
Required uncorrelated Q departure error .566 K is not measured; no local
mapping covariance or counts. No attribution to true ocean error, production
change or reopening of A05. Recommend A07 (F04 identification) only, not
authorized or begun. V04-R remains planned after the audit series before
deferred V05.

## 2026-12-28 — A07 air–sea feedback identification (F04)

[Report](docs/a07_air_sea_feedback.md). Outcome B: retain Annual24 as
conditional historical emulation. ERA5 γ=16.07224 reproduced (signed
16.01992); lag, epoch, seasonal and support sensitivity remain. Statistical
SST overlap, not demonstrated double damping. Restoring observed SST lowers
withheld exchange MSE 13.26% but the matched fixed-layer adjustment gains
only .95% and reverses in Q90. No autonomous forcing or causal fixed-layer
coefficient identified. A05–A05c stays closed. Recommend only A08 F06
transport scale/phase, not authorized or begun. V04-R remains planned after
the audits and before deferred V05.

## 2026-12-28 — A08 transport sampling (F06)

[Report](docs/a08_transport_sampling.md). Outcome B. Historical G/G2
reproduced; horizontal/paired projections −.02833/−.03077. On 8° boxes
paired b=.05438 versus −.02209 on identical children, r=.03012; no
material recovery across either origin, time integration or small current
crossings. Exact translation can alias to −.42441, but actual aliasing
is unidentified. Preserve the discrepancy, not a circulation-error claim.
No tuning, new integration or follow-on authorized. Recommend only A09
(F07 incoming water). V04-R remains planned after audits before deferred V05.

## 2026-12-28 — A09 incoming water (F07)

[Outcome B](docs/a09_donor_work.md): prescribed anomalies materially reduce
diagnosed exchange damping at fixed rates in all three five-year blocks.
807.786 of 926.438 Sv supported. B1's +77.40% deep variance closes only
12.15% of the gap; persistence worsens and the A08 mismatch remains.
Shared mapped columns preclude independent validation. Keep zero incoming
anomaly as a named limiting case, not an adequate universal closure.
No change to production or historical results. Recommend only F13 paired
heat–volume reference audit (A10); no subsequent stage authorized or begun.

## 2026-12-28 — A10 heat–volume pairing (F13)

[Outcome B](docs/a10_ecco_pairing.md) qualifies V04-Q2b/Q3 component
attribution, not the reconstructed state. Use native paired temperature
increments for component work: local horizontal −.00235 → −.01258 K²
changes ordering against B0. Net ocean +.00272 → +.00275 K²; the stronger
ECCO surface RMS survives. February dominates correction uncertainty.
H1 and H2 remain unestablished; H3 descriptive. Recommend only the F14
inference audit (A11); no next stage begun or authorized. V04-R follows
audits before deferred V05. No physical change.

## 2026-12-28 — A11 finite records (F14)

[Outcome B](docs/a11_finite_record.md). Original matched variances and
paired accounting reproduce. The local, fast and spatial departure deficits
survive matched calendars. Five annual replicates give descriptive sensitivity,
not calibrated uncertainty: single-year refits average 0.8 times empirical
variance. Even disjoint Argo five-year rank-five subspaces overlap only
.060–.070 on average squared projection. Neither a unique winner nor physical
attribution follows. Fixed-reference positive local A10 margins fail under
refitting. No new integrations, coefficient or historical evidence changes.
Recommend A12 (F09 low-frequency identifiability) only; not begun. Section 8
continues to govern V04-R and deferred V05.

## 2026-12-29 — A12 low-frequency identifiability (F09)

[Outcome B](docs/a12_low_frequency.md). Across 180 matched months L0 retains
9.4% fast, 41.7% interannual and 32.5% slower local mapped variance.
The last figure represents only two bins. Deep control slow retention
1.025 becomes 1.257 after joint calendar and trend fitting. Neither this
near-match nor 479 model-only months establishes decadal skill. Independent
statistical members help precision but cannot extend observation. No changed
operators, generator, coefficient or integration. Recommend remaining-register
review and synthesis only; section 8 retains the replay and future V05 order.

## 29 December 2026 — A13 independent scientific audit register closure

**Outcome B.** The [review](docs/a13_audit_register_closure.md) and [linked dispositions](docs/a13_closure.json) supplement rather than replace A01–A12. The external audit (SHA-256 4d107860b125379d95809caaa34f25387af9c2859f026ed4f88c15900ad3ccde) agrees with all 20 original rows; 19 register versions retain severity and intent. Two software corrections (F10, F11) have bounded historical impact checks, not retroactive application. Six questions answered within scope, seven accepted limitations, three partial (fixed-map oracle, joint support, stationarity), two engineering deferrals. No material synthesis blocker. Keep the mapped fixed-H structural deficit separate from numerical attenuation, feedback identification, mapping error and unvalidated transport or donor physics. Paired work limits ECCO attribution. Two matched slow bins do not validate decadal skill; four independent 250-year members are conditional planning only. No scientific promotion, experiment or parameter change.

A12 publication 661f2e407bb3548787c4e86aa6442f1b371b83ec is the baseline. Local runs/a13/declaration.json binds predecessor identities, before/ preserves both maintained documents and the unchanged register, transitions.json records only state and provenance old/new hashes. See history.json, reconciliation.json, integrity.json and completion.json there for amendments, checks and publication. Retirement and relocation ledgers support historical interpretation, not universal reruns. This dated decision supersedes earlier forward plans, not execution records.

User-approved order (only A13 undertaken here):

1. A13 — Independent scientific audit register closure.
2. A14 — Integrated scientific synthesis and model specification.
3. E01 — Independent repository architecture and engineering audit.
4. E02 — Performance profiling, reference benchmarks and numerical equivalence criteria.
5. E03 — Repository restructuring, consolidation and maintainability.
6. E04 — Computational kernel and simulation performance optimisation.
7. E05 — Storage, checkpointing, restart, headless execution and visualisation interfaces.
8. E06 — Independent engineering verification and acceptance.
9. V04-R — Restoration of the interactive visual simulation and scientifically faithful historical replay.
10. V05 — Stochastic atmospheric forcing development.
11. Subsequent stages — Long integrations, ensembles, scientific analysis and dissertation preparation.

E02–E06 details depend on E01. Prefer direct repository inspection by a second independent fixer, alternatively an independent reviewer coordinated with local Codex. Require measured performance, scientific equivalence and independent acceptance while preserving reference identities, historical reproducibility and experiment traceability. Historical experiments, audit references, engineering equivalence benchmarks and historical V04-R replay retain γ = 16.072239642825945 W m⁻² K⁻¹. Only future V05 intends γ = 16 W m⁻² K⁻¹. Next: A14, not started.

## 29 December 2026 — A14 integrated scientific synthesis and model specification

**Outcome B: ready for independent E01 review with qualifications.** [Synthesis](docs/a14_scientific_synthesis.md) · [Specification](docs/a14_model_specification.md) · [Engineering handoff](docs/a14_engineering_handoff.md) · [Future research](docs/a14_future_research_design.md) · [Index](docs/a14_index.json).

The evaluated target is mapped fixed-winter-layer potential temperature, not global SST. B0 retains 23.69% of Argo A local variance on common extratropical footprints; Q120 departure retention is 5.42% on its separate monthly proxy. Coherence and persistence are excessive. Forcing representation and incoming water matter but do not identify a combined causal share. Two matched slow bins do not validate decadal skill. Keep V02-R numerical recovery, B0 and L0 historical identities separate from prospective wet-pairs-v2; retain fail-closed routing for both. No reference promotion, new run or parameter change. A13 dispositions and roadmap stand; this supersedes only the pending A14 status. Historical/audit/E/replay γ = 16.072239642825945 W m⁻² K⁻¹; intended V05 γ = 16 W m⁻² K⁻¹.

Baseline a5f8800f325dcfa92c7d06794481341ce3f4a556. Local runs/a14/ holds the frozen inventory, before/ copies, evidence.json, two plates, transitions.json (only state and provenance), integrity.json and publication receipt completion.json. No archive restoration; retained summaries need not imply native rerun availability. E01 next, not initiated.
