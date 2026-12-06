# Project state and scientific handover

**Updated:** 6 December 2026. **Inspected source commit:**
`857309cbdfe137950e76641838ee6c194b260eae` (published V04-F;
V04-G offline diagnosis executed from this base with archived phase sources).
This is the maintained entry point for current scientific decisions. Detailed
reports, original acceptance gates, execution archives and integrity manifests
remain authoritative evidence; this summary does not replace or rewrite them.
**Position:** V04-G offline diagnosis completed; no ocean integration or fitted
closure. Large approximate intermediate/deep-H budget mismatches remain, with
material mapping and observational uncertainty. Anomalous geostrophic transport
is a conditional next investigation, not measured residual heating. Annual24,
V02-R and the preserved F72 alternative retain their existing statuses.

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
spatial/directional bins, five-year blocks and limited sensitivities. No V04-H
or V05 began; the engineering800MB storage estimate was exceeded (~1.12GB) with
all original evidence retained and no scientific criterion changed.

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
| Intermediate/deep-H deficit | Demonstrated even with raw atmosphere and prescribed subsurface anomalies; improved forcing alone is insufficient. V04-G finds large approximate observed-state budget mismatch, but material mapping/observation uncertainty prevents unique attribution to transport variability, memory or representation. |
| Persistence/coherence | Demonstrated in both full models and atmosphere-forced controls. Mean circulation/exchange is not their sole origin; monthly prescribed forcing and large thermal inertia are plausible contributors, not uniquely isolated causes. |
| Atmospheric representation | Pressure PCs omit major amplitude/frequency/spatial variability. F72 improves historical capacity and some dynamical amplitude/coherence statistics, but V04-F finds worse observed EOF correspondence, shallow regional excess and unresolved deep-H variability. No reference promotion; missing source variance is not additive temperature variance. |
| Forcing–feedback separation | Raw turbulent exchange overlaps SST feedback; γ is SST-derived. V03-G/H do not support replacing the effective fixed-layer closure. Neither raw targets nor regressions uniquely identify atmosphere-only forcing. |
| Subsurface variability/memory | Omitted base anomalies are appreciable; prescribed source changes response. Inflow mapping is approximate and incomplete; V04-C closures fail joint adequacy. Prescribed Argo fields are not autonomous generated ocean memory or resolved subduction pathways. |
| Time-varying ocean heat transport | Anomalous geostrophic advection of the mean field and/or layer anomalies is a plausible missing mechanism, **not established by existing budgets**. V04-G finds short-coherent residuals associated with currents/fronts, but mean advection enters the residual mechanically. Conditional V04-H needs independent aligned velocity and layer-gradient/error constraints; it has not been executed. |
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
| V04-H | **Conditional next proposal:** aligned anomalous geostrophic velocity/layer-gradient assessment in current/front regimes and resolved monthly-to-interannual scales, with independent observation/mapping uncertainty. Separate authorization required; no automatic data acquisition, integration or mechanism change. |
| V05 | Stochastic atmospheric generation deferred until physical/statistical performance is assessed. No generator fit or synthetic series exists from V04-E. |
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
- Current V04-G read-only verification (potentially expensive hashing; no integration):
  `OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 .venv/bin/python experiments/diagnose_v04g_observed_budget.py verify`.
  It checks exact d306445/857309c predecessor documents and explicit current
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
that lineage with dated supersession notes and research history through V04-G;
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
