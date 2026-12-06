# SST anomaly model: data provenance, processing chains and physical-process methodology

**Project:** Hybrid Statistical–Dynamical Modelling of Global Sea Surface Temperature Anomalies  
**Repository:** [`PrKrD/ssta-model`](https://github.com/PrKrD/ssta-model)  
**Suggested path inside the repository:** `docs/model_data_and_process_provenance.md` (relative links below assume this location)  
**Original source-data audit revision:** `96aef8589d94af5d9ae5a446282dd19f5768009b` (29 November 2026); this is the source audit reference, not a claim that the current branch still points there.  
**Scientific-interpretation correction:** 29 November 2026; checked against A. Czaja's updated notes dated 25 November 2026. This documents missing physics and validation limitations, without changing numerical implementation.  
**PC-Ekman extension:** 29 November 2026; source/implementation findings are recorded in [time_varying_ekman_implementation.md](time_varying_ekman_implementation.md). The original consolidation and all other process descriptions are retained.  
**Ekman mean-gradient extension:** 29 November 2026; Task 2A is now optional and validated as described in §8.1 and [validation](ekman_mean_gradient_forcing.md). Task 2B subsequently adds opt-in paired combined exchange, described in §9.3 and [validation](combined_preview.md).
**Cumulative research-history update:** 5 December 2026, through V04-E; inspected
source commit `d3064450863e37f26c9782d8bd186f9944815a62` (accepted initial handover).
The original audit dates/revisions above remain original provenance, not the
execution dates or source identity of the later experiments.
**Document status:** Principal cumulative research-history, methodological reasoning
and data/process provenance record for preparation of the master's dissertation.
Numerical verification is not observational validation.

## Documentation hierarchy and dated supersession

| Record | Purpose and authority |
|---|---|
| [PROJECT_STATE.md](../PROJECT_STATE.md) | Concise living summary of the current scientific/technical position and next action. |
| This document | Cumulative scientific history: why assumptions/methods were chosen, tested, rejected, retained or deferred; principal dissertation research record. |
| Individual experiment reports | Detailed questions, methods, comparisons, findings, limitations and authoritative acceptance decisions. |
| [Configurations](../configs/) and [source](../src/ssta_model/) | Exact requested settings and implemented behaviour; distinguish opt-in research policies from unchanged application defaults. |
| Execution archives, ledgers and integrity manifests | What actually executed, with input/source fingerprints, accepted month indices, recoveries and verification evidence. Never rewrite these to match later code. |
| Git history | Versioned changes and documentary corrections; publication time is not automatically an experiment's execution date. |

Neither research document overrides the scientific evidence. Read **both** research
documents before substantial research work; update both when completing every
experiment or material methodological change. An experiment is not fully
documented until both reflect its findings and decisions. Routine engineering
without scientific relevance may be covered by a brief note or Git history.

**5 December 2026 clarification:** §§1.1–14 retain the original source-audit,
preview and frozen-baseline methodology as historical lineage. Local supersession
notes below correct statements that would otherwise imply those settings still
define the current research candidate. §§15–25 record the subsequent scientific
sequence through V04-E. The sequence follows experiment/report dependencies;
execution dates not established by those records are not invented.

| Current distinction at this update | Evidence/decision |
|---|---|
| V02-R | Original accepted CNES/E3, annual12, zero-initialized half-day CN/ABA reference; numerically verified, not observationally validated. |
| Annual24 | Current opt-in experimental atmospheric reference from V03-B2; original defaults and V02-R remain preserved. |
| F72 | V04-E's proposed direct joint forcing representation, historically projected from observed heating; not dynamically tested or adopted. |
| Prescribed Argo inflow | V04-B/V04-D diagnostic sensitivity; not autonomous ocean memory or a production closure. |
| Immediate boundary | V04-E complete. V04-F designated next authorized historical comparison, pending detailed definition/execution. This documentation update starts no experiment. |

## 1. Purpose, scope and status

This cumulative document traces model processes and their development from (1) original observations or supplied data, through (2) preprocessing or statistical inference, (3) the equations and numerical operators, and (4) the products actually consumed by the SST model. It also records sign conventions, masks, temporal choices, scientific assumptions, validation and reproducibility limits.

It distinguishes three kinds of statement:

- **Source or method:** a fact documented in an input product, earlier preprocessing procedure or established governing equation.
- **Modelling choice:** a simplified closure, parameter value, boundary condition or numerical approximation selected for this project.
- **Validation status:** what numerical tests establish, as distinct from evidence of agreement with ocean observations.

At the original source-audit/preview stage, the fixed-depth **extratropical fixed-layer temperature-anomaly** preview
has independent controls for atmospheric forcing, Ekman mean-gradient heating,
surface damping, horizontal advection, circulation PC variability, obduction and
diffusion. New viewer defaults enable the four temperature-tendency toggles with
three-day coupling and **mean circulation** (PC velocity anomalies OFF). Historical
PCs still drive atmospheric turbulent forcing and anomalous Ekman-gradient heating. Legacy omitted API fields retain mean circulation, seven-day coupling,
atmospheric forcing on, Ekman heating off and obduction off. A combined path now
uses **the actual horizontal face divergence** for paired net vertical exchange
(§9.3), not an independently prepared pumping-derived coefficient. This is a
numerically verified, provisional coarse closure, not observational validation.
Four five-year regional paint-drop numerical experiments have been completed and pinned (§11.3–11.4); they are **advection-only synthetic tracer tests**, not the complete SST workflow. Sea surface salinity and subsurface-anomaly memory are not current model components. The former full historical baseline and exploratory runs were retired from the active viewer during the November 2026 cleanup, while the underlying methods, configurations and compact evidence were retained.

### 1.1 Original source-audit lineage (not the complete current configuration)

| Model element | Original source or origin | Essential transformations | Runtime quantity | Status |
|---|---|---|---|---|
| Atmospheric forcing | ERA5 monthly MSLP; ERA5 latent and sensible turbulent heat-flux products | MSLP climatology removal → weighted EOFs → 12 standardised PCs per hemisphere → joint spatial regressions of turbulent flux anomalies | `F′_turb(x,y,t)` in W m⁻² | Historical PC reconstruction; **not** newly generated stochastic forcing |
| Surface damping | Supplied spatial SST–turbulent-flux feedback diagnostic (`SST damping.nc`) | Select primary, SST-leading lag-1, turbulent estimate → reliable positive extratropical ocean area-weighted mean | Uniform `γ ≈ 16.1` W m⁻² K⁻¹ (full numerical value preserved in configuration) | Provisional empirical parameter; independence from turbulent regression unverified |
| Fixed mixed-layer depth | de Boyer Montégut (2023) MLD climatology | Maximum valid monthly 1° MLD → ERA5-targeted, mask-aware bilinear remapping, limited polar exception | `H(x,y)` in m | Fixed in time; approximate late-winter maximum |
| Domain, geometry and wet area | ERA5 land–sea fraction, processed valid inputs and January 1979 SST | Ocean `lsm < 0.5`, extratropics, finite H/12 regressions; observed-initialisation intersection; spherical cell areas | Active mask, `A`, `V = AH` | Fixed modelling domain and heat capacity |
| Horizontal diffusion | Parameter choice, not a measured field | Constant `κ` and harmonic face H on spherical grid | `H⁻¹ ∇·(κH∇Θ')` | Implicit finite-volume process |
| Ekman transport/pumping | **Direct** ERA5 eastward/northward turbulent stress, 1979–2025 | Equal-month mean stress → `τ/(ρf)` → spherical divergence | `V_Ek`, `w_Ek`, `V_Ek/H` | Prepared, partial support |
| Geostrophic circulation | Maximenko/Niiler mean dynamic topography, nominal 1992–2002 | cm→m; geostrophic gradients; strict periodic bilinear remapping | `u_geo`, `v_geo` | Prepared, incomplete at source boundaries |
| PC-reconstructed stress variability | The same original NH/SH MSLP PCs; upstream joint annual eastward/northward stress maps, 1979–October 2026 | Slope-only stress anomalies → add direct 1979–2025 mean once → Ekman transport anomalies → native summed coarse faces | Monthly `V_Ek + V′_Ek(t)`; no stochastic PCs | Optional **advection-only** circulation variant; see §7.4 |
| Horizontal anomaly advection | Fixed geostrophic velocity + selected Ekman transport + fixed H | Fixed or monthly mixed-layer circulation → supported shared face volume transports → MUSCL-MC/SSP-RK2 | `−v·∇Θ'` | Implemented; transports **existing** anomalies, with incomplete geographic support |
| Anomalous Ekman transport of mean temperature | Czaja (25 Nov 2026), equation (4), original stress slopes/PCs and 1979–2025 ERA5 SST climatology | Equal mean of all twelve calendar-month climatologies → strict spherical gradient → native area-summed source | `Q'_{\mathrm{Ek}}=−ρₒcₒ V'_{\mathrm{Ek}}·∇\bar\Theta` in W m⁻² | **ON in the pinned Baseline SST and new viewer defaults**; independently switchable. Earlier previews defaulted off; omitted legacy API flags still default off; provisional surface proxy, not measured depth-average; not part of paint drops (§8.1) |
| Subduction/obduction rate | Prepared geostrophic transport divergence and Ekman pumping | `S_geo = −∇·(Hv_geo)`; `S_u = S_geo − w_Ek` | `S_u` in m s⁻¹ | Derived diagnostic; **subduction itself is not an independent prognostic sink** |
| Obduction temperature exchange | `S_u`, H and an assumed subsurface temperature anomaly | `λ_obd = max(−S_u,0)/H`; incoming anomaly set to zero | `−λ_obd Θ'` | Optional **obduction-only** experiment; physical closure unvalidated |
| Initialization and SST-proxy comparison | ERA5 monthly SST | Subtract 1979–2025 calendar-month climatology | Initial January 1979 SST anomaly; later SST reference fields | Reanalysis-based, in-sample retrospective comparison of **different vertical temperature definitions**; not independent forecast validation |

**Native gross versus paired coarse net obduction:** the native-derived diagnostic
and the paired model closure are distinct (§9.3). The latter takes positive and
negative parts **after spatial aggregation of horizontal face transports**.
Unresolved simultaneous upward and downward exchange can cancel within a coarse
cell, so paired net obduction can lose gross exchange represented at native scale.
It must not be interpreted as the same field as native gross obduction.

## 2. Governing equations and conventions

**Prognostic variable:** Following Czaja (25 November 2026, equation (1)), the physical target is the depth-average of temperature over the fixed late-winter layer, not sea surface temperature itself:

\[
\Theta(x,y,t)=\frac{1}{H(x,y)}\int_{-H(x,y)}^0\theta(x,y,z,t)\,dz,
\qquad \Theta'=\Theta-\overline\Theta.
\]

`Θ'` is therefore a **fixed-layer mean temperature anomaly** (K) used as an *SST-anomaly proxy*. It may differ substantially from actual SST, especially in summer when the seasonal surface mixed layer is shallower than fixed `H`; winter surface anomalies are a more physically relevant, though still approximate, observational comparator. The frozen baseline **initialises this fixed-layer proxy using an ERA5 surface SST anomaly**, an explicit approximation, not an observed vertical mean. **5 December 2026 supersession:** V02-R and later controlled ocean experiments initialize exactly zero; the actual calendars are recorded in §§16,18,21–22. `H(x,y)` varies geographically but not in time. The project currently uses `ρₒ = 1025 kg m⁻³` and `cₒ = 3990 J kg⁻¹ K⁻¹`.

The following notes-notation summary lists the implemented tendencies; the paired coarse exchange approximates the notes’ mass-budget principle (see [notation](notation.md)):

\[
\frac{\partial\Theta'}{\partial t}
=\underbrace{\frac{F'_{\mathrm{turb}}-\gamma\Theta'}{\rho_oc_oH}}_{\text{historical turbulent forcing and surface damping}}
+\underbrace{\frac{Q'_{\mathrm{Ek}}}{\rho_oc_oH}}_{\text{optional anomalous Ekman mean-gradient heating}}
+\underbrace{\frac1H\nabla_h\cdot(\kappa H\nabla_h\Theta')}_{\text{horizontal diffusion}}
-\underbrace{\mathbf v\cdot\nabla_h\Theta'}_{\text{horizontal advection}}
-\underbrace{\lambda_{\rm obd}\Theta'}_{\text{selected exchange closure}},
\qquad
\mathbf v=\mathbf v_{\mathrm{geo}}+\frac{\mathbf V_{\mathrm{Ek}}}{H}.
\]

The combined preview and pinned baseline implement these process terms. This
is not a claim of observational validation or identity with Czaja's native
subduction field. Here mean circulation is the notes-aligned baseline; the optional
PC-variable extension replaces it by the time-dependent velocity in §7.4.
The paired coarse exchange uses its own face-consistent coefficient (§9.3), not
an independently substituted native subduction diagnostic. The background remains
a provisional ERA5 surface-temperature proxy (§8.1).

| Symbol | Units | Meaning and sign |
|---|---|---|
| `Θ'` | K | Warm anomaly positive, cold anomaly negative |
| `F′_turb` | W m⁻² | Prescribed **downward-positive** turbulent surface-flux anomaly proxy |
| `Q′_Ek` | W m⁻² | Effective horizontal transport heating, positive warming; not turbulent surface flux |
| `γ` | W m⁻² K⁻¹ | Positive coefficient damps either sign of the modelled fixed-layer temperature anomaly |
| `H` | m | Fixed maximum-month climatological mixed-layer depth |
| `κ` | m² s⁻¹ | Positive horizontal diffusivity |
| `v_geo` | m s⁻¹ | Eastward/northward mean geostrophic current |
| `V_Ek` | m² s⁻¹ | Depth-integrated Ekman transport, eastward/northward components |
| `w_Ek` | m s⁻¹ | Ekman pumping; **positive upward** |
| `S_u` | m s⁻¹ | **Positive downward subduction**; negative upward obduction |
| `λ_obd` | s⁻¹ | Nonnegative coefficient applied only where source exchange is supported |

All temperature tendencies have units K s⁻¹. A zero value must not be confused with a missing or unsupported source value.

### 2.1 Reference-state expansion and optional anomalous Ekman mean-gradient forcing

For `\mathbf v=\overline{\mathbf v}+\mathbf v'_{\mathrm{Ek}}` and `\Theta=\overline\Theta+\Theta'`, expanding the **instantaneous** advective tendency relative to its prescribed reference-state term, `−\overline{\mathbf v}\cdot\nabla_h\overline\Theta`, gives

\[
-\mathbf v\cdot\nabla_h\Theta
+\overline{\mathbf v}\cdot\nabla_h\overline\Theta
=-\overline{\mathbf v}\cdot\nabla_h\Theta'
-\mathbf v'_{\mathrm{Ek}}\cdot\nabla_h\overline\Theta
-\mathbf v'_{\mathrm{Ek}}\cdot\nabla_h\Theta'.
\]

This is an algebraic reference-state expansion, **not exactly a time-mean anomaly equation**: defining the anomaly by subtracting the temporal mean of the full nonlinear advective tendency also subtracts the mean covariance `\overline{\mathbf v'_{\mathrm{Ek}}\cdot\nabla_h\Theta'}`. The **first two terms are first order**; the last is the anomaly–anomaly product, included in the current variable-velocity advection of `Θ'` but omitted by a strictly linearised model. The **middle term was missing** before Task 2A and is now opt-in using the provisional background defined in §8.1: a wind anomaly can create a fixed-layer temperature anomaly by moving water across the climatological horizontal temperature gradient even when `Θ'=0`.

In Czaja's notes (25 November 2026, page 3, equation (4), with the Appendix's heat-budget form), this is represented as anomalous Ekman effective heating

\[
\boxed{Q'_{\mathrm{Ek}}=-\rho_oc_o\,\mathbf V'_{\mathrm{Ek}}\cdot\nabla_h\overline\Theta},
\qquad
\left.\partial_t\Theta'\right|_{Ek,\,mean\ gradient}
=-\frac{\mathbf V'_{\mathrm{Ek}}}{H}\cdot\nabla_h\overline\Theta.
\]

Here `V'_Ek` is m² s⁻¹, `∇\bar\Theta` is K m⁻¹ and `Q'_Ek` is W m⁻², matching the model's downward-positive heating convention. The actual mean **fixed-layer** temperature field has not been observed or validated. Task 2A explicitly substitutes the annual, equal-twelve-month ERA5 surface-temperature climatology as a **provisional proxy**, not summertime SST or a measured depth-average. Its source, strict spherical stencil, support and original-PC perturbation convention are specified in §8.1. The extra W/m² source is added separately from turbulent `F′_turb` to the surface/diffusion solver when enabled; paint drops remain source-free. No temporal-mean nonlinear covariance correction is introduced, and the existing anomaly-advection operator is unchanged.

The fixed-depth conceptual framework is motivated by A. Czaja, *Notes on slab mixed layer heat and salt budgets: long timescales* (updated 25 November 2026), especially its depth-dependent horizontal diffusion and circulation/exchange interpretation. The equations and closure **actually implemented** are the project's documented decisions, not automatically all prescribed by the notes. See [`docs/surface_flux_model.md`](../docs/surface_flux_model.md), [`docs/mean_circulation_preparation.md`](../docs/mean_circulation_preparation.md) and [`docs/obduction_only_implementation.md`](../docs/obduction_only_implementation.md).

## 3. Atmospheric forcing: ERA5 pressure to monthly heat-flux anomaly

### 3.1 Original annual12 raw data and purpose

**5 December 2026 supersession:** this section preserves the original annual12
construction. V03-B/B2 later materialized annual24 in this repository (§18);
V04-E assesses joint forcing EOFs (§23). None is fitted during ocean integration.

The atmospheric statistical model uses two different kinds of ERA5 information:

1. **Mean sea-level pressure (`msl`)** to describe large-scale atmospheric variability using empirical orthogonal functions (EOFs).
2. **Surface latent and sensible turbulent heat-flux mean rates** to estimate the associated spatial heat-flux anomaly patterns by regression.

The atmospheric forcing **does not** use the mean-stress climatology constructed for ocean circulation. Similarly, the original EOF pressure maps are not themselves temperature forcing maps; only the final heat-flux regression coefficients have W m⁻² units.

The retained modern atmospheric predictor and regression sample covers **January 1979–October 2026**, 574 monthly observations. An earlier EOF exercise also analysed the period beginning in 1940, but the SST model's retained forcing uses the **1979-trained** PCs and regressions. The northern and southern EOFs and their fits are independent.

The original upstream workflow is documented in the earlier repository:

- [`globetest/backend/MSLP_EOF.md`](https://github.com/PrKrD/globetest/blob/f3fb7ef74073ab21adeb0b186fdd4b01cc774795/backend/MSLP_EOF.md)
- [`globetest/backend/MSLP_SURFACE_REGRESSION.md`](https://github.com/PrKrD/globetest/blob/f3fb7ef74073ab21adeb0b186fdd4b01cc774795/backend/MSLP_SURFACE_REGRESSION.md)

The current `ssta-model` repository **consumes the already-fitted products** and does not rerun these upstream fits during simulation.

### 3.2 MSLP processing and EOF decomposition

Separate full-longitude pressure domains are selected: **20–90°N** and **90–20°S**, including land. ERA5 `msl` is converted from Pa to hPa where necessary. For each training period and calendar month, a pressure climatology is calculated and subtracted. No detrending, smoothing or spatial cellwise standardisation is applied in the primary EOF fit.

Spatial anomalies are weighted by `sqrt(cos(latitude))` to reflect geographical area before decomposition. The temporal Gram-matrix eigensolver yields twelve leading modes; principal components are normalised to unit **sample standard deviation** (`ddof=1`) over the original training sample. Their time series are dimensionless. Original signs and mode order are preserved, including the documented physical sign convention imposed on PC1; a sign flip must always flip its paired spatial pattern too.

Denote these monthly predictors by `PC_k^N(t)` or `PC_k^S(t)`, `k = 1,…,12`. Each hemisphere has its own twelve-predictor basis; the model does **not** concatenate the two into 24 regressors. Twelve is the original design choice retained in the frozen baseline and V02-R, not proof that all physically relevant atmospheric variance or all named climate modes are captured. EOF rank alone does not establish a NAO, AO, PNA or SAM identity.

### 3.3 Regression target and fitted coefficients

The original regression uses ERA5 **monthly mean-rate** latent and sensible turbulent heat flux, with names such as `avg_slhtf`/`mslhf` and `avg_ishf`/`msshf`, GRIB mean-rate IDs **235034/235033** when applicable. These rates are W m⁻². An accumulated alternative is converted only after its averaging convention and units are checked; a genuine mean rate is **not divided by the number of seconds in a month**. Dates are aligned by calendar year and month, since source and PC timestamps can have different hours.

For each target grid cell, the target is the anomaly from that flux's **own** 12-month climatology. The primary fitting period remains the 574-month predictor period. Latent and sensible contributions constitute **turbulent** rather than full net surface heat flux; shortwave and longwave radiation are not included in the selected runtime forcing product.

A joint least-squares regression estimates twelve spatial slopes for the specified predictor hemisphere:

\[
Q'_{\rm turb}(x,y,t)\approx b(x,y)+\sum_{k=1}^{12}\beta_k(x,y)\,PC_k(t).
\]

The coefficient `β_k` is in **W m⁻² per original training-PC standard deviation**; `b` is a fitted intercept. The full-record regression uses centred predictors and targets, preserves the training PC scale, and distinguishes joint coefficients from individual-mode diagnostic regressions. The original fitting pipeline records fit statistics including R²/RMSE, common sample masks and numerical orthogonality checks. Its spatial target fits are global for each predictor hemisphere; **the SST simulation uses the northern predictor maps in the north and southern maps in the south**, without adding the two fits across overlapping geographical targets.

The project uses the original **year-round joint** turbulent coefficients rather than substituting or averaging four seasonal fits. It does not use the separate feedback-adjusted, net-radiation or alternative regression experiments developed in `globetest`.

### 3.4 Processed products and runtime reconstruction

The supplied original files `Northern Hemisphere PCs.nc`, `Southern Hemisphere PCs.nc`, `NH heat-flux regression.nc` and `SH heat-flux regression.nc` were reorganised into:

- `data/processed/north_pcs.nc` and `south_pcs.nc`, carrying the unchanged `standardized_pc(time,mode)`;
- `data/processed/north_regression.nc` and `south_regression.nc`, carrying the selected `coefficient(mode,latitude,longitude)`.

The preparation checks month continuity, the exact 1–12 mode order, source scaling, the year-round/joint/turbulent labels, predictor sample statistics, hemisphere, spatial coordinates and heat-flux sign. It does not refit, detrend or restandardise these arrays. The compact NetCDFs use lossless compression; the processed manifest records source/product hashes and data selections. Source-file restoration may be needed for a full upstream regeneration: some of the original seven supplied local files were deliberately removed after preprocessing.

The monthly forcing is constructed as

\[
\boxed{F'_{\mathrm{turb}}(x,y,t)=\sum_{k=1}^{12}\beta_k(x,y)PC_k(t)}.
\]

**The original fitted intercept is intentionally omitted**, as are seasonal radiative components and any explicit feedback adjustment. The original 574-month PC means are essentially zero, so the retained sum of slopes times PCs has a near-zero training-period mean; **that does not establish that the omitted heat-flux regression intercept is negligible**. The preparation audit reports its actual value and the resulting offset explicitly. This is a specified model offset policy, not an algebraic identity for arbitrary future samples. With historical PCs prescribed, `F′_turb` is a reproducible historical forcing reconstruction, **not a stochastic realisation sampled during integration**.

For the original annual12 product, [`src/ssta_model/forcing/historical.py`](../src/ssta_model/forcing/historical.py) implements the twelve-term sum via `np.einsum`; [`src/ssta_model/data/model_inputs.py`](../src/ssta_model/data/model_inputs.py), [`data/runtime.py`](../src/ssta_model/data/runtime.py) and [`data/prepare.py`](../src/ssta_model/data/prepare.py) check and prepare its inputs. The forcing is held constant within a forcing month. It is independent of the simulated SST trajectory: no feedback is recalculated as an evolving function of `Θ'` inside `F′_turb`.

**Scientific qualification:** The regression uses **raw turbulent heat-flux anomalies**, which may themselves include a response to observed SST anomalies. Consequently `F′_turb−γΘ'` could partially count temperature feedback twice; the magnitude and even the effective sign of any statistical overlap have **not** been quantified. The historical EOF predictors and flux observations share the regression period. Neither an atmospheric-only causal forcing estimate nor independent out-of-sample prediction has been established. Missing radiative forcing, sea-ice-dependent flux interpretation and overlap with separate damping `γ` remain unresolved. A feedback-adjusted regression target is an *alternative to test*, not an established replacement (§4).

### 3.5 Two branches of the same prescribed atmospheric variability

The existing heat-flux branch remains:

`ERA5 MSLP → monthly anomalies → separate NH/SH EOFs → 12 original standardized PCs → joint turbulent heat-flux maps → F′_turb`.

The new, independently selected wind branch is:

`the same PCs → annual joint eastward/northward stress maps → τ′(month) → direct ERA5 annual mean + τ′ → (V_Ek + V′_Ek(month)) → velocity / native face transports → SST advection`.

The stress branch does not replace, add a second copy of, or retune F′_turb. It uses historical prescribed PCs, not generated stochastic forcing. Each hemisphere uses its own predictor system; the two globally fitted predictions are **never added**. The offline diagnostic branch is `(V_Ek + V′_Ek(month)) → upward pumping → candidate S_u(month)`; it does not change the fixed obduction temperature tendency. Details and provenance are in §7.4.

## 4. Air–sea temperature feedback: supplied damping to uniform gamma

The surface feedback estimate came from the separately supplied `SST damping.nc`, not from the 12-PC regression slopes themselves. Its original spatial `gamma` diagnostic includes alternative cases, lags, target definitions and reliability/quality fields.

The input-preparation procedure selects:

- **case:** `primary`;
- **target:** `turbulent`;
- **lag:** `1` month, with the source convention **SST leads flux at positive lag**;
- **accepted calibration cells:** finite, strictly positive selected gamma, source `reliable == 1`, ERA5 ocean (`lsm < 0.5`), and extratropical cell centres at or beyond ±20°.

The selected values are pooled across the two hemispheres using spherical cell-area weights—not an average of the two hemisphere means—to obtain

\[
\boxed{\gamma=16.072239642825945\ \mathrm{W\,m^{-2}\,K^{-1}}.}
\]

This value is stored in [`configs/surface_damping.toml`](../configs/surface_damping.toml), not reconstructed in the time loop. The area-weighted calibration sample is **not** the simulation mask: H availability, regression-coefficient support, sea-ice criteria and spatial gamma reliability are not separately imposed on every active model cell. The same constant gamma is used across the selected active model domain. The full floating-point value is a **configuration constant**, not an estimate with seventeen meaningful measured digits; use approximately `16.1 W m⁻² K⁻¹` in interpretive prose.

The surface heat-flux feedback is represented as `−γΘ'`, corresponding to the local temperature tendency

\[
\left.\partial_t\Theta'\right|_{\rm air\!−\!sea\ damping}= -\frac{\gamma}{\rho_oc_oH}\Theta'.
\]

The corresponding local surface relaxation timescale is `τ_surf = ρₒcₒH/γ`: deeper H implies slower damping for fixed gamma. Positive gamma damps both positive and negative temperature anomalies.

This is a **provisional empirical effective coefficient**. The original regression target is turbulent heat flux and is not explicitly corrected for SST feedback; their statistical independence is unproven. The empirical damping also does not constitute an observed spatially uniform fundamental property of the ocean. No automatic recalibration occurs when advection or obduction is enabled.

**Historical proposal at the source-audit stage (not then implemented):** With downward-positive turbulent heat flux, a candidate statistical target is `Q'_{turb}+γΘ'_{obs}`, regressed against the same atmospheric PCs and then combined with the explicit model feedback `−γΘ'`. This follows from a provisional decomposition `Q'_{turb}=F′_turb_{atm}−γΘ'_{obs}`. It is **not automatically a correction**: the supplied lagged `γ` must first be checked against the same flux component, sign, reference temperature definition, season, lag, and regression period. The candidate may still be correlated with atmospheric circulation or ocean dynamics. Retain the existing raw-flux regression unchanged as the baseline until controlled comparisons quantify the difference.

**5 December 2026 resolution of the proposal:** V03-G/H completed offline
feedback/temperature-closure assessments (§20). They did not support replacing
the existing closure; no feedback-adjusted ocean experiment or gamma recalibration
was adopted. The historical proposal above is not pending automatic execution.

Primary references: [`data/README.md`](../data/README.md), [`src/ssta_model/data/model_inputs.py`](../src/ssta_model/data/model_inputs.py), [`configs/surface_damping.toml`](../configs/surface_damping.toml).

## 5. Mixed-layer depth and fixed-domain construction

### 5.1 Climatological MLD to fixed H

The depth source is **de Boyer Montégut (2023)**, `mld_dr003_ref10m_v2023.nc`, [DOI:10.17882/91774](https://doi.org/10.17882/91774): a 1° monthly MLD climatology based on a density threshold of **0.03 kg m⁻³ relative to 10 m**. Original coverage flags and `n_obs` diagnostics are retained where available.

For each source-ocean cell, the project forms

\[
H_{\mathrm{source}}(x,y)=\max_{m\in 1\ldots12}\{\mathrm{MLD}_m(x,y):\ \mathrm{finite,positive,valid}\}.
\]

Taking the maximum is the modelling approximation of a fixed **late-winter/deepest-climatological mixed layer**. It is not proof that each location's maximum occurs in a locally defined late-winter month, and H has **no seasonal cycle or prognostic evolution**.

The original first-generation product transferred each 1° source value to its containing ERA5 0.25° cell. The **currently selected** `era5_bilinear` variant instead interpolates that source maximum onto ERA5 ocean targets using periodic, mask-aware bilinear weights: valid positive source-ocean corners contribute and are renormalised; entirely unsupported locations stay missing. There is **no nearest-valid coastal filling or smoothing**. At target centres poleward of ±89.5° only, eligible active cells retain the original containing-cell H, explicitly flagged as a polar exception. This is not the addition of new source resolution.

The selected runtime depth files are:

- `data/processed/north_surface_h_era5_bilinear.nc`;
- `data/processed/south_surface_h_era5_bilinear.nc`.

The loader validates their provenance and **preserves the originally authorised active mask**. Additional finite H created by the new interpolation does not activate additional grid cells. H is the same prescribed fixed field for the control, advection and obduction previews.

### 5.2 ERA5 mask, active domain and cell volumes

The original input/research grid is ERA5's native **0.25° latitude–longitude grid**, with 721 descending latitude centres and 1440 cyclic longitudes from 0 to 359.75°E. The model covers **centres ≥20°N and ≤−20°S**, not the tropical band. A native location is eligible only when the ERA5 land fraction satisfies **`lsm < 0.5`**, H is valid and positive, and all twelve local heat-flux regression coefficients are finite. The observed-initialisation support additionally requires a finite January 1979 ERA5 SST anomaly.

The established native active domain contains **506,881 cells** (232,211 north; 274,670 south), covering approximately **228.207 million km²** under the model area convention. Inactive ocean and source-missing circulation are not interchangeable with land.

Cell areas use spherical coordinate bounds, clipped at the poles:

\[
A_i=R^2\Delta\lambda_i\left|\sin\phi_{N,i}-\sin\phi_{S,i}\right|,
\qquad \mathcal V_i=A_i H_i.
\]

The model's saved area convention uses `R = 6,371,229 m`; historical circulation calculation uses `R = 6,371,000 m`. Both are explicit and should not silently be mixed in a claimed exact common discrete volume budget. `ρₒcₒ𝒱_iΘ'_i` is a cell's anomalous heat content (J).

The exact northern polar row is represented as one area–depth-weighted degree of freedom in the implicit diffusion solve. Longitude wraps; inactive coast and artificial tropical edges have no diffusive exchange.

Primary references: [`docs/h_era5_candidate.md`](../docs/h_era5_candidate.md), [`docs/h_sensitivity.md`](../docs/h_sensitivity.md), [`docs/surface_flux_model.md`](../docs/surface_flux_model.md) and [`src/ssta_model/data/runtime.py`](../src/ssta_model/data/runtime.py).

## 6. Horizontal diffusion: chosen kappa to finite-volume heat exchange

Horizontal diffusion is a **parameterisation of unresolved lateral mixing**, not a velocity field measured by ERA5. The current default is

\[
\boxed{\kappa=1000\ \mathrm{m^2\,s^{-1}}.}
\]

For variable fixed H, the physical tendency is

\[
\left.\frac{\partial\Theta'}{\partial t}\right|_{\rm diff}
=\frac1H\nabla_h\cdot(\kappa H\nabla_h\Theta').
\]

The factor H **inside** the divergence matters: the model transfers horizontally integrated mixed-layer heat, rather than using a bare `κ∇²Θ'` that ignores varying depth. Algebraically (for constant `κ`), the expanded gradient coefficient is `κ∇_hH/H`, with effective advective velocity `v* = −∇_h(κH)/H` (m s⁻¹). **Equation (17) of the updated Czaja notes appears to omit this `1/H` factor** in its stated effective velocity; the implemented conservative divergence-form operator does not inherit that dimensional omission.

The solver uses finite-volume exchanges between neighbouring active cells `i` and `j`. With shared-face length `L_ij`, centre distance `d_ij` and harmonic-mean depth `H_ij^harm`, a positive conductance is

\[
g_{ij}=\kappa H_{ij}^{\rm harm}\frac{L_{ij}}{d_{ij}},
\quad
(L\Theta')_i=\sum_jg_{ij}(\Theta'_i-\Theta'_j).
\]

East–west and north–south lengths/distances use spherical metrics; face exchanges are shared and equal/opposite. There are no diagonal shortcuts or land-crossing links. The resulting graph Laplacian is symmetric, conserves integrated anomaly heat under pure diffusion over a complete closed hemisphere, and is zero on spatially constant temperature.

The original/default implementation integrates surface forcing/damping and diffusion **together** using backward Euler. **5 December 2026 supersession:** the current offline CNES/E3 reference explicitly uses Crank–Nicolson/ABA, not this default (§16); the original derivation below is retained. With `𝒱_i=A_iH_i`, diagonal volume matrix `𝒱=diag(𝒱_i)` and positive Laplacian L, the implicit system in the solver's heat-capacity-scaled units is

\[
\left[\frac{\operatorname{diag}(\mathcal V_i)}{\Delta t}+\frac{\gamma A}{\rho_oc_o}+L\right]\Theta'^{n+1}
=\frac{\operatorname{diag}(\mathcal V_i)}{\Delta t}\Theta'^n+\frac{A F'_{\mathrm{turb}}}{\rho_oc_o}.
\]

The system is solved by conjugate gradient with the documented area scaling and longitude-line block preconditioner. The original model tests symmetry, budgets, uniform fields, coast/seam/polar conditions and solver residuals. The default `γ` and `κ` are not fitted by the diffusion algorithm. `κ=0` and disabled diffusion preserve the earlier independent-cell update.

Primary references: [`docs/surface_flux_model.md`](../docs/surface_flux_model.md), [`src/ssta_model/physics/horizontal_diffusion.py`](../src/ssta_model/physics/horizontal_diffusion.py), [`src/ssta_model/core/diffusion.py`](../src/ssta_model/core/diffusion.py).

## 7. Original mean circulation: two independent upstream branches

**5 December 2026 supersession:** this is the original Maximenko-plus-ERA5
product, still preserved for the frozen baseline/N03 and legacy workflows.
V01-E/F/G and V02-R subsequently established supplied CNES-CLS22/E3 as an opt-in
experimental circulation (§16); no second mean Ekman transport is added.

The circulation product is [`data/processed/mean_circulation_era5_1979_2025.nc`](../data/processed/mean_circulation_era5_1979_2025.nc), SHA-256

`75491b510183ea102b00a9e60b0a2473c32eaae6f344f34ef63f2bba90c21bfd`.

Its geostrophic and Ekman parts have **different original data sources and averaging periods**. Neither is constructed from the SST heat-flux regression PCs.

### 7.1 Direct ERA5 wind stress → mean Ekman transport → pumping

The mean circulation uses original ERA5 **forecast mean-rate** turbulent stress components `avg_iews` (eastward, GRIB 235041) and `avg_inss` (northward, GRIB 235042), both N m⁻². Their recorded `moda` monthly mean-rate semantics mean **no division by 86,400 or by a calendar month's seconds**. These are not ERA5 MSLP-derived PC regressions, and stress is not reconstructed from mean winds.

The selected climatology is the **564 equal-weight months January 1979–December 2025**. At each valid grid point:

\[
\overline\tau_{x,y}=\frac{1}{564}\sum_{m=1}^{564}\tau_{x,y,m}.
\]

Equal-month weighting is deliberate; it differs slightly from duration-weighted averaging. ERA5 has 0.25° native coordinates, so this stress field requires no target-grid interpolation. Missing source values are not silently set to zero.

With Coriolis parameter `f=2Ωsinφ`, `Ω=7.2921×10⁻⁵ s⁻¹`, and `ρₒ=1025 kg m⁻³`, the saved depth-integrated transport is

\[
V_{\mathrm{Ek},x}=\frac{\overline\tau_y}{\rho_o f},\qquad
V_{\mathrm{Ek},y}=-\frac{\overline\tau_x}{\rho_o f},
\]

and positive-upward Ekman pumping is

\[
w_{\mathrm{Ek}}=\frac{\partial_\lambda V_{\mathrm{Ek},x}+\partial_\phi(V_{\mathrm{Ek},y}\cos\phi)}{R\cos\phi}.
\]

These are m² s⁻¹ and m s⁻¹ respectively. Differentiating `τ/f` includes changes in f with latitude; it is not equivalent to blindly dividing a stress curl by constant f. Longitude is cyclic and latitude ordering/metrics are handled explicitly. Transport is restricted to `10°≤|latitude|≤85°`; pumping requires supported neighbours, so support is narrower. Physical land stencils and unsupported ocean are distinguished.

If the Ekman contribution is expressed as a mean mixed-layer velocity, it is \(u_{\mathrm{Ek}}=V_{\mathrm{Ek},x}/H\), \(v_{\mathrm{Ek}}=V_{\mathrm{Ek},y}/H\). This assumes transport distributed uniformly over the fixed H, a deliberate simplification rather than an observed vertical profile.

### 7.2 Maximenko dynamic topography → geostrophic velocity

The geostrophic component comes from the original **Maximenko/Niiler mean dynamic ocean topography** (`Maximenko_dyntopo.nc`), nominally representative of **1992–2002**, on a 0.5° source grid with limited latitude coverage (approximately 66.5°S–77.5°N). Its MDOT is converted from centimetres to metres. The duplicate periodic longitude endpoint is verified and removed before computing cyclic derivatives.

With gravitational acceleration `g=9.81 m s⁻²`, the source geostrophic components are derived from the mean dynamic topography `η`:

\[
u_{\mathrm{geo}}=-\frac{g}{Rf}\,\partial_\phi\eta,
\qquad
v_{\mathrm{geo}}=\frac{g}{Rf\cos\phi}\,\partial_\lambda\eta.
\]

The variables `u_geo`/`v_geo` above are eastward/northward velocity, not the speed magnitude. Source-centre and derivative support must be valid. A mask-aware **strict bilinear interpolation** maps each component to the ERA5 0.25° grid; positive-weight source corners must be finite. Missing components, polar source gaps and open-ocean boundary gaps remain **missing**, without latitude extrapolation or artificial nearest-neighbour velocities. The existing model active domain is not expanded to match the circulation data.

### 7.3 Combination and uncertainty

The model's candidate mean horizontal transport velocity is

\[
\boxed{\mathbf v=\mathbf v_{\mathrm{geo}}+\frac{\mathbf V_{\mathrm{Ek}}}{H}.}
\]

The fixed H, 1979–2025 stress mean and nominal 1992–2002 geostrophic mean are **not coeval**. This produces a defensible simplified diagnostic circulation, not a fully observed, mass-balanced common-period mean flow. Complete native combined velocity is available over approximately **81.07% of active model area**; the additional face/stencil requirements of actual advection reduce coverage further.

Primary references: [`docs/era5_mean_stress_verification.md`](archive/investigations/era5_mean_stress_verification.md), [`docs/mean_circulation_preparation.md`](../docs/mean_circulation_preparation.md), [`src/ssta_model/data/mean_circulation.py`](../src/ssta_model/data/mean_circulation.py), [`src/ssta_model/analysis/circulation.py`](../src/ssta_model/analysis/circulation.py).

### 7.4 Optional PC-reconstructed monthly Ekman circulation

This is a separate circulation configuration, **not a replacement of the fixed mean product**. The complete source manifest is [pc_ekman_sources.json](../configs/pc_ekman_sources.json); execution results and numerical/observational limitations are in [the implementation report](time_varying_ekman_implementation.md).

#### 7.4.1 Original regression products and predictor verification

Six exact files were imported from the older local `globetest` checkout at revision `f3fb7ef74073ab21adeb0b186fdd4b01cc774795`: four `backend/diagnostics/mslp_surface_regression/{northern,southern}_hemisphere/joint/{eastward,northward}_stress.nc` files, and `reports/{north,south}_pc_diagnostics.nc`. They contain 627,416,715 source bytes and now live under ignored `data/raw/atmosphere/mslp_wind_stress_regression/`. They were originally imported under `data/external/mslp_wind_stress_regression/`; the later byte-verified relocation is recorded separately in [the data ledger](data_relocations.json), without rewriting original source manifests. Source/destination SHA-256 and sizes match; existing copies and free space were checked before copying. Upstream files were neither changed nor deleted. No fits were repeated and no other diagnostic directories were imported.

The annual joint files contain `coefficient(mode=1..12,latitude=721,longitude=1440)`, `intercept`, `monthly_climatology(month=1..12,latitude,longitude)`, sample/support and fit-diagnostic maps. These particular coefficient arrays have **no seasonal-fit dimension**. Other seasonal/individual files exist upstream but are not selected. Both hemispheric products predict global targets: NH maps are used only for northern model cells and SH maps only for southern cells. Global predictions are alternatives, not additive ocean components.

Coefficients have units `N m-2 per EOF-training PC SD`; intercepts and climatologies have units N m⁻². Dates are January 1979–October 2026 (574 monthly observations), native quarter-degree coordinates are exact, and attributes explicitly declare joint/primary/native/float64 fitting with complete common samples and original PC scaling. Imported `standardized_pc` values, 1–12 ordering and exact time coordinates match current `north_pcs.nc`/`south_pcs.nc` **bitwise**. This preserves original physical signs and sample-SD units without restandardization, mode reordering or sign adjustment. The upstream `mslp_eof.py`/`mslp_surface_regression.py` and their methodology documents are fingerprinted in the manifest.

The prepared product is a compact pair of mode-dependent **coarse boundary-face volume-flux bases**, not a duplicate full monthly stress archive. The authoritative imported coefficients/intercepts/climatologies remain intact. Preparation is implemented in [data/wind_stress.py](../src/ssta_model/data/wind_stress.py), invoked explicitly by [prepare_pc_ekman.py](../experiments/prepare_pc_ekman.py). After import, previews read only local scientific inputs and do not need the old repository at runtime. Authoritative inputs live outside interactive retention.

#### 7.4.2 Stress anomalies, intercept policy and background period

For the model's own hemisphere h, using the same PCs as the heat branch:

\[
\tau'_{x,h}(t)=\sum_{k=1}^{12}\beta_{x,h,k}PC_{h,k}(t),\qquad
\tau'_{y,h}(t)=\sum_{k=1}^{12}\beta_{y,h,k}PC_{h,k}(t).
\]

The original target was ERA5 stress minus its **574-month calendar-month climatology**. Slopes therefore reconstruct anomalies, not absolute monthly stress. The candidate deliberately retains the heat branch's **slope-only** convention. Intercepts remain preserved and audited; their maximum absolute magnitude over used extratropical targets is at most 1.14×10⁻¹⁶ N m⁻², numerically negligible here. This is a measured result, not an assumption that every regression intercept vanishes.

The physical candidate is

\[
\tau_h(t)=\bar\tau_{ERA5,1979:2025}+\tau'_h(t).
\]

The direct observed mean is added exactly once. No monthly climatology, seasonal intercept, second hemispheric prediction or regression-derived replacement mean is added. The 564-month background and 574-month PC fit have different periods: retained 1979–2025 anomaly means have RMS 0.000149–0.000406 N m⁻² across the four component/hemisphere combinations, while full-fit means are near roundoff. They are not silently recentered. Thus the candidate's shorter-period mean need not equal the original direct mean exactly. It uses an **annual mean background**, not twelve seasonal mean stresses; observed seasonal mean circulation is deliberately absent.

[Wind-stress validation](../src/ssta_model/analysis/wind_stress_validation.py) reads original `avg_iews`/`avg_inss` monthly **mean-rate** fields in place, subtracts the imported matching climatology, and independently reproduces saved fit RMSE/R². It processes storage-aligned spatial tiles, not a global time-by-space cube. These are in-sample diagnostics, with substantial residual variance and no independent predictive-skill claim. Imported sea-ice surface stress values retain their original interpretation; no new open-water filter or physical recalibration is introduced.

#### 7.4.3 Ekman transport, pumping and diagnostic total subduction

The established Rho, Omega and supported Coriolis convention remain:

\[
V_{\mathrm{Ek},x}+V'_{\mathrm{Ek},x}(t)=\frac{\bar\tau_y+\tau'_y(t)}{\rho_o f},\quad
V_{\mathrm{Ek},y}+V'_{\mathrm{Ek},y}(t)=-\frac{\bar\tau_x+\tau'_x(t)}{\rho_o f},\quad
\mathbf v_{\mathrm{Ek}}(t)=[\mathbf V_{\mathrm{Ek}}+\mathbf V'_{\mathrm{Ek}}(t)]/H.
\]

Transport is m² s⁻¹ and velocity m s⁻¹. Mean geostrophy and fixed H are unchanged. The existing 10–85° latitude cutoff, land/missing masks, variable f and supported derivative stencil are reused from [analysis/circulation.py](../src/ssta_model/analysis/circulation.py). No current is extrapolated near the equator, poles or Maximenko limits. Zero reconstructed anomaly recovers the original mean transport and pumping exactly; mean-plus-anomaly algebra holds within documented float64 roundoff, including upward-positive spherical divergence.

For requested diagnostic months only,

\[
w_{\mathrm{Ek}}(t)=\nabla_h\cdot[\mathbf V_{\mathrm{Ek}}+\mathbf V'_{\mathrm{Ek}}(t)],\qquad S_u(t)=S_{\mathrm{geo}}-w_{\mathrm{Ek}}(t).
\]

Pumping is upward-positive; S_u is downward-positive. `diagnose_month` provides these native fields with explicit missing support and a derivative halo at the model edge. **No new lambda is derived or passed to the SST obduction solver.** The saved fixed obduction candidate remains unchanged. Merely inserting a time-dependent pumping-derived sink would not reconcile fixed-H volume continuity, the advection divergence correction, source/halo support, inflow boundary conditions and the assumed incoming reservoir. Those require a separately designed discrete tracer/mass budget; the historical branch rejects coupling to the independent native coefficient. The current paired coarse closure instead shares the actual horizontal faces (§9.3).

#### 7.4.4 Monthly advection transports and numerical boundaries

The optional velocity is fixed geostrophy plus `(mean V_Ek + reconstructed V′_Ek)/H`. This changes how the solver advects **existing** `Θ'` and its gradients; it does **not** construct or apply the anomalous mean-temperature-gradient forcing `−(V′_Ek/H)·∇\bar\Theta` (§2.1). Its depth-integrated native face flux anomalies are computed first, then **summed on the original native boundary faces** into preview faces. Velocity vectors are not averaged and multiplied by coarse H. Because face construction and sums are linear on fixed support, twelve face-basis coefficients can be cached and contracted with the current month's PCs. This is algebraically equivalent to constructing each monthly native transport and summing it, with checked float64 precision.

Common support requires fixed geostrophy, mean Ekman transport, finite original stress coefficients for all twelve modes and both components, H, native faces and complete MUSCL neighbours. Actual imported maps cover every existing mean-flow source cell. All finite face patterns and the 0.5° MUSCL core are identical for all experiment months; support is not guessed or changed seasonally. A mismatch fails preparation rather than becoming zero stress/current. Unsupported SST cells remain active under the original surface/diffusion equation.

Each month constructs a **new** `MaskedMUSCL` numerical object from that month's face fluxes, so signs, CFL subcycling, correction and boundary topology use the actual flow. The existing MC reconstruction, SSP-RK2, CFL limit, seven-day surface-then-advection coupling and monthly constant heat forcing remain. The monthly velocity is held constant within its calendar month. Refinement is documented separately; monthly velocity updates do not establish temporal convergence.

Prescribed tracer inflow still comes from a parameter-compatible no-advection control with identical heat forcing, gamma/kappa, initialization, grid, H, calendar and coupling. New runs retain float64 monthly `control_boundary` states plus a source/kernel/parameter/software identity, allowing the variable case to use exactly the mean case's boundary trajectory. Older float32-only controls are not promoted to exact float64 inflow. This remains an external tracer-inflow approximation, not globally closed circulation or independently evolved unsupported water.

Implementation: [interactive_preview.py](../src/ssta_model/interactive_preview.py), [core/preview.py](../src/ssta_model/core/preview.py) and the unchanged [masked advection kernel](../src/ssta_model/physics/masked_advection.py). Derived face inputs live under ignored `data/processed/pc_ekman/<identity>/`; monthly SST results use the existing checked API/display format. Source and numerical identities include the circulation choice and imported/derived hashes, preventing fixed/variable cache confusion. The API accepts `ekman_forcing="mean"` by default for backward compatibility or `"pc"` for horizontal-advection previews. **Historical UI setting at the PC-Ekman extension: selected advection default `"pc"`** (superseded by the mean-circulation defaults described in §1 and §14; the current offline candidate keeps variable Ekman advection OFF); the stored experiment metadata records the actual choice. Static, current history epoch, process choices and retention remain intact.

## 8. Horizontal temperature advection: circulation to supported numerical fluxes

Implemented horizontal advection transports fixed-layer **temperature-anomaly gradients** along the selected flow: fixed mean (available) or mean geostrophy plus mean and PC-reconstructed monthly Ekman variability (optional, §7.4):

\[
\left.\frac{\partial\Theta'}{\partial t}\right|_{\rm adv}
=-\mathbf v\cdot\nabla_h\Theta'.
\]

The `0.5°` preview now allows advection independently or paired with net obduction (§9.3); atmospheric heat, Ekman heating, damping and diffusion can each be isolated. Paint drops retain their original source-free behaviour. It uses the prepared velocity and the existing active ocean, rather than integrating a full ocean circulation model. **The PC-variable preview applies `−v′_Ek·∇\bar\Theta` only when the new opt-in flag is enabled** (§8.1); paint drops intentionally remain transport of a prescribed initial anomaly with no continuing sources (§2.1).

On each active cell `i`, let `𝒱_i=A_iH_i` (m³) and `F_if` (m³ s⁻¹) be an **outward-positive** face volume transport. Each shared internal face is calculated once from the supported depth-integrated circulation. With `q_f` the reconstructed face-side anomaly, the advection discretisation uses

\[
\boxed{\mathcal V_i\frac{d\Theta'_i}{dt}\bigg|_{\rm adv}
=-\sum_fF_{if}(q_f-\Theta'_i)
=-\sum_fF_{if}q_f+\Theta'_i\sum_fF_{if}.}
\]

The second term is the **transport-divergence correction** needed to represent `−v·∇Θ'` and preserve a spatially constant anomaly even for locally divergent prescribed horizontal transport. **It is not a separately evaluated subduction or obduction exchange.** Because the flow may diverge, the advection-only equation does not guarantee conservation of `Σ𝒱_iΘ'_i` in all open/divergent situations; the discrete boundary flux and divergence-correction ledger must balance instead.

The selected spatial scheme is **MUSCL reconstruction with a monotonised-central (MC) slope limiter** and **two-stage SSP-RK2** time integration. A missing stencil near a supported-core boundary falls back to first-order reconstruction rather than inventing neighbouring data. Subcycling enforces `Δt·max_i Σ_f |F_if|/𝒱_i ≤ 0.25`; all RK stages are checked for boundedness and budget closure. A compiled C implementation is an optional acceleration of the same kernel; it is not a different physical model. Earlier synthetic Gaussian, sharp-patch, periodic-seam, constant-tracer and real-circulation pilots validate numerical behaviour **within their tested settings**, not the source currents' physical accuracy.

For the interactive preview, the **active SST domain remains entire**, but MUSCL advection operates only where currents, faces, active children and a required exterior support ring are valid. Its applied coverage is approximately **60.32% of northern and 79.78% of southern active area** on 0.5°, compared with **66.13%/83.62%** on the earlier native scheme. Unsupported active cells continue to receive surface forcing/damping and diffusion; they must not be called physically stagnant ocean.

An important numerical boundary approximation is **parameter-matched control inflow**: a no-advection run on the same coarse grid, forcing, `γ`, `κ` and calendar first supplies monthly endpoint anomalies. These are interpolated to advection RK stage times to prescribe exterior inflow. This avoids reusing an inconsistent old-parameter baseline, but the exterior does **not** evolve in response to incoming/outgoing advected anomalies. Artificial support boundaries are neither real coastlines nor a globally closed ocean domain.

The standard coupled advection preview uses surface/diffusion followed by advection in a **Lie split** with equal calendar-month pieces no longer than seven days. The much shorter internal advection CFL substeps ensure transport stability but do not themselves remove operator-splitting error. The coarse preview is for exploration; it can smooth fronts, merge small connected wet features, and cancel unresolved counterflows.

Primary references: [`docs/advection_scheme_comparison.md`](archive/investigations/advection_scheme_comparison.md), [`docs/global_muscl_advection_pilot.md`](archive/investigations/global_muscl_advection_pilot.md), [`docs/interactive_sst_preview.md`](../docs/interactive_sst_preview.md), [`src/ssta_model/physics/masked_advection.py`](../src/ssta_model/physics/masked_advection.py).

### 8.1 Optional anomalous Ekman mean-temperature-gradient forcing (Task 2A)

The separately reconstructed horizontal heating is

\[
Q'_{\mathrm{Ek}}=-\rho_oc_o\mathbf V'_{\mathrm{Ek}}\cdot\nabla_h\overline\Theta,
\qquad
\left.\partial_t\Theta'\right|_{\rm Ek,mean}=\frac{Q'_{\mathrm{Ek}}}{\rho_oc_oH}.
\]

`overlineTheta` is the **provisional ERA5 surface-temperature proxy for fixed-layer
mean temperature**, not a measured depth-average. It is the equally weighted
mean of all twelve `sst_climatology` calendar months in the existing north/south
ERA5 SSTA products, using their documented 1979–2025 reference. All twelve values
must be finite. No observations, circulation or H are regenerated.

On the native 0.25° spherical grid, the scalar gradient is
`(1/(R cosφ) ∂/∂λ, 1/R ∂/∂φ)` in K/m, with cyclic centred longitude and centred
latitude differences using signed coordinate spacing. Centre plus all four
neighbours must be finite ocean; latitude domain edges and exact poles are
unsupported. The existing Ekman 10–85° transport cutoff is retained. Gradients
are never extrapolated through missing ocean or land. Support is independent
of missing geostrophy; it is a local heating source, not an extension of the
MUSCL advection core.

The original twelve annual joint stress slopes and original NH/SH PCs form
\(V'_{\mathrm{Ek},x}=\tau'_y/(\rho_o f)\) and \(V'_{\mathrm{Ek},y}=-\tau'_x/(\rho_o f)\). Neither mean transport, intercept nor
climatological stress enters this additional term. Twelve W/m² coefficient
maps are precomputed and contracted with each calendar month's PCs. They are
held fixed within that month. H division occurs once in the existing implicit
surface/diffusion equation, not in the W/m² maps. This adds movement across the
**background** temperature gradient; the unchanged MUSCL operator continues
moving the **anomaly** gradient, so the source is not counted there again.

Each coarse coefficient is `Σ_supported A_native Q_native / Σ_active A_native`.
This conserves supported heat input without expanding partial coastal support
onto an entire coarse tile. Source coefficients remain NaN where unavailable;
`ekman_mean_gradient_support_fraction`, native masks/gradients and source hashes
are retained. The solver explicitly omits unavailable contributions while keeping
the original active cells. Omission is **not measured zero heating**.

The preview/API flag `ekman_mean_gradient` defaults to false for legacy requests;
the new viewer selects it explicitly. Task 2B safely removes the former PC-
advection-only restriction: heating retains its original historical PC wind
anomalies independently of circulation selection, advection or obduction.
The matched no-advection inflow control uses identical **total** forcing,
including this source when enabled; enabled controls cannot reuse an old
control without it. Result and control identities include the flag and prepared
source identity. Budgets record `atmospheric_forcing_J` and
`ekman_mean_gradient_J` separately, alongside damping, diffusion, external
advection flux and divergence correction. January is initialization, without
an integrated source; February is the first forced month.

Implementation: [scalar physics](../src/ssta_model/physics/ekman_mean_gradient.py),
[source preparation](../src/ssta_model/data/ekman_mean_gradient.py),
[coupling](../src/ssta_model/core/coupling.py), and
[paired validation](ekman_mean_gradient_forcing.md). This remains the same separately tested source; Task 2B now also applies it
in the paired combined workflow without changing its proxy or coefficients.

## 9. Subduction, obduction and subsurface-anomaly closure

### 9.1 Mean rate derivation

**Subduction/obduction rates are not independent observational measurements.** They are diagnostic quantities calculated from the same fixed geostrophic circulation, Ekman transport and H already described. The model first forms shared native geostrophic face transports from `H u_geo`/`H v_geo` and calculates their finite-volume horizontal divergence:

\[
S_{\mathrm{geo}}=-\nabla_h\cdot(H\mathbf v_{\mathrm{geo}}).
\]

The prepared total rate is

\[
\boxed{S_u=S_{\mathrm{geo}}-w_{\mathrm{Ek}}
=-w_{\mathrm{Ek}}-\nabla_h\cdot(H\mathbf v_{\mathrm{geo}}).}
\]

**Positive `S_u` is downward subduction (water leaving the mixed layer); negative `S_u` is upward obduction (water entering it).** The Ekman pumping contribution is counted once here; Ekman horizontal transport is **not** also inserted into the geostrophic divergence term in this preparation. The original product stores `w_Ek`, `S_geo`, `S_u`, `H`, current components, independent support flags and diagnostics, all with native SI units.

For shared geostrophic faces, land contact receives no-through-land transport; missing open-ocean source data and artificial domain edges remain **unknown**, not zero flux. The resulting total `S_u` is valid over about **78.74% of active native area**, or **321,622 native active cells**. Some extreme rates occur near sharp H gradients and missing geostrophic-source support. Their size and conservation residuals are verified numerically; **their physical realism is not established**.

### 9.2 Obduction-only temperature exchange

**5 December 2026 qualification:** this legacy native-derived obduction-only
operator is distinct from paired coarse exchange (§9.3). V04-A/B later added
observational base anomalies and a prescribed-source sensitivity (§21), without
creating a prognostic interior layer or accepting a memory closure.

The exchange closure introduces a separate unknown subsurface anomaly `Θ'_b`. Under the **original zero-incoming-anomaly assumption**, still retained for the self-contained reference:

- subducted water leaving the layer carries the layer's anomaly, and its export gives no additional local temperature change after the appropriate mixed-layer mass bookkeeping;
- water entering through obduction has **zero temperature anomaly** relative to the climatology: `Θ'_b=0`.

The resulting local obduction-only tendency is

\[
\left.\partial_t\Theta'\right|_{\rm obd}
=\frac{S_u}{H}(\Theta'-\Theta'_b)
=-\lambda_{\rm obd}\Theta',
\quad\boxed{\lambda_{\rm obd}=\frac{\max(-S_u,0)}{H}.}
\]

The equivalent surface damping coefficient is

\[
\Gamma_{\rm obd}=\rho_oc_oH\lambda_{\rm obd}
=\rho_oc_o\max(-S_u,0)
\quad[\mathrm{W\,m^{-2}\,K^{-1}}].
\]

This is **not** water entering at 0°C. It is a hypothetical reservoir whose *anomaly* is zero. The sink damps warm anomalies downward and relaxes cold anomalies upward toward zero; its *signed heat-content tendency* need not always be negative. It cannot reproduce stored subsurface anomalies or re-emergence.

For the coarse preview, the original inflow strength is integrated before deriving the coefficient:

\[
A_c=\sum_iA_i,\qquad V_c=\sum_iA_iH_i,\qquad
\boxed{\lambda_c=\frac{\sum_iA_i\max(-S_{u,i},0)}{V_c}.}
\]

This conserves `ΣVλ` for a block-uniform anomaly over **fully supported** native children. Importantly, taking the negative part *after averaging signed S_u* would cancel opposing inflow and outflow and is **not** the implemented closure. Every active native child must have valid source exchange for that entire coarse cell's coefficient to be supported. An unsupported model cell retains original surface/diffusion physics, with **no applied exchange**, while the physical coefficient remains NaN—not a measured zero.

The supported coarse area is about **77.29%** of the active model area. Valid physical zero-obduction cells are recorded separately from positive-obduction and unsupported cells. The strongest native positive `λ` corresponds to about **3.87 days**, and the strongest coarse positive value to about **5.89 days**, rates short enough to warrant temporal accuracy checks.

Numerically, `DiffusionStepper` adds the nonnegative `𝒱_i λ_i` contribution to the implicit matrix diagonal. It is evaluated with the new temperature **jointly** with forcing, surface damping and horizontal diffusion—not as a new explicit stiff step. This ensures numerical stability for strong positive λ and allows a separate obduction heat-budget ledger.

However, the established **seven-day backward-Euler default is not quantitatively converged at fast hotspots**. A February seven-/three-/one-day audit found a global **0.002368 K RMS** difference in the *matched obduction-minus-control response* between seven and one day, while maximum local response differences were larger. Well-supported interior regions generated about **91.97% of the measured quadratic exchange sink** in that one-month audit, so the widespread damping cannot be dismissed as only a few source-edge artifacts. The report recommends **at most one day for the next quantitative obduction comparison**, while maintaining seven days as the then-current exploratory UI default. Task 2B uses three days for its new complete workflow, still exploratory and not a replacement for quantitative one-day convergence.

The zero-reservoir closure substantially reduced spatial SST anomaly variance in the earlier two-year experiment and slightly worsened global ERA5 RMSE. Neither this hindcast result nor excellent solver budget closure proves the physical closure is adequate.

**Legacy separation:** the independently prepared subduction diagnostic uses
geostrophic divergence and pumping, whereas advection uses actual total-flow
coarse faces. These remain different operators and supports. Task 2B now enables
a separate paired combined path (§9.3), deriving vertical exchange directly from
those same horizontal faces instead of inserting the legacy damping alongside
advection. The old obduction-only evidence remains an isolated-closure study.

Primary references: [`docs/mean_circulation_preparation.md`](../docs/mean_circulation_preparation.md), [`docs/obduction_only_implementation.md`](../docs/obduction_only_implementation.md), [`docs/obduction_sensitivity_and_timestep_audit.md`](../docs/obduction_sensitivity_and_timestep_audit.md), [`src/ssta_model/data/obduction.py`](../src/ssta_model/data/obduction.py).

### 9.3 Paired coarse-face net exchange (Task 2B)

The combined path uses exactly the actual monthly `MaskedMUSCL.divergence`,
including valid prescribed-open-boundary faces and known-zero land faces:

\[
D_i=\sum_f F_{if},\quad S_{u,i}=-D_i/A_i,\quad
B_{up,i}=\max(D_i,0),\quad B_{down,i}=\max(-D_i,0),\quad
\lambda_{obd,i}=B_{up,i}/(A_iH_i).
\]

`D=Bup−Bdown` cellwise and `ΣD=Σ_open F_outward`; the vertical inward transport
is `Bup−Bdown`, balancing outward horizontal volume. Both use m³/s. Thus D>0
means upward obduction (Su<0); D<0 is downward departure, with no separate
local temperature relaxation. For the same instantaneous state and face tracer,

\[
-\sum_fF_{if}(\Theta'_f-\Theta'_i)+B_{up,i}(\Theta'_b-\Theta'_i)
=-\sum_fF_{if}\Theta'_f+B_{up,i}\Theta'_b-B_{down,i}\Theta'_i.
\]

`Θ′_b=0` means zero **subsurface temperature anomaly**, not absolute temperature.
The right-hand conservative form and left-hand gradient/exchange form are
independently tested. No independently estimated pumping-derived lambda is
inserted in this combined path. The native-derived legacy mean obduction-only
maps, code and evidence remain unchanged and available explicitly.

Only the existing complete MUSCL core receives paired exchange. All other active
cells retain their independently selected source/damping/diffusion evolution;
exchange maps remain NaN there, never measured zero. Zero land fluxes, unsupported
ocean and open core boundaries retain their existing meanings. Monthly maps
save Su, D, Bup, Bdown, lambda, support and boundary-adjacency flags. A new month's
PC faces update both advection and exchange, with no change to H or core.

**Approximation:** positive/negative parts are taken after coarse face summation.
Unresolved simultaneous upward/downward exchanges can cancel within each coarse
cell during spatial aggregation. The resulting **net coarse-cell closure can lose
native gross exchange**; it is not equivalent to native-derived gross obduction. Rates
near artificial core edges are separately diagnosed and are not observations.

The implicit surface/diffusion/exchange stage precedes unchanged MUSCL-MC/SSP-RK2
advection, CFL≤0.25. Each stage keeps its own heat ledger, because it evaluates
tracer at a different split time; instantaneous algebra does not imply exact
stagewise cancellation. The whole-step budget includes turbulent heating, Ekman
heating, damping, diffusion, obduction, external tracer flux and actual RK
horizontal divergence correction, all in joules. Existing residual tolerances
are unchanged. New viewer runs use ≤3-day coupling after a real February 1/3/7-
day check; strong local exchange remains temporally sensitive. The monthly
control uses identical heating/damping/diffusion/coupling, with advection and
obduction both off, for prescribed inflow. Heating choices enter control identity.

API requests may select `obduction_scheme="paired"` explicitly. An omitted scheme
resolves to paired for combined or PC-variable obduction, and to legacy for mean
obduction-only. Explicit legacy+advection or legacy+PC-obduction is rejected. New
viewer requests always choose paired. `atmospheric_forcing` independently defaults
to true; `ekman_forcing="mean"` retains mean circulation, not zero transport.
The numerical kernels remain independent of API/frontend code. Details and
first full-run evidence: [combined preview](combined_preview.md).

## 10. Historical SST initialization and retrospective comparison

**5 December 2026 supersession:** ERA5 initialization below describes the original
historical/frozen baseline, not the zero-initialized V02-R or later experiments.
O01/O01-T/O02 subsequently supplied the qualified fixed-layer comparator (§17);
SST remains a surface proxy and fixed background-gradient input.

The original ERA5 monthly `sst` source covers January 1940–October 2026 on the 0.25° grid. It is converted or retained in kelvin, and a separate **1979–2025 calendar-month climatology** is computed for each location: 47 complete years per month where data are valid. SST anomalies are

\[
\Theta'_{\rm ERA5}(x,y,t)=SST(x,y,t)-\overline{SST}_{m(t),1979:2025}(x,y).
\]

There is no detrending, smoothing, missing-value zero fill or temporal rescaling. The processed products are `data/processed/north_era5_ssta.nc` and `south_era5_ssta.nc`, with source metadata in `era5_ssta_manifest.json`. The original SST observation source has a 1940 onset, but **the original historical model series starts in 1979** because its atmospheric PC/regression sample begins there.

The original historical/frozen-baseline state starts from the **January 1979 ERA5 SST anomaly**. By the project's explicit convention, this initialization is assigned the boundary at **1 February 1979**; the first integrated forcing month is February. A model state labelled December 1980 is the endpoint at **1 January 1981**. The historical definition has 574 calendar states (January 1979–October 2026) and 573 integrations; the interactive preview has 24 states (January 1979–December 1980) and 23 integrations. All months use actual Gregorian lengths; forcing is monthly piecewise constant.

In that ERA5-initialized workflow, only the **first** observed SSTA field enters the model state. Later ERA5 anomalies serve as a **reanalysis-based retrospective SST-proxy reference** and are not assimilated or nudged. The simulated temperature is a full-depth fixed-layer mean but ERA5 `sst` refers to the surface. In particular, year-round or summertime skill against SST is **not a like-for-like evaluation of the prognostic variable**. Prefer winter SST comparisons as the primary surface-based check, still qualified by the fixed-H approximation; a true year-round evaluation would require a fixed-layer observational temperature estimate or justified observation operator. Metrics use common finite support and explicit area weights as documented; the model's **interval-end** temperature is compared against ERA5's **calendar-month mean**, a further temporal mismatch. The forcing regressions and verification SST are derived from related historical/reanalysis sources, and the EOF/regression sample includes the verification period; this is **not independent forecast skill**.

Primary references: [`docs/era5_comparison.md`](../docs/era5_comparison.md), [`src/ssta_model/data/era5.py`](../src/ssta_model/data/era5.py), [`src/ssta_model/data/runtime.py`](../src/ssta_model/data/runtime.py).

## 11. Integration architecture, coarse preview and visualisation

### 11.1 Historical preview/API feature matrix

**5 December 2026 scope correction:** this matrix records preview/default
features, not the later research policy. CNES/E3, annual24 and half-day CN/ABA
are explicit experiment selections; they did not silently change API defaults.
The protected baseline/N03 and archived S02–S04 are separate from disposable runs.

| Configuration | Forcing `F′_turb` | Air–sea damping `γ` | Diffusion `κ` | Advection | Obduction |
|---|---|---|---|---|---|
| Control | On | On | On | Off | Off |
| Variable-Ekman advection (optional) | On | On | On | Monthly PC-Ekman anomaly + same mean/geostrophy | Off |
| Mean-Ekman advection (**viewer and legacy API circulation default**) | Same | Same | Same | Fixed mean | Off |
| PC-advection + mean-gradient heating (opt-in) | `F′_turb + Q′_Ek`, separate budgets | Same | Same | Monthly PC-Ekman + mean/geostrophy | Off |
| Obduction only | On | On | On | Off | On |
| Combined paired workflow (new viewer defaults) | `F′_turb + Q′_Ek`, independently switched | On | On | Fixed mean geostrophy + mean Ekman | Same-face net upward exchange |

The process switches are model features; the **surface-only source/damping/diffusion** baseline is a useful comparison, not evidence that all omitted ocean mechanisms vanish physically.

For the interactive preview, forcing, damping, diffusion and optional obduction are solved in the same implicit step. Advection is split as a subsequent explicit MUSCL process. Legacy API splitting/coupling defaults remain seven days; new viewer requests explicitly use three days, with finer CFL transport substeps inside them. The two-year interactive window is fixed and not suitable by itself for decadal/interdecadal spectral inference. Old long-history experimental outputs were retired; their code and tracked evidence remain.

### 11.2 Coarsening from native 0.25° to solver 0.5°

The interactive solver does **not** simply select every second native centre. It builds coarse active wet area and volume as

\[
A_c=\sum_{i\in c}A_i,\quad V_c=\sum_{i\in c}A_iH_i,\quad H_c=V_c/A_c.
\]

Observed initial anomalies are volume weighted, atmospheric regression coefficients are active-area weighted, supported coarse horizontal face transports sum native face transports, and H-dependent diffusion conductances use the prepared conservative face graph and coarse geometry. Physical zero, inactive land and unsupported circulation have different meanings; connected fine-scale water bodies can become merged within a coarse block.

The existing Cesium display grid is **another geometrical object**, with 128,762 retained tiles and centres offset from the solver's 0.5° cells. Simulation variables are transferred to the unchanged display geometry using spherical area-overlap weights, including dateline wrapping and coast masks. Display values and saturation limits do not alter model state. The permanent **Static** mode exposes H, model/ocean fractions, velocity availability, preview MUSCL core, obduction supported/known-zero/positive masks, equivalent damping, mean circulation speed and signed total subduction; masks are labelled by their denominators. Static requires no monthly simulation output. Source-derived diagnostics are described as displayed on the 0.5° viewer grid; the redundant native-core choice is hidden without altering its scientific asset. Completed previews show Model SSTA only with playback and no Dataset selector. Comparisons, matched controls and budgets remain stored unchanged. The fast-preview interface now exposes the seven independent controls in scientific tendency order. Combined requests require paired face-divergence exchange, while old mean obduction-only requests retain the legacy closure. New viewer defaults and legacy API defaults are documented separately.

The viewer history was reset on 29 November 2026. Old generated experiment cubes were removed, while source/processed products, numerical methods and scientific reports were preserved. Static remains the default; new control/advection/obduction runs appear after successful validated completion. **No historical baseline simulation is required to open Static or execute a current parameter-matched preview.**

Primary references: [`docs/interactive_sst_preview.md`](../docs/interactive_sst_preview.md), [`docs/experiment_reset_and_static_viewer.md`](../docs/experiment_reset_and_static_viewer.md), [`src/ssta_model/data/preview.py`](../src/ssta_model/data/preview.py), [`src/ssta_model/data/static_viewer.py`](../src/ssta_model/data/static_viewer.py).

### 11.3 Atlantic paint-drop numerical validation

The original **📌 Atlantic Paint Drop**, one of four completed pinned regional tests, prescribes a synthetic +1 K square
inside 38–42°N, 42–38°W, zero elsewhere on active ocean, once at 1 February 1979.
A deterministic nearest-centre rule verifies all 64 cells plus a 2° surrounding
buffer on the existing MUSCL core; exact cells and wet area are recorded. It is a
numerical transport marker, not observed warming or a new physical process.
The original mean geostrophy, direct mean Ekman transport and fixed H are retained;
original standardized historical PCs add monthly Ekman anomalies from February
1979 through January 1984. No fit or circulation preparation is repeated. Surface
forcing/damping, diffusion, vertical exchange and ERA5 initialization are disabled.

The unmodified MUSCL–MC/SSP-RK2 temperature-gradient operator retains
`𝒱_i dΘ_i/dt = −Σ_f F_if(Θ_f − Θ_i)`. Integrated anomaly-content change equals
negative external outward tracer transport plus the divergence correction;
conservation applies only to closed nondivergent flow. Incoming supported-core
open-boundary anomaly is zero, outgoing transport leaves naturally, and physical
land flux remains zero. Unsupported ocean is not land and keeps its zero initial
background. The disconnected southern zero background is an exact invariant.

Continuous integration ends on 1 February 1984 (1,826 days), saving the initial
state, every seven days and exact endpoint: **262 snapshots**. Actual Gregorian
month boundaries determine PC updates. Source/product/code hashes, PC calendar,
initial cells, float64 integration, CFL, budgets, spread and runtime are recorded
in compact ignored JSON alongside compressed solver states and display frames.
A pre-run short timestep refinement converges; all 262 display-frame hashes
matched a repeat execution. Final peak is approximately **0.167605 K**; the anomaly
spreads and some leaves the supported core. Relative integrated budget residual
is below 10⁻¹⁵ and CFL remains below 0.25. Decay/spreading are not counteracted by
reinjection, physical diffusion, amplitude rescaling or recentering.

Midpoint percentiles are recorded at 30 July 1981 (nearest true midpoint
2 August 1981). Sparse p98 ≈5.8×10⁻¹⁰ K is unsuitable for an absolute tracer
reference, so all frames use the same sequential 0–1 K scale. Ordinary SST
previews instead use model-only midpoint p2–p98, with symmetric zero-centred
limits and a documented display-only fallback for degenerate percentiles. This
read-only viewing policy changes no model values. See the [viewer instructions](../frontend/README.md).
The former two 90-day demonstrations are locally archived as prior evidence;
only the five-year variable-Ekman **Atlantic** case is pinned for that region, alongside three other regional cases (§11.4). Native grid/H/source
provenance elsewhere in this document remains unchanged.


### 11.4 Regional expansion and read-only numerical audit

The verified five-year Atlantic files and registration are preserved unchanged.
The same advection-only driver adds North Pacific, South Atlantic and Southern
Indian cases, each 1 February 1979–1 February 1984, with the same 262 snapshots,
zero incoming anomaly, CFL ≤0.25, fixed H and original MUSCL–MC/SSP-RK2 kernel.
NH PCs drive North Pacific; SH PCs separately drive the two southern cases.
No predictor systems are summed and no scientific source products are regenerated.
Nearest-target patch selection uses spherical distance, deterministic tie-breaking,
a fixed 4° centre-selection window and an unchanged 2° complete support buffer.
All three predeclared targets passed. The exact **selected parent footprints** are:

| Region | Latitude bounds (°N) | Longitude bounds (°E) | Five-year peak (K) |
| --- | --- | --- | --- |
| Atlantic | 37.875 to 41.875 | −42.125 to −38.125 | 0.167605 |
| North Pacific | 37.875 to 41.875 | −162.125 to −158.125 | 0.221238 |
| South Atlantic | −41.875 to −37.875 | −17.125 to −13.125 | 0.188004 |
| Southern Indian | −46.875 to −42.875 | 82.875 to 86.875 | 0.074526 |

These grouped-cell edges differ from nominal centre-selection windows by 0.125°;
wet area and exact initial cell lists, not a nominal rectangle area, define the
anomaly. Original Atlantic metadata is not edited to hide this distinction.
All integration is float64; generated outputs remain protected and ignored.

The read-only audit verifies all saved hashes and computes every frame's area
above 0.5/0.1/0.01/0.001 K, separate positive-anomaly area/volume spherical-vector
centroids and great-circle spreads, content, cumulative export/correction and
budget residual. Longitude is circular; centroids between widely separated lobes
are not parcel trajectories. The original stored diagnostics used arithmetic
latitude with circular longitude; the audit uses a 3D vector convention, so broad
southern plumes have different reported centres without any field being changed.
Weak/ambiguous centroid flags and their numerical
criteria are recorded. Initial distance to the nearest open core face is about
754/1137/1807/835 km respectively. Native ERA5 land-centre proximity is reported
separately; grid-index distances are not kilometres or along-current travel paths.
Masks distinguish real land, inactive ocean, support/stencil fringes and the
geographic extratropical fringe. No missing current is filled.

Boundary export accounts for **12.31%, ≈0%, 0.0201%, 47.58%** of net content
loss in the above regional order; the remainder is the signed divergence
correction. Equivalently, export is 10.35%, ≈0%, 0.0174%, 41.77% of each initial
content. These are `K m³` budget fractions, not physical heat-loss or numerical
mixing estimates. Appreciable (≥0.001 K) saved boundary contact appears by
18 October 1979 in Atlantic and 19 June 1980 in Southern Indian. North Pacific
has negligible export; South Atlantic exports weak tails without reaching that
boundary-amplitude threshold at saved times. Total export is exact RK quadrature;
its geographical/type split cannot be uniquely recovered from the original saved
weekly states. Initial content differs by wet area and H, so raw regional losses
must not be compared as mixing rates. Core coverage is 60.32% of NH and 79.78% of
SH active area. Maximum saved relative budget residual is below 6.8×10⁻¹³, against
the unchanged 10⁻¹⁰ gate; this certifies accounting, not spatial accuracy.

Thirty-day Atlantic/South Atlantic CFL refinement (.25 → .125) gives signal-union
area RMS differences ≈3.19×10⁻⁶ / 3.43×10⁻⁶ K, decreasing further at .0625.
Seven-day 0.5° versus native 0.25° comparisons give ≈0.02864 / 0.02563 K on the
signal union. Initial native wet children reproduce the same physical coarse
footprints; native evolution is restricted to children of the coarse core,
transport sums match to roundoff, and comparisons aggregate with volume weights.
The differences combine spatial truncation, unresolved flow/stretching and coarse
transport/divergence approximations; they are not a unique numerical diffusivity.
Closed analytic translation benchmarks independently show Gaussian RMS reduction
0.03822 → 0.01278 K under 0.5° → 0.25° refinement while conserving content.
No full five-year resolution convergence or observational validation is claimed.
The model is stable and useful for continued numerical investigation; incomplete
coverage, absorbing open boundaries and spatial sensitivity remain material
limitations before physically consistent combined-model development.

Reproduce regional generation/verification and the four figures through the
[viewer instructions](../frontend/README.md). Detailed evidence is in ignored
`runs/paint_drop_audit/` JSON/CSV, including exact source/execution hashes. No long
historical SST run, circulation preparation or production physics change is made.


## 12. Numerical verification, scientific verification and reproducibility

**Numerical verification already established in the repository** includes: pressure-PC and regression metadata/scale checks; forcing reconstruction; fixed-H/mask and periodic-grid checks; conservative spherical diffusion; constant-tracer and sharp-front MUSCL tests; shared-face circulation budgets; missing-data support semantics; obduction unit/sign/implicit heat budgets; calendar endpoints; caching and output-integrity checks. These are testable properties of the specified implementation, **not independent demonstrations that its physical closures or source fields are realistic**.

**Scientific checks identified at the original source-audit stage:**
The list is retained as motivation. §§15–24 identify the later completed tests,
negative findings and questions that remain open; it is not a claim those studies
are all still unperformed.

- Surface forcing: compare reconstructed turbulent-flux variance, seasonal patterns and residuals with actual ERA5 targets; document variance explained and whether raw flux regressions retain SST-dependent feedback. The original upstream fit diagnostics are retained in the older repository or its saved products, not reproduced automatically by the current runtime.
- Surface damping: examine sensitivity to provisional `γ`, its statistical overlap with flux forcing, uniform versus regionally varying feedback and sea ice.
- Fixed H: examine source uncertainty, strongest gradients, partial coastal support, bilinear remap effects and whether maximum-month climatology is a defensible late-winter proxy.
- Diffusion: isolate `κ` sensitivity and numerical/spatial convergence; diffusion guarantees a discrete budget but cannot establish the right physical eddy diffusivity.
- Mean circulation: distinguish direct ERA5 mean stress from EOF stress anomalies, noncoeval MDT and wind periods, source-support losses and potentially unrealistic local divergence/subduction.
- Advection: **completed** four five-year regional isolated-anomaly paint-drop runs and their read-only budget audit (§11.3–11.4), including Atlantic and the two southern cases with appreciable artificial-boundary effects. Short CFL refinement and seven-day native/coarse comparisons are completed; **five-year spatial convergence, physical current validation and boundary independence are not established**. The distinct anomalous Ekman mean-gradient forcing is now optional with an explicitly provisional surface proxy (§2.1, §8.1); its numerical verification is not fixed-layer observational validation.
- Obduction: one-/three-/seven-day convergence, sensitivity to strong H gradients/source edges, and the zero-subsurface-anomaly assumption. Numerical convergence does not establish subsurface memory or feedback independence.
- Combined advection/obduction: Task 2B implements and numerically tests the shared-face net-exchange closure (§9.3). Native gross exchange, boundary independence, long-term behaviour and physical validity remain unresolved.
- ERA5 verification: prioritise winter SST as a qualified surface proxy for the fixed-layer variable, treat summer/year-round comparisons as exploratory, preserve retrospective/in-sample qualifications, distinguish interval-end model states from monthly ERA5 means and account for finite circulation coverage.

### 12.1 Reproducibility boundaries

- The current source and configured model behaviour can be reproduced from `ssta-model` **with the required locally preserved processed data**. Those NetCDFs are Git-ignored and are not contained in a plain Git checkout.
- The **upstream EOF and heat-flux regression fitting code** belongs to the older [`globetest`](https://github.com/PrKrD/globetest) workflow. The original input pipeline prepares and validates **supplied** annual12 products. Later V03-B/B2 code recovers/materializes selected annual24 fits offline (§18); runtime ocean integration still performs no fitting. Original upstream input files and detailed extraction/retrieval metadata may need restoration for a completely fresh end-to-end reconstruction; hash records and fitting scripts help identify them.
- The original wind-stress and MDT preparation used specified source NetCDFs from the older workspace and will require those exact data to reproduce its NetCDF bitwise. The saved mean-circulation product is an authoritative **prepared model input**, protected from cleanup.
- Run manifests record input hashes, code and configuration identity and numerical settings. Large old generated SST cubes were retired in the Static/history reset, so reproducing some older pilot diagnostics may first require a costly historical baseline regeneration. They are not runtime prerequisites of the current fast preview.
- All results should cite the **actual Git revision and processed-source hashes used**; this document's audit revision is a reference point, not an assumption that later edits are identical.

### 12.2 Document/code reading order

**Current entry point (5 December 2026):** read [PROJECT_STATE.md](../PROJECT_STATE.md)
and this cumulative record first, then the relevant experiment report, exact
configuration, implemented operator and execution evidence. The original
source-methodology reading sequence below remains useful historical context.

1. [`data/README.md`](../data/README.md) and [`docs/surface_flux_model.md`](../docs/surface_flux_model.md): original supplied inputs, surface forcing, damping, H, masks and diffusion.
2. [`globetest MSLP EOF guide`](https://github.com/PrKrD/globetest/blob/f3fb7ef74073ab21adeb0b186fdd4b01cc774795/backend/MSLP_EOF.md) and [`surface regression guide`](https://github.com/PrKrD/globetest/blob/f3fb7ef74073ab21adeb0b186fdd4b01cc774795/backend/MSLP_SURFACE_REGRESSION.md): upstream statistical construction.
3. [`docs/era5_comparison.md`](../docs/era5_comparison.md): observed SST preprocessing, initial condition, diagnostic metrics and time alignment.
4. [`docs/h_era5_candidate.md`](../docs/h_era5_candidate.md): selected bilinear H and preserved active domain.
5. [`docs/era5_mean_stress_verification.md`](archive/investigations/era5_mean_stress_verification.md) and [`docs/mean_circulation_preparation.md`](../docs/mean_circulation_preparation.md): ERA5 stress, Maximenko currents, Ekman pumping, geostrophic subduction and total S_u.
6. [`docs/advection_scheme_comparison.md`](archive/investigations/advection_scheme_comparison.md), [`docs/global_muscl_advection_pilot.md`](archive/investigations/global_muscl_advection_pilot.md) and [`docs/interactive_sst_preview.md`](../docs/interactive_sst_preview.md): transported temperatures, face budgets, numerical integration and coarse preview boundary policies.
7. [`docs/obduction_only_implementation.md`](../docs/obduction_only_implementation.md) and [`docs/obduction_sensitivity_and_timestep_audit.md`](../docs/obduction_sensitivity_and_timestep_audit.md): vertical exchange closure, numerical accuracy and physical sensitivity.
8. [`docs/architecture.md`](../docs/architecture.md) and [`docs/experiment_reset_and_static_viewer.md`](../docs/experiment_reset_and_static_viewer.md): code organisation, current supported modes, static fields and removal of older experiment history.

## 13. Historical open decisions at the source-audit stage

**5 December 2026 dated supersession:** these were the questions that motivated
the subsequent sequence. Several have since been investigated without resolving
physical adequacy (§§15–24). A prognostic second layer/seasonal-H extension is
excluded by current user decisions; prescribed inflow has been tested, statistical
memory rejected, and stochastic work deferred. Consult §24 for current questions.

1. **Atmospheric forcing:** Is a historical twelve-PC turbulent heat-flux proxy adequate for decadal variability, and how should independent stochastic PC variability eventually be generated and validated? This extension is **not implemented**.
2. **Air–sea damping:** Can the empirical gamma be interpreted independently of the unadjusted flux regression and explicit ocean exchange? Do not assume this is resolved by fitting a smaller gamma to SST skill.
3. **H and unresolved mixing:** How sensitive are persistence and spatial patterns to fixed maximum-month H, depth gradients, and constant `κ`?
4. **Anomalous Ekman mean-gradient forcing:** Task 2A now tests `−(V′_Ek/H)·∇\bar\Theta` separately from anomaly transport and turbulent regression using a provisional annual ERA5 surface proxy (§8.1). A defensible observed **fixed-layer** background and its supported gradients still require validation. The reference-state/strict-temporal-mean distinction in §2.1 remains.
5. **Advection support:** The four regional five-year paint drops and numerical audit are **completed** (§11.3–11.4), but do not establish basinwide physical skill or five-year spatial convergence. How sensitive are full SST runs to incomplete mean-current coverage, prescribed matched-control inflow and coarse-flow transport?
6. **Vertical exchange:** Can a zero-anomaly subsurface reservoir be justified for interannual/decadal variability, given that it discards re-emergence and memory? An optional prognostic or prescribed subsurface anomaly is **future work**, not the present model.
7. **Combining circulation processes:** What compatible discrete continuity/temperature budget avoids double counting Ekman and vertical exchange and respects artificial boundaries? A deliberately provisional complete workflow should still pass dimensional, constant-state, finite-value and discrete-budget tests; the current paired combined workflow is numerically verified (§9.3), with provisional physical closure and boundary limitations; extending it requires further sensitivity tests.
8. **Validation target and time span:** Start with qualified winter SST and fixed-layer-versus-surface uncertainty, then extend a reproducible combined workflow beyond the two-year interactive preview and analyse persistence, variance, regional evolution, autocorrelation and spectra. Year-round ERA5 SST is an exploratory proxy until an observation operator or fixed-layer reference is justified.

**Historical source-audit conclusion:** The project has a defensible, traceable *implemented* statistical–dynamical system, but different pieces of the data chain have different provenance and levels of physical validation. Task 2B now supplies the **first end-to-end, budget-consistent paired combined workflow**, using explicitly provisional closures rather than asserting high SST skill. Its provisionally implemented anomalous Ekman mean-gradient forcing, fixed-layer/SST observation mismatch and possible raw-flux/damping overlap must be specified and tested rather than hidden. A reproducible initial combined run can then serve as the baseline for systematic physical and numerical improvements.


## 14. Permanent five-year notes-aligned baseline (Task 3)

The exact tracked [baseline configuration](../configs/baseline_sst.toml) and
[validated results/methods](baseline_sst.md) define **📌 Baseline SST** separately
from disposable two-year previews. Atmospheric turbulent and Task 2A anomalous
Ekman mean-gradient heating are ON and driven by all original historical PCs;
gamma=16.072239642825945 W/(m² K), fixed bilinear H, kappa=1000 m²/s, horizontal
advection and paired obduction are ON; circulation variability is **OFF**.
Only velocity/paired exchange use fixed mean geostrophy+mean Ekman flow; turning
off PC velocity does not turn off either historical-PC heating source.

There are 61 monthly states: observed January 1979 initialization at 1 February
1979 plus 60 integrations February 1979–January 1984, ending 1 February 1984.
The original three-day coupling, CFL≤0.25, MUSCL-MC/SSP-RK2 and backward-Euler
operators/tolerances are unchanged. The zero subsurface value is an anomaly.
This is **notes-aligned, not exact native mean subduction**: its exchange is the
same supported coarse mean face-divergence net closure of §9.3, not a replacement
of that closure with the independently prepared native field. The annual ERA5
surface-temperature gradient remains a provisional fixed-layer proxy.

Float64 scientific/control states, 61 float32 viewer frames, exact configurations,
original input hashes (including external stress fits), software/execution and
publication identities, monthly individual heat/volume ledgers, retrospective
comparison fields and compact diagnostics are sealed under
`runs/pinned_experiments/baseline_sst/`. Existing pins and two-year results remain
unchanged. The registry, clear namespace and no-overwrite driver protect this
package; restart never requires integrating it again. New previews retain their
24-state default, and all current parameter choices remain available independently.

Monthly statistics, four established ocean boxes, raw mean-series autocorrelations
and descriptive AR(1) persistence, and all-month/winter ERA5 metrics are retained.
DJF north/JJA south comparisons exclude initialization. Fixed-layer versus
surface and interval-end versus monthly-mean mismatches, historical in-sample
fitting, short duration, three-day temporal sensitivity, artificial boundaries
and incomplete currents remain limitations. Results were not used to tune any
parameter, and no long historical extension or stochastic forcing was attempted.

## Notation alignment

The [canonical symbol reference](notation.md) is checked against the actual
25 November PDF, including its Eq. (8) heat-flux scaling omission and Eq. (17)
effective-velocity omission. Czaja’s general atmospheric \(F'\) includes effects
absent from our turbulent-only \(F'_{\mathrm{turb}}\). Historical PCs continue
driving both prescribed heat sources even in mean-circulation baseline runs;
PC-variable advection is a project extension. Code/data identifiers and all saved
scientific metadata remain unchanged.

## 15. From SST-proxy experiments to a fixed-layer research programme

**Entry added 5 December 2026; chronological synthesis through V04-E.** The
question evolved from reproducing SST anomalies to understanding variability of
Czaja's fixed late-winter layer. The historical project title remains unchanged,
but summer SST and fixed-layer temperature are not interchangeable targets.
The notes motivate mean circulation and atmospheric variability as interpretable
sources of long-timescale upper-ocean variability; they do not prescribe every
closure, numerical policy or empirical forcing choice implemented here.

The original [frozen baseline](baseline_sst.md) established a reproducible
February1979–January1984 mean-circulation experiment, with ERA5 January1979
initialization, original annual12 forcing and a matched boundary control. It
was preserved rather than repeatedly changed to improve skill. The S sequence
asked whether replacing deficient model-field transport by the same operator
acting on historical SST could restore variability:

| Stage and motivation | Evidence and decision |
|---|---|
| [S01](s01_transport_tendencies.md): compare transport tendencies on simulated and historical anomalies | Large differences justified a controlled diagnostic, not a physically observed transport replacement. |
| [S02](s02_historical_transport.md): prescribe historical advection/exchange sources | Three five-year sensitivities increased variance but worsened ERA5 agreement; local extremes reached 42.05/52.14 K. Energy closure did not establish physical credibility. |
| [S03](s03_historical_transport_audit.md): explain those extremes before new physics | No invalidating unit/calendar/replacement error; persistent prescribed sources, artificial inflow and loss of responsive transport explained the behaviour. Original sources were preserved. |
| [S04](s04_blended_advection.md): retain prognostic transport while adding empirical historical advection | None of the tested positive weights improved global/requested-basin RMSE. Three-day versus one-day local discrepancy reached **0.664456 K** at α=0.50 despite small domain RMS; no optimal weight adopted. |
| [S05](s05_boundary_consistency.md): test boundary-consistent historical sources | Source correction verified, but local timestep/solver gates prevented five-year runs. Close this historical-advection sequence; do not interpret its halted experiment as a completed boundary-only comparison. |

These negative results redirected effort toward numerical reliability, correct
observational quantity and the original forcing/closure assumptions, rather than
fitting a blend to SST variance. ERA5 was both input and retrospective comparator;
none of S01–S05 established independent predictive skill. Their scientific states,
source evidence and failed gates remain protected even where viewer entries were
retired.

[N01](n01_numerical_convergence.md) then quantified local timestep error in the
original prognostic baseline. [N02](n02_higher_order_coupling.md) found three-day
Crank–Nicolson/A–B–A a better tested accuracy/cost policy than backward-Euler/Lie,
while retaining CN's non-L-stable stiff-mode limitation and finite references.
[N03](n03_refined_baseline.md) ran the continuous refined baseline and its own
matched control: pooled variance changed only0.20%, local temporal amplitude
ratio0.4087→0.4094, and global ERA5 agreement slightly worsened. Thus numerical
refinement did not explain the major variability deficit.
[N04](n04_extended_coupling.md) rejected all tested longer intervals under the
retained criteria. These three-day recommendations apply to the old baseline,
not automatically to the subsequently changed circulation/initial conditions.

## 16. Circulation, paired exchange and the accepted V02-R reference

[V01](v01_transport_verification.md) verified conservative diffusion, actual
shared-face transport and paired exchange accounting. Heat conservation and
constant-state tests establish mathematical consistency of represented operators,
not physical validation of source currents, artificial reservoirs or ventilation.
The native theoretical relation Sᵤ=−∇h·(H vgeo+V̄Ek) remains distinct from taking
positive/negative parts of **coarse net face divergence**. Missing native gross
exchange is a physical representation limitation, not a bookkeeping error.

[V01-E](v01e_modern_circulation.md) inspected the supplied CNES-CLS2022 product:
[data/raw/mdt_cnes_cls22_global.nc](../data/raw/mdt_cnes_cls22_global.nc), supplied
mean geostrophic u/v on0.125° centres,1993–2012 reference period, representative
2003 label. It is not the Mediterranean/Black Sea hybrid. Its `err_u/v` units
say metres despite velocity-error names: they were not silently converted into
velocity error bars. This source improved coverage relative to Maximenko, but
stronger/coastal exchange and depth representativeness remained uncertain.
[V01-F](v01f_circulation_consistency.md) separated geostrophic velocity divergence,
flow across varying H and mean Ekman divergence on the actual shared faces.
E3 complete-known-face support was computationally feasible without filling
unknown ocean velocities; it relocated rather than eliminated artificial edges.

[V01-G](v01g_expanded_cnes_transport.md) implemented CNES/E3 explicitly and failed
the original local accuracy gate. [V01-G2](v01g2_targeted_convergence.md) accepted
quarter-day CN/ABA for demanding signed perturbations; [V01-G3](v01g3_zero_initialized_policy.md)
provisionally supported one day for a zero-start early window. The developed-state
[V02](v02_fixed_layer_baseline.md) check subsequently failed after13 continuous
months. The remaining47 months were not run; that decision remains failed.

[V02-R](v02r_fixed_layer_baseline.md) recovered the scientific objective with a
new uninterrupted half-day trajectory and its own same-policy control, not a
splice of accepted and failed policies. Its [configuration](../configs/v02r_fixed_layer_baseline.toml)
retains original annual12 forcing, CNES/E3 mean circulation, fixed H,
γ=16.072239642825945 W/(m² K), κ=1000 m²/s, ρₒ=1025 kg/m³, cₒ=3990 J/(kg K),
zero incoming subsurface anomaly and variable Ekman advection OFF. Both start
exactly zero on1February1979 and finish1February1984:60 calendar intervals,
61 monthly states. E3 covers92.630156% of the unchanged active physical area.

The accepted policy is CN/ABA, maximum0.5day, MUSCL–MC/SSP-RK2, CFL≤0.25,
CG rtol1e−14. A is advection, B the implicit source/damping/diffusion/exchange
operator; actual CN old/new stage averages enter source/heat accounting.
Bounded early/developed quarter-day comparisons retain RMS≤0.005 K,
area-weighted p99≤0.01 K and local max≤0.05 K, at each declared scope/date.
Original absolute/relative physical guards remain; no tolerance relaxation,
clipping or filtering justified acceptance. CN is not universally converged,
quarter-day is finite, and these tests do not establish multidecadal accuracy.

Artificial inflow uses physical-time interpolation of the experiment's own
float64 control trajectory. The independently evolving unsupported prognostic
cell is **not** that external reservoir. Mean-flow plus paired exchange obeys
§9.3; subduction exports the existing anomaly without a second gradient-form
sink. H remains fixed: no seasonal entrainment, extra prognostic temperature or
vertical turbulence closure was introduced. Numerical acceptance made V02-R the
original experimental reference, not an observationally validated ocean model.

## 17. Data continuity and fixed-layer observational evaluation

No later sensitivity silently replaced the original H, coastline or native
physical volumes. H is the maximum valid monthly de Boyer Montégut2023 MLD,
1° climatology with density threshold0.03kg/m³ from10m, mapped using the selected
ERA5-targeted bilinear/polar convention (§5). The release year is not an assumed
observation year. Original native0.25° physical areas/volumes aggregate to nominal
0.5° computational geometry; observational aggregation is a separate operator.

Later acquired/supplied files and qualified products are traced in their reports:

| Source and transformation | Reproducible evidence and limitation |
|---|---|
| Original ERA5 monthly atmospheric sources, Jan1979–Oct2026 | Pressure and turbulent/stress file paths in [V03-B config](../configs/v03b_expanded_seasonal_forcing.toml); `msl`, `avg_slhtf`, `avg_ishf`, `avg_iews`, `avg_inss`. Downward-positive heat mean rates W/m² and stress N/m², not accumulated energy. Mean circulation/background retain their distinct1979–2025 references. |
| Supplied RG2019 temperature and salinity, Jan2004–Dec2018 | [O01](o01_argo_fixed_layer_observations.md), [O01-T](o01t_argo_potential_temperature.md): original [T](../data/raw/RG_ArgoClim_Temperature_2019.nc)/[SP](../data/raw/RG_ArgoClim_Salinity_2019.nc),180 monthly1° maps,58 levels2.5–1975dbar. No extension download or fine-grid observational interpolation. |
| Source-temperature layer product O01 | Exact native-H overlap/volume integration, including documented shallow extension and valid vertical interpolation. Calendar subtraction verified; thermodynamic convention not certified as potential temperature. Execution success did not remove that qualification. |
| O01-T potential-temperature candidate | Under qualified historical mean+anomaly ITS-90 in-situ/PSS78 interpretation: `SA_from_SP`, then `pt0_from_t` at0dbar **before** native-H integration; float64, strict missing/invalid support. Not Conservative Temperature or unconditional provider certification. |
| Current observational comparator | [Potential-temperature product](../data/processed/argo_fixed_layer/potential_temperature/argo_fixed_layer_potential_temperature.nc), unchanged [O01 geometry/operator](../runs/scientific_analysis/o01_argo_fixed_layer_observations/).22,052 common footprints, no original coverage lost. |

O01-T absolute correction RMS is0.00943K; deseasonalized anomaly correction
RMS0.0002516K and area-mean local variance change−0.09382%. The small anomaly
sensitivity supports the qualified candidate, not a universal observational error
bound. The original flagged sub-freezing mapped estimate and uncertain provider
thermodynamic convention remain documented. Salinity is used for conversion,
not as a newly prognostic salinity model. Historical raw-file-removal statements
in original setup guidance must not be read as an inventory of these later inputs.
No source-download/acquisition dates are inferred from filenames or Git dates.

[O02](o02_statistical_evaluation.md), [config](../configs/o02_statistical_evaluation.toml),
established like-quantity **statistical** evaluation: integrate Argo over native H,
apply the same physical-volume operator to model states, then use active-overlap
**area** weights for statistics. Monthly mapped observations and model interval
endpoints still differ temporally. Primary local variance/EOFs remove each
footprint's own window temporal mean, use population1/N, and do not detrend or
standardize each cell. Local variance, pooled space–time variance and variance
of the single regional-mean series are reported separately. The original pair
selections, distance/direction bins, regions and observed EOF basis are reused
subsequently; that basis includes evaluation dates and is not a held-out forecast
basis. Limited own-window seasonal removal/initial-adjustment sensitivities do
not replace the primary estimator or support.

V02-R's1979–1984 endpoints versus Argo A(Feb2008–Jan2013)/B(Feb2013–Jan2018)
are **noncoeval samples**, not a pointwise hindcast. Combined local variances
are0.03196/0.18119/0.22160K² for model/A/B. The model's first-five EOF fraction
is77.22% versus35.94%/38.16%; persistence/coherence are excessive. These failures
motivated process/forcing diagnosis rather than tuning against Argo. Later B0/D0
use a new contemporary period; their values must not be substituted into O02's
original comparison as if the model sample were unchanged.

[M01](m01_storage_cleanup_completion.md) subsequently formalized conservative
retention: preserve states, actual increments, compact budgets, coefficients,
verification and decisive failures; reuse immutable inputs/geometry. Only16
individually approved disposable actions were deleted (~10.025GB immediately
measured recovery). Large abandoned Git packs were associated with wind-stress
objects; available evidence did not identify their initiating process. No
scientific history pruning, forced data staging or automatic deletion policy was
adopted. This protects dissertation evidence as well as limiting future storage.

## 18. Annual12 → annual24: diagnosed losses and rejected seasonal complexity

[V03-A](v03a_atmospheric_forcing_characterization.md) compared the original
pressure-conditioned sources with original ERA5 targets on V02-R's physical
support during Feb1979–Jan1984. Annual12 retained30.34% of turbulent heat-flux
variance,22.22% of fixed-H turbulent tendency variance and28.89% of combined
turbulent/Ekman tendency variance. Reconstructed fields were too spatially
coherent/EOF-concentrated; combined local forcing persistence was not elevated
relative to the target. Excess temperature persistence therefore could not be
attributed simply to excessive local forcing autocorrelation.

The seasonal12 proposal led to [V03-B](v03b_expanded_seasonal_forcing.md), which
compared the predefined annual/seasonal12/24 designs using five contiguous
held-out blocks, training-only preprocessing and unchanged physical support.
Seasonal24 increased in-sample retention but its held-out turbulent tendency
MSE was5.02% above annual12 and13.64% above annual24. It was **rejected at its
offline gate**: no rejected seasonal production package or ocean integration.
Annual24 reduced held-out turbulent tendency MSE7.58%, in every block, supporting
one alternative controlled experiment. Greater training variance was not used as
an acceptance rule.

[V03-B2](v03b2_expanded_annual_forcing.md), [config](../configs/v03b2_expanded_annual_forcing.toml),
reused accepted pressure EOFs, standardized PC histories and cross-validation
evidence, materializing only selected full-record **year-round intercept-free**
latent, sensible, combined turbulent and stress slopes. Native heat coefficients
aggregate by physical area; fixed-H scaling/shared-polar reduction remain.
Supplied dimensionless PC vectors are supported externally, but no synthetic PCs
or independent forcing noise were generated. Zero PCs give exactly zero
turbulent/anomalous Ekman forcing. Separate source/sign/energy checks confirm the
runtime reconstruction; no physical coefficient was recalibrated.

During the same1979–1984 months, annual24 retained40.82% of turbulent heat-flux,
32.73% of turbulent tendency,61.37% of Ekman tendency and40.49% of combined
tendency variance. Combined variance includes the actual signed cross-covariance;
it is not the sum of independent components. A new zero-initialized five-year
main/control pair increased temperature local variance39.67% relative to V02-R,
but reached only24.64%/20.14% of Argo A/B variance. Persistence and coherence
remained excessive. Annual24 became the **opt-in experimental atmospheric
reference**, not a default promotion or replacement of the original V02-R evidence.

Authoritative bases have distinct retained north `verified_offline` and south
`verified_analysis` locations in [V03-B2 inputs](../configs/v03b2_expanded_annual_forcing.toml);
[coefficients](../runs/scientific_analysis/v03b2_expanded_annual_forcing/coefficients/)
and execution fingerprints are separate from preserved annual12 products.
Selected offline fitting now exists in this repository; the original statement
that all fitting lives only in globetest no longer describes the research code.

## 19. Process budgets, diffusion and support boundaries

[V03-C](v03c_temperature_variability_budget.md) reused actual full/control states
and **integrated** increments to verify ΔΘ=ΣΔΘprocess+residual, then allocated
½(Θend²−Θstart²)=½(Θend+Θstart)ΔΘ among processes. Native/common-footprint and
area/physical-volume normalizations are separate. A fixed local temporal reference
also permits fluctuation budgets; a cumulative endpoint allocation is not a
decomposition of time-averaged variance or instantaneous variance production.
Monthly cancellation prevents imposing a continuous dissipative sign rule on
every monthly midpoint allocation. Observational aggregation precedes quadratic
products. Snapshot tendencies were not substituted for integrated increments.

The controls already had deficient amplitude and excessive persistence/coherence.
The combined effect of circulation, paired exchange and associated boundary
control reduced variance further, while modestly reducing those structural
excesses. Controls do not separately isolate advection and obduction. This
motivated testing one physical operator rather than assuming circulation alone
created the problem.

[V03-D](v03d_zero_diffusion.md) removed only κ (1000→0m²/s) consistently from a
new annual24 main and matched control. Physical diffusive flux was exactly zero;
shared-polar thermal projection and numerical advection dissipation remained.
Variance increased modestly and spatial coherence decreased, but EOF concentration
and local persistence increased slightly; deep-H deficit persisted and severe
coastal/support-interface contrasts emerged. Numerical guards passed, but κ=0
was retained as a **limiting-case diagnostic**, not a preferred physical parameter.

[V03-E](v03e_transport_boundary_diagnosis.md) then reused those saved trajectories,
geometry, increments and boundary ledgers to distinguish actual open faces from
mere supported/unsupported adjacency and physical land. Under κ=1000 the severe
interface problem was predominantly local for the evaluated statistics. Excluding
boundary-adjacent footprints did not repair global variance/persistence/EOF
conclusions. Substantial signed reservoir exchanges remained; offline exclusion
cannot isolate every indirect global causal effect. An unsupported prognostic
temperature is not the independently evolved external control reservoir.
Retain κ=1000, original support and boundaries; no support fill or boundary
correction was implemented. The next reasoning step was to inspect missing
surface exchange and subsurface anomalies, not retune diffusion.

## 20. Radiation and surface-feedback separation: why neither was adopted

[V03-F](v03f_radiative_forcing.md), [config](../configs/v03f_radiative_forcing.toml),
traced existing ERA5 net shortwave/longwave monthly mean-rate targets and fitted
annual24 intercept-free radiation reconstructions with training-only target
climatologies/folds. It compared **the identical radiation-inclusive combined
target** with and without the added radiation representation. Net radiative
held-out tendency skill was4.61%, but combined MSE increased0.0520%; four of
five blocks and three of four principal basins deteriorated. The predeclared gate
failed. There was **no radiative ocean integration** and no gamma adjustment;
radiation's physical existence does not establish that this particular statistical
extension improves the prescribed forcing. Longwave SST-dependent emission and
raw turbulent feedback remained unresolved assumptions.

[V03-G](v03g_surface_feedback.md) audited the original SST/flux estimator:
γlag=−Cov[SST(t−lag),Q(t)]/Cov[SST(t−lag),SST(t)], positive lag meaning SST leads
flux, downward-positive Q. Its thermal-feedback interpretation requires small
SST-leading covariance with atmospheric forcing and approximately compatible
local linear stationary response. Sea-ice/reliability/lag/ENSO checks support a
qualified estimate, not causal identification. The uniform γ remains the original
reliable-positive extratropical area mean (§4), not a fit to ocean variability.

The source audit identifies distinct ERA5 SST/ice input paths, full574-month
calendar references, provisional Sep–Oct2026 ERA5T labels and an SST-source
transition aroundSep2007 without homogenization. These qualifications remain;
neither a plausible physical range nor a small conversion sensitivity certifies
stationarity or the provider's thermodynamic metadata.

On identical designs/support, V03-G verified Badjusted=Braw+γBSST for the target
Q′turb+γSST′. Same-target exchange comparisons distinguished direct raw regression
from adding observed feedback conditioning; skill percentages against different
target variables were not treated as comparable. Supplying held-out contemporaneous
SST was diagnostic conditioning, not forecasting or independent atmosphere-only
identification. Paired2004–2018 SST/layer observations showed strong seasonal/H
mismatch; a contemporaneous regression slope is not a causal feedback coefficient.

[V03-H](v03h_effective_surface_exchange.md) therefore tested only identity,
constant atmosphere-conditioned and12-coefficient season/H closures, with three
contiguous five-year held-out blocks and training-only new climatologies/fits.
It used physical overlap **areas for flux** and overlap volume for tendencies,
distinct from volume-weighted temperature. The wider historical pressure basis
remained fixed, including atmospheric held-out dates: conditional closure
assessment, not fully independent EOF-pipeline validation. Coarser averaging
improved SST/layer correspondence but the15-year sample did not establish decadal
feedback behaviour.

For Ŝ=SPC+a(T−TPC), the assumed adjusted forcing reduces algebraically to
Q̂=QPC−γa(T−TPC); this identity does not identify causal forcing. Constant B
modestly improved held-out exchange MSE but worsened SST reconstruction in every
block. Seasonal/depth C did not justify its complexity. **Retain the current
effective surface-feedback approximation**, with explicit limitations; no gamma
tuning, feedback-adjusted integration, second temperature state or replacement
closure was adopted. Close this branch rather than add empirical complexity to
maximize variance. User-directed scope then moved to subsurface variability.

## 21. Subsurface anomalies and the rejected self-contained memory closure

[V04-A](v04a_subsurface_anomaly_diagnosis.md) revisited the Czaja incoming anomaly
in O=λ(Θ′b−Θ′). Subduction departure, incoming obduction, coarse net/gross exchange
and artificial horizontal reservoirs were treated as different processes. The
O01-T convention was reused to convert absolute T/SP before extracting potential
temperature at each **native H**, requiring adjacent valid vertical brackets,
without extrapolation or missing-gap bridging. A predeclared first-level-below-H
sensitivity reflected actual source vertical spacing. Local2004–2018 calendar
climatologies define base anomalies; absolute subsurface temperature is not the
anomaly source.

Incoming heat rate is ρₒcₒBupΘ′b, tendency λΘ′b. Applied geometry only permits a
qualified local-base approximation to incoming-transport weighting; native gross
inflows were not invented. Coverage is measured by area, volume and incoming
transport separately. Observed base variability and diagnostic exchange products
were appreciable, supporting a prescribed sensitivity. Those sampled products
are not actual simulated process increments or a demonstrated subduction-to-
obduction pathway. Fifteen years cannot establish interdecadal interior memory.

[V04-B](v04b_prescribed_subsurface.md), [config](../configs/v04b_prescribed_subsurface.toml),
ran **new contemporary** zero-start B0(annual24/zero incoming), B1(same atmosphere/
prescribed Argo incoming) and a fresh matched boundary control over
1Feb2008–1Feb2013. It did not compare a new modern source directly against the
noncoeval1979–1984 V03-B2 trajectory. The unchanged original λ sink and transport
geometry were retained. Saved incoming coverage is87.192711%; uncovered incoming
transport explicitly retains the original **zero anomaly** fallback rather than
being presented as observed zero. Monthly mapped source anomalies are held over
their actual calendar interval. The [60-month computational source](../runs/scientific_analysis/v04b_prescribed_subsurface/model_grid_subsurface_source.nc)
was reused unchanged later; it is not a full2004–2018 source cube.

B1 increased area-mean local temperature variance24.58%, deep-H variance77.40%,
and reduced coherence/EOF concentration, but worsened local persistence and left
large deficits. This established sensitivity to missing subsurface variability,
not a self-contained memory closure, independent validation or resolution of the
deep-H problem. The mapped source's native-H/coarse/footprint operations do not
commute exactly; their retained discrepancies must not be erased by relabeling.

[V04-C](v04c_statistical_subsurface_memory.md), [config](../configs/v04c_statistical_subsurface_memory.toml),
then tested predefined atmosphere-only A, constrained history-only M and joint AM
representations using training-only blocked observational assessment. M reduced
held-out incoming-tendency MSE13.78% consistently, but did not reproduce the
observed exchange covariance: generalized exchange variance stayed near the
zero-source result, about six times the observed-field value. Supplying saved
model histories weakened the source and increased persistence; A/AM worsened
aggregate error. Lower MSE and coefficient constraints were insufficient for
acceptance. **No memory closure was promoted or integrated.** Zero incoming
anomaly remains a quantified limitation of the self-contained reference.

The report's suggestion of proceeding toward V05 was subsequently superseded by
the user's priority to improve variance/spatial structure first: investigate
original atmospheric losses (V04-D/E), then the authorized historical F72
comparison. This is a research-direction decision, not evidence that zero
subsurface anomalies are physically correct. No second prognostic layer or
statistical delayed pathway was introduced.

## 22. Unreconstructed atmospheric forcing and contemporary ocean response

[V04-D](v04d_unreconstructed_atmospheric_forcing.md), [config](../configs/v04d_unreconstructed_atmospheric_forcing.toml),
tested the original ERA5 turbulent/Ekman targets instead of pressure reconstruction,
without changing physics or reconstructing circulation. D0 uses zero incoming
subsurface anomaly; D1 reuses **exactly B1's saved source**. A fresh raw-forcing
matched control supplies their horizontal inflow histories. All start zero over
Feb2008–Jan2013; B0/B1 are reused, not rerun. Monthly full-precision states,
actual integrated increments, original guards and bounded half/quarter-day checks
were retained. All eight comparisons and360 independent monthly audits passed.

Native wet-gradient Ekman preparation, original mean-rate signs, target calendar
climatologies, physical-area aggregation, fixed-H scaling and shared-polar heat
constraint reproduce the original pipeline. There is no experiment-period mean
subtraction, amplitude tuning or added stochastic noise. The raw exchange still
contains ocean feedback, so it is a diagnostic historical target, not certified
atmosphere-only forcing.

On **2008–2013 O02 footprints**, annual24 retains44.14% of combined tendency
variance: target4.28061e−5 versus reconstruction1.88931e−5(K/day)². Covariance
with the unchanged applied incoming source is−1.22147e−6 target versus+7.86250e−8
annual24: treating atmospheric/subsurface forcing as independent loses a material
signed relationship. Their five-year combined tendency means also differ,
−0.00053725 versus−0.00001074K/day. Full-record anomalies need not have a zero
five-year mean; recentering would change the experiment.

The following local population variances use the **same60 post-initialization
model endpoints**, original22,052 O02 volume footprints/area weights and nominal
Argo A monthly window Feb2008–Jan2013. Monthly mapped observations and model
endpoints remain different measurements, and B1/D1 are Argo-conditioned.
O02's original noncoeval V02-R result is not mixed into this table.

| Comparable metric | B0 | B1 | D0 | D1 | Argo A |
|---|---:|---:|---:|---:|---:|
| Mean local variance K² | .042920 | .053469 | .066085 | .073237 | .181189 |
| H<50m variance K² | .090870 | .094763 | .183764 | .186340 | .179761 |
| H50–150m variance K² | .048689 | .057234 | .075781 | .081150 | .188979 |
| H≥150m variance K² | .021705 | .038506 | .026282 | .038846 | .159940 |
| Mean local monthly lag1 | .7935 | .8104 | .7398 | .7473 | .5759 |
| Leading EOF fraction | 28.35% | 25.51% | 20.38% | 19.35% | 10.42% |
| Observed-five-pattern projected variance K² | .010986 | .013837 | .010412 | .012017 | .031875 |

Raw forcing increases local variance53.97% without incoming anomalies,36.97% with
them. It lowers persistence, coherence and EOF concentration but **worsens observed
EOF subspace agreement/projected variance**. D1 recovers only40.42% of overall,
42.94% of middle-H and24.29% of deep-H Argo A variance; shallow aggregate variance
is approximately recovered. Deep D1 variance is only0.88% above B1. Improved
forcing complexity is not automatically the correct spatial pattern or ocean
response. Full regional/pair/EOF/budget comparisons remain in the report.

These results established pressure reconstruction as a **material partial
bottleneck**, not the sole explanation. The next bounded question was whether a
practical forcing representation could retain missing spatial/frequency power
before generating synthetic atmospheric variability. No raw forcing/default
promotion or mechanism-specific causal attribution followed from the integration.

## 23. V04-E: joint forcing representation and frequency-dependent losses

[V04-E](v04e_atmospheric_representation.md), [config](../configs/v04e_atmospheric_representation.toml),
used the full contiguous574-month Jan1979–Oct2026 original target record. It
preserved annual24 maps/PCs and compared only the predefined per-hemisphere ranks:
P pressure24; PR pressure24 plus12/24/48 joint residual modes; F direct joint
forcing24/36/48/72; one F48 physical-area heat-flux-norm sensitivity. Primary loss
is Σ(A/ΣA)[error_turbulent²+error_Ekman²] in(K/day)², equal unit channel weights,
without cellwise variance standardization. Fixed-H tendency weighting naturally
prioritizes shallow-H responses relative to a W/m² norm. Argo temperature
agreement was not used to choose weights or ranks.

Exact bounded-memory temporal Gram decomposition was checked against independent
weighted products/reconstruction; no complete duplicate forcing cube was written.
Original five blocks1979–88/1989–98/1999–2008/2009–17/2018–Oct2026 use training-only
calendar climatologies and EOF fits. Retained fold pressure designs recover the
original pressure fits and reproduce saved MSE maps, including an explicitly
qualified pre-polar statistical cross-check. No pressure EOFs were recalculated.
Training residual/omitted means were retained, numerically negligible, not hidden
by test-period recentering. **PR/F project observed held-out heating**, so lower
MSE means spatial representation capacity/generalization, not fair pressure
forecast skill or unknown-flux prediction.

| Representation | Modes/hemisphere | Native full-record combined local variance retained | Held-out combined MSE / P |
|---|---:|---:|---:|
| P | 24 | 37.25% | 1.000 |
| PR12 / PR24 / PR48 | 36 / 48 / 72 | 58.87% / 67.64% / 76.85% | .710 / .596 / .492 |
| F24 / F36 / F48 / F72 | 24 / 36 / 48 / 72 | 61.13% / 68.67% / 73.48% / 79.66% | .636 / .550 / .499 / .441 |
| F48 heat-flux norm | 48 | 68.42% | .592 |

F72 was the qualified candidate for **one future controlled historical comparison**,
72 modes/hemisphere,144 total. Smaller primary-norm direct bases lose important
deep-H Ekman/interannual structure; PR12 improves amplitude but worsens some
intermediate-distance correlations. F72 improves basin correlation structure more
consistently, yet retains excess coherence and increases deep-H Ekman held-out MSE
1.2% overall (8.3% in the first block). Its55.92% combined MSE reduction is not
unconditional physical/statistical adoption. The single heat-flux sensitivity
improves deep-H fidelity but sacrifices shallow tendency power; no extra rank
search or fitted weight was introduced.

The full-record one-sided boxcar periodogram uses12 samples/year, local temporal
mean removal only, no linear detrending; integrated density recovers population
variance. Local spectra and spectra of regional means are different. Signed
turbulent/Ekman and P/unresolved cross power is retained, not summed as independent
variances. Disconnected held-out samples are never concatenated. Native combined
variance retention P→F72 is21.9→87.7% beyond7yr,38.2→75.4% at1–7yr and38.1→80.1%
subannual. The47.833-year record has only **six** Fourier bins beyond7yr:
nonstationarity, leakage and sampling uncertainty prevent robust interdecadal claims.

The illustrative continuous slab transfer is G=(r+iω)⁻¹, with
r=γ/(ρₒcₒH), optionally+λ. For forcing K/day and frequency cycles/year,
rday=86400rseconds, ωday=2πf/365.25; |G|² has day² and turns tendency PSD into
K² per(cycles/year). The unchanged shared-polar constraint is treated consistently.
Deep-H surface-plus-obduction response retention rises P→F72 from43.3→79.8%,
61.4→68.2%,59.3→76.7% across long/interannual/subannual bands. Missing power is
therefore not exclusively rapid noise that thermal inertia eliminates. These
local approximations exclude advection, diffusion, external boundaries and
nonzero subsurface covariance; they are **not D0/D1 variance predictions** or a
reason to tune H/γ.

Using the saved model/control trajectories, V04-E checked exact population
variance identities for D0−B0, B1−B0 and D1−D0. The actual two subsurface response
fields differ by only1.44% relative RMS globally (mean local correlation.996155),
but maximum local difference.056849K prevents an exact-superposition claim.
The global variance interaction−.00339696K² is mostly twice-covariance change
−.00340115K²; response-variance change is only+.00000419K². Thus a smaller
subsurface variance gain under raw atmosphere does not mean its temperature
response disappeared. Nonlinear limiting and regional/local differences remain.

Only the [recommended F72 basis/coordinates](../runs/scientific_analysis/v04e_atmospheric_representation/)
were materialized as new physical maps; original geometry, annual24 and ocean
trajectories are referenced. Historical coordinates are K/day, not generated
standardized pressure PCs. No F72 ocean runtime adoption, integration, synthetic
realization or stochastic generator was produced. The failed initial sparse-index
preparation and original/revised spectral rendering evidence remain retained;
source fingerprints were not rewritten. Scientific checks,548 Python tests,
Ruff and read-only preservation passed at that publication, not rerun here.

## 24. Current scientific interpretation and user-directed next questions

**Status as recorded 5 December 2026:** retain annual24/κ=1000/uniform original γ,
CNES/E3 mean circulation, fixed geographically varying late-winter H and the
half-day CN/ABA policy as the working experimental candidate. V02-R remains the
original accepted reference. Retain zero incoming anomalies as a self-contained
limitation; Argo-prescribed anomalies and raw atmospheric targets are diagnostic
sensitivities. F72 is proposed, not yet dynamically tested or accepted.

The following distinctions are essential for dissertation interpretation:

- **Demonstrated:** pressure reconstruction loses major forcing variance/structure;
  raw forcing improves some temperature statistics; prescribed base anomalies
  matter; observed-pattern agreement and intermediate/deep-H deficits persist.
- **Demonstrated negative evidence:** SST-derived feedback cannot simply be
  substituted for layer feedback throughout the year; tested radiation/seasonal/
  memory formulations fail their broader criteria; numerical refinement alone
  does not explain the deficit. Preserve unsuccessful experiments as reasoning.
- **Hypotheses:** missing time-varying geostrophic heat transport, unresolved gross
  exchange/interior memory, forcing–feedback contamination and other representation
  errors may contribute. Existing budgets do not identify one unique causal origin.
- **User-directed architecture:** one prognostic fixed-layer temperature,
  time-independent late-winter H, no separate SST/deeper state or seasonal mixed
  layer; salinity optional, tropics deferred. Avoid arbitrary tuning/complexity;
  understand variance and spatial structure before stochastic generation.
- **Authorized next position:** V04-F historical F72 comparison, pending execution;
  V04-E recommends2008–2013 against B0/D0, fresh matched control, zero incoming
  anomalies and otherwise unchanged physics. A detailed V04-F definition/config
  is not present at the inspected commit. This documentation task does not start it.
- **Proposed/conditional:** V04-G observed fixed-layer heat-budget residual
  diagnosis; V04-H anomalous geostrophic heat-transport investigation if justified
  by F/G and data support. No automatic process change/integration is authorized.
- **Deferred:** V05 stochastic atmospheric generation, V06 long-timescale reference
  and S06-onward scientific sensitivities. No established multidecadal reference
  or robust interdecadal validation is claimed.

Artificial support boundaries are a predominantly local limitation under retained
κ **for evaluated statistics**, not proof of global dynamical irrelevance.
Fixed-layer versus surface temperatures, monthly map/end-state mismatch,
observational smoothing/convention and short-sample limitations remain. Closure
and convergence verify the represented model; they do not validate all its physics.
No subsequent interpretation may turn a conditional recommendation into acceptance
or a historical prescribed field into a self-contained stochastic representation.

## 25. Evidence navigation, known gaps and ongoing maintenance

Use exact experiment reports/configs and the [living state](../PROJECT_STATE.md)
for navigation. [Scientific products](../runs/scientific_analysis/) retain raw
execution records, accepted-month/recovery paths, integrated process ledgers,
archived sources and integrity manifests; [pinned experiments](../runs/pinned_experiments/)
remain outside disposable preview clearing. Git-ignored inputs/products are not
supplied by a plain checkout. Hash mismatch or a missing required input is a
blocker to diagnose, not permission to download substitutes or regenerate evidence.

Selected Git publication anchors (full lineage is in Git/report provenance):
V02-R `59c38b2`; O01 `8128051`; O01-T `e9f5489`; O02 `aa182d0`;
V03-A `6ce9473`; V03-B `7e68407`; V03-B2 `3a0b241`; V03-C `569632f`;
V03-D `6277f05`; V03-E `47af1a9`; V03-F `d1135dc`; V03-G `92e15e0`;
V03-H `207a2e8`; V04-A `dc6a61e`; V04-B `85fcf48`; V04-C `c8f402e`;
V04-D `523ebe5`; V04-E `d94f978`; accepted initial state document `d306445`.
These are version references, **not inferred execution dates** or claims that
all analysis phases ran from the final publication tree.

The [V04-E final read-only receipt](../runs/scientific_analysis/v04e_atmospheric_representation/final_readonly_verification.log)
records34,473 inherited records and1,016 sealed records; its
[publication receipt](../runs/scientific_analysis/v04e_atmospheric_representation/publication_receipt.json)
identifies the exact commit, storage and unchanged sibling state. Full scientific
verification is deliberately not rerun solely for this documentation change.
Earlier manifests retain their original bytes. Current code differing from an
execution source is explained by archived phase identities, not a replacement
historical fingerprint. Scientific analysis and numerical verification remain
independent of frontend/viewer publication.

**5 December 2026 authorized live-document version change:** V04-E's inherited
preservation inventory pins the earlier root-path bytes of this document and
[AGENTS.md](../AGENTS.md). The present documentation-only update intentionally
changes those live files; a literal legacy full-chain check against the new
checkout will report their mismatches. This does not change the original records
or justify silently skipping them. Original bytes were checked directly from
Git commit `d3064450863e37f26c9782d8bd186f9944815a62` and match exactly:

| Historical live path | Original SHA-256 in the retained inventory |
|---|---|
| `docs/model_data_and_process_provenance.md` | `119139ad899e4331ab77a40300ad9d995c10711b222b8b287c57ce0eaa51d5f5` |
| `AGENTS.md` | `1c94f2eb8d07f6c0acbd22388ff220479a63eff63510478a9cc306335fd8f880` |

Those original documents are retrievable from that Git revision; they were not
found in V04-E's execution-source archive, so no archive copy is falsely claimed.
A subsequent verification-aware preservation capture must explicitly distinguish
these authorized live-document versions from the original document evidence,
using the exact paths/Git/hash relationship, without relaxing scientific checks
or rewriting old manifests. This documentation task changes no verification code,
generated product or historical integrity record. It does not claim the unchanged
legacy command now returns a clean full-chain result on the edited documents.

**Known provenance gaps/qualifications:** original audit/general README language
is historical where superseded above; exact acquisition/execution dates absent
from authoritative records remain unspecified. The untracked source PDF is
identified by the existing notation record, not newly reacquired. CNES velocity-
error units and Argo thermodynamic source conventions remain unresolved; literature
and metadata qualifications in the original reports are retained. Original MLD
observation-year coverage is not newly certified by its2023 release label.
There is no detailed V04-F config/report yet. No additional scientific result or
external citation has been invented to fill those gaps.

**Mandatory completion record:** before substantial research, read this document
and [PROJECT_STATE.md](../PROJECT_STATE.md). At completion of every experiment or
material methodological change, incrementally update both: the state only where
current conclusions/configuration/next steps change, this record with the question,
motivation, relevant theory/literature, verified date/ID, data/versions/variables/
processing, assumptions, methods/numerics, comparisons/quantitative findings,
interpretation/limitations, acceptance/rejection/deferral and its rationale,
significant user research decisions, and links to reports/configs/code/Git evidence.
An experiment is **not fully documented until both reflect its findings and decisions**.
Add dated corrections or explicitly explained superseding decisions; do not
silently revise historical conclusions. Mark demonstrated evidence, hypotheses,
proposals and authorizations separately. Routine engineering noise can remain in
Git or a brief note. No new automation/documentation system or retrospective
scientific processing is required to maintain this research history.

## 26. V04-F: controlled historical F72 response (6 December 2026)

### Motivation, authorization and preserved architecture

The user authorized the single historical F72 comparison specified after V04-E,
and explicitly continued implementation/production in the existing checkout
without a worktree. Accepted documentation commit
`136c6cc55a917ded6ddf43c100f534b9034e6367` is the inspected base. The question was
whether improved joint forcing representation translates into realistic fixed-
layer temperature variance, spatial structure and persistence, **especially in
intermediate/deep H**, before any stochastic generation. Lower forcing MSE was
not sufficient for adoption. This entry incrementally supersedes Section 24's
5 December pre-execution position; earlier reports, findings and manifests stay
unchanged.

The [controlled configuration](../configs/v04f_f72_historical_forcing.toml),
[full report](v04f_f72_historical_forcing.md),
[experiment/source implementation](../src/ssta_model/f72_historical_forcing.py),
[response analysis](../src/ssta_model/analysis/f72_response.py) and
[retained products](../runs/scientific_analysis/v04f_f72_historical_forcing/)
identify the definition, exact execution phases and full-precision results.
Original B0/D0, their controls, V04-E's basis/coordinates, geometry and observations
are referenced, not regenerated. No additional EOF rank/weight fit, regression,
new forcing realization, raw-source cube or prescribed-subsurface F72 variant ran.

Retain the updated Czaja fixed-layer architecture and canonical dimensional
corrections: one prognostic anomaly, geographically varying/time-independent
late-winter H, original CNES/E3 mean circulation, paired advection/exchange,
zero incoming subsurface anomaly, original physical area/volume geometry and
artificial horizontal boundaries, rho=1025 kg/m³, cp=3990 J/(kg K),
gamma=16.072239642825945 W/(m² K), kappa=1000 m²/s. No extra physical mechanism,
parameter tuning, prognostic SST/deeper temperature, seasonal H, radiation,
variable circulation, tropical extension or viewer publication was introduced.
Annual24 remains the working experimental reference; V02-R retains original
accepted numerical/physical reference status.

### Source identity, dimensions, calendar and finite-window means

Reuse only the saved V04-E primary tendency-norm direct joint F72 physical basis:
72 ordered modes per hemisphere, 144 total, separate turbulent/Ekman coefficients
on original active cells and original full-record historical coordinates.
Coordinates are **K/day**; coefficient units are **W/m² per coordinate unit**.
Their direct contraction supplies the existing explicit monthly W/m² interface.
No dimensionless-PC assumption, coordinate restandardization, restored intercept,
second H scaling, rank selection or regression fit occurs. Source mode/cell/
hemisphere alignment, exact-zero response, independent modewise summation,
finite active/missing inactive support, original physical-volume geometry and
shared-polar thermal representation are checked. Fixed-H tendency conversion
occurs only in the original heat-capacity/operator path.

Atmospheric calendar anomalies retain January 1979–October 2026 references;
fixed background surface-gradient/mean-Ekman conventions retain 1979–2025.
Argo retains January 2004–December 2018 local calendar references, the original
native-H physical-volume observation operator and original source/convention
qualifications. No experiment-period source recentering or amplitude rescaling.
All V04-E February 2008–January 2013 component/combined common-support means,
variances, 12-lag ACFs and incoming-diagnostic covariances are reproduced at full
precision. Combined F72 variance is 3.495974102827787e-5 (K/day)², signed mean
−0.0005229866519719637 K/day; annual24/raw are 1.88930756e-5/4.28060699e-5
(K/day)² with their original distinct finite-window offsets.

These coordinates project observed heating onto a full-record basis. This is
historical representation, not independent forecasting, held-out ocean validation,
stochastic simulation or independently identified atmosphere-only forcing.
Raw turbulent exchange contains SST-dependent feedback while explicit gamma
continues to act on the layer anomaly; that ambiguity remains. D0 is diagnostic,
not a rigorous upper bound on attainable agreement. Zero incoming anomalies
isolate this controlled representation comparison, not physical unimportance of
subsurface variability.

### Integration, numerical acceptance and source accounting

Only a fresh F72 no-advection/no-obduction control and a full F0 ran, from exactly
zero on 1 February 2008 to 1 February 2013: 60 actual calendar intervals and
61 float64 endpoints each. The fresh control retains identical heating, damping
and diffusion and supplies its physical-time interpolated endpoint history at
artificial horizontal inflow. Neither B0/D0 nor their controls were rerun.

Original half-day CN/ABA, CFL 0.25, CG rtol 1e-14, physical heat/solver/monthly
budget guards, observer safeguards and independent cellwise/source-energy
checks remain. All four bounded half/quarter-day comparisons pass: February 2008
from zero and February 2009 from the actual developed half-day state, both
hemispheres, with the **actual fresh F72 control history** at both resolutions.
Largest RMS/p99/local differences are 0.000747168/0.00431876/0.00506129 K, below
unchanged 0.005/0.01/0.05 K limits. Refinement endpoints are not spliced into F0.

All 240 independent monthly control/F0 audits pass. Actual saved integrated
increments plus numerical residual close cellwise within 3.10862e-15 K; exact
real-calendar turbulent/Ekman energy checks have maximum relative discrepancy
7.09814e-16. Common-mapped quadratic state-update closure is 2.10942e-15 K.
Every production/reference case's execution fingerprints match the frozen
production source archive. Original source and execution evidence is immutable.

### Comparable results, including negative evidence

Original O02 support is unchanged: 22,052 common footprints, physical-volume
observation mapping, physical-overlap-area statistical weights, original basins,
spatial pairs/directions/distance bins and observed EOF basis. Population local
variance excludes initialization; model month-end states and Argo monthly mapped
estimates remain different temporal measurements. Original limited calendar-
anomaly removal, first-year exclusion, fully supported interior and boundary-
adjacent sensitivities are retained, not substituted for primary results.

| Mean local temperature variance K² | B0 | F0 | D0 | Argo A |
|---|---:|---:|---:|---:|
| Common extratropics | .042920 | .060720 | .066085 | .181189 |
| H<50 m | .090870 | .161136 | .183764 | .179761 |
| H50–150 m | .048689 | .069639 | .075781 | .188979 |
| H≥150 m | .021705 | .024982 | .026282 | .159940 |

F0 gains 41.4709% aggregate variance over B0 and recovers 76.8393% of D0−B0's
gain, with basin recovery fractions 69.88–78.79%. It reaches 33.5117% of observed
local variance, versus B0 23.6880% and D0 36.4727%. Local variance improves toward
Argo over 70.04% of common area; fully supported interior gains persist.
RMS variability reaches 57.8893% and mean local standard deviation 59.6733% of
Argo; regional-mean variance reaches 84.3211%. These are distinct estimators.

Global local lag1 decreases .793537→.763488, still above Argo .575925 and worse
than D0 .739783. Global regional lag1 hardly changes (.925296→.922122).
Spatial coherence decreases modestly but much less than under raw forcing:
North Atlantic 400–800 km B0/F0/D0/Argo=.739611/.725512/.668316/.460998;
North Pacific=.800408/.766898/.647633/.475365. Every original distance/direction
bin and all 12 ACF lags remain in the report/products, with no favourable-bin
selection or inferred robust decadal persistence.

**Observed EOF correspondence worsens versus B0**, despite reduced leading
concentration (28.35%→22.22%, Argo 10.42%). Five-EOF subspace mean cos² decreases
.228599→.207421 (D0 .184747); observed-five-pattern projected variance decreases
.01098597→.01087894 K² (D0 .01041154, Argo .03187521). Local variance-pattern
correlation improves only .242935→.251657. Increased absolute EOF energies and
lower explained fractions do not establish the correct observed spatial modes.

Shallow local variance reaches 89.6393% of Argo, avoiding D0's aggregate local
overshoot. **But shallow regional-mean variance overshoots to 151.6263% of Argo**
(B0 68.3832%, D0 143.2801%); intermediate regional variance reaches 113.1879%.
Thus a favourable shallow local statistic does not imply adequate spatial coherence.

Intermediate variance gains 43.0279% but reaches only 36.8502% of Argo. Deep
variance gains 15.0950% yet reaches only **15.6196%** of Argo: +.00327644 K², about
2.05 percentage points of observed variance. Deep local lag1 is almost unchanged
(.795325→.794023 versus Argo .510818), and deep regional-mean variance **worsens**
from 21.6409% to 13.9668% of observed. These are central negative findings under
the user's explicit deep-H priority, not incidental exceptions to aggregate gain.

F0 native neighbour RMS/centred RMS are .0351165/.0309085 K, between B0
.0238251/.0217503 and D0 .0476829/.0440653. Original checker/distance/worst-pair
records remain. Common sampled extrema are −2.93764/+2.70957 K; native extrema
−4.64420/+2.98100 K occur in shallow H at December 2010 endpoints. No clipping,
mask changes or rare-event validation follows. Calendar-removal/first-year/
interior sensitivities retain the main deficit; mapped Argo convention, smoothing,
flagged-estimate and short-sample limitations remain.

### Signed covariance, physical heat, quadratic allocations and controls

Finite response fields F0−B0, D0−B0 and D0−F0 are retained, with exact identities,
spatial patterns and local/regional persistence. The global F0 identity is

`.0607195142 = .0429201301 + .0335390887 − .0157397046 K²`.

Its negative twice-covariance offsets almost half the response variance. In deep
H, `.0249819037=.0217054630+.0082330747−.0049566341 K²`. D0−F0 likewise has
response variance .0106715244 but twice-covariance −.0053064737 K² globally.
At the source level, F72−annual24 has residual variance 1.71410408e-5 and twice-
covariance −1.07437534e-6 (K/day)². Signed source and response covariance cannot
be equated or treated as independent additive variances. Nonlinear limiting
prevents assuming exact dynamical superposition or a unique causal allocation.

The F72 transport-free control is already deficient: .0808782 K² aggregate
(44.64% of Argo) and .0419477 deep (26.23%). Deep control variance is only 3.23%
above annual24's control, with local lag1 .862505. Full F0 further reduces deep
variance to .0249819 K². Controls compare the joint influence of transport,
paired exchange and associated boundary treatment, not each process independently.

Actual deep-H F0 cumulative zero-reference endpoint quadratic allocations are
+.167955 turbulent, +.0986554 Ekman, −.0895918 surface damping, +.00126332
advection, −.146618 vertical exchange and −.0233589 diffusion K². The original
V03-C finite-interval method, actual integrated increments, zero/temporal-mean
references and native/common area/volume normalizations are reused. A separate
common-volume product retains signed physical process heat in **J** for every
basin/H group and all three controls/full trajectories. Endpoint K² allocations
are neither physical heat content nor time-averaged variance production.

Full-native F0 turbulent/Ekman energies are −9.55066e22/+1.86216e22 J. Artificial
boundary signed net flux changes B0 +1.88717e21→F0 −8.16824e21 J: **−1.00554e22 J**.
Signed imports/exports and the separate divergence correction are retained.
Changing atmospheric representation also changes the independent boundary-control
history; do not attribute the entire finite response to local atmospheric heating.
Signed cooling/warming and damping of quadratic anomalies are different measures.

V04-E's full-record frequency/slab-response evidence remains context, not an
F0 prediction: the five-year ocean trajectory resolves no >7-year Fourier bin.
An empty long-period band is explicitly unresolved, not absence of variability
or validated interdecadal behaviour.

### Decision, next priority, failures, retention and maintenance

**No general F72 experimental-reference promotion.** It is a useful compact
historical amplitude improvement, but does not provide a sufficiently broad,
deep-priority statistical response improvement: observed EOF correspondence
worsens, regional shallow/intermediate variance overshoots, deep persistence is
nearly unchanged and deep regional variance worsens. Retain annual24 and the
original V02-R hierarchy; preserve F72/F0 as diagnostic evidence. This is a
multi-metric comparative decision, not an arbitrary significance threshold or
claim that every F72 statistic deteriorates. Close the current bounded
atmospheric-representation investigation; no new EOF/rank/weight search.

**Proposed next, not executed or authorized:** V04-G observed fixed-layer heat-
budget residual diagnosis, prioritizing intermediate/deep-H variability.
Anomalous geostrophic heat transport is a principal candidate for conditional
V04-H assessment, not a mechanism identified uniquely by these budgets. Zero
incoming variability, unresolved gross/net exchange, forcing–feedback ambiguity,
background-gradient/mean-circulation/support/boundary approximations and
observational representation remain distinct limitations. No V04-G, V04-H or V05
execution, new physical mechanism or parameter tuning followed.

The first source-verification attempt stopped before production on a saved-metrics
key lookup (`F72` versus `overlap / F72`). The failed log and original execution
archive remain; recorded recovery corrected only that lookup and repeated only
the unfinished verification. No completed trajectory or earlier product was
rerun. Production sources stayed fixed; all execution hashes were checked before
installing the separately drafted/archived analysis phase.

Integration/setup/checks/output took 1643.575 s (27.39 minutes), peak RSS
1,978,630,144 bytes, within the accepted ~30-minute/2.5-GB estimate. Analysis took
108.998 s. Pre-figure/final-record storage was 1,366,930,131 bytes under the 3-GB
cap. Retain full-precision monthly states, actual increments, compact physical/
numerical ledgers, three inspected PNG/PDF figure families and source archives.
No forcing cube, raw-input copy or earlier scientific product was regenerated.
Generated products remain ignored; publication uses explicit tracked paths only.

The completed preflight (34,473 inherited/1,016 sealed records, 19 forcing inputs,
32 external inputs, original archives, 2,268 saved covariance identities and
unchanged globetest state) was reused at unchanged base. A narrowly scoped
[document-version verifier](../src/ssta_model/historical_document_versions.py)
checks original Git bytes/hashes at `d3064450863e37f26c9782d8bd186f9944815a62`,
exactly the two Section 25 paths, and explicit current-document SHA-256 receipts.
Unknown document versions and all scientific mismatches fail; no path exemptions
or historical manifest rewrites. Initial and final maintained versions are separate
receipts, explicitly including this authorized V04-F provenance/state maintenance.
The legacy V04-E verifier remains unchanged, not falsely reported as passing on
new live documents.

Nine focused tests and Ruff lint/format (344 files) pass. The first full run has
552 passes and one existing layout-test failure: pre-existing `data/notes/`
contains the original Czaja PDF, while the contract allows raw/processed/README.
The numerical/scientific criteria are unaffected. Its original failure log is
retained; no input was removed or test weakened. Specific user approval for a
byte-preserving relocation was requested while reporting continued. Final
software/preservation/publication completion remains pending that resolution;
a subsequent completion note/receipt must make the outcome explicit rather than
silently replacing this failure evidence.

Both the [living state](../PROJECT_STATE.md) and this chronological entry now
reflect V04-F findings and decisions. Exact post-verification publication identity
belongs to its retained publication receipt; no nonexistent commit is claimed.

## 27. Authorized notes relocation and V04-F publication completion (6 December 2026)

This dated completion supersedes **only the pending software/publication status**
in Section 26. Its scientific findings, numerical acceptance and decision not to
promote F72 are unchanged; failed attempts and all historical receipts remain.

The user explicitly authorized the narrowly scoped relocation of the existing
Czaja research PDF into the permitted raw-data tree, with original-path/name/hash
recording before moving, independent destination verification, no overwrite of a
different file, only necessary reference updates, and removal of the old directory
only if empty. This was additional specific authorization, not an inferred
scientific-input cleanup or a relaxation of V04-F acceptance criteria.

| Identity | Recorded value |
|---|---|
| Original absolute path | `/Users/keisha/Desktop/ssta-model/data/notes/MLheat-subduction-updated.pdf` |
| Original relative path | `data/notes/MLheat-subduction-updated.pdf` |
| Filename | `MLheat-subduction-updated.pdf` |
| Current location | [data/raw/notes/MLheat-subduction-updated.pdf](../data/raw/notes/MLheat-subduction-updated.pdf) |
| Bytes | 284,308, unchanged |
| Original and destination SHA-256 | `b1d884e5b28f7f457e1a3271dde89dc57e3f7b3b5a05c1aa5f263300880b6255` |

The [pre-move identity record](../runs/scientific_analysis/v04f_f72_historical_forcing/notes_relocation_before.json)
was written **before** creating the destination. Exclusive creation prevented
any existing-file overwrite; metadata was preserved. An independent
`shasum -a 256` computation and full byte comparison confirmed identical content
while the original still existed. Only then was the original removed, and the
old directory was removed only after verifying emptiness. The
[independent verification](../runs/scientific_analysis/v04f_f72_historical_forcing/notes_relocation_independent_verification.json)
and [completion record](../runs/scientific_analysis/v04f_f72_historical_forcing/notes_relocation_complete.json)
retain the exact source/destination relationship and matching fingerprints.
This matches the PDF identity already documented in canonical notation; its
scientific contents were not altered, newly sourced or reinterpreted.

Reference searches, including ignored execution records, found no active
code/configuration consumer or retained manifest pinning the original PDF path.
Old-path mentions occur in the actual failed-test/pending-status history and
relocation records. Those original records remain unchanged. Current access is
provided in the maintained state/report and here; the canonical filename and
fingerprint remain valid, so no unrelated notation or scientific code change was
necessary. No unrestricted relocation exemption or historical manifest rewrite
was introduced. The destination PDF is explicitly fingerprinted in final retention
records but remains Git-ignored, as do all generated scientific products.

The unchanged failed data-layout test now passes (1 test, 0.53 s). The complete
unchanged Python suite then passes **553 tests** in 20.27 s, with the same one
existing Starlette/httpx deprecation warning. Ruff lint passes and all **344**
Python files pass formatting checks. The initial `full_python_tests.log` failure
(552 passed/1 failed), original `software_blocker.json`, pending-decision records
and prepublication preservation receipt remain immutable; recovery logs and final
completion receipts explicitly supersede their status. No scientific/numerical
threshold, test or completed integration was changed or rerun.

Final preservation uses the exact Section 25 historical document paths/Git hashes,
plus a separate final maintained-version receipt relating the original,
pre-execution, prepublication and now-authorized completion versions. It checks
all inherited records, original forcing/external inputs, every archived execution
source, sealed production/analysis/report evidence, original numerical/physical
acceptance and unchanged globetest state. The final read-only log and publication
receipt in the [V04-F product directory](../runs/scientific_analysis/v04f_f72_historical_forcing/)
record actual counts/outcome, exact final storage and the exact publication commit;
publication is gated on this verification rather than assumed from a planned run.
The report/state and this entry are sealed at their authorized current hashes;
no historical execution fingerprint is rewritten to match them.

V04-F's scientific conclusion remains: useful compact historical amplitude gains
are insufficient for reference promotion under the user's broad/deep-H-prioritized
criteria. Annual24 remains the experimental atmospheric reference; V02-R remains
the original accepted numerical/physical reference. The next question is proposed
V04-G observed fixed-layer heat-budget residual diagnosis, with anomalous
geostrophic heat transport a principal candidate for conditional V04-H assessment.
**Neither V04-G, V04-H nor V05 was started.** Publication uses explicit intended
tracked paths only, with no raw PDF, generated data or scientific-output ingestion.

## 28. V04-G observed fixed-layer residual diagnosis (6 December 2026)

### Authorization, motivation and unchanged architecture

The user separately authorized V04-G after publication of V04-F at
`857309cbdfe137950e76641838ee6c194b260eae`. This supersedes only earlier statements
that G was proposed/not executed. Investigate where/when/by how much represented
physical tendencies fail to explain observed fixed-layer changes, prioritizing
intermediate/deep H, before stochastic generation. This is **offline diagnosis**:
no ocean integration, EOF fit/search, residual forcing/closure fit, parameter or
circulation mechanism change, evolving H, additional temperature, radiation
implementation, tropical extension or viewer publication. Annual24, V02-R and the
preserved F72 alternative keep their existing statuses.

[Configuration](../configs/v04g_observed_heat_budget.toml),
[full report](v04g_observed_heat_budget.md),
[implementation](../src/ssta_model/observed_budget_diagnosis.py),
[array kernels](../src/ssta_model/analysis/observed_heat_budget.py),
[tests](../tests/test_observed_heat_budget.py) and
[retained products](../runs/scientific_analysis/v04g_observed_heat_budget/)
identify exact phases, source fingerprints and full-precision results. Reuse
O01-T/O02 native-H geometry/volume mapping, V04-A qualified base anomalies, V04-B's
60-month actual applied source only where available, V03-F verified radiation
inputs, and original CNES/E3, diffusion and source-accounting infrastructure.
Czaja fixed-layer notation, physical signs and rho/cp/gamma/kappa remain unchanged.
No existing observational source, model equation or historical result was modified.

### Temporal interpretation and observational support

Actual O01-T coordinates are exact calendar midpoints, not month-end states:
180 maps January2004–December2018,179 adjacent differences over29.5–31 days.
Use (T_{i+1}−T_i)/actual duration. Monthly atmospheric means are represented as
piecewise constant across their calendar bounds, with adjacent-month weights
L_i/(L_i+L_{i+1}) and L_{i+1}/(L_i+L_{i+1}); this is a documented approximation,
not exact integration of instantaneous observations. State-dependent tendencies
use a consistent endpoint trapezoid. Nonlinear limiting and unresolved submonthly
state/flux covariance remain uncertainty, not reconstructed history.

One longer-interval sensitivity uses59 nonoverlapping three-midpoint-gap intervals.
All component integrals, residuals and observed changes are processed with their
actual constituent durations; independent longer-budget reassembly passes.
Three original five-year blocks each have59 within-block intervals: two cross-
block intervals remain in the whole-record analysis, not concatenated into blocks.
Population moments/covariance are duration-weighted then original-area-weighted;
ACF/spatial Pearson and month-index spectra retain their stated monthly-sample
conventions and counts. Only2 spectral bins exceed7 years; no robust decadal/
interdecadal inference is supported.

The primary observed-state lift is normalized **original overlap-volume transpose**.
It preserves constants and represented-overlap-volume integrals, not unknown
full model-cell volume. Require complete observed volume coverage and every
reconstruction/face neighbour used by an operator. Missing observed tracers and
unknown incoming artificial-boundary tracer remain missing; no simulated control
is substituted. Original S01 stencil masks and E3 MUSCL/paired instantaneous
identity are reused; original fixed-H harmonic-face diffusion propagates missing
endpoint dependencies. Internal numerical placeholders cannot become retained
physical zeros. No new observational resolution is inferred from a0.5-degree grid.

Only85,116 of129,365 active model cells have full observational coverage. RPT
round-trip error is0.0480922 K RMS (maximum1.96527 K) on20,442 fully supported
footprints. The bounded alternative uses the largest-volume-overlap footprint
per cell; constant-preserving, not claimed globally conservative. Exact native
tracer/transport is **not observationally identifiable**. Constant-state advection/
diffusion and overlap-volume tests pass; paired identity discrepancy is9.53e-16.

All22,052 original O02 coordinates and its original mask remain unchanged. An
**additional** full-budget diagnostic mask retains18,513 footprints,86.4856% of
original common area. Coverage by original group: shallow36.6025%, intermediate
86.1483%, deep92.9877%, original supported interior96.4142%, boundary-adjacent
only3.1321% (55 footprints). Boundary and shallow conclusions cannot be generalized
to their original groups; deep/interior coverage is much more representative.
Alternative lifts change advection by0.008253 K/day RMS and the full B residual
field by0.006973 overall/0.007079 deep. This is material model-operator uncertainty.

### Sources, predefined alternatives and reference accounting

A uses original annual24 turbulent/Ekman fields, explicit gamma on observed
mapped layer anomalies, mean advection, full paired zero-base relaxation and
diffusion. B uses original raw turbulent/Ekman anomalies with the same terms.
C omits only additional gamma: embedded SST-dependent feedback remains in raw
exchange, not physically removed or causally separated. A_D/B_D/C_D add V04-A's
qualified incoming contribution while retaining the full sink. B/C and their D
counterparts receive one bounded raw net shortwave+longwave radiation sensitivity.
No radiation regression or implementation follows from it.

Atmospheric references remain1979–October2026 calendar means; fixed surface-gradient/
mean-Ekman conventions remain1979–2025; Argo remains2004–2018 local calendar
anomalies. Original raw/annual24 monthly fields independently reproduce saved
2008–2013 runtime products within4.16334e-17 K/day. Radiation uses the same574-month
calendar-reference definition from verified raw mean-rate inputs. The sole common-
calendar sensitivity changes the raw-source2004–2018 calendar reference explicitly;
primary means/trends are not hidden by recentering. This is an operational anomaly
budget, not absolute/seasonal mean heat-content closure.

V04-A incoming fields cover the original full180 months under their explicit
uniform coarse-net-incoming allocation, not an observed native gross exchange.
Original O02 allocated coverage805.353 Sv of926.438 Sv drops to654.694 Sv
(70.6679% of full incoming) under G's additional diagnostic mask, with **no
renormalization**. Known absent applied inflow differs from missing observations.
The exact V04-B coarse applied product is separately evaluated on only its60
original months/59 intervals, retaining its documented partial-coverage fallback;
that fallback is not measured zero or a full2004–2018 product. The footprint and
actual-coarse products, quadratures and original noncommutation are kept distinct.

### Principal quantitative results and covariance qualifications

| Duration/area-weighted RMS K/day | Common supported | H<50m | H50–150m | H≥150m |
|---|---:|---:|---:|---:|
| Observed adjacent change | .014218 | .012418 | .014214 | .014302 |
| A annual24+gamma | .028632 | .015018 | .028392 | .029678 |
| B raw+gamma | .028933 | .016402 | .028745 | .029827 |
| C raw without extra gamma | .028708 | .015521 | .028483 | .029708 |
| B plus qualified incoming | .028280 | .016203 | .028080 | .029191 |
| B plus raw net radiation | .028979 | .016796 | .028799 | .029848 |

B residual/local observed variance ratio is4.138 overall and4.349 deep. Residual
variance may exceed observed variance because terms and residuals covary; no
independent additive variance fractions are implied. Global signed B residual
mean is+0.0003886 K/day, deep+0.0000723. Equivalent flux RMS is206.91 W/m² overall
and313.00 deep, calculated **per footprint with H_eff=V/A before moments**.
These are equivalent fixed-layer scales, not measured missing air–sea heating.
Signed rho*cp*V rate/energy identities are verified using actual durations, but
algebraic reassembly is not independent physical validation.

Mean-advection RMS is0.023477 overall/0.025107 deep, versus raw atmospheric
heating0.004434/0.002610 K/day. Deep B residual is11.43 times raw atmospheric RMS,
while the restricted shallow ratio is2.00. The dominant mismatch is associated
with applying mean transport to observed maps, not simply inadequate atmospheric
amplitude. Mapping gradients, layer-velocity representativeness, observation
errors and missing processes remain inseparable. Signed covariance matrices,
local/regional moments, ACF, quadratic midpoint-temperature-times-tendency products
and dimensional J accounting are retained. K²/day products are not signed heat
content or causal time-mean variance allocations.

The three-gap sensitivity leaves B residual RMS0.021034 overall/0.021762 deep.
Five-year B RMS is0.023596/0.029957/0.032571 overall and
0.023239/0.032096/0.033164 deep (59 intervals each). This persistence under the
bounded sensitivities is demonstrated; formal separation of differentiation noise
from real variability is unavailable without mapped observation error covariance.
Changing Argo sampling/mapping and reference conventions preclude claiming a
trend in missing physical transport from the apparent block growth.

B RMS is0.042908 North Atlantic,0.028551 North Pacific,0.030194 South Atlantic and
0.034094 Southern Indian K/day. Large whole-support intervals include March–May
and July–August2016, plus June–August2017; actual bounds are retained. Supported
interior RMS0.029417 remains large, whereas boundary RMS0.032965 concerns only55
footprints/3.13% of the original boundary group, not a valid global boundary diagnosis.

Matched2008–2013 coherence uses59 observed tendency intervals and59 B0/F0/D0
endpoints inside the physical window, identical diagnostic support and original
pairs. They are different measurements, not pointwise temperature/flux validation.
North Atlantic400–800km B residual/observed-tendency/B0/F0/D0 correlations are
.09766/.18133/.73991/.74870/.69728. All original distance/direction bins and counts
are retained; a half-correlation *bin* is descriptive, not a continuous fitted length.
Residual spectra include resolved interannual power relevant to deep response,
but only2 >7yr bins. Illustrative original local slab filtering is not an ocean
integration or a prediction: the residual is state dependent, correlated and
uncertain, not legitimate independent stochastic forcing.

C, qualified incoming and raw radiation change dominant residual RMS only modestly.
This does not demonstrate physical irrelevance or validate a new closure. On59
matched applied-source intervals, deep B RMS .030585→.030044 with the actual
coarse source; its tendency differs from V04-A's approximation by.000531 K/day RMS.
Common-calendar source matching reduces global signed mean to.0000307 K/day,
but RMS stays.028912 and the deep variance ratio4.348: source-reference offsets
explain much of the signed mean, not the fluctuating mismatch. Original primary
references, means and all negative findings remain.

### Transport hypothesis, decision and observational limits

B residual-variance pattern correlation with original mean speed is.62365 overall/
.61453 deep; with surface-gradient proxy magnitude .46317/.51366 and with mapped
observed-layer mean gradient .44131/.49267. The two gradient maps correlate.90288
on19,395 jointly finite footprints. Their source periods, vertical meaning,
smoothing and support differ; production forcing still uses its original proxy.
These associations are partly **mechanically expected**, because diagnosed mean
advection itself enters the residual. They prioritize current/front regimes,
not measured anomalous geostrophic heating or a uniquely identified cause.

G is accepted as a **qualified approximate offline diagnosis**, not exact native
or independently validated physical closure. Large supported intermediate/deep
operator-conditioned discrepancies, short residual coherence and their persistence
under the bounded temporal/source alternatives are demonstrated. Their true
physical amplitude and causal decomposition remain uncertain. Shallow/boundary
support loss, unresolved submonthly covariance, forcing–feedback overlap, coarse
net/gross exchange, profile conventions and absent observation error covariances
are material limitations; none is erased by algebraic closure.

Anomalous geostrophic transport remains a well-motivated **conditional V04-H**
question. A separately authorized assessment should target strong-current/front
regimes (North Atlantic western-boundary/extension, analogous North Pacific and
Southern Ocean bands) at resolved monthly-to-interannual scales, roughly3 months
to5 years, with aligned independent velocity/sea-level-derived anomalies, fixed-
layer representativeness and uncertainty, supported layer mean/anomaly gradients,
boundary tracer information and Argo error covariances. No large archive is
acquired here, and no empirical residual forcing is fitted. **V04-H and V05 were
not started.** Annual24/V02-R/F72 statuses remain unchanged.

### Execution, failures, retention and verification

The first scalar-month source traversal repeatedly decompressed96-month file
chunks. It was explicitly interrupted before producing a completed source file;
its log/archive and an initial no-side-effect process-filter assertion are retained.
Recovery changed only traversal to bounded spatial tiles, reproduced all saved
fields independently and fitted nothing. A first residual reassembly check
incorrectly included intentionally unsupported cells; recovery preserved missing
outputs and the same tolerance on declared complete support. No scientific product,
physical formula, prior manifest or acceptance criterion was overwritten.

Pre-execution estimate:600–1800 s,2.5 GB peak memory and800 MB output. Successful
mapping/source/main analysis took26.899/67.179/212.051 s, excluding failed traversal,
review and supplementary/report/verification work. A sampled RSS was about2.19 GB,
not a recorded peak. **Actual retained data exceeded the800 MB engineering target**
(~1.12 GB before final figures/receipts). Keep full-precision14-budget/component
and failure evidence rather than deleting it to fit a mistaken estimate. The
preflight and phase configurations are immutable; the published config adds dated
execution accounting. This was not a user-imposed scientific limit, and no physical
criterion was relaxed. Exact final size belongs to the publication receipt.

Three inspected figure families cover maps, depth/component scales and structure/
sensitivities. Initial renders remain; family3's publication spatial panel uses
the completed matched59-sample comparison. Full-precision components/residuals,
explicit masks/intervals, covariance, all pairs/directions, block/longer/reference/
mapping sensitivities, source identities and failed phase archives remain ignored
under the G directory. No raw archive or previous experimental product is regenerated.

Nineteen focused tests and559 full Python tests pass; the existing Starlette/httpx
warning is retained. Ruff lint/format covers348 files; the initial one-import-order
lint failure and final correction logs remain. Final preservation separately
checks the V04-F inherited manifest and seal, all prior phase files, original
external/source inputs, G products and source archives. Exact original Git
predecessors at d306445 and857309c are verified for only AGENTS/provenance/state
maintenance, with explicit current-hash receipts. Unknown document versions and
scientific mismatches still fail; old verifiers are unchanged, not falsely claimed
to accept later live documents. Globetest remains read-only; final receipts record
actual verification counts, storage and publication commit. Both maintained
research records now reflect G findings and decisions. Publication uses only
intended tracked paths, not generated data or raw inputs.
