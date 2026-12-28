> **Historical M02 maintenance update (superseded by completed V04-L below;12December2026):** eligible cleanup completed; V04-L storage gate now passes, but its scientific work is incomplete and remains unstarted/unpublished. See the M02 retirement report and retained local receipt.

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

## 29. V04-G2 transport and observation representativeness (6 December 2026)

### Motivation, authorization and unchanged references

Following G's large, mapping-sensitive observed-state budget discrepancy, the
user authorized one bounded **offline** investigation using existing products,
before an additional anomalous-geostrophic mechanism. Inspect base is published
G commit `5808f42f622daf477425f25125b00c98b3657066`; actual code phases and final
maintained documents are archived separately by exact bytes. This dated entry
qualifies G's interpretation, not its original numerical results or execution
records. It does not reopen rejected S02–S05 prescribed historical transport.

[Configuration](../configs/v04g2_transport_representativeness.toml),
[report](v04g2_transport_representativeness.md),
[implementation](../src/ssta_model/transport_representativeness.py),
[array error algebra](../src/ssta_model/analysis/transport_representativeness.py),
[tests](../tests/test_transport_representativeness.py) and
[retained diagnostics](../runs/scientific_analysis/v04g2_transport_representativeness/)
record the design, assumptions, compact numerical evidence and recovery sources.
Annual24, original V02-R and preserved F72 retain their statuses. One fixed-layer
state, geographically varying/time-independent H, original CNES/E3 faces, paired
exchange, rho/cp/gamma/kappa, artificial boundaries and model tolerances remain.
No trajectory rerun, mean-circulation scaling/replacement, new closure/EOF search,
prognostic field, seasonal H, residual fit, stochastic generation, acquisition or
tropical extension. No V04-H or V05 is executed.

### Saved residual role: exact algebra, not a physical counterfactual

Reuse G's179 aligned midpoint intervals, original22,052 O02 footprint coordinates
and18,513-footprint common full-stencil support. For primary A/B/C, incoming and
radiation alternatives, compute R_without_A=R+A and separately R+A+E, where E
is the evaluated paired exchange. Remaining terms equal observed−R−A−E.
Full signed covariance matrices of observed tendency, A, E, remaining terms and
R use the same actual-duration/physical-area weights. These are not independent
variance fractions or physically consistent altered-circulation models: removing
flow would also alter exchange, boundaries and evolving tracer.

| B residual RMS K/day | Common | H<50m | H50–150m | H≥150m |
|---|---:|---:|---:|---:|
| Original R | .028933 | .016402 | .028745 | .029827 |
| R + evaluated A | .015960 | .014835 | .015987 | .015938 |
| R + evaluated A + E | .015229 | .014668 | .015269 | .015151 |

The evaluated mean-advection contribution therefore has a large algebraic role
in the intermediate/deep discrepancy. Signed covariance matters; maximum individual/
paired variance-identity error is1.52e-18/1.63e-18 (K/day)². No velocity coefficient
was tuned to minimize a residual, and no inference that mean circulation should
be removed follows. Geography, signed means, local/regional variance and all
budget covariance matrices remain in the products. G's shallow/boundary coverage
limitations persist; their small supported subsets are not reinterpreted as global.

### Perfect-model observation construction and identical-time spatial errors

Read the original B0/F0/D0 full nominal0.5° simulation-grid states (not0.25° source
preparation fields),61 actual endpoints1 February2008–1 February2013, verifying
the original initial files and last completed state at each month end. Treat R T
as synthetic observations with the original O02 physical-volume R. Use G's exact
primary represented-volume lift and largest-overlap alternative, with identical
full-cell coverage and original missing-inflow/stencil policy for native/lifted
snapshots. Unknown diagnostic inflow is withheld consistently rather than inserting
an incompatible simulated control. Existing finite-time boundary influence in
the known states is not claimed absent.

At exactly the same60 completed endpoint timestamps (initialization excluded from
moments), apply original E3 MUSCL, paired exchange and fixed-H diffusion on native
and lifted fields and map their outputs through R. The same18,513 footprints are
retained in every model contrast. Strict centred spherical gradient diagnostics
have explicit finite-neighbour counts and do not replace the MUSCL operator.
Endpoint moments are equal-sample; finite-interval errors use actual durations.
No model state is relabelled a monthly mean and no intermediate state is invented.

Temperature **footprint round-trip** and **native reconstruction** errors differ:
R(P(RT)−T) can cancel subfootprint error, whereas R((P(RT)−T)²) retains its native
information loss before time/area moments. Both are reported. Actual Jensen and
controlled cancellation tests pass; small round-trip error does not establish
native reconstruction fidelity.

| Deep primary RMS | B0 | F0 | D0 |
|---|---:|---:|---:|
| Footprint temperature round-trip K | .002994 | .003591 | .005013 |
| Native temperature reconstruction K | .007247 | .008572 | .011387 |
| Snapshot advection error K/day | .000454 | .000539 | .000636 |
| Snapshot exchange error K/day | .0000420 | .0000513 | .0000570 |
| Snapshot diffusion error K/day | .0000786 | .0000921 | .0001191 |

Deep primary snapshot-advection errors are about33–35% of native tendency RMS.
Their signed error–truth covariances are−1.8160e-7/−2.4360e-7/−4.1272e-7 (K/day)²;
low-pass effects are not independent additive errors. Gradient east/north errors,
all original basin/H groups, native-loss versus round-trip maps and error dependence
on true model local variance, true gradients and unchanged current-speed proxy
are retained. Smaller absolute error does not imply high relative process fidelity.

### Finite-interval, source-integral and dense-state temporal evidence

For each original60 calendar intervals, use actual saved integrated component
increments in their original interval-mean K/day format, with exact real calendar
days. Source integrals are **reused exactly**; no atmospheric source is reconstructed
from synthetic endpoint means. Native changes close from all original increments
plus numerical residual within1.55e-15/3.11e-15/3.44e-15 K for B0/F0/D0, below the
unchanged3e-13 K guard. Paired instantaneous discrepancies are at most1.40e-15,
below the original1e-12 threshold. None of this newly validates physical velocity.

For A/E/diffusion/gamma, decompose lifted endpoint diagnostic minus actual applied
mean into (lifted−native endpoint trapezoid) plus (native endpoint trapezoid−actual).
This separates spatial mapping from combined temporal sampling/operator allocation.
Artificial budget residual equals known synthetic state change minus actual source
integrals and diagnosed state terms; original numerical closure remains separate.

| Deep artificial budget residual RMS K/day | B0 | F0 | D0 |
|---|---:|---:|---:|
| Native endpoint quadrature | .000332 | .000392 | .000570 |
| Primary lift | .000522 | .000616 | .000793 |
| Alternative lift | .000801 | .000943 | .001159 |

Global primary values are.000619/.000878/.001129 K/day, much smaller than G's
approximately.029 observed-state mismatch. This is **not an error correction or
complete observational bound**. G's matched subset has59 midpoint intervals, not
these60 true model calendar months. Both definitions/counts remain explicit;
no invented monthly means or shifted source dates harmonize them.

Only genuinely retained production half-day states in February2008/February2009
are additionally used:59/57 states,58/56 intervals, in every model/hemisphere.
Dense native quadrature uses those actual timestamps, never a different quarter-
day verification trajectory. Deep advection endpoint-minus-dense errors are
.0002849/.0003534/.0005040 K/day; dense-minus-actual increments are
1.125e-6/2.173e-6/2.382e-6. Monthly sampling dominates that temporal diagnostic at
these checkpoints. The small remainder still includes sub-coupling/nonlinear/
split-stage allocation; it cannot be uniquely labelled pure nonlinearity or
solver truncation without internal-stage evidence. It is not a bound over all
months or the real ocean, nor justification to change the accepted integrator.

### Smoother simulated tracers and unresolved observational discrepancy

The same-support1° deep gradient RMS is3.2609e-6 K/m for mapped Argo versus
3.5513e-7/4.1015e-7/5.1020e-7 for B0/F0/D0: roughly6–9 times stronger. Argo deep
round-trip RMS .046952 K is also much larger than model .002994–.005013.
These matched nominal-window samples are different temporal measurements, not
pointwise skill. The benchmark's smoother tracers can underrepresent mapping
errors associated with sharper observed gradients, profile/H averaging and
unavailable observational error covariances. No synthetic error is subtracted
from G or scaled to its amplitude.

One controlled static sin(longitude) gradient case at45° gives smooth-tracer
relative L2 derivative errors5.077e-5 at1° and1.269e-5 at0.5°. This tests derivative
truncation, not a general lifted-front/nonlinear transport bound. S01's historical
SST/model gradient and transport mismatch is relevant prior reasoning, not an
authorization to reinstate rejected prescribed historical transport.

### Mean-flow representativeness and hydrographic capability

The checked existing source-native transports are exactly H*u_geo(surface)+mean
V_Ek on193,170 northern/272,539 southern finite vectors. CNES u/v dimensions are
(time,latitude,longitude), unitsm/s, no vertical coordinate. The representative2003
label denotes1993–2012 mean surface geostrophy, not an instantaneous observation
or certified layer-depth average. err_u/err_v units remainm, not valid m/s error
bars. Mean Ekman is already depth-integrated1979–2025 wind transport (m²/s), not
surface geostrophic velocity, and is included only once.

Layer-average velocity H^-1 integral(v(z)dz), depth-integrated volume transport,
and integral(v(z)·grad(theta'(z))dz) or integral(v(z)theta'(z)dz) are different
quantities. The model uses H*v_surface and effectively neglects unresolved
vertical velocity–temperature/gradient covariance. With variable H, geometry/base
terms cannot be discarded by commuting averaging and gradients; paired numerical
continuity does not validate the physical approximation. This audit does not
measure its bias magnitude/direction or implement a replacement.

Existing RG T/SP metadata and contiguous pressure/horizontal support permit
**conditional relative-shear assessment**. There are58 levels2.5–1975 dbar.
Static means and reconstructed first/last months show adjacent joint profiles
through every contributing native H in the original selected basin footprints:
North Atlantic2479, North Pacific3793, South Atlantic2923, Southern Indian4411.
Deepest shared levels range950–1975 dbar North Atlantic,650–1975 North Pacific,
and1975 dbar in the inspected southern pairs. Pressure was converted to depth
at actual latitude; no missing level was bridged. These three inspected samples
are not full-time shear-quality certification or a chosen pressure datum.

Under hydrostatic/geostrophic and qualified in-situ ITS-90/PSS78/EOS assumptions,
horizontal density gradients on common pressure surfaces constrain relative
vertical shear. T/SP alone leave a spatial reference/barotropic velocity unknown.
No zero velocity at1975 dbar is assumed; no density-derived circulation field is
produced. Existing CNES surface flow could be a conditional upper reference, but
its epoch/resolution differ from Argo2004–2018 and the top hydrographic level is
2.5 dbar. Density of mean T/SP is not certified mean density. Independent compatible
reference velocity/uncertainty is needed for validation; vertical heat-flux covariance,
layer/bottom support and ageostrophic/Ekman separation remain additional constraints.

### Scientific decision, one next proposal, failures and retention

G2 demonstrates mapping/information loss and monthly quadrature errors under a
perfect-model information set, while G's observed discrepancy remains. It cannot
certify that the remainder is physical missing heat, rule out mean-layer proxy
error, or identify anomalous geostrophic transport from residual/current correlations.
Those correlations are partly mechanically built into the residual definition.
Current/front regimes remain useful priorities, not mechanism-specific proof.

**One next bounded proposal:** a separately authorized, reference-anchored relative-
shear and fixed-layer mean-current representativeness assessment in the supported
North Atlantic/North Pacific/Southern Ocean front regimes, before an anomalous-
forcing integration or closure. Requirements include matched reference velocity/
datum/epoch with uncertainty, common-pressure hydrographic QC/error covariance,
layer/bottom and vertical heat-product representativeness, proper Ekman separation
and boundary support. Later anomaly comparisons additionally need aligned velocity/
sea-level anomalies with consistent means/references. No circulation scaling is
fitted, no large data are acquired, and V04-H/V05 are not started.

Initial benchmark import failure occurred before model loading; imports pruned
by incremental lint were restored and the unfinished computation recovered under
a new archived phase. A salinity audit initially used a temperature-specific
normalizer; recovery exactly follows V04-A separate salinity coordinate handling
after paired-coordinate validation. Known non-CF raw month labels use the original
decoder, not a dependency installation. Logs and original source archives remain.
A monthly RMS field was mislabelled area-weighted although its values were equal-
footprint RMS; separate metadata-corrected files preserve identical numbers and
original files/hashes. Formal weighted benchmark summaries and correctly weighted
signed regional means were unaffected. No threshold or scientific result was
silently rewritten to rescue a computation.

Pre-execution estimate180–600 s,2.5 GB memory and300 MB output. The saved-state
benchmark alone took101.402 s, peak RSS2,090,582,016 bytes; other phases/review are
outside that timer. Compact errors/covariances/maps, checkpoint definitions and
input references replace trajectory duplication. Two inspected figure families
cover omissions/covariance and spatial/temporal fidelity; final exact storage is
in the completion receipt.

Nineteen focused and565 full tests pass, with the one existing Starlette/httpx
warning. Ruff lint/format passes352 files. Final preservation checks legacy/F/G
manifests separately, parent phase bytes, original external inputs, profiles and
new sealed evidence. Only exact d306445/857309c/5808f42 document predecessors and
explicit authorized current hashes are substituted; scientific mismatches and
unknown document versions remain blockers. Old manifests/verifiers remain unchanged.
Final code and maintained-document bytes are archived because this request does
not include a new Git commit/push. Globetest stays read-only. Both maintained
research records now reflect G2 findings, qualifications and decision rationale;
completion receipts bind the exact working-tree bytes without claiming a new
publication commit or an executed next experiment.


## 30. V04-H — conditional depth-dependent geostrophic transport (6 December 2026)

### Authorization, predecessor and unchanged scientific scope

After completed unpublished V04-G2, the user explicitly authorized V04-H's
quantitative offline circulation assessment. This supersedes the earlier dated
“not executed/deferred” position, not the G/G2 results or historical execution
records. No Git/Cesium publication, integration, circulation replacement,
parameter tuning, fitted forcing, seasonal H, new prognostic state, anomalous
transport execution, stochastic generation or tropical extension was authorized.
Annual24 and all production physical/numerical settings remain unchanged.

Verified G2 completion receipt and entire seal before processing, including
exact current G2 working-tree bytes. Its version is
`G2@sha256:9fdb26165928b295b91d8743354a3a90840bc5796a809357913404564bc34823`,
with base published-G commit5808f42f622daf477425f25125b00c98b3657066 and exact
G2 completion source/document archive. This is a verifiable unpublished starting
point, not a fabricated new commit. G2 report, code, configuration, outputs,
receipts and phase sources remain unchanged. Required current state/provenance
updates are explicitly authorized; old manifests are never rewritten. H's final
accounting permits only exact prior Git document hashes and fixed-path G2
completion-archive hashes bound to its original seal, not arbitrary scientific
path exemptions. Current live-document hashes and final source/report bytes are
archived in H completion sources. Globetest is read-only.

### Hydrographic calculation and conditional reference

[Full H report](v04h_depth_dependent_circulation.md),
[configuration](../configs/v04h_depth_dependent_circulation.toml) and
[retained evidence](../runs/scientific_analysis/v04h_depth_dependent_circulation/)
define the calculation. Reused original RG2019 T/SP January2004–December2018,
180 mapped monthly fields, existing TEOS-10/GSW3.6.19, native fixed H and
O01/O02 overlap ledger, existing CNES-CLS22 and mean Ekman. Absolute mean+anomaly
T/SP are reconstructed before nonlinear SA/CT/dynamic height, monthly before
time averaging. Preserve O01-T's conditional in-situ ITS-90/PSS-78 interpretation
and flagged mapped-observation qualification. No clipping or invented repair.
236,504/66,492,180 converted samples are outside the GSW funnel (0.3557%);
retained with explicit EOS-domain limitation, not a claimed uncertainty bound.

GSW dynamic height in m²/s² is relative to the common shallow2.5dbar level;
pressure remains dbar for thermodynamics, converted to geometric depth at actual
profile latitude for H integration only. Installed pchip/max_dp1dbar integration
kwargs and API are recorded. No deep level of no motion or extra gravitational
factor. Common-pressure station-pair geostrophy uses original spherical R/Ω,
correct N/S f signs, cyclic longitude and strict adjacent-face collocation before
variable-H integration. Missing levels/neighbours are not bridged; no below-
support extrapolation. Conservative additional T/SP mask/mapping restrictions
and source0.25° surface-ocean paths leave unresolved subsurface connectivity and
flag-semantics qualifications; they do not retroactively change O01-T support.
One-degree profiles and derivative halo do not create independent fine-resolution
hydrography or new tropical outputs.

Integrate to each original contributing H_j, partial last segment included,
before area aggregation; do not differentiate a variable-H integral. Zero
relative shear and constant top θ fill only surface-to-shallowest2.5dbar depth.
CNES1993–2012 supplies a **conditional** surface≈2.5dbar reference for Argo2004–
2018 relative shear. Epoch/reference mismatch prevents independent absolute
validation. CNES err_u/err_v unresolved units remain unusable as certified
velocity errors. Baseline footprint velocity is H-weighted transport-equivalent
ΣA_jH_ju_surface,j/ΣA_jH_j, not simple area-mean surface speed. Mean Ekman
already has m²/s units and is kept separate, added once in divergence comparisons.

### Quantitative results, limitations and negative findings

Relative-only support19,301; conditional19,211/22,052 footprints,89.2384% original
physical area. Conditional shallow/intermediate/deep counts245/12966/6000,
area48.28/89.27/93.72%. Global signed layer-minus-reference differences−3.8741
 east/−0.0530 north mm/s, vector RMS5.1646mm/s, RMS speed ratio0.96751,
centred vector correlation0.99901, mean angle5.80°, reversal0.2486% area.
Cell speed ratios p10/median/p90=0.77170/0.94121/1.07632: not universal attenuation.
Weak-current direction/relative-ratio tails are larger; strongest quartile
absolute correction is6.083mm/s versus weakest4.417, angles0.79° versus15.69°.

Shallow/intermediate/deep velocity RMS differences5.571/5.334/4.666mm/s **do not
increase monotonically with H**. Absolute transport differences0.2589/0.5220/
1.2458m²/s do, partly because transport contains H. Global signed ΔM is−0.50053
 east/−0.01207 north m²/s. Four original principal-basin vector differences are
5.430/5.822/4.227/5.573mm/s (NA/NP/SA/SI); complete signed/directional/transport
statistics and coverage are retained. Broad reference-independent current-system
boxes show Kuroshio/extension8.990mm/s correction, Gulf Stream6.616, Brazil–
Malvinas4.941, Agulhas6.632, Southern Ocean frontal belt4.361. Maps/profiles show
spatially heterogeneous shear, with locally enhanced transport changes in jets/
fronts. Smoothed1° hydrography cannot resolve all narrow-current gradients.

Monthly-before-mean versus supplied-static-mean conversion difference0.10453mm/s
RMS globally, shallow/mid/deep0.04658/0.09941/0.11901: small here, not zero or an
uncertainty bound. Relative layer-shear vector std3.404mm/s; raw regional lag12
ACF east/north0.97475/0.91898 includes seasonality, not stochastic persistence.
Five-year signed means are stable in the regional aggregate; complete regional
and depth statistics retained. These are **not full absolute-current anomalies**.

24 supported, full-wet original-interior examples selected by median/maximum
reference speed per basin×H group, independently of shear/covariance outcome.
Hold full-record mean conditional velocity profiles fixed through time. Reuse
2004–2018 calendar-referenced potential-temperature anomalies and actual native-H
contributors; integrate linear-profile products exactly. Surface-to-layer flux
RMS differences0.301–21.699% of reference; additional within-column vertical
covariance0.0485–5.381% of layer-mean flux RMS,0.03745–2.51497MW/m with unchanged
ρc_p. These are selected examples, **not basin-area estimates**. Signed means
near zero follow fixed velocity/calendar anomalies, not evidence of zero flux
variability. Independent centred-covariance identity error1.88e−13K m²/s;
original O01-T anomaly reproduction1.31e−14K. No heat-flux divergence, local K/day
or direct observed-residual subtraction is inferred. Native-column-before-area
formulation avoids confounding vertical covariance with horizontal/H aggregation.

### Conservative exchange diagnosis and explicit support correction

Shared-face1° footprint divergence, original A/V, unchanged Ekman, full-wet
complete-neighbour support only:17,401 cells,81.1813% original area. Unknown
edges remain missing, not impermeable artificial walls. Internal/boundary face
ledger errors1.48e−17/2.51e−18 relative. D is outward volume transport,
S_u=−D/A downward-positive, paired upward=max(D,0),λ=max(D,0)/V. RMS ΔS_u is
1.2513e−6m/s; restricted upward total751.947→735.442Sv (about−2.20%);
deep450.178→439.685Sv. These are **not global ventilation or E3 production
operator totals**. Shallow coverage25.98% makes complete shallow extrapolation
unjustified. Any later horizontal transport candidate must alter its paired
exchange/divergence consistently. No production mask/field/solver was changed.

Initial postprocessing compared actual overlap area to nominal analytical1°
area, rather than the authoritative source-native full-rectangle area. At the
unchanged strict2e−12/1e−3 tolerance, ~1e−5 nominal/source differences incorrectly
made all full-wet flags false. Initial heat processing stopped before θ work;
zero-support selection/divergence records are retained. Corrected full-wet
support uses all original native areas and overlap scaling, with complete source
domain, **not a tolerance relaxation**.21,234 rectangles are full wet. The
canonical companion `geometry_support_corrected.nc` supersedes only the stale
flag in immutable `relative_shear_diagnostics.nc`; original monthly velocity,
transport and circulation-statistics bytes remain checksum-identical. Corrected
24-site selection and `footprint_divergence_authoritative_geometry.nc`/
`paired_exchange_implications_geometry_corrected.json` are authoritative for
postprocessing. Old zero-support outputs are not scientific results. No monthly
GSW processing or ocean trajectory was rerun to make this correction.

### Scientific decision and bounded next proposal

Conditional surface-through-H velocity is a useful first approximation on
supported resolution, especially strong-current vector direction, but not a
certified shallow/deep absolute mean. Absolute transport effects merit attention;
relative velocity error is not systematically greater in deep H. Vertical
covariance is secondary but locally nonzero in these examples. Reference/epoch,
T/SP convention/funnel, smoothing and support limitations prevent concluding
that this correction explains G/G2 observed discrepancy or that missing
anomalous ocean heat transport has been identified. Do not fit circulation to
reduce a temperature residual.

Retain annual24 and current production circulation. No immediate full-ocean
conditional transport integration or promotion. **One next action proposed, not
executed:** coeval monthly surface-reference comparison in North Atlantic30–50N,
80–40W, January2004–December2018, DUACS sea-surface ugos/vgos/adt,
`cmems_obs-sl_glo_phy-ssh_my_allsat-l4-duacs-0.125deg_P1M-m`.
[Official monthly service](https://data.marine.copernicus.eu/product/SEALEVEL_GLO_PHY_L4_MY_008_047/services),
[official manual](https://documentation.marine.copernicus.eu/PUM/CMEMS-SL-PUM-008-046-047-060-068.pdf).
Estimated180×160×320×3 float32 values≈110.6MB numeric payload; roughly0.1–0.2GB
with coordinates/QC, provider transfer size must be checked before acquisition.
No new archive acquired. Preserve MDT/version/reference/time-bound/vector/QC/error
metadata. Coeval DUACS may share MDT, so is not independent absolute truth.
True depth validation still needs reference/depth-resolved velocities (e.g. ADCP
or appropriately referenced Argo trajectory/parking observations), actual depth,
time/position/QC and bathymetry, surface through≈1221m plus a≈1250m bracket in
selected deep regimes. This requirement does not authorize another automatic
investigation. T/SP alone and relative-shear anomalies cannot establish absolute
velocity or full anomalous geostrophic heat transport.

### Resources and final verification

Pre-execution estimate600–1800s,2.5GB memory,300MB output. Monthly hydrographic
phase198.760s,peak714,801,152bytes; later rendering/hashing/analysis outside that
timer. Compact velocity/transport/profiles/error statistics, source identities,
three inspected figure families and exact phase sources retained; no complete
raw archives or trajectories duplicated. Exact storage in completion receipt.
Ten focused and575 full tests pass; one existing Starlette/httpx warning in full
suite, NumPy/netCDF ABI-size warning in isolated focused import without test
failure. Ruff lint/format passes356 files in the full established set. Final read-only preservation
checks F legacy/F seal/G seal/G2 seal separately, all inherited phase inventories,
external inputs, H archives and own seal. Exact prior document hashes only;
unknown/scientific mismatches remain blockers. Required maintained state and
this provenance now record the results, negative findings, qualifications and
rationale; exact final versions archived. No Git commit/push/publication is
performed. V04-H completes here; no automatic next experiment or V05.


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
[Blocked preparation report](v04h2_coeval_surface_reference.md).


## 31. V04-H2 — user-supplied daily DUACS, coeval reference and variability (11 December 2026)

### Dated supersession and immutable predecessors

User explicitly supplied daily DUACS and authorized resuming/completing H2.
This supersedes7December's monthly catalogue/authentication blocker: it does
not erase the catalogue discrepancy or failed dry run. Existing blocked logs,
configuration/report sources and research-document versions were inventoried
and archived before resumption. G2/H remain unpublished; verified completion
receipts/seals and fixed-path exact predecessor versions. Reused H's completed
full legacy verification rather than unnecessarily rehashing all legacy inputs.
No reset/stash/discard/overwrite of completed experiments. Current H2 live config/
report and maintained documents have explicit authorized superseding versions;
original manifests/outputs remain unchanged. No publication authorization.

### Actual acquired sources and monthly method

Five user-supplied raw NetCDF files under data/raw/duacs,3.3664GB total, actual
metadata productSEALEVEL_GLO_PHY_L4_MY_008_047, daily dataset
cmems_obs-sl_glo_phy-ssh_my_allsat-l4-duacs-0.125deg_P1D_202411,
DOI10.48670/moi-00148. File-level paths, exact sizes, SHA-256, full available
metadata and encodings are in [source inventory](../runs/scientific_analysis/v04h2_coeval_surface_reference/resumed_daily/raw_source_inventory.json)
and [completed report](v04h2_coeval_surface_reference.md). Metadata creation2024-
10-23 and manual MyOcean/ARCO subset dates11December2026 preserved. No additional
acquisition/authentication; the previous monthly100–200MB retrieval estimate does
not require approval for already supplied daily originals. Raw files unchanged.

Identical160×320 ascending grid,30.0625–49.9375N,−79.9375–−40.0625° east,
nominal0.125°. Exactly5,479 unique chronological midnight daily labels,1January
2004–31December2018, four leap days, no missing/duplicate/overlap records.
Variables ugos/vgos absolute east/north surface geostrophic velocity in m/s,
adt absolute dynamic topography above geoid in m, adt=sla+mdt. These are not
anomaly velocities. Raw files lack explicit MDT-version/independent geoid
realization/error/ice/coastal-QC variables. Official DT2024 QUID identifies
CNES-CLS2022 MDT, related/shared reference information with existing CNES means:
no independent absolute validation. Nominal grid spacing is finer than effective
optimal-interpolation resolution (location-dependent100-to-several-hundred-km
wavelengths); no single exact subset resolution/error bound is invented.
[PUM](https://documentation.marine.copernicus.eu/PUM/CMEMS-SL-PUM-008-046-047-060-068.pdf),
[QUID](https://documentation.marine.copernicus.eu/QUID/CMEMS-SL-QUID-008-032-068.pdf).

One source and one month loaded at a time; finite daily sums/counts produce
180 Gregorian month means with actual half-open bounds and expected/valid daily
counts, no second daily archive. Daily mapped analyses are not certified daily
time averages; their arithmetic monthly mean is not an exact continuous-time
integral claim. No day is zero-filled or invented.41,146 cells complete throughout,
10,054 always missing, no partial cell-months for all three variables. Missingness
cannot be uniquely partitioned into land/ice/provider exclusion. Raw decoded
NaNs retained. Primary analysis requires complete daily support for all3variables.
Monthly absolute fields, ADT, counts and bounds retained under processed data.
Coeval mean is equal180-month weight, not day-weighted15-year mean.

### Matched mean-reference and conditional layer diagnosis

Strict non-extrapolating bilinear sampling to original native contributors,
all positive corners finite; native A_jH_ju before footprint-area aggregation,
no surviving-contributor reweighting. Original physical areas/volumes/H unchanged.
524 original regional O02 candidate cells;404 common cells,77.3069% original
candidate area, all180months and retained H shear. Shallow one cell only: no
regional shallow population claim. Corrected H geometry evidence is reused;
no stale zero-support flag/output substituted and no production masks changed.

Four fields retained: CNES C, DUACS coeval D, C+meanδU_H, D+meanδU_H. Same native-
H transport-equivalent definition and identical shear correction; conditional
surface≈2.5dbar and Argo2004–2018 qualifications persist. Anchor difference
(D+δ)−(C+δ)=D−C within5.55e−17m/s. No Ekman rescaling/mixing into geostrophy.
Global-within-region signed anchor differences−0.367 east/−0.506 north mm/s,
vector RMS23.530mm/s, mean angle13.37°, RMS-speed ratio0.98166, volume-transport
RMS3.4398m²/s. Mean-shear correction6.850mm/s,0.9485m²/s; DUACS layer/surface
RMS-speed ratio0.98156, deep0.96424. Anchor difference≈3.44 times shear correction,
but not a unique epoch effect or an observational error estimate. Available
2004–2018 subset does not separately identify complete1993–2012 versus2004–2018
same-product means; processing, MDT, spatial representation and epoch all matter.

Original effective-H bins, CNES area-speed quartiles and descriptive overlapping
Gulf Stream30–40N/80–60W, extension35–45N/60–40W retained. Deep/intermediate
anchor RMS26.319/21.999mm/s. Strongest versus weakest quartile differences36.00/
13.11mm/s, direction changes3.15°/30.97°: weak-current angles unstable despite
smaller absolute differences. No fitted velocity correction or residual-driven
anchor choice. Complete signed/vector/ratio/transport/support statistics saved.

### Geostrophic variability, covariance and interpretation

Retained actual monthly absolute surface fields and both full180-record-mean
departures (seasonal inclusive) and primary local calendar-month anomalies
(15 samples per calendar month,2004–2018). H retained monthly **layer-integrated**
spatial shear corrections, so matching conditional layer variability is available
without hydrographic recalculation. Full monthly3D shear was not retained and
is not invented from regional summaries. Surface/shear alignment and identical
retained H values independently verified; no ocean integration.

Local vector variance averaged with original area is distinct from variance of
regional area-mean velocity. Surface/shear/layer calendar-anomaly RMS225.055/
6.576/224.232mm/s; signed dot covariance−2.06485e−4m²/s² (east−1.04898e−4,
north−1.01587e−4). Var(layer)=Var(surface)+Var(shear)+2Cov holds to9.71e−17m²/s²;
independence would incorrectly increase variance. This is componentwise/dot
covariance, not a complete cross-component covariance tensor. Deep/intermediate
shear RMS8.307/5.493mm/s, shallow1.719 only one site. Surface RMS231.811mm/s
including seasonality; seasonal vector variance0.0030864m²/s²,5.74% of total.
Annual-mean departure RMS92.226mm/s records resolved interannual structure,
not decadal skill. Calendar-anomaly RMS≈1.333 times coeval mean-current RMS
168.803mm/s,32.85 times mean-shear correction; velocity variance alone is not
heat transport importance.

Regional area-mean calendar-anomaly RMS4.357mm/s, much below typical local
225.055 because of spatial cancellation. Local area-mean lag1 east/north ACF
0.44117/0.26584, lag12−0.05602/−0.05745; regional-mean lag1 0.80207/0.60357,
lag12 0.27018/0.12251. Full lag1–12 and group-dependent variances, regional series,
seasonal/interannual metrics and local monthly absolute/anomaly/covariance fields
retained. ACF uses sample lag covariance/full-record squared-deviation norm,
not fitted decorrelation time or a stochastic generator.

### Decision, next boundary and verification

Coeval anchor does not overturn H's first-order conditional surface-through-H
conclusion; shared MDT/support/smoothing/epoch ambiguity precludes independent
absolute validation or robust mean replacement. Retain existing circulation,
annual24 and fixed late-winter single-layer architecture. **Close mean-circulation
representativeness for now**, without forward integration or promotion.

Recommend one bounded next **V04-I regional offline** anomalous depth-integrated
geostrophic transport acting on mean fixed-layer temperature gradients, on matched
Gulf Stream/extension support, with G2 observation-mapping controls. Variable-H
horizontal transport divergence and mass-balanced paired exchange must be handled
together with conservative shared-face/boundary ledgers; no isolated fitted heat
source or silent E3 replacement. Available H integrals do not determine full3D
anomalous heat covariance. Background gradients, vertical structure and signed
covariance must establish heat importance; velocity variance/residual-current
correlations alone cannot. V04-I/V05 not executed, no heat source calculated.

Estimate120–600s/1.5GB peak/350MB additional products excluding supplied raw.
Monthly stage13.106s,peak592,986,112bytes; analysis/rendering/hashing separate.
Three focused controlled tests and578 full software tests pass, existing Starlette
warning retained. Independent xarray monthly checks include all four leap
Februaries; strict missing support and covariance cancellation tested. Initial
test syntax typo preserved as failed evidence then corrected, no tolerance relaxed.
Two inspected figure families only. Final source/report/config/live-document
versions archived; exact final lint/software/preservation/storage receipts retained.
G2/H seals/receipts, blocked/pre-resume evidence, raw sizes/SHA-256, monthly hash,
new seal and read-only globetest verified. Only exact fixed-path superseded
versions are accounted for; unknown/scientific mismatches fail. No commit/push.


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
[Preflight report](v04i_anomalous_geostrophic_transport.md).


## 32. V04-I — anomalous geostrophic transport diagnosis, completed11December2026

This dated completion supersedes the pending-sign gate above. User explicitly confirmed **positive upward inflow**, restoring intended existing model convention, not a governing-physics change. The failed-sign counterexample, pending report/config/document snapshots and exact G2/H/H2 evidence remain immutable. No new acquisition, hydrographic processing, integration, source/circulation replacement, fitted forcing, publication or V05.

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

Three-month sensitivity sums the existing nonoverlapping three constituent midpoint intervals with actual durations, not a newly fitted smoother. Regional vector/source RMS0.11024/0.12872K/day; footprint residual RMS0.08698→0.15077K/day, so worsening persists. Effective-H gradient sensitivity increases primary vector RMS0.13951→0.16039K/day, three-month0.11024→0.12617; it does not remove the excessive scale. Surface-SST proxy and seasonal-inclusive sensitivities are separately retained (0.14034/0.14280K/day on primary matched intervals). These controls do not establish a complete uncertainty bound.

## Frequency overlap and slab-response scale

Unwindowed, demeaned rFFT uses nominal12monthly samples/year, with exact one-sided Parseval weights, separate from actual-day finite-interval budget weights. Source monthly spectra and component-wide179-interval spectra are distinguished; the latter use nominal monthly frequency only as a scale diagnostic. Removing calendar climatologies creates exact annual harmonics/notches in the180-month spectra, not physically measured absence of energy at those frequencies. No spectral peak is tuned or used to generate stochastic forcing.

Primary vector monthly variance bands: longer-than7yr0.00155566,1–7yr0.00640029,subannual0.02196878(K/day)²; paired state0.00196777/0.00882942/0.03434928. The15-year record provides only about two longest-band Fourier bins, not robust interdecadal statistics. Monthly-to-interannual power overlaps the original fixed-layer response; it does not demonstrate a useful dynamical model response.

Use established slab_gain with original H,gamma16.072239642825945 and optionally existing applied V04-A obduction rates, not the new anomalous face exchange. No coupled equation or ocean trajectory is integrated. Standalone spectral response variances are239.68/90.44K² for primary vector (gamma-only/+existing obduction),322.88/127.12K² paired state. Their unrealistically large local temperature scales are **not forecasts**, and show why an unmodified additive-source experiment is not yet defensible. Local slab filtering omits redistribution/advection/state-dependent feedback and is not the coupled ocean.

Signed filtered annual24 covariance is retained: primary vector−0.33102/−0.15928K² and paired state−0.57160/−0.25676K². Combined filtered variances are calculated from complex summed responses, not independent source-variance addition; signed reinforcement with atmospheric forcing is not presumed. Diagnostic variance gains cannot be interpreted as model gains.

## Acceptance, limitations and exactly one next action

Demonstrated: large conditional intermediate/deep heating, front/deficit concentration, modest shear correction, material state interaction/exchange switching, exact conservation/temperature/variance accounting and an **increased**, not reduced, matched residual. Not demonstrated: exact−H⁻¹∫u′grad(theta_bar)dz, observed absolute3D currents, a closed residual, an observational uncertainty bound or an accepted production source.

No additional physical parameter, layer, stochastic generator, current scaling, mean-circulation investigation or global acquisition is introduced. Existing physical/numerical settings and annual24 remain. No automatic integration recommendation: face reconstruction and variable-H/depth-gradient representativeness must be controlled first. Minimum information for a true3D product would include monthly depth-resolved velocity/reference and matching depth-resolved mean-temperature gradients/covariance and vertical-exchange constraints; retained layer integrals alone cannot provide it. This is a limitation, not authorization for new data.

**One next action remains the bounded native-versus-footprint paired snapshot benchmark described in the decision.** Use already saved regional model states/DUACS surface anomalies and strict matched wet geometry to isolate operator/mapping error; no new trajectory or acquisition. It would test diagnostic fidelity, not validate observed transport. Do not execute it here.


### Verification and exact version accounting

Eleven focused and589 full tests pass, retaining existing Starlette/httpx warning; Ruff362files. Sign/constant-state/shared-face/variable-H/switching/unknown-support/anomaly/time/covariance identities pass unchanged. Main numerical phase5.828s versus estimated180–900s/1.5GB/150MB, excluding later phases. Three figure families inspected, original renderings retained. Canonical dimension labels correct generic heat-flux key suffixes without changing W/m² values; physical_exchange_support masks partial-face scratch buffers outside complete304core, with original hashes and unchanged accepted values/masks. No production changes.

Final exact source/config/report/live-document bytes archived. Verify parent G2/H/H2 seals/receipts, immutable sign-preflight and parent inventories, scientific input fingerprints, own seal and read-only globetest. Only exact documented predecessor versions can account for maintained-record updates; scientific/unknown mismatches fail. Reuse valid previously sealed legacy proof rather than unnecessary whole-archive repetition. Exact final software/preservation/storage receipts retained with results. Scientific decision: no integration recommendation; exactly one proposed regional native-versus-footprint snapshot diagnostic, not executed. [Completed report](v04i_anomalous_geostrophic_transport.md).

Final dimensional clarification: canonical observed-temperature statistics use K/K², not the generic tendency-estimator suffixes; the intermediate labelled statistics are preserved and values unchanged. Regional-mean residual variance reassembly is independently verified in addition to the grouped local identity.

Predefined effective-H gradient sensitivity also retains original-G scale-only R-minus-source magnitude/covariance identities: primary0.15181 versus corrected-gradient0.16804K/day RMS. These are explicitly not operator-consistent closures and do not rescue the negative result.


## 33. V04-I2 — native/footprint anomalous transport representativeness, completed11December2026

User authorized one bounded offline benchmark after completed I. No integration/acquisition/source promotion or publication. This dated completion supersedes I’s unexecuted benchmark proposal, not its results or negative residual evidence. The positive upward-inflow clarification remains authoritative. G2/H/H2/I receipts/seals and exact document predecessors verified; canonical I units and masked exchange reused. All historical products/configs and failed-sign evidence retained unchanged.

## 1. Independent physical scale reproduction

Re-read the retained absolute monthly DUACS source, rather than merely copying I tendencies. Strictly interpolate to original0.25° contributing locations, apply original A_jH_j/ΣA_jH_j weights through a separate sparse aggregation, compute local15-sample calendar climatologies for all180months, and independently compare the surface anomalies with H2. Add the retained relative-layer shear only for reproducing I’s **conditional layer** vector product. Benchmark operators below all use **surface-only** anomalies consistently.

Background is the authoritative O01-T absolute fixed-layer potential-temperature mean. Independent east/north finite differences use spherical distances Rcos(phi)Δlambda and RΔphi in metres, R=6371000m; grad in K/m, velocity east/north m/s, sign−u′gradTheta, conversion86400s/day. No Coriolis inversion is performed: DUACS supplied east/north conventions are retained. Native-H weighting, chronological calendar alignment and original areas are explicitly preserved.

Strict reproduction of I on404cells/all180months has maximum error**1.35e-15K/day**. An initially stricter high-precision comparison exposed the original coordinate-array float32 trigonometric metric arithmetic: retaining float64 distances changes individual products by at most**6.65e-08K/day**. Both versions are saved. Matching the original metric precision restores strict reproduction without loosening tolerance or changing I. This negligible numerical sensitivity cannot explain the large heating.

Untrimmed empirical distributions (unweighted point/month quantiles; physical-area weights used for comparisons/correlations):

| Quantity | min | p10 | median | p90 | p99 | max |
|---|---:|---:|---:|---:|---:|---:|
| Velocity magnitude m/s | 0.00042901 | 0.0435786 | 0.144506 | 0.362239 | 0.64007 | 1.28436 |
| Background B gradient K/100km | 0.0496843 | 0.219843 | 0.527839 | 2.53643 | 4.12144 | 4.37712 |
| Actual current/gradient cosine | -1 | -0.942555 | 0.0102132 | 0.945476 | 0.999438 | 1 |

No inconvenient extreme, source amplitude or direction is clipped in calculations. Actual signed zonal/meridional products are retained, not speed×gradient magnitude alone. On404cells with actual month-day/area weights, zonal/meridional/total RMS0.090483/0.160891/0.174477K/day. Signed means−1.2355e−6/+2.0695e−7/−1.0286e−6K/day; signed zonal–meridional covariance−0.00181534(K/day)² exactly reassembles the total variance. Regional-mean variance is distinct from local-variance averages.

Across local cells, heating variance has original-area-weighted correlation0.74088 with gradient magnitude,0.40560 with current RMS, and−0.07828 with mean squared alignment. Concentration is more strongly associated with sharp background gradients than with current magnitude in these comparisons. These factors are correlated and heating is their product: this is **not a unique causal or independent variance decomposition**. Broad positive/negative alignments are retained; a near-zero median cosine does not imply small instantaneous heating.

## 2. Four background-gradient representations

- **A:** original model annual background SST-gradient proxy; retain original surface/epoch qualifications, not a newly coeval layer field.
- **B:** gradient of geographically varying fixed-layer mean potential temperature, as in I.
- **C:** direct vertical average of horizontal mean potential-temperature gradients on common pressure surfaces, then integrate to each original native H before aggregation.
- **D:** I’s approximate variable-H correction, gradTheta−(Tbase−Theta)gradH/H. It is not assumed exact for a mixed-H footprint.

Direct C is bounded to16 examples (8intermediate,8deep), selected **before C evaluation** as median and strongest B-gradient representative per H/current-speed stratum. Example selection uses unweighted speed quartiles; benchmark population quartiles below use original area. The77 distinct target/cardinal-halo profiles are a small regional subset, not global hydrographic reprocessing. Retain up to49 source pressure levels2.5–1250dbar where supported; only original positive native-H weights enter the integral.

Reconstruct monthly absolute original RG T/SP, then qualified GSW3.6.19 SA and potential temperature referenced0dbar **before** temporal averaging. Preserve the original conditional ITS90/PSS78 interpretation, both pressure-dependent mapping masks, BATHYMETRY_MASK==1 policy, finite SP≥0 and contiguous supported prefixes. No gap bridging, lower extrapolation, invented intermediate states or temperature clipping. Upper cap is the original constant shallowest profile from0to2.5dbar depth. Pressure dbar is not geometric depth; original pressure-to-depth/native-H quadrature is retained.

Horizontal gradients are taken on common surfaces **before** variable-H integration. A pressure surface is only an approximation to a common geometric-depth surface; latitude/depth-coordinate differences remain a qualification. Multiplying integrated C by a surface-uniform anomaly is conditional, not the exact depth-resolved velocity×temperature-gradient product. Full monthly3D shear was not retained by H/H2 and is not invented here.

| Gradient | Vector RMS K/m, selected16 | Surface-uniform heating RMS K/day | RMS heating difference from C | Mean angle from C ° |
|---|---:|---:|---:|---:|
| A | 1.9640741e-05 | 0.200891 | 0.082975 | 18.934 |
| B | 2.0756658e-05 | 0.223768 | 0.051377 | 10.565 |
| C | 2.3762196e-05 | 0.261397 | 0.000000 | 0.000 |
| D | 2.3928856e-05 | 0.262901 | 0.005585 | 1.249 |

These are matched **selected-example** physical-area comparisons, not regional area estimates. C is larger, not smaller, than B here. Intermediate C/B heating RMS0.28864/0.24827; deep0.23191/0.19709K/day. D closely approximates C in these examples (overall difference0.005585K/day; deep D/C0.231946/0.231909). Signed east/north differences, angles and a separate9-example intersection with native-operator support are saved; on that9-example intersection B/C heating0.22105/0.26194K/day. A/B/C/D all use the same surface anomalies and support within each contrast.

A controlled horizontally uniform but vertically stratified field on common geometric-depth levels gives **zero direct horizontal gradient and advection**, even with variable H; its layer means differ. The exact production common-level derivative and original vertical quadrature are exercised. Stored C is independently reproduced bitwise from the retained converted profile means without rerunning hydrography.

This verifies noncommutation of a variable-H layer average and horizontal differentiation. It does **not** make D a replacement for mass-balanced vertical exchange. Gradient comparisons are standalone; no horizontal correction is added twice to the paired benchmark or used to remove exchange. A’s surface/epoch differences and C’s pressure approximation prevent treating all A−C differences as pure vertical bias.

## 3. Native versus footprint snapshot design

**Native terminology:** the actual E3 solver grid is0.5°, including its original polar geometry. Original source currents/H are0.25°, observation footprints1°, DUACS nominal0.125°. No nonexistent0.25° model temperature trajectory is invented. N1 evaluates the original **solver-native** E3 geometry and established MaskedMUSCL MC reconstruction; N2 uses the identical geometry/faces with first-order donor traces; P1 uses existing I footprint shared-face donor geometry.

Prepare H_j*u_surface_prime on original0.25° native contributors, strictly sampled from monthly DUACS. Original native boundary-face transports are conservatively summed with the established outer-face routine to E3 faces. Original supported mean E3 east/south transports, including original mean Ekman, are unchanged in reference/perturbed contrasts. Add **only** anomalous geostrophic transport: no duplicated anomalous Ekman heating, new mean anchor or H/shear correction in this surface-only operator benchmark.

Outside the supplied rectangle, unknown ocean anomalies remain NaN, never zero; authoritative original land faces alone retain known impermeable zero. Complete known faces over all60months are required. The regional kernel has2,233 supported E3 core cells, with known tracer halos; original independent-interior/dependency screening is applied. An independent **two-full-cardinal-ring** check confirms every contribution to all284accepted footprints is safe under any changed donor direction, not just mean flow. Unknown open inflow temperatures are never substituted. Diagnostic restrictions do not alter any production mask or boundary.

Original O02 physical-volume observation weights project native tendencies **before** comparison.326footprints meet the preliminary native mean-reference interior screen; the full common N1/N2/P1, tracer and all-date intersection is284cells,70.6351% original H2 area. Intermediate167cells,62.9244% original group area; deep117cells,86.1530%. No shallow population inference. Complete contributor support is required, not partial-weight renormalization. All284also pass the all-donor halo check; no support was selected by heating magnitude.

A physically referenced known synthetic native background is built by the original normalized overlap-volume-transpose lift P (not an exact inverse) of the qualified O01-T mean layer field. P1 receives its original O02 projection, not a different field chosen for a favourable result. This **is not native observational truth or the model’s original SST field**; it makes the tracer information in the controlled comparison explicit. Physical V04-A base means are lifted/projected in the same way. Unknown base values exclude comparisons. B0/D0 both used known zero incoming anomaly, so benchmark base anomaly is0while absolute base temperature remains its nonzero physical background.

Evaluate background alone, background+B0 endpoint anomalies, and background+D0 endpoint anomalies, separately. Model state files are read by reference; no trajectory is rerun or copied to output. Exactly60monthly labelsFebruary2008–January2013; each stored endpoint is at the following month boundary (March2008–February2013), not an Argo monthly mean. Pairing these endpoint snapshots with contemporaneous DUACS monthly means is explicitly approximate, not an actual integrated transport budget. Actual endpoint times and velocity month labels are retained. Calendar-day statistical weights are used identically within contrasts; they do not turn snapshot tendencies into process integrals.

N1/N2 are compared with the same physical background/base/model states. P1 receives their physical-volume projection, intentionally losing subfootprint tracer information. The additional control re-lifts projected model anomalies to the **same native MUSCL** geometry, keeping background/base fixed, to quantify anomaly-information loss separately. It is not another circulation choice.

**Exact conservative native-to-footprint face summation is unavailable:** E3 centres0.125+0.5n imply faces0.375+0.5n, whereas Argo rectangles have integer-degree edges. They do not coincide; neither original source faces provide exact cut-face fluxes. No cut-cell geometry, unknown tracer or within-cell flow was invented to force compatibility. Only0.25→0.5° outer-face summation is exact. Consequently N2−P1 includes geometry/face aggregation, centre interpolation, projected tracer and exchange effects and is not uniquely attributable to one of them.

## 4. Controlled quantitative results

All values below are paired **reference-versus-perturbed differences**, including positive upward inflow and local downward departure, in K/day. They retain raw signed means; unlike I’s final forcing-anomaly products, snapshot differences are not separately calendar-centred. This distinction, populations and time operators prohibit casually comparing an overall I interval RMS with a benchmark snapshot RMS.

| Condition | N1 MUSCL RMS | N2 native donor RMS | P1 footprint donor RMS | RMS N1−N2 | RMS N2−P1 | RMS N1−P1 |
|---|---:|---:|---:|---:|---:|---:|
| Background (identical B0/D0) | 0.164276 | 0.170350 | 0.169358 | 0.032296 | 0.075481 | 0.082749 |
| Background+B0 | 0.163116 | 0.168454 | 0.167057 | 0.031451 | 0.074185 | 0.081410 |
| Background+D0 | 0.168522 | 0.173074 | 0.170346 | 0.033347 | 0.074779 | 0.083305 |

Background signed means N1/N2/P1=−0.015833/−0.018120/−0.030155K/day. First-order reconstruction changes local fields materially (0.03230K/day background difference), but reduces/increases overall source RMS only modestly: native MUSCL0.16428 versus donor0.17035. It does not explain away the excessive scale. N2−P1 geometry/mapping/paired difference0.07548 and N1−P1 total0.08275 are large local disagreements even though aggregate RMS magnitudes are similar. No operator was chosen because of an Argo residual.

| Case/regime | Cells | N1 RMS | N2 RMS | P1 RMS | RMS reconstruction difference | RMS mixed geometry/mapping difference |
|---|---:|---:|---:|---:|---:|---:|
| B0/H_50_150 | 167 | 0.197141 | 0.203273 | 0.200563 | 0.038317 | 0.087082 |
| B0/H_ge150 | 117 | 0.095600 | 0.099661 | 0.101763 | 0.017506 | 0.050397 |
| B0/Gulf_Stream | 85 | 0.181072 | 0.188077 | 0.185525 | 0.034858 | 0.083391 |
| B0/Extension | 135 | 0.177462 | 0.181664 | 0.176901 | 0.033525 | 0.073850 |
| D0/H_50_150 | 167 | 0.203893 | 0.208958 | 0.204513 | 0.040774 | 0.087710 |
| D0/H_ge150 | 117 | 0.098123 | 0.102078 | 0.103760 | 0.018096 | 0.050968 |
| D0/Gulf_Stream | 85 | 0.190414 | 0.196413 | 0.191506 | 0.037732 | 0.084132 |
| D0/Extension | 135 | 0.181226 | 0.184748 | 0.179465 | 0.034891 | 0.074836 |

Original CNES-speed physical-area quartiles, median B-gradient regimes and geographical front boxes retain full signed/component/RMS/local/regional statistics. Gulf Stream30–40N/80–60W and extension35–45N/60–40W overlap; do not sum them. Difference maps concentrate in fronts/extension and some deep-H margins, not only weak-current or shallow cells. Depth/regime differences do not justify source attenuation or clipping.

### State interaction and tracer information

Actual background-to-background+saved-state interaction RMS N1/N2/P1: B0 **0.01672/0.01579/0.02017**, D0 **0.02523/0.02342/0.02628K/day**. MC limiter and exchange/donor changes are evaluated on each total field; these are actual differences, not asserted linear superposition of independently traced temperatures. Background values are identical across B0/D0, verified exactly.

Model-anomaly projection/re-lift causes footprint round-trip RMS0.009587K B0 and0.016309K D0. Corresponding native MUSCL tendency-difference RMS is0.007918/0.012717K/day. Background layer/base round-trip differences relative to original I fields are0.084615/0.093128K, so the benchmark background is explicitly distinguished from raw observational footprints. Round-trip temperature loss is not a complete native information-error bound. G2’s smoother model states cannot bound errors in much sharper observed anomalies or gradients.

### Paired exchange and direction switches

Conservative horizontal flux, D*T_cell correction, positive upward relaxation and their interactions are retained separately. Large horizontal/divergence terms cancel; they are not independent source variances. On the background, projected native vertical-difference RMS0.033240 versus P1 0.063203K/day; N2−P1 vertical difference0.054599K/day. It materially contributes to operator disagreement, without uniquely separating all geometric causes.

On identical284cell/month-day support, RMS upward-rate anomalies are **2.529209e-07s⁻¹ native**, **4.703146e-07s⁻¹ P1**. Native mean rate anomaly1.024837e-07 versus P11.90837e-07s⁻¹. Taking positive parts, projecting and changing face geometry do not commute.

The physical-volume-weighted fraction of contributing native cells switching divergence sign is36.960%; the footprint event fraction is42.927%. These are **different event definitions**, not a direct classification accuracy. Both use total reference-plus-anomaly divergence; no max(D_prime,0). Transport-only re-evaluation independently reproduces the stored native/P1 background vertical tendencies without loading or advancing trajectories.

### Exact contrast algebra and signed covariance

N1−P1=(N1−N2)+(N2−P1) holds exactly on matched support. For B0 background+state, reconstruction variance0.00073833, mixed geometry/mapping variance0.00514287, signed covariance+0.000064782 yield combined0.00601076(K/day)². Maximum grouped two-way variance reassembly error5.20e−18. No independence is assumed.

The three-way matrix additionally includes N1_lifted−N1true. Its sum targets **N1_lifted−P1**, not the previous N1true−P1. B0 covariances of tracer-loss difference with reconstruction/mixed difference are−1.08479e−5/−3.72465e−5; D0−7.56294e−5/−0.000117364(K/day)². These signed terms prevent assigning independent error fractions. Three-way reassembly errors1.73e−18. This exact contrast algebra does not establish uniquely independent physical observational errors.

## 5. Relation to original I and observed residual

On explicitly intersected284cells and60source calendar labels, original I conditional-layer/surface-only/observed-state monthly RMS are0.173264/0.173790/0.205157K/day; original G B midpoint residual scale0.092453K/day. Those are contextual scales: the G intervals are actual midpoint gaps while benchmark temperatures are endpoints, and original I uses observed rather than simulated state interaction and its own calendar centring. No native array is compared directly to footprints without the original volume operator.

N1−P1 disagreement0.08141/0.08330K/day for B0/D0 is comparable to that residual scale. But it is a controlled synthetic known-state operator discrepancy, **not measured observational error**. It is not subtracted from the observed residual, and no new augmented observational residual is optimized. Original I’s internally matched residual worsening remains unchanged. Similar overall native/footprint RMS does not validate local phase or exchange, nor does the largest disagreement justify choosing a favourable operator.

## 6. Readiness decision and limitations

Demonstrated: large tendencies reproduce independently; directly integrated supported gradients do not remove them; MUSCL versus donor is a material local effect but not an overall scale collapse; geometry/mapping/paired exchange contributes larger differences; information loss and signed covariance are nonzero. The physical sign/conservation convention is correct. The excessive magnitude therefore is not just a seconds/day, east/north sign, native-H weighting or coordinate-roundoff mistake.

Not demonstrated: exact3D anomalous geostrophic heat transport, observed absolute layer-velocity truth, validated vertical exchange, observational error bounds or readiness for coupled historical integration. Native background/base are qualified lifted fields, DUACS/Argo resolutions and references differ, pressure gradients approximate common-depth gradients, source/state snapshots omit unresolved submonthly covariance, and modeled states are smoother. Surface-uniform transport is not justified through H merely because a mean-shear correction was modest. The I observed-state interaction must not be prescribed as independent external forcing.

**No candidate is approved for subsequent integration.** A future revisit would need matched depth-resolved velocity/reference, supported background gradients/covariance and vertical-exchange information, with a fully face-consistent coupled operator. T/SP alone cannot provide independent absolute velocity. Existing profiles could support further conditional regional reconstruction, but that is not independent validation or authorization for another open-ended diagnostic sequence. Do not infer uncertainty is solved by choosing the smallest RMS, a velocity scale factor, a fitted gradient or clipped extreme.

**Exactly one next action is deferral of this integration/source branch pending those physical constraints.** Preserve the present reference and the diagnosed negative evidence for the dissertation. No additional acquisition, new simulation, source implementation, seasonal H, circulation replacement, fitted forcing, stochastic generation or V05 is started.


### Verification, provenance and completion

Six focused and595 full software tests pass, original Starlette/httpx warning; Ruff365files. Native donor/MUSCL net constant-temperature and reference invariance, variable-H common-depth control, positive upward and direction switching, internal/restricted-boundary ledgers and exact signed covariance reassembly pass. Initial test wrongly required each cancelling flux component vanish; corrected to the specified net criterion/component cancellation/unchanged vertical relaxation without tolerance change. Numerical precision, encoding and source-mask normalization attempts retained, no parent or scientific values silently rewritten. All284accepted cells have two complete native rings under changed donors; the source guard enforces this, not just mean-flow support.

Bounded16example/77profile monthly conversion is not full global hydrography. Saved B0/D0endpoints read only, no trajectory or daily archive duplicated. Estimate300–1200s/2GB/200MB recorded before execution; actual storage in completion receipt, no unmeasured runtime or memory invented. Two inspected figure families, compact controlled parts/masks/timestamps, converted means/counts, exact source and snapshot fingerprints retained. Native-to-footprint sum unavailable because offset faces require new cut-cell assumptions; no artificial zero outside supplied rectangle.

Final exact source/config/report/live-document versions archived. Strict parent G2/H/H2/I, scientific/snapshot input, own seal and read-only globetest preservation pass with only exact authorized predecessor-document accounting; no scientific-path exemption. No commit/push/publication. One next action: defer anomalous-source/integration branch pending physical depth/gradient/exchange constraints, not another open-ended tuning sequence. V05 not started. [Completed report](v04i2_anomalous_transport_representativeness.md).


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


## 35. V04-J — complete historical surface-flux replay, scientific completion12December2026

This dated completion supersedes the in-progress entry above. User explicitly closes anomalous-geostrophic work at I2deferral and authorizes exactly J1plus a freshmatched control and, after ALL checks, publication of completed G2/H/H2/I/I2/J. No old physics/reference/source is silently changed.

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


### Verification, historical versions and scoped publication

597full tests including all595predecessor tests and2source tests pass, original Starlette/httpx warning; Ruff369files.240case audits,8bounded checks and all source/boundary/heat/quadratic identities pass unchanged. No model interval rerun; response-only missing-constant-import recovered after main statistics completed, exact phase source versions retained. Main production1769.535s, estimate1800–3600s/2.5GB/4GBincremental; actualfinalstorage in receipt. Three inspected figure families; log-colour variance display retains full numeric range and nativeextremes, original renderings preserved.

All inherited package/physical parameter files, references and G2–I2scientificproducts remain immutable; experiment-local gamma0construction uses accepted kernels. Exact pre-J maintained documents and in-progress versions archived; only exact Git/sealed/current maintained-version accounting allowed, never scientific input exceptions. Globetest read-only, no new data or V05. User explicitly authorizes descriptive chronological normal commits and push to existing PrKrD/ssta-model upstream after acceptance; no forcepush, historyrewrite, reset/stash or unrelatedchanges. Explicit paths only; all data,DUACS,generatedruns,localreceipts,caches,credentials excluded. Historical reports/receipts claiming no publication remain accurate for original execution dates and unchanged; this later publication accounts for the accumulated work. Exact publication commit(s),branch,sanitizedremote,remoteverification and finalstatus/successor genuineblocker recorded in ignored completionreceipt, not fabricated here. [Complete report](v04j_complete_flux_replay.md).

## V04-J2 — controlled positive damping bracket authorized, 12 December 2026

The user identified that prior trajectories nearly all share gamma
16.072239642825945 W/m²/K and J linked adding radiation with removing explicit
damping. V04-K is postponed for a controlled B0 sensitivity at exactly 8 and
24 W/m²/K with two fresh matched controls. This is sensitivity, not optimization.
Original annual24 maps/PCs remain fixed, conditional on their unresolved SST
feedback overlap; no re-estimation, source adjustment, subsurface anomalies or
radiation. The V03-G audited source fingerprint and exact uniform value are
verified, without rerunning feedback estimation. Spatial coefficient spread is
not uncertainty of its area-weighted mean; SST-derived feedback need not equal
fixed-layer feedback. The positive upward-inflow convention is retained.

Preflight verifies J completion, publication and scientific-input fingerprints.
Exact pre-J2 maintained documents are archived in J2 predecessor_documents;
original manifests remain unchanged. The J2 preparation estimate is3000–6000s
for four integrations/checks,3GB peak RAM and7GB output cap. Local surface and
separately obduction-inclusive transfer diagnostics completed before production,
using574 retained monthly annual24 PC samples, a clearly labelled regular-month
frequency approximation and no coupled-model forecast claim. One initial output
folder-creation failure occurred before any state/integrated interval; its start
marker, exact code and log remain under preintegration_attempt. Directory
creation was corrected; no completed interval was repeated. Scientific results
and final acceptance remain pending. No new acquisition, J3, K or V05.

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
[Complete J2 report](v04j2_damping_sensitivity.md).

The previous pending/in-progress entries are superseded by this dated completed finding; their original bytes remain archived. Full quantitative methodology, results and negative evidence are in the linked experiment report, part of this cumulative research account.

### V04-J2 detailed quantitative methodology and interpretation

### Controlled surface damping sensitivity: complete quantitative account

**Scientific execution and numerical/software acceptance complete; no reference promotion.** V04-K is
postponed because earlier sensitivities mostly retained one uniform coefficient,
while V04-J linked radiation addition and explicit-damping removal. This experiment
isolates gamma relative to B0: J2-L=8 and J2-H=24 W/(m² K), each with a fresh
transport-free matched boundary control. B0 and its control are not rerun.

## Controlled definition and interpretation

[Configuration](../configs/v04j2_damping_sensitivity.toml) preserves annual24
reconstructed turbulent and anomalous Ekman forcing, zero incoming subsurface
anomaly, original fixed H/A/V, CNES/E3 mean transport, positive upward inflow,
kappa1000,rho1025,cp3990 and half-day CN/ABA,CFL0.25,CG rtol1e−14. Only gamma
changes. Each case/control starts exactly zero1February2008, advances60 actual
calendar intervals and retains61 endpoints through1February2013. No radiation,
forcing amplitude change, empirical map, fitted parameter or model-default change.

The prescribed map/PC representation remains fixed deliberately; its possible
SST-feedback overlap is not resolved by this conditional sensitivity. The
conservative paired equation remains
`V*dTdt = -sum(F_out*T_face) + B_up*T_base - B_down*T_cell`.
Fresh controls share the corresponding gamma and sources, retain diffusion but
omit advection/obduction. Their actual endpoints provide the original physical-time
boundary interpolation. Thus changing gamma also changes the external thermal
reservoir; this is part of the controlled model response, not an isolated interior
operator attribution.

## Exact coefficient provenance

Reuse [V03-G](v03g_surface_feedback.md), its exact retained321906537-byte feedback
source SHA256 fd7a8e2c9d8e77d1ce0311060c317de94cea56373f2287fdf1fcf5f6fa3d9489
and audited primary turbulent lag1 estimator
`-Cov[SST(t-lag),Q(t)]/Cov[SST(t-lag),SST(t)]`.
Positive lag means SST leads flux. April1979–October2026 response months have571
pairs for lags1/2/3 with individually centred paired segments. Original ocean,
complete record,all-month ice≤5%,SST SD≥0.1K and all-lag positive covariance/
correlation≥0.2 requirements are unchanged. Finite positive reliable primary
lag1 estimates outside±20° are pooled with spherical physical-area weights.
This exactly reproduces16.072239642825945 from303211cells and176.800672million
km². The retained source fingerprint and exact audited result are verified,
not re-estimated or fitted against Argo.

Original spatial unweightedp05/median/p95=6.39267/15.20481/25.82368. This supports
the prescribed8/24 bracket as empirical spatial context, **not a confidence
interval for the global mean** or an identified fixed-layer feedback. Original
basin/lag,detrending and ENSO sensitivities remain significant; positive reliable
support alone does not establish independence of SST-leading atmospheric forcing.
SST and fixed-layer temperature differ seasonally; their coefficients need not
be interchangeable. No optimal gamma will be interpolated from this bracket.

## Analytical diagnostics before integration

Surface rate is gamma/(rho cp H) in s−1; timescale is its reciprocal, reported in
days. Separately labelled effective local rate adds original supported paired
obduction lambda; neither calculation contains horizontal dynamics or external
boundaries. Unit initial anomalies decay as exp(−rate*time), with both temperature
signs relaxing toward zero. The same actual annual24 maps act on all574 original
standardized monthly PCs,January1979–October2026. A centred one-sided periodogram
of the retained total turbulent+Ekman tendency is multiplied by
`1/(rate²+(2*pi*frequency)²)`, with frequency in Hz. Fixed source variance and
response variance remain distinct. The regular monthly-index transform uses a
365.2425-day mean year, explicitly an approximation to unequal calendar spacing;
production uses actual calendar intervals. No intermediate states are invented.
The47.8-year finite monthly forcing sample and local stationary slab cannot
establish interdecadal coupled-model skill or forecast the coupled response.

## Preservation and execution

J publication and completion proofs,667 source fingerprints and exact retained
feedback-source bytes pass preflight. Pre-J2 maintained-document bytes are
archived; historical manifests remain unchanged. Production code is frozen and
phase-archived. The initial attempt failed on a missing output directory before
any state/interval; its log,start marker and exact code remain immutable in
preintegration_attempt. Added directory creation only; no integrated interval
repeated. Estimated four-trajectory/check runtime3000–6000s,peak memory3GB,
output cap7GB; no new acquisition. All original acceptance gates remain in force.

## Controlled temperature response

All quantities use original O02 physical-volume mapping, original common support
and area-weighted population local temporal statistics. Model samples are actual
month-end states, **not monthly mean observations**. Argo is the original monthly
mapped estimate on identical months/footprints; mapping/measurement and temporal
representativeness limitations remain. The saved observed EOF basis spans2008–2018;
it is distinct from this five-year self-EOF calculation. No observed target or
support was changed to improve a result.

| Record | Local variance K² | /Argo | Regional variance K² | Local lag1 | Regional lag1 | Pattern r | EOF1 fraction | Signed mean K |
|---|---:|---:|---:|---:|---:|---:|---:|---:|
| Argo_A | 0.181189 | 100.00% | 0.00102579 | 0.57593 | 0.82694 | 1.00000 | 0.10424 | -0.035325 |
| J2-L | 0.060058 | 33.15% | 0.00086936 | 0.82742 | 0.94487 | 0.18636 | 0.29088 | +0.002178 |
| B0 | 0.042920 | 23.69% | 0.00059819 | 0.79354 | 0.92530 | 0.24293 | 0.28348 | +0.003166 |
| J2-H | 0.033841 | 18.68% | 0.00045506 | 0.76227 | 0.90869 | 0.27734 | 0.27371 | +0.003293 |
| J2-L_control | 0.092004 | 50.78% | 0.00091413 | 0.88320 | 0.94381 | 0.35201 | 0.37062 | +0.016069 |
| B_control | 0.060342 | 33.30% | 0.00067370 | 0.84586 | 0.92865 | 0.39204 | 0.28581 | +0.011359 |
| J2-H_control | 0.045429 | 25.07% | 0.00052353 | 0.81223 | 0.91439 | 0.41227 | 0.27701 | +0.008829 |

| Region/H group: local variance K² | Argo | J2-L | B0 | J2-H |
|---|---:|---:|---:|---:|
| H_lt50 | 0.179761 | 0.135918 | 0.090870 | 0.067778 |
| H_50_150 | 0.188979 | 0.069630 | 0.048689 | 0.037840 |
| H_ge150 | 0.159940 | 0.025271 | 0.021705 | 0.019060 |
| North Atlantic | 0.249427 | 0.093693 | 0.070531 | 0.056748 |
| North Pacific | 0.244066 | 0.123322 | 0.084015 | 0.064045 |
| South Atlantic | 0.206617 | 0.035292 | 0.026878 | 0.021896 |
| Southern Indian Ocean | 0.201085 | 0.034153 | 0.026514 | 0.021835 |
| Gulf_Stream | 0.508228 | 0.209503 | 0.162186 | 0.131874 |
| Extension | 0.912264 | 0.140814 | 0.115197 | 0.097927 |
| Kuroshio | 0.617673 | 0.067394 | 0.056767 | 0.048683 |
| Agulhas | 0.424188 | 0.052644 | 0.041652 | 0.035071 |

Lower damping raises global variance **39.93%**; stronger damping
lowers it **21.15%**. Deep-H variance rises only
**16.43%**,
reaching only **15.80%** of observed.
There is no aggregate full-model shallow overshoot at gamma8, but its shallow
control variance0.19246 exceeds Argo0.17976. Local overshoot and all original
geographical ratio maps are retained, not hidden by global aggregation.

Reduced damping increases local/regional persistence and EOF concentration;
stronger damping modestly reduces those excesses while worsening the variance
deficit. **Spatial coherence does not follow that persistence trend:** at
400–800km all four principal basins become slightly less coherent at gamma8
and more coherent at gamma24, while all remain substantially too coherent.
Stronger damping is therefore not a uniform spatial-structure improvement. This is the expected competing amplitude/memory response, not an
unqualified improvement at either endpoint. Primary pattern correlations likewise
favour stronger damping, not the larger-amplitude case. Signed area/time means
stay small; native extrema are retained below, without clipping or recentering.
Full monthly native signed-mean series quantify drift separately from centred
variance. The undamped complete-flux J1 drift is not reproduced by this bracket.

| Record | Absolute EOF1 K² | Observed five-mode projection K² | Five-EOF subspace mean squared cosine |
|---|---:|---:|---:|
| Argo_A | 0.018887 | 0.031875 | 1.00000 |
| J2-L | 0.017470 | 0.016027 | 0.21877 |
| B0 | 0.012167 | 0.010986 | 0.22860 |
| J2-H | 0.009263 | 0.008299 | 0.23070 |

Larger absolute EOF/projected energy does not prove correct patterns; lower
damping slightly worsens the five-mode subspace comparison. Complete spectra,
explained fractions, projection scores' autocorrelations and mode/sign matching
are retained. Native texture uses the existing neighbour/checker definitions,
separate from common-footprint spatial pair statistics; no new smoothness guard.

| Record | Native minimum K | Native maximum K |
|---|---:|---:|
| J2-L_control | -4.933304 | 3.547923 |
| J2-L | -3.198256 | 3.076751 |
| J2-H_control | -3.173889 | 2.965747 |
| J2-H | -2.409705 | 2.424324 |

| Robustness: local variance K² | Argo | J2-L | B0 | J2-H |
|---|---:|---:|---:|---:|
| calendar_removed | 0.163598 | 0.057165 | 0.040215 | 0.031293 |
| first_year_excluded | 0.181744 | 0.062335 | 0.045341 | 0.035936 |
| first_year_excluded_calendar_removed | 0.157698 | 0.058489 | 0.041763 | 0.032580 |
| interior | 0.189648 | 0.057753 | 0.041887 | 0.033339 |

The amplitude ordering survives calendar removal, first-year exclusion, both
combined and the original fully supported≥100km interior. This is not a primary
mask replacement. All principal-basin distance/direction, interior/boundary pair
statistics and twelve-lag local/regional correlations with actual pair counts
remain in the compact response products. The original spatial pair selections
are reused unchanged; no favourable distances or current regimes are selected.


### Spatial-coherence qualification and native texture

| Basin,400–800km pair correlation | Argo | J2-L | B0 | J2-H |
|---|---:|---:|---:|---:|
| North Atlantic | 0.46100 | 0.72903 | 0.73961 | 0.74540 |
| North Pacific | 0.47536 | 0.79543 | 0.80041 | 0.80180 |
| South Atlantic | 0.41431 | 0.79291 | 0.80358 | 0.81029 |
| Southern Indian Ocean | 0.33258 | 0.75720 | 0.76661 | 0.77379 |

North Atlantic400–800km zonal/meridional correlations are:

| Record | Zonal | Meridional |
|---|---:|---:|
| Argo_A | 0.50785 | 0.41543 |
| J2-L | 0.85664 | 0.63071 |
| B0 | 0.85726 | 0.64250 |
| J2-H | 0.85706 | 0.64894 |

| Native record | Normalized centred neighbour contrast | Mean monthly2×2checker RMS K |
|---|---:|---:|
| J2-L | 0.073780 | 0.003167 |
| J2-H | 0.076448 | 0.002298 |
| J2-L_control | 0.062366 | 0.002415 |
| J2-H_control | 0.071998 | 0.002076 |

Spatial correlation and native texture are distinct diagnostics; neither may be
inferred from temporal persistence. Longer-distance/directional responses are
not uniformly monotone, and no gamma fixes the original coherence excess.

## Actual signed physical budgets and finite response

Turbulent−1.76422066515e22J and Ekman+2.33767471948e22J are identical in all
four new integrations and B0. Prescribed incoming subsurface heat is exactly zero.
No radiation is added. Actual integrated signed contributions (J) are:

| Record | Surface damping | Paired relaxation | Horizontal advective flux | Divergence correction | Heat-content change | Artificial import | Artificial export |
|---|---:|---:|---:|---:|---:|---:|---:|
| J2-L_control | -2.271562e+21 | 0.000000e+00 | 0.000000e+00 | 0.000000e+00 | 3.462978e+21 | 0.000000e+00 | 0.000000e+00 |
| J2-L | 8.335906e+20 | -6.884312e+21 | 1.386630e+21 | -7.445842e+20 | 3.258649e+20 | -4.658882e+21 | -6.045512e+21 |
| J2-H_control | -4.651138e+21 | 0.000000e+00 | 0.000000e+00 | 0.000000e+00 | 1.083403e+21 | 0.000000e+00 | 0.000000e+00 |
| J2-H | -7.321019e+20 | -5.964190e+21 | 1.760372e+21 | -6.380118e+20 | 1.606087e+20 | -8.313788e+19 | -1.843510e+21 |

J2-L full-model damping contributes **positive signed heat**, despite positive
gamma: it warms negative anomalies sufficiently to outweigh cooling contributions.
Its quadratic damping allocation remains negative. Diffusion's global heat
integral is roundoff-scale, not a projected conservation adjustment. B0 signed
import/export are−1.0282e21/−2.9154e21J (authoritative V04-D/B ledgers). Changed
gamma materially changes the matched reservoir; the new imports are independently
reconstructed from its actual float64 endpoints. Negative import/export values
are signed anomaly heat, not negative absolute water energy. The full/control
contrast combines circulation, paired exchange and boundary pathways; it does
not isolate one of them.

Exact finite-response identities retain signed covariance, not variance addition:

`Var(J2-L)=0.042920130+0.003948844+(+0.013188625)=0.060057599 K²`.

`Var(J2-H)=0.042920130+0.001341796+(-0.010420516)=0.033841410 K²`.


The terms are B0 variance, difference variance and twice signed covariance.
Analogous basin/H/control identities and actual process allocations are retained.
Endpoint-midpoint quadratic allocations reassemble the finite-interval quadratic
change; they are **not independent causal contributions to temporal variance**.
Their actual split-stage quadrature mismatches and numerical residuals are kept,
not silently discarded. Both zero and temporal-mean references, physical-volume
and area weightings, and native/common support are retained.

## Local analytical interpretation and spatial-map feasibility

Surface-only memory lengthens as H/gamma. At H100m, timescales are about592,
295 and197days for8,16.07224,24. High frequencies have gain approximately1/omega
and weaker gamma sensitivity; low frequencies are preferentially amplified by
lower damping. The saved574-month forcing-conditioned spectra and gain/phase
curves demonstrate this without changing source variance. Paired obduction
shortens local memory on its original support and reduces the slab response.
The coupled ordering agrees with this local expectation, but quantitative gains
are smaller and spatially redistributed; local slabs omit advection, diffusion
and artificial boundaries, use a much longer stationary record and do not share
the zero-initialized five-year trajectory sampling. They are explanatory
sensitivities, not forecasts or additive process ablations. The deep full-model
response is markedly weaker than its control; that combined contrast does not
uniquely identify obduction versus circulation/boundary effects.

Reliable positive empirical feedback covers76.47%/77.96% of north/south active
native physical area. Supported area-weighted means are15.05254/16.70781, with
p05/median/p95=6.72012/14.49045/25.23867 north and7.37471/16.62042/26.27097 south.
These are domain-conditioned spatial distributions, not standard errors of the
uniform mean. All basin/H distributions, original lag1/2/3 and turbulent/net/
radiation target contrasts, detrended/ENSO variants and finite-support counts are
retained on explicitly identical primary-supported contrast cells. Alternative
negative values are retained; they are not made reliable merely by sharing primary
support. Original variants have different record lengths, per V03-G.

Only46470 of69193 southern supported computational blocks have complete reliable
positive native feedback coverage (northern counts retained likewise). Original
native area membership is used; partially covered blocks cannot become complete
coefficients by unreported renormalization. Aggregating gamma alone also does
not establish that a gamma–temperature product has the correct area/H response.
No missing values are filled, fallback selected, spatial map implemented or
trajectory added. Incomplete support and unverified SST-to-layer transfer mean a
spatial map is computationally possible but not presently an identified physical
closure or justified next priority. This assessment does not reject all possible
future geographically varying feedback formulations.

## Context, decision and exactly one next action

B1,F0,D0,D1,J1 remain contextual historical experiments with changed mechanisms or
forcing, not isolated damping contrasts. Their authoritative common-support
statistics are reused in V04-J's retained comparison: global local variances
0.053469,0.06072,0.066085,0.073237,0.258461K² respectively. Prescribed subsurface
and complete-flux cases have different physical/boundary conditioning. J2 does
not reopen the closed anomalous-geostrophic or complete-flux replay branches.

**Demonstrated sensitivity:** the uniform coefficient materially affects
amplitude and thermal memory, so prior absolute amplitudes are conditional on it.
**Adequacy:** the tested positive bracket does not overturn deficient deep
variance, excessive persistence/coherence or incomplete observed-pattern recovery.
Stronger damping trades less excess memory for still less amplitude; reduced
damping trades more amplitude for worse persistence/patterns. No uniform value
is selected, interpolated, optimized or promoted. Empirical spatial plausibility
is not global-mean uncertainty or validation of a fixed-layer feedback law.
Fixed forcing-map feedback overlap, unresolved ocean processes, surface-through-H
circulation approximations, boundary/support and observational uncertainty remain.
Five years cannot establish robust decadal/interdecadal skill.

**Exactly one recommended next action: proceed to the postponed V04-K assessment.**
The present bracket is informative and not demonstrably insufficient; another
uniform bracket or incomplete spatial SST-feedback map is not currently justified
as the next experiment. V04-K is **not executed here**. Retain annual24 as working
atmospheric reference,V02-R as accepted numerical/physical reference and original
CNES/E3 mean/fixed-H architecture. No J3,K,V05,stochastic generation or new acquisition.

## Final acceptance, preservation and publication

All608tests pass (11focused damping tests), original Starlette/httpx warning.
Ruff lint and373-file format checks pass. All16bounded checks pass unchanged.
Independent480case audits give maximum cellwise closure2.10942e−15K, damping
energy-integral relative error6.91644e−14, and independent matched-control import
relative error2.42048e−16. Full-precision states, actual increments/ledgers,
source fingerprints and exact execution archives are retained. The analysis
source version precedes removal of an unused plotting variable only; no physical
code or result changed. Three PNG/PDF figure families were visually inspected.
Production took3463.873s, within3000–6000s estimate; exact storage is in the local
completion receipt. No model interval was rerun and no acceptance gate weakened.

Exact pre-J2 and in-progress maintained-document bytes are archived. Historical
manifests, reports and receipts remain immutable; authorized live hashes are
accounted for explicitly in J2's own version ledger, not by modifying an older
seal. Globetest remains read-only. Final preservation verification and exact
normal Git publication outcome are bound in the ignored local completion receipt;
publication excludes raw/processed data,generated runs,caches,receipts and
credentials. No unrelated changes, force push,history rewrite,reset or stash.

[Retained products](../runs/scientific_analysis/v04j2_damping_sensitivity/),
[figure families](../runs/scientific_analysis/v04j2_damping_sensitivity/figures/).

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
in K's ignored completion receipt. [Complete K report](v04k_model_adequacy.md).

### V04-K complete quantitative synthesis and decision rationale

### Consolidated model adequacy, uncertainty and research direction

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

### V04-K retained-frequency evidence qualification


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
[Preflight report](v04l_long_historical_reference.md).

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
[Retirement report](m02_artifact_retirement.md);
[retention policy](scientific_data_retention_policy.md).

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

### V04-L production startup and first accepted-reference parity

The frozen single writer started12December2026,PID2363; accepted cases are
committed only after independent source/physical/boundary audits and applicable
half/quarter-day gates. Kernel NetCDF accepted attributes alone do not constitute
durable experiment acceptance. All four first-month endpoint vectors exactly
match the retained accepted1979annual24 reference(RMS/max difference0K), as a
read-only numerical/source cross-check; no old reference state was spliced or
rerun. Eight early/developed checks passed. Latest observed caseL_control/north/1984-10,
273/1916; this is progress,not completed scientific assessment.
Temporary idle-sleep hold is tied only to the producerPID; no permanent setting
change. Sampled resident memory≈0.82GB is a sample,not a lifetime peak. Actual
resource/runtime observations remain separate from4–8h/3GBplanning estimates.

### V04-L production completed; offline closeout resumed

The original detached producer completed naturally at1January2019 while Codex
was unavailable. PID2363 is no longer active; no second writer or --resume was
launched. All1916accepted hemisphere-month cases,24original refinement checks
and frozen source/configuration/endpoint/dependency/proof fingerprints verified
under an exclusive verification lock. One original invocation; core-loop wall
11969.818s(3.325h),below the conservative4–8h estimate. This is measured production
completion,not observational adequacy or final scientific completion. Existing
offline drafts were reused after this verification; deterministic spectral/date
tests passed. Scientific results,final source/input preservation and normal Git
publication remain pending. No new ocean integration,physics,data acquisition,
retired-output restoration,cleanup or V05.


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

[Completed V04-L report](v04l_long_historical_reference.md). Explicit-path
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

[Final V04-M audit](v04m_fixed_layer_depth_audit.md). Normal explicit-path
commit/push outcome and exact remote SHA reside in the local V04-M completion
receipt. No recommended investigation has started.

## M04 — Globetest consolidation, 25 December 2026

M04 is a storage and source-path change, not scientific redevelopment. The
user confirmed M03 external verification and staging deletion. M04 directly
archived the remaining Globetest filesystem and Git history to a separate
split PAX archive on FAT32 USB. The USB read-back matched all 23,544 original
entries; the sibling remote and original historical evidence were unchanged.
Prior M01/M02 retirements and M03 archived paths were accounted for
separately. Two exact local Finder metadata changes are recorded, not
classified as science or silently accepted as original hashes.

Retained original monthly ERA5 pressure, heat-flux and stress, SST/ice and
land-sea mask uploads, plus the old MDT, the original 12-PC EOF products and
joint coefficients. Retained existing exact MLD, PC diagnostics and original
stress duplicates without another copy. The authoritative exact path map and
SHA-256 identities are in the [M04 source registry](../configs/m04_scientific_sources.json).
Ported only the reused pressure and rate-conversion helpers, checked for
AST parity with the exact source revision; no refit/recentering, new masks,
altered physical signs, parameter changes, or trajectory integration. Full
old research reenactments remain distinct from current verification and can
require exact inputs from M03/M04 and original source versions.

With both the sibling and USB unavailable, the original B0/Annual24 source
and geometry identities, both H representations, Argo T/SP coordinates,
pressure-depth preparation, O01 overlap, original E3 constant-tracer
checks and retained L0/L_control aggregates were verified locally. Full
software, formatting, lint and Git checks passed. This establishes
dependency-only readiness for the single proposed V04-N comparison, not
alternative geometry/target acceptance or new scientific results.
Post-acceptance removal recovered **17,366,728,704 bytes** immediately.
See the [M04 report and linked execution evidence](m04_globetest_retirement.md).

## V04-N — Controlled fixed winter depth sensitivity, 26 December 2026

The bounded dependency audit passed with Globetest absent and the USB
offline: all 20 M04 local source identities, B0 and Annual24 identities,
Argo T/SP, O01 overlap and V04-L aggregate context verified. M01/M02
retirements and offline M03/M04 archive statuses remain separate, with no
historical hash exceptions or restore. One containing-cell-H full/control
pair was run on the original B0 window (60 forcing months, February 2008
through January 2013, zero start). B0 and its matched bilinear control were
retained, not rerun. No forcing refit, parameter change or production H
replacement was made.

Native containing-cell H changes layer volume, geostrophic transport and
Ekman velocity at fixed depth-integrated mean Ekman transport. Shared faces,
paired exchange, harmonic projected diffusion, thermal capacity and absolute
CFL rates were reconstructed before advancing states and verified against
V04-M. The Annual24 maps are fluxes, not old-H tendencies. Each alternative
trajectory uses its physically consistent H-dependent tendencies and the full
model's own no-transport control as the continuous horizontal reservoir.
Independent conservation and boundary checks plus all 240 chronological
case receipts and eight bounded numerical checks pass.

Rebuilt both 180-month O01-T targets using original native spherical overlap
volumes, positive-down pressure/depth, absolute T/SP and GSW pt0 before depth
integration, and separate full-record calendar climatologies. Baseline
anomalies reproduce within 1.78 × 10⁻¹⁴ K. O01 complete layer support and
O01-T thermodynamic support are not interchangeable with the O02 comparison
mask. Original 22,052 footprints qualify; containing H loses four and gains
five, so the primary paired O02 intersection has 22,048. The V04-M six-site
feasibility checks were not assumed to be spatial bounds.

The fixed-original-operator deep model variance falls from 0.021711 to
0.020094 K², widening the original deficit by 1.17% of itself (predeclared
material closure: 10%). Matched observed variance recovery drops from
13.57% to 12.55%. Changes in control and target are much smaller. An exact
finite-window covariance allocation of actual increments identifies paired
exchange and horizontal advection as the largest negative contributions;
this is not causal isolation or observed validation of individual terms.
Persistence falls slightly but remains excessive, variance-pattern
agreement worsens and spatial overcoherence persists. Neither V04-L
initialization history nor this interpolation choice repairs the deep
deficit. No interdecadal inference is possible from 60 monthly states.

Retain the original bilinear representation. The one recommended next
scientific action is an offline observational check of the existing paired
exchange closure in deep and rapid-obduction regions, with independent
support and uncertainty qualification. No further experiment began.
Exact successor/predecessor source and document hashes, the frozen mechanics,
negative outcome, figure versions, independent verification and remote
publication are linked from the [V04-N report](v04n_fixed_layer_depth_sensitivity.md).

## V04-O — Offline observational adequacy of vertical exchange, 26 December 2026

Reproduced original bilinear E3 (D,B_{up},B_{down},S_u,\lambda), the
open-volume and constant-tracer identities, and the original signed V01-F
shared-face decomposition. The sloping fixed interface crosses at
(w_b+\boldsymbol v_b\cdot\nabla H), not (w_b) alone or seasonal
entrainment. Sixty-five cells with relaxation under seven days carry 18.15
Sv (about 1.96% of original core upward transport) on about 0.036% of the
area. Rapid exchange is associated with large H-face gradients, stronger
consistency residuals and shorter coastal distances; these associations do
not determine physical bias. A substantial positive native component
cancels before coarse net exchange.

V04-H/H2 original support, H2 sealed absolute monthly velocities, relative
Argo shear and unchanged mean Ekman transport yield four shared-face
comparisons on 304 North Atlantic cells (122 deep). Identical H and area
throughout. The deep coeval conditional mean upward branch falls 13.65→11.89
Sv, with roughly 14.9% of deep area switching sign; the regional all-cell
mean change is below the predeclared 10% magnitude rule. Coeval monthly
positive divergence yields 113.21 Sv versus 29.20 Sv from the positive part
of the mean. This nonlinear averaging effect is not a measured missing
term. V04-I2's unmatched face locations and mapping scales, shared MDT and
relative shear prevent absolute exchange validation or global extrapolation.

Native-H adjacent Argo brackets, absolute T/SP, and GSW SA/CT/N² give a
deep upward-weighted mean stratification of 8.17 × 10⁻⁶ s⁻². On unchanged
E3 rates and V04-A's original positive-incoming footprint approximation,
the qualified base anomaly makes deep pooled upward-weighted covariance
with the layer about 99% less negative. This is diagnostic, not variance
production or a rate estimate. The regional mean-rate versus time-variable
product comparison retains the background contrast in the full-product
anomaly; prime-only interaction is not a closed anomalous heat budget.
V04-B's 60-month actually applied source and uncovered fallback remain
separate. No integration, acquisition, archive restore or production
change. Retain the existing production reference; one next action is to
qualify an independent absolute velocity/stratification matchup in focused
deep rapid/control tiles. [V04-O report](v04o_vertical_exchange_adequacy.md).

## V04-O1 — Bounded Oleander eligibility, 27 December 2026

Verified the supplied 75 kHz subset unchanged. Froze the original bilinear
E3 deep/rapid populations and nearby slower controls independently of
ship observations. Neither rapid population nor the controls intersect
the actual profiles. All 12 other deep cell intersections are one June
2018 trajectory outside the B0 comparison window. The 309 deep-position
profiles with paired good bins bracket native H; unobserved surface and
internal intervals are not extrapolated. Total measured current is not
assumed geostrophic. The primary pilot, slower reference and independent
two-dimensional divergence comparison are no-go. Close the Oleander
investigation for this pilot; no model or observation extensions executed.
[V04-O1 report](v04o1_oleander_eligibility.md).

## V04-P — ECCO fixed-layer feasibility, 27 December 2026

Official native LLC90 V4r4 catalogue confirmed endpoint THETA and ETAN,
monthly advective/diffusive temperature transports, volume diagnostics and
surface forcing for a preselected February 2008 subpolar box. Exact nine
objects total 174,931,367 bytes. The authenticated data access gate was not
met (HTTP 401; zero science bytes fetched). Metadata-only conditional go;
no measured ECCO closure, layer-temperature value, or attribution. Future
closure requires native face pairing, snapshot free-surface storage,
penetrating shortwave and explicit staircase versus fractional-cut
accounting on the unchanged bilinear production H. Monthly mean velocity
times monthly mean temperature is not used. No data restoration, model
change or integration. [V04-P report](v04p_ecco_feasibility.md).

## V04-P — Numerical feasibility supersedes metadata-only status

Verified the nine manual ECCO granules by size, schema, time support and
SHA-256 without redownloading. Conservative native February 2008 ledgers on
195 common cells, including the rotated tile seam, close on the original
bilinear-H staircase brackets and fractional reference weights. The latter
has heat RMS residual 4.72e−5 W/m²; shifting the endpoint cut to a physical
z* depth changes storage by +2.49 W/m² regionally, without an independently
resolved cut-face flux. Staircase sensitivity is large in individual terms.
B0 sources/states were verified unchanged; their anomaly budget shares the
region but is not equivalent to ECCO absolute storage. GO for subsequent
regional benchmark only, not validation or authority to proceed.
[V04-P report](v04p_ecco_feasibility.md).

## V04-Q1 — Regional anomalous budget preregistration, 27 December 2026

Correction to P's coverage assumption, not its February ledger: PO.DAAC
CMR monthly means span 1992–2017 but both native first-of-month snapshot
series run February 1992–December 2017. Stop full-edge closure. Choose
February 2008–January 2013 by actual B0/control increment availability,
not response. M03 removed native L pairs to archive; use retained common
endpoints for memory checks. Nine pilot inputs and P reference hashes
verified; 354 further objects identified. Retain originals, not automatic
subset disposal. Protected access remains untested for new objects.

[Design](v04q1_ecco_experimental_design.md) and [inventory](v04q1_inventory.json)
freeze the volume and seasonal corrections, midpoint work, paired ocean
and surface comparisons, cut and short-record uncertainty gates. Neither
absolute transport anomalies nor covariance isolate a missing mechanism;
exact velocity/thermal decomposition deferred. H1–H3 unresolved. Conditional
on Earthdata access and separate authorization only. No payload acquisition,
restoration, new trajectory, response analysis or production change.

## V04-Q2a — Authenticated acquisition, 27 December 2026

The user authorized full native retention for Q1 window A only. After two
redirect guards stopped without science bytes, the specific distribution
host was allowed without forwarding credentials. The March 2008 temperature
flux pilot passed before bulk transfer. All 354 new objects passed published
SHA-512 and structural checks; nine P inputs retained and reverified, with
geometry pinned by SHA-256. A second pass matched all 363 object records
and CMR revisions. No added endpoints, subsetting, retirement, restoration,
integration or anomaly calculation. Access is resolved; coverage limits,
missing oceFWflx and H1–H3 uncertainty remain. No Q2b authorization.
[Acquisition, resource accounting and receipt identities](v04q2a_ecco_acquisition.md).

## V04-Q2b — Conservative native ECCO anomalies, 27 December 2026

The user authorized reconstruction only. Verified 363 local objects and
P dependencies; 60 Gregorian intervals, 61 boundaries, 195 complete cells,
13 rotated pairs. February P reproduced before continuation. Worst monthly
area RMS over three cuts: heat 7.7394e−5 W/m², volume 3.3721e−12 m/s;
all gates pass. Explicit external and step faces, moving-volume and
calendar increments retained. Clarification: P fixes datum −H; Q1's
surface-relative wording is a distinct sensitivity. Regional storage
adjustment RMS 1.5465 vs 0.09624 W/m² respectively, not numerical errors.

Fractional endpoint variance regional/local 0.102968/0.171836 K².
Advection–diffusion covariance changes regional sign across cuts;
regional surface and ocean work ranges include zero under year resampling.
Do not infer causal feedback, independent truth or low-frequency robustness.
GO for Q3 comparison only; H1–H3 unresolved. No Q3, integration, raw
retirement, restoration or production change. [Report, uncertainty,
execution evidence and seal](v04q2b_ecco_reconstruction.md).

## V04-Q3 — Regional matched process comparison, 28 December 2026

Authorized offline comparison only. Reverified Q2b and reproduced native
statistics before matching. Frozen rules and sampling clarification:
58 B0 means are two-endpoint trapezoids; two use dense states. Matched
120 footprints, 90 complete. Local Argo/ECCO/B0 variance .43247/.16122/
.09408 K²; regional .09413/.11059/.07573 K². Local deficit robust, not
regional; ECCO underestimates local variability and is not independent.
L initialization barely changes the full/control separation.

Positive local ocean work .01807 ECCO vs .00760 B0 K²; B0 relative
negative work stronger, not absolute loss. Both contrasts vulnerable to
calendar/correction bounds. Mixed structural and surface differences
describe the evidence better than a unique source or sink. Positive
surface–ocean covariance in both, compensating vertical diffusion and
unequal net surface definitions do not identify a statistical innovation
or justify tuning. No causal gap fraction. Recommendation C: proceed to
V05 with existing physics, not started. No new integrations, restoration,
downloads or production changes. [Results, sensitivity and sealed evidence](v04q3_ecco_comparative_diagnosis.md).

## A01 — Historical result identity, 28 December 2026

The independent audit of ca3933a prompted a bounded F11/H0 investigation.
The user postponed V05; the earlier Q3 recommendation is historical, not
authorization. [A01 evidence, source versions and impact matrix](a01_historical_result_identity.md)
and [F01–F20 register](a01_findings.json) distinguish external assessments
from reproduced defects. Correction to the V04-L account: derived signatures
bind only selected inputs. Missing B0 can select control in L and J2; changed
B inputs can reuse stale L records. Current L additionally anchors the key to
the original definition rather than actual running bytes. The separate sealed
source ledger identifies 33 original and nine EOF-recovery observation products;
the two B rows are original. No unexplained cache inconsistency was found.

Reconstructed both native cases with the original physical-volume mapping,
60 February 2008–January 2013 labels and next-month endpoints. Exact B0 compact
and both L-minus-B fields; short-window B0 statistics exact and control within
2.23e-16 on replay. J2 variance maps agree to roundoff. Q3 complete-cell
maximum discrepancy 1.333e-15 K or less; means and endpoints distinguished.
Global/deep gap closure remains 1.036%/0.852%, not evidence for dominant
initialization. M03 local inventory agrees with receipts, not a revalidation
of external L bytes. Recommendation A for F11: retain the historical results,
specify a prospective correction only. No scientific cache or production change,
reanalysis, A02 or V05. Authorized document additions are recorded in the
[local closeout](../runs/a01/closeout.json); predecessor bytes at ca3933a,
no historical hash exceptions or manifest edits.

### 2026-12-28 — A01b, prospective case-selection and cache correction

Following A01 the user authorized correction of F11, not a new experiment.
Previously a missing B0 compact trajectory could select control, and a valid
old window could conceal a changed input. Both V04-L and V04-J2 now establish
phase from authenticated evidence before statistics or cache lookup. Absent
compact data permit only the requested native phase; contradictions stop the
analysis. Preserve north then south, the original volume operator and mask,
and 60 completed endpoints, not monthly means. V2 separates scientific inputs
from executing code and runtime; a whole stage must verify. V1 and original
source archives remain evidence, never automatic restart points.

[Methods, checks and limitations](a01b_case_selection_cache_correction.md):
on 22,052 cells B0 compact/native and both published L-minus-B fields were
identical. On 90 complete Q3 footprints maximum absolute errors were
4.441e-16 K (B0) and 1.3323e-15 K (control), none beyond 1e-12 K. Neither
variance metric nor either lag-one correlation changed across 16 groups per
arm per study. This preserves A01's interpretation, not a new validation of
the physical target. M02/M03 bound rebuild feasibility; no retired data
restored, historical writer or solver executed, or prior result replaced.
[F11](a01_findings.json) closed prospectively; other findings unchanged.
A02 recommended, not started; V05 postponed. The [receipt](../runs/a01b/completion.json)
accounts for authorized live source, register and append-only document changes
against 00f50d8; retain that revision for exact A01 versions, not a blanket
hash exception. A01 replay uses authenticated execution snapshots.

### 2026-12-28 — A02: dry-interface reconstruction, not transport through land

The user authorized a bounded F10 audit from adacda0 after A01b. The
[report](a02_dry_face_connectivity.md) qualifies V01-G's directional fallback:
missing core IDs disable MC, but two core IDs can straddle a dry interface.
The external six-hour wall test reproduced −0.0262518 versus 0 K in both
backends. A native ocean-pair oracle with verified B mappings and exact E3
geometry found three dry core pairs, distinct from V03-E's 52 closed
core–fringe adjacencies. Five oriented dry neighbours were slope-eligible;
three northern opposite outflows used them (14,618.29 m³/s, 0.00002920%
of absolute internal net transport). One donor is in rapid obduction.

Predeclared 2012 forcing-month endpoints after 47 intervals; matching control
reservoir, no chaining. Requiring wet connectivity on both sides only in
the diagnostic suppressed 35 nonzero slopes and changed 27/36 exposed traces,
peak 0.065705 K and 1.637 GW absolute face difference. Area RMS tendency
difference was 0.1083% of original globally but 66.85% across the six cells;
peak isolated RK2 difference 0.00015248 K. Neither comparison directly
changed O02 or Q3 support. Signed heat cancellation did not prevent a more
negative instantaneous half-square tendency with donor fallback. This
does not close F08/F20 or explain the spatial variance deficit. Archived B
Python matches the checked runtime components; C source agrees across Git
revisions, not proof of historical binary identity. Initial RHS bitwise
failure resolved by reproducing C accumulation order, not changing physics.

Recommendation C given repeated local sensitivity and unknown downstream
effects. No production correction, paired trajectory, A04 or V05 initiated.
F11 remains resolved. [Register](a01_findings.json) updates only F10 and
F08/F20 context. [A02 closeout](../runs/a02/closeout.json) accounts for
authorized append-only research records and register changes against adacda0;
original evidence is not rewritten or exempted from integrity checks.

### 2026-12-28 — A02b: native wet-pair gate for directional MC slopes

Following [A02](a02_dry_face_connectivity.md), the user authorized a prospective
production correction and fixed-state verification, not trajectory replacement.
[Implementation and evidence](a02b_muscl_connectivity_correction.md) distinguish
accepted predecessor 5593ca9 from archived B execution sources. The corrected
operator requires at least one actual wet pair on each side of the donor
along the reconstructed axis. Neither core membership nor net flow establishes
that connection. One-sided loss disables that slope only; winter H, represented
mass, transport, exchange, diffusion and open reservoirs are unchanged.

Six directed northern dry adjacencies removed five eligible directions;
three carried reconstructed flux. On the same twelve developed B0 endpoints
with matched controls, production reproduced the independent correction:
27 changed traces, nine already limited, none elsewhere. The largest local
isolated response was 1.525e−4 K. Additional instantaneous half-square loss
on changed faces is compatible with conservative donor fallback, not an
estimate of accumulated attenuation. No southern exposure. Legacy reproduction
remains explicit; new identities distinguish local builds, physical support
and slope masks. F10 implementation resolved prospectively; historical impact
pending A02c. No paired integration, A03, A04 or V05. F08/F20 remain open,
F11 unchanged. The [completion record](../runs/a02b/completion.json) binds
the pre/post inventory and Git versions of both appended documents, the
F10-only register change and live code updates; no old seal was revised.

### 2026-12-28 — A02c: accumulated response to the F10 correction

The user authorized two northern five-year B0 trajectories, no new control
or southern run. [A02c](a02c_connectivity_trajectory_sensitivity.md) used
the A02b successor operator and explicit historical compatibility rule on
70ad1c7, with the [predeclared screens](../configs/a02c.toml), original
Annual24 inputs, constant-in-time geographical winter H, E3, zero start
and retained control boundary pairs. The identical southern stencil and
independent hemispheric solvers justify reusing archived southern states.
The full northern legacy replay matched exact endpoints, dense February
samples, applied tendencies and physical ledgers. All 4,485 declared
path identities were rechecked before documentation updates.

Differences were not confined to the six initial cells. Eight active cells
exceeded 0.001 K at least once at month end, none exceeded 0.01 K. The
largest saved response was −0.00849249 K at the Netherlands donor on
1 November 2009. The six-cell area RMS was 0.001175 K versus 6.964e−6 K
across the northern core. Direct endpoint half-square work was negative
on 115/180 samples; the accumulated half-square difference changed sign.
This does not settle F08 or F20. On O02 the local variance change was
−3.46e−15 K²; Q3 matched-area trapezoids changed at roundoff. The deep
deficit and regional-versus-local contrast persist. No repetition of
tested B0 claims is indicated. L0, B1 and longer or different integrations
are not directly verified. Preserve historical versions and use corrected
production prospectively. [Closeout](../runs/a02c/completion.json) records
the append-only document and F10 register changes; no old seals replaced.
Recommendation A only; A03, A04 and postponed V05 were not started.

## 2026-12-28 — A03: separate amplitude, timing and spatial support

User authorised offline diagnosis only. [A03](a03_spatial_temporal_variability.md)
froze [choices](../configs/a03.toml) at accepted A02c 1e45ac5, but evaluated
original legacy trajectories, not the prospective corrected scheme. The
first gate exposed absolute Q3 versus anomaly O02 inputs; exact raw match
and a common calendar projection resolved the check before new results.
Both Q3 supports, all depth cuts and original L band gates passed. No
historical product, manifest, cache or accepted scientific result rewritten.

The Q3 B0 proxy retains 21.75% of local, 80.46% of box-mean and 5.42%
of departure variance. Of the 0.338386 K² local gap, 0.319990 lies in
departures. H1 passes both supports under every year omission. Promote D
as a future statistical target, but do not assume negative skill is robust:
refitted paired ranges cross zero, and uniform amplitude matching worsens
historical agreement. Calendar fits alone induce negative annual lag.
Removing transport increases Q3 endpoint variance almost entirely via the
box mean (98.17%); that interpretation fails for the full domain.

Over January 2004–December 2018 subannual power supplies 56% of the local
gap. Aggregation from 1 to 4° reduces this gap from .08661 to .03758 K²,
whereas appreciable slow deficits survive 8°; two slow bins cannot resolve
a climate law. This refines, not reverses, V04: compare scale-specific
covariance, power, persistence and regional means, not just local SD.
Mapped dependence, physical attribution and numerical attenuation remain
open. [Register](a01_findings.json) updates F02/F09/F12 and adds context
only to F03/F08/F14. [Receipt](../runs/a03/completion.json) binds those
changes and both history appends to exact old/new identities. A04 targets
identified only; no follow-on investigation or generator fitting. V05 deferred.

## 2026-12-28 — A04a: spatial attenuation survives time refinement

Authorised synthetic audit only at A03 d6b21ec, [report](a04a_numerical_attenuation.md)
and [frozen design](../configs/a04a.toml). Current wet-pairs-v2 reproduced
Appendix 1 Test 1 on all-wet rings; no backend or legacy disagreement.
This distinguishes ordinary limiter losses from A02's dry connectivity
defect. N/V time acceptance did not guarantee spatial accuracy. No
historical integration, physical change or replacement of earlier findings.

For a 320 km cell-mean wave east at 0.1 m/s over 30 days on 40 km cells,
pure A retains .429776, then .430258 at quarter outer time. At 20 km it
retains .896404 at production timing. In contrast, continuum κ=1000
retains .135526, discrete CN .149870, ABA .068596 on 40 km cells.
The solver matches the discrete symbol, not necessarily the continuum.
Losses are not additive. Common 80 km power rises .18844 K² without B
and .02349 K² with B under 40→20 km refinement. Both pass the >10%
screen with genuine time changes <1%. The 960 km oblique smooth patch
flags only without diffusion (11.59% versus 9.16%); the narrow front
does not flag despite marked gradient distortion. A CFL plateau required
further time refinement, not a threshold change.

The two RK stage works plus positive finite-step remainder and CN midpoint
work close the half-square change. Signed heat closure cannot exclude
loss of spatial structure. The bounded example separately accounts for
paired divergence and open inflow. [Register](a01_findings.json) F08/F20
remain open historically; F10/F11 unchanged. [Closeout](../runs/a04a/completion.json)
records exact authorised history and register transitions. A03's fast
1–4° losses motivate measuring actual exposure, not assigning a mechanism:
box averages are not wavelengths. A04b recommended, not initiated; no
A04c, A05, V05 or numerical policy change.

## 2026-12-28 — A04b: exposure is measured, recovery is not

From accepted 110450581afb4fbe742ec5c3c02e2d00c27313b8, preserve
A01b case/cache integrity and distinguish the historical B0 core-only-v1
operator from wet-pairs-v2. [Declaration](../runs/a04b/declaration.json),
[methods and evidence](a04b_historical_numerical_attenuation.md),
[publication and live-document transitions](../runs/a04b/completion.json).
The user authorized offline diagnostics and independent retained February
isolates only. All 228 reproduced exactly, never chained. Including both
RK stages, finite remainder, open reservoirs, divergence, CN midpoint,
cap and solver terms, net internal numerical removal was 24.83% and
19.28% of diffusion in February 2008 (zero start) and 2009 (developed).
No annual extrapolation. Signed heat conservation does not bound this work.

Across 60 completed endpoints per hemisphere the net MC sink averaged
1.9053×10⁶ K² m³/s, 21.11% of physical diffusion, smaller than basal
exchange and surface damping. Positive faces partly offset negative ones.
Neither the three changed northern stencil paths nor the no-transport,
no-exchange control isolates the historical variance deficit. Q3 selected
for matched A03 support: persistent removal (15.21% of attributed diffusion),
fast donors, and >5% 1°→4° losses under both origins for B0 and complete-cell
summed forcing overlap the weak subannual contrast. A04a translation
sensitivity is not a historical correction. F08/F20 remain limited by
the absent counterfactual. Recommend only a separately authorized February
2009 matched-input regional refinement test; no A04c, A05 or V05 execution.
No physical inputs, production implementation or historical seals changed.

## 2026-12-28 — A04c: short-term common-support spatial refinement

The user authorized February 2009 regional comparison only, strengthening
A04b's proposal with direct contrast recovery, an independent child flux
alternative and half-day evolution. [Frozen plan](../runs/a04c/declaration.json)
at accepted abeb24e072cc4466df81ee4c528d59e4393e0181; [methods and results](a04c_regional_spatial_refinement.md);
[completion, manifests and authorized document transitions](../runs/a04c/completion.json).
A preview-core mismatch was detected before integration; retain only
thermal cache geometry and use verified E3 transport, as historically.
Legacy core-only-v1 RMS and contrast recovery both passed for both halos.
Use wet-pairs-v2 on both scientific grids; no changes to A01b selection,
F10/F11 resolution, production settings, caches or predecessor seals.

The 0.25° subdivision inherits wet support and spherical area, parent
fixed H, initial T, forcing and paired divergence, not new currents.
Project linear or transverse-shear targets onto child flux constraints;
~8.9% relative internal transport difference. Full factorial 600/900 km,
12/6 h ABA including RK refinement. Maximum temporal C sensitivity .01577%,
halo and reconstruction G changes .0000141 and .06872 percentage points.
Scaled E and content residuals <3.22e−15. At 600 km, 12 h, Q90 contrast
.0019112523 → .0019102722 K² (−9.80e−7 K², −.05131% of fine). All eight
primary monthly comparisons slightly negative. The linear first/final
week response reversed from −2.58% to +1.69%; shifted and clipped supports
can also change the sign. Internal MC removal declined but diffusion
removal increased; neither work change measures observable recovery.

Outcome B rejects a material positive response in this bounded test,
not the A04a synthetic mechanism or A04b historical work. A developed
smoothed start, one month and unchanged physical information cannot
identify the recoverable model–Argo variance fraction. A05 basis and
truncation recommended, not commenced. V05 remains deferred.

## 2026-12-28 — A05: pressure dimension versus heating prediction

Following A04c, the user authorized offline investigation only.
[Report](a05_atmospheric_basis_and_truncation.md) and
[declaration](../runs/a05/declaration.json) bind the accepted e055c81
lineage, original ERA5 bytes, fixed gradient and H, annual regression
and 574 common months. Verified historical operators separately; no
retired source access. A signed heat-integral reduction required pairwise
summation, not tolerance relaxation. Both attempts retained.

Annual24 captures >91% of pressure power in both hemispheres but only
33.93/62.37% of turbulent/Ekman O02 tendency variance. Positive covariance
matters: 41.57% combined, 22.02% 1°–4° contrast, 41.88% subannual.
Modes 25–72 leave 74.4% of the original combined residual. Five training-only
blocked fits improve pooled combined skill 33.72→38.52%, +4.8075 points
versus 5 required; omission sensitivity straddles the gate. The additional
held contrast check (not a gate) worsens 12.02→8.84%. Periodic local
thermal retention rises 41.48→50.22%, versus 82.14% from target-based
F72 compression. Consistent with V04-D/E/F amplitude gains without deep
or pattern adequacy; neither a causal attribution nor a recoverable share
of the Argo deficit. Feedback, estimation error and predictor insufficiency
remain confounded. Decision B: recommend only a nested blocked shrinkage
test of turbulent slopes at fixed P72 and unchanged Ekman. No continuation
authorized. [Receipt](../runs/a05/completion.json) binds the three exact
history transitions including F05; predecessor manifests remain unchanged.

## 2026-12-28 — A05b: regularization trades local skill for contrast

User authorized the A05 offline follow-up, not a production change.
[Report](a05b_pressure_regularization.md), [declaration](../runs/a05b/declaration.json)
and [receipt](../runs/a05b/completion.json) bind base 6d32ec7, 7,092
identities, original evidence and this three-document transition.
Reconstructed A05 baseline, then trained calendar anomalies, EOFs and
both regressions on three blocks per inner fit; four for outer refits.
No new atmospheric information or ocean integration. Matched T24/E72
gives 14.71% contrast skill, versus 12.02% Annual24 and 8.84% P72:
extra Ekman helps; extra turbulent modes hurt contrast.

Nested eigenvalue ridge λ=10 throughout (8.96–9.79 turbulent df) gives
16.51%, above P72 in every block but only .58 points above uniform
shrinkage. Local combined and thermal losses 9.16 and 2.08 points
exceed both one-point limits even under single-block omissions. Contrast
alone rewards amplitude suppression. Decision D, not evidence that
pressure is exhausted or that any fraction of the Argo gap is recoverable.
Recommend only a nested test constraining selection by local and thermal
skill on the same grid. Not authorized or started. Broader sufficiency,
residual physics and feedback unresolved. No A06 or V05 execution.

## 2026-12-28 — A05c: constrain selection, conclude pressure regularization

User authorized one bounded follow-up after A05b's incompatible objectives.
[Report](a05c_constrained_pressure_regularization.md), [declaration](../runs/a05c/declaration.json)
and [receipt](../runs/a05c/completion.json) bind base 4f749ec, 7,153
identities, prior products and three exact live-document transitions.
Same examined blocks: nested refitting prevents direct tuning leakage,
not indirect selection or dependence across investigations. No new data,
ocean run or production changes. Streamed cellwise thermal filtering
matched direct calculations. Both one-point safeguards applied inside
selection on the original grid. M4 λ=1 won all five folds, about 28
turbulent df per hemisphere rather than A05b's 9–10.

Relative to P72, paired pooled held contrast/local/thermal gains were
+7.814/+.465/+.621 points. Contrast improved in every block; the final
thermal loss exceeded one point. Joint retained 36.11% combined variance,
below Annual24's 40.96%; Q90 thermal contrast deteriorated. M2 obtained
nearly the same contrast skill but lost 1.50 local points. Joint's .288
point contrast edge missed the required one point and no simpler control
passed. Outcome C: close the regularization sequence, retain results for
synthesis, recommend only A06 observational uncertainty. No new stage
started. Predictor information, feedback, stochastic residual meaning
and historical temperature recovery remain unresolved. V04-R remains
planned after the audit series, before deferred V05.

## 2026-12-28 — A06: what can the mapped benchmark establish?

[Investigation and inventory](a06_observational_uncertainty.md) ·
[declaration](../runs/a06/declaration.json) · [receipt](../runs/a06/completion.json).
Accepted A05c 273774979d5533de783429fa36158d6152935905 is the analysis
base, not the operator behind the historical trajectories. Retain A01b
selection safeguards and all original evidence. Carry forward predecessor
document transitions; append both histories and supersede only F03 status
and outstanding work, preserving the original pair and dated A03 context.

Reproduced A03 and streamed the two Scripps RG2019 mapped T/SP files on
unchanged O01/O01-T support. Conditional in-situ interpretation, 0 dbar θ,
fixed native winter H, wet-volume then area weighting, no replacement.
A mapped month is not a float cast or guaranteed interval average. Sparse
early sampling, prior dependence, subfreezing source flag and unresolved
space-time filtering remain. No uncertainty arrays, profile counts or
independent ECCO truth. Coarsening vertical levels changes B anomalies by
.01080 K RMS. All 48 registered checks retain <26% with maximum change
1.66 percentage points. B/L retain 23.69/24.88% local, 2.78/3.13% 1–4°
contrast and 9.49/9.39% subannual variance. Partial active footprints and
shallow layers fare better; regional agreement is not universal. Q120 mean
80.46% varies from 48.7 to 102.1% over omissions; departure 5.42% remains
5.08% on complete support. For equal amplitudes, uncorrelated additive
error would need .372/.393 K locally in B/L and .566 K in Q departures;
even arbitrary covariance requires .446 K for the latter. These are
transformed requirements, not empirical uncertainty or a model correction.

Outcome A against RG, not proof of the true ocean variance or attribution.
No further observational work essential for that scoped conclusion.
A05–A05c closed. Recommend only A07 on F04 feedback identification; no
subsequent stage authorized or started. V04-R remains planned after the
audit programme before deferred V05.

## 2026-12-28 — A07: air–sea feedback and pressure overlap

[Report](a07_air_sea_feedback.md) · [declaration](../runs/a07/declaration.json)
· [receipt](../runs/a07/completion.json). At accepted A06 base
7f299cf209a29cbbea14d9813cd504cb52530f40, carried forward A06's exact
document transitions. Append both histories and preserve prior F04 status
and outstanding work under A01. Historical trajectory versions unchanged.
No retired repository, archive recovery, integration or production edits.

The M04-retained ERA5 rates, SST and ice reproduce the historical positive
lag-one γ=16.072239642825945 W m⁻² K⁻¹ to rounding, 303,211 cells,
76.8634% eligible area; signed 16.0199, pooled ratio 16.2187. Signed
early/late lag one 17.05/14.95, fixed reliability 15.60/14.29, fixed
detrended 15.94/15.97. Not a source-break attribution. Persistent synthetic
10-day weather and 30-day averages at 100 m give 14.34/15.98/16.07 for
lags 1–3, box atmospheric r=.220 vs instantaneous .050. Corrected an initial
A07 box-gap indexing error against the independent example and quadrature;
use only verified synthetic tables. Distinguish V02-R 1979 and B0 2008
windows, separately verified. No historical defect.

On matched A06 footprints γ(S−Θ) RMS 8.47 W m⁻² (winter 7.07, summer
10.34). Annual24 γP(S) is prescribed, not prognostic damping. Under the
assumed separation combined source variance increases 20.8%, 1–4° combined
contrast only .57%. Five buffered held blocks, training-only calendars,
pressure EOFs and regressions: observed-S restoration gains 13.26% fixed
and 13.12% with re-estimated lag-one γ. With identical observed Θ on
2004–18, gain .95%, Q90 −4.35%. These are diagnostic exchange scores,
not independent autonomous heating or adjusted ocean trajectories.
Keep A06 qualifications, V03-H closure and V04-J/J2 decisions. Outcome B:
conditional historical approximation only; no replacement, tuning or
stochastic implementation. Recommend only A08 F06 transport scale/phase.
No follow-on started; V04-R remains planned after audits before deferred V05.

## 2026-12-28 — A08 · transport representativeness and sampling (F06/H4)

[Report](a08_transport_sampling.md) and [declaration](../runs/a08/declaration.json)
at A07 c6ca764. Preserve the historical G/G2 core-only operator separately
from A02b. Replayed all mapped snapshots and B accounting, B0 and D0
saved rates and lifts; F0 bulk remains retired. No new integrations.
On 18,513 fixed footprints, 179 actual midpoint gaps, local duration
centering then area weighting, R RMS .02893270 K/day; projecting R+A
onto A gives −.028325, R+A+E onto A+E −.030765. The pair includes
divergence and zero-anomaly obduction exactly once. Matched 8° selection
accounts for +.00868 and averaging +.07646 (r=.0301, opposite origin
r=.0281); six-gap integration b=−.04786. All three native blocks and
small-displacement groups remain negative. None of 36 primary contrasts
passes the joint recovery gate. Smooth-model lift controls do not bound
rough observed gradients. Exact .75-wavelength translation yields −.42441
under trapezoids; use only verified synthetic tables (first zero-duration
control superseded). If transport were exact, unresolved centred RMS must
be at least .02461 K/day for the pair, not a measured physical term.

Outcome B: retain G/G2 diagnostic mismatch without attributing it to
invalid circulation, correcting velocity or estimating recovered variance.
Mapping, aliasing, common errors and physical compensation remain confounded.
Recommend A09 F07 only, not begun. V04-R after audits before deferred V05.

## 2026-12-28 — A09 · F07 incoming water and thermal memory

[Report](a09_donor_work.md) · [frozen declaration](../runs/a09/declaration.json)
· [publication and exact live-document transitions](../runs/a09/completion.json).
Starting at A08 32a6160, verified A/B/C/D/O identities, native source application
and retained endpoints. No new integration. The fixed A/O comparison holds
transport, state and support together: area RMS .004874 → .001966 K/day,
work −.001059 → +.000035 K²/day; all blocks and upward weighting agree on
material relief. Strong-current footprints account for 44% of absolute
time-mean volume donor work on 4.3% of area. Only three deep <7-day footprints.
118.652 Sv fallback remains unknown, not observed zero. The mapped layer and
base share transformed levels (weight cosine .227; anomaly r=.863). No error
partition or independent crossing-water evidence. Regional variable rates
acting on background contrasts cannot be replaced by donor anomalies alone.

Prescribing the mapped donor closes 7.63/12.15% of global/deep variance gaps
under annual24 and 6.21/9.40% with raw forcing. Better variance maps coexist
with excess persistence and little fast or spatial recovery. The compatible
59-interval G projection remains near zero. Outcome B: keep the named
zero-anomaly limit; reject promotion of mapped forcing or statistical memory.
Do not infer missing atmospheric noise from the remaining deficit. Recommend
only the F13 paired reference audit, not initiated. User confirms V04-R after
audits before deferred V05, historical γ=16.072239642825945 W m⁻² K⁻¹ through
replay, 16 for future V05 reference only. No coefficient or production change.

## 2026-12-28 — A10 · F13 prospective qualification to V04-Q2b/Q3

[Report](a10_ecco_pairing.md) · [declaration](../runs/a10/declaration.json)
· [publication and document transitions](../runs/a10/completion.json).
From verified A09 222593e, reproduced Q2b and Q3, then transformed the native
signed transports and boundary contents before fitting and remapping. The
10 K origin change leaves paired terms invariant (maximum physical component
difference 3.77e−15 K). Preserve the historical gross heat ledger and state:
no conservation defect. For temperature attribution pair lateral and lower
heat with their own volumes, deposited heat plus top ADV with top volume
once, and the two independent remainders together. No additional freshwater
term, independent top heat split or second moving-volume correction.

**Outcome B.** The Q3 gross component table is not an invariant temperature
partition. Horizontal work ranking against B0 reverses locally and regionally.
Large compensating corrections leave the group picture intact: local ocean
net +.002725 → +.002753 K², surface net −.002883 → −.002919 K².
Positive ocean work and B0 normalized removal contrasts fail draw-specific
correction margins. February supplies 99.997% of paired local ECCO's bound;
fixed-fit sensitivity cannot replace refits. Surface magnitude and spatial
structure continue to support descriptive H3 rather than causal H1 or H2.
No change to the local state deficit, no acquisition or integration. Recommend
only A11/F14 inference limits, not started. Historical γ=16.072239642825945
W m⁻² K⁻¹ through V04-R after audits; 16 only for deferred V05, not applied.

## 2026-12-28 — A11 / F14: limits on inference (prospective amendment)

[Report and claims](a11_finite_record.md) · [design](../configs/a11.toml) ·
[dependency inventory](../configs/a11_evidence.json) ·
[local receipt](../runs/a11/completion.json). Outcome B on A10
d4d6f504b2d05306e5b55dd8f6675867b88bee80. Historical methods and outputs
stand. This amendment limits interpretation, not the recorded estimands.
The B0/Argo local variance ratio changes .237→.246 with own calendars;
Q120 proxy retains .054 of departure but .805 of regional variance.
The regional ratio spans .283–1.664 across central one-year refits; not a
confidence interval. Exact conditional shrinkage (4/5 for refitted population
variances, not nonlinear scores) compounds finite phase fitting. Even iid
five-year simulations cover unit variance only 24.5% with those refits.
A10 local net lower margin changes +.00050→−.06156 K² per interval from
fixed to refit; February boundary ambiguity persists. Preserve H1/H2
non-identification and descriptive surface contrast. Disjoint RG rank-five
self-overlap .060–.070 cautions against physical mode labels, not a skill
ceiling. Reused periods, atmospheric calibration, conditional donors and
state-estimate constraints preclude independent winner claims. Preserve
blocked internal evidence; freeze future selection and reserve unseen tests.
No restoration, retuning or production change. Live state, this record and
F14 transitions only against the authenticated predecessor; see
[transitions](../runs/a11/transitions.json). Recommend A12/F09 only, not
initiated. Historical and audit γ = 16.072239642825945 W m⁻² K⁻¹ through
planned V04-R after audits; γ = 16 only for subsequent deferred V05.

## 2026-12-29 — A12 / F09: slower concentration is not validation

[Report](a12_low_frequency.md) · [design](../configs/a12.toml) ·
[local receipt](../runs/a12/completion.json). Outcome B on A11
2ae2532e193895b020a529c3be08263c3bfce631. Prospective interpretation
of V04-K/L, A03 and A11; original calculations retained. The 180-month
L0/RG fast, interannual and >7-year local ratios are .094/.417/.325;
deep .051/.269/.195. High normalized slow power coexists with low absolute
variance. Increasing fast power alone in a spectral diagnostic markedly
reduces lag-one correlation; not a causal correction. Deep control's .03967
vs .03872 K² uses 15 and 7.5 years only. Joint trend/calendar fits change
the ratio from 1.025 to 1.257, and regional averaging gives .569. Matched
prehistory closes just .852% of the deep five-year gap. No external
decadal or interdecadal validation; no rejection of fixed-H physics from
these records alone. Synthetic stationary controls distinguish conditional
sampling error from observational and structural uncertainty. Four independent
250-year members are an illustrative precision design, not an authorized
run or ocean validation; preserve continuous duration for longer features.
Only the F09 register, state and this record transition against the A11
receipt ([ledger](../runs/a12/transitions.json)). No restoration or new
integration. Recommend remaining independent register review and scientific
synthesis, not initiated. Historical γ = 16.072239642825945 W m⁻² K⁻¹
through audits and planned V04-R, then 16 for deferred V05 only.

## 29 December 2026 — A13 independent scientific audit register closure

**Outcome B.** The [review](./a13_audit_register_closure.md) and [linked dispositions](./a13_closure.json) supplement rather than replace A01–A12. The external audit (SHA-256 4d107860b125379d95809caaa34f25387af9c2859f026ed4f88c15900ad3ccde) agrees with all 20 original rows; 19 register versions retain severity and intent. Two software corrections (F10, F11) have bounded historical impact checks, not retroactive application. Six questions answered within scope, seven accepted limitations, three partial (fixed-map oracle, joint support, stationarity), two engineering deferrals. No material synthesis blocker. Keep the mapped fixed-H structural deficit separate from numerical attenuation, feedback identification, mapping error and unvalidated transport or donor physics. Paired work limits ECCO attribution. Two matched slow bins do not validate decadal skill; four independent 250-year members are conditional planning only. No scientific promotion, experiment or parameter change.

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

**Outcome B: ready for independent E01 review with qualifications.** [Synthesis](./a14_scientific_synthesis.md) · [Specification](./a14_model_specification.md) · [Engineering handoff](./a14_engineering_handoff.md) · [Future research](./a14_future_research_design.md) · [Index](./a14_index.json).

The evaluated target is mapped fixed-winter-layer potential temperature, not global SST. B0 retains 23.69% of Argo A local variance on common extratropical footprints; Q120 departure retention is 5.42% on its separate monthly proxy. Coherence and persistence are excessive. Forcing representation and incoming water matter but do not identify a combined causal share. Two matched slow bins do not validate decadal skill. Keep V02-R numerical recovery, B0 and L0 historical identities separate from prospective wet-pairs-v2; retain fail-closed routing for both. No reference promotion, new run or parameter change. A13 dispositions and roadmap stand; this supersedes only the pending A14 status. Historical/audit/E/replay γ = 16.072239642825945 W m⁻² K⁻¹; intended V05 γ = 16 W m⁻² K⁻¹.

Baseline a5f8800f325dcfa92c7d06794481341ce3f4a556. Local runs/a14/ holds the frozen inventory, before/ copies, evidence.json, two plates, transitions.json (only state and provenance), integrity.json and publication receipt completion.json. No archive restoration; retained summaries need not imply native rerun availability. E01 next, not initiated.
