# SST anomaly model: data provenance, processing chains and physical-process methodology

**Project:** Hybrid Statistical–Dynamical Modelling of Global Sea Surface Temperature Anomalies  
**Repository:** [`PrKrD/ssta-model`](https://github.com/PrKrD/ssta-model)  
**Suggested path inside the repository:** `docs/model_data_and_process_provenance.md` (relative links below assume this location)  
**Original source-data audit revision:** `96aef8589d94af5d9ae5a446282dd19f5768009b` (29 November 2026); this is the source audit reference, not a claim that the current branch still points there.  
**Scientific-interpretation correction:** 29 November 2026; checked against A. Czaja's updated notes dated 25 November 2026. This documents missing physics and validation limitations, without changing numerical implementation.  
**PC-Ekman extension:** 29 November 2026; source/implementation findings are recorded in [time_varying_ekman_implementation.md](time_varying_ekman_implementation.md). The original consolidation and all other process descriptions are retained.  
**Ekman mean-gradient extension:** 29 November 2026; Task 2A is now optional and validated as described in §8.1 and [validation](ekman_mean_gradient_forcing.md). Task 2B subsequently adds opt-in paired combined exchange, described in §9.3 and [validation](combined_preview.md).
**Document status:** Consolidated description of the implemented model and its inputs, with outstanding methodological limitations explicitly identified. It is not a claim that all parameterisations have been physically validated.

## 1. Purpose, scope and status

This document traces **every currently implemented model process** from (1) original observations or supplied data, through (2) preprocessing or statistical inference, (3) the equations and numerical operators, and (4) the products actually consumed by the SST model. It also records sign conventions, masks, temporal choices, scientific assumptions, validation and reproducibility limits.

It distinguishes three kinds of statement:

- **Source or method:** a fact documented in an input product, earlier preprocessing procedure or established governing equation.
- **Modelling choice:** a simplified closure, parameter value, boundary condition or numerical approximation selected for this project.
- **Validation status:** what numerical tests establish, as distinct from evidence of agreement with ocean observations.

The current fixed-depth **extratropical fixed-layer temperature-anomaly** preview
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

### 1.1 Summary lineage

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

`Θ'` is therefore a **fixed-layer mean temperature anomaly** (K) used as an *SST-anomaly proxy*. It may differ substantially from actual SST, especially in summer when the seasonal surface mixed layer is shallower than fixed `H`; winter surface anomalies are a more physically relevant, though still approximate, observational comparator. The model currently **initialises this fixed-layer proxy using an ERA5 surface SST anomaly**, another explicit approximation, not an observed vertical mean. `H(x,y)` varies geographically but not in time. The project currently uses `ρₒ = 1025 kg m⁻³` and `cₒ = 3990 J kg⁻¹ K⁻¹`.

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

### 3.1 Raw data and purpose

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

Denote these monthly predictors by `PC_k^N(t)` or `PC_k^S(t)`, `k = 1,…,12`. Each hemisphere has its own twelve-predictor basis; the model does **not** concatenate the two into 24 regressors. Twelve is the retained design choice, not proof that all physically relevant atmospheric variance or all named climate modes are captured. EOF rank alone does not establish a NAO, AO, PNA or SAM identity.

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

In code, [`src/ssta_model/forcing/historical.py`](../src/ssta_model/forcing/historical.py) implements the twelve-term sum via `np.einsum`; [`src/ssta_model/data/model_inputs.py`](../src/ssta_model/data/model_inputs.py), [`data/runtime.py`](../src/ssta_model/data/runtime.py) and [`data/prepare.py`](../src/ssta_model/data/prepare.py) check and prepare its inputs. The forcing is held constant within a forcing month. It is independent of the simulated SST trajectory: no feedback is recalculated as an evolving function of `Θ'` inside `F′_turb`.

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

**Potential feedback-adjusted forcing experiment (not implemented):** With downward-positive turbulent heat flux, a candidate statistical target is `Q'_{turb}+γΘ'_{obs}`, regressed against the same atmospheric PCs and then combined with the explicit model feedback `−γΘ'`. This follows from a provisional decomposition `Q'_{turb}=F′_turb_{atm}−γΘ'_{obs}`. It is **not automatically a correction**: the supplied lagged `γ` must first be checked against the same flux component, sign, reference temperature definition, season, lag, and regression period. The candidate may still be correlated with atmospheric circulation or ocean dynamics. Retain the existing raw-flux regression unchanged as the baseline until controlled comparisons quantify the difference.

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

The horizontal scientific grid is ERA5's native **0.25° latitude–longitude grid**, with 721 descending latitude centres and 1440 cyclic longitudes from 0 to 359.75°E. The model covers **centres ≥20°N and ≤−20°S**, not the tropical band. A native location is eligible only when the ERA5 land fraction satisfies **`lsm < 0.5`**, H is valid and positive, and all twelve local heat-flux regression coefficients are finite. The observed-initialisation support additionally requires a finite January 1979 ERA5 SST anomaly.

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

Surface forcing/damping and diffusion are integrated **together** using backward Euler. With `𝒱_i=A_iH_i`, diagonal volume matrix `𝒱=diag(𝒱_i)` and positive Laplacian L, the implicit system in the solver's heat-capacity-scaled units is

\[
\left[\frac{\operatorname{diag}(\mathcal V_i)}{\Delta t}+\frac{\gamma A}{\rho_oc_o}+L\right]\Theta'^{n+1}
=\frac{\operatorname{diag}(\mathcal V_i)}{\Delta t}\Theta'^n+\frac{A F'_{\mathrm{turb}}}{\rho_oc_o}.
\]

The system is solved by conjugate gradient with the documented area scaling and longitude-line block preconditioner. The original model tests symmetry, budgets, uniform fields, coast/seam/polar conditions and solver residuals. The default `γ` and `κ` are not fitted by the diffusion algorithm. `κ=0` and disabled diffusion preserve the earlier independent-cell update.

Primary references: [`docs/surface_flux_model.md`](../docs/surface_flux_model.md), [`src/ssta_model/physics/horizontal_diffusion.py`](../src/ssta_model/physics/horizontal_diffusion.py), [`src/ssta_model/core/diffusion.py`](../src/ssta_model/core/diffusion.py).

## 7. Mean ocean circulation: two independent upstream branches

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

Implementation: [interactive_preview.py](../src/ssta_model/interactive_preview.py), [core/preview.py](../src/ssta_model/core/preview.py) and the unchanged [masked advection kernel](../src/ssta_model/physics/masked_advection.py). Derived face inputs live under ignored `data/processed/pc_ekman/<identity>/`; monthly SST results use the existing checked API/display format. Source and numerical identities include the circulation choice and imported/derived hashes, preventing fixed/variable cache confusion. The API accepts `ekman_forcing="mean"` by default for backward compatibility or `"pc"` for horizontal-advection previews. **The viewer's selected advection default is `"pc"`**; the stored experiment metadata records the actual choice. Static, current history epoch, process choices and retention remain intact.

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

The exchange closure introduces a separate unknown subsurface anomaly `Θ'_b`. Under the **currently chosen simplifying assumption**:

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

## 10. Observed SST: initialization and retrospective validation

The original ERA5 monthly `sst` source covers January 1940–October 2026 on the 0.25° grid. It is converted or retained in kelvin, and a separate **1979–2025 calendar-month climatology** is computed for each location: 47 complete years per month where data are valid. SST anomalies are

\[
\Theta'_{\rm ERA5}(x,y,t)=SST(x,y,t)-\overline{SST}_{m(t),1979:2025}(x,y).
\]

There is no detrending, smoothing, missing-value zero fill or temporal rescaling. The processed products are `data/processed/north_era5_ssta.nc` and `south_era5_ssta.nc`, with source metadata in `era5_ssta_manifest.json`. The original SST observation source has a 1940 onset, but **the current model time series normally starts in 1979** because its atmospheric PC/regression sample begins there.

The simulated state starts from the **January 1979 ERA5 SST anomaly**. By the project's explicit convention, this initialization is assigned the boundary at **1 February 1979**; the first integrated forcing month is February. A model state labelled December 1980 is the endpoint at **1 January 1981**. The historical definition has 574 calendar states (January 1979–October 2026) and 573 integrations; the interactive preview has 24 states (January 1979–December 1980) and 23 integrations. All months use actual Gregorian lengths; forcing is monthly piecewise constant.

Only the **first** observed SSTA field enters the model state. Later ERA5 anomalies serve as a **reanalysis-based retrospective SST-proxy reference** and are not assimilated or nudged. The simulated temperature is a full-depth fixed-layer mean but ERA5 `sst` refers to the surface. In particular, year-round or summertime skill against SST is **not a like-for-like evaluation of the prognostic variable**. Prefer winter SST comparisons as the primary surface-based check, still qualified by the fixed-H approximation; a true year-round evaluation would require a fixed-layer observational temperature estimate or justified observation operator. Metrics use common finite support and explicit area weights as documented; the model's **interval-end** temperature is compared against ERA5's **calendar-month mean**, a further temporal mismatch. The forcing regressions and verification SST are derived from related historical/reanalysis sources, and the EOF/regression sample includes the verification period; this is **not independent forecast skill**.

Primary references: [`docs/era5_comparison.md`](../docs/era5_comparison.md), [`src/ssta_model/data/era5.py`](../src/ssta_model/data/era5.py), [`src/ssta_model/data/runtime.py`](../src/ssta_model/data/runtime.py).

## 11. Integration architecture, coarse preview and visualisation

### 11.1 Which processes run together today?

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

**Scientific checks completed or still needed:**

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
- The **upstream EOF and heat-flux regression fitting code** belongs to the older [`globetest`](https://github.com/PrKrD/globetest) workflow. The current package prepares and validates **supplied** PC/regression inputs but does not redo those fits. Original upstream input files and detailed extraction/retrieval metadata may need restoration for a completely fresh end-to-end reconstruction; hash records and fitting scripts help identify them.
- The original wind-stress and MDT preparation used specified source NetCDFs from the older workspace and will require those exact data to reproduce its NetCDF bitwise. The saved mean-circulation product is an authoritative **prepared model input**, protected from cleanup.
- Run manifests record input hashes, code and configuration identity and numerical settings. Large old generated SST cubes were retired in the Static/history reset, so reproducing some older pilot diagnostics may first require a costly historical baseline regeneration. They are not runtime prerequisites of the current fast preview.
- All results should cite the **actual Git revision and processed-source hashes used**; this document's audit revision is a reference point, not an assumption that later edits are identical.

### 12.2 Canonical document/code reading order

1. [`data/README.md`](../data/README.md) and [`docs/surface_flux_model.md`](../docs/surface_flux_model.md): original supplied inputs, surface forcing, damping, H, masks and diffusion.
2. [`globetest MSLP EOF guide`](https://github.com/PrKrD/globetest/blob/f3fb7ef74073ab21adeb0b186fdd4b01cc774795/backend/MSLP_EOF.md) and [`surface regression guide`](https://github.com/PrKrD/globetest/blob/f3fb7ef74073ab21adeb0b186fdd4b01cc774795/backend/MSLP_SURFACE_REGRESSION.md): upstream statistical construction.
3. [`docs/era5_comparison.md`](../docs/era5_comparison.md): observed SST preprocessing, initial condition, diagnostic metrics and time alignment.
4. [`docs/h_era5_candidate.md`](../docs/h_era5_candidate.md): selected bilinear H and preserved active domain.
5. [`docs/era5_mean_stress_verification.md`](archive/investigations/era5_mean_stress_verification.md) and [`docs/mean_circulation_preparation.md`](../docs/mean_circulation_preparation.md): ERA5 stress, Maximenko currents, Ekman pumping, geostrophic subduction and total S_u.
6. [`docs/advection_scheme_comparison.md`](archive/investigations/advection_scheme_comparison.md), [`docs/global_muscl_advection_pilot.md`](archive/investigations/global_muscl_advection_pilot.md) and [`docs/interactive_sst_preview.md`](../docs/interactive_sst_preview.md): transported temperatures, face budgets, numerical integration and coarse preview boundary policies.
7. [`docs/obduction_only_implementation.md`](../docs/obduction_only_implementation.md) and [`docs/obduction_sensitivity_and_timestep_audit.md`](../docs/obduction_sensitivity_and_timestep_audit.md): vertical exchange closure, numerical accuracy and physical sensitivity.
8. [`docs/architecture.md`](../docs/architecture.md) and [`docs/experiment_reset_and_static_viewer.md`](../docs/experiment_reset_and_static_viewer.md): code organisation, current supported modes, static fields and removal of older experiment history.

## 13. Open decisions before treating the model as a decadal research result

1. **Atmospheric forcing:** Is a historical twelve-PC turbulent heat-flux proxy adequate for decadal variability, and how should independent stochastic PC variability eventually be generated and validated? This extension is **not implemented**.
2. **Air–sea damping:** Can the empirical gamma be interpreted independently of the unadjusted flux regression and explicit ocean exchange? Do not assume this is resolved by fitting a smaller gamma to SST skill.
3. **H and unresolved mixing:** How sensitive are persistence and spatial patterns to fixed maximum-month H, depth gradients, and constant `κ`?
4. **Anomalous Ekman mean-gradient forcing:** Task 2A now tests `−(V′_Ek/H)·∇\bar\Theta` separately from anomaly transport and turbulent regression using a provisional annual ERA5 surface proxy (§8.1). A defensible observed **fixed-layer** background and its supported gradients still require validation. The reference-state/strict-temporal-mean distinction in §2.1 remains.
5. **Advection support:** The four regional five-year paint drops and numerical audit are **completed** (§11.3–11.4), but do not establish basinwide physical skill or five-year spatial convergence. How sensitive are full SST runs to incomplete mean-current coverage, prescribed matched-control inflow and coarse-flow transport?
6. **Vertical exchange:** Can a zero-anomaly subsurface reservoir be justified for interannual/decadal variability, given that it discards re-emergence and memory? An optional prognostic or prescribed subsurface anomaly is **future work**, not the present model.
7. **Combining circulation processes:** What compatible discrete continuity/temperature budget avoids double counting Ekman and vertical exchange and respects artificial boundaries? A deliberately provisional complete workflow should still pass dimensional, constant-state, finite-value and discrete-budget tests; the current paired combined workflow is numerically verified (§9.3), with provisional physical closure and boundary limitations; extending it requires further sensitivity tests.
8. **Validation target and time span:** Start with qualified winter SST and fixed-layer-versus-surface uncertainty, then extend a reproducible combined workflow beyond the two-year interactive preview and analyse persistence, variance, regional evolution, autocorrelation and spectra. Year-round ERA5 SST is an exploratory proxy until an observation operator or fixed-layer reference is justified.

**Bottom line:** The project has a defensible, traceable *implemented* statistical–dynamical system, but different pieces of the data chain have different provenance and levels of physical validation. Task 2B now supplies the **first end-to-end, budget-consistent paired combined workflow**, using explicitly provisional closures rather than asserting high SST skill. Its provisionally implemented anomalous Ekman mean-gradient forcing, fixed-layer/SST observation mismatch and possible raw-flux/damping overlap must be specified and tested rather than hidden. A reproducible initial combined run can then serve as the baseline for systematic physical and numerical improvements.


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
