# A14 · Temperature reference and measurement contract

29 December 2026 · [Synthesis](a14_scientific_synthesis.md) · [Acceptance tests](a14_engineering_handoff.md)

## 1. What is warm? F01

Imagine two columns receiving the same anomalous energy per square metre. If one
contains twice as much water, its temperature changes half as much. Water can also
move between columns. For a fixed column to stay full, any net horizontal export
must be replaced from below. The temperature of that replacement matters.

The dissertation title concerns global SST anomalies. Czaja's 25 November 2026
notes, Eq. 1, motivate a different state. With upward z, local fixed H in metres,
potential temperature θ referenced to 0 dbar and a chosen background,

$$
\Theta=H^{-1}\int_{-H}^{0}\theta\,dz,\qquad T=\Theta'=\Theta-\overline\Theta.
$$

T in K is the simulated anomaly, not skin SST, salinity, absolute temperature,
a seasonal mixed layer of depth h(t), or whole-ocean heat content. Its heat
anomaly is ρcₚ A H T joules. This conversion assumes uniform heat capacity.
There is no seasonal entrainment, prognostic vertical profile or moving H.
A monthly comparison climatology is a statistical transformation, not a term
removed from the evolving state every January. The prescribed background gradient
uses a surface proxy, not the measured vertical mean. B0 starts with zero anomaly,
not a mapped initial observation. Historical variable names containing SST do
not override this definition.

**Mandatory label for each output/score:** case and parent, quantity and unit,
anomaly and gradient references, H product, mask ID and denominator, period,
initial state, forcing labels and actual valid times, observation operator,
weight and aggregation order, fit/detrend, operator version and uncertainty.
"Global" in the common files means combined sampled extratropics.

## 2. From heat to concentration · F17

Write U = H **v**geo + **V**Ek (m²/s), net upward inflow
u = div U, b⁺ = max(u,0), b⁻ = max(−u,0) in m/s. Thus 0 = −div U + b⁺ − b⁻;
notes Sᵤ = −u is positive **down**. Mean Ekman pumping is positive upward.
After subtracting a balanced background, approximating horizontal temperature
by the layer value and using the local temperature for departing water,

$$
H\partial_t T=-\nabla_h\cdot(\mathbf U T)+b^+T_b-b^-T
+\nabla_h\cdot(\kappa H\nabla_hT)+(F_{\rm turb}'+Q_{\rm Ek}'-\gamma T)/(\rho c_p).
$$

Expanding the product gives −T div U − b⁻T = −b⁺T. Hence

$$
\partial_t T=-\frac{\mathbf U}{H}\cdot\nabla_hT+
\frac{b^+}{H}(T_b-T)+
\frac{\nabla_h\cdot(\kappa H\nabla_hT)}H+
\frac{F_{\rm turb}'+Q_{\rm Ek}'-\gamma T}{\rho c_pH}.
$$

Every term here is K/s. Subduction removes volume and heat even where its
direct concentration effect cancels. Convergence of water at another temperature
still changes T. Net exchange after coarsening is not the sum of native positive
parts. The equalities describe the closure, not an exact vertically resolved ocean.

| Input or term | Physical and implementation meaning |
|---|---|
| ρ = 1025 kg/m³; cₚ = 3990 J/(kg K) | Fixed reference seawater; no prognostic salinity. |
| F′turb, Q′Ek, −γT (W/m²) | Downward heat warms; equivalent wind heating is not a second air–sea flux. Positive T is damped. Historical γ = 16.072239642825945 W m⁻² K⁻¹. |
| Mean velocity (m/s) | Supplied east/north CNES-CLS22 surface geostrophy (1993–2012) used through H; add Jan 1979–Dec 2025 mean ERA5 wind transport divided by H. Neither coeval nor a measured depth average. |
| T_b (K) | Zero incoming **anomaly** in B0/L0. B1/D1 prescribe mapped base anomalies on covered upward transport, zero on uncovered transport, no renormalization; sink unchanged. |
| κ = 1000 m²/s | Down-gradient horizontal mixing of anomaly; not a measured local diffusivity. No separate vertical diffusion profile. |
| External reservoir | Incoming open face uses control T; outgoing uses interior T. A heat source or sink for the core, not a closed global ocean. |

**Source errata, not edits.** [Notation and PDF fingerprint](notation.md) and
the external audit §B distinguish notes Eqs. 2–7 (water balance and broad
effective forcing) from the implemented decomposition. Eq. 8 requires the
Eq. 3 flux conversion, not bare W/m². Eqs. 12–14 require local products before
vertical averaging: mean velocity times mean anomaly neglects shear covariance.
Eq. 16's folded Ekman transport cannot be added again to explicit mean advection.
For Eq. 17 expand diffusion to κ∇²T + [∇(κH)/H]·∇T. The left-side effective
drift is −∇(κH)/H in m/s, not −∇(κH); a bare Laplacian alone requires
constant κH or accounted drift. Keep the divergence form. Source and tracer
tests below distinguish missing H, duplicate H and wrong signs.

## 3. Weather, not an identified innovation

[Annual24 derivation](a05_atmospheric_basis_and_truncation.md) ·
[pressure source](../src/ssta_model/analysis/pressure_span.py) ·
[targets](../src/ssta_model/analysis/atmosphere_targets.py) ·
[calibration](a07_air_sea_feedback.md).

For Jan 1979–Oct 2026, 574 ERA5 monthly labels, align 00 UTC pressure with
06 UTC surface by month. For each hemisphere use all longitudes 20–90°
including land. Subtract each calendar month's mean from MSLP in hPa, multiply
by √cos φ (exact poles zero). Diagonalize XXᵀ/(n−1); standardized time scores
Z = √(n−1) times retained orthonormal eigenvectors. No local scaling, trend
removal or day weighting. Keep historical orientation and ordering. V02-R
applies the original 12-mode slopes without the stored intercept; B/L use 24 per hemisphere, annual, no intercept.
For calendar anomalies Y of turbulent latent plus sensible rates or each stress,
β = ZᵀY/(n−1), prediction Zβ. Apply original scores without window recentering.
Do not rotate maps without the matching scores. Pressure explained variance
is not flux power or the variance of heating divided by thermal capacity.

For east/north stress in N/m² and signed Coriolis f in s⁻¹,
**V**′Ek = (τ′y,−τ′x)/(ρ f); Q′Ek = −ρcₚ **V**′Ek·∇Θ̄.
Use wet gradients of the equally weighted twelve 1979–2025 ERA5 SST
climatologies. The native stress transform is restricted to supported ocean
10–85° absolute latitude, intersected with the thermal mask. Unsupported
gradient contribution counts zero, not measured zero; reject missing required
rates. Aggregate by active area, then divide by parent capacity. Hold through
the actual month. Mean Ekman is already in U; variable advection of T is off.
No explicit radiation in B0. D uses realized anomalies; F72 projects realized
joint tendencies; J1 adds realized radiation and removes explicit damping.
None is a newly identified stochastic atmosphere.

Historical γ came from area averaging positive reliable lag-one
−Cov(Sₜ₋₁,Qₜ)/Cov(Sₜ₋₁,Sₜ), S observed SST, not T. Require complete
open-water fields, S sample SD ≥.1 K, positive denominator and r≥.2 across
lags 1–3 on common response times; see A07 for near-zero guard and selection.
Observed weather persistence, averaging and SST response confound the estimate.
If a flux includes −λS and one also subtracts γT, correlated cooling may
overlap. S is prescribed, however, so this is not two derivatives with
respect to T. Feeding a state-dependent net flux back and adding the same
feedback explicitly would count it twice. Preserve conditional interpretation
and the covariance of wind and turbulent heating.

## 4. Support and sampling index · F15

| ID | Support and denominator | Limits / exact definition |
|---|---|---|
| N | ERA5 project 0.25° grid, decreasing latitude, cyclic 1440 longitudes, centre ≥20°N or ≤20°S; lsm < .5, positive finite H, all original 12 slopes finite, original initial validity. | [Mask](../src/ssta_model/data/model_inputs.py), [runtime](../src/ssta_model/data/runtime.py). Neither γ reliability nor perennial ice exclusion defines active water. |
| H | [Winter depth](v04m_fixed_layer_depth_audit.md): de Boyer Montégut valid positive source-ocean monthly maximum **before** masked bilinear remapping. Native active north 10.2567–1221.185 m, south 21.1507–569.496 m. | Missing months excluded, not required to number twelve. No new bathymetry assertion. Containing-cell alternative is not adopted. |
| P | Two 141×720 parent arrays, nominal 0.5°, factor-two native grouping with clipped edges. A = sum active areas, V = sum AH, H_eff = V/A. | [Cache](../src/ssta_model/data/preview_cache.py). Spherical A = R² Δλ (sin φN − sin φS), radians, R = 6371229 m. No filling dry pieces. |
| E3 | [Complete faces](v01e_modern_circulation.md): all active children have complete faces and every outer face known. [Coverage](v01g_expanded_cnes_transport.md) 211.389 million km² / active area = 92.630156%. | Coast closed; missing ocean not land. Unsupported active fringe retains thermal physics and diffusion, no advective update or paired exchange. |
| O | [O01](o01_argo_fixed_layer_observations.md), [O01-T](o01t_argo_potential_temperature.md), [O02](o02_statistical_evaluation.md): 1° mapped RG Argo, −65 to 80° coverage, 22,052 common footprints (7,273 N, 14,779 S), 191.618811 million km². | 83.967081% of active area. Native overlap can reach ±19.5° centres. Require all active contributions integrable throughout; retain partial E3 footprints. Fully E3 subset 20,203. |
| M | O, Feb 2008–Jan 2013 Argo A, population variance after local time centring. Supplied model climatologies versus RG 2004–18 calendar anomalies. | 60 completed states excluding zero. V02-R Feb 1979–Jan 1984 **not coeval**. Argo B Feb 2013–Jan 2018. |
| R | M subsets by effective H <50, 50–<150, ≥150 m; [front masks](../src/ssta_model/analysis/long_reference.py) Gulf Stream 30–40N 80–60W, Extension 35–45N 60–40W, Kuroshio 30–45N 130–180E, Agulhas 50–30S 10–60E. | Renormalize area within selection; not numerical risk boxes. V03-E common masks: 18,598 fully supported ≥100 km from open faces vs 2,087 touching the support interface; native classes 6 vs 2/3/4 are distinct; G2's 18,513 cells are a different diagnostic. |
| S | A07 S vs layer on O 2004–18 own calendars; 18,789 open subset. Calibration uses separate ocean screen ice ≤.05 throughout, 303,211 positive reliable cells. | Local winter DJF north/JJA south, summer reversed. Do not extrapolate to ice or transfer calibration counts to O. |
| Q | [Q3](v04q3_ecco_comparative_diagnosis.md) 48–56N 45–30W, 195 wet ECCO columns intersect 120 full-E3 O cells, 90 complete. Clip wet area, assume uniform mapped profile within overlap. | M dates but each product removes its own five-year calendar. B0 elapsed trapezoids: dense Feb 2008/09, 58 two-endpoint proxies. Not M endpoints. |
| T | [A12](a12_low_frequency.md) O Jan 2004–Dec 2018, L completed endpoints vs monthly mapped estimates, local mean removed. | Equal month index, no primary detrend; spatial averaging precedes local spectra. No mapping to pre-2004 observations. |

O maps **to** the observation: reconstruct temperature/salinity, convert to
potential temperature at 0 dbar before averaging, extend shallowest valid
value to surface, integrate interpolated profile to each local H, combine
by physical overlap volume. Apply the same volume weights to parent values.
Subsequent regional statistics weight active overlap **area**, not volume.
No new independent profiles are created. A joint twelve-month H, bathymetry,
ice, full-wet gradient, interior and profile-density comparison remains absent.

## 5. ECCO is a comparator, not another B0 term · F13

[Q2b](v04q2b_ecco_reconstruction.md) retains fractional and two staircase
cuts with native moving thickness h = Σ fₖ drFₖ hFacCₖ (1+ETAN/Depth);
here fₖ is a cut fraction, not Coriolis. R = 1029 × 3994 in ECCO, not B0 ρcₚ.
Use arithmetic endpoint midpoints m, interval seconds τ, heat convergence
Qᵢ W/m² and volume convergence vᵢ m/s per area. Then

$$
\Delta(hT)=h_m\Delta T+T_m\Delta h,\quad
J_i=\tau(Q_i/R-T_m v_i)/h_m,\quad \sum_i J_i=\Delta T .
$$

Pair **before** mapping. Include steps and exterior faces in lateral transport;
subtract signed top from vertical to obtain lower transport. Assign top mass
and heat once to surface with nonshortwave and absorbed shortwave, zero volume
to diffusion, independent heat and volume residuals to remainder. No extra
motion correction or inferred freshwater temperature. A uniform reference
shift changes heat by R times shift times volume flux; paired increments cancel it.
Use UTC 28–31 day exposure: subtract phase-total increment per phase second
times actual seconds. Carry the fitted increment sum minus cyclic endpoint
climate change as a **calendar correction**, not ocean work. Keep residual,
exposure alternative, cut, map and fit labels. Work = anomaly midpoint × J
(K²/interval), sum within groups before splitting signs. B0 counts anomalous
Ekman with ocean in this comparison. [A10](a10_ecco_pairing.md) preserves
state comparisons but invalidates unqualified raw horizontal rankings.

## 6. Executed finite-volume scheme

[Faces](../src/ssta_model/physics/masked_advection.py) · [pairing](../src/ssta_model/physics/paired_exchange.py) ·
[RK](../src/ssta_model/physics/advection.py) · [thermal graph](../src/ssta_model/physics/horizontal_diffusion.py) ·
[composition](../src/ssta_model/core/higher_order_coupling.py) · [stage ledger](../src/ssta_model/fixed_layer_baseline.py).

1. Average adjacent native H times total velocity; multiply by face length
   (R = 6371000 m, cosine at latitude edge for south faces, negate northward
   component). Sum signed native outer transports, never reconstruct from
   coarse speed. Define outward F in m³/s, D = ΣF, B↑ = max(D,0),
   B↓ = max(−D,0). Fixed V dT/dt = −ΣF q + B↑T_b − B↓T plus thermal terms.
2. A advances (−ΣF q + DT)/V; B includes B↑(T_b−T)/V. Their sum recovers
   the conservative form **at one state**. Actual split quadratures differ;
   retain their signed mismatch. Boundary inflow uses the arithmetic control
   face average interpolated linearly between monthly endpoints at actual RK
   times; outflow uses the adjacent cell. Control has heating, damping and
   diffusion, no advection/exchange and no feedback from the main run.
3. For successive differences a,b, MC slope is zero if ab≤0, otherwise
   sign(a) min(2|a|,2|b|,|a+b|/2). Shared internal trace q is upwind cell
   plus signed half slope. Historical core-only-v1 required core neighbours;
   wet-pairs-v2 additionally requires both directional apertures, independent
   of net flow. Missing eligibility means zero slope. Preserve both identities.
4. For each actual month split into ceil(seconds/43200) equal pieces. A (advection) half,
   B (thermal) full, A half. A uses equal substeps satisfying max sum of absolute face
   transports times substep/V ≤.25. SSPRK2 takes an Euler stage then averages
   the initial state with the second Euler result. Check stage envelopes;
   never clip. Only completed coupling states represent physical comparison times.
5. For B with volume matrix M, forcing s in K m³/s and positive loss L
   (γA/(ρcₚ), upward rate times volume and graph Laplacian), solve
   (M + δL/2)T₁ = (M − δL/2)T₀ + δs by CG relative tolerance 1e−14.
   Native link conductance κ times harmonic H times face length over spacing
   gives opposing exchanges; project to parents, no dry links. A fully
   active polar row shares one degree of freedom with summed mass, flux and
   area; omit zonal zero distances and reject ambiguous partial caps.
6. Initial boundary plus monthly endpoints; February's completed label means
   1 March, not a February mean. Keep actual stage-integrated J and K, divide
   by elapsed days for K/day. Check water, heat and cell closure independently.
   For Z = ΣVT²/2, each stage uses midpoint times actual increment. An oriented
   internal i→j face contributes F(Tⱼ−Tᵢ)[q−(Tᵢ+Tⱼ)/2] after the matching
   divergence allocation; retain the complementary divergence work. Midpoint
   gives zero internal residual, upwind −|F|(ΔT)²/2, MC may have either sign. Keep RK remainder,
   boundary/cut flux, cap projection, thermal diffusion −ΣG(ΔT)² and paired
   exchange separate. Z is neither heat nor centred area variance. See
   [A04b](a04b_historical_numerical_attenuation.md) and the [test matrix](a14_engineering_handoff.md).

For clarity, the full instantaneous advective plus paired contribution to
dZ/dt is the sum of those internal residuals, plus Σopen F(T²/2−Tq),
minus Σ(B↑+B↓)T²/2, plus ΣB↑T T_b. Thus an open edge or the bottom can
remove quadratic content even with zero internal residual. Do not book
downward loss twice. As an execution check, each retained A04b half-day
has two 21,600 s advective calls with six 3,600 s SSPRK2 steps each,
bracketing one 43,200 s CN solve, not 86,400 s elapsed.

Source crosswalk: [mask and depth](../src/ssta_model/data/mean_circulation.py),
[projected links](../src/ssta_model/data/preview.py),
[control and circulation](../src/ssta_model/expanded_cnes_transport.py),
[historical B](../configs/v04b_prescribed_subsurface.toml),
[L](../configs/v04l_long_historical_reference.toml),
[original slopes](v03a_atmospheric_forcing_characterization.md),
[O weights](../src/ssta_model/statistical_evaluation.py) and
[common support](../src/ssta_model/analysis/prescribed_subsurface_response.py).
