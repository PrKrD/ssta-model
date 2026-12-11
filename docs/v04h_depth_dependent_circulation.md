# V04-H — Depth-dependent geostrophic circulation representativeness

**Completed offline: 6 December 2026. No ocean integration, production circulation replacement, parameter fitting or Git publication.** Annual24 remains the experimental atmospheric reference.

## Decision

On supported 1° footprints, the CNES surface-through-H approximation is a reasonable **first-order conditional proxy**, not independently validated layer-mean velocity. Layer-minus-surface vector RMS is **5.165 mm/s**, the conditional/reference RMS speed ratio is **0.96751**, and centred vector correlation is **0.99901**. Velocity differences do **not** increase monotonically with H; absolute transport differences do, partly because transport contains H. Shallow-layer coverage is only48.28%, so the shallow conclusion is especially conditional.

The result establishes a nonzero, spatially structured relative-shear correction and measurable vertical heat covariance. It does not establish the absolute current error, explain the observed heat-budget residual, or justify a production transport change. A conditional face-consistent sensitivity is scientifically plausible, but **deferred until a bounded coeval surface-reference comparison**. No forward integration is recommended immediately. Anomalous geostrophic heat transport remains a separate subsequent hypothesis.

## Versioned starting point and scope

Base Git commit `5808f42f622daf477425f25125b00c98b3657066` is published V04-G. V04-G2 was complete but unpublished. Its receipt and entire final seal were verified before H; exact completion sources/documents remain in its completion archive. H starts at `G2@sha256:9fdb26165928b295b91d8743354a3a90840bc5796a809357913404564bc34823`, not an invented commit. [Starting receipt](../runs/scientific_analysis/v04h_depth_dependent_circulation/starting_point.json). This user request authorizes quantitative H and required live-document updates, not Git/Cesium publication.

Read context: repository guidance, maintained state and cumulative provenance, updated Czaja notes, canonical notation, V01-E/F, O01-T, V04-A, V04-G/G2 and relevant earlier circulation/observation reports. Existing raw profiles, native fixed-H, CNES-CLS22, mean Ekman and O01/O02 overlap products are reused. No new dataset was acquired.

## Hydrography, method and support

- Original paired RG2019 T/SP, January2004–December2018,180 monthly maps. Reconstruct supplied mean plus anomaly **before** SA/CT or dynamic-height evaluation; no month-end model states or new trajectories are involved. TIME uses the existing RG monthly-coordinate decoder, not invented CF dates.
- O01-T interpretation retained: mapped T treated conditionally as in-situ ITS-90 and SP as PSS-78. Source metadata do not independently settle that convention. The previously flagged below-freezing mapped sample is not clipped or silently repaired. No salinity prognostic state is added.
- Installed GSW3.6.19: `SA_from_SP(SP,p,lon,lat)`, `CT_from_t(SA,t,p)`, `geo_strf_dyn_height(SA,CT,p,p_ref=2.5,axis=0,max_dp=1.0,interp_method="pchip")`. SA is g/kg, CT °C, sea pressure dbar, dynamic height geopotential anomaly m²/s². GSW handles the dbar-to-Pa conversion; **no extra g** multiplies the geostrophic derivative.
- Relative reference is the common shallowest2.5dbar, not a deep level of no motion. Dynamic height is integrated relative to that pressure; δu and δv are exactly zero there. Pressure becomes geometric depth using actual profile latitude only when constructing the vertical H integral.
- Meridional station-pair u=−ΔΨ/(f_mid RΔφ), zonal station-pair v=ΔΨ/(f_lat RcosφΔλ), with original R=6371000m and Ω=7.2921e−5s⁻¹. Longitude is cyclic. Each centred vector requires both adjacent corresponding faces; no one-sided latitude derivative or missing-neighbour fill. Horizontal derivatives are on **common pressure surfaces before variable-H integration**.
- Diagnostic support additionally requires finite contiguous paired T/SP, SP≥0, both named BATHYMETRY_MASK==1 and pressure within both named mapping limits. These extra conservative restrictions do **not** retroactively change O01-T or certify unresolved source flag semantics. Cardinal profile pairs require known ocean along five original0.25° surface-path samples; subsurface bathymetric connectivity remains unverified. Missing bottles/neighbours/domain edges remain missing; no below-bottom extrapolation.
- Source1° hydrography plus the derivative halo is the independent resolution. Reusing finer CNES/native-H contributors does not create independent subdegree hydrographic observations. Only original O02 output cells are reported; no tropical extension.
- There are23,451 halo profiles and49 pressure levels,2.5–1250dbar. Monthly conversion covers66,492,180 valid samples;236,504 (0.3557%) fall outside the GSW funnel. They are retained and explicitly qualified, not clipped. This is an EOS-domain limitation, not a certified uncertainty estimate. Static conversion has no funnel-outside samples.

Official methodological references: [GSW dynamic height](https://teos-10.org/pubs/gsw/html/gsw_geo_strf_dyn_height.html), [GSW geostrophic velocity](https://teos-10.org/pubs/gsw/html/gsw_geostrophic_velocity.html), [RG climatology](https://sio-argo.ucsd.edu/RG_Climatology.html). The GSW web implementation describes an integration scheme that may differ from this installed Python pchip default; the exact installed API/kwargs and tests, not a claim of identical interpolation internals, define this execution. RG maps are spatially smoothed and early-array/initial-guess limitations persist.

## Conditional anchor and native geometry

The existing CNES surface mean (1993–2012) anchors the2.5dbar reference of Argo2004–2018. Thus u_cond(z)=u_CNES+mean(δu(z)) is **conditional**, not observed absolute velocity; near-surface equivalence and epoch mismatch remain unresolved. CNES err_u/err_v units remain unresolved (metadata m, not certified m/s velocity errors); no confidence intervals are manufactured.

For each original contributor j, integrate the collocated relative profile to **its own native H_j**, including the partial last segment, then area-aggregate. Original native H reaches about1221m;1250dbar provides the necessary bracketing support where valid. The0-to-shallowest-depth cap has δu=0 and constant top θ. With A_k=Σ_j A_j, V_k=Σ_j A_j H_j and H_eff=V_k/A_k:

```text
M_surface,k = Σ A_j H_j u_surface,j / A_k
M_layer,k   = M_surface,k + Σ A_j ∫_0^H_j mean(δu(z)) dz / A_k
u_surface-equivalent,k = M_surface,k / H_eff
u_layer,k              = M_layer,k / H_eff
```

The compared “surface velocity” is therefore the **H-weighted transport-equivalent reference**, not a simple footprint-area mean surface speed. Both alternatives use identical native contributors, masks and original A/V/H; no partial-footprint renormalization. Mean Ekman remains its original already-depth-integrated m²/s transport, aggregated with area and added once only for the divergence comparison. It is not multiplied/divided by H to create geostrophic transport.

## Matched-support circulation results

Area weights are original physical footprint areas, groups original effective-H definitions. Signed differences are conditional minus reference. Direction statistics exclude exactly zero vectors; no arbitrary speed threshold. “Global” means the original extratropical observation domain, not the whole ocean.

| Group | Supported cells | Original area % | Δeast mm/s | Δnorth mm/s | Vector RMS Δu mm/s | RMS speed ratio | Mean angle ° | Vector RMS ΔM m²/s |
|---|---:|---:|---:|---:|---:|---:|---:|---:|
| Global | 19211 | 89.24 | -3.874 | -0.053 | 5.165 | 0.96751 | 5.80 | 0.7857 |
| H_lt50 | 245 | 48.28 | -4.208 | 0.069 | 5.571 | 0.95721 | 4.23 | 0.2589 |
| H_50_150 | 12966 | 89.27 | -4.022 | -0.031 | 5.334 | 0.96752 | 6.02 | 0.5220 |
| H_ge150 | 6000 | 93.72 | -3.468 | -0.119 | 4.666 | 0.96771 | 5.33 | 1.2458 |
| North Atlantic | 2103 | 85.90 | -3.161 | 1.012 | 5.430 | 0.97539 | 8.72 | 1.2199 |
| North Pacific | 3332 | 88.41 | -3.982 | -0.099 | 5.822 | 0.95801 | 6.60 | 0.5871 |
| South Atlantic | 2755 | 93.96 | -3.367 | -0.278 | 4.227 | 0.97567 | 3.64 | 0.5803 |
| Southern Indian Ocean | 4179 | 94.17 | -4.704 | -0.221 | 5.573 | 0.97044 | 6.92 | 0.7977 |

Relative-only support is19,301 of22,052 cells; conditional support19,211,89.2384% original area. H groups retain245/597,12966/14964 and6000/6491 cells respectively. Global signed transport differences are−0.50053 east and−0.01207 north m²/s. Deep transport RMS changes23.9711→23.1836m²/s; its RMS difference1.2458m²/s is not a 1.2458m/s velocity error.

Global area-weighted cell speed ratios p10/median/p90 are0.77170/0.94121/1.07632; some cells accelerate. Direction reversals occupy0.2486% of matched area. The ratio of area-mean speeds0.94650 differs from the RMS-speed ratio0.96751; neither is a fitted attenuation. No universal multiplicative correction is warranted.

Reference-speed quartiles are chosen by original area, not shear outcome. Weakest/strongest quartiles have reference RMS13.27/153.13mm/s and difference RMS4.42/6.08mm/s; mean direction differences15.69°/0.79°. Weak-current direction/relative-ratio tails are much less stable, although strong-current absolute differences are larger.

### Named current-system checks

These broad geographical boxes are descriptive diagnostics, not detected front masks or fitted physical parameters. Saved bounds: Gulf Stream30–45N,80–40W; Kuroshio30–45N,130–180E; Brazil–Malvinas50–30S,65–35W; Agulhas50–30S,10–60E; Southern Ocean frontal belt60–40S,all longitude. They overlap, so do not sum their statistics. Common1° hydrography smooths narrow jets/fronts.

| Box | Cells | Area % | RMS Δu mm/s | RMS speed ratio | Mean angle ° | RMS ΔM m²/s |
|---|---:|---:|---:|---:|---:|---:|
| Gulf Stream and extension | 431 | 90.44 | 6.616 | 0.9827 | 5.33 | 0.9118 |
| Gulf Stream and extension H>=150m | 139 | 98.50 | 6.772 | 0.9662 | 4.08 | 1.3026 |
| Kuroshio and extension | 611 | 90.74 | 8.990 | 0.9542 | 4.09 | 1.0741 |
| Kuroshio and extension H>=150m | 93 | 94.13 | 6.938 | 0.9552 | 6.52 | 1.1238 |
| Brazil Malvinas confluence | 393 | 94.44 | 4.941 | 0.9851 | 4.97 | 0.6136 |
| Brazil Malvinas confluence H>=150m | 55 | 100.00 | 4.421 | 0.9672 | 1.59 | 0.7249 |
| Agulhas and return | 914 | 97.05 | 6.632 | 0.9741 | 4.42 | 0.7937 |
| Agulhas and return H>=150m | 205 | 99.55 | 5.418 | 0.9689 | 2.47 | 0.9642 |
| Southern Ocean frontal belt | 6667 | 96.46 | 4.361 | 0.9712 | 3.67 | 0.8759 |
| Southern Ocean frontal belt H>=150m | 3708 | 96.53 | 4.274 | 0.9705 | 3.79 | 1.0760 |

Kuroshio/extension has larger box-wide corrections than the Southern Ocean broad belt, but deep-only corrections do not uniformly exceed the full-box values. Maps show enhanced transport changes along extensions, Southern Ocean fronts and parts of the northern Atlantic. Zonal signed mean correction is predominantly westward; meridional correction changes sign regionally. Direction changes and occasional speed increases rule out a scalar universal reduction. Selected strong/deep profiles document depth structure, not an independent velocity validation.

### Temporal and thermodynamic sensitivity

Monthly-before-mean EOS conversion is primary. Converting the supplied static means instead changes the integrated correction by0.10453mm/s RMS globally (shallow0.04658,intermediate0.09941,deep0.11901), much smaller than5.165mm/s circulation correction, but nonzero. This is a methodological sensitivity, not observational uncertainty.

The layer relative-correction vector standard deviation is3.404mm/s globally. Its regional east/north mean ACF at lag12 is0.97475/0.91898; this includes the seasonal cycle, not deseasoned stochastic persistence. Regional signed five-year mean corrections for2004–08,2009–13,2014–18 are east−3.8826/−3.8627/−3.8771mm/s and north−0.05283/−0.04417/−0.06190mm/s. Complete basin/H statistics and lags1–12 are retained. These quantify **relative-to2.5dbar shear variability only**, not complete absolute-current anomalies; the surface-reference anomalies are missing.

## Bounded vertical heat-transport covariance

24 full-wet, original-interior, all180-month-supported examples: area-median and maximum **reference-speed** cell per four original basin×three H groups, selected without inspecting shear/covariance outcomes. Some selected deep examples lie in frontal/extension regimes. They are deliberate examples, not random/area-representative basin estimates. Absolute monthly T/SP is converted to potential temperature referenced to0dbar and anomalies against the original2004–2018 calendar-month climatology. The conditional mean velocity profile is held **fixed for all180 months**; monthly shear is not inadvertently included.

At each original native-H contributor, Θ′_j=H_j⁻¹∫θ′dz. The compared footprint flux vectors are:

```text
F1 = Σ A_j H_j u_surface,j Θ′_j / A_k
F2 = Σ A_j H_j [u_surface,j+mean(δubar)_j] Θ′_j / A_k
F3 = F1 + Σ A_j ∫ mean(δu(z)) θ′(z,t) dz / A_k
F3−F2 = Σ A_j ∫ [mean(δu(z))−mean(δubar)_j][θ′−Θ′_j] dz / A_k
```

This isolates native-column vertical covariance; multiplying already-aggregated footprint velocities and temperatures would additionally confound horizontal/native-H covariance. Profiles are piecewise linear in geometric depth; their quadratic product is integrated exactly, including partial H and the top cap. Source profiles are not duplicated as full raw archives.

Across these24 examples, RMS(F2−F1)/RMS(F1)=**0.301–21.699%**; RMS(F3−F2)/RMS(F2)=**0.0485–5.381%**. Vertical-covariance flux RMS spans**0.03745–2.51497MW/m**, using unchanged ρ=1025kg/m³ and c_p=3990J/(kg K). Signed temporal means are approximately zero under fixed velocity/calendar anomalies; full signed east/north statistics are saved. Covariance is secondary here but locally non-negligible, not demonstrated to grow monotonically with H. Flux vectors in K m²/s or W/m are **not** local K/day heating, residual corrections or causal missing heat sources. No heat-flux divergence or observed-budget correction is inferred.

Independent centred-covariance recomputation differs fromF3−F2 by at most1.88e−13K m²/s. Reconstructed native-H-aggregated layer anomalies match original O01-T within1.31e−14K. Integrating the time-mean relative profile matches the mean monthly integrated correction within2.08e−17m/s.

## Conservative paired-exchange implications

A separate1° shared-face calculation is possible only on full-wet original rectangles with complete common neighbouring conditional geostrophy and Ekman support:17,401 cells,81.1813% original area. Unknown edges remain missing, not zero-flux walls. Face transport is the arithmetic centre-to-shared-face average; meridional/zonal face lengths use original R=6371000m and cell volumes/areas remain original overlap-derived. Internal faces cancel exactly up to rounding and restricted-domain boundary ledger errors are1.48e−17/2.51e−18 relative. This is a footprint-scale diagnosis, **not E3 computational face transport** and not a production candidate.

D is net outward volume transport m³/s; S_u=−D/A is downward-positive m/s. Positive D requires the paired upward volume exchange max(D,0), with λ=max(D,0)/V. Both alternatives include the identical already-integrated Ekman transport exactly once. A future horizontal transport change must change its divergence and paired exchange together.

| Group | Supported cells | Original area % | RMS ΔS_u m/s | Surface S_u RMS m/s | Layer S_u RMS m/s | Restricted upward Sv: surface→layer |
|---|---:|---:|---:|---:|---:|---:|
| Global | 17401 | 81.18 | 1.2513e-06 | 2.035e-05 | 2.0049e-05 | 751.947→735.442 |
| H_lt50 | 132 | 25.98 | 3.3773e-07 | 4.6843e-06 | 4.6607e-06 | 1.007→0.995 |
| H_50_150 | 11669 | 80.79 | 6.2189e-07 | 1.1342e-05 | 1.1195e-05 | 300.762→294.762 |
| H_ge150 | 5600 | 88.43 | 2.1386e-06 | 3.3821e-05 | 3.3302e-05 | 450.178→439.685 |

The restricted upward total decreases about2.20%; this is neither global ventilation nor an E3 comparison. Large absolute totals depend on the footprint interpolation/derivative and restricted geography; do not compare them directly with production E3 totals. Shallow divergence coverage is only25.98%, reinforcing that this is not an artificial complete field. No new production mask, reservoir or solver setting is created.

### Explicit geometry-support correction (original evidence retained)

An initial postprocessing full-wet check incorrectly compared authoritative overlap area to a nominal analytical1° spherical area at the existing strict2e−12/1e−3 tolerance; nominal/source differences around1e−5 made every full-wet flag false. The first heat step stopped before θ processing; the first divergence/selection records correctly expose zero support. They are preserved unchanged. The original monthly shear, transport, circulation statistics and original scientific input geometry were unaffected.

Correction uses **all original native cell areas**, original spherical-overlap scaling and complete source-domain rectangles, without relaxing tolerance.21,234 full-wet rectangles result. `geometry_support_corrected.nc` supersedes **only** the stale `full_wet_original_footprint` flag in immutable `relative_shear_diagnostics.nc`. Canonical heat selection is `heat_subset_selection_geometry_corrected.json`; canonical divergence is `footprint_divergence_authoritative_geometry.nc` with `paired_exchange_implications_geometry_corrected.json`. Do not use the preserved zero-support predecessor as a result. The correction receipt binds unchanged main velocity/statistics SHA-256 values; no monthly GSW rerun or ocean integration occurred.

## Interpretation and one next action

1. **Demonstrated:** depth-dependent relative geostrophy changes matched conditional transport; native-column covariance is nonzero and geometry couples transport with exchange. Static-versus-monthly EOS effects are small here.
2. **Not demonstrated:** an absolute observed layer-current bias, a universal surface-speed correction, an explanation of G/G2 observed residuals, or anomalous geostrophic heat-transport closure. One-degree smoothing and conservative support can underrepresent sharp observed fronts. Conditional anchoring, epoch mismatch, thermodynamic convention/funnel and subsurface-connectivity limitations remain.
3. **Decision:** retain current production circulation and annual24. Do not immediately launch a new full-ocean mean-transport integration. A conditional sensitivity is worth considering only after the reference audit and a face-consistent paired candidate are specified; no promotion is implied.

**Recommend exactly one bounded next investigation:** coeval surface-reference comparison in North Atlantic30–50N,80–40W, monthly January2004–December2018, using DUACS monthly `ugos`, `vgos`, `adt` (sea surface only), exact dataset `cmems_obs-sl_glo_phy-ssh_my_allsat-l4-duacs-0.125deg_P1M-m`. [Official service](https://data.marine.copernicus.eu/product/SEALEVEL_GLO_PHY_L4_MY_008_047/services) and [product manual](https://documentation.marine.copernicus.eu/PUM/CMEMS-SL-PUM-008-046-047-060-068.pdf). At nominal0.125°,180×160×320×3 float32 values ≈110.6MB numeric payload; allow roughly0.1–0.2GB including coordinates/QC, confirm provider size before authorized retrieval. This is a subset estimate, not a promised transfer size. No archive was downloaded.

Retain exact MDT/reference versions, monthly time bounds, vector coordinates/units, ice/coastal/QC masks and error-variable definitions. A coeval altimetric product is not independent absolute truth because MDT may be shared. Independent **depth** validation would still require velocity profiles/ADCP or appropriately referenced Argo trajectory/parking-depth velocities with position, pressure, timestamp, reference-velocity and QC metadata, plus bathymetry: surface through at least the original≈1221m H with a bracketing level≈1250m in selected deep regimes. T/SP alone cannot supply the absolute reference. No size is invented for these unselected sparse velocity datasets. This future validation requirement is not a second automatically authorized investigation. Relative-shear anomalies alone do not identify absolute-current anomalies. No anomalous-transport investigation or V05 is started.

## Resources, verification and retained evidence

Pre-execution estimate600–1800s,2.5GB peak and300MB incremental output. The monthly hydrographic processing phase took198.760s, peak714,801,152bytes; later analysis/rendering/hashing are outside that timer. Exact final disk use is in the completion receipt. No complete trajectories or full raw hydrographic archives are duplicated.

Ten focused numerical/version-guard tests and575 full software tests pass. The full suite retains one existing Starlette/httpx deprecation warning; the isolated focused run also exposes the environment’s NumPy/netCDF ABI-size warning, without a calculation/test failure. Ruff lint/format passes356 files in the complete established source/test set. Reference zero, N/S sign, spherical units, independent pressure integration, missing neighbours, top/partial H, exact product covariance, authoritative-area support and strict document-version guards are tested.

Final read-only verification checks legacy35,492 records, F/G/G2 seals separately, each inherited phase inventory, external/reference inputs, all new phase archives and final H seal. Only exact historical Git document versions and sealed fixed-path unpublished G2 predecessors can account for live research-document changes; scientific mismatches, unknown hashes and corrupted predecessor archives fail. Old manifests/execution records remain unchanged. Globetest stays read-only; no commit/push or publication is performed. Exact final source/report/live-document bytes are archived in H completion sources.

### Three figure families (PNG and PDF)

1. [Relative shear and selected deep profiles](../runs/scientific_analysis/v04h_depth_dependent_circulation/figures/figure_1_relative_shear.png): signed east/north maps, vector correction and reference-selected profiles; bands are monthly **relative-shear** standard deviation, not absolute-current uncertainty. Profiles stop at supported representative depth. Map colours clip at98th percentile for display only; statistics retain all values.
2. [Surface versus layer transport](../runs/scientific_analysis/v04h_depth_dependent_circulation/figures/figure_2_layer_transport.png): conditional speed changes, transport vector differences, matched-speed density and original-H groups. Grey regions are absent/unsupported, not zero current.
3. [Vertical covariance and exchange](../runs/scientific_analysis/v04h_depth_dependent_circulation/figures/figure_3_covariance_exchange.png):24 reference-selected examples in saved selection order, flux RMS and restricted shared-face ΔS_u/upward exchange. Flux panels are not temperature tendencies.

All three were visually inspected. Primary machine products, configuration and reproducibility entry point:

- [Configuration](../configs/v04h_depth_dependent_circulation.toml), [thin CLI](../experiments/assess_v04h_circulation.py), [reusable analysis](../src/ssta_model/depth_dependent_circulation.py), [numerical kernels](../src/ssta_model/analysis/geostrophic_shear.py).
- [Results directory](../runs/scientific_analysis/v04h_depth_dependent_circulation/): immutable relative-shear/transport dataset; corrected support companion; circulation, coverage, regional/current-strength/temporal/static-sensitivity statistics;24-site fixed-mean heat flux/profile diagnostics; canonical conservative divergence; geometry correction and physical-verification receipts; source archives; software logs; final document accounting, seal and completion receipt.
- [V04-G2 report](v04g2_transport_representativeness.md) remains unchanged. Required updates are reflected in [project state](../PROJECT_STATE.md) and [cumulative provenance](model_data_and_process_provenance.md).

**Complete V04-H and stop.** No integration, physical tuning, circulation replacement/promotion, new prognostic state, seasonal H, anomalous transport execution, stochastic generation, tropical extension, large acquisition or publication.
