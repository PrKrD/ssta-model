# V01-E — CNES-CLS2022 mean circulation assessment

## Decision

**Retain Maximenko as the production reference. Retain supplied CNES-CLS22
geostrophic velocities as the primary independent candidate for a subsequent
approved transport investigation. Do not adopt the candidate automatically.**

The supplied data raise coarse existing-policy coverage from **72.217% to
86.336%**, recovering substantial polar and Southern Ocean support. With V01
relaxed eligibility, CNES reaches **92.630%**, without activating any production
cells. However, nonzero artificial open faces increase from **4,900 to 7,696**
under existing support, and inferred vertical exchange becomes substantially
stronger, including questionable coastal/Arctic extremes. Coverage and budget
closure establish neither observational accuracy nor a physically validated
fixed-layer circulation.

This is an offline assessment of currents, faces, support and volume exchange.
**No temperature simulations, additional downloads, authoritative input changes,
new boundary prescriptions or Cesium assets were made.** Original fixed H,
active temperature domain, ERA5 coastline, tropical exclusion and independent
polar treatment remain unchanged. The prognostic scientific interpretation
remains fixed late-winter layer anomaly Θ′, not strictly SST; no ERA5 SST skill
criterion is used.

## 1. Exact supplied source

The inspected source is `data/raw/mdt_cnes_cls22_global.nc`, 99,625,634 bytes,
SHA-256 `7452575d07efde3280f6c1fd62d0f3fccf173b8afacc2e3d2f3f3261d2562256`.
It is preserved byte for byte. Full attributes, variable metadata, packed dtype,
scales, fills and decoded statistics are saved in `source_inspection.json`.

| Verified file property | Contents |
|---|---|
| Title / version / processing | MDT_CNES_CLS22 / 1.0 / L4; CF-1.6 |
| Creation / DOI | 2023-02-27T08:55:06Z; 10.24400/527896/a01-2023.003 |
| Dimensions | time=1, latitude=1440, longitude=2880, nv=2 |
| Latitude centres | Ascending −89.9375…89.9375°, spacing 0.125° |
| Longitude centres | Ascending −179.9375…179.9375°, spacing 0.125°; unique cyclic seam |
| Bounds / CRS | lat_bnds, lon_bnds; geographic CRS with semi-major axis 6,378,136.3 m, inverse flattening 298.257 |
| Reference period | 1993–2012; attributes bound 1993-01-01 through exclusive 2013-01-01 |
| Time coordinate | 2003-01-01 representative label, not an instantaneous current observation |
| Main fields | mdt (m), u/v explicitly mean eastward/northward **geostrophic** velocity (m/s) |
| Error fields | err_mdt (m); err_u/err_v have velocity-error names but **m** units in this file |
| Packing | Main six fields packed int32, scale_factor=0.0001, fill −2147483647; decoded float64 with NaN missing values |
| Availability | 2,657,317 finite MDT cells; 2,657,316 complete u/v cells; no finite velocity outside finite MDT |
| Explicit limitation | No data in Mediterranean and Black Seas |
| Separate source land/ice mask | None supplied; source availability cannot independently distinguish land, ice and other missingness |

The fixed ERA5 ocean classification supplies the represented model coastline;
source missing cells remain missing. There is no invented ocean mask from zeros.
Finite MDT spans −1.4733…1.8218 m. Raw u spans −1.4261…1.3436 m/s and v
−2.0287…1.7234 m/s; extrema do not necessarily occur together or within the
active model. Formal MDT error has area-weighted p1/median/p99 of
0.0006/0.0025/0.014 m, maximum 0.263 m. Small formal height errors do not bound
derivative or exchange error, and spatial covariance is absent.

**Do not silently reinterpret err_u/err_v as m/s.** Their metadata discrepancy
remains unresolved. They are retained in the raw source and inspection record,
not used for confidence intervals, thresholding, clipping or source selection.
Formal mapping errors also omit uncertainty in H, depth representativeness,
wind epoch, discretisation and boundaries.

Official [AVISO product documentation](https://www.aviso.altimetry.fr/en/data/products/auxiliary-products/mdt/mdt-global-cnes-cls.html)
and [method/reference-period description](https://www.aviso.altimetry.fr/en/data/products/auxiliary-products/mdt/mdt-global-cnes-cls/description.html)
identify the 1993–2012 mean and combined height/current estimation. The
[published data paper](https://essd.copernicus.org/articles/18/2285/2026/index.html)
provides validation context, including Arctic improvements and short-scale noise
limitations. These published findings are not new local observational validation.
The separate [hybrid product](https://www.aviso.altimetry.fr/en/data/products/auxiliary-products/mdt/mdt-global-hybrid-cnes-cls-cmems.html)
adds CMEMS Mediterranean/Black Sea solutions; **this supplied file is not that
hybrid**. No regional or replacement product was acquired.

## 2. Two derivation routes, one physical preparation policy

The primary candidate uses documented supplied u/v. The independent comparison
reconstructs geostrophy from decoded MDT using the existing spherical kernel:

\[
u_g=-\frac{g}{Rf}\partial_\phi\eta,\qquad
v_g=\frac{g}{Rf\cos\phi}\partial_\lambda\eta,
\qquad f=2\Omega\sin\phi.
\]

Retained constants are g=9.81 m/s², R=6,371,000 m and
Ω=7.2921×10⁻⁵ s⁻¹. Longitude differentiates periodically; missing centres and
required derivative neighbours invalidate results. Existing ±3° geostrophic
exclusion remains, inside the already excluded model tropics. No coastal
one-sided extrapolation, land crossing, inpainting or undocumented smoothing is
introduced. The source ellipsoid is recorded; reconstruction intentionally
uses the original model spherical metrics for comparability.

Strict periodic bilinear remapping uses every finite positive-weight corner.
The 0.125° source centres are offset 0.0625° from the 0.25° target centres;
ordinary target centres average four surrounding source values. Missing corners
are not renormalized, and latitude is not extrapolated. Target land is masked.
This is point sampling/interpolation of earth-relative velocity components,
**not a conservative area remap of velocity**. It locally averages fine-scale
gradients and downsamples by two without an additional anti-alias filter; finer
features may be attenuated or aliased. No resolution-convergence claim follows.

Both routes then use unchanged native H and mean Ekman transport:

\[
\mathbf M_g=H\mathbf v_g,\qquad
\mathbf M_{total}=H\mathbf v_g+\overline{\mathbf V}_{Ek}.
\]

M has units m²/s. Only geostrophy changes. The original 1979–2025 equal-month
mean wind transport, its 10–85° latitude support, H and active masks are reused.
The old MDT's declared 1992–2002 mean and new 1993–2012 mean are both noncoeval
with the 1979–2025 wind mean; this is an explicit fixed-background assumption.

The original native shared-face construction averages neighbouring H u/H v,
uses original wet-face lengths, sets represented land faces to known zero and
leaves unknown ocean faces NaN. Existing coarse preparation sums actual native
outer-face transports and active-child A and AH; it does not differentiate
coarsened/interpolated subduction. Original complete-child and exterior-ring
rules are reproduced. Computational coverage uses existing model area with
R=6,371,229 m; transport lengths use R=6,371,000 m, as before. All comparisons
use computational geometry, never Cesium display tiles.

The reference coarse areas, H, active/core masks and actual face transports
match the original cache **exactly**. V01 E2 eligibility masks also match exactly.
The one historical difference between stored native total-subduction support
and actual complete total faces remains as explained in [V01](v01_transport_verification.md):
actual face support need not require a separate Ekman-pumping stencil.

### Supplied versus reconstructed velocity

| Common finite population | Vector RMS difference, m/s | Centred vector correlation | Mean direction difference |
|---|---:|---:|---:|
| Source extratropics | 0.01572 | 0.9861 | 7.68° |
| Native active North | 0.01777 | 0.9841 | 8.92° |
| Native active South | 0.01015 | 0.9935 | 5.59° |

Direction excludes exact zero-speed vectors and is sensitive to weak currents.
Correlation subtracts each area-weighted vector mean, then normalizes the
weighted vector covariance by both vector variances. These estimators and common
support are explicit; no correlation is inferred from unrelated masks.

Supplied velocities are preferable as the **primary candidate**, given their
documented direct geostrophic definition, multivariate estimation and somewhat
larger support. They are not expected to equal a simple finite difference of
gridded MDT. Reconstruction remains a useful sensitivity: existing-policy global
coverage is 85.659%, compared with 86.336% supplied, and total coarse upward
exchange is 687.99 rather than 844.97 Sv. Choosing reconstruction solely to
reduce exchange would be an unjustified tuning decision.

## 3. Coverage: source gains versus support-policy gains

Every percentage below divides by the **same original active area**:
228.207065 million km² globally. No cell is activated.

| Configuration | Source / policy | North % | South % | Global % | Covered million km² | Covered volume, 10¹⁶ m³ |
|---|---|---:|---:|---:|---:|---:|
| Reference | Maximenko / existing | 60.320 | 79.778 | 72.217 | 164.804 | 2.30154 |
| E1 | CNES supplied / existing | 75.814 | 93.024 | 86.336 | 197.025 | 2.64068 |
| E2 | Maximenko / V01 relaxed | 66.685 | 84.032 | 77.291 | 176.383 | 2.42307 |
| E3 | CNES supplied / V01 relaxed | 86.099 | 96.781 | 92.630 | 211.389 | 2.76191 |

Source replacement alone, E1−Reference, gains **14.119 percentage points /
32.221 million km² net**. CNES existing support gains 32.436 million km² but
loses **0.215 million km²** formerly supported by Maximenko, principally enclosed-
sea/coastal support; the comparison is not monotone. With relaxed support,
new-source gains are 35.005 million km² net, including 0.537 million km² losses.

E3−E1 potentially recovers a further **6.294 percentage points / 14.364 million
km²** using existing CNES information. E2−Reference is V01's original 5.074
points / 11.580 million km². Relaxed eligibility requires **all active native
children to have complete native faces AND every coarse outer face known**.
No outer-face-only or partially supported cells are accepted as eligible.

| Native sequential stage | Old North % | CNES North % | Old South % | CNES South % |
|---|---:|---:|---:|---:|
| Active temperature domain | 100 | 100 | 100 | 100 |
| Geostrophic vector | 71.994 | 94.317 | 86.833 | 99.415 |
| Total vector, including original Ekman support | 71.994 | 93.474 | 86.833 | 99.415 |
| Complete native shared faces | 68.693 | 89.369 | 85.122 | 98.016 |
| Native exterior-ring core | 66.128 | 85.241 | 83.623 | 96.559 |

The coarse existing and relaxed branches follow these stages, with exact counts,
physical area, defined volume and established regional breakdowns in `coverage.csv`.
Coarse branch rows are not falsely presented as a single sequential waterfall.
Supplementary `regional_coverage.csv` includes explicit original denominators,
including regions with zero eligible cells.

| Diagnostic geographical box | Reference % | E1 % | E2 % | E3 % |
|---|---:|---:|---:|---:|
| Gulf Stream | 88.337 | 93.733 | 91.932 | 97.187 |
| Labrador–Greenland | 67.944 | 84.686 | 75.977 | 92.604 |
| Kuroshio | 78.107 | 85.988 | 83.194 | 93.582 |
| Brazil–Malvinas | 81.255 | 91.581 | 86.755 | 96.316 |
| ACC | 82.105 | 97.722 | 87.135 | 99.029 |
| Nordic Seas | 51.229 | 77.904 | 64.063 | 88.821 |
| Arctic edge, 75–90°N | 2.030 | 62.301 | 4.488 | 76.956 |
| Antarctic edge, 65–90°S | 0.330 | 79.094 | 1.735 | 90.487 |
| Mediterranean bounding box | 5.463 | 1.320 | 18.443 | 2.807 |
| Black Sea bounding box | 0.972 | 0 | 13.148 | 0 |

These boxes supplement the unchanged established ocean regions; exact bounds
are recorded in code. Mediterranean bounding-box percentages include small
Atlantic-edge portions and are **not** evidence of restored Mediterranean MDT.

The old broad southern source-limit gap (largest native source-vector component
14.495 million km²) largely disappears. The northern old 20.755 million km²
source-gap network contracts greatly; Nordic and Arctic support improves, but
the original Ekman 85° limit still prevents full polar transport. Remaining
CNES source-vector components include the Mediterranean **2.490 million km²**,
Black Sea **0.449 million km²**, and a northern 88–90° component **0.175 million
km²**. Largest southern source-vector patches are approximately 0.016 million
km² each near southern Chile and the Antarctic coast. Source-vector patches
are separated from the larger connected coarse fringe/support networks.

Patch connectivity is four-neighbour and periodic in longitude, with no latitude
wrap. Narrow coastal connections can merge broad networks; geographic extents
are not filled rectangles or independent ocean basins. Initial coarse patch
cause labels are broad support attribution; the supplementary native source-
vector patch table isolates actual source-vector missingness explicitly.

## 4. Currents, gradients and face transports

Common finite native support shows the following changes, not accuracy estimates:

| Metric | North | South |
|---|---:|---:|
| Vector RMS old/new difference, m/s | 0.04816 | 0.04095 |
| u RMS difference, m/s | 0.03536 | 0.03071 |
| v RMS difference, m/s | 0.03270 | 0.02710 |
| Centred vector correlation | 0.8795 | 0.8951 |
| Mean direction difference | 29.68° | 24.39° |
| Direction disagreement >90°, common area % | 7.35 | 5.53 |
| Old / new speed RMS, m/s | 0.06637 / 0.09530 | 0.07287 / 0.09418 |
| Old / new maximum common-support speed, m/s | 0.75688 / 1.58629 | 0.74642 / 1.36797 |

Regional vector RMS differences are 0.1000 m/s Gulf Stream, 0.06596 Kuroshio,
0.07433 Brazil–Malvinas, 0.04955 ACC, 0.04624 Labrador–Greenland and 0.04350
Nordic Seas. The independent reconstruction corroborates broad current structures
but does not provide independent observational truth. Northern/southern common-
support u-gradient RMS increases from 4.48e-7/4.21e-7 to 1.095e-6/8.97e-7 s⁻¹;
v-gradient RMS similarly increases. More resolved structure can also amplify
noise, coastal-mask mismatch and transport divergence.

`current_comparisons.json` contains common-support vector, depth-integrated H v
and individual east/south shared-face comparisons at native/coarse resolution.
Face RMS is explicitly unweighted over common finite faces, including known-zero
land faces; it is not an area-weighted cell statistic. Gradient comparisons use
strict ocean stencils, common finite support and physical units in the supplement.

## 5. Paired exchange and suspicious extremes

Every configuration recalculates exchange from its **actual** total faces:

\[
D_i=\sum_fF_{if},\quad B_{up}=\max(D,0),\quad B_{down}=\max(-D,0),
\quad S_u=-D/A,\quad\lambda_{obd}=B_{up}/(AH).
\]

D and B are m³/s, S_u is downward-positive m/s, λ is s⁻¹, and equivalent
γ_obd=ρc_pHλ is W/(m² K), with ρc_p=4,089,750 J/(m³ K). Zero λ is physical zero
exchange; its timescale is undefined/infinite, represented as NaN with that
meaning, never a missing current inferred to be zero. Saved units/sign metadata
and masks distinguish these cases.

| Coarse eligible domain | Upward Sv | Downward Sv | Upward area % | Minimum positive τ, days | Maximum γ_obd, W/(m² K) |
|---|---:|---:|---:|---:|---:|
| Reference | 528.53 | 580.95 | 40.606 | 9.464 | 1187.33 |
| E1 | 844.97 | 854.39 | 44.168 | 3.050 | 3092.78 |
| E2 | 583.33 | 632.06 | 40.902 | 5.888 | 3145.78 |
| E3 | 926.44 | 951.68 | 44.447 | 1.007 | 3092.78 |

Different-domain totals combine source and support changes. Common native-face
support comparisons isolate stronger rates: northern upward exchange rises
197.79→381.59 Sv and S_u RMS 645→1176 m/year; southern upward exchange rises
515.24→656.20 Sv and S_u RMS 518→727 m/year. Newly supported native faces add
144.26/141.68 Sv upward in North/South, with their own separate statistics.

Native gross and net coarse exchange are different. Within **the same E1
footprints**, native upward/downward sums are 1157.25/1166.67 Sv, compared with
coarse 844.97/854.39 Sv. Internal opposing exchanges cancel under coarsening.
Independently summing native-child divergence reproduces coarse divergence to
2.80e-9 m³/s maximum absolute cell difference. B_up−B_down=D holds exactly; the
largest coarse domain/open volume residual is 1.87e-8 m³/s on flows of order
10⁸–10⁹ m³/s. This is numerical continuity, not validation of actual ventilation.

**Extreme diagnostics are retained without clipping:**

- Supplied native minimum obduction τ is **0.78545 days at 78°N, 90.5°W**,
  H=38.30 m, u=−0.0516, v=−0.7010 m/s. D=90,687 m³/s; Ekman contributes only
  195 m³/s. The constant-local-H velocity-divergence term is 91,272 m³/s and
  the discrete H-variation remainder −780 m³/s. Thus the extreme is dominated
  by resolved velocity/face divergence near land and missing support, rather
  than simply a steep H gradient. Nearest land/unknown-vector centres are
  27.8/30.1 km away. The strict H-gradient stencil is unavailable there.
- E3 includes a nearby Canadian Arctic coarse τ=1.007 days at 78.125°N,
  90.375°W, on an artificial open boundary. Existing support excludes this
  particular coarse extreme. Relaxed eligibility is not a physical approval.
- E1's strongest northern coarse obduction lies in the Gulf Stream near
  36.125°N, 73.875°W; the reconstructed route also gives strong rates nearby.
  It is not solely a supplied-current artefact.
- Largest supplied native downward S_u is **0.003289 m/s ≈103,804 m/year**
  at 76.25°S, 52.5°W. H=282.82 m; near-coastal face/velocity divergence
  dominates, while the H-variation remainder is small. The reconstructed
  route also has a similar large southern downward extreme. Resolved land
  barriers, coastal velocity representativeness and remapping need physical
  review; smooth appearance or shared-face cancellation does not validate it.

E1 coarse area with τ<7/30 days is 0.02095%/0.82296%; E3 is
0.03641%/1.04471%. No coarse candidate has τ<1 day, but native supplied fields
do. Zero λ fractions, positive/negative area, percentiles, medians, tails and
regional rates are retained in `physical_diagnostics.json`. Mean τ is dominated
by tiny positive λ and is not a useful typical replacement time.

The original native extreme near 77.25°N, 3.75°W was largely H-gradient-driven;
the new extrema need not have that same cause. The saved face decomposition
separates Ekman, local-H velocity divergence and H-variation contributions.
It is a discrete identity, not an independently observed upwelling estimate.

## 6. Artificial boundaries and geometric proximity

| Configuration | Nonzero open faces | Resolved wet length, km | Inflow Sv | Outflow Sv | Net outward Sv | Absolute Sv |
|---|---:|---:|---:|---:|---:|---:|
| Reference | 4900 | 214470 | 446.30 | 393.89 | −52.41 | 840.19 |
| E1 | 7696 | 288670 | 513.44 | 504.02 | −9.42 | 1017.46 |
| E2 | 5164 | 226188 | 494.75 | 446.03 | −48.73 | 940.78 |
| E3 | 9077 | 331407 | 496.29 | 471.05 | −25.24 | 967.33 |

Known open faces are distinguished from true coastlines and unknown faces.
Resolved wet lengths sum supported native apertures; full geometric lengths are
also stored and can be larger. All statistics for E2/E3 concern offline topology,
not new runtime boundaries or prescribed inflows. Remaining active area missing
at least one required coarse outer face decreases from **22.702% to 7.290%**
with CNES. This includes inherited domain/Ekman/support constraints, not merely
raw MDT gaps; unknown values are never replaced with zero.

E1 opens all have outside neighbours with complete known faces, as in V01:
the exterior-ring buffer puts boundaries ahead of true source gaps. E3 boundaries
lie closer to support loss: 2983 face outside-neighbours lack complete vector
children; all 9077 lack complete native faces, and only 139 have known coarse
outer faces. Neither topology resolves missing downstream transport automatically.

Counts near |latitude|<21° are 825/903/950/1054 for Reference/E1/E2/E3; this is
an explicit geographic band, not an exclusive source-cause classification.
Gulf Stream box opens decrease **90→79**, ACC **1335→497**, Nordic Seas
**411→387**, but Kuroshio increases **184→224**, Labrador–Greenland **315→382**,
and Arctic-edge opens **117→1501**. Newly resolved coastal geometry/support
fragments add many boundaries. More coverage does not imply fewer edges.

Boundary-adjacent coarse upward/downward exchange rises from 27.83/32.16 Sv
to 49.57/49.37 Sv in E1, and 59.27/67.26 Sv in E3. These are local exchange
totals, not measured temperature or heat transfers; V01-E runs no tracer.

Nearest-boundary distances use spherical unit-vector KD trees, periodic longitude,
R=6371 km, and supported cell centres to nonzero artificial face **midpoints**.
Real coastline faces are excluded. It is a geometrical approximation to resolved
face location, not distance along water paths or proof of dynamical influence.

| Fraction of each eligible domain within distance | Reference % | E1 % | E2 % | E3 % |
|---|---:|---:|---:|---:|
| 50 km | 5.528 | 5.832 | 5.501 | 6.286 |
| 100 km | 11.012 | 11.402 | 10.946 | 11.858 |
| 250 km | 23.011 | 23.123 | 22.675 | 23.635 |
| 500 km | 43.585 | 42.068 | 42.478 | 42.025 |

## 7. Recommendation and approval boundaries

CNES-CLS22 substantially improves usable support and removes broad old source-
limit gaps. It supports stronger recognizable current systems, but it does
**not** meet an unqualified requirement to reduce artificial boundaries or avoid
questionable exchange extremes. Budget closure alone cannot approve replacement.

For the next user-approved transport stage:

1. Use supplied geostrophic u/v as the primary candidate, retaining MDT-derived
   velocities as a sensitivity. Resolve error-field units with documentation or
   the provider before quantitative uncertainty propagation.
2. Examine Canadian Arctic channels, Antarctic coastal faces and Gulf Stream
   exchange with the unchanged wet masks and fixed H. Decide how surface
   geostrophic flow represents depth-integrated fixed-layer transport. Do not
   suppress extremes merely because they are large.
3. Decide complete-known-face hybrid support and artificial-reservoir/prognostic-
   fringe coupling together, with explicit horizontal and vertical budgets.
   Outgoing core water cannot simply be deposited into a fringe cell unless its
   full volume/heat transport and subsequent exchange are consistently defined.
4. If Mediterranean/Black Sea support is required, assess an explicitly approved
   regional/hybrid MDT with its own provenance and joining policy. The present
   file cannot supply those missing seas. Do not fill them by interpolation.

Approval is required before replacing the authoritative source, activating E3,
changing masks/coastal or artificial boundary policies, introducing a regional
join or actual gap fill, regrouping production operators, or changing the vertical
reservoir. No global divergence-free adjustment, recalibration or SST skill
optimization is justified by this assessment. V02/V01-F are not started.

## 8. Products, reproducibility and verification

- Candidate fields: `data/processed/cnes_cls22_candidate/`, independent float64
  source reconstruction, native/coarse velocities/transports/support, actual
  face fluxes, paired coefficients and open-face coordinates.
- Assessment: `runs/scientific_analysis/v01e_modern_circulation/`, configuration,
  source inspection, exact original preservation inventory, common-support
  statistics, regional tables, connected patches, extremes and integrity records.
- Six figure families under `figures/`: source/support waterfall; recovered/lost/
  unsupported categories; current comparison and regional vectors; vertical
  exchange/timescales; boundaries/distances and regional detail; regional summary.
  Shared scales are used; stated percentile display limits retain out-of-range
  indicators and never clip saved scientific fields. No SST skill/viewer figures.

The [configuration](../configs/v01e_modern_circulation.toml) and
[thin driver](../experiments/assess_v01e_modern_circulation.py) reuse original
preparation kernels and V01 diagnostics. Fresh-output commands are `prepare`,
`assess`, `figures`, `completion`; completed output verification is read-only:

```sh
OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 .venv/bin/python experiments/assess_v01e_modern_circulation.py verify
```

Stage outputs refuse overwrites. A diagnosed partial assessment may reuse saved
fields only after exact array comparison, completing missing files without
rewriting candidates. Initial NaN-metadata serialization and nonuniform coarse
polar-row gradient failures are retained in separate logs/partial metadata.
The latter diagnostic was restricted to uniform nonpolar rows; polar geometry
was not changed.

Two diagnostic metadata corrections are explicitly retained in
`diagnostic_completion/units_corrections.json`: initial source-only weight sums
were labelled m² although they were unscaled cosine weights; apply the recorded
exact spherical area factor. Normalized means/RMS/correlations and **all target
native/coarse physical areas and coverage values are unaffected**. Initial
depth-integrated vector-statistic keys inherited m/s suffixes; their actual units
are m²/s, already stated by their quantity identifier. Original execution records
are not rewritten. Code is corrected for fresh assessments, with the exact
successful-assessment runner retained by its original SHA-256. Execution and
final-publication fingerprints are recorded separately.

Read-only preservation verifies **4,368 inventoried original files**, including
the supplied source and all V01 evidence plus earlier baseline, Paint Drops,
S01–S05, N01–N04, original inputs/caches and provenance. No existing production
source file is edited. Independent verification checks saved native/coarse
geometry, complete relaxed support, actual face-divergence identities and open
volume balance. Controlled tests cover offset/seam remapping, missing positive
corners, analytical geostrophic signs/stencils, periodic spherical distances,
complete children, area weighting, physical units and safe partial resumption.

**376 full Python tests pass**, with one existing non-failing Starlette/httpx
deprecation; Ruff lint and formatting pass (226 Python files). Frontend checks
are not applicable because no frontend, API, Cesium assets or runtime behaviour
changed. Large scientific products remain Git ignored. No temperature integration
was required or performed.
