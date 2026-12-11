# V04-H2 — coeval altimetric reference and geostrophic variability

**11 December 2026. Completed offline using user-supplied daily DUACS. No ocean integration, circulation replacement, fitted correction or Git publication.**

## Decision

Retain the existing mean circulation, annual24 and the single fixed late-winter layer. The coeval surface anchor differs appreciably locally, but does not overturn H’s first-order surface-through-H conclusion or independently validate absolute layer currents. **Close mean-circulation representativeness for now.**

Calendar-anomaly velocity is substantial and spatially supported in the retained regional domain. Recommend one bounded **V04-I regional offline anomalous geostrophic heat-transport diagnosis**, not an integration or new production heat source. This recommendation follows velocity support/scale, not a demonstration that velocity variance explains G’s heat-budget residual. No V04-I/V05 is started.

## Dated superseding acquisition decision and preservation

The7December blocked preparation is preserved, including its original catalogue, failed authentication dry run, configuration/report snapshots and document accounting. On11December the user explicitly supplied and authorized **daily** subsets rather than the earlier monthly endpoint. That supersedes the acquisition blocker, not its historical evidence. No authentication or additional download occurred. The daily archive is3.3664GB, already acquired by the user; the earlier100–200MB monthly retrieval estimate is not a new download limit on these supplied files.

Completed unpublished G2/H remains preserved. H seal and exact predecessor document versions were checked before processing; its sealed full legacy check is reused. Both fixed-path H/G2 completion archives and the exact blocked-H2/pre-resume live-document snapshots account for authorized maintained-document changes; historical manifests are not rewritten. Globetest remains read-only. [Resumed evidence](../runs/scientific_analysis/v04h2_coeval_surface_reference/resumed_daily/).

## Actual source audit

Product SEALEVEL_GLO_PHY_L4_MY_008_047; actual subset:datasetId `cmems_obs-sl_glo_phy-ssh_my_allsat-l4-duacs-0.125deg_P1D_202411`; DOI10.48670/moi-00148. All five source files declare CF-1.11, CLS/CNES, altimetry measurements, creation2024-10-23; user subset dates11December2026 are retained verbatim. Source provenance says ARCO/MyOcean Data Portal. File identities—not filename assumptions—are in the immutable inventory.

| Original file under data/raw/duacs | Bytes | SHA-256 |
|---|---:|---|
| cmems_obs-sl_glo_phy-ssh_my_allsat-l4-duacs-0.125deg_P1D_1796972414894.nc | 673405986 | `d1ab81df0494029b9116be78ee211282b377a7f485c160f26c6193960d8ba4a0` |
| cmems_obs-sl_glo_phy-ssh_my_allsat-l4-duacs-0.125deg_P1D_1796972527505.nc | 673405986 | `76c74c9e8a24d20be1c54a5dd00381a51cd09d029f4f7fd8066a45aa68eada1c` |
| cmems_obs-sl_glo_phy-ssh_my_allsat-l4-duacs-0.125deg_P1D_1796972708087.nc | 673405986 | `fa377365a5ec67bb292d17d84ecf50a203511a1dfcfd94447768f3f76693635d` |
| cmems_obs-sl_glo_phy-ssh_my_allsat-l4-duacs-0.125deg_P1D_1796972790100.nc | 672791578 | `0755be7acf10e0e09f080919876552ab4aee296bb7444517750b8f7d826853ef` |
| cmems_obs-sl_glo_phy-ssh_my_allsat-l4-duacs-0.125deg_P1D_1796972922112.nc | 673405986 | `ddc9b1d311c928bf5da5e5f4156513594d40076fad2ca38198a26bba4cf054b4` |

Five consecutive intervals:2004–06,2007–09,2010–12,2013–15,2016–18. Exactly**5,479 unique Gregorian dates**, midnight labels1January2004 through31December2018 inclusive. Leap days2004/2008/2012/2016 verified; no missing or extra dates or duplicates. Thus there are no overlaps to reconcile; implementation would compare all overlapping variable arrays before retaining the first identical record. Raw originals are unchanged and re-fingerprinted at final verification.

Grid identical in every file:160 latitudes30.0625–49.9375N,320 longitudes−79.9375–−40.0625° east, ascending0.125° centres. Longitude is signed east, not0–360. No field or coordinate seam mismatch. Actual variables:

| Variable | Verified definition | Units |
|---|---|---|
| ugos | Absolute surface geostrophic eastward velocity | m/s |
| vgos | Absolute surface geostrophic northward velocity | m/s |
| adt | Absolute dynamic topography, sea surface height above geoid; adt=sla+mdt | m |

These are **absolute**, not the supplied geostrophic-anomaly variables. ADT’s operational geoid/reference is supplied through MDT; do not assume an unrecorded independent geoid realization. Raw attributes do not explicitly name MDT version; the official DT2024 QUID identifies CNES-CLS2022, with regional hybrid components outside this North Atlantic subset. Shared CNES/reference information means this is **not independent absolute validation**. The precise dataset version and all available raw global/variable/encoding metadata are retained, without silently filling metadata gaps.

[Official PUM](https://documentation.marine.copernicus.eu/PUM/CMEMS-SL-PUM-008-046-047-060-068.pdf) and [DT2024 QUID](https://documentation.marine.copernicus.eu/QUID/CMEMS-SL-QUID-008-032-068.pdf) provide definitions/MDT/effective-resolution context. DUACS optimal interpolation has location-dependent effective resolution substantially coarser than0.125° (mapped wavelengths of order100 to several hundred km), not independent0.125° velocity observations. No single exact effective-resolution number or error bound is assigned to this subset. The daily labels are daily mapped analyses, not metadata-certified daily time averages; monthly products below are arithmetic averages of those daily analyses, not a claimed exact continuous monthly integral.

Decoded fills/NaNs remain missing, never zero currents. All three variables have41,146 always-complete source cells and10,054 always-missing cells; no partly covered cell-months. No explicit coastal, sea-ice or QC/error variable is supplied: static missingness cannot be uniquely classified as land/ice/provider exclusion. No error estimate is fabricated. Existing unresolved CNES err_u/err_v units are not used as velocity uncertainty.

## Monthly preparation and common physical support

One source file opened at a time; one month’s three variables processed in bounded arrays. Calendar-month sums and finite counts (not all daily archive concatenation) produce**180 monthly samples**, January2004–December2018. Equal daily sample weight within month, actual month lengths28/29/30/31; all monthly half-open start/end bounds and per-variable valid daily counts retained. Monthly source has finite means wherever a day exists, but primary circulation requires complete-day support for all three variables. Here every nonmissing cell-month is complete. There is no incomplete-month concealment, zero fill or invented day.

The coeval mean is the equal-weight mean of180 monthly fields, matching the Argo monthly record, **not an all-days-weighted15-year mean**. Local calendar-month climatologies use15 observations each. Separate full-record-mean departures retain seasonality. Exact calendar-month alignment with retained H and byte/numerically identical selected monthly H corrections is independently verified. Argo’s monthly maps and averages of daily DUACS analyses remain different observation operators; no intermediate hydrographic states are invented.

Strict regional bilinear sampling to each original native0.25° contributing location, with every positive-weight corner finite and no latitude/longitude-edge extrapolation. For footprint k, M_s,k(t)=ΣA_j H_j u_s,j(t)/A_k, and u_s-equivalent=M_s,k/H_eff,k with H_eff=ΣA_jH_j/A_k. This retains native H before aggregation; no representative-H shortcut or surviving-contributor renormalization. Original areas, volumes and active observation footprints are unchanged. Independent effective resolution remains source-limited even on the common1° footprints.

Within the supplied rectangle,524 original O02 candidate footprints exist;404 retain all contributors, all180 months, both surface vectors and complete H shear support:77.3069% of original regional candidate area. The other cells remain outside the contrast, not zero current. Full candidate support mask retained. The corrected H geometry-support companion and its correction receipt are preserved; no stale zero-support H diagnostic is substituted. Common comparison uses original actual wet contributors, not a new production full-wet mask. Shallow bin has **only one** matched footprint: no regional shallow inference is justified.

## Four means and algebraic separation

Retained fields are CNES surface-equivalent C; DUACS coeval surface-equivalent D; CNES-anchored layer C+δ; DUACS-anchored layer D+δ, where δ is the same retained full-record mean layer-integrated relative correction divided by original H_eff. CNES epoch1993–2012 versus DUACS/Argo2004–2018 and surface≈2.5dbar qualification remain. (D+δ)−(C+δ)=D−C to5.55e−17m/s; anchor change cannot be mistaken for shear change. Ekman is not modified or mixed into geostrophic velocity/transport here.

All vector statistics use identical supported original area weights. Signed differences are DUACS−CNES; direction excludes exact zeros. Speeds are vector magnitudes; RMS/mean-speed ratios and direction tails are all retained in machine products. Transport units m²/s refer to geostrophic horizontal volume transport per unit width, not heat.

| Group | Cells | Anchor Δeast mm/s | Δnorth mm/s | Anchor vector RMS mm/s | Mean angle ° | DUACS/CNES RMS-speed ratio | RMS anchor ΔM m²/s | DUACS layer/surface RMS ratio |
|---|---:|---:|---:|---:|---:|---:|---:|---:|
| Region | 404 | -0.367 | -0.506 | 23.530 | 13.37 | 0.9817 | 3.4398 | 0.9816 |
| H_lt50 | 1 | 4.763 | -8.846 | 10.047 | 3.32 | 1.2293 | 0.4761 | 1.0269 |
| H_50_150 | 266 | -1.159 | -0.217 | 21.999 | 13.91 | 0.9825 | 2.3327 | 0.9858 |
| H_ge150 | 137 | 1.145 | -1.014 | 26.319 | 12.37 | 0.9783 | 4.9375 | 0.9642 |
| Gulf_Stream_30_40N_80_60W | 123 | 0.356 | -0.764 | 24.296 | 11.64 | 0.9899 | 2.5881 | 0.9922 |
| Extension_35_45N_60_40W | 168 | -2.048 | -1.301 | 28.026 | 9.61 | 0.9578 | 4.7316 | 0.9655 |
| current_quartile_1 | 96 | 1.487 | -0.324 | 13.114 | 30.97 | 1.2298 | 2.0402 | 0.9579 |
| current_quartile_2 | 99 | 0.502 | 0.347 | 17.673 | 12.38 | 1.1117 | 2.4347 | 0.9700 |
| current_quartile_3 | 104 | 3.958 | -0.063 | 20.774 | 7.16 | 0.9877 | 3.2975 | 0.9662 |
| current_quartile_4 | 105 | -7.430 | -1.984 | 36.003 | 3.15 | 0.9779 | 5.1284 | 0.9831 |

Common regional anchor difference23.530mm/s RMS is about3.44 times the mean-shear correction6.850mm/s; coeval surface speed RMS168.803mm/s. The correction’s transport RMS is0.94852m²/s for either anchor, versus anchor change3.43983m²/s. Layer-anchor RMS-speed ratio0.98124; surface-anchor ratio0.98166. Anchor differences are not uniformly signed, and weak-current mean direction differences are larger (quartile1≈30.97° versus quartile4≈3.15°). Strongest quartile absolute anchor difference36.00mm/s exceeds weakest13.11mm/s.

Current groups use original CNES-reference-speed area quartiles, not residuals or outcome-selected thresholds; edges0.0300242/0.0599256/0.1397208m/s. Gulf Stream box30–40N/80–60W and extension35–45N/60–40W are descriptive, overlapping, not fitted/detected fronts. The regional H/speed distributions and restriction to404 source-supported footprints prevent extrapolating these numbers to the whole ocean.

**Do not attribute23.530mm/s entirely to epoch mismatch.** These archives do not separately identify1993–2012 versus2004–2018 averages of the same product. MDT/processing, source representation, native sampling, coastal support and epoch differences may all contribute. Shared MDT also suppresses some apparent independence. The DUACS anchor is not selected to improve G residuals or temperature performance.

## Time-varying conditional circulation

The original daily sources and full monthly absolute fields are retained for subsequent work, plus compact footprint absolute surface, relative-layer and combined layer velocities. Monthly **layer-integrated** shear fields were retained by H, so conditional monthly layer velocity is genuinely U_s(t)+δU_H(t). Full monthly3D shear was not retained: it is not reconstructed from regional summaries, and these fields cannot certify arbitrary depth-resolved anomalous heat covariance.

Two separate conventions: full-record mean departures (seasonal inclusive), and primary calendar-month anomalies against local2004–2018 climatologies. Both centre surface and shear consistently, never assuming independence. Per component and local cell:

```text
Var(U_layer) = Var(U_surface) + Var(δU_H) + 2 Cov(U_surface, δU_H)
```

Local variances/covariances and all180 monthly anomaly fields are retained. Table covariance is the signed **sum of east/east and north/north covariances** (vector dot-product covariance), not a magnitude and not a complete2×2 cross-component covariance tensor. Original area averages are of local variances, distinct from variance of an area-mean regional time series.

| Convention/group | Surface RMS mm/s | Shear RMS mm/s | Conditional layer RMS mm/s | Signed dot covariance m²/s² |
|---|---:|---:|---:|---:|
| full_mean_departure: Region | 231.811 | 7.699 | 230.907 | -0.00023879232 |
| full_mean_departure: H_lt50 | 86.457 | 2.544 | 86.440 | -4.7144963e-06 |
| full_mean_departure: H_50_150 | 228.594 | 6.395 | 227.849 | -0.00019047624 |
| full_mean_departure: H_ge150 | 238.613 | 9.771 | 237.408 | -0.00033462989 |
| full_mean_departure: Gulf_Stream_30_40N_80_60W | 263.334 | 8.797 | 262.237 | -0.00032684729 |
| full_mean_departure: Extension_35_45N_60_40W | 250.559 | 8.537 | 249.566 | -0.00028482487 |
| calendar_month_anomaly: Region | 225.055 | 6.576 | 224.232 | -0.00020648506 |
| calendar_month_anomaly: H_lt50 | 82.643 | 1.719 | 82.812 | 1.2505605e-05 |
| calendar_month_anomaly: H_50_150 | 222.042 | 5.493 | 221.336 | -0.00017158942 |
| calendar_month_anomaly: H_ge150 | 231.457 | 8.307 | 230.411 | -0.00027603738 |
| calendar_month_anomaly: Gulf_Stream_30_40N_80_60W | 255.616 | 7.722 | 254.599 | -0.00028930883 |
| calendar_month_anomaly: Extension_35_45N_60_40W | 243.319 | 7.196 | 242.413 | -0.00024576428 |

Calendar-anomaly regional local-variance averages: surface RMS225.055mm/s; shear6.576mm/s; combined224.232mm/s. Signed covariance is−2.06485e−4m²/s² (east−1.04898e−4,north−1.01587e−4): neglecting it would wrongly predict an increase in combined variance. It modestly reduces variance here, not a universal negative covariance law. Deep shear-anomaly RMS8.307mm/s exceeds intermediate5.493; the single shallow site1.719 does not establish a population trend.

Seasonal surface vector variance is0.0030864019m²/s², about5.74% of seasonal-inclusive local vector variance. Annual-mean departure RMS92.226mm/s records resolved interannual low-frequency structure, not a trend/decadal-skill claim. Surface calendar-anomaly RMS is1.333 times coeval mean-current RMS and32.85 times mean-shear correction RMS on the same support. Variability is especially strong in the jet/extension and strongest reference-current quartile; nominally weak-mean sites can still have large transient eddy variability.

Area-mean local calendar-anomaly lag1 ACF east/north0.44117/0.26584 and lag12−0.05602/−0.05745. The **regional area-mean series** has much smaller RMS4.357mm/s (vector variance1.89832e−5m²/s²), due to spatial cancellation, with lag1 east/north0.80207/0.60357 and lag12 0.27018/0.12251. These are sample lag covariances normalized by full-record sum of squared deviations, not unbiased effective decorrelation time estimates. Local and regional lag1–12, seasonal/interannual metrics and group-dependent variances are retained. Do not equate spatially averaged current with typical local anomaly magnitude, or fit a stochastic velocity generator.

## Scientific interpretation and bounded V04-I proposal

The coeval anchor changes regional vectors more than H’s vertical mean-shear correction, but keeps layer/surface RMS ratios near unity overall (0.98156 regional,0.96424 deep). It does not expose a robust requirement to replace the mean circulation. Direction/weak-current tails, shared MDT,1° hydrographic smoothing, epoch ambiguity and source support prevent independent absolute validation. H’s “first-order conditional proxy, not validated layer current” conclusion remains appropriate. Close mean-representativeness work for now without promotion or a fitted attenuation.

Substantial retained monthly anomalous velocity and complete daily support justify a **subsequent bounded V04-I offline regional diagnostic**, provisionally on the matched Gulf Stream/extension support. Test depth-integrated anomalous geostrophic velocity acting on a consistently mapped mean fixed-layer temperature gradient, with spatial/temporal observation-operator controls informed by G2. Use calendar anomalies primarily and seasonal-inclusive departures separately; retain conditional shear and reference qualifications. Infer no heat importance from velocity variance alone: temperature gradients, vertical structure and signed covariance must be evaluated.

Variable-H transport divergence and its mass-balanced paired vertical exchange must be handled together, not a new isolated fitted u′·∇T source. A future footprint-scale shared-face construction must retain actual wet geometry, conservative internal/boundary ledgers and supported neighbours; it is not E3 production replacement. Available monthly H integrals support a conditional depth-integrated diagnosis, not complete3D velocity/temperature covariance. Compare missing-neighbour/support and gradient-mapping uncertainty explicitly, and do not infer missing anomalous advection from residual–current correlations. No heat source, heat tendency, ocean trajectory, parameter optimization or V04-I calculation was made here.

## Verification, resources and reproducibility

Preprocessing estimate120–600s,1.5GB peak,350MB incremental monthly/analysis output, excluding already supplied raw archive. The monthly processing phase took13.106s, peak592,986,112bytes; later analysis, rendering and preservation are outside this phase timer. Exact storage is in the completion receipt. No second daily archive was written.

Three focused controlled tests cover finite daily means/counts, strict linear-field bilinear interpolation/missing corners/regional edges and calendar anomaly/signed covariance cancellation. Full suite578 tests passes, retaining the existing Starlette/httpx warning. Independent xarray means for six selected months (including all four leap Februaries), all three variables and complete grids agree; monthly bounds/dates, exact retained H shear/calendar alignment and local variance identity pass. An initial test syntax typo is retained in failed test evidence and corrected before acceptance; no scientific tolerance was relaxed. Final Ruff lint/format and exact preservation results are retained.

Final verification checks G2/H seals/receipts, immutable blocked/pre-resume inventories, raw SHA-256/size, processed monthly fingerprint, final own seal and read-only globetest. Only exact fixed-path superseded document/config/report versions are accounted for; science/input mismatches remain failures. No reset, stash, commit, push or publication. Both maintained research documents record this dated superseding source decision, actual findings, limitations and decision rationale.

### Retained products and two inspected figure families

- [Configuration](../configs/v04h2_coeval_surface_reference.toml); [thin CLI](../experiments/assess_v04h2_surface_reference.py); [reusable calculations](../src/ssta_model/coeval_surface_reference.py).
- [Monthly source](../data/processed/duacs_surface_reference/duacs_monthly_2004_2018.nc): all absolute ugos/vgos/adt means, actual time bounds, expected/valid daily counts; source originals remain under ignored raw layout.
- [Resumed evidence](../runs/scientific_analysis/v04h2_coeval_surface_reference/resumed_daily/): raw inventory/full metadata; mean contrasts; monthly absolute/anomaly/covariance and support products; numerical/software/preservation proofs; blocked predecessors; final sources/document accounting, seal and completion receipt.
- [Figure1: mean anchor and transport](../runs/scientific_analysis/v04h2_coeval_surface_reference/resumed_daily/figures/figure_1_surface_reference.png); [Figure2: monthly variability](../runs/scientific_analysis/v04h2_coeval_surface_reference/resumed_daily/figures/figure_2_geostrophic_variability.png), PNG/PDF. Grey means outside matched support, not zero; maps clip98th-percentile colour only, statistics untrimmed. Both families visually inspected.

**V04-H2 complete; stop. V04-I and V05 not started.**
