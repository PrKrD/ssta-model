# O02 — Statistical evaluation of fixed-layer temperature variability

V02-R substantially underestimates observed fixed-layer variability on the
unchanged O01 common footprints. It retains some basin-scale spatial structure,
but concentrates variance into too few dominant modes and produces much greater
local persistence and spatial coherence. Agreement in structure is partial and
domain-dependent; these results do not establish observational validation.
This compares **non-overlapping historical samples**, not a matched-period
hindcast. Poor agreement does not fail O02's methodological acceptance.

No dynamical integration, thermodynamic conversion, forcing fit, parameter change,
new acquisition, Cesium modification, V03 experiment or cleanup was performed.
The original V02-R, O01, O01-T and preceding protected products remain unchanged.

## Inputs, geometry and calendars

The [definition](../configs/o02_statistical_evaluation.toml) reads the accepted
[V02-R](v02r_fixed_layer_baseline.md) float64 scientific states and the
[qualified O01-T](o01t_argo_potential_temperature.md) `theta_prime_candidate`,
with its original 2004–2018 climatology. Temperature anomalies use K throughout.
[Notation](notation.md) distinguishes fixed-layer Θ′ from surface SST.

The original [O01](o01_argo_fixed_layer_observations.md) sparse operator contains
physical overlap **volumes**, including native geographically varying H. It was
reconstructed from the unchanged native contributions and checked against the
saved matrix. Flattening is latitude-major/longitude-minor, north then south,
with computational shapes141×720 and offsets0 and101,520. Coordinates and the
original geometry/source hashes match V02-R. Inactive NaNs are replaced by zero
only after proving that their sparse columns carry no retained weight.
Retained row volumes are positive and match the observational physical volumes.
The constant-field maximum error is3.55e−15 K; the volume-integral relative
error across all60 endpoints is9.18e−16. Argo is never interpolated onto the
finer model grid. Subsequent statistics use **active-overlap area**, not volume.

| Domain | Footprints | Effective area, million km² |
|---|---:|---:|
| Combined common extratropics | 22,052 | 191.618811 |
| North | 7,273 | 65.027914 |
| South | 14,779 | 126.590897 |
| North Atlantic | 2,479 | 22.707758 |
| North Pacific | 3,793 | 36.820005 |
| South Atlantic | 2,923 | 26.488622 |
| Southern Indian Ocean | 4,411 | 39.565298 |

Combined support is83.967081% of the original active physical area, including
the active fringe. Hemisphere selection follows the original footprints, whose
edge centres can be±19.5°. Established basin bounds are unchanged. The legacy
machine-readable name `Global` means **combined common extratropics**, not the
whole global ocean. Fully E3-supported sensitivity requires E3 overlap area
≥active overlap area×(1−1e−12):20,203 footprints,177.808005 million km².
Partially supported footprints are retained whole in the primary comparison;
no partially E3-supported profile is presented as an E3-only observation.

The model sample is60 completed integration months **February1979–January1984**;
actual endpoint timestamps are1March1979–1February1984. The initial zero state
is excluded. Seasonal grouping uses the completed integration month, checked
against stored playback labels, rather than the endpoint's calendar month.
No state is interpolated to manufacture a monthly mean.

Argo A isFebruary2008–January2013; B isFebruary2013–January2018. Six complete
annual February-start windows2008…2013 were verified. Full context isJanuary2004–
December2018,180 months; modern context isJanuary2008–December2018,132 months.
All selected months and physical endpoints are saved explicitly. Equal monthly
samples receive equal temporal weight; no day-length weighting is imposed.

## Estimators and quantitative amplitude comparison

Primary covariance, local variance and EOFs subtract each footprint's own
window temporal mean. Population normalization is1/N. No detrending, cellwise
standardization or subtraction of each month's spatial mean occurs. The
sensitivity first removes each window's own12 calendar-month means in both
datasets, then centres. Five values per calendar month make this an aggressive
sensitivity that also removes genuine interannual variability.

| Domain | Model local variance K² | Argo A K² | Argo B K² | Model/A | Model/B | Six-window Argo range K² |
|---|---:|---:|---:|---:|---:|---:|
| Combined extratropics | 0.03196 | 0.18119 | 0.22160 | 0.176 | 0.144 | 0.18119–0.22747 |
| North | 0.05236 | 0.23282 | 0.30487 | 0.225 | 0.172 | 0.23282–0.32788 |
| South | 0.02149 | 0.15467 | 0.17883 | 0.139 | 0.120 | 0.15467–0.17883 |
| North Atlantic | 0.04075 | 0.24943 | 0.30052 | 0.163 | 0.136 | 0.23665–0.30052 |
| North Pacific | 0.06445 | 0.24407 | 0.32921 | 0.264 | 0.196 | 0.24407–0.37855 |
| South Atlantic | 0.01691 | 0.20662 | 0.26404 | 0.082 | 0.064 | 0.20662–0.26404 |
| Southern Indian | 0.02666 | 0.20108 | 0.20395 | 0.133 | 0.131 | 0.19931–0.20462 |

These are area means of **local temporal variances**, not pooled variance.
Combined model standard-deviation amplitude, sqrt(area-mean variance), is only
42.0%/38.0% of A/B. Area-mean local standard deviations are0.15818/0.37177/
0.41012 K for model/A/B. Their pooled uncentred space-time variances are
0.041567/0.205086/0.248824 K²; regional-mean temporal variances are
0.00012744/0.00102579/0.00183371 K². Monthly spatial RMS, raw regional mean series and space-time RMS and all regional
versions are saved separately. Pooled variance includes geographical differences
in local means; regional-mean variance also depends on spatial covariance.

The model is below **every** six-window local-variance estimate in all seven
domains. These windows overlap and are temporally dependent; their range is
descriptive, not a confidence interval or a significance test. Long-context Argo
local variance is0.205962 K²; modern context is0.225972 K². These differing
periods and lengths are context, not additional independent validation samples.

Combined variance-pattern correlations are0.302/0.310 against A/B, with lower
model variance on96.865%/99.131% of common area. North Atlantic pattern
correlation is0.603/0.541, while North Pacific is−0.002/0.072. South Atlantic
has the largest fractional deficit. Saved products contain local variance/std,
differences, ratios, area-weighted RMS pattern discrepancies and higher/lower
area fractions for both preprocessing treatments. Exact-zero observational
variance yields an undefined ratio; there is no regularizing floor. The smallest
positive observed variance across these domain/treatment comparisons is
0.004039 K², and no primary cell has zero observed variance. Shared ratio maps
use a logarithmic0.01…100 scale centred on1; full numerical values are retained.
Variance-map colour limits share the largest of the three p99 limits; saturation
in a figure does not censor any scientific value.

## EOF structure, mode sampling and observed-basis projections

For each of the seven domains and both treatments, form centred time×cell X
and normalized physical area fractions w. Decompose the **temporal** covariance
of X×sqrt(w), using1/N. No spatial covariance matrix is constructed.
Area-unit patterns are orthonormal under w. Saved amplitude patterns in K are
sqrt(eigenvalue) times those unit patterns: the pattern associated with a
one-population-standard-deviation PC. Unit-variance PCs and physical-K scores
are both retained. Full compact eigenspectra, fractions and cumulative fractions
are saved; only the leading five spatial patterns/PCs are retained.

Across all56 decompositions, maximum full-rank weighted reconstruction relative
error is1.77e−13 and variance closure error is2.78e−16 K². Weighted leading-mode
orthogonality passes2e−11 absolute tolerance. Maximum60-month rank is59;
calendar-month removal reduces it to48 as expected. Reconstruction checks use
the full retained temporal numerical rank, not a claim that five modes reconstruct
the full trajectory.

| Combined mode | Model eigenvalue K² / fraction % | Argo A K² / % | Argo B K² / % |
|---|---:|---:|---:|
| 1 | 0.009838 / 30.78 | 0.018887 / 10.42 | 0.028004 / 12.64 |
| 2 | 0.006302 / 19.72 | 0.015337 / 8.46 | 0.024346 / 10.99 |
| 3 | 0.003916 / 12.25 | 0.013070 / 7.21 | 0.012352 / 5.57 |
| 4 | 0.002857 / 8.94 | 0.009947 / 5.49 | 0.010794 / 4.87 |
| 5 | 0.001768 / 5.53 | 0.007887 / 4.35 | 0.009065 / 4.09 |

First-five cumulative fractions are77.22%/35.94%/38.16%. The model's greater
fractional concentration coexists with smaller absolute mode energies. Basin
first-five fractions reach94.6% in North Atlantic and96.8% in North Pacific,
versus43.6–44.8% and43.9–53.8% in Argo. Seasonal removal leaves combined
fractions80.92%/39.45%/41.48%; the concentration discrepancy survives.

Every comparison retains a weighted spatial Pearson5×5 pattern-correlation
matrix and a Hungarian one-to-one assignment maximizing summed absolute
correlation. Signs are arbitrary; figure signs are aligned using weighted
correlation for display only, with original decomposition unchanged. Mode1 is
not assumed to match mode1. Combined model modes1…5 match A modes4,3,2,5,1
with absolute correlations0.209,0.234,0.171,0.157,0.317; against B the matching
is4,3,1,2,5 with0.218,0.130,0.237,0.463,0.185.

Principal angles instead compare the un-recentred area-weighted EOF subspaces.
The mean cos² of the five principal angles (1 is identical subspace) is:

| Domain | Model–A | Model–B | A–B sampling context |
|---|---:|---:|---:|
| Combined extratropics | 0.127 | 0.120 | 0.055 |
| North | 0.249 | 0.289 | 0.126 |
| South | 0.136 | 0.170 | 0.083 |
| North Atlantic | 0.384 | 0.331 | 0.314 |
| North Pacific | 0.394 | 0.392 | 0.291 |
| South Atlantic | 0.369 | 0.259 | 0.238 |
| Southern Indian | 0.227 | 0.337 | 0.167 |

All1/3/5-dimensional angles are saved. Combined one-dimensional scores are
0.0122/0.0112/0.0003 and three-dimensional scores0.0958/0.0635/0.0464.
Argo A and B themselves have unstable leading combined structures. This cautions
against interpreting mode ordering, close-eigenvalue rotations or modest pattern
similarity as definitive physical disagreement. Conversely, some basin overlap
and frontal structures do not imply the full observed spatial variability is
reproduced. No patterns receive unverified NAO/PDO/SAM labels.

A separate modern132-month observed basis is built for each domain/treatment.
Projection uses the same area-unit directions, local temporal centring and
physical-K scores. The first five observed directions capture15.41% of model,
17.59% of A and27.13% of B combined variance; in North Atlantic they capture
57.1%/35.5%/37.6%, and North Pacific63.9%/32.3%/44.6%. Thus the model generates
some variability along observed basin directions, although amplitudes are weak.
Combined model/A projected variance ratios for observed modes1…5 are
0.484,0.152,0.164,0.084,0.185; model/B ratios0.073,0.029,0.128,0.317,0.084.
Individual projected variances, score standard deviations,1/3/5 captured fractions,
scores and persistence are saved. The observed basis includes A and B and is
**not an independent holdout**. No cross-period PC time-series correlations occur.

## Persistence, distributions and coherence

ACFs use pairwise Pearson correlation at each lag, with separate means for the
two lagged segments, finite-pair counts and at least three pairs. Constant series
or zero segment variance give undefined correlation, not zero persistence.
Positive small variance is not floored. Complete60-month series have59…48
pairs at lags1…12; initialization sensitivity has47…36. Regional means,
area-mean local ACFs, independent PCs and observed-basis scores remain distinct.
Local maps retain lags1,3,6, while compact regional/PC summaries retain1…12.
No AR(1), extrapolated e-folding time or decadal persistence claim is made.

| Regional mean lag1 r | Model | A | B |
|---|---:|---:|---:|
| Combined extratropics | 0.801 | 0.827 | 0.904 |
| North Atlantic | 0.888 | 0.741 | 0.870 |
| North Pacific | 0.860 | 0.835 | 0.884 |
| South Atlantic | 0.709 | 0.873 | 0.582 |
| Southern Indian | 0.896 | 0.876 | 0.805 |

Combined **mean local** lag1 r is0.808 versus0.576/0.596. Yet combined regional
lag6 is0.116 versus0.345/0.697: local smoothing and regional persistence give
different answers. Independent combined EOF1 lag1 r is0.917/0.971/0.976;
first observed-basis projected score lag1 is0.806/0.866/0.968. These are short,
descriptive sample statistics with substantial observational window variation.

Raw and temporally centred distributions use identical area-time weighting,
160 fixed bins over−4…4 K, explicitly reported overflow, p01/05/25/50/75/95/99,
IQR, extrema and warm/cold/absolute threshold fractions at0.5,1,2 K. Weighted
quantiles linearly interpolate the sorted cumulative physical-area weights.
Original raw means are−0.00845/−0.03532/+0.05828 K. Raw p01/p99 are
−0.614/+0.468 K for model,−1.233/+1.210 for A and−1.258/+1.465 for B.
Area-time fractions with|anomaly|>1 K are0.271%/3.655%/5.103%. No unit-variance
normalization hides amplitude differences; five-year tails are not rare-event
probability estimates.

Spatial coherence uses a reproducible stratified pair sample, seed2602, three
anchors per occupied10° latitude/longitude stratum and up to25 neighbours per
anchor/distance bin. Great-circle bins are(0,100],(100,200],(200,400],(400,800],
(800,1600],(1600,3200] km. Each unordered pair is unique; identical pairs are
used for all datasets/treatments. A five-intermediate-point great-circle screen
requires the path to remain in the same basin common mask. This is a coarse
land/common-support screen, not a guarantee of fully oceanic subgrid paths.
Weights are products of physical footprint areas. Counts are10,590 North
Atlantic,14,888 North Pacific,10,549 South Atlantic,15,589 Southern Indian.
Pairs and per-bin valid counts are retained; this is descriptive sample-weighted
coherence, not an unbiased exhaustive ocean-pair estimator or an uncertainty CI.

At400–800 km, model/A/B correlations are0.744/0.461/0.484 North Atlantic,
0.781/0.475/0.512 North Pacific,0.816/0.414/0.360 South Atlantic and
0.805/0.333/0.334 Southern Indian. Both zonal and meridional subsets show the
same excess model coherence; seasonal removal preserves it. Directions within
22.5° of zonal/meridional are reported separately, with oblique pairs retained
in the all-pair result. No spatial e-folding length is extrapolated. RG mapping
already smooths observations, and nominal1° spacing is not independent1°
resolution. Greater model coherence is therefore a useful discrepancy, not
proof that diffusion alone is responsible.

## Bounded robustness and physical context

Combined model/A and model/B variance ratios respectively are:

| Treatment/support | A | B |
|---|---:|---:|
| Primary | 0.17640 | 0.14423 |
| Own-window calendar-month removal | 0.17970 | 0.14520 |
| Exclude first12 months in all three samples | 0.17998 | 0.15107 |
| Fully E3-supported footprints | 0.17154 | 0.14000 |
| Exclude flagged Arctic footprint | 0.17640 | 0.14423 |
| Exclude both flagged frontal locations | 0.17646 | 0.14427 |

The48-month model sample isFebruary1980–January1984; corresponding observation
samples areFebruary2009–January2013 andFebruary2014–January2018. This tests
initial adjustment; it does not prove a one-year spin-up. All domain sensitivities
and regional persistence are retained. Calendar removal changes individual
structures, but combined five-mode subspace scores remain0.129/0.111 versus
A–B0.054. Conclusions about weak amplitude, excessive concentration and
coherence survive; particular leading modes and regional persistence are more
sample-dependent. Geographical robustness is not statistical significance.

Using the original O01 source-temperature comparator changes primary combined
Argo variances to0.181359/0.221811 K², compared with0.181189/0.221601 after
conversion. This is consistent with O01-T's measured0.000251578 K anomaly
correction RMS and−0.09382% full-record variance effect. Thermodynamic sensitivity
cannot explain the large model variance deficit; this is a tested sensitivity,
not a universal bound on observational error.

Static context reuses saved H, native mean total transport/H speed and the
**applied coarse paired** obduction rate. Speed is volume-aggregated only for
footprints with complete finite native vectors;549 footprints with incomplete
vector support remain unknown and are excluded from speed bins. Applied rate
is zero outside E3 as in the model, without claiming physical transport is known
there. Descriptive H bins are<50,50–150,≥150 m, speed bins<0.05,0.05–0.2,
≥0.2 m/s; rapid applied obduction means rate>1/(30 days). These reporting
thresholds do not alter physical parameters or establish process causality.

Model/A/B local variances for H≥150 m are0.02107/0.15994/0.20429 K²; for
speed≥0.2 m/s0.03435/0.62225/0.75633. Rapid applied-obduction footprints give
0.04609/0.71805/0.89227. Established frontal boxes give0.10054/0.61943/0.77694
in Gulf Stream,0.04553/0.57370/0.63911 in Kuroshio and0.01571/0.47197/0.72784
in Brazil–Malvinas. These conditional associations locate discrepancies;
correlated H, circulation, forcing, sampling and unresolved fronts prevent
isolating a mechanism.

## Observational and physical qualifications

The primary product is conditional on the documented historical RG **in-situ
ITS-90/PSS78 mean-plus-anomaly** interpretation and GSW potential temperature at
zero sea pressure. It is not unconditional provider certification or independent
validation of each mapped estimate. No salinity enters the dynamical model.

The June2007 mapped source sample at79.5°N,3.5°W,2.5 dbar is−2.831°C,
1.05856 K below its GSW freezing estimate. Primary windows beginning2008 do
not contain that sample, but the footprint is retained. O01's frontal anomalies
−8.91398 K at40.5°N,48.5°W inJuly2017 and+7.76011 K at41.5°N,61.5°W in
April2012 remain explicit flags. The bounded footprint exclusions remove those
locations from **both** model and observations; primary values are never clipped
or silently censored. Their aggregate influence is small, which does not certify
individual frontal values. Flag-excluded distributions and tails are saved.

Early sparse Argo coverage, unknown local mapping errors/profile counts,
coastal/polar representation and unresolved frontal displacement remain.
Historical1979–84 versus2008–18 sampling, exact-zero initialization,
month-end model states versus monthly mapped analyses, fixed late-winter H,
zero incoming subsurface anomaly and artificial external reservoirs also remain.
Numerical verification of V02-R, correctness of O02 estimators and independent
observational validation are different claims. O02 establishes the first two
within their documented limits; it does not claim the third.

## Ranked hypotheses for later controlled V03 experiments

1. **Missing forcing variance or spatial degrees of freedom.** Large amplitude
   deficits together with concentrated EOF spectra motivate a fixed-physics
   comparison of the current atmospheric PC reconstruction with its existing
   reconstruction residual/variance evidence. A controlled forcing-component
   experiment could distinguish forcing amplitude/rank from damping. Do not fit
   coefficients to Argo or assume this is the explanation.
2. **Effective damping and missing subsurface memory.** Deep-H and rapid applied
   exchange regions have particularly weak variance. Separate controlled surface
   damping and incoming-subsurface-memory experiments could distinguish these
   mechanisms. Local long persistence alongside weak regional low-frequency
   variance argues against diagnosing a single decay rate from these data.
3. **Spatial smoothing and unresolved frontal dynamics.** Excess400–800 km
   coherence, strong-current deficits and partial basin EOF overlap motivate
   separately controlled diffusion and time-varying-advection/process experiments,
   retaining forcing and geometry. Mean-flow limitations, unresolved mesoscale
   frontal displacement and RG smoothing remain competing explanations.
4. **Boundary reservoirs and historical sampling.** Compare preserved diagnostics
   by boundary influence and use independent temporal sampling evidence before
   attributing basin discrepancies to a process. A later controlled reservoir
   experiment could isolate boundary damping; O02 authorizes no new integration.

These are ranked testable hypotheses, not causal findings or an instruction to
begin V03.

## Products, verification and execution evidence

[Independent outputs](../runs/scientific_analysis/o02_statistical_evaluation/)
contain one compressed float64 common-grid model trajectory, compact
`statistical_maps.nc` and explicit standard-deviation ratio maps; regional,
sampling, sensitivity, context, distribution, persistence, projection and
similarity JSON;56 leading-five EOF NetCDFs and42 compact projection score
files; four reproducible pair lists; exact source/input hashes and preservation
ledgers. Argo records, V02-R trajectories and immutable geometry were referenced,
not duplicated. Rolling anomaly cubes and dense spatial covariance/distance
matrices were never saved.

Exactly six figure families are retained as PNG/PDF:
[1: support/variance](../runs/scientific_analysis/o02_statistical_evaluation/figure_1.png),
[2: sampling/sensitivities](../runs/scientific_analysis/o02_statistical_evaluation/figure_2.png),
[3: EOF patterns/spectra](../runs/scientific_analysis/o02_statistical_evaluation/figure_3.png),
[4: similarity/projections](../runs/scientific_analysis/o02_statistical_evaluation/figure_4.png),
[5: persistence/distributions](../runs/scientific_analysis/o02_statistical_evaluation/figure_5.png),
[6: coherence/context](../runs/scientific_analysis/o02_statistical_evaluation/figure_6.png).
Shared physical colour scales preserve amplitude comparisons; unshown leading
patterns remain in the scientific files.

The actual statistical analysis, including initial read-only preservation, took
**71.503 s** with single-thread BLAS/OpenMP. Products at analysis end occupied
70,364,825 apparent bytes (67.11 MiB); the finalization record reports the final
increment including inventory, logs, ratio-map/monthly-series exports and source archives.
The separate inventory took6.107 s. These are processing runtimes, not the
wall-clock duration of implementation/review or a model integration runtime.

**448 full Python tests pass**, including focused sparse aggregation, calendar,
variance, centring, EOF normalization/reconstruction/sign/matching/subspace,
projection, ACF, reproducible pairs and read-only storage tests. Ruff lint and
format checks pass. The existing third-party Starlette/httpx deprecation warning
remains. An initial inventory-test filename collision was caught during diff
review: the original test was restored byte-for-byte and O02 tests moved to a
separate file. Earlier447-test logs are retained; final448-test logs supersede
them. Scientific inputs and original execution evidence were unaffected. No frontend code changed, and no frontend build was needed for this
offline evaluation. Read-only preservation verifies the preceding product chain
and original O01-T's explicitly declared historical test-source change without
rewriting any original execution fingerprint. Final source and original
execution archives remain separate. Figure4 matrix indices0…4 correspond to EOF modes1…5. Finalization/export and inventory additions
after analysis are identified in the finalization record; they do not rewrite
scientific execution evidence or rerun the analysis.

For a **new, unused** destination, the definition's reproducible analysis command is:

```sh
OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 \
  .venv/bin/python experiments/evaluate_o02_variability.py compute
```

Existing destinations refuse overwrite. Completed-product verification is read-only:

```sh
.venv/bin/python experiments/evaluate_o02_variability.py verify
```

## Read-only storage inventory for the later cleanup task

[Inventory](../runs/scientific_analysis/o02_statistical_evaluation/storage_inventory.json)
and [subtree detail](../runs/scientific_analysis/o02_statistical_evaluation/storage_directory_detail.json)
cover exactly this repository and its explicitly authorized sibling. No other
personal directories were searched and no cleanup ran. Snapshot totals include
regular files, directory entries and symlink lengths; symlinks are not traversed.
Allocated totals use `st_blocks×512`, which cannot distinguish shared APFS extents
and may double-count them. Inventory predates the final Git publication.

| Root | Apparent GiB | Allocated GiB | Regular files |
|---|---:|---:|---:|
| ssta-model | 34.523 | 34.987 | 30,158 |
| globetest | 34.909 | 34.954 | 21,242 |

Repository largest top-level entries are runs16.750 GB, Git10.097 GB,
data9.505 GB, Python environment0.356 GB and frontend0.270 GB (decimal GB).
Raw inputs occupy7.369 GB and processed inputs2.137 GB. Protected scientific
and pinned files excluding the separately classified detailed stage states
occupy11.253 GB; `stage_states.nc` archives add4.418 GB. Disposable preview
candidates occupy3.52 MB, viewer assets19.32 MB, application cache141.07 MB,
tool/package caches5.17 MB, Node dependencies220.10 MB and builds30.70 MB.
Other/unclassified content is explicitly retained in the inventory.

Sibling backend contains36.525 GB: diagnostics28.973 GB and data7.550 GB.
The largest diagnostics subtree is existing MSLP surface-regression sensitivity,
16.637 GB; radiation4.686 GB, surface regression4.142 GB and SST feedback2.917 GB.
Its data directory is not relabelled raw or processed without provenance review.
Sibling environment455.21 MB, Node dependencies220.11 MB, builds91.20 MB and
Git4.87 MB are recorded independently.

Largest repository files include each2.216 GB original Argo NetCDF, an existing
0.981 GB raw NetCDF,0.871 GB processed southern ERA5 anomalies and a0.720 GB
Git pack temporary file. The sibling's largest supplied NetCDF is3.770 GB.
Full paths, allocated sizes and the25 largest files per root are retained.

Equal-size files≥1 MiB were first screened by first/last64 KiB hashes, then
matching candidates were verified using full SHA256. **46 byte-identical groups**
contain1.013 GB of repeated contents beyond one representative per group.
These include cross-repository atmospheric stress products and runtime assets.
This is a bounded candidate inventory, not a cleanup instruction: identical bytes
may have independent provenance or runtime dependencies. No protected file or
Git history was removed, relocated or compressed.
