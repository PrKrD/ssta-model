# V03-F — Radiative atmospheric forcing extension

**Radiation is partly recoverable from annual24 pressure predictors, but the
extension fails the predeclared integration gate.** Net radiative held-out
tendency skill is4.61%, yet adding it increases aggregate combined-tendency MSE
by0.0520% on the identical radiation-inclusive target. Four of five blocks and
three of four principal basins deteriorate. No dynamical integration is authorized
by the gate or performed; annual24/κ=1000 without radiation remains the candidate.

## Scope and immutable references

This opt-in investigation adds net radiative anomalies to the annual24 candidate
at κ=1000 m²/s, conditionally on held-out generalisation. V02-R remains the
original accepted reference and V03-D the zero-diffusion limiting case. No
circulation, artificial boundary, solver, tropical or feedback-adjustment
investigation is reopened. Defaults and the original annual24 turbulent/stress
coefficient products remain unchanged.

The scientific context is [V03-A](v03a_atmospheric_forcing_characterization.md),
[V03-B](v03b_expanded_seasonal_forcing.md),
[V03-B2](v03b2_expanded_annual_forcing.md),
[V03-C](v03c_temperature_variability_budget.md),
[V03-D](v03d_zero_diffusion.md),
[V03-E](v03e_transport_boundary_diagnosis.md),
[O02](o02_statistical_evaluation.md), [notation](notation.md) and
[M01](m01_storage_cleanup_completion.md). V03-B's seasonal24 rejection is
preserved; this study fits only year-round radiation slopes.

## Original source and conventions

The original globetest investigation is read-only under
`backend/diagnostics/mslp_radiation/`. Its metadata/report and preprocessing code
identify `backend/data/2378ba0bac1d7c7c0b8ba0d0eb0a1b0b.nc`, 1,682,755,004 bytes.
Actual file metadata confirms 574 consecutive months, **January1979–October2026**,
721×1440 native 0.25° coordinates and monthly timestamps at06:00. Calendar-month
alignment is exact with the retained annual24 PC histories; no monthly-rate
value is converted using the timestamp hour.

- Net surface shortwave: `avg_snswrf`, GRIB235037.
- Net surface longwave: `avg_snlwrf`, GRIB235038.
- Both are downward-positive monthly `moda` mean rates, **W/m²**, `avgad`,
  not accumulations, downward-only radiation or top-of-atmosphere flux.
- The original rate validator verifies identity and units; conversion factor1.
  No month-length or86400 accumulation conversion is applied to these rates.
- Recent source months retain provisional ERA5T labels; no homogenisation or
  replacement acquisition is performed.

The old radiation investigation used12-PC full-record in-sample fits, including
intercepts and its own686,392-cell global common ocean mask. Those products are
preserved, not regenerated or silently reused as annual24 coefficients. V03-F
uses the **original V02-R native model-active support**, requires all retained
samples finite, and does not adopt a new radiation-specific or ice-free mask.
The different geographical/normalisation scopes preclude directly equating the
old headline sample-SD results with the present population statistics.

Full-record radiation targets subtract their own574-month calendar-month means.
For each held-out block, every target climatology uses only training months.
Net radiation is fitted independently on exactly the component support/design,
and checked against the sum of shortwave and longwave slopes.

## Reconstruction and conservative gate

Use the accepted24-mode MSLP bases, signs, eigenvalues and dimensionless
sample-SD-standardised PC histories unchanged. Reuse the retained
`verified_offline/north_fold_predictors.nc` and
`verified_analysis/south_fold_predictors.nc` from V03-B: no new pressure EOFs,
Gram recovery or repeated cross-validation matrix is needed.

Fit slopes by the existing uncentred QR directly without an intercept,
recentering supplied PCs, seasonal switching, regularisation or amplitude tuning.
Native float64 coefficients are packed on original active indices, with
computational-grid coefficients obtained through the unchanged physical-area
aggregation. Independent computational-grid fits check aggregation commutation.
Fixed-H scaling is86400/(rho cp H) K/day per W/m²; the original shared-polar
thermal projection conserves prescribed integrated heat. Zero supplied PCs must
give exactly zero heating on active cells. The existing supplied-PC contraction
supports future synthetic vectors without independent radiation noise.

The [configuration](../configs/v03f_radiative_forcing.toml) and saved preflight
recorded this gate **before radiation target processing**:

1. Exact compatible coverage/support and verified full-rank reconstruction.
2. Positive aggregate held-out net-radiation tendency skill versus zero anomaly.
3. Strictly lower aggregate held-out **combined-tendency MSE on the identical
   radiation-inclusive target**, compared with radiation omitted from prediction.
4. No combined-tendency MSE deterioration in any of the five held-out blocks or
   four principal basins.

This conservative rule is not a statistical significance threshold or a guarantee
of ocean skill. Greater in-sample variance alone cannot pass it. Deterioration
remains visible even if the aggregate improves.

Blocks are1979–1988,1989–1998,1999–2008,2009–2017 andJanuary2018–October2026,
with120/120/120/108/106 samples. All other months train each fold. Held-out
pressure projections retain the original training-only preprocessing. Target
monthly climatologies and intercept-free fits are training-only; held-out mean
errors remain in MSE. This is conditional reconstruction with observed
predictors, not an atmospheric forecast or an independent chronological test.

For the controlled comparison the common target is
`turbulent + shortwave + longwave + anomalous Ekman heating`.
The omitted prediction uses only the same-fold turbulent and Ekman fits; the
extended prediction adds fitted radiation. Existing production base coefficients
are never rewritten. Necessary temporary fold base fits use the retained designs
and are not saved as replacement production or fold-grid maps.

Local covariance/variance uses population1/N after temporal centering. MSE
retains training-climatology bias; skill is1−MSE/mean(target_anomaly²).
Var(reconstruction)/Var(target) is amplitude retention, not predictive R².
The target/reconstruction/residual identity retains signed covariance. Fold
aggregate MSE uses actual held-out month counts and original physical area.
All component, regional, seasonal and H-bin reductions retain identical support.

## Forcing diagnostics and physical qualification

The February1979–January1984 source comparison uses60 original monthly forcing
values, not ocean temperature endpoints. It includes turbulent, shortwave,
longwave, net radiation, Ekman and the combined tendency. Signed cross-component
covariances are calculated explicitly in W²/m⁴ and K²/day²; total variance
includes both copies of every off-diagonal covariance. Native physical-grid
statistics and quadratic quantities on aggregated observation footprints remain
distinct.

Complexity diagnostics use the unchanged O01 volume operator,22,052 O02 common
footprints and physical active-overlap area, original basin/H definitions and
saved spatial pairs. Local temporal variance, local versus regional lag1,
regional means, EOF fractions and distance-binned coherence use existing V03-A/B
estimators. No reconstructed full-record forcing cubes are retained.

Raw turbulent and radiative ERA5 anomalies are not established independent
atmosphere-only forcing. Net longwave includes SST-dependent surface emission.
The existing globetest SST-feedback report assumes a local constant linear
feedback and approximate independence of SST-leading lagged atmospheric forcing;
it explicitly does not uniquely identify independent forcing. Its ice/reliability
masks, lag sensitivity, nonlocal/persistent atmospheric effects and ERA5 SST
source transitions qualify that separate inference. None of its estimated
feedback maps, gamma values or adjusted targets is imported here. Original
**gamma16.072239642825945 W/(m² K)** and the raw turbulent proxy remain.
No complete forcing/feedback separation or radiative damping estimate is claimed.

## Resources and preservation

Preflight estimated240–900 s offline,3 GB peak memory, ≤900 MB offline retained
output, and a separate conditional1800–3600 s main/control plus bounded-check
estimate with a3.5 GB total output allowance. These were estimates, not measured
runtimes. Existing raw data, EOFs, geometry, annual24 products, trajectories and
Argo are reused by reference. Globetest remains read-only.

The existing V03-E read-only verification passed before preparation. The new
preservation inventory covers21,613 inherited records. No historical manifest,
execution fingerprint, failed attempt or scientific product is rewritten.

## Held-out result and decision

Aggregate values below weight each block by its actual sample count. Flux MSE
has W²/m⁴ units, tendency MSE K²/day². Each field's skill uses its own
training-climatology zero-anomaly reference; the final two rows share exactly
the same radiation-inclusive target and zero-reference MSE.

| Reconstructed field | Flux MSE | Flux skill | Tendency MSE | Tendency skill |
|---|---:|---:|---:|---:|
| Shortwave | 128.3181 | 5.266% | 1.103598e−5 | 4.591% |
| Longwave | 29.8584 | 24.041% | 2.802067e−6 | 14.712% |
| Net radiation | 79.6212 | 5.913% | 7.361556e−6 | 4.609% |
| Inclusive target, radiation omitted from prediction | 740.0951 | 38.936% | 5.546125e−5 | 26.861% |
| Same inclusive target, radiation included | 739.8659 | 38.955% | 5.549009e−5 | 26.823% |

Flux MSE improves by0.03097%, but **fixed-H tendency MSE worsens by0.05200%**.
These have different geographical emphasis because of H scaling. No gate
threshold was changed to accept the flux-unit improvement. V03-B's earlier
28.68% annual24 combined skill used a different, radiation-free target and is
not directly comparable with these inclusive-target percentages.

| Held-out block | Extended versus omitted tendency MSE change |
|---|---:|
| 1979–1988 | +0.23045% |
| 1989–1998 | −0.22363% |
| 1999–2008 | +0.09282% |
| 2009–2017 | +0.13126% |
| 2018–October2026 | +0.02086% |

Positive values here mean deterioration. North deteriorates0.15620%, South
improves0.15689%. North Atlantic worsens0.22759%, North Pacific improves0.01645%,
South Atlantic worsens0.04563%, and Southern Indian worsens0.06733%.
Shallow H<50 m worsens0.20451%, middle H50–150 m improves0.04605%, and deep
H≥150 m worsens0.01533%. Seasonal count-weighted tendency MSE changes are
+0.14401% DJF, +0.16340% MAM, +0.64109% JJA and−0.67038% SON. Seasonal
counts are30/30/30/27/26 for DJF/SON and30/30/30/27/27 for MAM/JJA;
no equal-fold weighting or seasonal coefficient switching is substituted.

Held-out net-radiation reconstructed/residual variances are9.39272e−7 and
7.05038e−6 K²/day²; their signed covariance is**−3.05768e−7 K²/day²**.
Target variance7.37812e−6 K²/day² satisfies the full variance identity.
Its reconstructed amplitude retention12.73% is much larger than its4.61%
held-out skill: covariance and held-out mean error matter. These are weighted
within-block local variances, not variance of a concatenated differently
climatologised record. Full per-block, regional, seasonal and unit reductions
are retained in `regression_metrics.json`.

Positive individual radiation skill does not guarantee an incremental reduction
in error of the *combined* reconstructed forcing. For inclusive-target error e
before adding predicted radiation p, the MSE change is E[p²]−2E[e p]. The
cross-component error relationships cannot be replaced by a sum of separate
skills or by increased reconstruction variance. The small net deterioration is
not presented as statistical significance, but it fails the conservative rule.

**Conditional ocean outcome:** no fresh control, five-year model, bounded
half/quarter-day comparisons or new physical/temperature/quadratic budgets were
started. There is no new Argo temperature agreement result, ocean runtime or
claimed numerical acceptance. No runtime physical kernel or historical reader
needed modification. Rejected radiation coefficients remain scientific evidence,
not an automatically promoted production forcing package.

## Original 60-month forcing response

Native/computational physical-area averages of local temporal population
variances, with the unchanged fixed H:

| Component | Target W²/m⁴ | Reconstructed W²/m⁴ | Target K²/day² | Reconstructed K²/day² |
|---|---:|---:|---:|---:|
| Turbulent | 613.0522 | 250.2190 | 4.072853e−5 | 1.332864e−5 |
| Shortwave | 124.9574 | 16.9353 | 1.003035e−5 | 1.297597e−6 |
| Longwave | 37.6679 | 11.8673 | 2.966141e−6 | 7.145813e−7 |
| Net radiation | 76.3373 | 10.9756 | 6.627911e−6 | 8.545898e−7 |
| Ekman | 190.1918 | 132.8126 | 1.001692e−5 | 6.147547e−6 |
| Turbulent+Ekman | 913.5169 | 464.7030 | 5.271253e−5 | 2.134354e−5 |
| Inclusive combined | 1124.0780 | 548.3969 | 6.867074e−5 | 2.600527e−5 |

Adding reconstructed radiation raises prescribed tendency variance21.84% and
flux variance18.01%; the target increases30.27% and23.05%. This in-sample
amplitude increase cannot override the held-out failure or establish an ocean
response. Inclusive tendency retention is37.87%, compared with40.49% for the
radiation-free target/prediction. The numerator and denominator both change.

Shortwave–longwave covariance is **−43.1440 W²/m⁴** in the target and−8.91346
in reconstruction (−3.184288e−6/−5.787941e−7 K²/day²). Hence radiative variance
is smaller than the sum of its component variances. Turbulent–net-radiation
covariance is+63.35263/+31.19861 W²/m⁴ target/reconstruction, or
+4.766798e−6/+1.801275e−6 K²/day². Ekman–net-radiation covariance is
+3.759289/+5.160519 W²/m⁴, or−1.016486e−7/+1.022953e−7 K²/day². The sign
change after H scaling is retained. The saved four-component signed matrices
supply every covariance and reproduce the variance of the sum.

On the common observation footprints, reconstructed combined tendency variance
rises1.953761e−5→2.351969e−5 K²/day². Mean local lag1 changes0.07784→0.07671;
regional combined-domain lag1 is0.00398→−0.01116. The corresponding target
combined local/regional correlations are0.08118/0.28337. Regional cancellation
makes a combined-domain mean a different statistic from mean local persistence.
The global first-five EOF fraction decreases53.62%→52.74%, remaining above the
inclusive target33.95%. Extra radiation does not create new independent PC
directions beyond the supplied48-dimensional coupled historical predictor state.

| Common-footprint reconstructed tendency | Without → with radiation variance K²/day² | 400–800 km coherence | Mean local lag1 |
|---|---:|---:|---:|
| North Atlantic | 4.157924e−5 → 4.594261e−5 | 0.7586 → 0.7614 | −0.0067 → −0.0205 |
| North Pacific | 3.002530e−5 → 3.680538e−5 | 0.8040 → 0.8101 | 0.1613 → 0.1596 |
| South Atlantic | 1.228619e−5 → 1.469224e−5 | 0.7916 → 0.7998 | −0.0028 → 0.0043 |
| Southern Indian | 1.426913e−5 → 1.835505e−5 | 0.8197 → 0.8237 | 0.0965 → 0.0931 |
| H <50 m | 8.928176e−5 → 1.023335e−4 | — | 0.1452 → 0.1389 |
| H 50–150 m | 2.088151e−5 → 2.552485e−5 | — | 0.0710 → 0.0700 |
| H ≥150 m | 8.048885e−6 → 9.199856e−6 | — | 0.0890 → 0.0881 |

At these geographical pair selections, coherence increases slightly in every
principal basin. Regional first-five EOF fractions change93.66→93.18% North
Atlantic,86.65→86.44% North Pacific,89.49→89.17% South Atlantic and83.73→84.70%
Southern Indian. Thus even the in-sample complexity response is mixed. These
are prescribed-forcing diagnostics, not simulated temperature statistics or
pointwise comparisons with noncoeval Argo temperatures.

## Execution, verification and retained evidence

The original scientific pass completed both hemispheres' native/computational
coefficients, five-block held-out metrics, conditioning, signed native covariance
and reconstruction checks. A subsequent common-summary reduction stopped at
an empty Antarctic-edge/Black-Sea selection on the O02 footprint mask. The
correction retains these selections as `cells=0`, not a fabricated zero statistic.
The failed log and actual execution source snapshot remain unchanged.

A first targeted summary recovery then stopped on an incorrectly unpacked
heating response before target processing. Its log and source snapshot also
remain. The corrected continuation reads only the required60 source months,
reuses saved full-record slopes and existing turbulent/stress climatologies,
and computes only the missing radiation climatology/footprint summaries. It
fits **no additional regressions or pressure EOFs**. Every previously completed
coefficient/statistic hash is independently checked afterward. Recovered target
local variances also reproduce V03-A turbulent/Ekman values on all22,052
common footprints at rtol2e−10, atol2e−16 K²/day².

Measured timing is qualified rather than invented: the original stopped pass's
log creation-to-final-traceback interval is**382.232 s**, including interpreter
startup; its exact unfinished `perf_counter` timer and peak RSS were not saved.
Monitored resident memory was below2 GB, which is not a measured peak. The
successful summary continuation took**100.219 s**, with measured process peak
RSS**1,024,032,768 bytes**. Earlier failed-recovery wall evidence is retained
separately. Tests, initial/final preservation checks and publication are outside
these processing measurements. There is **no ocean integration runtime**.

Native radiation component-sum errors are at most6.66e−15 W/m² per PC;
independent native-to-computational OLS commutation differs by at most7.11e−15.
Refitted unchanged full-record annual24 base maps agree with existing turbulent/
Ekman coefficients within4.27e−14 W/m² per PC. Independent radiation runtime
contractions agree exactly in the selected checks. Zero PCs give exactly zero
radiative heating and shared-polar heat conservation passes. Signed covariance
identities retain both cross terms and original population normalization.

The focused suite includes training-only climatology isolation, intercept-free
component linearity, aggregation commutation, supplied-zero-PC response, signed
covariance cancellation, gate rejection for aggregate/block/basin failures, and
the actual empty-footprint edge case. The final full suite passes495 tests
with the existing Starlette/httpx deprecation warning. Ruff lint/format and
read-only preservation results are retained with explicit software evidence.
No frontend source or Cesium publication is involved.

Products under
[`runs/scientific_analysis/v03f_radiative_forcing/`](../runs/scientific_analysis/v03f_radiative_forcing/)
contain authoritative float64 native/runtime radiation slopes, compact held-out
metrics, conditional-gate decision, covariance matrices, regional forcing series,
three figure families, original failed attempts and separate execution/recovery/
publication source manifests. Before final figures/sealing the retained size was
**319,794,779 apparent bytes**; final exact storage is recorded in the publication
receipt, within the900 MB offline allowance. No full reconstructed forcing cube,
raw-data/geometry/EOF/Argo copy, rejected seasonal fit or ocean trajectory is added.

The original execution source and recovery sources are distinct. The scientific
module's later change skips empty common selections; the CLI gains explicit
summary/figure/sealing/read-only actions and tests gain the regression case.
No historical source hash is replaced by the publication source hash.
Acceptance distinguishes successful offline investigation from rejection of the
proposed combined forcing extension. All21,613 inherited preservation records,
new coefficients, external sources and source archives are verified, including
the existing V03-E/D/C/B2 chain and unchanged globetest HEAD/status/ignore hash.

```sh
# Existing completed evidence: read-only, never reprocess or refit it.
OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 PYTHONDONTWRITEBYTECODE=1 \
  .venv/bin/python experiments/run_v03f_radiation.py verify
```

The measured radiation signal is partly conditionally predictable, especially
longwave, but this year-round annual24 extension is **not supported for the
conditional ocean experiment under the recorded gate**. Retain the finding and
original annual24/κ=1000 candidate. No feedback-adjusted target, new regression
complexity, parameter tuning or alternative radiation sensitivity is attempted.
