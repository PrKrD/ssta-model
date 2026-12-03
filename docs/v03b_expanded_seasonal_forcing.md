# V03-B — Expanded seasonal atmospheric forcing reconstruction

**The proposed 24-PC seasonal reconstruction is not accepted for production.**
It increases in-sample turbulent tendency variance retention to42.96%, but its
held-out error is5.02% greater than12-PC annual and13.64% greater than24-PC annual.
It fails the predeclared offline gate. No production seasonal coefficient package,
matched control, dynamical integration or new Argo temperature comparison was
started. The offline investigation and its numerical methodology are complete;
scientific rejection of the proposal is retained as the result.

This supersedes the earlier seasonal12-PC turbulent-only proposal. The most
defensible next candidate is **24 PCs with year-round intercept-free slopes**,
which reduces held-out turbulent tendency MSE by7.58% relative to12 annual and
does so in every block. A subsequent controlled ocean sensitivity requires
separate authorization; none substitutes for the rejected experiment here.
Default forcing, physical parameters and numerical policies remain unchanged.

The [definition](../configs/v03b_expanded_seasonal_forcing.toml) builds on
[V02-R](v02r_fixed_layer_baseline.md), [O02](o02_statistical_evaluation.md),
[V03-A](v03a_atmospheric_forcing_characterization.md),
[notation](notation.md) and [M01 retention guidance](m01_storage_cleanup_completion.md).
Independent products and preserved partial attempts are under
[the V03-B analysis directory](../runs/scientific_analysis/v03b_expanded_seasonal_forcing/).

## Pressure and regression methods

Use the original ERA5 MSLP file, selecting January 1979–October 2026, 574 months,
from its longer record. Northern and southern pressure domains remain 20–90°N
and 90–20°S, all longitudes including land. Convert Pa to hPa; subtract each
calendar month's training climatology. Preserve native 0.25° coordinates,
sqrt(cos latitude) weighting, zero exact-pole weight, no detrending, smoothing
or cellwise normalization, and sample-SD standardized PCs (ddof=1).

The opt-in driver reuses the existing globetest EOF and surface-regression
modules' calendar/anomaly, domain, pressure-unit, latitude-weight and surface
rate-validation functions. Its temporal-Gram calculation extends the same
streamed covariance algorithm to training-only fold projections. The upstream
regression design is restricted to twelve centred predictors and an estimated
intercept, so a separate opt-in uncentred QR design supports 12/24 predictors
and directly constrained zero-intercept fits. Existing generators remain
unchanged. The reader dependency is pinned explicitly in the configuration;
the local preparation command requires `h5netcdf==1.8.2`, matching the existing
upstream environment. No package-default or physical-kernel change is required.

Fit latent, sensible, their turbulent sum, eastward stress and northward stress
jointly against the hemisphere's predictors. Heat flux remains raw ERA5 monthly
mean-rate downward-positive W/m²; stress is N/m². Fit annual coefficients and
DJF/MAM/JJA/SON coefficients using the same calendar seasons in both hemispheres.
Slopes minimize `||Y-X beta||²` directly without adding a constant or centring
seasonal predictors/targets. An intercept is never fitted and discarded.
Training monthly target climatologies are removed, never reintroduced at runtime.

All comparisons use identical original model-active native support. Native
physical-area aggregation and fixed-H scaling are unchanged. OLS is linear in
its target: fitting the aggregated target with the same design and training
climatology gives exactly the area-aggregate of the independently fitted native
slopes. This permits exact computational-grid regression diagnostics without
retaining every fold's native slopes or reconstructed fields. Component-sum
consistency is checked explicitly. Seasonal predictor singular values, numerical
rank, condition numbers and sample counts are saved for every design.

Derive anomalous Ekman-gradient heating using the unchanged native stress-to-
transport and background-gradient kernels before physical-area aggregation.
Unsupported native contributions remain omitted with the original full active-
area denominator. This linear operation commutes with constrained OLS on the
identical support; it is not an independent new Ekman regression assumption.
No variable Ekman anomaly advection, radiation or feedback adjustment is enabled.
Tendencies are K/day with original rho, cp and geographically fixed H.
Pointwise diagnostics use Q/(rho cp H); an actual runtime source additionally
requires the original shared-polar thermal reduction. O01 comparison footprints
exclude exact poles. No artificial boundary is corrected.

## Cross-validation and the conditional integration gate

Five contiguous held-out blocks cover 1979–1988, 1989–1998, 1999–2008,
2009–2017 and January2018–October2026: 120/120/120/108/106 months.
All remaining months form that fold's training sample. Each fold independently
estimates pressure and target monthly climatologies, pressure EOFs, PC scaling
and constrained slopes using training data only. Held-out pressure anomalies are
projected onto the training EOFs; held-out target anomalies retain the training
climatology, including their actual held-out mean error.

For bounded memory, the pressure Gram uses an arbitrary full-record monthly
reference followed by an explicit training-only monthly-centring matrix on both
sides. The arbitrary reference cancels algebraically. It is not learned fold
preprocessing. Tests compare against explicit training-only SVD and perturb
held-out pressure/targets to verify training-basis/climatology invariance.

Compare 12 annual, 12 seasonal, 24 annual and 24 seasonal fits on identical
folds, masks and targets. This is **out-of-sample conditional reconstruction
using observed atmospheric predictors**, not an atmospheric forecast. Training
samples include dates later than some held-out blocks; this blocked diagnostic
does not emulate real-time chronological prediction.

Variance/covariance statistics use local temporal centring and population 1/N.
MSE retains bias; skill is `1-MSE/mean(target_anomaly²)` against zero prediction.
Retained variance is Var(prediction)/Var(target), not R². Residual means and
signed reconstruction/residual covariance are retained. Aggregate errors weight
folds by their actual held-out month counts; fold/regional/seasonal results are
reported separately. No random monthly split or regularization is used.

The gate was recorded before scientific processing: all designs must be full
rank, held-out skill positive, and 24-seasonal turbulent fixed-H tendency MSE
must not exceed either 12-PC comparator. Regional/fold deterioration also needs
scientific review before proceeding. This is a conservative decision rule, not
an invented statistical significance threshold or a guarantee of ocean skill.
Full-record production coefficients and the single model/control experiment
are conditional on these results. More in-sample variance is insufficient.

## Complexity, persistence and future stochastic use

Reuse O01's sparse physical-volume operator, unchanged O01-T/O02 common support
and active-overlap area, original basin definitions and O02's saved spatial pairs.
Compare full-record and February1979–January1984 source samples; initialization
is excluded from the latter. Covariance EOFs use temporal Gram matrices and
physical area, never dense spatial covariance. Temporal statistics use original
O02 pairwise Pearson ACFs. Regional means and mean local ACFs remain distinct.
Out-of-fold histories concatenate five different fitted bases: full-record
lagged summaries include four fold joins and are descriptive, while the original
60-month comparison lies entirely within the first held-out block.

Save explicit turbulent–Ekman covariance and turbulence-only/stress-only upgrade
comparisons, rather than adding component variances. Offline forcing complexity
cannot establish resulting temperature complexity or Argo agreement.

Retain 24 pressure patterns, eigenvalues and standardized PC histories in each
hemisphere. Compact diagnostics describe the coupled 48-dimensional historical
state: marginal quantiles, bias-corrected skewness/excess kurtosis, month/season
means and covariance, lag0–24 cross-correlation and monthly periodograms.
The slope interface accepts supplied dimensionless PCs without silently
recentering their realization. Historical zero calendar/seasonal sample means
do not guarantee zero means for arbitrary future synthetic PCs. No stochastic
generator, independent-noise assumption or Gaussian fit is introduced.

## Execution and preservation

Preflight budgets 3.5 GB peak memory, 450 MB offline products and a separate
conditional 5 GB allowance for authoritative native coefficients and numerical
products. Initial runtime estimates are 5–15 minutes offline and about25 minutes
for a conditional main/control run plus bounded checks, explicitly estimates.
No raw data copies, full reconstructed forcing cubes, dense spatial covariance,
new Cesium publication or retrospective evidence deletion is authorized.

The initial preflight stopped before scientific processing on absent local
`h5netcdf` package metadata. Its log, preservation inventory and exact source
snapshot remain. After installing the upstream version, a first scientific pass
completed and verified the northern EOFs but exposed inefficient repeated regional
moment calculations. It was deliberately interrupted; its source archive, EOFs
and interruption log remain. The completed EOF basis is reused by hash; regional
reductions now compute local moments once and reuse them across masks and H
scalings. An independent direct-calculation test checks this equivalence.

## Verified atmospheric variance and predictor conditioning

| Pressure domain | 12-mode captured variance | 24-mode captured variance | Weighted EOF orthogonality maximum error |
|---|---:|---:|---:|
| North | 79.5765% | 91.1246% | 1.38e−14 |
| South | 82.5347% | 92.9432% | 2.63e−14 |

First-twelve PC absolute diagonal correlations and all twelve principal-subspace
cosines are1 to roundoff; eigenvalue relative differences are at most2.17e−15.
Signs differ for some modes and are paired consistently with their patterns.
No mode13–24 was extrapolated. Truncated weighted pressure reconstruction
residual fractions are8.8754%/7.0568%, agreeing with1−retained eigenvalue fraction.
All24 spatial modes, eigenvalues and full574-month standardized histories remain.

Every full/fold annual and seasonal design has the requested numerical rank.
Maximum condition number is **5.7761**. Fold seasonal fits have113–117 months,
versus143/144 in the full record;24 seasonal predictors consume appreciable
sample capacity. Seasonal correlation is not assumed diagonal merely because
full-record EOF PCs are orthogonal. Singular values and predictor means are
retained in [predictor conditioning](../runs/scientific_analysis/v03b_expanded_seasonal_forcing/verified_analysis/predictor_conditioning.json).

Maximum independently fitted turbulent-minus-latent-minus-sensible or combined-
minus-turbulent-minus-Ekman slope discrepancy is2.28e−13 in heat-flux slope units.
Aggregated full-record calendar-anomaly means are at most3.42e−13 in original
field units; maximum predicted turbulent seasonal sample mean is1.38e−14 W/m².
Thus this historical fit does not introduce deterministic seasonal mean heating.
The explicit supplied-PC interface preserves arbitrary realization means;
it does not promise the same cancellation for future stochastic predictors.

## In-sample improvement does not generalize

Primary decision quantity is area-mean local turbulent fixed-H tendency MSE on
the unchanged228.207065 million km² active model domain. Errors have K²/day²
units; MSE includes bias relative to **training** climatology.

| Configuration | Full-record in-sample retained variance | Fold-training skill range | Held-out MSE | Held-out skill vs zero | Held-out mean local temporal r |
|---|---:|---:|---:|---:|---:|
| 12 annual | 20.37% | 20.77–21.41% | 3.99072e−5 | 14.79% | 0.456 |
| 12 seasonal | 28.57% | 30.27–30.93% | 4.16060e−5 | 11.16% | 0.441 |
| 24 annual | 30.44% | 31.14–32.05% | 3.68802e−5 | **21.25%** | **0.526** |
| 24 seasonal | **42.96%** | **45.98–46.60%** | **4.19109e−5** | **10.51%** | 0.485 |

Full-record and fold-training rows are distinct training samples. Mean local
correlations are area/time-count weighted descriptive correlations, not a
pooled independent-sample significance test. Different fold training climates
also prevent equating their target variances with the full-record variance.

| Held-out block | 12 annual skill | 12 seasonal | 24 annual | 24 seasonal |
|---|---:|---:|---:|---:|
| 1979–1988 | 15.76% | 11.82% | 21.62% | 9.89% |
| 1989–1998 | 15.82% | 10.74% | 22.45% | 10.07% |
| 1999–2008 | 14.97% | 11.03% | 21.96% | 8.86% |
| 2009–2017 | 13.66% | 11.38% | 20.87% | 12.02% |
| 2018–October2026 | 13.72% | 10.81% | 19.44% | 11.63% |

Seasonal24 has higher error than12 annual and24 annual in **all five blocks**.
It is0.73% worse than12 seasonal in aggregate (worse in the first three blocks,
better in the last two). Seasonal12 is itself4.26% worse than12 annual. The
large training/test discrepancy, increased fitted amplitude and systematic
seasonal error penalty support overfitting/poor generalization; full rank and
moderate conditioning do not prevent this. Five dependent historical blocks
do not provide a formal confidence interval or isolate nonstationarity from
sampling error. No regularization was added to rescue the proposal.

| Held-out turbulent tendency skill | 12 annual | 12 seasonal | 24 annual | 24 seasonal |
|---|---:|---:|---:|---:|
| North | 14.38% | 12.07% | 19.92% | 10.38% |
| South | 15.49% | 9.59% | 23.57% | 10.74% |
| North Atlantic | 17.06% | 14.96% | 23.81% | 14.68% |
| North Pacific | 16.90% | 14.67% | 24.11% | 15.66% |
| South Atlantic | 19.56% | 14.92% | 25.22% | 12.72% |
| Southern Indian | 13.37% | 6.02% | 18.96% | 5.11% |
| H<50 m | 10.85% | 7.99% | 14.90% | 3.95% |
| 50≤H<150 m | 15.49% | 11.43% | 23.24% | 12.45% |
| H≥150 m | 36.18% | 33.18% | 42.02% | 33.86% |
| DJF | 19.47% | 16.69% | 27.09% | 17.39% |
| MAM | 14.40% | 9.89% | 21.41% | 9.11% |
| JJA | 8.87% | 7.20% | 12.79% | 7.58% |
| SON | 12.71% | 7.41% | 18.82% | 4.37% |

Seasonal rows use actual seasonal month counts in each fold. The deterioration
extends across the principal basins, H bins and seasons; shallow-H tendency
performance is particularly weak. These geographical associations are not
evidence for changing H or tuning against Argo.

Held-out area-mean target variance is4.42835e−5 K²/day². The12-annual versus
24-seasonal reconstructed/residual variances are9.16643e−6/3.73666e−5 versus
2.21162e−5/3.94806e−5. Their signed reconstruction/residual covariances are
−1.12473e−6 and **−8.65664e−6** K²/day². These satisfy the full variance
identity; covariance is not discarded. Greater reconstructed variance (20.70%
versus49.94% of target variance) coexists with worse error. Removing held-out
climatology/mean error or calling variance retention predictive R² would conceal
this failure. Full maps and all field/sample/domain reductions remain in
[regression metrics](../runs/scientific_analysis/v03b_expanded_seasonal_forcing/verified_analysis/regression_metrics.json).

## Heat, stress and combined forcing

Offline full-record fits evaluated on the original V02-R60-month sample and
physical support reproduce V03-A's12-annual statistics. These are **in-sample
forcing sensitivities**, not a new accepted runtime forcing package.

| Configuration | Turbulent flux retained | Turbulent tendency retained | Ekman tendency retained | Combined tendency retained |
|---|---:|---:|---:|---:|
| 12 annual | 30.34% | 22.22% | 44.71% | 28.89% |
| 12 seasonal | 38.80% | 31.92% | 51.54% | 38.14% |
| 24 annual | 40.82% | 32.73% | 61.37% | 40.49% |
| 24 seasonal | 52.66% | 46.42% | 70.23% | 53.09% |

Held-out field skill, using identical zero-anomaly references within each field:

| Configuration | Latent flux | Sensible flux | Turbulent flux | Eastward stress | Northward stress | Ekman tendency | Combined tendency |
|---|---:|---:|---:|---:|---:|---:|---:|
| 12 annual | 18.87% | 29.97% | 23.05% | 59.24% | 47.09% | 37.65% | 20.89% |
| 12 seasonal | 14.68% | 28.49% | 19.50% | 57.29% | 44.10% | 35.37% | 17.86% |
| 24 annual | **26.02%** | **34.94%** | **29.95%** | **70.33%** | **59.83%** | **52.24%** | **28.68%** |
| 24 seasonal | 15.14% | 28.11% | 20.14% | 66.08% | 53.64% | 46.14% | 19.28% |

The stress upgrade improves conditional Ekman reconstruction compared with12
annual, but its seasonal version still loses to24 annual. Combined24-seasonal
skill is below12 annual, reinforcing rather than overturning the turbulent gate.

On full physical support in the60-month sample, original turbulent/Ekman/sum
variances are4.07285e−5/1.00169e−5/5.27125e−5 K²/day². For12 annual, reconstructed
values are9.04853e−6/4.47815e−6/1.52299e−5 and their covariance is8.51612e−7.
For24 seasonal they are1.89051e−5/7.03465e−6/2.79833e−5, covariance1.02177e−6.
The sum includes **twice** covariance; mechanisms cannot be added in variance.

On the unchanged O01 comparison footprints, upgrading only turbulent forcing
raises combined in-sample variance from1.40014e−5 to2.22586e−5 K²/day²;
upgrading only stress gives1.62087e−5, and upgrading both gives2.45826e−5.
These offline substitutions hold the other reconstructed source fixed. They
separate changes in forcing statistics, not dynamical ocean process effects.

## Spatial complexity, temporal behaviour and PC characteristics

On original O01 footprints during the60 V02-R forcing months:

| Turbulent source | First-five covariance EOF fraction | Mean local lag1 r | Regional combined-domain lag1 r |
|---|---:|---:|---:|
| Original ERA5 target | 31.52% | 0.077 | 0.319 |
| 12 annual | 58.83% | 0.070 | 0.147 |
| 12 seasonal | 51.96% | 0.061 | 0.013 |
| 24 annual | 49.38% | 0.066 | 0.085 |
| 24 seasonal | 43.59% | 0.058 | −0.024 |

Extra predictors and seasonal slopes provide more spatial directions, while
remaining more concentrated than the target. They do not uniformly improve
temporal behaviour. In-sample400–800 km turbulent coherence changes from
12 annual to24 seasonal as0.792→0.761 North Atlantic,0.840→0.783 North Pacific,
0.841→0.778 South Atlantic and0.854→0.772 Southern Indian. Original values are
0.656/0.689/0.667/0.658. Thus excess coherence decreases but remains.24 annual
alone barely changes North Atlantic coherence (0.795). Better amplitude or more
spatial rank does not establish conditional reconstruction skill or a better
ocean response. Full-record and held-out spectra, regional series, ACFs and
reused-pair diagnostics are retained, with the fold-join qualification above.

All48 full-record PCs have means zero and sample variance1 to roundoff. Across
individual PCs, skewness spans−0.250…+0.368 and excess kurtosis−0.233…+1.772.
Seasonal sample variances span0.182…2.276; the largest within-PC seasonal
maximum/minimum ratio is12.50. Annual EOF orthogonality therefore does not
imply identically distributed seasonal predictors.

The strongest full-record contemporaneous cross-hemisphere correlation is
−0.207 between North mode3 and South mode24. These many descriptive comparisons
are not multiple-testing-corrected dependence claims. Mean local PC lag1 is0.090
for modes1–12 and0.046 for modes13–24 across both hemispheres, with individual
values−0.109…+0.320. Higher modes are faster on average here, but are not
established independent Gaussian white noise. Month/season covariance, all
lag0–24 cross-correlations, marginal quantiles and power spectra are saved in
[PC characteristics](../runs/scientific_analysis/v03b_expanded_seasonal_forcing/verified_analysis/pc_characteristics.json).
Monthly data cannot resolve submonthly spectra. Any eventual generator must
consider seasonal heterogeneity, temporal structure, tails and potential joint
hemisphere dependence; no generator was fitted.

## Acceptance, measured cost and preservation

The accepted offline pass took **713.960 s (11.90 min)** including its preservation
check, excluding the reused northern EOF calculation (**22.222 s**, measured in
the interrupted pass). Southern EOF work (**20.157 s**) is already included.
Peak RSS was **3,449,683,968 bytes (3.450 GB)**, within the3.5 GB estimate.
Earlier failed-preflight/interrupted-reporting wall times were not completely
instrumented and are excluded, rather than presented as zero cost or folded
into an invented total. Original logs and source archives remain available.
Before final documentation/sealing, all attempts occupied205,834,372 apparent
bytes (205.83 MB), below the450 MB offline budget. Finalization records the
later exact increment. No ocean integration time exists because the gate stopped
that stage.

**461 Python tests pass**, including training-only EOF/target isolation, explicit
SVD projection, constrained least squares, component linearity, regional-statistic
commutation and supplied-PC mean preservation. Ruff lint and formatting pass
for282 files. The existing third-party Starlette/httpx deprecation warning remains.
No frontend source changed or Cesium publication was created.

The read-only preservation chain covers V02-R, O01/O01-T, O02, V03-A, original
atmospheric products, source inputs, prior numerical evidence and protected pinned
experiments. Current upstream generator fingerprints, original execution sources,
partial attempts and final reporting sources remain distinct. No historical
source fingerprint is rewritten. The sibling retains its original HEAD and
existing ignore-file modification. Final acceptance explicitly distinguishes
**completed offline characterization** from **rejected seasonal24 production**.
Numerical ocean checks, heat-budget differences and new Argo temperature
statistics are not claimed: no candidate ocean trajectory was run.

A supplemental read-only comparison reproduces **560 original V03-A statistics**
across two samples, seven domains and all original mechanisms/units. Maximum
absolute variance discrepancies are6.83e−13 W²/m⁴ and4.07e−20 K²/day²; mean-local
correlations differ by at most4.45e−16. This independently checks the original
12-PC source/aggregation convention. Its first lookup omitted V03-A's historical
`/ all` heat-key suffix; finalization was interrupted during read-only preservation
before sealing, the lookup was corrected, and the successful comparison and
diagnostic logs were retained. No scientific mismatch or processing rerun occurred.

```sh
# Completed products: read-only verification; never reprocess an existing output.
.venv/bin/python experiments/prepare_v03b_forcing.py verify
```

The strongest measured next candidate is24 annual, retaining the raw-flux proxy
qualification and all other ocean settings. Regularized seasonal regression
could be considered separately if scientifically justified, with new held-out
assessment; none was silently introduced. No default promotion, amplitude tuning,
radiation, feedback adjustment, stochastic generation or V03-C begins here.
