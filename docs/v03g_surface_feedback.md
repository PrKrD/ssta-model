# V03-G — Surface heat-flux forcing and feedback separation

**The current predictor space contains measurable SST-related overlap, but the
year-round SST-to-fixed-layer feedback substitution is not physically established.**
The fixed-gamma adjusted reconstruction improves same-target diagnostic exchange
MSE modestly in aggregate, with northern/shallow deterioration. Paired SST and
layer anomalies remain substantially different, especially in summer. Recommend
validating a season/H-aware surface-exchange closure before an ocean experiment;
no integration or candidate promotion occurs here.

## Scope and physical question

This is one bounded offline diagnosis. Annual24/κ=1000 without radiation remains
the experimental candidate; V02-R is the original reference and V03-D a limiting
case. [V03-F's rejection](v03f_radiative_forcing.md) is unchanged. No ocean
integration, gamma calibration, radiation sensitivity, stochastic fit, subsurface
implementation, tropical extension or Cesium publication occurs.

The updated Czaja notes (25November2026, original source fingerprint retained in
[notation](notation.md); preserved text in `runs/notation_standardisation/notes.txt`)
define Θ as the fixed late-winter-H layer average, explicitly distinct from SST.
They expect closer agreement in winter and departure when summer mixed-layer
h≪H. Equation4's effective `F′−γΘ′` is a closure assumption; it does not certify
that an empirical SST-feedback coefficient equals a fixed-layer coefficient.
The narrow turbulent proxy also differs from the notes' broader atmospheric F′.

Context is [V03-A](v03a_atmospheric_forcing_characterization.md),
[V03-B](v03b_expanded_seasonal_forcing.md),
[V03-B2](v03b2_expanded_annual_forcing.md),
[V03-C](v03c_temperature_variability_budget.md),
[O01-T](o01t_argo_potential_temperature.md), [O02](o02_statistical_evaluation.md),
[provenance](model_data_and_process_provenance.md) and
[M01 retention](m01_storage_cleanup_completion.md).

## Existing feedback estimator and exact gamma provenance

The original globetest investigation is read-only under
`backend/diagnostics/sst_feedback/`. Its SST/sea-ice source is
`backend/data/4ce986d5d1797bb6bdf08ae938bda114.nc`: ERA5 `sst` parameter34 in K,
`siconc` parameter31 as a fraction, native0.25°, January1979–October2026,
574 consecutive months. Its original turbulent source is
`backend/data/3fa99ca792816ec2a9b65bf822235b4a.nc`, `avg_slhtf+avg_ishf`,
parameters235034/235033, **downward-positive W/m² monthly mean rates**.
Calendar-month climatologies use the same full574 months; no rate accumulation
conversion or sign reversal is introduced. SST timestamps are00:00, flux
monthly-rate labels06:00; alignment is by their monthly meaning, not a six-hour
physical lag. September–October2026 retain provisional ERA5T labels.

The original estimator implemented in `sst_feedback.estimates` is

`gamma_lag = -Cov[SST(t-lag), Q(t)] / Cov[SST(t-lag), SST(t)]`.

Positive lag means SST leads flux. Covariances individually centre both paired
segments and use ddof1; that factor cancels in the ratio. Lags1/2/3 all use
April1979–October2026 response months,571 pairs; no rolling, missing-date filling
or sample changes between lags. Division is withheld only when |denominator|
≤1e−14 K²; negative estimates are retained and flagged.

For `Q=F−γ SST`, the estimator equals
`γ−Cov(SST_lead,F)/Cov(SST_lead,SST)`. Interpreting it as thermal feedback
therefore requires negligible SST-leading covariance with atmospheric forcing,
approximately local linear stationary response and compatible sign/temperature
meaning. Positive estimates, lag checks and physical damping sign support a
thermal-feedback interpretation under those assumptions; they do not establish
causal separation. Persistent/nonlocal forcing, ocean dynamics, trends, product
changes and correlated errors can bias it. The original report notes the ERA5
SST HadISST2→OSTIA transition aroundSeptember2007 and performs no homogenisation.

Original support requires ocean lsm<0.5, complete SST/ice/flux records and
**sea-ice fraction≤5% in every month**. Reliability additionally requires SST
sample SD≥0.1 K, positive lagged SST covariance and correlation≥0.2 at all three
lags, and finite gamma for both turbulent/net branches. Negative, |gamma|>100
and lag-sensitive values are flagged, not clipped. Lag-sensitive means departure
from lag1 exceeds max(10,0.5|gamma1|). Reliability is numerical support, not proof
of atmospheric independence; flags can span targets/lags beyond the selected
primary turbulent value.

The supplied historical `SST damping.nc` is no longer at that legacy raw path.
The actual retained source is globetest
`backend/diagnostics/sst_feedback/feedback/estimates.nc`, **321,906,537 bytes**,
SHA256 `fd7a8e2c9d8e77d1ce0311060c317de94cea56373f2287fdf1fcf5f6fa3d9489`.
It matches the original supplied-source fingerprint **exactly**; this is verified
identity, not an alternative estimate. The audit checks every retained turbulent
case/lag numerator–denominator ratio without rerunning feedback estimation.

The preparation selects **primary, turbulent, lag1**, finite positive gamma,
source reliable=1, ERA5 ocean and cell centres at/beyond±20°. Pool both hemispheres
by exact spherical area, radius6371229m; no H or regression-support filtering.
This reproduces **16.072239642825945 W/(m² K) exactly** from303,211 cells and
176.800672 million km²,76.8634% of eligible extratropical ocean area. North/South
calibration means are15.05586/16.70783 W/(m² K). The original positive-sample
unweighted p05/median/p95 are6.39267/15.20481/25.82368; range0.0000678–56.17796.
These describe spatial variation/selection, not a confidence interval for the
uniform constant. Its17 digits preserve configuration identity, not measured
precision. The applied model domain is not this calibration mask.

Existing sensitivities are reused, not repeated: primary/detrended use571 pairs;
ENSO control/removed both use570 pairs throughSeptember2026. A single
contemporaneous HadISST Niño3.4 component is removed only during parameter
estimation, not the primary target. This differs from two-EOF ENSO removal.
Original turbulent lag1→lag2→lag3 basin means are14.45→13.51→12.95 North
Pacific,15.97→16.31→12.73 North Atlantic,15.90→15.87→15.16 Southern Ocean.
Mean absolute ENSO changes are1.03/0.66/0.78 W/(m² K) in these basins;
detrending changes are2.65/3.29/1.14. These nonzero sensitivities and the required
independence assumptions preclude treating gamma as an exact universal constant.
Spatial maps are used only as descriptive calibration context on original
reliability support, never filled or used for claimed held-out performance.

## Controlled annual24 forcing comparison

The [definition](../configs/v03g_surface_feedback.toml) fixes the existing uniform
gamma, original24-mode-per-hemisphere EOFs/signs/standardisation, native support
and year-round intercept-free QR. It changes no damping strength. Construct
`F_adjusted = Q_turbulent_prime + gamma*SST_prime`, in W/m². This is a conditional
forcing estimate under assumed linear SST feedback, not identified atmosphere-only
forcing. Full-record calendars use574 months; all five held-out target climates
and fits use training months only. Retained fold PC projections are reused; no
pressure EOFs, feedback-map estimation or seasonal fits are repeated.

Independent direct adjusted fits verify `B_adjusted=B_raw+gamma*B_SST` on identical
support/design. Native SST fits and original physical-area aggregation independently
check computational-grid fits. Raw turbulent/Ekman production coefficients remain
unchanged. Saved compact SST-projection/adjusted maps reference those original
maps; neither original raw data nor redundant native products are duplicated.

Held-out rows distinguish four definitions:

| Diagnostic | Target | Prediction |
|---|---|---|
| Direct raw reference | Q′ | P(Q′) |
| Conditional adjusted forcing | Q′+γS′ | P(Q′)+γP(S′) |
| Adjusted forcing plus observed feedback | Q′ | P(Q′)+γP(S′)−γS′ |
| Raw proxy plus same observed feedback | Q′ | P(Q′)−γS′ |

P denotes that fold's intercept-free pressure-PC fit. The first, third and fourth
rows have **identical observed raw-Q targets**, so their MSEs can be compared.
The adjusted-target skill has a different denominator/target and cannot accept or
reject the physical closure by comparison of percentages with raw-target skill.
Supplying contemporaneous held-out observed SST is **diagnostic conditioning**,
not forecasting, a prognostic model test or independent atmospheric identification.
The prescribed gamma was calibrated historically on this full record: fold
results condition on that fixed configuration, not an independently nested
validation of gamma. No full-record spatial gamma map enters held-out claims.

Variance/covariance uses population1/N and local temporal centring; MSE retains
held-out training-climatology mean error. Aggregate MSE weights actual
120/120/120/108/106 held-out months and physical area. Regions, H bins, monthly
seasons and the original O01/O02 observation footprints/pairs are unchanged.
The60-month complexity sample isFebruary1979–January1984 prescribed forcing,
not the ocean trajectory. Signed raw/γSST/Ekman cross-covariances are retained in
W²/m⁴ and K²/day²; source variances are never added without covariance.

## Paired SST versus fixed-layer methodology

Use qualified O01-T absolute potential-temperature candidate and ERA5 SST over
their actual **January2004–December2018,180-month overlap**. Convert SST K to°C
before absolute-temperature handling; both anomaly units are K. Each field's
calendar-month reference uses the same15 overlapping years, not the atmospheric
1979–2026 reference. The reanomalised layer reproduces original O01-T anomalies.
No V02-R or V03-B2 model temperature is paired with observational SST.

Use the original O01 native overlap ledger. Ordinary SST weights are overlap
areas; the operator-matched comparator uses **overlap volumes A_native H_native**
before aggregation. This differs from multiplying an area mean by effective H
and exactly matches the layer's native-H weighting under its original assumption
of horizontally uniform mapped profiles inside each1° footprint. Constant-field,
area-total and volume-total identities are checked. No Argo/SST interpolation or
missing partial-volume renormalisation is used. Any incomplete SST footprint is
excluded symmetrically from the paired diagnostic only; the O02 primary mask is
not changed. Original sources/operator are reused by reference.

Local correlations, variance ratios, SST-minus-layer variance and SST-on-layer
slopes are computed on identical centred samples. Regional means/correlations are
separate from area means of local statistics. Full maps and named regions/H bins
retain p05/median/p95 distributions. DJF/MAM/JJA/SON are calendar seasons;
**local winter is DJF north/JJA south; local summer the converse**. Lagged
relationships pair actual contiguous dates without rolling; positive lag means
SST leads layer. No summertime gap is interpreted as a one-month lag.

For descriptive `S′=b Θ′+epsilon`, fixed gamma implies a statistical coefficient
`gamma*b` on Θ′ plus unresolved exchange `gamma*epsilon`. This is **not a causal
feedback estimate, gamma calibration or a new closure**. The additional
`gamma*(S′−Θ′)` flux mismatch quantifies the discrepancy of direct SST-to-layer
substitution; residual variance quantifies variation not captured by a local
contemporaneous regression. Ratios of area-mean variances and area means of local
ratios are kept distinct. Undefined zero-variance correlations/slopes remain
missing, with finite-support counts retained.

O01-T remains conditional on the historical in-situ/PSS78 mean-plus-anomaly
interpretation and its0-dbar conversion. The flagged June2007 mapped sample at
79.5°N,3.5°W,2.5dbar is1.05856 K below its freezing estimate; it is neither
silently clipped nor explained by the tiny thermodynamic conversion. Sparse
mapping, missing uncertainties/profile counts, polar/coastal and frontal
representativeness, observational smoothing and ERA5 ice treatment remain.

## Measured forcing overlap and statistical assessment

The audit exactly reproduces the uniform gamma. The saved turbulent gamma ratios
have zero maximum discrepancy from their saved numerator/denominator definition.
Independent adjusted coefficient identities differ by at most**2.79e−14 W/m²
per PC**; native-to-computational SST fits agree within**4.90e−15 K per PC**.
Raw annual24 maps agree with retained production maps within1.78e−14 W/m² per
PC. Zero supplied PCs produce exactly zero adjustment. Independent saved-map
and original held-out reference comparisons are retained separately.

The area mean of coefficient-change L2 norms is4.0822 W/m² per PC north and
3.2467 south. These are norms across the24 dimensionless-PC slopes, not a
single-mode amplitude or a causal measure of double counting. The maps and
regional/H coefficient diagnostics quantify a nonzero projection of observed
SST into the same atmospheric predictor space.

During the original60 forcing months, native physical-area local variances are:

| Source | Raw target | Adjusted target | Raw reconstruction | Adjusted reconstruction |
|---|---:|---:|---:|---:|
| Turbulent flux, W²/m⁴ | 613.0522 | 639.0109 | 250.2190 | 315.0123 |
| Turbulent tendency, K²/day² | 4.072853e−5 | 4.393158e−5 | 1.332864e−5 | 1.750084e−5 |
| Turbulent+Ekman tendency, K²/day² | 5.271253e−5 | 5.663588e−5 | 2.134354e−5 | 2.671577e−5 |

The reconstruction's turbulent tendency variance rises**31.30%** and combined
variance**25.17%**. This measured increase was not imposed or used as acceptance.
Raw–γSST covariance is **−25.23690 W²/m⁴** in the target but **+24.42490**
in reconstruction (−2.736325e−6/+1.323963e−6 K²/day²). Adjustment variance
is76.43257/15.94350 W²/m⁴ target/reconstructed. Thus sign and amplitude differ
between the observed and projected parts; variance cannot be inferred from the
sign of the correction alone. Unchanged Ekman variance is190.19178/132.81262
W²/m⁴. Its covariance with the turbulent reconstruction increases40.83571→55.55071
W²/m⁴, or9.33676e−7→1.53369e−6 K²/day², after adjustment. Every signed cross
term is retained; the Ekman source itself is unchanged.

| Native H bin | Raw → adjusted turbulent reconstruction variance K²/day² |
|---|---:|
| H<50 m | 3.978629e−5 → 5.598224e−5 |
| H50–150 m | 1.332706e−5 → 1.716138e−5 |
| H≥150 m | 3.685677e−6 → 4.434822e−6 |

North Atlantic/Pacific reconstructed turbulent variance changes
2.034798e−5→2.538823e−5 /2.063283e−5→2.697046e−5 K²/day²; South Atlantic/
Southern Indian changes7.788041e−6→9.978834e−6 /1.081917e−5→1.343677e−5.
Regional and H patterns are descriptive, not fitted corrections to gamma/H.

On original common observation footprints, turbulent first-five EOF concentration
**increases49.38%→52.15%**, mean local lag1 increases0.0655→0.0795, while
combined-domain regional lag1 decreases0.0851→0.0454. Turbulent+Ekman first-five
concentration increases53.62%→55.14% and mean local lag1 rises0.0778→0.0910.
Its regional lag1 changes0.0040→0.1927, sensitive to cancellation in the area
mean. More amplitude does not mean more independent spatial complexity.
Turbulent400–800km coherence rises0.7952→0.7995 North Atlantic,
0.8285→0.8531 North Pacific,0.8322→0.8555 South Atlantic and0.8443→0.8673
Southern Indian. Combined-source coherence also increases in all four basins.
These are forcing diagnostics, not ocean-response or Argo-validation statistics.

### Held-out targets and identical-exchange comparison

All rows use original support and block-count/area weighting. MSE includes bias.

| Diagnostic | Flux MSE W²/m⁴ | Skill versus its target zero | Tendency MSE K²/day² | Skill versus its target zero |
|---|---:|---:|---:|---:|
| Direct raw Q regression | 483.0050 | 29.948% | 3.688024e−5 | 21.252% |
| Adjusted F target regression | 418.5533 | 40.165% | 3.614400e−5 | 28.962% |
| Adjusted forcing−γ observed SST, target Q | 418.5533 | 39.295% | 3.614400e−5 | 22.824% |
| Raw proxy−γ observed SST, target Q | 433.7335 | 37.094% | 3.733707e−5 | 20.277% |

The second row's larger skill is against a different target and is not evidence
for accepting a physical feedback formulation. Equality of second/third MSE is
algebraic: subtracting the same observedγSST from target and prediction preserves
the residual. Their zero-reference denominators differ.

Against **identical raw Q**, adjusted forcing plus observed feedback reduces
aggregate tendency MSE**2.00% versus direct regression** and**3.20% versus
raw-proxy-plus-feedback**. Flux improvements are13.34%/3.50%, respectively.
Raw proxy minus feedback improves flux MSE versus direct regression but worsens
fixed-H tendency MSE1.24%. H scaling changes the interpretation. This is
quantified statistical overlap/conditioning evidence, not proof of physical
feedback double counting in the prognostic model.

| Held-out block | Direct raw Q MSE | Adjusted estimate−γ observed SST MSE | Raw proxy−γ observed SST MSE |
|---|---:|---:|---:|
| 1979–1988 | 3.696943e−5 | 3.627638e−5 | 3.747252e−5 |
| 1989–1998 | 3.453362e−5 | 3.386070e−5 | 3.532336e−5 |
| 1999–2008 | 3.283105e−5 | 3.177951e−5 | 3.267998e−5 |
| 2009–2017 | 3.891448e−5 | 3.734104e−5 | 3.861367e−5 |
| 2018–October2026 | 4.194718e−5 | 4.230029e−5 | 4.343488e−5 |

All MSEs here are K²/day². The adjusted exchange is worse than direct regression
in the final block, though better than raw-minus-feedback in all five. Aggregate
North tendency MSE worsens5.57% versus direct regression, while South improves
15.72%. H<50m worsens15.33%; middle/deep improve11.02%/21.21%. Each of the
four named principal basins improves versus direct regression (7.91%,9.14%,
27.72%,16.20%), so basin-only reporting would conceal northern/shallow
non-basin deterioration. Full regional/seasonal/target covariance tables remain
in `forcing_metrics.json`; no result is selected to tune gamma.

## Paired temperature findings and physical uncertainty

All **22,052 common footprints**,191.618811 million km², retain complete paired
SST/layer support. Ordinary area versus native-volume-matched SST anomaly RMS
differs by only**0.006469 K**. Their full-period mean local correlations with the
layer are0.55451/0.55458 and ratios of area-mean variances1.72408/1.72340.
The much larger SST–layer discrepancy is robust to these two operators, although
mapping/reanalysis errors and the original source qualifications remain.

| Volume-matched comparison | Mean local r | SST/layer ratio of area-mean variances | Mean local SST-on-layer slope | RMS γ(S′−Θ′), W/m² |
|---|---:|---:|---:|---:|
| All months | 0.5546 | 1.7234 | 0.8655 | 8.4650 |
| Local winter | 0.6410 | 1.5016 | 0.8820 | 7.0715 |
| Local summer | 0.4616 | 2.1966 | 0.8701 | 10.3397 |
| H<50m, all | 0.6478 | 2.3314 | 1.0128 | 9.3058 |
| H50–150m, all | 0.5722 | 1.7214 | 0.8840 | 8.4310 |
| H≥150m, all | 0.4956 | 1.6443 | 0.7982 | 8.4595 |
| H≥150m, local winter | 0.5749 | 1.3537 | 0.7842 | 7.1604 |
| H≥150m, local summer | 0.4093 | 2.2205 | 0.8200 | 10.3270 |

These slopes are **area means of local slopes**, not a regression of regional
means or pooled samples. Mean local slope near1 does not establish S′=Θ′:
correlation and residual variance also matter. Full-period SST/layer local
variance averages are0.354955/0.205962 K²; variance of their difference is
0.277396 K². Winter/summer difference variance is0.193584/0.413866 K².

Winter improves correspondence but does not justify universal equality. North
winter r=0.7415 versus South0.5894; summer is0.4098/0.4882. North Atlantic/
Pacific winter correlations0.7318/0.7650 fall to0.3474/0.4651 in summer. South
Atlantic/Southern Indian winter r=0.5694/0.5371 and summer0.4385/0.4486. Local
variance ratios, slope distributions and residuals are retained for every region,
calendar season and H bin, not only these headline averages.

Full-period mean local SST–layer correlations at SST-leading lags−3…+3 months
are0.2583,0.3293,0.4379,**0.5546**,0.4921,0.3960,0.3306. The maximum is
contemporaneous. Neither the positive-lag asymmetry nor contemporaneous slope
establishes causal thermal feedback; monthly averaging, shared atmosphere/ocean
dynamics and different observational filters contribute.

If interpreted only as a statistical mapping, mean `γ*b` is13.91 W/(m² K)
(all months),14.18 winter and13.98 summer, compared with prescribed16.07.
Full-period local p05/median/p95 are5.29/13.86/22.50; summer2.05/13.30/29.16.
These wide distributions are **not calibrated replacement gamma maps or confidence
intervals**. Mean SST residual variance after its local Θ regression is0.232257
K², winter0.154462 and summer0.338631: substantial surface variation remains
outside the local layer relation. No deterministic mean coefficient can absorb
that residual without further physical assumptions.

Thermal inertiaρcpH governs how a specified flux changes the fixed layer; it does
not make SST and Θ identical or establish a surface-exchange coefficient.
Atmospheric forcing, SST-dependent exchange, layer storage and their statistical
covariability are distinct. Uniformγ in both adjusted forcing and prognostic
`−γΘ′` combines an assumed SST decomposition with an independently approximate
SST-to-layer substitution. The measured flux-mismatch RMS and mapping spread
quantify that limitation; they are not a complete uncertainty budget. There is
no justified confidence interval here for an effective fixed-layer feedback.

## Physical assessment and one recommendation

There is demonstrated **statistical overlap**: observed SST projects into the
annual24 predictor space and changes raw-flux coefficients and predicted exchange.
There is also modest aggregate same-target held-out improvement when observed
SST is supplied diagnostically. Neither result identifies atmospheric forcing
independently or proves that explicit model damping counts a known feedback twice.
Persistent atmosphere, nonlocal response, ocean dynamics, observational filtering
and correlated errors remain unresolved.

The SST-versus-fixed-layer assumption is **materially unsupported as a universal
year-round identity**, especially in summer and deep H. Winter correspondence is
better but not uniform. Same-target shallow/northern held-out deterioration also
prevents presenting adjustment as a general statistical improvement. Greater
forcing variance and adjusted-target skill do not justify promotion.

**One recommended next action:** formulate and independently validate a
season/H-aware surface-to-fixed-layer exchange closure before an ocean experiment.
Physically explicit surface exchange would depend on SST′, with a separately
justified relation to prognostic Θ′. An effective Θ-based feedback must follow
that closure, not be equated to the SST coefficient or calibrated from the
contemporaneous slopes here. This recommends a subsequent authorized formulation
study; no new model, gamma calibration or subsurface-memory scheme is implemented.

**Do not yet proceed with the year-round feedback-adjusted forcing experiment
as a physically established correction.** The raw-to-adjusted change could later
serve as an explicitly qualified sensitivity once that closure is specified;
it is not launched or promoted here. The current annual24/κ=1000/no-radiation
candidate remains unchanged.

## Execution, verification and retention

Preflight recorded5–15 minutes processing,3 GB peak memory and≤180 MB incremental
output before execution. Actual forcing/held-out processing took**259.519 s**,
paired observational analysis**29.068 s**, together**288.587 s (4.81 minutes)**.
Measured process peak RSS was**1,670,742,016 bytes** for forcing and
**1,277,100,032 bytes** for observations. Preparation, the small saved-estimator
audit, supplemental checks, tests, rendering, preservation and publication are
outside those two measured timers. There is no ocean integration runtime.

Scientific forcing and observational processing each completed once. A later
publication-only crosscheck stopped on a missing constant import before writing
coefficient-review results or figures. Its source snapshot/log are retained;
the import was corrected and only unfinished saved-product checks/figures ran.
Original scientific outputs and execution fingerprints were unchanged.

Focused tests cover constrained coefficient/climatology linearity, identical
observed targets and feedback sign, descriptive temperature-regression identities,
symmetric finite inputs and exact native-volume SST weighting distinct from area
weighting, alongside existing atmospheric-design and gamma-calibration tests.
Read-only checks reproduce original V03-B raw-target held-out statistics and saved
adjusted-map identities. Correlation/ratio finite-support counts remain explicit.

Products are under
[`runs/scientific_analysis/v03g_surface_feedback/`](../runs/scientific_analysis/v03g_surface_feedback/).
They contain compact SST/adjusted coefficient maps, signed covariance/held-out
metrics, observational relationship/lag maps, regional series, source fingerprints,
audit and separate execution/publication archives. Exactly three PNG/PDF figure
families show forcing changes, held-out exchange comparisons and seasonal/depth
SST–layer relationships. No raw SST/Argo dataset, geometry, full monthly
reconstruction cube or prior trajectory is duplicated. Products stay Git ignored.

Software logs and acceptance retain exact test/Ruff results and final storage.
The preservation inventory covers**21,687 inherited records**, including V03-F's
coefficients, failed-attempt evidence and rejected gate, original atmospheric/
numerical/protected products, O01/O01-T/O02 and prior source fingerprints.
Globetest HEAD/status/ignore hash remain unchanged. Finalization seals all new
evidence and recursively runs existing read-only preservation without rewriting
historical manifests. Git publication uses only explicit source/test/config/report
paths.

```sh
# Completed products: read-only integrity verification.
OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 PYTHONDONTWRITEBYTECODE=1 \
  .venv/bin/python experiments/diagnose_v03g_surface_feedback.py verify
```

Final software verification: **499 Python tests pass**, including the16-test
focused selection; Ruff lint passes and309 files pass formatting checks. The
existing third-party Starlette/httpx deprecation warning is unchanged. Figure1's
left panel uses native physical-area forcing variance and its right panel uses
common-footprint persistence, matching their separate tabulated definitions.
The three figure families were inspected. Final exact storage and Git publication
are recorded in the append-only receipt rather than rewriting sealed evidence.
