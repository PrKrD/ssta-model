# V04-Q3 — Matched regional heat budgets | 28 December 2026

## Frozen before comparative statistics

Follow [Q1](v04q1_ecco_experimental_design.md) and [Q2b](v04q2b_ecco_reconstruction.md).
No new run of the ocean model. Verify the seal, acquisition records,
inputs and source identities, reproduce native statistics for all cuts,
then compare states **before** attribution. Do not select winners by amplitude.

* Keep O02 cells within 48–56°N, 45–30°W with full E3, complete original
  Argo potential-temperature support and positive overlap with the 195
  native columns. Intersect spherical rectangles (check axis alignment),
  clip O01 native contributions at ECCO edges, scale by wet overlap. Retain
  original Argo footprint estimate as uniform within its sampled part;
  no estimate outside overlap. This cannot resolve within-footprint H
  covariance. Repeat on complete footprints (geometric fraction one to
  1e−6); use L only there because archived endpoints cannot be re-clipped.
  Stop local interpretation without multiple complete footprints.
* Use native H-volume for B, cut-specific reference volume for ECCO,
  normalize within footprints; area-weight **all** common regional series
  and local moments by the same matched wet area. This clarifies Q1:
  avoid different regional depth weights masquerading as response.
  Retain separate native summaries (Q2b volume regional; native B area
  on contributing computational cells), not paired evidence. Convert B
  increments at native H (1025×3990) before area mapping for heat; ECCO
  (1029×3994) uses actual heat increments and area mapping. Use identical
  maps within each ledger. Report K-equivalent rates separately from heat.
* Compare 60 forcing-labelled monthly means (actual B0 trapezoids,
  ECCO mean THETA, Argo); endpoints as sensitivity and for all process
  work. Control and L endpoints never counted as means. Refit cyclic
  completed-endpoint or forcing-month references separately on common
  years. Secondary long references: Argo 2004–18, L all completed months.
  Population moments; local SD is root mean variance, correlations averaged
  over cells. Coherence proxy = variance of regional mean / mean local
  variance. No bias inference after calendar centering.
* Primary contrasts are local then regional variance differences B0−Argo,
  ECCO−Argo, B0−ECCO, plus SD, centred error, correlation, seasonal
  variance and persistence. ECCO is informative for amplitude if closer
  to Argo than B0 on both scales with positive temporal correspondence;
  not truth or necessarily skillful. Require a negative B0 gap robust to
  matching before attributing. No numerical fraction of a recoverable gap.
* Use Q1 ocean/surface partition, with applied Ekman heating only in B
  ocean. Retain component matrices before grouping. Test H1 by greater
  ECCO positive ocean work and H2 by more negative B0 work (negative
  part, also net and start-state diagnostics). Compare absolute and
  normalized work, ratio of weighted sums per day using midpoint energy
  exposure; initial slope uses centred start covariance over time-weighted
  start variance. Withhold nonfinite or numerically zero denominators.
  Signs alone do not measure causal damping. H3 requires mixed contrasts
  or material surface/structure differences, not just rejection of H1/H2.
* Material means a contrast survives correction magnitudes (sum of absolute
  correction work on the same scale), both cuts, full footprints, equal
  centering, year omissions and both central 95% block ranges excluding
  zero in the same direction. If magnitude but not work survives, limit
  the claim to magnitude. Report discordant scales; no causal claim on
  structural mismatches. Evaluate atmospheric–ocean covariance and twice
  that covariance relative to total increment variance. Use intact lags
  1/3/6/12, both directions, Q1 effective N and Q2b block multiplicities
  with joint years, recomputed references, no joins. Primary uncertainty
  targets state gaps, ocean/surface RMS and work, normalized removal and
  interaction; annual, seasonal and individual components descriptive.
  Five annual replicates cannot support spectral or decadal claims.
* A physical extension requires an identifiable process and robust work;
  statistical feasibility requires robust unexplained ocean reinforcement
  with evidence about dependence. Otherwise retain physics for V05 unless
  a specific essential methodological failure prevents the diagnosis.

### Pre-response implementation clarification

Only two B0 months retain all half-days. Q1's trapezoid including the prior
boundary reduces to a two-endpoint proxy for 58 months; never call that
a true mean. Also test uniform two-endpoint trapezoids and completed
endpoints. Inspect the two dense differences only as sampling checks.
A first support guard using float32 latitude trigonometry failed; use
float64 throughout without changing the coverage tolerance. The cap
projection diagnostic (already included in diffusion) contains roundoff
even away from the pole; test against Q1's scaled tolerance, not bitwise
zero. These checks preceded all paired statistics.

## Results — the local deficit survives; the regional-mean deficit is uncertain

B0 retains **21.8% of Argo local variance** but **80.5% of the variance
of the regional mean**. Spatial averaging hides much of the discrepancy.
ECCO also misses most local variability. Its heat budget reveals differences
in the timing and signs of process increments, but does not identify a
missing term whose addition would recover the observed variance.

### Support, timing and preservation

The [frozen declaration](../runs/scientific_analysis/v04q3/final/declaration.md)
includes the initial rules and pre-response clarification. Verified the
[Q2b seal](../runs/scientific_analysis/v04q2b/final/outputs.json) against
the published digest, every listed source and product, both Q2a receipt
object lists, all 363 retained raw identities and P references. Recomputed
Q2b primary local and regional statistics exactly for every cut before
matching. Verified retained B state/tendency and L compact product hashes
against their own records. No archived history was used. All 60 intervals
were checked for dates, K/day units, net change, numerical residual,
zero B0 incoming anomaly, absent control transport, identical prescribed
forcing and continuous available boundaries. The L0 applied heating also
matches mapped B0 on complete cells. These are existing trajectories.

The 195 LLC90 quadrilaterals here are axis-aligned. Use longitude span
times differences of sine latitude; verify partition of every source cell.
Intersect O01's actual wet contributions, clipping native latitude strips
at 48.12596 and 55.93179°N. The longitude edges coincide with footprint
edges. Check uncut volumes against the original sparse operator and
complete-cell B0 endpoints against the saved original aggregation. All
120 Argo cells have full E3 and finite all-time support; 30 have partial
geometric coverage (minimum 87.30%). The partial-cell Argo value is the
original estimate, **not** a newly resolved sub-footprint profile. Use
only the covered area. The complete comparison removes that approximation.

| Support | Area (10⁹ m²) | B mapped volume (10¹² m³) | ECCO volume (10¹² m³) | H RMS difference from Argo, B / ECCO (m) |
|---|---:|---:|---:|---:|
| Matched, 120 | 890.096 | 178.540 | 178.595 | 1.458 / 2.517 |
| Complete, 90 | 684.837 | 128.073 | 128.338 | <1e−12 / 1.160 |

Clipping removes 2.49% of the 912.791 × 10⁹ m² candidate area. The
complete subset retains 76.94% of matched area. The matched area is on
O01's spherical convention, not a rescaling of LLC rA (889.753 × 10⁹ m²).
Shallow/deep volumes are 167.698/190.946 × 10¹² m³, H RMS differences
14.80/15.78 m. Native B summaries weight the 527 contributing grid nodes
only by their area **inside** the intersection, not their full edge cells.
Use real 28–31 day intervals. Dense February 2008 and February 2009 means
differ from two-endpoint trapezoids by unweighted footprint RMS 0.00276
and 0.01581 K respectively. These two examples cannot bound aliasing in
the other months. Uniform two-point sampling gives local variance 0.09407
K² versus 0.09408 with saved states. No endpoint mean is used for storage.

### A, B and C: state evidence before process interpretation

All tables use population normalization. A gap is first minus second;
fractional gap = variance ratio minus one. SD ratios are square roots,
not explained variance. Calendar centering makes a fitted-period mean
bias uninformative. Local errors and SD are roots of weighted mean squares;
local correlations are area averages, not pooled space-time correlations.

| Matched monthly comparison | Gap K² | Variance ratio | SD ratio | r | Centred RMSE K | Approx. N |
|---|---:|---:|---:|---:|---:|---:|
| Local B0 − Argo | −0.3384 | 0.218 | 0.466 | 0.373 | 0.647 | 24.0 |
| Local ECCO − Argo | −0.2713 | 0.373 | 0.611 | 0.484 | 0.640 | 22.0 |
| Local B0 − ECCO | −0.0671 | 0.584 | 0.764 | 0.699 | 0.292 | 13.8 |
| Regional B0 − Argo | −0.0184 | 0.805 | 0.897 | 0.577 | 0.269 | 15.1 |
| Regional ECCO − Argo | +0.0165 | 1.175 | 1.084 | 0.730 | 0.236 | 12.8 |
| Regional B0 − ECCO | −0.0349 | 0.685 | 0.828 | 0.846 | 0.178 | 11.9 |

| Series | Local variance / SD | Regional variance / SD | Local r at 1, 3, 6, 12 months | Regional/local variance |
|---|---:|---:|---|---:|
| Argo mean | 0.4325 / 0.658 | 0.0941 / 0.307 | .494, .221, .077, −.332 | .218 |
| ECCO mean | 0.1612 / 0.402 | 0.1106 / 0.333 | .888, .531, .208, −.436 | .686 |
| B0 trapezoid | 0.0941 / 0.307 | 0.0757 / 0.275 | .884, .429, .146, −.307 | .805 |
| ECCO end | 0.1686 / 0.411 | 0.1163 / 0.341 | .853, .501, .188, −.431 | .689 |
| B0 end | 0.1015 / 0.319 | 0.0812 / 0.285 | .839, .394, .130, −.316 | .800 |
| Control end | 0.2935 / 0.542 | 0.2697 / 0.519 | .956, .809, .588, .108 | .919 |

Variance in K² and SD in K. Local Argo variance ranges 0.018–1.380 K²,
with strong southwestern variability; ECCO 0.035–0.407 and B0 0.027–0.169.
DJF/MAM/JJA/SON local variances by interval label are .532/.291/.312/.594
for Argo, .267/.118/.106/.153 ECCO and .122/.144/.078/.033 B0.
Regional February–January annual anomalies in K, starting 2008:

* Argo: +.0875, −.1767, +.2457, −.0798, −.0767.
* ECCO mean: −.0951, −.3819, +.3633, −.0461, +.1598.
* B0 trapezoid: −.1152, −.2590, +.4053, −.0099, −.0212.

Native local mean-sampled B0/ECCO variances .09540/.16424 K² are close
to the matched results. Shallow/deep ECCO means give .16941/.15353
locally and .11655/.10475 regionally. On complete cells local Argo/ECCO/B0
are .44471/.17496/.10414, regional .10910/.13326/.08709. Thus ECCO's
small regional amplitude advantage reverses there and for endpoint timing.
Its smoother local fields, shared observational constraints and limited
resolution preclude treating it as observational truth. Argo mapping,
sampling and representativeness errors are not quantified by these blocks.

### Applied budgets, magnitude and compensation

Native ECCO fluxes were not interpolated before closure. Independently
map temperature and heat increments and their corresponding states;
the latter are J/m² before division by real seconds. B0 uses actual
applied K/day times days, including numerical residual; the native cap
projection already belongs to diffusion. ECCO T increments use the
Q2b midpoint thickness and −T_mid Δh/h_mid correction before remapping.
For each ledger subtract τΣI/Στ per forcing month, then add
τΣq−Δb as calendar correction with cyclic completed-boundary b.
The equal-increment alternative replaces the fitted increments by their
monthly mean in both places. No detrending. Positive increments warm.

| Local component | RMS K/interval | RMS W/m² | Signed midpoint K²/interval |
|---|---:|---:|---:|
| ECCO horizontal ADV | .28412 | 78.13 | −.00235 |
| ECCO vertical ADV | .24109 | 64.37 | +.01328 |
| ECCO summed ADV | .12708 | 35.50 | +.01094 |
| ECCO lateral DF | .04581 | 12.31 | −.00549 |
| ECCO explicit vertical DF | .13182 | 31.36 | −.01239 |
| ECCO implicit vertical DF | .11498 | 26.41 | +.00967 |
| ECCO net vertical DF | .04697 | 10.07 | −.00272 |
| ECCO ocean | .12300 | 34.31 | +.00272 |
| ECCO deposited surface | .14895 | 42.01 | −.00288 |
| B0 horizontal advection | .08483 | 22.27 | −.00387 |
| B0 paired exchange | .04396 | 12.53 | −.01012 |
| B0 horizontal diffusion | .02894 | 7.67 | −.00291 |
| B0 Ekman heating | .10064 | 25.91 | +.01104 |
| B0 ocean | .11067 | 30.81 | −.00586 |
| B0 applied atmospheric | .10439 | 29.55 | +.01120 |
| B0 explicit damping | .01753 | 4.96 | −.00527 |
| B0 net surface | .09919 | 28.20 | +.00593 |

Subtotals overlap; never add them again. ECCO vertical includes the
archived upper flux (maximum matched magnitude 2.18e−9 W/m², negligible
at table precision); lower and top retained separately. Horizontal–vertical
ADV covariance −.06135 K², explicit–implicit vertical DF −.01420,
lateral–net vertical DF −.000171. B0 horizontal–exchange covariance
+.000204 and atmospheric–damping −.000683 K². Large isolated ECCO terms
do not survive summation: regional ocean RMS .07618 vs B0 .07948 K
(23.09 vs 23.38 W/m²). Local ocean RMS .004065 vs .003679 K/day;
surface .004961 vs .003315. ECCO net deposited heat includes radiation
and mass heat; not the same input as Annual24 plus damping. ECCO residual
advection includes variable circulation and bolus effects, not prescribed
mean transport of anomalies. No identifiable separate Ekman, geostrophic,
eddy, feedback or incoming-base rate. B0 paired transport and net surface
are partial correspondences; ECCO vertical diffusion and free-surface
motion have no direct B0 counterparts. Ekman heating is counted only in
B0 ocean. No direct comparison of a single damping coefficient is possible.

### Work, covariance and controls

For each additive increment J, check Σ x_mid J = Δ(x²/2). Mean work is
mean(x_start J) + mean(J²)/2 + mean[J(Δx−J)]/2. For grouped terms
first sum J, then split signs; mean positive and negative parts include
zeros. Separately centre increments: covariance row sums are Cov(J,Δx),
grand sum Var(Δx). Neither that variance nor work is the variance of x.
Local ECCO ocean start covariance −.00760 becomes positive midpoint work
with self +.00756 and cross +.00276 K²; B0 −.01380, +.00612 and +.00181
remain negative. The identity uses raw start products, not covariance.

| Ocean | Positive / negative work (K²) | Net K² | Net / negative rate (day⁻¹) | Start slope (day⁻¹) |
|---|---:|---:|---:|---:|
| ECCO local | .01807 / −.01534 | +.00272 | +.00057 / −.00322 | −.00149 |
| B0 local | .00760 / −.01347 | −.00586 | −.00205 / −.00471 | −.00450 |
| ECCO regional | .00860 / −.01052 | −.00192 | −.00058 / −.00321 | −.00227 |
| B0 regional | .00441 / −.01036 | −.00595 | −.00259 / −.00450 | −.00450 |

Divide summed work by Σ days × x_mid², summing space with area weights
before division. Start slopes divide summed centred start products by
Σ days × centred start². Exposures ≤1e−18 K² day (mean convention)
are withheld; no primary failure. Rates describe the realized trajectory,
not causal coefficients. Absolute negative work is **not** larger in B0.
Native local ocean work +.00287 vs −.00583, equal centering +.00270
vs −.00587 and first-year omission +.00192 vs −.00631 preserve the
point contrast. Corrections can nevertheless matter under resampling.

Surface–ocean covariance and r are .005543 K² / .424 ECCO and .003629 /
.434 B0 locally; .006395 / .665 vs .003894 / .555 regionally. Twice
covariance accounts algebraically for 22.9% and 24.7% of local increment
variance (.04844 and .02938 K²), 37.2% and 35.5% regionally. These are
not fractions of the temperature deficit. DJF local covariances .01284
vs .01116 fall to −.00014 vs +.00081 in JJA. At one month surface
leading/ocean leading give +.000426/−.000305 ECCO and +.000264/+.001233
B0 locally. See full two-way lag arrays below. B0 atmospheric–Ekman
covariance alone is +.00472 K². Common winds, correlated forcing, stored
temperature and feedback can all generate dependence. An independent
ocean noise term would not preserve these relationships by construction.

Removing transport raises local endpoint variance .10145→.29345 and
regional .08116→.26965, but increases persistence and coherence. Control
local DJF/MAM/JJA/SON .357/.324/.276/.217 vs B0 .150/.154/.065/.038.
End-state correlation with concurrent applied atmospheric rate .559 vs
.310 (B0 vs control). On complete footprints zero-start B0/control
.11214/.32537 K² vs developed L0/L_control .11720/.32150; developed
lag-one .841/.954 and atmospheric correlations .571/.327. With longer
separate references L0/L_control .12187/.32411 vs Argo .50773 K².
These are secondary, not matched process baselines. Transport differences
include evolving state, exchange and boundary interactions; control still
has Ekman heating. No archived L tendencies inferred.

### Robustness and decision

Joint aligned years, 3,125 ordered one-year and 125 two-year circular
draws truncated to five years. Identical multisets reuse multiplicities;
recompute calendar fits from intact intervals, keep original lag targets
by origin year, never difference across joins. For leave-one-out discard
pairs involving the omitted year. Effective N uses Q1's lag-12
autocorrelation product rule capped at the pair count; unstable cases
flagged. Zero-spread correlations excluded (e.g. 3,120 valid one-year
interaction correlations). Repeated isolated years can give large
calendar corrections because initial and completed boundaries differ.
Do not discard them to improve precision. No significance, spectral or
decadal inference.

Central 95% descriptive ranges, one-year / two-year:

* B0−Argo local variance −.3624 to −.1350 / −.3630 to −.1690 K²;
  complete only −.3706 to −.1267 / −.3697 to −.1581. All omissions
  negative (−.354 to −.254). Regional −.0428 to +.0267 / −.0471 to
  +.0149, with omission of the 2011-start year giving +.0016. ECCO−Argo
  local −.2926 to −.0890 / −.2926 to −.1316. ECCO's local absolute-gap
  advantage spans −.0020 to +.0960 in one-year resampling.
* ECCO−B0 ocean RMS spans −.0083 to +.0303 / −.0086 to +.0300 K
  locally. Surface RMS instead +.0283 to +.0533 / +.0225 to +.0533
  locally and +.0147 to +.0451 / +.0135 to +.0433 regionally; also
  positive on complete support and across cuts, centering and omissions.
  That is evidence about **net surface magnitude**, not external noise.
* Local positive ocean work difference +.00325 to +.01180 / +.00311
  to +.01175 K². Regional one-year range −.00019 to +.00545.
  Local negative-rate difference +.00080 to +.00373 / +.00080 to
  +.00380 day⁻¹ (B0 more negative). But the positive-rate difference
  spans zero. Local absolute correction-work bounds .001184 ECCO and
  .000453 B0 are small in the primary sample. Subtracting both bounds
  **within each draw**, local positive-work margins span −.0567 to
  +.00883 / −.0351 to +.00883 K² and negative-rate margins −.0274
  to +.00109 / −.0132 to +.00109 day⁻¹. These deliberately conservative
  bounds are not corrections assigned to the ocean. Neither directional
  mechanism clears the frozen ambiguity test.
* Net vertical DF work spans −.00473 to +.00026 / −.00501 to +.00023
  K² locally despite negative point estimates for all cuts. Surface–ocean
  covariance difference spans zero locally, positive regionally (.00061
  to .00389 / .00118 to .00376 K²). Regional correlation contrast spans
  zero for one-year blocks. Stronger absolute covariance is not necessarily
  stronger dependence.

| Hypothesis | Supporting evidence | Contrary evidence and limit | Assessment |
|---|---|---|---|
| H1 insufficient ocean reinforcement | Positive local work .01807 vs .00760; more positive net ECCO work across cuts | Regional positive difference uncertain, normalized positive work and correction margins cross zero; ECCO itself deficient | Suggestive locally, not established |
| H2 excessive removal | B0 normalized negative work and start slope more negative; controls retain much more variance | Absolute negative ocean work slightly smaller in B0; correction sensitivity and control overcoherence; exchange rate unidentified | Consistent in relative terms only |
| H3 mixed representation | Robust net surface RMS contrast, strong compensation, scale-dependent ocean work and common atmospheric covariance | Surface definitions differ; regional deficit uncertain, no isolated source or sink intervention | Best descriptive account, not a causal partition |

**Answers.** (1) Yes locally, uncertain for the regional mean. (2) ECCO
tracks Argo better in this sample but fails the robust amplitude criterion.
(3) More positive ocean work locally in the point comparison, not robust
attribution. (4) Faster relative negative work, not demonstrated excess
physical damping. (5) Vertical diffusion matters for bookkeeping, not
an identified missing source. (6) Both show reinforcement; a regional
covariance difference survives but the local dependence contrast does not.
(7) No unique missing process. (8) No additional parameterisation is
justified. No recoverable variance fraction can be assigned.

This is consistent with B/C and O's incoming-temperature and exchange
limitations; D/E/F showed partial atmospheric representation gains, not
a remedy. G/G2 residuals are not forcing; H/H2 and I/I2 did not validate
an anomalous geostrophic source. J/J2 and K caution against removing
damping to increase amplitude. L and M/N constrain initialization and H
as explanations. Q3 does not reopen those investigations. The missing
causal separation is intrinsic to the diagnostics, not a failed gate
that invalidates a local comparison.

### Reproduction, records and figures

Run from the root with the project environment and visualization extra:
`PYTHONPATH=src .venv/bin/python experiments/run_v04q3.py --out runs/scientific_analysis/v04q3/reproduction`.
Use a fresh destination. [Matching](../src/ssta_model/analysis/ecco_match.py),
[comparison](../src/ssta_model/analysis/ecco_comparison.py),
[runner](../experiments/run_v04q3.py), [figures](../experiments/plot_v04q3.py)
and [tests](../tests/test_ecco_comparison.py). No network or solver required.

Only [final](../runs/scientific_analysis/v04q3/final/) is authoritative.
[Inputs](../runs/scientific_analysis/v04q3/final/inputs.json),
[matched arrays and operators](../runs/scientific_analysis/v04q3/final/matched.nc),
[primary increments](../runs/scientific_analysis/v04q3/final/anomalies.nc),
[states](../runs/scientific_analysis/v04q3/final/states.json),
[native context](../runs/scientific_analysis/v04q3/final/native.json),
[processes](../runs/scientific_analysis/v04q3/final/process.json),
[blocks](../runs/scientific_analysis/v04q3/final/blocks.json),
[complete blocks](../runs/scientific_analysis/v04q3/final/whole_blocks.json)
and [completion receipt](../runs/scientific_analysis/v04q3/final/receipt.json).
Process labels before the additive count form the centred matrix; later
columns are overlapping summaries. The W/m² moving-volume slot is a
zero alignment placeholder, not a measured heat flux. Interaction lag
arrays list surface-leading then ocean-leading. Block differences are
ECCO minus B0 unless explicitly named. Annual keys denote February starts.
The early incomplete JSON from a serialization check is not evidence;
array conversion was fixed and rerun. Native-only B weights were restricted
to contributing areas, not full edge nodes; paired ledgers unchanged.

Inspected PNGs, with vector originals:
[01 Support](../runs/scientific_analysis/v04q3/final/01_support.pdf) ·
[02 Series](../runs/scientific_analysis/v04q3/final/02_series.pdf) ·
[03 Maps](../runs/scientific_analysis/v04q3/final/03_variance.pdf) ·
[04 Season and lag](../runs/scientific_analysis/v04q3/final/04_season.pdf) ·
[05 Magnitudes](../runs/scientific_analysis/v04q3/final/05_magnitude.pdf) ·
[06 Work](../runs/scientific_analysis/v04q3/final/06_work.pdf) ·
[07 Compensation](../runs/scientific_analysis/v04q3/final/07_compensation.pdf) ·
[08 Interactions](../runs/scientific_analysis/v04q3/final/08_interaction.pdf) ·
[09 Controls](../runs/scientific_analysis/v04q3/final/09_controls.pdf) ·
[10 Sensitivity](../runs/scientific_analysis/v04q3/final/10_sensitivity.pdf) ·
[11 Evidence](../runs/scientific_analysis/v04q3/final/11_evidence.pdf).

All 20 ECCO tests passed. Maximum logged scaled process identity error
4.83e−15 vs 1e−10; independent heat checks also passed. Validation and
final process and block ledgers and all 11 raster previews matched
byte-for-byte. Preflight ~211 GB free; final execution 30.60 s, 28.60 MB
allocated before receipt, ~99 MB including technical checks, 210.79 GB
free. Receipt SHA-256:
`a578c27beb24b6d8cfe078ecfac851b0d33d990ca6d962e44bbbafacb40ac202`.
No raw change, scientific download, integration, restoration or fitting.

**C — Proceed directly to V05 stochastic atmospheric modelling with the
existing accepted physical configuration.** Retain the local variance and
dependence limitations as evaluation constraints. V05 has not started.
