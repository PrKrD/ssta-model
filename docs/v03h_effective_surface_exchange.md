# V03-H — Effective fixed-layer surface-exchange closure

**Retain the existing surface-exchange approximation as an explicit limitation.**
The constant atmosphere-conditioned closure B improves held-out turbulent-exchange
MSE modestly, but worsens SST reconstruction in every block. Closure C does not
justify its twelve seasonal/depth coefficients. Coarser averaging improves
SST–layer correspondence, without establishing identity or decadal feedback.
Close this bounded formulation study and recommend proceeding to the remaining
subsurface-memory and stochastic-forcing objectives under subsequent authorization.
No integration, gamma change, candidate promotion or new objective is executed.

The working reference remains annual24, κ=1000m²/s and the existing uniform
γ=16.072239642825945 W/(m² K). V02-R remains the original reference; V03-F's
radiation rejection and all earlier evidence remain unchanged.

## Physical context and predeclared assessment

The updated Czaja notes (25November2026, preserved text and source qualification
in [notation](notation.md)) explicitly distinguish SST from the fixed late-winter-H
layer mean, especially when the summer mixed layer is shallow. Their effective
surface-exchange approximation does not identify an SST-based coefficient with a
fixed-layer coefficient automatically. This study follows
[V03-G](v03g_surface_feedback.md), [V03-F](v03f_radiative_forcing.md),
[V03-B](v03b_expanded_seasonal_forcing.md),
[V03-B2](v03b2_expanded_annual_forcing.md),
[V03-C](v03c_temperature_variability_budget.md),
[O01-T](o01t_argo_potential_temperature.md), [O02](o02_statistical_evaluation.md)
and [M01](m01_storage_cleanup_completion.md).

The [configuration](../configs/v03h_effective_surface_exchange.toml) and preflight
recorded the criteria **before processing**: require clear joint held-out SST
and identical-observed-exchange improvements versus identity/current exchange,
reasonably consistent across all three blocks and principal regions/H bins;
inspect direct raw regression as a statistical benchmark, feedback sign and
coefficient stability. Greater variance or negligible aggregate MSE changes do
not suffice. Prefer B unless C adds clear consistent improvement beyond B without
unstable/unsupported groups. These are comparative scientific criteria, not
invented significance thresholds, confidence levels or a parameter search.

## Inputs, weights and training isolation

Use exactly January2004–December2018,180 paired months, on all **22,052 original
common footprints**,191.618811 million km². No pressure EOF, Argo integration,
feedback-estimation map, geometry or original atmospheric product is regenerated.

- Layer T: qualified O01-T `theta_candidate`,0-dbar potential temperature under
  its historical in-situ/PSS78 interpretation and original native-H integration.
- SST S: original ERA5 `sst`, parameter34, from globetest's
  `backend/data/4ce986d5d1797bb6bdf08ae938bda114.nc`; K converted to°C before
  anomaly handling. Primary SST uses native physical overlap **area** weights.
- Turbulent Q: `avg_slhtf+avg_ishf`, parameters235034/235033,
  `backend/data/3fa99ca792816ec2a9b65bf822235b4a.nc`, downward-positive monthly
  mean rates in W/m². Parameter identities/units and calendar alignment are checked;
  no accumulation or sign conversion occurs.
- PCs: retained annual24 standardized histories, signs and mode order, separately
  for each hemisphere. Footprint hemisphere follows its original domain.

Reuse the O01 native overlap ledger/operators. For a footprint with area A and
volume V, `Q_bar=sum(A_i Q_i)/A` and tendency
`86400*sum(A_i Q_i)/(rho cp V) = 86400*Q_bar*A/(rho cp V)` K/day.
This is checked independently against original `H_effective=V/A`. **Volume-weighted
SST is not used to aggregate flux.** Native-volume-matched SST remains the
specified correspondence sensitivity, with weights `A_i H_i` before aggregation.
Area/volume totals and constant-field identities match the original geometry.
All required native SST/flux values are finite; no footprint, missing component
or original O02 primary mask is changed and no partial-volume renormalisation
or observational interpolation is introduced.

Three contiguous held-out blocks are2004–2008,2009–2013 and2014–2018,60 months
each. The other120 months train each fold. S, T and Q each subtract **training-only
calendar-month means** (ten samples per calendar month). Fit the three annual,
explicitly intercept-free PC projections using only those120 months, without
recentering supplied PCs, fitting seasonal PC slopes, regularization or adding
modes. Held-out mean errors remain in MSE.

The existing pressure representation itself was derived from1979–October2026,
including held-out atmospheric dates. This is held-out assessment of the **new
closure conditional on that fixed atmospheric representation**, not independent
validation of the whole EOF pipeline or chronological forecasting. Observed
contemporaneous T supplies diagnostic conditioning, not a prognostic ocean test.
These shorter observational training samples also differ from V03-G's wider
historical regression folds; their errors are not a revision of prior results.

## Timescale dependence evaluated first

Before closure fitting, compare training-reference anomalies only within each
held-out block. Monthly groups have60 observations; complete meteorological
DJF/MAM/JJA/SON groups have19 nonoverlapping three-month means per block.
Jan–Dec annual means have5 per block. Successive local winters have**4 north
(DJF) and5 south (JJA)** per block: incomplete/cross-boundary winters are excluded.
Thus there are15 annual means and12/15 northern/southern winter means across
three blocks, not fifteen independent estimates in each fold. Actual month lists
and all windows are retained in `fold_dates_and_averaging_windows.json`.

Correlation and variances centre each cell within each block and averaging
scale. RMS preserves its held-out mean discrepancy. Report area means of local
correlations/variances followed by equal-block averages; variance ratios divide
the averaged local variances. No correlation is computed on a concatenation of
different fold climatologies, and no window crosses a held-out boundary.

| Primary area SST versus layer | Samples/cell/block | Mean local r | SST/layer variance ratio | RMS S−T K | RMS γ(S−T) W/m² |
|---|---:|---:|---:|---:|---:|
| Monthly | 60 | 0.4887 | 1.7234 | 0.5766 | 9.2675 |
| Three-month seasonal means | 19 | 0.5637 | 1.9913 | 0.4464 | 7.1749 |
| Annual means | 5 | 0.6315 | 1.9110 | 0.2798 | 4.4977 |
| Successive local-winter means | 4 north /5 south | 0.6543 | 1.7523 | 0.3795 | 6.0997 |

Annual fold mean-local-r values are0.5424,0.6453,0.7070; monthly0.4241,0.5021,
0.5400. Averaging reduces RMS and improves correlation but does not make amplitude
ratios approach one consistently. Southern annual SST/layer variance ratio is
2.3609 versus1.4994 north. Annual H<50/50–150/≥150m correlations are
0.6960/0.6461/0.5844, with variance ratios2.1558/1.8098/2.2432. North/South
winter correlations are0.7290/0.6159; annual North Atlantic/Pacific/South Atlantic/
Southern Indian correlations are0.5486/0.6931/0.5677/0.5975. Every region/H
combination, sample count and fold remains in the compact tables.

The volume-matched SST sensitivity is almost identical: monthly r0.4888,
annual r0.6316; annual ratio1.9101 and RMS0.2797 K. Operator choice does not
resolve the discrepancy. V03-G's full-record r≈0.55 and smaller RMS used its
full180-month reference/correlation window; the present fold-reference bias and
within-five-year centring explain the different estimator, not a changed dataset.

Direct substitution is more defensible in its correlation/RMS sense at coarser
scales, **but is not established as a quantitatively equivalent surface
feedback closure**. Five annual observations per block, correlated geography and
a15-year record cannot establish decadal/interdecadal feedback. No such inference
or uncertainty estimate is manufactured from nominal cell counts.

## The three predefined closures

A is `S_hat=T`. B is `S_hat=S_PC+a*(T−T_PC)`. C replaces a with twelve pooled
local-season/H coefficients. The H bins remain<50,50–150,≥150m. Four local seasons
are derived from calendar DJF/MAM/JJA/SON: Southern labels shift by two seasons,
so local winter pools northern DJF with southern JJA. This uses **12 parameters
total per fitted C**, not24 separate hemisphere coefficients or cellwise slopes.

Fit a by uncentred, through-origin physical-area-weighted least squares of the
training residual SST on residual layer anomaly:
`a=sum_train,time,cell(A*rS*rT)/sum_train,time,cell(A*rT²)`.
The same rule applies within each C group. No mean/intercept, positivity
constraint, clipping, heat-flux error tuning or gamma calibration is added.
Training anomaly means and fixed PC sample means need not make every residual
mean zero; no hidden residual recentring changes the stated model.

B coefficients are**0.60616,0.62753,0.59714** across the three training folds.
All36 C fold/group estimates are positive, ranging0.4143–0.9522. For context,
C winter shallow/middle/deep ranges are0.8512–0.9487 /0.6751–0.6923 /
0.5249–0.5489. Summer deep ranges0.4143–0.5114. These are observed fold ranges,
not confidence intervals. Numerators, denominators, area-month weights, cell-month
counts and conditioning are retained; spatially correlated cells do not create
independent sample size or establish tight coefficient uncertainty.

For B/C, independently verified identical-input algebra is

`Q_hat=(Q_PC+gamma*S_PC)−gamma*S_hat`
`     =Q_PC−gamma*a*(T−T_PC)`.

S_PC cancels in exchange, although it remains in the SST reconstruction. For
arbitrary future dimensionless PCs the response is deterministic and linear;
no independent SST residual noise is introduced. For zero PCs and T=+1K,
B exchanges−9.60…−10.09 W/m²; T=−1 reverses the sign. Every C group also damps
under this check (effective γa≈6.66…15.31 W/(m² K)). For zero PCs and zero T,
**every comparator gives exactly zero deterministic exchange**. These signs
are measured, not enforced. γ remains fixed; γa is a consequence of the fitted
empirical temperature relationship, not a recalibrated thermal-feedback estimate.

## Held-out reconstruction results

Here S denotes SST anomaly and T the fixed-layer Θ′, as specified for this
assessment. Every SST comparator uses the same S target; every exchange comparator
uses the same observed raw turbulent Q target, dates, masks and weights. Metrics
below average the three equal60-month blocks. Bias is prediction minus observation;
variance retention is the ratio of fold-mean local variances, not prediction R².

| SST closure | MSE K² | RMS K | Signed bias K | Mean absolute local bias K | Variance retention |
|---|---:|---:|---:|---:|---:|
| A: identity | 0.332487 | 0.576617 | approximately0 | 0.12687 | 58.03% |
| B: constant conditioned | 0.360389 | 0.600324 | −0.00439 | 0.15051 | 45.99% |
| C: season/H conditioned | 0.358754 | 0.598961 | −0.00375 | 0.15107 | 46.54% |

B worsens SST MSE**8.39%** versus A; C worsens it**7.90%**. Both are worse
in **all three blocks**. C reduces B's SST error only0.45%. Near-zero signed
combined bias conceals appreciable local/reference errors; it is not zero bias
at every footprint.

| Exchange prediction | Flux MSE W²/m⁴ | Signed flux bias W/m² | Tendency MSE K²/day² | Tendency variance retention |
|---|---:|---:|---:|---:|
| Direct raw atmospheric regression | 606.8103 | +0.1123 | 3.472712e−5 | 39.78% |
| Current raw regression−γT | 612.0015 | +0.1123 | 3.506770e−5 | 44.02% |
| Adjusted regression−γT (identity S_hat) | 590.6599 | −0.0501 | 3.393901e−5 | 49.39% |
| Adjusted exchange with B | 587.2059 | +0.0204 | 3.367399e−5 | 41.89% |
| Adjusted exchange with C | 587.3753 | +0.0102 | 3.374917e−5 | 42.41% |

Mean absolute local flux biases for these rows are3.8466,4.0180,3.8436,3.5947,
3.6042 W/m². Complete flux/tendency bias, variance, correlation, regional/H and
seasonal values remain in `heldout_metrics.json` and `comparison_summary.json`.
No comparator's denominator is substituted with that of an adjusted target.

B reduces tendency MSE**3.97% versus current raw-minus-γT**,3.03% versus direct
raw regression, and0.78% versus adjusted identity. Corresponding flux gains are
4.05%,3.23%,0.58%. These improvements are reasonably stable but modest; they do
not compensate for failure of the predeclared **joint SST/exchange criterion**.
C is worse than B by0.223% in tendency MSE and0.029% in flux MSE. Its tendency
error is worse than B in all three folds; seasonal complexity is unsupported.
Greater reconstructed variance was never a decision criterion.

| Held-out block | SST A / B / C MSE K² | Current / B / C exchange MSE K²/day² |
|---|---:|---:|
| 2004–2008 | 0.331005 /0.358257 /0.357283 | 3.313922e−5 /3.193716e−5 /3.197494e−5 |
| 2009–2013 | 0.336499 /0.359278 /0.357969 | 3.544216e−5 /3.400545e−5 /3.410028e−5 |
| 2014–2018 | 0.329958 /0.363631 /0.361012 | 3.662173e−5 /3.507936e−5 /3.517229e−5 |

Training SST residual RMS falls0.5163K (A)→0.4276K (B)/0.4264K (C), while
held-out residual RMS increases0.5766→0.6003/0.5990K. The training improvement
fails to generalize. Short target records, pressure-projection error,
nonstationarity and restrictive relationships are plausible contributors; this
study does not identify their separate causal roles and does not add predictors
or refit the rejected alternatives to rescue them.

### Regional, depth and seasonal behaviour

| Scope | SST A → B MSE K² | Exchange current → B tendency MSE K²/day² |
|---|---:|---:|
| North | 0.43027 →0.47273 | 5.333527e−5 →5.063359e−5 |
| South | 0.28226 →0.30268 | 2.568392e−5 →2.496209e−5 |
| North Atlantic | 0.42480 →0.42960 | 4.636978e−5 →4.416506e−5 |
| North Pacific | 0.45313 →0.51778 | 5.429156e−5 →5.120423e−5 |
| South Atlantic | 0.38125 →0.36452 | 1.981005e−5 →1.903342e−5 |
| Southern Indian | 0.30859 →0.32004 | 3.566278e−5 →3.459409e−5 |
| H<50m | 0.42508 →0.53255 | 1.612356e−4 →1.536475e−4 |
| H50–150m | 0.33033 →0.36028 | 4.064013e−5 →3.909675e−5 |
| H≥150m | 0.32807 →0.34143 | 5.651145e−6 →5.361124e−6 |

South Atlantic SST improves, but both hemispheres and every H bin deteriorate
in aggregate. Shallow SST error worsens25.3% under B; C partly reduces this loss
but remains worse than identity. Calendar-derived **local winter** SST MSE
changes0.23557→0.31697/0.31304 (B/C); local summer improves slightly
0.49243→0.47201/0.47303. Spring and autumn worsen. Thus pooled overall values
do not hide the substantial winter failure in the regime where direct identity
was initially most plausible. Seasonal/H tables include all three folds.

For Q, B improves current exchange in each local season: winter5.231735e−5→
5.029263e−5, spring3.018616e−5→2.889852e−5, summer2.202394e−5→2.097630e−5,
autumn3.574337e−5→3.452852e−5 K²/day². This useful conditional exchange result
is retained despite the joint decision against replacement.

## Unresolved residuals and physical consistency

The unresolved SST residual is `S−S_hat`, not independently prescribed atmospheric
noise. Held-out mean local correlations with observed T are−0.166 for A and
+0.070/+0.070 for B/C; with turbulent Q they are−0.064 and−0.174/−0.175.
The residual remains associated with exchange. Signed spatially averaged PC
correlations can cancel: their largest absolute mean across individual modes/folds
is about0.060 for B/C. Area means of **absolute local** held-out PC correlations
span approximately0.096–0.189 north and0.101–0.175 south. All24 signed/absolute
mode summaries by hemisphere, training/held-out comparisons and residual RMS/
variance are retained. Finite samples and multiple correlations preclude a
significance or independence claim. These residuals are not converted to noise.

A stable positive a and correct zero-state response establish algebraic/sign
consistency of the deterministic proposal, **not** causal identification of
atmospheric forcing or an effective thermal-feedback coefficient. Observed T is
supplied here; a prognostic ocean would generate a different T−T_PC. No dynamical
stability, ocean variance, persistence or long-timescale response is validated.
With fixed nonzero PCs the deterministic source remains compatible with the
existing supplied-PC interface; no stochastic generator is fitted.

The O01-T historical in-situ/PSS78 mean-plus-anomaly interpretation remains
qualified. Its flagged June2007 mapped temperature at79.5°N,3.5°W is1.05856K
below its estimated freezing point; it is neither censored nor explained away.
ERA5 SST analysis/source changes, ice treatment, Argo mapping/smoothing, coastal
and polar representativeness, absent uncertainty/profile-count fields and
thermodynamic source ambiguity remain. Operator-matched sensitivity is useful
but does not certify either observation as error-free. No gamma calibration,
feedback-map regeneration, mask repair or additional sensitivity is introduced.

## Decision and completion

Under the recorded criteria, **recommend retaining the existing approximation**.
Neither B nor C establishes joint held-out temperature and exchange improvement.
If only complexity between B/C were considered, B would be preferred; this does
not override its SST reconstruction failure. No negligible aggregate gain or
comparison against a different target is used to authorize a replacement.

Close this investigation and recommend proceeding to the remaining
subsurface-memory and stochastic-forcing objectives, with the effective-feedback
assumption retained as a documented limitation. Those objectives are not started.
The raw annual24 candidate, γ, κ, circulation and all numerical policies remain
unchanged. No controlled ocean experiment is recommended from this evidence.

Scientific processing took**107.671 seconds (1.79 minutes)**, with measured peak
RSS**1,493,303,296 bytes**, within the preflight90–300s/1.8GB estimates.
Preparation/preservation, tests and reporting are outside that timer. Before
publication summaries/figures, output was12,681,390 apparent bytes, well below
the150MB cap; final exact storage is in the publication receipt. Scientific
processing completed once. No simulations, raw-data/Argo/geometry copies, full
monthly reconstruction cubes or extra scientific figure families were produced.

Focused tests cover training-only target climates/projections and both pooled
fits, controlled physical-area weighting including negative coefficients,
nonoverlapping fold-safe windows, hemisphere season mapping, algebraic equivalence,
feedback signs and exact zero responses. A focused run emitted a NumPy extension
size warning; independent imports/read-only NetCDF probes with warnings treated
as errors passed, so no package/dependency change was made. Original warning
logs remain available rather than suppressed. Final Python/Ruff results are
recorded alongside the integrity acceptance.

Products are under
[`runs/scientific_analysis/v03h_effective_surface_exchange/`](../runs/scientific_analysis/v03h_effective_surface_exchange/):
compact timescale/regional/seasonal summaries, exact fold/window dates, thirteen
pooled coefficients per fold (one B plus twelve C), held-out error maps, residual
correlations, zero-PC checks, and exactly three inspected PNG/PDF figure families.
Existing atmospheric histories, sources, geometry and observations are referenced,
not duplicated. No production closure maps or runtime default are promoted.

Execution and reporting sources have separate manifests; the CLI's later change
only exposes figures/finalization/read-only verification. The inherited inventory
contains**21,767 preserved records**, including V03-G and all earlier protected
scientific/numerical/observational inputs/products and source fingerprints.
Globetest remains read-only, with its HEAD/status/ignore hash checked unchanged.
Read-only verification seals new products and traverses the prior chain without
rewriting any historical manifest. Git publication uses only explicit source,
test, configuration and documentation paths; generated products remain ignored.

```sh
# Completed products: read-only verification, never reprocess them.
OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 PYTHONDONTWRITEBYTECODE=1 \
  .venv/bin/python experiments/assess_v03h_surface_exchange.py verify
```

Flux variance retention for direct/current/adjusted-identity/B/C is43.66%,48.17%,
53.80%,45.83%,45.87%. Their signed tendency biases are+3.1849e−5,+3.1849e−5,
−2.5948e−5,+4.4533e−6,+9.8941e−7 K/day. These signed combined-domain values
can cancel across geography; the saved mean absolute local biases remain explicit.
Final software verification passes **503 Python tests**, including14 focused
checks, with Ruff lint and formatting passing for314 files. The existing full-suite
Starlette/httpx deprecation warning is retained alongside the focused import warning.
