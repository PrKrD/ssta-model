# V04-C — Self-contained statistical subsurface-memory assessment

**Retain zero incoming anomalies for the initial self-contained stochastic
model, as a quantified limitation, and proceed to V05 under separate
authorization.** The constrained history-only closure M improves held-out
incoming-tendency MSE by **13.78%**, consistently across folds, regions and H
bins. This is a useful conditional association. It does not adequately recover
the observed exchange covariance: generalized exchange variance remains almost
unchanged from the zero-source approximation, about six times the observed-field
value. Substituting saved model histories weakens the source and increases its
persistence. Atmosphere-only A and joint AM worsen aggregate tendency MSE.
No candidate is promoted, implemented in the ocean model or integrated here.

This decision uses the predeclared joint reconstruction/structure/physical
criteria rather than treating an MSE gain, increased variance or coefficient
constraints alone as acceptance. M is the most promising of the predefined
alternatives, but the evidence does not yet justify its additional delayed
feedback as the next controlled ocean experiment. Retaining Z does **not** make
its missing subsurface physics correct.

## Scope and predeclared assessment

Follow the updated 25 November 2026 Czaja notes and [notation](notation.md),
[V04-A](v04a_subsurface_anomaly_diagnosis.md),
[V04-B](v04b_prescribed_subsurface.md),
[V03-B2](v03b2_expanded_annual_forcing.md),
[V03-C](v03c_temperature_variability_budget.md),
[V03-G](v03g_surface_feedback.md), [V03-H](v03h_effective_surface_exchange.md),
[O01-T](o01t_argo_potential_temperature.md),
[O02](o02_statistical_evaluation.md) and [M01](m01_storage_cleanup_completion.md).
Keep one prognostic fixed-layer anomaly Θ′, geographically varying fixed H,
annual24 atmospheric predictors, original paired transport geometry, uniform
γ=16.072239642825945 W/(m² K), κ=1000 m²/s and the current numerical policy.
The obduction term remains `O=lambda*(Theta_b_prime-Theta_prime)`;
lambda is positive applied incoming volume transport divided by physical volume,
in s⁻¹. Subduction exports the existing anomaly; no new subsurface state or
transport pathway is inferred.

The [configuration](../configs/v04c_statistical_subsurface_memory.toml) and
[preflight](../runs/scientific_analysis/v04c_statistical_subsurface_memory/preflight.json)
record criteria before fitting: meaningful incoming-tendency MSE improvement
in the same direction in all three folds, regional/H consistency, explicit
comparison with A, clear value for complexity, and no gross persistence,
spatial-structure or exchange-covariance distortion. Examine feedback signs and
model-predictor mismatch. Prefer the simplest defensible representation; otherwise
retain Z and proceed to V05. No invented significance cutoff, parameter search,
lag expansion or post-result rescue architecture is used.

## Observations, references, operators and training isolation

Reuse January 2004–December 2018, 180 monthly samples. The primary target S_b
is V04-A's incoming-transport-weighted potential-temperature anomaly at native H,
on its **19,177 positive-incoming complete footprints**. These cover
167.386549 million km² of statistical footprint area and 805.352963 Sv of
allocated incoming transport (86.9301% of the original applied total). Missing
support is excluded, never converted to zero targets. Original O02 regions,
physical overlap areas, footprint-effective H bins (<50, 50–150, ≥150 m),
physical-volume temperature operator and symmetric retained spatial pairs are
unchanged. The legacy `Global` label means combined common extratropics.

O01-T fixed-layer potential temperatures and V04-A base temperatures retain
the qualified historical in-situ/PSS78 mean-plus-anomaly interpretation and
0-dbar thermodynamic reference. Original mapped-data errors, finite vertical
bracketing, no extrapolation, the flagged June 2007 shallow sub-freezing mapped
estimate and unknown native gross exchange remain qualifications. No extraction,
thermodynamic conversion or source correction is repeated. V04-A's incoming
allocation is explicitly proportional to native overlap area within each
original coarse net-incoming cell; this is not a resolved subsurface pathway.

Reconstruct absolute footprint temperatures from the existing products and
estimate **new calendar-month means from the 120 training months only**. Both
target and layer predictors use those training references. Twelve climate samples
are not implied: each calendar month has ten training years. The retained wider
historical annual24 pressure basis, including held-out atmospheric dates, stays
fixed, with its original dimensionless PC normalization/signs; no PC recentering
or intercept is fitted. Thus this is held-out closure assessment conditional on
an existing atmospheric representation, not independent validation of the EOF
pipeline, forecasting or a closed-loop ocean trajectory.

| Held-out block | Eligible targets | Training targets | Training months lost to lag windows |
|---|---:|---:|---:|
| 2004–2008 | 2005–2008, 48 | 108 | 12 |
| 2009–2013 | 2010–2013, 48 | 96 | 24 |
| 2014–2018 | 2015–2018, 48 | 108 | 12 |

Every month t−12 through t must actually exist and remain in the same selected
training/test segment. This prevents both crossing held-out boundaries and using
held-out histories to train other targets. All six comparators share exactly
the same targets, masks and weights. Each eligible held-out block supplies
15 complete nonoverlapping meteorological three-month means and four calendar
annual means; local-season diagnostics have 12 monthly samples per cell.
Those limited annual samples cannot establish decadal memory. Fold persistence,
EOFs and climatologies are never computed from concatenated folds.

Fit physical-overlap-area-weighted temperature least squares. Local statistical
variance uses temporal centring and population 1/N; MSE retains held-out climate
and mean errors. Separately report tendency error with exact squared
`86400*lambda` scaling, physical-volume-weighted temperature MSE and
incoming-volume-transport-weighted temperature MSE. Atmospheric/Ekman tendencies
reuse original annual24 coefficients and PCs through the original volume operator,
with their original forcing reference, no refit. No operator inversion or native
temperature predictor reconstruction occurs.

## Predefined fits and physical checks

Compare Z=0; A=`B_b*P(t)`; M=`a1*T(t−1)+aL*mean(T(t−6)...T(t−12))`;
and AM=A+M, with two pooled memory coefficients per original H bin.
For AM, project target and both histories off the local current-PC design,
fit the pooled residual problem with physical-area weights, and refit PC slopes
conditional on memory. This joint Frisch–Waugh–Lovell fit avoids independently
adding overlapping components. Training PC matrices have full rank.

Report unconstrained fits and true constrained least-squares fits with
`a1>=0`, `aL>=0`, `a1+aL<=1`. The convex two-dimensional solution examines
the stationary interior and minima along all three simplex edges, rather than
clipping fitted coefficients. **Every unconstrained M/AM result already lies
inside the constraints**, so constrained and unconstrained held-out results agree
to roundoff. There are no negative coefficients or sums above one; these
restrictions are modelling assumptions, not physical laws or stability proofs.

| M H bin | a1 across folds | aL across folds | a1+aL across folds |
|---|---|---|---|
| <50 m | 0.6372 / 0.6432 / 0.6210 | 0.2001 / 0.2388 / 0.1242 | 0.8373 / 0.8820 / 0.7452 |
| 50–150 m | 0.5259 / 0.5319 / 0.5163 | 0.1638 / 0.1658 / 0.1346 | 0.6897 / 0.6977 / 0.6509 |
| ≥150 m | 0.4556 / 0.4621 / 0.4463 | 0.1200 / 0.1703 / 0.0844 | 0.5756 / 0.6323 / 0.5308 |

AM recent coefficients range 0.5990–0.6084 shallow, 0.4990–0.5173 middle and
0.4277–0.4389 deep; long coefficients are 0.1361–0.2399, 0.1542–0.1685 and
0.1009–0.1666 respectively. The complete Gram matrices, ranks, conditioning,
weights and fold coefficients are retained. Longer-history coefficients are
less stable than recent-history coefficients; no lag is interpreted as a transit
time or a causal pathway.

For constant layer anomaly T_c and zero PCs, the equilibrium incoming prediction
is `(a1+aL)*T_c`; sampled exchange is `lambda*(a1+aL−1)*T_c`.
The positive sums below one give positive incoming temperature for positive
histories, negative for negative histories and net exchange opposing either
constant anomaly. Z/A give no source at zero PCs and retain `−lambda*T_c`.
All 18 saved fold/closure cases give **exactly zero** source for zero PCs and
zero internal-reference history. These checks do not establish delayed coupled
stability, appropriate initialization or correct runtime anomaly-reference mapping.

## Relationships before closure fitting

Descriptive training-only current-PC removal uses all 120 training months;
production closure regressions instead use the eligible training counts above.
On each full 60-month held-out block, mean local contemporaneous base/layer r
is 0.7674 raw and 0.7788 after current-PC removal. Layer-leading-base r at
1/3/6/12 months is 0.4408/0.2186/0.1123/0.0454 raw and
0.3371/0.1551/0.0741/0.0183 after removal. Base-leading-layer counterparts are
0.3626/0.1216/0.0249/0.0047 raw and 0.2844/0.0946/0.0183/−0.0117 residual.
Recent association remains beyond the current-PC projection, while annual-lag
local associations are weak. Local correlations are distinguished from regional
mean correlations in the retained records. Shared mapped Argo errors and ocean/
atmosphere covariance preclude causal interpretation. Current/previous-PC signed,
absolute-local and regional correlations are retained by region and hemisphere.

## Matched held-out comparison

Equal 48-month fold averages, with ratios of averaged variances:

| Closure | Temperature MSE K² | Bias K | Tendency MSE K²/day² | Tendency gain vs Z | Source variance retention |
|---|---:|---:|---:|---:|---:|
| Z | 0.340577 | −0.002032 | 3.89663e−5 | 0% | 0% |
| A | 0.415196 | −0.013502 | 4.81536e−5 | −23.58% | 31.01% |
| M unconstrained | 0.241437 | −0.003530 | 3.35970e−5 | +13.78% | 20.89% |
| M constrained | 0.241437 | −0.003530 | 3.35970e−5 | +13.78% | 20.89% |
| AM unconstrained | 0.300846 | −0.006146 | 4.19391e−5 | −7.63% | 41.85% |
| AM constrained | 0.300846 | −0.006146 | 4.19391e−5 | −7.63% | 41.85% |

M improves temperature MSE by 29.11%, but only 13.78% in the physically applied
tendency metric. Its tendency gains are 10.33%, 9.53%, 18.81% by fold;
all major regional/H gains are positive in every fold. Aggregate gains are
13.18% North Atlantic, 20.98% North Pacific, 17.54% South Atlantic,
5.86% Southern Indian; shallow/middle/deep gains are 22.96%/12.87%/14.31%.
Local-season gains are also positive in every fold, from 1.87% to 21.44%.
Incoming-transport-weighted M temperature MSE is 0.430760 K² versus Z 0.526479;
physical-volume-weighted MSE is 0.221556 versus 0.307837 K². These denominators
and units are distinct, not interchangeable skill scores.

Target local variance is 0.266436 K². M predicts 0.055665 K², with mean local
lag1=0.5461 versus target 0.4722. Leading EOF energy/fraction is
0.008884 K²/15.94%, versus target 0.027596 K²/10.33%; these are averaged
within-fold statistics, not an EOF of concatenated predictions. At 200–400 km,
M/target pair correlations are 0.517/0.378 North Atlantic, 0.603/0.484 North
Pacific, 0.520/0.382 South Atlantic and 0.446/0.362 Southern Indian. Its source
is too spatially coherent, despite much smaller absolute variance.

Three-month-mean M/target local variances are 0.033235/0.147290 K²; annual
values 0.015281/0.053552 K². Low-frequency amplitude remains underrepresented.
Regional-mean variance/persistence, full within-fold EOF energies and distance/
direction-binned pair statistics are retained for prediction, target and residual.
Area-base sensitivity has mean local r≈0.9982 with the primary target and
RMS differences 0.02257/0.02534/0.02726 K across folds; no alternative target
is fitted to rescue a candidate.

## Generalized exchange and unresolved variability

All quantities here are sampled diagnostics on observed T: prescribed incoming
`86400*lambda*S_b_hat`, relaxation `−86400*lambda*T` and their sum O_hat.
They are not actual integrated process increments, V03-C quadratic allocations,
or a decomposition of model variance. Source prediction error and generalized
exchange prediction error coincide when the same observed T is supplied.

| Sampled exchange | Area-mean local variance K²/day² | Covariance with T, K²/day |
|---|---:|---:|
| Z | 2.59551e−5 | −0.00112461 |
| A | 3.52441e−5 | −0.00112267 |
| M constrained | 2.58614e−5 | −0.00094565 |
| AM constrained | 3.37575e−5 | −0.00095027 |
| Observed-field generalized exchange | 4.37540e−6 | +0.00004427 |

M reduces exchange variance by only **0.36%** from Z and retains its strongly
negative layer covariance, failing to recover the observed cancellation that
motivated V04-B. The observed covariance's small positive sign is a sampled
relationship, not proof of physical energy production. M incoming/relaxation
covariance is −3.47919e−6 K²/day²; its incoming covariance with turbulent/Ekman
heating is −1.83747e−7/−5.64460e−8 K²/day². Its generalized covariances with
those sources are −5.18003e−7/−3.12201e−7, versus observed generalized
−3.18863e−7/−1.72676e−7. Signed cross terms are retained; no independence
or sum-of-variances shortcut is used.

M residual local lag1 is 0.1457/0.1646/0.1679 across folds, with leading residual
EOF energy/fraction 0.009938 K²/4.39% on average. At 200–400 km residual
correlations remain 0.291/0.370/0.331/0.294 in the four basins. The first-fold
mean residual/current-layer r is 0.596; signed residual/recent and long-history
r are −0.0155/−0.0198, while absolute-local means remain 0.193/0.162.
Small spatially signed averages therefore do not imply local independence.
Across folds/modes, area-mean signed residual/current-PC r ranges approximately
−0.035 to +0.040 north and −0.028 to +0.025 south; mean absolute local r is
0.118 in both hemispheres. Seasonal variances and geographical residual maps,
all PC modes, history/current-T covariance and regional diagnostics are retained.
The remaining variability combines unresolved ocean processes, atmospheric
reconstruction limitations and mapped observation error. It is not established
independent Gaussian white noise. It could motivate later joint atmospheric/
subsurface residual assessment, without fitting or generating such a process here.

## Limited model-history substitution

Use the existing V04-B common-grid endpoint products, labeled with their
associated February 2008–January 2013 integration months. Strictly eligible
windows permit **37 targets, January 2010–January 2013, only in the middle
held-out fold**; other folds have zero supported targets. Month-end model
states are not identical temporal averages to mapped monthly observations.
Apply held-out coefficients without refitting.

Subtract the identical observational training-only calendar-reference offset
from original-reference observed and supplied model anomalies, using the saved
O01-T original climatology. No model/test-period mean is estimated and no
variance scaling is used. The original model anomaly origin cannot be certified
as an absolute observed layer climatology: this nominal alignment is an explicit
limitation of the offline check, not a future runtime prescription.

| M predictor history, same 37 months | Predicted incoming temperature local variance K² | Mean local lag1 |
|---|---:|---:|
| Observed | 0.055937 | 0.5239 |
| B0 | 0.013880 | 0.7260 |
| B1 | 0.017602 | 0.7564 |

B0/B1 incoming-tendency RMS is 0.001302/0.001738 K/day. Keeping the same
B0 current-layer counterpart, incoming/T covariance changes from 2.84416e−5
with observed history to 4.76464e−5 K²/day with B0 history. Its covariance with
turbulent forcing changes from −2.82318e−7 to +2.85179e−8 K²/day².
The full same-counterpart signed covariance ledger is retained for both models.
A is exactly unchanged by substitution, as expected. B1 history already responds
to prescribed observed subsurface anomalies; it is not independent validation.
Weaker and more persistent model-generated predictors make observational MSE
gain insufficient to establish a self-consistent memory closure. This sensitivity
supports, but is not the sole basis of, the decision.

## Decision, retention and verification

M's reproducible gain and benign constant-history signs are demonstrated.
Its poor generalized-exchange covariance, excess source coherence and the
persistence/amplitude shift with model predictors remain material limitations.
A and AM add local PC complexity without held-out tendency value. Accordingly,
**retain Z for the initial self-contained stochastic model and proceed to V05
under subsequent authorization**, documenting the missing source. No alternate
lag search, replacement architecture or extra sensitivity is started. Any later
dynamical memory experiment requires separate native mapping, delay-history
initialization, reference alignment, stability and physical-budget checks.

Products are in [the study directory](../runs/scientific_analysis/v04c_statistical_subsurface_memory/):
compressed float64 fold coefficients and diagnostic maps; exact fold/lag dates;
prefit relationships; held-out/seasonal/annual statistics; residual PC/history
diagnostics; model substitution; area-base sensitivity; zero/sign checks; and
three figure families (relationships, source/exchange comparison, residual/
coefficient structure). No raw data, existing trajectories, native geometry or
full reconstructed forcing cubes are duplicated. The separate pause checkpoint
and its original logs/draft snapshots remain unchanged.

Preflight estimated 120–480 s, 1.8 GB peak RSS and <145 MB incremental output.
Actual processing took **61.851 s**, peak RSS **1,594,834,944 bytes**;
analysis-stage output was 48,146,945 bytes. Final products, figures, logs, source
archives and seals occupy approximately 49 MB, below both the declared cap
and the requested 150 MB target; read-only verification reports the exact size.

**36 relevant tests pass**, including 12 memory tests for actual contiguous
lags, withheld-climate/history isolation, joint weighted regression, exact
constraints versus independent optimization, non-clipping, deficient-history
disclosure, weights/units, missing support, exchange signs and zero response.
Repository-wide Ruff lint and formatting pass (329 files). No runtime numerical
solver or frontend code changes require new integration/browser tests.

Independent saved-coefficient reconstruction checks all 18 fold/closure cases,
constraints, dates, physical tendency scaling and diagnostic MSE maps; maximum
MSE reassembly difference is exactly zero. The original V04-B verification
passed before preparation; final read-only preservation checks all 27,869
inherited records, original external inputs, execution/publication source archives,
new seals and the prior V04-B chain, including its archived original runtime
sources. Globetest Git state and ignore rule remain unchanged. Original
acceptance decisions, failed/partial attempts and historical manifests are not
rewritten. Only source, tests, configuration and this report are published using
explicit paths; generated scientific data remain ignored.
