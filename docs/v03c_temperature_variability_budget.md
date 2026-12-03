# V03-C — Temperature variability budget and ocean-response diagnosis

**The controls already have too little variance, excessive persistence and
concentrated/coherent variability.** Circulation, paired exchange and associated
boundary treatment reduce variance further, but also modestly reduce persistence,
EOF concentration and coherence. They do not create those excesses from an
otherwise satisfactory control. Annual24 preserves this relationship.

This is an offline diagnosis of the accepted [V02-R annual12](v02r_fixed_layer_baseline.md)
and [V03-B2 annual24](v03b2_expanded_annual_forcing.md) full models and their respective
fresh no-advection/no-obduction boundary controls. The controls retain turbulent
forcing, anomalous Ekman heating, surface damping and horizontal diffusion.
Their difference from the full models measures the combined influence of
circulation, paired exchange and associated artificial boundary treatment;
it does not isolate advection and obduction individually.

Annual24 remains an opt-in candidate for subsequent controlled experiments;
V02-R remains the original accepted reference. The [V03-B seasonal rejection](v03b_expanded_seasonal_forcing.md),
original physical/numerical acceptance records and all failed/partial evidence
remain unchanged. No integration, forcing fit, stochastic generator, parameter
change, default promotion or Cesium publication occurs here.

## Full model versus matched control

All statistics below use the identical O02 common support and population
normalization. EOF5 is the first five EOFs' combined fraction; projected variance
is the first five modes of the original pooled observed basis. Local ACF1 is the
area mean of cellwise lag-1 correlations; regional ACF1 is the correlation of
the area-mean time series, a different statistic.

| Trajectory | Local variance K² | EOF5 | Local ACF1 | Regional ACF1 | Observed-basis projected K² |
|---|---:|---:|---:|---:|---:|
| V02-R annual12 full | 0.031961 | 77.22% | 0.8081 | 0.8011 | 0.004924 |
| Annual12 control | 0.046159 | 82.89% | 0.8501 | 0.8698 | 0.005623 |
| V03-B2 annual24 full | 0.044641 | 73.74% | 0.8093 | 0.8343 | 0.006141 |
| Annual24 control | 0.066271 | 80.68% | 0.8529 | 0.9054 | 0.007529 |
| Argo A | 0.181189 | 35.94% | 0.5759 | 0.8269 | 0.031875 |
| Argo B | 0.221601 | 38.16% | 0.5959 | 0.9037 | 0.060113 |

The full/control local variance reduction is **30.76% annual12 and 32.64%
annual24**. Annual24 increases control variance by 43.57%, compared with 39.67%
in the full model. Even annual24 control supplies only 36.58%/29.91% of Argo A/B
variance; removing transport/exchange together is insufficient to explain or
repair the overall deficit. Regional-mean variance, anomaly distributions,
all 12 local/regional ACF lags, absolute EOF eigenvalues and basis projections
are retained in [statistics.json](../runs/scientific_analysis/v03c_temperature_variability_budget/verified_analysis/statistics.json).

| Region | Annual12 full/control K² | Reduction | Annual24 full/control K² | Reduction |
|---|---:|---:|---:|---:|
| North Atlantic | 0.040745 / 0.082932 | 50.87% | 0.064262 / 0.138823 | 53.71% |
| North Pacific | 0.064447 / 0.076785 | 16.07% | 0.084648 / 0.103838 | 18.48% |
| South Atlantic | 0.016914 / 0.022657 | 25.35% | 0.021865 / 0.030601 | 28.55% |
| Southern Indian Ocean | 0.026659 / 0.042546 | 37.34% | 0.035862 / 0.057797 | 37.95% |
| H <50 m | 0.081525 / 0.117470 | 30.60% | 0.126211 / 0.190577 | 33.77% |
| H 50–150 m | 0.033908 / 0.047220 | 28.19% | 0.048522 / 0.069813 | 30.50% |
| H ≥150 m | 0.021070 / 0.035271 | 40.26% | 0.024855 / 0.042642 | 41.71% |

At 400–800 km the annual24 full/control correlations are 0.755/0.771 North
Atlantic,0.785/0.803 North Pacific,0.795/0.817 South Atlantic and0.804/0.829
Southern Indian Ocean. All exceed the original Argo ranges (approximately
0.33–0.51 across these basins). Transport/exchange modestly reduces coherence
in these bins; neither it nor the forcing upgrade removes the excess.

Deep-H annual24 control variance 0.042642 K² remains far below Argo A/B's
0.159940/0.204295 K². Shallow annual24 control 0.190577 K² lies between
Argo A/B's0.179761/0.239196 K²; the full shallow model drops to 0.126211 K².
The deep deficit is already substantial before transport acts and becomes
larger afterward. Its control lag1 is 0.8934 versus 0.8414 in the full model;
in shallow cells the corresponding values are 0.8080/0.7823.

## Process findings

The following are cumulative **zero-reference, common-footprint, area-weighted
endpoint allocations**, K² over 60 intervals. They do not sum to the temporal
variance table above. They sum to half the final endpoint's spatial mean T²,
because the original initial state is zero.

| Process | Annual12 full | Annual12 control | Annual24 full | Annual24 control |
|---|---:|---:|---:|---:|
| Turbulent forcing | +0.271467 | +0.297924 | +0.406028 | +0.452446 |
| Anomalous Ekman heating | +0.180312 | +0.207564 | +0.223659 | +0.264145 |
| Surface damping | −0.265607 | −0.420646 | −0.375633 | −0.606601 |
| Mean advection | +0.015466 | 0 | +0.018419 | 0 |
| Paired vertical exchange | −0.151194 | 0 | −0.206204 | 0 |
| Horizontal diffusion | −0.033762 | −0.051900 | −0.049168 | −0.076094 |
| Closure residual | 5.17e−16 | −2.47e−15 | 3.92e−16 | −3.71e−15 |
| Endpoint change | +0.016683 | +0.032941 | +0.017100 | +0.033896 |

Atmospheric and Ekman terms reinforce endpoint anomalies in the cumulative
net; damping, paired exchange and diffusion weaken them. **Mean advection is
net positive here**, while containing both local signs; it cannot be described
as a local damping term. In annual24 the advective positive and negative sums
are+0.149709/−0.131290 K²; diffusion+0.037385/−0.086553 K². Surface damping has
a small positive monthly allocation+1.08e−6 K² and a negative−0.375634 K²;
vertical exchange+1.42e−5/−0.206218 K². These signs are retained, not clipped
or interpreted as violations of continuous dissipation.

The fixed-temporal-mean annual24 full allocations are respectively+0.336192,
+0.177112,−0.297261,+0.015525,−0.175647,−0.041630 K² (residual−3.44e−17).
The same broad source/sink relationship persists about the fixed mean, but
individual allocations differ; their sum is the change of centred endpoint
quadratic measure, not an attribution of mean temporal variance.

On the **physical computational grid**, annual24 area-weighted allocations are
+0.430547,+0.221111,−0.399442,+0.033344,−0.200249,−0.067892 K²; volume-weighted
values are+0.280358,+0.163002,−0.244185,+0.017947,−0.160882,−0.043191 K².
They close to 0.017418/0.013048 K² respectively, distinct from the aggregated
footprint result. Original integrated physical heat and boundary-exchange
ledgers remain available through the unchanged
[V03-B2 combined reference budgets](../runs/scientific_analysis/v03b2_expanded_annual_forcing/response/physical_budgets.json);
the quadratic allocations do not replace their J-valued balances.

Annual24 common deep-H vertical allocation is−0.147484 K² versus damping
−0.092643 and diffusion−0.016431; advection is approximately+0.0000745.
In shallow H, damping−2.022231 exceeds vertical exchange−0.829474 and
diffusion−0.239548, with much larger sources. These are descriptive budgets
along different states, not isolated dynamical effects. Annual24's greater
forcing increases sources and compensating sinks without changing the basic
relationships. Calendar DJF/MAM/JJA/SON sums, monthly evolution, cumulative maps
and both signs are saved separately; seasons refer to integration months in
both hemispheres, not local winter labels.

## Diagnosis and one subsequent experiment

Common-footprint area-mean surface relaxation times are 126.4,293.7 and698.8
days across shallow/middle/deep H; adding the applied positive exchange rate
gives 102.9,220.5 and351.2 days. The controls have no finite exchange relaxation
time. Positive exchange exists on 87.35% of common area; the conditional mean
of its inverse has a long slow-rate tail and must not be combined algebraically
with these area-mean surface times. Average the local combined times themselves.

Combined forcing tendency variances in annual24 are 8.928e−5,2.088e−5 and
8.049e−6 K²/day² across those bins, compared with 6.173e−5,1.464e−5 and
6.905e−6 in annual12. Deep H therefore combines weaker temperature forcing
with long thermal memory. This is consistent with low amplitude/high
persistence, not proof that changing H alone would fix them. The annual24
spatial association of log combined timescale with lag1 is+0.315 overall,
while its correlation with local variance is−0.147; these are descriptive
relationships with shared H/geography, not independent causal estimates.

The controls' high persistence/coherence, [V03-A](v03a_atmospheric_forcing_characterization.md)'s
coherent low-rank atmospheric forcing, fixed-H long surface times and retained
diffusive smoothing are plausible contributors. The inherited circulation/context
diagnostics and κ=1000 m²/s conservative fixed-depth operator are unchanged.
No advection-as-damping approximation or assumed continuous dissipative sign
is needed. Exchange is a substantial quadratic sink, especially deep, but
the existing combined comparison also shortens persistence; weakening exchange
cannot be assumed to improve both problems.

**Recommend one subsequent annual24 zero-horizontal-diffusion limiting-case
sensitivity**, with a fresh consistently matched boundary control and all other
settings retained. This would test whether the retained smoothing materially
contributes to excessive coherence/EOF concentration and variance loss while
keeping circulation and paired exchange present. κ=0 is an operator-removal
diagnostic, not an Argo-tuned parameter choice or a proposed default. It requires
separate authorization and original numerical/physical acceptance checks;
there is no prediction that all metrics, especially deep-H variance or
persistence, must improve. No such integration was executed here.

Unresolved causes include forcing's missing spatial complexity, fixed-depth
thermal response, the zero-anomaly incoming subsurface assumption, artificial
boundaries and unresolved transport/mixing. Monthly endpoints cannot resolve
within-month energy interactions or establish unique causal allocations. Five
years and nonsimultaneous Argo samples limit persistence and EOF inference.

## Inputs and estimators

The [offline driver](../experiments/diagnose_v03c_variability.py) reads accepted
float64 monthly endpoints and **actual integrated operator increments**, saved
as interval-mean K/day. Multiply these by each exact real-calendar duration
(including February 1980's 29 days) to obtain K. February 1979–January 1984
contains 60 intervals and 61 states from 1 February 1979 to 1 February 1984.
Initialization is excluded from the 60-endpoint statistics. Saved state
timestamps are checked against completed integration months, not treated as
monthly mean temperatures.

The original V02-R accepted-path resolver retains the northern May 1979
replacement; V03-B2's explicit case recovery plan selects southern October 1980.
The accepted path index is retained in
[accepted_sources.json](../runs/scientific_analysis/v03c_temperature_variability_budget/verified_analysis/accepted_sources.json).
Original failed attempts and numerical-verification trajectories are neither
substituted nor rewritten. The two existing full-model common-footprint arrays
are independently reproduced from the accepted endpoints and checked.

Use [O02](o02_statistical_evaluation.md)'s unchanged sparse physical-volume
observation operator, 22,052 common footprints, active-overlap area weights,
seven regional definitions, population 1/N local temporal variance, pairwise
Pearson lag correlations, leading EOF estimators, saved observational bases
and identical fixed spatial pairs. Argo A/B and sampling-range statistics are
reused by reference; neither the observational record nor bases are copied or
re-estimated. As in O02, these are different historical samples, not simultaneous
hindcast comparisons. `Global` means the combined common extratropics.

## Exact finite-interval allocation

For each physical computational cell and actual interval,

\[
 T_1-T_0=\sum_p\Delta T_p+r,
 \qquad
 \frac{T_1^2-T_0^2}{2}
 =\frac{T_1+T_0}{2}\left(\sum_p\Delta T_p+r\right).
\]

Keep turbulent forcing, anomalous Ekman heating, surface damping, mean
advection, paired vertical exchange, horizontal diffusion and saved numerical
closure residual separately. Independently check the original state identity
with its existing absolute 2e−13 K/relative 1e−5 comparison tolerance; retain
the original residual rather than redefining it to force closure. All native
cap-projection fields are checked separately. Quadratic closure is checked
cellwise and after spatial and temporal summation.

Repeat using U=T−μ, where μ is each trajectory's fixed local mean of its own
60 completed endpoints. U's initial state is −μ; the physical increments do
not change. This is a budget of **the evolution of centred fluctuations**.
Its cumulative sum equals an endpoint difference, not a decomposition of the
time-averaged local temporal variance \(N^{-1}\sum_t(T_t-\mu)^2\).

For weights W=A or W=AH, normalized quadratic measure is
\(Q_W=\sum_iW_iT_i^2/(2\sum_iW_i)\), in K². Corresponding unnormalized
integrals have units K² m² or K² m³. Physical-volume-weighted quadratic
temperature is **not physical heat content**, whose anomaly is linear in T
and has units J after multiplication by ρcp. Saved group normalizations permit
either integral to be recovered without duplicating geometry.

Physical-grid diagnostics use the original 0.5° computational geometry, packed
on active cells; they are not native 0.25° input-grid quantities. Common-footprint
diagnostics first apply the linear observation operator to **both states and
each increment/residual**, then form quadratic products. Squaring and spatial
aggregation do not commute. Both supports have separate area and volume
normalizations. Common volumes are the original sparse row-volume sums.

Monthly, calendar-season summed, cumulative, regional and H-bin summaries retain
positive and negative cell allocations separately, as well as their net. H bins
are <50 m, 50–150 m and ≥150 m. Cumulative process maps are retained on both
supports. This is an **endpoint-based discrete allocation**, not exact
instantaneous process variance production. Monthly aggregation can conceal
within-month cancellation and process interactions. In particular, a monthly
midpoint allocation for damping or diffusion need not obey a continuous
instantaneous dissipative sign property. No sign correction is applied.

## Physical timescales

Use unchanged ρ=1025 kg/m³, cp=3990 J/(kg K),
γ=16.072239642825945 W/(m² K), geographically varying fixed H and applied E3
obduction rate λ. Surface τ=ρcpH/γ, positive-exchange τ=1/λ; absent exchange
has no finite corresponding relaxation time (saved as NaN). Descriptive combined
τ=(γ/(ρcpH)+λ)⁻¹ is a sum-of-local-rates diagnostic. It is not the full model's
exact decorrelation time and does not interpret advection as local damping.

For common-footprint context, volume-average the local rates first and invert;
this is an effective uniform-within-footprint relaxation diagnostic. Native
computational rate inverses are retained independently. Actual combined
atmospheric/Ekman monthly interval-mean forcing variability is calculated from
the saved increments, including their covariance by summing before taking
variance. Spatial correlations of log timescale with local variance, lag-1
correlation and forcing variance are descriptive associations, not causal fits.

## Retention and reproduction

Products are in [the verified analysis directory](../runs/scientific_analysis/v03c_temperature_variability_budget/verified_analysis/).
Before processing, record a 140 MB upper scientific-output estimate, 120–360 s
runtime estimate, 1.5 GB peak-memory estimate and actual filesystem free bytes.
The [M01 guidance](m01_storage_cleanup_completion.md) is followed: reuse trajectories,
geometry, atmospheric products and Argo by reference; retain compact maps,
ledgers and three focused PNG/PDF figure families. No full reconstructed forcing
cube, copied trajectory, internal solver stages or new automatic retention
system is saved. Large/generated files remain ignored by Git.

```sh
OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 .venv/bin/python experiments/diagnose_v03c_variability.py analyze
# Run analyze once only into a new output directory. Existing evidence is refused.
.venv/bin/python experiments/diagnose_v03c_variability.py finalize
.venv/bin/python experiments/diagnose_v03c_variability.py verify
```

Execution sources and publication sources are separately archived. The inherited
preservation chain retains original baseline, Paint Drops, S/N/O experiments,
raw/processed inputs, pinned packages and original numerical evidence.
V03-B2's two explicitly declared historical live-source extensions retain their
original archived bytes and unchanged historical manifests; no new historical
source discrepancy is suppressed here. New products receive their own seal.

## Verification and measured cost

All 480 accepted hemisphere/month cases are read without integration. Maximum
independent state-update identity error is 8.88e−16 K; maximum cellwise quadratic
identity error is 9.77e−15 K², including both references and supports. Largest
explicit saved residual increment is 1.88e−11 K; it is retained, not confused
with the much smaller independent identity error. Regional/cumulative endpoint
closure also passes on both area/volume normalizations.

The first offline attempt stopped because a new diagnostic assertion wrongly
required exactly zero native cap projection. The largest original saved
interval mean is 6.31e−16 K/day; largest corresponding monthly increment is
1.89e−14 K. The existing implementation already includes this representation
projection in diffusion redistribution. The diagnostic was corrected to record
it without double counting. The stopped log, original execution sources and
diagnosis remain unchanged at the output root; completed products use the
independent verified subdirectory. No physical/numerical guard was changed.
Finalization additionally seals both attempts and refuses existing source
archives/seals; its publication source differs from the execution snapshot only
by those preservation safeguards.

The completed analysis pass takes **250.63 s**, including its before/after
read-only preservation hashing. Before the final publication archive/seal,
the entire V03-C directory occupies **80,908,646 apparent bytes** (80.91 MB),
including the stopped attempt. The verified-pass scientific/evidence subtotal
before its runtime receipt is 75,927,487 bytes; final receipts report the exact
post-seal total. This stays below the 140 MB estimate and 150 MB target. Available
filesystem bytes after analysis are 35,560,108,032; free-space changes can also
reflect unrelated concurrent activity and are not substituted for file totals.

Eight controlled quadratic-budget tests cover pure heating, linear damping,
closed diffusion between unequal-volume cells, simultaneous increments,
fixed-reference subtraction, explicit nonzero residual and linear aggregation
before products, plus absent-exchange timescale handling. The final full Python
suite passes **473 tests**; the sole warning is the existing Starlette/httpx
test-client deprecation. Ruff lint and formatting checks pass across 291 files.
The accepted V03-B2 read-only verifier passes before processing and is repeated
at sealing, checking its original preservation chain, external inputs and
unchanged sibling state. The new seal checks every generated diagnostic and
both source archives while retaining all historical execution fingerprints.

The work is an accepted **offline methodological diagnosis**, not observational
validation or a causal attribution of time-averaged variance. No next controlled
experiment has been started.
