# A11 · How much can five winters establish?

28 December 2026 · F14, independent audit E/H and Appendix 3 · **Outcome B**

The measured deficit is not an artefact of using different calendar operators.
The North Atlantic regional average retains much more variance than its spatial
departures, but even the direction of the regional variance error depends on
the selected years. Short records, unstable modes and repeated reuse change
what can be claimed about generalization and attribution. They do not invalidate
the original descriptive calculations. No historical implementation defect found.

[Historical dependencies and claims](../runs/a11/figures/history.pdf) ·
[Synthetic calibration and exact designs](../runs/a11/figures/calibration.pdf) ·
[Historical sensitivity](../runs/a11/figures/inference.pdf) ·
[Spatial modes](../runs/a11/figures/structure.pdf). PNG counterparts are beside
the PDFs. Ranges below are central 95% of the stated conditional draws, **not
confidence intervals**. Numbers shown rounded; linked ledgers control.

## Record, authorization and evidence

Clean main matched live origin/main at A10
`d4d6f504b2d05306e5b55dd8f6675867b88bee80`. This is the audit base, not
the historical integrator version. The [A10 receipt](../runs/a10/completion.json)
SHA-256 `ad28ac7dc71dae311efb71435f484e7e3e1c5a16bb660b92aea4e33a44c27d8e`
binds its executed products and authorized document transitions. Original audit
SHA-256 `4d107860b125379d95809caaa34f25387af9c2859f026ed4f88c15900ad3ccde`.
The [declaration and input manifest](../runs/a11/declaration.json)
`13bb38e27ffd9878dd99e2587c93ebca2d6052314bf9cb5aed2add4c3b46b539`
froze [design](../configs/a11.toml), free space (~191 GiB), predecessor
documents and 21,204 identities before new sensitivity work. Raw historical
inputs were not regenerated. Preserved A01b selection/cache checks, seals,
retirement exceptions and actual case definitions. L native bulk and F0 bulk
are not required; no new native L remap or dense B mean inferred. No external
data, retired repository, integration, retuning or production change.

### Replication and dependence (questions 1, 11–12)

The [machine-readable inventory](../configs/a11_evidence.json) joins case
overrides to family defaults and inclusive windows. Its evidence codes are
not the claim grades below. A = historical description, B = conditional
reconstruction, C = internal temporal holdout, E = methods. **No D, independent
external prediction**, identified. Five February–January years touch six
calendar years but supply only five observations of each phase. A (Feb 2008–
Jan 2013) and B (Feb 2013–Jan 2018) are disjoint, not independent climate
replications. Both sit inside the 132-month Jan 2008–Dec 2018 observed basis
and the 180-month Jan 2004–Dec 2018 mapped Roemmich–Gilson (RG) record.
L's 479 endpoints do not supply 479 matched observations. O02 compares
Feb 1979–Jan 1984 V02-R to later windows, not a contemporaneous forecast.

* [V03-B2 and A05](a05_atmospheric_basis_and_truncation.md): Annual24 uses
  realized pressure and full Jan 1979–Oct 2026 calibration, including the
  replay years. Pressure EOFs use training monthly hPa anomalies times
  √cos(latitude), poles zero, 20–90° by hemisphere, temporal Gram /(n−1),
  sample-unit PCs, largest absolute loading positive or aligned to stored
  signs. No local standardization. P72 held-out projections test response
  reconstruction given pressure, not prediction of future pressure. [V04-E](v04e_atmospheric_representation.md)
  F72 scores use realized heating (joint area-weighted tendency norm);
  held-out basis compression is not atmospheric prediction. F and J show
  why improving amplitude alone is not model selection evidence.
* [A05b](a05b_pressure_regularization.md) and [A05c](a05c_constrained_pressure_regularization.md)
  use inner whole-block selection within each four-block training set.
  Outer lengths 120/120/120/108/106, overlapping training, same evaluated
  periods across successive questions. Internal scores remain informative
  but nesting does not erase programme-level adaptation. [C](v04c_statistical_subsurface_memory.md)
  tests tendency using valid past histories and training references in three
  five-year folds (13.78% MSE reduction), not independent trajectory skill.
* B/D share dates, initial anomaly and forcing lineage within pairs. B1/D1
  prescribe donors from the same observational system and reference as the
  evaluation target. [A09](a09_donor_work.md) is not another realization.
  L changes prehistory. Q1 fixed the feasible region before Q3 comparison;
  neither a random region nor evidence of outcome shopping. ECCO ingests
  observational information including Argo; exact common profile weights
  unknown. A03, A06–A10 revisit existing fields or their budgets. A07
  cannot isolate feedback from covariance; A08's 179 gaps are not new years.
  These are disclosed dependencies, not by themselves leakage. The complete
  exploratory search is unknown; no retroactive multiplicity adjustment.

## Calendars, support and baseline gates (2, 5–6)

[Baseline](../runs/a11/baseline.json) compared full-precision local, regional
and departure moments to A03 (absolute 10⁻¹²), O02 matching and projections
and A10 point metrics to retained products (scaled 10⁻¹⁰). Primary Q is
48–56°N, 45–30°W, fractional reference cut, 195 native ECCO columns to
120 common wet footprints or 90 complete. Retain within-footprint H-volume
for B and reference-volume for ECCO, then identical normalized wet areas.
Elsewhere use active overlap area of 22,052 common extratropical footprints,
not the entire ocean. Equal forcing-labelled months. O01-T mapped fixed-layer
potential temperature is neither SST nor a point truth. B proxy uses two
dense months and 58 endpoint trapezoids; ECCO mean is monthly THETA.
Completed endpoints exclude initialization; work retains both boundaries.

|Record and convention|Area mean local variance K²|Regional mean K²|Departure K²|
|---|---:|---:|---:|
|Q120 RG, own five-year calendar|.432469|.094125|.338343|
|B proxy, same|.094083|.075730|.018353|
|ECCO mean, same|.161218|.110589|.050629|
|B / ECCO endpoints, same|.101447 / .168642|.081157 / .116257|.020290 / .052385|
|A B0 / RG, supplied then centred|.042920 / .181189|.000598 / .001026|.042322 / .180163|
|180 L0 / RG, supplied then centred|.051237 / .205962|.000358 / .004770|.050878 / .201192|

For normalized fixed areas w, local = Σw Var(X), regional = Var(ΣwX),
departure = Σw Var(X−ΣwX); cross terms vanish. Divide by N, not N−1.
For phase design Z, training selection S (possibly repeated), residual maker
C = I − Z[(SZ)ᵀSZ]⁻¹(SZ)ᵀS. For evaluation selector R and optional
time-centering M, T=MRC gives expected residual sum of squares
tr(TΣTᵀ)+‖Tμ‖². This covers unequal phase counts, overlap and dependence.
Known deterministic season removal loses no stochastic power before further
centering. For n independent equal-variance samples of one phase, the
centering projector has trace n−1: population variance retains 4/5, 9/10,
14/15 at five, ten, fifteen years. Dividing by n−1 instead targets iid
variance; for pooled iid phases the residual degrees are N−12, not N−1.
An independent m-year reference instead gives σ²(1+1/m) before centering;
overlap subtracts twice the covariance with the estimate. Same-phase iid
residual correlation is −1/(n−1). No universal historical inflation factor.

[Calendar ledger](../runs/a11/calendar.csv) separates time centering from
additional own-phase fits. Absolute Q temperatures enter only through anomaly
formation. Supplied B / 15-year RG → common five-year fit reduces the A
local gap .13827→.1234 K² (about 11%); retention .237→.246. L .249→.246
as in [A03](a03_spatial_temporal_variability.md): RG already has this fit.
With exact A months excluded from the RG reference, A RG becomes .2032,
B0 remains .04292; no extra disjoint B0 or ECCO history exists. L and RG
with complementary ten-year references retain .250/.225/.212 in successive
disjoint five-year blocks. These changing gaps include reference noise.

Q proxy vs RG: supplied → own → RG complement (B supplied), local gaps
.397/.338/.474 K², departure retention .0503/.0542/.0427. Own vs supplied
reduces adjacent increment variance .680→.554 for RG and .0213→.0191 for
proxy; lag 12 shifts −.204→−.332 and −.231→−.307. ECCO mean own lag 12
−.436, increment variance .0359 K²; its fixed reference below is the same
A fit, not a longer climatology. Negative recurrence is not a physical
reversal test. These are operator contrasts, not error partitions.

Hemispheric restriction (omit the opposite hemisphere) gives B retention
.326 north/.168 south; shallow/intermediate/deep .506/.258/.136, supported
interior .221, Gulf Stream .319, Kuroshio .092. Connected A03 1°→4°
aggregation loses .0020 vs .0722 K² for B vs RG, leaving .0403 vs .1080
above the regional mean. The regional variance itself includes all pair
covariances. Subannual (>1 cycle/year, equal-month one-sided power, Nyquist
once) B .0091 vs .0955, L .0090 vs .0956. [A06](a06_observational_uncertainty.md)
mapping and kernel limits still apply: these are differences from the
mapped product, not identified missing ocean variance. No independent
cell draws or universal spatial length assumed.

## Exact conditional laws (3–7)

[Orders](../runs/a11/orders.csv) → [vectors](../runs/a11/vectors.csv)
→ [draws](../runs/a11/draws.csv) → [ranges](../runs/a11/ranges.csv).
Read year strings as text, 0 = Feb 2008 year. Five independent uniform
starts, or three circular pairs truncated after five years, jointly for all
products. Matched multiplicities to original code. Means, intact work,
covariance Grams and original-pair weighted lags depend only on counts;
chronological lags, detrending or spectra of invented joins would not.
No such joins used.

|Width|Ordered / vectors|Mean distinct|All five|Max repeats|Mean 1/Σp²|
|---|---:|---:|---:|---:|---:|
|1|3125 / 126|3.3616|120|5|2.972|
|2|125 / 51|3.5600|10|3|3.228|

Let p be counts/5, H=I−11ᵀ/5, P a circular shift, B=H+PH.
Refitted variance per phase is xᵀ[diag(p)−ppᵀ]x. Its expected matrix is
H/5−Cov(p). Singles have Cov(p)=5H/125, hence exactly **.8 times the
empirical population variance**, conditional on any original values. For
two pairs plus one single, independence of starts gives (2BᵀB+H)/125
instead. [Direct enumeration vs Gram traces](../runs/a11/identities.csv)
gives two-year local factors .851/.839/.853 (RG/proxy/ECCO mean), regional
.888/.838/.877. Linearity includes fixed spatial transformations and signed
gaps. The Q120 local gap .33839 averages .27071 or .28905 respectively.
The first .8 loss against iid truth and second .8 against fitted data have
different targets; together .64 in expectation, not a correction prescription.

Refitted single-year point → conditional mean: proxy retention .218→.220,
pooled correlation .268→.262, RG-on-proxy slope .575→.580, RG leading
eigenvalue .11315→.10153, mean absolute centred error .455→.397.
Absolute local gap happens to scale by .8 without sign reversals; a
zero-gap counterexample averages .329 absolute. Positive ECCO ocean work
.01803→.01427, signed negative normalized work −.00320→−.00310/day.
Net contrast nearly scales here but no general nonlinear or boundary identity.
Five single-year refits repeat just one original year: zero completed
variance, not five valid ratios. Retain zero variances, condition undefined
scores on finite draws, report invalid multiplicity per metric. An original
start can still have exposure. Fixed fits keep the full phase reference;
variance still subtracts the draw's temporal mean.

Q120 proxy refit local/regional/departure retention .218/.805/.054,
ranges .055–.478/.283–1.664/.014–.112; fixed .069–.363/.387–1.091/
.017–.092. Two-year refit regional .251–1.163. Departure contributes
.946 of the gap (.791–1.165; >1 when regional overshoots); Q90 .935
(.778–1.153). [Checks](../runs/a11/checks.json): share always >.5 where
defined, regional retention always larger, but closer to unity in 99.04%
rather than all valid one-year refits. Q90 departure retention .051 proxy,
.124 ECCO vs .150 ECCO Q120 (.104–.239). No precise regional calibration.

### A10 paired ledger

Reused [paired heat–volume accounting](a10_ecco_pairing.md), not raw
reference-dependent component work. Subtract selected completed endpoint
phase means, including cyclic prior January at the initial boundary. Fit
each increment as phase total / total duration times actual interval
seconds (including 29-day Feb 2008 and 2012); compare equal increments.
Add fitted sum minus cyclic state-reference change, keeping numerical
or residual corrections. For equal fits February mismatch averages selected
year-end minus year-start states: (final−initial)/5 for intact consecutive
years only. Isolated repeats break cancellation. A10's 99.997% February
bound share (14.20% initial alone) is not a reason to drop February.
Absolute correction work uses midpoint × each correction before summing
absolute values; margin = ECCO minus B minus both bounds. Negative work
is signed; divide by each system's mean days × midpoint² exposure before
contrasting rates. Positive signed rate difference means stronger B removal.

|Local ECCO minus B0|Point|Fixed singles|Refitted singles|
|---|---:|---:|---:|
|Surface RMS K/interval|.04912|.03975 to .05953|.02780 to .05274|
|Ocean RMS K/interval|.01198|−.00578 to .03690|−.00866 to .03014|
|Net work K²/interval|.00862|.00276 to .01399|.00150 to .01240|
|Net margin|.00707|.00050 to .01286|−.06156 to .00707|
|Positive margin|.00888|.00547 to .01412|−.05671 to .00888|
|Negative rate margin /day|.00112|.00082 to .00270|−.02737 to .00112|

Original net +.002753 vs −.005864; surface RMS .148318 vs .099195.
Regional refit surface +.03749 (.01440–.04490), ocean −.00347
(−.01905–.01572), net margin −.05714 to .00362. Q90 local net margin
−.07390 to .00618. Two-year Q120 local refit −.03223 to .00707.
Positive local margin mass .993 fixed vs .266 refit (not posterior odds).
[Omissions and held years](../runs/a11/influence.csv): four-year fits
score −.00637 to .00480 on retained years; scoring only the excluded
year −.04038 to .01872, including negative Feb 2011 year even with equal
increments (−.04034). Fixed measures reweighting conditional on a fitted
reference; refit adds large boundary variability interacting with the
sampled states. That interaction drives margin instability; no separation
into population physical and reference error. H1/H2 not established, H3
descriptive; A10 component amendment stands.

## Temporal replication and calibration (1, 4)

[O02](o02_statistical_evaluation.md) uses separate segment means, pairwise
Pearson, ≥3 finite pairs; not a common-denominator covariance ACF. Q3
weights original origins i with valid i+k, excludes either end touching an
explicitly omitted year, but bootstrap targets need not have been drawn.
The complete sensitivity also requires target-year presence, not a second
multiplicity. Never form differences from concatenated years. B proxy minus
RG mean local r₁ .390 (refit singles .264–.464 origin vs .304–.504 both);
r₁₂ .025 (−.310–.282 vs −.546–.199). Valid mass at 12 drops 3120→2790;
335 draws have no supported or usable comparison. Regional differences
.217 and .330 (both .066–.524 and −.261–.587). No general memory ordering:
even O02 regional lag six .116 trails RG .345/.697.

[Effective months](../runs/a11/effective.csv): Q1/Q3 use pair count n
divided by max(1,1+2Σ₁¹² rₓ(k)rᵧ(k)), rejecting nonpositive or nonfinite
raw denominators, area averaging valid cell values. This null-correlation
heuristic assumes independent stationary processes with estimable ACFs.
At Q120 proxy vs RG, 23.96 local average, 15.10 regional. Not degrees of
freedom for a map. An AR(1) mean approximation n(1−r)/(1+r) with regional
proxy r₁=.906 gives just ~3 months; annual anticorrelation violates that
simple extrapolation.

Instead compute nγ₀/[γ₀+2Σ(1−k/(K+1))γₖ] with biased autocovariances
of area-aggregated influence series, K=3/6/12. Use centred X, X², X²−Y²,
(X−Y)², standardized uv−r(u²+v²)/2 for local Pearson and paired squared
error difference against ECCO. For regional scores aggregate fields first.
At K=6 these give 13.2/20.1/20.2/23.2/30.8/18.9 months respectively
for the Q proxy comparison; regional variance gap ranges 27.6–45.1
across bandwidths. Negative dependence can give >n. These conditional
stationarity diagnostics ignore fitting uncertainty, are unstable at short
lengths and are not independent years, tests or a spatial multiplier.

### Controlled experiments only

[Coverage](../runs/a11/coverage.csv) uses seed 11402026, 2,000 independent
stationary unit Gaussian records per scenario; AR coefficient 0/.35/.85,
innovation correlation 0 or .65, model SD 1 or .5 with shared innovations.
Common random numbers across contrasts. Equal-month phase fits, exact five-year
laws or 499 joint draws per longer history per width. Monte Carlo SE
√[p(1−p)/2000] ≤.0112 pointwise (includes longer-record draw noise).
Not empirical calibration for the ocean.

|Months|Own-fit expected variance iid / strong|Mean refitted single-year centre iid / strong|Coverage iid / weak / strong|
|---|---|---|---|
|60|.800 / .749|.644 / .595|.245 / .280 / .390|
|120|.900 / .871|.809 / .780|.490 / .535 / .592|
|180|.933 / .913|.872 / .846|.636 / .661 / .686|

Five-year iid fixed coverage .492; two-year fixed/refit .431/.237. All
well below .90 even allowing two SE. Under strong persistence and shared
equal variance, apparent mean r=.625 and ratio SD=.596; one-year refit
gap falsely excludes zero below/above 6.10/5.95% (fixed 8.80/8.15%).
Independent equal iid realizations put the model above the target 49.85%
of the time. For true −.75 shared strong gap, refit detects a negative
sign 84.65%, wrong positive 0 observed, but covers truth just 44.5%.
Sign power and interval calibration differ. [Noise selection](../runs/a11/selection.csv)
(seed +2): first of eight independent weak-AR predictors r=.002, selected
best .228, fresh .005±.004 SE at 60 months. A demonstration, not an
estimated historical penalty.

## EOF sampling (8–10)

[Patterns](../runs/a11/patterns.csv): observations and trajectories as
above, time × cells, remove each cell's time mean, no pointwise
standardization, multiply by √w. Descending eigensystem of ZZᵀ/N;
right directions U have orthonormal rows in weighted coordinates, historical
K patterns divide by √w and multiply by √λ. PC sample values have population
SD one before physical scaling. Signs arbitrary. O02's five-by-five
Hungarian assignment maximizes absolute spatial Pearson after area-mean
removal; matched model→A indices 4,3,2,5,1 (absolute r .209/.234/.171/
.157/.317); B 4,3,1,2,5 (.218/.130/.237/.463/.185). Sign flips for
display only. Unrecentered geometry instead uses singular values s of UVᵀ,
angles arccos s, squared canonical correlations s², mean overlap and
distance √Σ(1−s²). Ranks 1/2/3/5/10 below numerical rank where available.
Cross variance is time-centred score variance summed over source directions.
Held capture and residual RMS use uncentred test energy after training-only
phase subtraction; the target's separately estimated EOFs enter similarity,
**not** training or reconstruction.

* Original model/A/B top-five fractions .772/.359/.382. Overlaps model–A
  .127, model–B .120, A–B .055. Jan 2008–Dec 2018 observed directions
  capture 15.41/17.59/27.13% respectively; the latter two overlap training.
* Independently phase-fit Jan 2004–Dec 2008, 2009–13, 2014–18. Within RG
  rank-five overlaps .066/.060/.070, L .229/.237/.275. L is more
  concentrated. Same-window supplied B0/B1/D0/D1 vs A .229/.304/.185/.217,
  L vs RG180 .344. B0 vs B1 .881. Q120 proxy/ECCO mean vs RG .524/.477;
  even first vs last 24 months ECCO mean .677 vs RG .388. These tiny
  training sets have only 12 residual dimensions; high ranks and small
  domains can give mechanical agreement. Global B0 bookends only .197.
* Complement bases exclude each full test block, including exact indices
  49:109 for A (not a single calendar block). Re-estimating phases cancels
  RG's supplied full-period reference. RG training → RG A/B0/L A rank-five
  projected variance about .00754/.00657/.00666 K², residual RMS .474/.218/
  .235 K. B0 uses supplied anomalies, only the basis is disjoint. In the
  ledger RG0–2/L0–2 are block labels, 3 is A; “other” swaps L and RG.
  Fitted model forcing and observational mapping are not thereby withheld.
* [Spatial controls](../runs/a11/spatial_null.csv), seed +1, 400 records
  per length, 24 equal sites, random orthogonal signals 2 and 1.95,
  residual SD .3 with correlation .5 per site step, temporal .35. At 60
  months shared rank-one overlap .494 but rank-two .939 (truth recovery
  .969); ordered vs matched two-mode r .636→.875. Even unrelated rank-five
  .244→.385 (uplift .141±.004 SE), overlap .354. Bounded-score SE ≤.025.
  Not a dimension-matched ocean null. Permutation and rotation matter, but
  weak global subspaces persist even without labels. Disjoint self-agreement
  is context, neither ceiling nor divisor. No identification or refutation
  of a particular physical mode from individual matches.

## Dissertation wording (13)

Grades: A exact record, B stable across available sensitivities with limited
transfer, C conditional/exploratory, D stronger claim unsupported, E defect
(none). A-window rows share five phase replicates and the dependencies above;
L/RG have fifteen, ERA 47–48 with five reused outer folds. Diagnostic-specific
replication is given above, not a single per-claim sample count. Year ranges
refer to Q, not transported to other domains. EOF tests address structure,
not the work or source budget.

|# · Original claim|Grade · defensible wording|Evidence|Limit|
|---|---|---|---|
|1 Local variance too low|B · B0 and L0 fall well below mapped RG|A/180 retain .237/.249; complement blocks .212–.250|Not every configuration (J overshoots); endpoint mismatch|
|2 Departure gap dominates|B · most Q proxy loss is spatial|.946 share; minimum >.67 across valid designs/supports|Area and domain specific|
|3 Regional mean reproduced|A · regional amplitude is closer in this record|.805 vs .218; .283–1.664 regional refits|Neither equality nor timing skill|
|4 Fast variability weak|B · particularly low above annual frequency|L .094 retention, own .091; A06 sensitivities|Mapping and sampling kernel unresolved|
|5 Deep deficits|B · H≥150 m strongly deficient|A .136; L .146; own fit same sign|Not an identified depth error|
|6 Excess persistence|B · local lag one higher here|A .794 vs .576; Q complete pairs retain sign|Not general annual or regional memory|
|7 Incoming water improves model|C · prescribed donors improve historical maps|B/D map r .243→.515/.265→.444; own fit improves temporal r|Shared RG; fast and connected recovery <4%, below A09 20% gates|
|8 Atmospheric improvement|C · richer coordinates recover source variance, not guaranteed transferable fields|A05 held combined gain 4.8075 points below 5; F72 conditional|Nested selection not a fresh test|
|9 ECCO departures low|B · matched ECCO mean also deficient|Q120/Q90 .150/.124; refit upper .239/.208|Shared observations and smoothing|
|10 Surface RMS larger|B · paired net surface contrast persists|Q120 +.0491 K; Q90 refit lower +.0229|Grouped terms, not causal forcing|
|11 Stronger ocean reinforcement|C · positive and net point contrasts only|Net +.00862; refit margin crosses zero|February reference interaction|
|12 Stronger B removal|C · signed normalized point contrast favours stronger B loss|−.00471 vs −.00320/day; refit lower margin −.02737|Exposure and corrections matter|
|13 Weak EOF agreement|C · weak global sample agreement, not a stable mode diagnosis|O02 .127/.120; disjoint RG .060–.070|Regional exceptions, optimized matching|
|14 Unique physical winner|D · none established|Amplitude, structure and persistence trade off|No independent external test or causal isolation|

## Decision, statistical design and preservation (14–15)

Retain historical descriptive evidence; amend population, skill and mechanism
language prospectively. For V05 freeze estimands, scales, minimum effects,
references, rank and candidate family before testing. Reserve truly unseen
time and where possible independent observations; if unavailable say internal
only. Block and buffer according to dependence, fit climates, EOFs, scaling,
response and selection inside training, preserve paired valid boundaries,
evaluate once outside selection, report matched self-controls, ensemble and
observational uncertainty separately. Demonstrate coverage for the intended
estimand and dependence before confidence claims. Do not select by best map.
V04-R follows audits before deferred V05. Preserve γ=16.072239642825945
W m⁻² K⁻¹ through replay; 16 only for future V05, not implemented.

**One recommendation: A12 / F09 low-frequency identifiability.** Whether
the retained durations separate slow forced variability, trends, initialization
and stochastic memory or support decadal claims remains unresolved. Not begun.

### Reproducibility

Use the accepted base with A11 sources added, original live documents until
verification, a fresh output namespace and the same authenticated local
dependencies. Never overwrite this execution. The declaration is exclusive.
Commands from root (time each with /usr/bin/time -l, capture distinct logs):

```sh
export PYTHONDONTWRITEBYTECODE=1 OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 MPLBACKEND=Agg MPLCONFIGDIR=$TMPDIR/a11mpl
py=.venv/bin/python
$py -Bu experiments/a11.py
$py -Bu experiments/baseline_a11.py
$py -Bu experiments/synthetic_a11.py bench
$py -Bu experiments/synthetic_a11.py full
$py -Bu experiments/patterns_a11.py bench
$py -Bu experiments/patterns_a11.py full
$py -Bu experiments/draws_a11.py
export SSTA_A11_HISTORY=1; export SSTA_A02B_HISTORY=1 SSTA_A02C_HISTORY=1 SSTA_A05_HISTORY=1 SSTA_A05B_HISTORY=1 SSTA_A05C_HISTORY=1 SSTA_A06_HISTORY=1 SSTA_A07_HISTORY=1 SSTA_A08_HISTORY=1 SSTA_A09_HISTORY=1 SSTA_A10_HISTORY=1; /usr/bin/time -l .venv/bin/python -B -m pytest -p no:cacheprovider -q tests/test_ecco*.py tests/test_{donor_work,argo_fixed_layer,argo_thermodynamics,paired_exchange,prescribed_subsurface,subsurface_anomaly,subsurface_memory,vertical_exchange_adequacy,transport_sampling,feedback_identification,surface_feedback,effective_surface_exchange,expanded_annual_forcing,expanded_forcing,forcing_characterization,forcing_representation,atmosphere_skill,pressure_ridge,constrained_pressure,unreconstructed_forcing,radiative_forcing,fixed_layer_baseline,fixed_layer_depth_audit,reference_integrity,wet_faces,connectivity_response,observation_uncertainty,observed_heat_budget,spatial_temporal,long_reference_analysis,transport_representativeness}.py tests/test_finite_record.py tests/test_variability.py
# Apply the three live amendments, record the scientific decision as below.
$py -Bu experiments/seal_a11.py verify
printf '%s\n' '{"finding":"F14","outcome":"B","claims":"BBABBBCCBBCCCD","next":"A12 F09 low-frequency identifiability, not begun","production_change":false,"external_validation":false}' > runs/a11/decision.json
$py -Bu experiments/plates_a11.py
$py -Bu experiments/check_a11.py
.venv/bin/ruff check --no-cache .
.venv/bin/ruff format --check --no-cache .
# After staging exact files, then after commit, push and clean live match:
$py -Bu experiments/seal_a11.py seal
# publication intervenes here
$py -Bu experiments/seal_a11.py complete
```

[Benchmark](../runs/a11/pattern_bench.log) reached the global and split
workload (64 s, 1.01 GB) before a reporting branch requested an unavailable
ECCO longer reference. Restricted the paired error diagnostic to common
fits; no fabricated series, no historical failure. Synthetic benchmark 2.59 s.
Full synthetic/pattern/draw/plot passes 92.67/92.86/37.22/40.91 s;
[recheck](../runs/a11/recheck.log) 111.67 s. [Regression](../runs/a11/regression.log)
345 passed, one Starlette deprecation, 108.81 s wall; peak measured RSS
1,342,832,640 bytes. About 13 MiB retained, within 4 GB/1 GB bounds.
[Final style](../runs/a11/allstyle.log) supersedes preliminary import-order
failure. All four renderings inspected. [Transitions](../runs/a11/transitions.json)
verify all inputs with exactly three authorized live-document changes;
[integrity](../runs/a11/integrity.json) binds staged source, outputs, sizes,
logs and [decision](../runs/a11/decision.json); [completion](../runs/a11/completion.json)
adds integrity identity, published commit and live verification. Generated
evidence remains local under the retention policy.
