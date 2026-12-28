# A12 · What can the historical record establish about slow variability?

29 December 2026 · F09 / E2 · **Outcome B**

The fixed-layer reference has too little mapped temperature variance at both
subannual and interannual periods. It retains a larger fraction at 1–7 years
than at shorter periods, **not** enough to reproduce the observed amplitude.
The 15-year comparison has just two bins above seven years in period. Neither
their sum nor the longer model-only record establishes decadal or interdecadal
skill. The results constrain interpretation, not the viability of the original
long-timescale research question.

[Records and power](../runs/a12/figures/historical.pdf) ·
[Deep sensitivity and persistence](../runs/a12/figures/sensitivity.pdf) ·
[Windows and thermal gain](../runs/a12/figures/windows.pdf) ·
[Statistical designs and claims](../runs/a12/figures/simulation.pdf).
PNG versions are alongside the PDFs. Historical values below are descriptive;
simulation probabilities condition on known statistical laws.

## Evidence and scope

Clean main matched remote A11 `2ae2532e193895b020a529c3be08263c3bfce631`,
not the historical solver version. [A11 receipt](../runs/a11/completion.json)
SHA-256 `b033c3537f5227e9faec2d3452c40be592999db57c565decc742c5c3e9785f1a`;
external audit `4d107860b125379d95809caaa34f25387af9c2859f026ed4f88c15900ad3ccde`.
The [frozen declaration](../runs/a12/declaration.json)
`c2a910cb022aa9ff5416638d7fe64b9945d5e57ea2fb81f0774954950f6e8041`
records 21,261 verified inputs, predecessor documents and free space
(~191 GiB). [Design](../configs/a12.toml) preceded sensitivities. Inherit
A11's transition chain, A01b corrected case/cache resolution, original
executed operators and exact retirement accounting. No restored bulk, retired
repository, acquisition, new ocean integration, generator or production edit.

The updated fixed-layer notes ask how stochastic forcing and mean circulation
shape long-timescale upper-ocean anomalies. H varies in space but is fixed at
late-winter depth: no seasonal entrainment term. [O01-T and O02](o02_statistical_evaluation.md)
compare mapped fixed-layer potential temperature, **not SST**, a seasonal
mixed layer or direct estimates of total heat content. Monthly mapping,
objective-analysis smoothing, vertical coverage and endpoint versus monthly
sampling remain [A06 limitations](a06_observational_uncertainty.md).
[A11](a11_finite_record.md) rules out treating reused periods as new independent
tests. This is the temporal extension of [A03](a03_spatial_temporal_variability.md),
not a new physical configuration.

## Clock and resolution · questions 1–2

[Inventory](../runs/a12/inventory.csv) · [every positive bin and nominal cycle count](../runs/a12/clock.csv).
Months are consecutive. Completed model states are labelled by the forcing
month, physically first of the **next** month. RG is at monthly midpoints.
V04-L integrates 479 real intervals from zero 1 Feb 1979 through 1 Jan 2019;
January 1979 is only the initial index. Both 480-boundary compact files
match: L0 also carries explicit forcing months, control alignment follows
its verified endpoint dates. Full native histories are not reconstructed.
B0/B1/D0/D1 start at zero 1 Feb 2008, end 1 Feb 2013 (four complete
January–December years, five cycles). L has 348 months of prehistory then,
299 before Jan 2004 and 347 before Jan 2008. Q3 uses that same five-year
window and ECCO actual boundaries/means, not a new extension. Q120/Q90 use
identical wet footprint weights within each comparison, not native column
counts. B monthly proxy has two dense months and 58 two-endpoint trapezoids.

ERA5 Jan 1979–Oct 2026 supplies 574 matched predictor/response labels
(47 complete years, 48 Jan–Oct samples, 47 Nov–Dec); pressure 00 and
surface 06 UTC aligned by calendar month. Annual24 uses that full climate
and calibration, not an unseen forecast. Earlier pressure alone cannot
extend the paired forcing evaluation. RG uses its 2004–18 monthly climate;
B/D and L retain supplied references, donors use RG. No historical RG
before 2004 is assumed.

|Record|N|Δf yr⁻¹|Slow / inter / fast bins|Periods >7 years represented (years)|
|---|---:|---:|---|---|
|A, Q3|60|.20000|0 / 5 / 25|none|
|Modern 2008–18|132|.09091|1 / 10 / 55|11|
|Matched 2004–18|180|.06667|2 / 13 / 75|15, 7.5|
|L Feb 1979–Dec 2018|479|.02505|5 / 34 / 200|479/(12k), k=1…5: 39.917, 19.958, 13.306, 9.979, 7.983|
|Atmosphere only|574|.02091|6 / 41 / 240|574/(12k), k=1…6|

At nominal spacing 1/12 year, fₖ=12k/N, k=1…floor(N/2), Nyquist
limit 6/year (odd N stops short). Nominal cycles at 1,2,3,5,7,10,15,20,30,50
years are N/(12P): matched 15,7.5,5,3,2.14,1.5,1,.75,.5,.3. Even L
contains only 1.996 nominal 20-year cycles. Representation is not peak
resolution, precise power or independent climate replication. The two
matched ordinates would offer about four degrees of freedom only under
an ideal flat Gaussian spectrum with independent complex Fourier coefficients.
No such effective count is established for mapped, red, projected or
nonstationary series. No padding or interpolation.

## Estimands and original results · questions 3–5

[Reproduction](../runs/a12/baseline.json) · [band ledger](../runs/a12/bands.csv)
· [bin masses](../runs/a12/curves.csv). V04-L gates include supplied mean
removal and original linear detrending; A03 local, regional and departure
powers independently checked at absolute 10⁻¹². [Checks](../runs/a12/checks.json)
include 192 original local and regional band values across full, matched
and modern records. No material discrepancy.

For each cell take the unscaled DFT Z of the centred monthly index, with
equal time weights, not equal integrator timesteps. Bin power m|Z|²/N²
in K², m=2 except DC and even Nyquist (1). Density divides by 12/N
(K² per cycle/year). Real part of m conj(Zx)Zy/N² sums to population
covariance after centering. DC excluded from bands. Original rectangular
bins sum to population variance. Fast f>1, interannual 1/7≤f≤1, slower
0<f<1/7. Supplementary periods [1,3), [3,7], (7,15), [15,30), ≥30 years.
Empty bands absent, not zero. Ratios withheld at |denominator|≤10⁻¹⁶.
No fractional allocation of the 15-year ordinate.

Use normalized active overlap area w on 22,052 common extratropical
footprints (“Global”), not whole ocean. At every bin, Σw|Z|² =
|ΣwZ|² + Σw|Z−ΣwZ|². The first term on the right divided by the left
is a coherence proxy, not magnitude-squared pairwise coherence. Fixed
connected A03 mappings aggregate before transforming; 1°–8° are support
scales, not wavelengths. Positive gaps mean RG minus model.

|2004–18 local K²|Fast|1–7 years|>7 years|Own fractions in that order|
|---|---:|---:|---:|---|
|RG|.095583|.069670|.040709|.464 / .338 / .198|
|L0|.008973|.029020|.013244|.175 / .566 / .258|
|L_control|.009386|.039165|.032434|.116 / .484 / .400|
|Deep RG|.092481|.056082|.038717|.494 / .299 / .207|
|Deep L0|.004689|.015066|.007555|.172 / .552 / .277|
|Deep control|.004500|.023046|.039667|.067 / .343 / .590|

L0 retains .094/.417/.325 (SD .306/.645/.570), missing .08661/.04065/
.02747 K², or 56.0/26.3/17.8% of its total gap. Inter/fast ratios
3.23 vs .73 RG and slow/fast 1.476 vs .426 (control 3.456). Thus relative
concentration increases while **absolute** slow power is low. Retention
is not monotone in period. Relative change flags were .10 **absolute**
retention, 25% slow/fast and .005 K² power (roughly an entire deep L0
fast band), not significance thresholds.

|L0 / RG|Fast|Inter|Slow|
|---|---:|---:|---:|
|North / South|.118 / .075|.526 / .321|.294 / .377|
|North Atlantic / Pacific|.103 / .124|.456 / .554|.252 / .314|
|Supported interior|.084|.402|.323|
|Gulf Stream / Kuroshio / Agulhas|.098 / .048 / .048|.468 / .182 / .179|.209 / .176 / .418|
|H <50 / 50–<150 / ≥150 m|.321 / .100 / .051|.650 / .447 / .269|.194 / .380 / .195|
|Connected 2° / 4° / 8°|.119 / .182 / .273|.459 / .542 / .619|.335 / .348 / .345|

Coarsening improves fast and interannual retention much more than slow;
only .0038 of L0 local slow power is in the combined regional mean at 1°.
The shallow slow ratio is lower even than fast. B0/B1/D0/D1 interannual
ratios .395/.486/.536/.592 on A do not independently rank configurations.
Q120 proxy/ECCO mean own-calendar fast .079/.121, inter .448/.792;
Q90 .085/.126 and .485/.844. No Q decadal result.

## Persistence, calendar and estimator sensitivity · questions 6–9

[Pair ledger](../runs/a12/lags.csv). Pearson at lag k subtracts each
segment's own mean; N−k original pairs (≥24), no wrap or block joining.
Area mean of valid local correlations differs from pooling weighted local
covariances and variances, from the regional series, and from pooled
departure persistence. Valid area and counts accompany results.

|Local r at months|1|3|6|12|24|36|
|---|---:|---:|---:|---:|---:|---:|
|RG|.644|.381|.241|.060|−.023|−.038|
|L0|.847|.586|.317|.049|−.036|−.065|
|Control|.905|.728|.516|.225|.012|−.054|

L0/RG pooled lag one .861/.560, departure .861/.550, **regional**
.911/.959. Integrated index 1+2Σr through 6→36 months changes
8.07→7.90 L0, 9.48→14.54 control and 4.94→8.17 RG. Unstable tails,
seasonal projection and sign changes do not warrant a single exponential
fit or an independent sample count. Exploratory circular r₁ is the
power-weighted cosine at one month. Scaling only fast power to RG's
total, preserving within-band shape and all slower bins, changes L0
.858→.503 vs RG .558 and control .906→.596. Weak fast variance alone
can account mathematically for much of the excess. This is neither an
added physical source nor evidence for a particular mechanism.

Joint fits project on phase indicators and time: subtract phase means
from **both** time and field before fitting slope. Subtracting a trend
using raw time after phase removal reintroduces seasonal structure.
Complete-year calendar removal deletes annual harmonics, not the slow
bins; annual sine/cosine alone also preserves those bins. RG's original
annual notches are imposed by estimation. L0 total .05124→.0506 calendar,
.0483 linear, .0477 joint; joint RG .1919. Global slow L0/RG .01324/
.04071→.0102/.0256 (ratio .325→.397); slow/fast 1.179/.268 after
joint removal. Joint local lag 12 −.026/−.011, not physical reversal.
With A excluded exactly from training phase means on remaining RG and
L dates, L interannual retention .388 vs .410 supplied. No invented
B or ECCO prehistory. Full L has 39 January and 40 other samples;
Jan 1980–Dec 2018 complete-year truncation gives .0129 slow instead of
.0125. Calendar effects need not be orthogonal to slow bins at 479.

Deep control/RG slow .039667/.038717 = 1.025. Individual 15/7.5-year
contributions .0270/.0127 vs .0276/.0112. Calendar alone retains the
match and 132 months gives 1.041 on **one** bin. Linear removal gives
1.256, joint .0261/.0207 = 1.257, sequential 1.256; deep L0 .195→.266
joint. At 8° control retention is 1.132; regional mean .569. Near-equality
does not survive as a scale- and trend-independent result.

Periodic Hann (equivalent noise bandwidth 1.5 bins) and three DPSS tapers
(NW=2, half-width 2 bins) each divide by RMS taper amplitude after
centering. DC recorded separately; total is tapered mean square, not
forced to original variance. Lower sidelobes trade leakage for mixing;
at N=180 these widths are .10 and ±.133/year. Approximate interior
single-frequency degrees of freedom 2 for box/Hann, 6 for three orthogonal
tapers under locally white Gaussian assumptions away from DC/Nyquist,
not independent smoothed bins. No shorter segments used for slow estimates.
Deep control ratios 1.275 Hann and .977 DPSS; global L0 fast/inter/slow
.097/.417/.386 and .094/.412/.373. Descriptive log-density vs log-frequency
interannual slope L0 −1.52→−1.56/−1.43; original RG −.79. Exclude masses
≤10⁻¹⁶; near-notches, endpoints and smoothing affect slopes. No power-law
or resolved decadal peak inference.

## Initialization and forcing · questions 10–11

[V04-K](v04k_model_adequacy.md) distinguished plausibility from evidence;
[V04-L](v04l_long_historical_reference.md) isolates the actual prehistory
contrast. Both L runs use Annual24 turbulent and anomalous Ekman heating,
fixed H, explicit historical damping and 1000 m²/s diffusion, half-day
CN/ABA, actual calendar lengths. L0 adds CNES/E3 mean horizontal transport
and paired vertical exchange, zero incoming subsurface anomaly; its open
boundary uses its contemporaneous continuous control reservoir. Control
has neither advection nor paired exchange. The difference is not a single
process estimate.

For Feb 2008–Jan 2013 deep local variance B0 .021706→L0 .022883 vs RG
.159940: **.85183%** gap closure. Omitting year one gives .0232/.0233
vs .1615; lag one .795/.805 becomes .796/.797. Deep interannual power
.0173/.0183 becomes .0184/.0185. Neither interval resolves >7 years.
V04-L native deep difference RMS .15325 K initially, .03312 after one
year and .00133 after five (see original native ledger for exact time
samples). Decay is not proof of stationarity.

[Windows](../runs/a12/windows.csv) start every January from 1980:
35/30/25/20/10 overlapping 5/10/15/20/30-year blocks plus full history.
For 15 years L0 local totals .0469–.0532, inter .0241–.0311, slow
.00938–.01653; controls .0745–.0850, .0326–.0423, .02384–.03612.
Matched slow ranks 10th and 13th of 25 ascending, not extreme.
Full L0/control totals .05289/.08630 and slow .01248/.03251 become
.01092/.02781 slow after detrending. [A07](a07_air_sea_feedback.md)
documents an atmospheric analysis transition in 2007; later windows
straddle different source regimes and include changing forcing histories.
No causal breakpoint or confidence interval follows from overlapping windows.

[First 24 pressure scores](../runs/a12/pressure.csv) median lag one
.073 north/.035 south (range −.109 to .320); [A05 combined heating](../runs/a12/heating.csv)
lag one P24/raw .085/.079 in 2004–18 and .074/.046 on A. This is not
the temperature persistence. H2's representation vs predictor distinction
remains: [A05](a05_atmospheric_basis_and_truncation.md) found omitted
spatial structure; [A05b](a05b_pressure_regularization.md) and
[A05c](a05c_constrained_pressure_regularization.md) do not supply unseen
periods. Monthly averaging, SST-dependent flux and reconstruction are
not identified atmospheric memory.

For isolated C Θ̇=Q−γΘ, C=1025×3990×H J m⁻² K⁻¹, τ=C/γ,
G=1/(γ+iωC). Half-power angular frequency 1/τ means **period 2πτ**.
For monthly held forcing, Δ=365.25/12 days, u=Δ/τ, z=exp(−i2πf/12),
γG_end=(1−exp(−u))/(1−exp(−u)z), γG_mean=1+
(1−exp(−u))(zγG_end−1)/u. Unit normalized DC gain, additional
interval averaging at high frequencies. [A07 transfer table](../runs/a12/thermal.csv):

|H m|τ years|Half-power period years|
|---:|---:|---:|
|50|.403|2.53|
|100|.806|5.07|
|150|1.210|7.60|
|300|2.419|15.20|

Deep filtering extends into interannual and decadal periods without
requiring an oscillatory mode. [A09](a09_donor_work.md) mean nominal
atmospheric time 372→281 days with zero-donor exchange, deep 698→473;
local rate γ/C+λ excludes coupling. No complete spectrum follows from
a scalar slab, pressure persistence or any one exchange time.

## Controlled identifiability · questions 12–16

[Synthetic recovery](../runs/a12/recovery.csv) · [finite expectations](../runs/a12/expectation.csv)
· [ordering](../runs/a12/ranking.csv) · [apparent trends](../runs/a12/trends.csv).
Seed 12092026 indexed by length, members, sharing and case. 1,000 independent
trials per design plus 1,000 independent counterparts for deficit rankings.
Pointwise probability SE √[p(1−p)/1000] ≤.01582; empirical 2.5/50/97.5
percentiles describe generated records, not uncertainty limits for the ocean.
Do not count comparisons across transformations of one realization twice.

Stationary Gaussian unit-variance examples in K²: white, AR(.35) and
AR(.85) bracket weak and model-like monthly persistence; thermal AR(.9334)
is a white-forced normalized 150 m endpoint. Independent .8/.2 variance
mixture of AR(.35)/AR(.99) introduces a deliberately slow component;
AR(.478) matches its population lag one. These are illustrative contrasts,
not fitted parameters. Add separately to AR(.85) a centred .02 K/year
trend or a 20-year random-phase .7 K sine (variance .245 K²), only through
479 months. Trend targets refer to the **stochastic background**; the
oscillatory target includes the line. All four projections use the same
realizations. No production stochastic model.

For AR coefficient φ the one-sided population density inside (0,6) is
2(1−φ²)/[12(1+φ²−2φ cos(2πf/12))]. Integrate by differencing
(2/π) atan2((1+φ)sin(πf/12),(1−φ)cos(πf/12)) at band edges.
Contrast with finite expectation: factor Toeplitz covariance as LLᵀ,
apply the exact fitted residual operator and weighted DFT to each column
of L, sum squared amplitudes, add projected deterministic power. This
includes endpoint leakage, removed sample means and grid placement.
All 1,152 checked Monte Carlo means lie within 3.30 estimated SE of this
finite target. The continuous band integral is not the expected bin sum.

|180 months, mean removed|Population slow K²|Estimated mean ± record SD|Median|Within 30%|
|---|---:|---:|---:|---:|
|White|.0238|.0226 ± .0160|.0186|32.7%|
|Weak|.0494|.0457 ± .0322|.0392|31.7%|
|Strong|.2752|.2400 ± .1715|.1985|31.1%|
|Matched lag|.0672|.0611 ± .0429|.0508|32.0%|
|Mixture|.2225|.0946 ± .0682|.0767|16.0%|
|Thermal|.5264|.3972 ± .3068|.3305|29.3%|

Even the matched-lag processes have sample mean lag one .461 vs .390.
Ranking mixture above matched AR by slow power succeeds 63.9% at 180,
90.4% at 479 months (wrong 36.1/9.6%). A much larger known deficit,
a quarter of strong-AR variance, is correctly ordered 99.9% interannual
and 89.9% slow at 180 months. Neither implies calibrated magnitude.

Stationary mixture expected slow power .0967→.0577 on detrending
(40% genuine loss); strong .2400→.1863. Calendar alone preserves these
two bins at 180, joint gives .0576/.1861. A deterministic trend alone
adds .0057 K² expected slow power, not separable by inspection.
At 180 months stationary strong noise exceeds |.02| K/year fitted slope
70.2% of the time; imposed positive trend yields a positive slope only
63.0% (SD .0575 K/year). At 479 these are 14.2% and 93.3% (SD .0133).
The 20-year case has median strongest positive bin at 15 years in a
15-year record; 60.6% land within half a bin of the line, 84.4% at 479.
That criterion measures grid proximity, not detection against a red null.
Trend removal can erase variability; residuals are not uniquely internal.

### A conditional V05 design, not authorization

Predeclared useful precision: ≥80% within 20% of interannual power,
30% of each slow subband or slow/fast ratio, .05 absolute lag one;
≥80% correct ordering separately. These distinguish gross deficits from
near-equality, not universal climate thresholds. Within two MC SE of
80% is borderline. Each member is separately centred and transformed;
average powers **before** ratios, average member correlations. Shared
experiments mix equal variance common and independent Gaussian drivers.
No member joins. Table: percentage meeting each target for the mixture.

|Members × years|Inter|7–15|15–30|Slow/fast|Lag one|
|---|---:|---:|---:|---:|---:|
|1 × 100|94.2|59.0|36.3|52.7|65.6|
|1 × 250|99.5|80.2|61.1|79.3|90.5|
|1 × 500|99.9|92.1|77.3|91.7|97.6|
|10 × 100 independent|100|94.0|88.5|93.8|98.2|
|10 × 100 half shared|99.8|80.6|66.0|76.2|87.7|
|4 × 250 independent|100|98.5|91.6|98.0|100|
|4 × 250 half shared|100|93.8|81.0|94.6|99.3|
|2 × 500 independent|100|98.7|90.8|98.6|99.9|
|1 × 1,000|100|98.9|91.4|98.4|100|

For these stationary examples consider **four independent 250-year
analysis records** after separately justified spin-up. Minimum success
across the six stationary laws for the five metrics respectively was
100/98.5/90.1/98.0/100%. Prefer longer continuous members for narrower
or slower features: 10×100 still has .01/year spacing vs .001/year for
1×1,000. Shared forcing tests conditional responses, not ten independent
climates. Ensemble size cannot remedy a missing frequency or common bias.
Recheck with the future forcing law, transients, structural alternatives
and a frozen evaluation plan. V04-L's 11,984.812 s for 479 months
would scale linearly to ~83 h per 1,000 total years **only** at unchanged
paired historical throughput, excluding spin-up, changed I/O and new
forcing costs; not a V05 runtime promise.

### Dissertation wording and decision

|Proposed claim|Available evidence|Limitation|Defensible wording|Additional evidence needed|
|---|---|---|---|---|
|Fast and interannual adequacy|.094/.417 retention|Mapped fixed-H temperature and sampling|Large historical deficits in both bands|Independent comparable observations for transfer|
|Long memory explains persistence|Local lag one high; fast reweighting lowers it|Shape is not cause|Weak fast power contributes to apparent persistence|Independent forcing and process constraints|
|Deep control validates decadal response|Two-bin ratio 1.025|Joint 1.257, regional .569|Near-match for original local statistic only|Longer coeval records, stable spatial tests|
|Preconditioning fixes deep variability|.852% gap closure|Five years, no slow bin|Small effect in that window|Controlled initial-condition ensembles|
|Specific decadal or interdecadal mode|1.5 nominal ten-year cycles; <1 twenty-year|Trend, leakage and red variability confounded|Neither skill nor failure at those scales established|Long independent fixed-layer observations, identifiable drivers and replicated peaks|
|Long simulations validate the ocean|Independent members improve synthetic precision|Structural bias and observed duration unchanged|Can characterize the simulated distribution conditionally|Independent observations and causal evidence for ocean claims|

**Outcome B.** The original V04-L cautions stand. No historical defect,
no material reversal of established findings, no causal or SST conclusion.
Longer observational validation is not a prerequisite to every controlled
statistical experiment. Recommend **one remaining independent audit register
review and scientific synthesis**. Not started. V04-R follows audits before
deferred V05. Preserve γ=16.072239642825945 W m⁻² K⁻¹ through replay;
16 only for future V05, not implemented.

## Execution and preservation

Use the A11 base with A12 sources, accepted original dependencies and
original live documents until the transition step. Fresh destination only;
never replace this evidence. From root, time commands separately with
/usr/bin/time -l and retain distinct logs (the freeze precedes directory
creation). [Declaration](../runs/a12/declaration.json) verification took
119.10 s, peak 187,432,960 bytes. No edits to previous manifests.

```sh
export PYTHONDONTWRITEBYTECODE=1 OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 MPLBACKEND=Agg MPLCONFIGDIR=$TMPDIR/a12mpl
py=.venv/bin/python
$py -Bu experiments/a12.py
$py -Bu experiments/baseline_a12.py
$py -Bu experiments/synthetic_a12.py bench
$py -Bu experiments/synthetic_a12.py full
$py -Bu experiments/history_a12.py
$py -Bu experiments/limits_a12.py
export SSTA_A12_HISTORY=1; export SSTA_A11_HISTORY=1; export SSTA_A02B_HISTORY=1 SSTA_A02C_HISTORY=1 SSTA_A05_HISTORY=1 SSTA_A05B_HISTORY=1 SSTA_A05C_HISTORY=1 SSTA_A06_HISTORY=1 SSTA_A07_HISTORY=1 SSTA_A08_HISTORY=1 SSTA_A09_HISTORY=1 SSTA_A10_HISTORY=1; /usr/bin/time -l .venv/bin/python -B -m pytest -p no:cacheprovider -q tests/test_ecco*.py tests/test_{donor_work,argo_fixed_layer,argo_thermodynamics,paired_exchange,prescribed_subsurface,subsurface_anomaly,subsurface_memory,vertical_exchange_adequacy,transport_sampling,feedback_identification,surface_feedback,effective_surface_exchange,expanded_annual_forcing,expanded_forcing,forcing_characterization,forcing_representation,atmosphere_skill,pressure_ridge,constrained_pressure,unreconstructed_forcing,radiative_forcing,fixed_layer_baseline,fixed_layer_depth_audit,reference_integrity,wet_faces,connectivity_response,observation_uncertainty,observed_heat_budget,spatial_temporal,long_reference_analysis,transport_representativeness}.py tests/test_finite_record.py tests/test_variability.py tests/test_low_frequency.py
# Apply exactly the three authorized live-document changes.
$py -Bu experiments/seal_a12.py verify
printf '%s\n' '{"finding":"F09","outcome":"B","next":"Review the remaining independent audit register and synthesize the evidence; not begun","production_change":false,"claims":{"Fast deficit":"Observed","Interannual deficit":"Observed","Slow concentration":"Observed","Ensemble precision":"Conditional","Decadal skill":"Unresolved","Mechanism":"Unresolved"}}' > runs/a12/decision.json
$py -Bu experiments/plates_a12.py
$py -Bu experiments/check_a12.py
.venv/bin/ruff check --no-cache .
.venv/bin/ruff format --check --no-cache .
# After staging verified files:
$py -Bu experiments/seal_a12.py seal
# After commit, push and live remote match:
$py -Bu experiments/seal_a12.py complete
```

[Baseline](../runs/a12/gates.log) 14.60 s. [Benchmark](../runs/a12/bench.log)
20 trials spanning historical, ensemble and longest lengths, 2.32 s,
201 MB; full [simulation](../runs/a12/synthetic.log) including independent
ranking counterparts 110.89 s. [Historical matrix](../runs/a12/matrix.log)
328.11 s, peak RSS 1,526,513,664 bytes. [Expectations](../runs/a12/limits.log)
9.25 s; [graphics](../runs/a12/plates.log) 42.06 s, all four inspected.
[Regression](../runs/a12/regression.log) 362 passed, one Starlette warning;
[focused rerun](../runs/a12/finalfocused.log) 17 passed;
[style](../runs/a12/verifiedstyle.log) clean. About 10 MiB retained.

Earlier logs preserved: baseline checker assumed both compact files exposed
the optional forcing coordinate; verify endpoint times in both instead.
Initial history driver requested a five-year key not returned by A03;
select the exact verified 49:109 slice instead. Atmospheric context already
written was retained. The first expectation merge included multiple ensemble
designs; restrict one-to-one validation to singles. [Final checks](../runs/a12/verified.log)
pass without altered scientific tolerances. [Transitions](../runs/a12/transitions.json)
recheck 21,261 identities (169.30 s), recording only state, provenance and
F09 amendments. [Integrity manifest](../runs/a12/integrity.json) binds
staged source and output sizes/hashes, [decision](../runs/a12/decision.json)
and logs. [Completion receipt](../runs/a12/completion.json) binds manifest,
publication and clean remote verification. Generated products stay local.
