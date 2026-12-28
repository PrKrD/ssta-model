# A05c — Can pressure regression preserve local skill while improving spatial contrast?

28 December 2026 · offline methodological follow-up · F05

## What changed, and what did not

[A05](a05_atmospheric_basis_and_truncation.md) found that Annual24
represents 91–93% of hemispheric pressure variance but only 41.57% of
combined forcing variance and 22.02% of 1°–4° contrast on matched
footprints. Expanding to 72 modes raised held local skill but reduced
contrast skill. [A05b](a05b_pressure_regularization.md) optimized
contrast alone. It selected strong eigenvalue ridge every time, improving
contrast but losing 9.16 local and 2.08 thermal skill points versus P72.
A05c changes **only which candidates may win inside validation**.

The outer blocks have already been examined in A05 and A05b. They
motivated this question. Nesting prevents direct outer tuning here,
not indirect selection across investigations. This is a paired follow-up,
**not fresh external confirmation** or a prospective forecast. There is
no new ocean run, parameter tuning, data acquisition or production change.

### Chain of evidence

Clean main matched the remote at 4f749ec273a8d37ca6b80fba90291d60da38d350;
193 GiB free. Verified the [A05b receipt](../runs/a05b/completion.json)
SHA-256 7c6f6171a835223db30759be23860473182104874a9736cbcbd8873f47bd8756,
prior version transitions and all 7,153 [declared identities](../runs/a05c/declaration.json)
(SHA-256 f15b319a1cd55833236132bde28164a7d51114857e4c1f1d5d87e81f33c5a32c).
The [design](../configs/a05c.toml) preceded new results.
[Reproduction](../runs/a05c/reproduction.csv) recovered the published
unconstrained selections, decision D and control scores from full-precision
ledgers. Authenticated original pressure Grams, pressure fits, observation
operators and historical Annual24 products. Rebuilt original physical
rates, verified the providers and mapped tendencies, and retained only
the exact 29,183 northern and 58,952 southern cells needed by O01.
No predecessor products regenerated in place. The [new receipt](../runs/a05c/completion.json)
accounts for this stage's document transitions.

### Model and validation in brief

Positive anomalies warm the fixed winter layer. Turbulent latent plus
sensible heating A and Ekman heating E (anomalous stress acting across
the fixed wet background gradient) use the original ERA5 monthly rates,
active-area mapping, shared polar cap and ρ=1025 kg/m³, cp=3990 J/kg/K.
Convert Q=A+E to 86400 Q/(ρ cp H) K/day before volume mapping to 22,052
common O02 footprints. The physical inputs, including H, gradient and
feedback coefficient, are conditioned on, not independently estimated.

Each hemisphere uses 20°–90° pressure anomalies, hPa, square-root cosine
latitude weighting. Hold out each contiguous block starting January
1979, 1989, 1999, 2009 or 2018 through the next boundary or October
2026 (120/120/120/108/106 months). Within the remaining four blocks,
hold out one at a time; train on the other three. Refit on four after
selection. Training-month climatologies, EOFs, ordering, scaling and
both regressions are recomputed. A common monthly reference cancels
under training calendar subtraction C, so C G Cᵀ from the authenticated
pressure Gram is equivalent to recentering raw fields. Only the training
submatrix determines eigenvectors. Concurrent held pressure, not held
heating, supplies test predictors. Later years can train earlier tests.

Training scores have ZᵀZ=(n−1)I. Turbulent slopes are ZᵀY/(n−1)
times sₖ=1/(1+λwₖ); effective df = Σsₖ per hemisphere, conditional on
the fitted basis. Ekman stays at unpenalized 72 for all ridge methods.
M2 has w=1 (one amplitude multiplier), M3 (k/24)², M4 Λ₂₄/Λₖ from
training eigenvalues, M5 [max(k−24,0)/48]². λ is shared across locations
and hemispheres: zero or powers of ten −4 through 3. All four zero fits
are identical to M1, giving 33 distinct choices. M0 is Annual24, M1 P72;
T24/T36/T48 use that many A modes with E72, E24 uses A72. These mixed
controls are not selectable. **Nested** denotes the former unconstrained
procedure; **Joint** is the A05c primary. Separate constrained M2–M5
selections are secondary.

Skill is 1 − pooled SSE / pooled squared training-climate anomalies,
equal months and physical area. Pool sums before division. Local uses
footprint errors. Contrast uses within-connected-4° departures on 1°
support, equivalent to the loss of second moment on aggregation. The
1°–2° and 2°–4° terms add. Both A03 origins are retained. Fast power
uses frequencies >1 through 6 cycles/year on individual contiguous
blocks, without stitching folds. Seasonal subsets are for scores only.

For filtered temperature use periodic monthly ends, Δt=365.25×86400/12 s,
γ=16.072239642825945 W m⁻² K⁻¹, a=exp(−γΔt/(ρ cp H)).
Multiply the heating spectrum by (1−a)/[γ(1−a exp(−iω))] at each
physical cell, **then** apply O01. The [streamed implementation](../src/ssta_model/analysis/constrained_pressure.py)
transforms the score matrix once per split, combines both signed channels
before filtering, and maps complex coefficients before inverse FFT.
Linearity preserves the covariance term; separate channel powers must
not simply be added. Against the original time-domain-field plus FFT
path the northern benchmark differed by at most 4.45×10⁻¹⁵ K. No
observed temperature is used. Periodic closure and omitted ocean dynamics
limit physical interpretation.

### Selection and interpretation

Within each search retain candidates with local **and** filtered local
skill ≥ their own inner P72 score minus .01. Maximize unshifted global
combined contrast skill. Ties within 10⁻¹² prefer lower λ then earlier
family; P72 therefore wins without a genuine eligible improvement.
No strength interpolation. Exact binding means slack within 10⁻¹²;
a coarse grid may constrain selection without equality. A point is
nondominated if none is at least as good in all three skills and better
in one. No variance cutoff was added. Ratios require denominators above
10⁻¹² in field units for squared moments.

[Outer scores](../runs/a05c/scores.csv) include folds, pooled values,
delete-one sensitivity without refitting and paired differences. Variance
centers the pooled area–month observations; skill does not. Pattern r
is a mean of defined monthly spatial correlations. Calibration slope
regresses target on prediction descriptively. Bias is prediction minus
target, residual the reverse. [Amplitude comparisons](../runs/a05c/amplitude.csv)
give absolute and fractional changes against M0, M1 and Nested (blank
fractions for near-zero baselines). Signed baseline fractions can be
unstable; use absolute changes for interpretation. Variances are K²/day²
or K² in the ledgers. Repeated folds, months and regions are not
independent replicates; the decision screens are practical, not p-values.

## What the safeguards selected

[Selections](../runs/a05c/selected.csv), [trade-offs](../runs/a05c/trade.csv).
Inner gains in percentage points relative to the **same inner** P72.
Reject counts overlap; eligibility counts the zero candidate once.
df refers to the final four-block turbulent fit.

|Outer start|Joint λ (M4)|df N/S|Eligible / 33|Rejected local / thermal|Contrast gain|Local gain|Thermal gain|
|---|---:|---:|---:|---:|---:|---:|---:|
|1979|1|27.71 / 28.25|24|9 / 1|12.33|3.26|5.65|
|1989|1|27.57 / 27.84|24|9 / 4|12.00|2.73|4.04|
|1999|1|28.02 / 28.35|22|9 / 11|11.14|2.68|.62|
|2009|1|27.79 / 28.41|23|9 / 8|10.86|2.71|2.19|
|2018|1|27.74 / 28.46|24|9 / 7|10.64|2.33|3.79|

No fallback and no exact binding equality. M2 and M3 each selected
λ=1 throughout (36 and 29.53 df); M5 selected 1000/1000/10/100/1000.
M4 won jointly in every fold. Local excluded 45 fold-candidates versus
31 thermal. The old λ=10 failed local in every fold (−5.57 to −7.11
points), thermal in only one. Thermal also removed options that passed
local in the 1999 and 2009 searches. Feasibility was not rare, but the
grid is coarse: stepping M4 from .1 to 1 increased contrast gains from
6.15–6.76 to 10.64–12.33 points; stepping to 10 added just .17–1.14
more while crossing the local floor. The eligible winner is not pinned
to a continuous boundary. No interpolation or claim about intermediate λ.

Across the five grids 7/7/8/7/6 candidates were nondominated, including
M4 at .1 and 1 throughout; 5/5/6/5/5 were both eligible and
nondominated. A lower-df alternative dominated 18–19 of the 33 choices
per fold, but not the selected M4. Inner combined variance retention
at λ=1 was 36.52–37.22%, compared with 21.29–21.85% at 10 and
50.68–51.53% at .1. Complexity reduction and variance preservation are
different objectives.

## Outer results: the safeguards help, but the simpler comparison matters

Pooled held skill (%); C is 1°–4° contrast, Θ is the filtered local
response. All fixed controls and the old nested procedure matched the
A05b ledgers at full precision within the declared tolerances.

|Fit|A|E|Combined|A C|Combined C|1°–2°|2°–4°|Fast C|Θ|Θ C|Fast Θ|
|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|
|M0|25.41|57.34|33.72|1.31|12.02|9.56|13.73|14.71|13.05|6.74|36.50|
|M1|29.63|71.72|38.52|−6.02|8.84|5.56|11.12|11.09|16.96|5.39|40.09|
|T24|25.41|71.72|35.38|1.31|14.71|12.43|16.29|18.15|13.99|7.66|37.88|
|T36|29.19|71.72|38.31|.10|13.71|11.01|15.59|17.00|14.73|7.05|40.87|
|T48|30.06|71.72|38.96|−1.86|12.16|9.22|14.20|15.32|15.73|6.17|41.20|
|E24|29.63|57.34|36.13|−6.02|5.89|2.70|8.10|7.31|15.68|4.63|37.93|
|Nested (A05b)|17.66|71.72|29.36|3.54|16.51|14.97|17.58|20.23|14.88|8.18|31.31|
|M2|27.53|71.72|37.02|3.82|16.37|14.00|18.01|19.92|20.45|8.66|38.38|
|M3|30.25|71.72|39.16|4.02|16.59|14.07|18.34|20.40|17.59|8.50|41.30|
|M5|28.35|71.72|37.64|1.53|14.78|12.25|16.54|18.32|14.65|7.45|40.13|
|M4 / Joint|30.03|71.72|38.99|4.08|16.66|14.17|18.38|20.47|17.58|8.49|41.14|

**Yes, the constraints remove the severe pooled penalty.** Compared
with Nested, Joint gains 9.63 local, 2.71 thermal and .15 contrast
points. Relative to P72, local MSE falls 28.656→28.439 and contrast
MSE 6.965→6.368 (mK/day)². Signed local bias changes from −.0016 to
−.0048 mK/day. The contrast gain exceeds T24/T36/T48 by
1.95/2.94/4.49 points. Local skill is almost identical to T48,
but thermal skill is 1.85 points higher. E24 versus M0 shows the
contrast cost of adding turbulent modes alone. T24 versus M0 shows
why the full gain over Annual24 cannot be attributed to shrinkage.

### Is this better geography or less amplitude?

Held variance / target variance (%). These are not percentages of
variance explained and are not the A05 full-calibration quantities.

|Fit|A|Combined|Combined C|Θ|Θ C|
|---|---:|---:|---:|---:|---:|
|M0|33.52|40.96|22.30|39.49|13.15|
|M1|50.88|57.09|37.27|49.10|20.59|
|T24|33.52|44.09|27.21|40.59|14.74|
|T36|40.51|49.40|30.09|43.55|16.35|
|T48|44.57|52.43|32.61|45.37|17.79|
|E24|50.88|54.68|32.63|48.33|18.83|
|Nested|6.86|21.23|19.53|21.28|10.64|
|M2|12.72|25.50|22.46|23.03|12.21|
|M3|24.80|36.80|24.84|34.66|13.65|
|M5|35.24|45.30|27.91|41.36|15.17|
|M4 / Joint|24.03|36.11|24.54|33.95|13.46|

Joint combined variance 16.834 (mK/day)² is 2.260 below Annual24
(−11.8%), 9.776 below P72 (−36.7%) and 6.940 above Nested (+70.1%).
Its SD ratio is .601; turbulent .490 and thermal .583. The original
model already lacks temperature variability. Despite better error
scores, less combined and filtered variance than Annual24 and just
13.46% retained thermal contrast are serious limitations, not a basis
for assuming restoration of ocean temperature variance.

M2 halves every turbulent map and leaves its monthly pattern r unchanged
at .548. It obtains 7.53 of Joint's 7.81 contrast points over P72.
Yet Joint is not simply another amplitude rescaling. Combined contrast
pattern r rises .367→.403 (M2 .398), pooled contrast correlation
.378→.416, while local pattern r slips .613→.604. Combined calibration
slope improves .837→1.040 (M2 1.226). Predicted A–E covariance
+.772→+.793 versus M2 +.386, and prediction–residual covariance
−4.326→+.670 versus M2 +2.686, all (mK/day)². Relative mode weighting
improves local calibration and retains more signal than uniform scaling,
but most contrast error reduction is available without it.

### Transfer, regions and uncertainty

[Generalization gaps](../runs/a05c/gaps.csv): Joint outer gains in
points versus paired P72. Parentheses are outer minus inner **gains**.

|Start|Combined C|Local|Θ|C vs M2|
|---|---:|---:|---:|---:|
|1979|11.06 (−1.27)|.85 (−2.41)|−.49 (−6.13)|.31|
|1989|10.12 (−1.88)|.62 (−2.11)|−.91 (−4.95)|.27|
|1999|8.72 (−2.41)|1.24 (−1.44)|4.56 (+3.93)|.63|
|2009|6.89 (−3.97)|−.47 (−3.18)|2.67 (+.48)|.15|
|2018|4.24 (−6.40)|.05 (−2.27)|−1.42 (−5.21)|.14|
|Delete-one range|7.15 to 9.07|.28 to .69|−.16 to 1.20|.21 to .34|

The final block fails the thermal floor despite inner eligibility.
Deleting 1999–2008 changes the sign of the pooled thermal gain but not
the safeguard. No omission closes the one-point uniform margin or
rescues M2's local safeguard. Declining contrast gains are sensitivity
to the calibration/evaluation period, not proof of nonstationarity.

Contrast gains +7.81 original and +7.83 shifted; north +7.31, south
+8.39, Q90 +3.23, Gulf Stream +6.49, extension +6.35, Kuroshio +9.63,
Agulhas +8.76 and supported interior +8.38. All remain positive shifted.
North/south local gains +1.34/−.58. Fixed H below 50, 50 to below 150
and ≥150 m gives contrast gains +7.62/+8.46/+6.86, but local thermal
changes +.90/+1.12/−1.43. Q90 filtered contrast **loses 6.91 points**
despite its forcing gain. Pooled gains do not imply uniform regional
transfer. Combined local differences DJF/MAM/JJA/SON −.54/−.36/+3.24/
+.57; fast local −.28 but fast thermal contrast +7.81.

## [Decision C](../runs/a05c/decision.json) — close this investigation

The primary procedure passes the contrast screens versus P72 (+7.814,
margin +4.814 points), Annual24 (+4.633, margin +2.633) and T24
(+1.949). Local and thermal gains +.465/+.621 leave +1.465/+1.621
points above their floors. Both origins and hemispheres pass; all five
blocks improve over P72 and M2 (four required). **The margin over M2
is only .288 points, .712 short of the required one point.** M3 is
similarly close, not a retrospectively selected winner. No simpler
control qualifies for B: M2 loses 1.50 local points, T24 fails both
safeguards, T36 and T48 miss the Annual24 contrast gain and thermal
floor. These are practical failures, not evidence that the measured
contrast gains vanish.

A05–A05c show that high-order turbulent estimates can hurt prediction
of differences between nearby locations. They do not establish estimation
variance as the main explanation for missing ocean variability. The
V03-B/B2 annual approach, V04-D realized fluxes and V04-E/F target
compression address different information sets. V04-J/J2 feedback and
damping sensitivities and A03/A04b/c scale and transport limitations
remain relevant. Missing predictor information, physical feedback and
the meaning and covariance of any stochastic residual remain unresolved.
No reinjection or causal model–Argo recovery fraction follows.

Retain the constrained M4 results for synthesis, not adoption. There is
no case here for another regularization iteration or a production change.
**One recommendation: proceed to A06 observational uncertainty.** Not
started. V04-R historical visualization and scientific replay remains
planned after the audit series and before deferred V05.

## Reproduction and verification

In an isolated reproduction environment use the accepted base and its
original document bytes with the same absolute path mapping, A05c code,
configuration and tests, project virtual environment and verified prior
dependencies. Never overwrite an existing run. Original invocation
`.venv/bin/python -Bu experiments/a05c.py` verified the inputs, froze
the declaration and rebuilt the physical subset. Because free space
is part of the declaration, seed a fresh runs/a05c with only its archived
declaration to reproduce the exact identity. From the repository root:

```bash
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1
export PYTHONDONTWRITEBYTECODE=1 MPLBACKEND=Agg
export SSTA_A02C_HISTORY=1 SSTA_A05_HISTORY=1 SSTA_A05B_HISTORY=1 SSTA_A05C_HISTORY=1
PYTHONPATH=experiments:src .venv/bin/python -Bu -c 'import a05c as a; a.a03.verify(a.p.read(a.D/"declaration.json")["inputs"]); a.reproduce(); a.physical("north"); a.physical("south")'
.venv/bin/python -Bu experiments/tune_a05c.py bench
.venv/bin/python -Bu experiments/tune_a05c.py full
.venv/bin/python -Bu experiments/select_a05c.py
.venv/bin/python -Bu experiments/evaluate_a05c.py
.venv/bin/python -Bu experiments/assess_a05c.py
.venv/bin/python -Bu experiments/plot_a05c.py
/usr/bin/time -l .venv/bin/python -B -m pytest -p no:cacheprovider -q tests/test_{constrained_pressure,pressure_ridge,atmosphere_skill,original_sources,expanded_annual_forcing,expanded_forcing,f72_historical_forcing,forcing_characterization,forcing_representation,radiative_forcing,surface_feedback,effective_surface_exchange,unreconstructed_forcing,spatial_temporal,regional_refinement,historical_work,connectivity_response,reference_integrity,era5_comparison,prescribed_subsurface}.py
.venv/bin/ruff check --no-cache .
.venv/bin/ruff format --check --no-cache .
```

[Preflight](../runs/a05c_preflight.log) 113.26 s;
[benchmark](../runs/a05c/bench.log) 10.58 s including direct verification,
3.96 s northern thermal kernel. Scaling to two hemispheres and 20
splits suggested a few minutes of kernel work, within the frozen 10–40
minute overall estimate. [Inner matrix](../runs/a05c/matrix.log)
218.12 s, selection 1.91 s. Each of the 20 inner splits matched the
original A05b contrast sufficient statistics including all zero aliases.
Every outer fit also had one inner pair checked by direct thermal
calculation on both hemispheres. [Regression](../runs/a05c/regression.log):
193 passed with all four history flags. [Style](../runs/a05c/style.log):
Ruff checks and formatting passed. Only scientific definitions, code,
tests, report and maintained history changes are tracked.

Inspected raster proofs of seven PDF/PNG figure sets:
[validation design](../runs/a05c/figures/design.pdf),
[feasibility](../runs/a05c/figures/feasibility.pdf),
[complexity](../runs/a05c/figures/complexity.pdf),
[skill](../runs/a05c/figures/skill.pdf),
[amplitude](../runs/a05c/figures/amplitude.pdf),
[robustness](../runs/a05c/figures/robustness.pdf),
[decision](../runs/a05c/figures/decision.pdf).

Outer scoring took 338.14 s, assessment 7.14 s and figures 4.82 s.
Summed scientific-stage wall times ≈694 s (11.6 min), peak process
RSS 2.58 GB, approximately 807 MiB retained including the physical
subset. Regression tests took 35.91 s separately.
