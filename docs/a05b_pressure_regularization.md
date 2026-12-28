# A05b — Does shrinking turbulent slopes improve geographical prediction?

28 December 2026 · offline independent audit · no production or ocean change

## Evidence and scope

Clean main and remote at 6d32ec7fc38ebf4467c3de598ef444bc176cd4c8;
194 GiB available. Authenticated [A05](a05_atmospheric_basis_and_truncation.md)
[completion](../runs/a05/completion.json) SHA-256
2691ef1c111aa4b0c7b4a3a63f642f42c61ccde00833ad6e9fedcbeeb052afc6.
The [declaration](../runs/a05b/declaration.json), SHA-256
cc17890896a6768a1c89cb549eb875eb5995d22edef69c1bfc471527826e4b35,
binds 7,092 identities including A05 products, the three prior live-history
transitions, source, inputs and [frozen design](../configs/a05b.toml).
No missing inputs, downloads, archive restoration or retired checkout.
[Completion](../runs/a05b/completion.json) records the new exact transitions.
Historical operators, audit selection/cache corrections and original evidence
are unchanged.

The question left by F05 and A05 is narrower than whether more variability
would help the ocean. V03-B/B2 motivate annual pressure regression; seasonal
fits are not reintroduced. V04-D's realized rates and V04-E/F's joint F72
coordinates are not pressure predictions. V04-J changed the flux budget,
and J2 demonstrated damping sensitivity. A03 and A04b motivate testing
spatial contrast; A04c's short refinement result is not a multiyear
attribution. None supplies independent validation of a new ocean model.

## What was fitted

Use A05's 574 paired months, ERA5 pressure in hPa, separately by hemisphere
20°–90°, square-root cosine latitude weighting, training calendar means,
descending training covariance EOFs and unit sample SD scores. No time
trend, lags, extra predictors, intercept or seasonal slopes. A is downward
latent plus sensible heating; E is the original anomalous stress-driven
Ekman heating across the fixed wet background gradient. Positive warms.
Active-area averaging, division by 1025 × 3990 × fixed winter H and
multiplication by 86400 yield K/day; retain volume projection including
the shared cap and the original O01 map to 22,052 common O02 footprints.
The fixed linear mapping commutes with regression, **not** generally with
thermal filtering. Reanalysis exchange can include ocean feedback.

For n training rows, ZᵀZ=(n−1)I to 2×10⁻¹¹ absolute. Differentiating
||Y−Zβ||²/(n−1)+λ tr(βᵀWβ) gives (I+λW)β=ZᵀY/(n−1).
Thus multiply each OLS slope by sₖ=1/(1+λwₖ); conditional effective
degrees of freedom per location equal tr[Z diag(s) Zᵀ/(n−1)]=Σs.
This excludes learning the EOFs, climates and tuning. No test-set
orthogonality is assumed.

|Code|Turbulent slopes|Ekman slopes|
|---|---|---|
|M0 / M1|24 / 72 unpenalized|24 / 72 respectively|
|T24, T36, T48|24, 36, 48 unpenalized|72|
|E24|72 unpenalized|24|
|M2|w=1, amplitude control|72|
|M3|w=(k/24)², smooth rank taper|72|
|M4|w=Λ₂₄/Λₖ, stronger for weak pressure directions|72|
|M5|w=[max(k−24,0)/48]², preserve leading 24|72|

M2 gives exactly Â/(1+λ) at **every** test date, hence cannot alter
that map's relative pattern. The sum can still change pattern because
E is fixed. With dimensional scores Z√Λ the coefficients become
β/√Λ: ordinary ridge there with strength λΛ₂₄ is precisely M4, not
another family. Reject eigenvalues ≤10⁻¹² of training trace. λ=0
recovers OLS. The grid 0 and powers of ten −4 through 3 covers near
identity through strong suppression (at unit weight, .99990 to .000999).
The M5 leading plateau is intentional. No grid extension.

## Separation, scoring and reproducibility checks

Outer start years 1979/1989/1999/2009/2018, ending October 2026;
120/120/120/108/106 months. Each of the four other whole blocks is held
out in turn inside training. Each three-block fit recomputes calendar
means, pressure basis, scaling, ordering and both slope fields. The
full-record reference cancels: for training calendar subtraction C and
any monthly field L, C(X−L)=CX. Hence C G Cᵀ from the streamed pressure
Gram is sufficient; only its training submatrix enters diagonalization.
The same identity applies to A05 response anomalies. Only the pressure
of a held month predicts its heating. Geometry, H, γ and the gradient
remain conditioned on, and later years may train earlier tests. This is
blocked generalization, not forecasting or external physical validation.

Minimize pooled inner combined 1°–4° SSE divided by training-climate
anomaly energy, equal months and physical area. One shared strength
limits flexibility. Select within family and jointly (Nested, primary);
ties within 10⁻¹² prefer lower λ then lower family number. Refit on four
blocks. The [inner ledger](../runs/a05b/inner.csv) uses the weighted
within-connected-4° residual on 1° footprints. With residual target
R after E and turbulent slope contrasts B, numerator = ||R||² −
2 Σ sₖ ⟨R,ZₖBₖ⟩ + sᵀ[(ZᵀZ) ⊙ (B diag(area) Bᵀ)]s.
Checked against explicit fields. No tuning using outer scores.

[Baseline checks](../runs/a05b/baseline.csv) preceded tuning. Rebuilt
both pressure Grams from original fields, matched eigenvalues, all
full and fold scores up to sign, historical Annual24 applied fields,
P72 normal equations, A/E/sum held skill and all unshifted global
1/2/4/8° error and target moments including fast power. The thermal
stage also rebuilt original rates, checked runtime maps and H conversion,
mapped fields and both A05 thermal error arrays. All regional baseline
skills are checked again at pooling.

Skill = 1 − Σerror²/Σtarget², never subtract a held climatology.
Within-bin residual power equals fine minus coarse power; the 1°–2°
and 2°–4° terms add. Both A03 origins use fixed connected partitions.
Fast means >1 through 6 cycles/year, one contiguous block at a time,
rectangular FFT with DC excluded, equivalent to A05 one-sided power.
At each applied cell use the A05 periodic month-end transfer with
a=exp[−γ(365.25/12)86400/(ρcpH)], γ=16.072239642825945 W m⁻² K⁻¹:
multiply heating by (1−a)/[γ(1−a exp(−iω))] before geographical
mapping. Periodic endpoints, no transport, diffusion or exchange with
other layers. No FFT of concatenated test blocks.

[Scores](../runs/a05b/scores.csv) include fold, pooled and primary
delete-one totals without refitting. Bias is prediction minus truth;
variance and covariance center pooled area–month observations, residual
is truth minus prediction. These are not A05 full-fit cellwise variances.
Slope is target on prediction, descriptive only. Pattern r averages
defined monthly spatial correlations. Skill uses uncentered MSE, K²/day²
or K² for thermal rows. Suppress ratios at denominator ≤10⁻¹². Regions,
neighbouring months and overlapping refits are not independent replicates.

## Results — better contrasts, worse local prediction

[Inner choices](../runs/a05b/chosen.csv) selected **M4, λ=10 in all five
outer fits**, not the best family chosen after testing. M3 also selected
10 throughout. M2 chose 10,10,1,1,1; M5 chose the grid ceiling 1000
throughout, not proof of an optimum beyond it. Inner M4 contrast scores
14.41–17.18%. Conditional turbulent df per hemisphere: M4 8.96–9.79,
M3 10.63, M2 6.55 or 36, M5 25.84, versus M1 72. In the first north fit
M4 retained .793/.091/.019/.007 of slopes 1/24/48/72. Even leading
modes are affected: this is not just suppression of the last 48.

Pooled outer skill (%), each column against its own target second moment.
C denotes 1°–4°; fast C uses that contrast above 1 cycle/year. Θ denotes
local filtered temperature, not observed ocean temperature.

|Fit|A|E|Sum|A C|Sum C|1°–2°|2°–4°|Fast C|Θ|Θ C|
|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|
|M0|25.41|57.34|33.72|1.31|12.02|9.56|13.73|14.71|13.05|6.74|
|M1|29.63|71.72|38.52|−6.02|8.84|5.56|11.12|11.09|16.96|5.39|
|T24|25.41|71.72|35.38|1.31|14.71|12.43|16.29|18.15|13.99|7.66|
|T36|29.19|71.72|38.31|.10|13.71|11.01|15.59|17.00|14.73|7.05|
|T48|30.06|71.72|38.96|−1.86|12.16|9.22|14.20|15.32|15.73|6.17|
|E24|29.63|57.34|36.13|−6.02|5.89|2.70|8.10|7.31|15.68|4.63|
|M2|18.69|71.72|30.13|2.95|15.93|14.19|17.14|19.53|16.03|7.87|
|M3|18.23|71.72|29.80|3.36|16.36|14.75|17.47|20.08|14.17|8.14|
|M4 / Nested|17.66|71.72|29.36|3.54|16.51|14.97|17.58|20.23|14.88|8.18|
|M5|27.01|71.72|36.63|1.61|14.90|12.50|16.57|18.41|14.39|7.67|

**Attribution.** Increasing E alone from M0 to T24 adds 2.68 contrast
points. Holding E72 fixed and adding turbulent modes from T24 to M1
loses 5.86 points, despite gaining 3.14 local points. At E24 the same
extension loses 6.14 contrast points. P72 overfits **turbulent spatial
contrasts**, not all turbulent variation. M5 is close to T24. T48's
strong local score is descriptive, not a post hoc selection.

**Amplitude versus geography.** In (mK/day)², M1→Nested local combined
MSE rises 28.656→32.928, while contrast MSE falls 6.965→6.379.
Combined bias changes from −.0016 to −.0041 mK/day. Combined predicted
variance falls 26.610→9.894, contrast variance 2.847→1.492, turbulent
variance 18.604→2.510. Predicted A–E covariance falls +.772→+.461
(M2 +.240); sum prediction–residual covariance flips −4.326→+1.896.
Thus a contrast score can improve while the contrast field gets weaker.

Turbulent SD / target falls .713→.262; calibration slope .791→1.787
and pooled correlation .564→.468. Mean monthly turbulent pattern r
is .548 for both M1 and M2, .453 for M4; sum pattern r .613/.536/.528.
Combined contrast correlation does improve .378→.408, but M2 reaches
.402. Uniform shrinkage alone recovers 7.09 of the 7.67 contrast
points; the extra .58 is below the frozen one-point distinction. No
general improvement in geographical fidelity follows from the lower
contrast MSE.

[Mode groups](../runs/a05b/groups.csv) sequentially added 1–24, 25–48
and 49–72 to held A predictions. Equal-weight means across ten hemisphere
refits: +25.40/+4.67/−.43 points M1 versus +16.79/+.77/+.07 M4.
These increments include cross terms, not orthogonal test variances.
[Slopes](../runs/a05b/coefficients.csv) give per-mode RMS and geographic
variance within each fit. For [stability](../runs/a05b/stability.csv)
apply each fitted map to the same 574 pressure anomalies (common monthly
reference for this diagnostic only). Pairwise area-weighted prediction
RMS differences M1/M2/M4/T24 are 1.651/1.355/.419/1.092 mK/day;
mean cosines .931/.931/.968/.955. This avoids sign/rotation comparisons
of different EOF coordinates. Smaller amplitudes mechanically reduce RMS;
greater agreement is not a measurement of estimation variance alone or
proof of physical stationarity.

### Robustness and physical cost

Nested minus M1, percentage points. Neither the local loss nor contrast
gain is confined to a single period.

|Block start|Contrast|Local|Θ|Contrast vs M2|
|---|---:|---:|---:|---:|
|1979|+11.15|−8.71|−3.68|+1.60|
|1989|+10.00|−9.53|−4.29|+1.52|
|1999|+8.50|−8.54|+1.91|+.40|
|2009|+6.89|−10.39|−.27|+.15|
|2018|+3.86|−8.69|−2.84|−.24|
|Pooled|+7.67|−9.16|−2.08|+.58|
|Delete-one range|+6.96 to +9.00|−9.32 to −8.87|−2.88 to −1.55|+.37 to +.87|

No omission rescues the primary safeguards. M2's pooled thermal loss
.93 passes narrowly but omission changes it to −2.51 through +1.22;
T48's thermal gate also changes. Neither passes all screens. Shrinking
incremental gains across blocks are not an estimated climate trend.

Global shifted contrast gain +7.74; north/south +7.01/+8.41 original
and +7.12/+8.44 shifted. Q90 +1.76, Gulf Stream +5.75, extension
+7.13, Kuroshio +10.64, Agulhas +9.78 and interior +8.46. Local sum
skill worsens in every support, north −7.02 and south −11.74. DJF,
MAM, JJA and SON global local scores fall from 45.23/38.72/28.48/36.32%
to 34.36/27.97/23.75/27.81%. Fast local skill falls 43.46→31.98%.

H <50, 50 to <150, ≥150 m: contrast gains +8.27/+8.44/+7.00,
thermal skill 20.15→16.03%, 14.01→12.36%, 27.56→24.42%.
Gulf Stream and Kuroshio thermal changes are positive (+.24/+2.07)
but Agulhas −5.32. Filtered variance retention falls 49.10→21.28%;
fast filtered local skill 40.09→31.31% despite fast filtered contrast
8.47→16.21%. Local thermal inertia does not remove the tradeoff.

## Decision D — incompatible objectives

[Mechanical decision](../runs/a05b/decision.json): +7.67 vs P72 (≥3),
+4.49 vs Annual24 (≥2), +1.80 vs T24 (>0), positive in 5/5 blocks,
both hemispheres and alternate origin. Against M2, 4/5 positive but the
pooled margin is below one point. Both one-point local safeguards fail.
No simpler control meets the joint screens. These are practical screens,
not significance tests. A robust contrast gain and robust loss elsewhere
leave the value of regularization for the **joint** objective unresolved.

**One recommended investigation:** repeat the same nested comparison
with the two one-point local and thermal constraints imposed *inside*
selection, maximizing contrast only among eligible candidates, with
unregularized P72 as fallback. Keep the existing grid, inputs and outer
screens. This tests whether the tradeoff reflects the contrast-only
objective. It would reuse known blocks, not constitute fresh external
confirmation. Not authorized or begun. No production change, A06 or V05.

The evidence supports an estimation problem for some high-order structure,
not a quantitative split between noise and missing physical information.
Pressure sufficiency, unrepresented physics, reanalysis uncertainty,
feedback and the recoverable historical model–Argo variance fraction
remain unresolved. No residual reinjection is inferred.

## Reproduction and retained evidence

In an isolated reproduction environment at the original absolute path
mapping, use the base commit and its document bytes, overlay only the
A05b code/config/tests, retain authenticated predecessor dependencies
and seed an otherwise fresh runs/a05b with the exact archived declaration.
Never overwrite an existing run. Original invocation was
` .venv/bin/python -Bu experiments/a05b.py` (freeze and both Grams).
Free disk is recorded at freeze, so do not regenerate the declaration
for reproduction. Verify the archived inputs and rebuild both Grams. Use the project
environment, assertions enabled, from the repository root:

```bash
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1
export PYTHONDONTWRITEBYTECODE=1 MPLBACKEND=Agg
export SSTA_A02C_HISTORY=1 SSTA_A05_HISTORY=1 SSTA_A05B_HISTORY=1
PYTHONPATH=experiments:src .venv/bin/python -Bu -c 'import a05b as a; a.a03.verify(a.p.read(a.D/"declaration.json")["inputs"]); a.gram("north"); a.gram("south")'
.venv/bin/python -Bu experiments/tune_a05b.py baseline
.venv/bin/python -Bu experiments/tune_a05b.py bench
.venv/bin/python -Bu experiments/tune_a05b.py full
.venv/bin/python -Bu experiments/thermal_a05b.py
.venv/bin/python -Bu experiments/evaluate_a05b.py
.venv/bin/python -Bu experiments/assess_a05b.py
.venv/bin/python -Bu experiments/plot_a05b.py
/usr/bin/time -l .venv/bin/python -B -m pytest -p no:cacheprovider -q tests/test_{pressure_ridge,atmosphere_skill,original_sources,expanded_annual_forcing,expanded_forcing,f72_historical_forcing,forcing_characterization,forcing_representation,radiative_forcing,surface_feedback,effective_surface_exchange,unreconstructed_forcing,spatial_temporal,regional_refinement,historical_work,connectivity_response,reference_integrity,era5_comparison,prescribed_subsurface}.py
.venv/bin/ruff check --no-cache .
.venv/bin/ruff format --check --no-cache .
```

[Preflight](../runs/a05b_preflight.log) 92.38 s; baseline 10.54 s;
[one outer benchmark](../runs/a05b/bench.log) 5.88 s, .94 GB;
all inner fits 25.68 s. Thermal and outer reductions overlapped
(247.84 and 257.39 s); pooling 2.79 s and graphics 6.78 s. Summed
stage wall times 649 s including benchmark, not elapsed time with
overlap. Largest process RSS 1.62 GB; overlapping process peaks sum
to ≤3.00 GB. About 21 MiB retained. [Regression](../runs/a05b/verified.log)
and [style](../runs/a05b/style.log) logs cover 181 passing tests including history-enabled regression,
analytic and synthetic checks, lint and formatting. No scientific data
or generated results committed.

Rendered PDF/PNG plates and inspected all eight raster proofs:
[penalties](../runs/a05b/figures/penalties.pdf),
[nesting](../runs/a05b/figures/selection.pdf),
[skill](../runs/a05b/figures/skill.pdf),
[channels](../runs/a05b/figures/channels.pdf),
[mode groups](../runs/a05b/figures/modes.pdf),
[regions](../runs/a05b/figures/regions.pdf),
[thermal](../runs/a05b/figures/thermal.pdf),
[decision](../runs/a05b/figures/decision.pdf).
