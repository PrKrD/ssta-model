# A09 · What changes when incoming water carries a temperature anomaly?

28 December 2026 · F07 / H4 · **Outcome B**

At the same rates and on the same observed receiving layers, replacing zero
with a mapped base anomaly reduces exchange RMS by **59.7%**. That is a
large sensitivity, not a measured error in the ocean model. The two
temperatures share mapped observations. Even the historical 77.40% deep
variance increase recovers only **12.15% of the gap**. Retain the zero
incoming anomaly as a named limiting case, not a general physical closure.

## Evidence and design

Clean main and live origin/main matched A08
`32a6160913e3dc285667a3a414b51842da5a1265`. Its [receipt](../runs/a08/completion.json)
SHA-256 was `16956d5f61f749c6d3188769f2c07f2535b71564a01439524a527304d9fcb226`.
The original independent audit (SHA-256
`4d107860b125379d95809caaa34f25387af9c2859f026ed4f88c15900ad3ccde`)
motivates testing F07 alongside E2's fast deficit, not tuning against it.
The [declaration](../runs/a09/declaration.json), SHA-256
`7f313702d2aa6e2eb8289eb265a3e1d1eccd8248e999559a917760a3b367a4df`,
froze [rules](../configs/a09.toml), free space (205.49 GB) and 20,603
verified identities before new response statistics. It incorporates A08's
exact document transitions and the A/B/C/D/O seals, not blanket exceptions.
Historical execution records, not today's checkout, define past numerics.
No restoration, retired repository, new data or integration was needed.

The updated notes, S01, V01, V02-R, V03-C/D/E and A02–c distinguish physical
pairing from numerical loss, open boundaries and legacy face support. No
corrected-face historical trajectories are implied. A01b selection/cache
protections remain intact. O01/T, O02 and A06 define mapped temperatures and
their uncertainty. V04-A established available contrasts, B and D actually
forced the layer, C tested transfer, O compared exchange operators and O1
looked for independent matches. What remained was to measure direct overlap,
paired work by rate and coverage, absolute recovery by scale, and compatibility
with G/G2 and A08. H/H2, I/I2 and K/L do not validate local crossing velocities;
M/N and P/Q do not supply independent donors. A03 and A04a–c distinguish
resolved variance from transport work; A05–c and A07 do not identify
independent forcing. Neither archived L bulk nor F0 trajectories are used.

## 1 · What is zero incoming anomaly?

Take z positive up, fixed late-winter base −H, outward horizontal face volume
flux F positive (reverse the sign at the other cell). D=ΣF includes open
faces. Subduction velocity −D/area is positive down. U=max(D,0) enters from
below, L=max(−D,0) leaves; D=U−L in m³/s. For V=area×H and layer anomaly Θ,

    V(A+E) = −Σ F Θface + U B − L Θ
           = −Σ F(Θface−Θ) + U(B−Θ).

The second line adds DΘ exactly once to the horizontal flux form. Downward
export takes local water, so no additional gradient-form sink remains.
Import replaces local water with donor B. Shift all temperatures, including
the open inflow reservoir and donor, by the same constant and the pair is
unchanged. Holding B at zero while shifting Θ is not that test. Zero means
climatological incoming water in anomaly space, not zero absolute temperature
or no mass flux. Opposing fine divergences can cancel before the positive part;
this budget uses coarse net replacement, not gross overturning.

With λ=U/V in s⁻¹, k=86400λ in day⁻¹, E₀=−kΘ, Eᵦ=k(B−Θ), S=ΔE=kB in K/day.
At fixed Θ a same-sign larger donor reinforces, B=Θ cancels, an opposite
donor damps more. A fixed calendar-climatology donor is the zero case.
Tests and tables check

    Var(Eᵦ) = Var(E₀) + Var(S) + 2 Cov(E₀,S)
    Cov(Θ,Eᵦ) = Cov(Θ,E₀) + Cov(Θ,S)
    Wᵦ = Θ Eᵦ = −kΘ² + kΘB;   Σ V Wᵦ / 86400 = Σ U Θ(B−Θ).

W is instantaneous half-square work, not heat content ρcpVΘ. Its time
mean includes the product of means; centred covariance subtracts it. A finite
half-square change uses the midpoint times the increment. Neither positive
work nor a source variance alone gives integrated trajectory variance.
Horizontal discretization, diffusion and other residuals are separate.

## 2–3 · What is supported, and what falls back?

[Inventory figure](../runs/a09/figures/inventory.pdf) ·
[solver classes](../runs/a09/coverage.csv) · [matched statistics](../runs/a09/work.csv)

The 129,365 active solver cells span 2.28207×10¹⁴ m² and 2.88381×10¹⁶ m³.
Of **926.437715 Sv**, **807.786162 Sv (87.193%)** have mapped support;
**118.651552 Sv** use zero fallback (Sv=10⁶ m³/s). Full: 37,198 cells,
787.967218 Sv; partial: 1,088, 36.400840 Sv of which 19.818945 supported;
absent: 13,652, 102.069657 Sv. Another 77,427 have no applied import
(infinite time, not evidence of no physical exchange across masked fringes).

Left-inclusive days, 365 and 1095 day cuts. Solver counts and support are
not footprint counts. Last columns use **separately stratified**, matched
A/O footprints and area × calendar days; do not divide across grids.

|Days|Solver cells|Sv|Supported %|Footprints|RMS zero → mapped, mK/day|Reinforce %|
|---|---:|---:|---:|---:|---:|---:|
|<7|65|18.14|67.0|3|34.70 → 22.14|24.5|
|7–30|1,247|164.30|84.4|117|48.62 → 18.23|48.6|
|30–90|6,566|330.97|87.5|851|13.64 → 5.69|47.7|
|90–180|9,134|207.19|88.2|1,846|4.74 → 2.23|45.4|
|180–365|10,961|124.30|89.4|2,997|1.92 → 1.01|43.7|
|365–1095|14,022|68.79|90.0|5,323|0.755 → 0.423|42.4|
|≥1095 finite|9,943|12.73|91.7|8,040|0.175 → 0.109|41.8|

The fastest bin misses 33.0% but only 5.98 Sv versus 41.50 Sv at 30–90 d.
Coverage is 35.9/84.4/91.8% at H <50, 50–<150, ≥150 m; 80.6/91.0% north/south;
91.0/87.7/94.6/99.3% in North Atlantic/North Pacific/South Atlantic/southern
Indian masks. Open-adjacent versus interior: 45.3/93.7%; E3 geostrophic
speed ≥0.2 versus <0.05 m/s: 95.2/77.8%. Assuming only for illustration
|missing B|≤1 K, the pointwise omitted source is bounded by
86400×missing U/V times 1 K, domain area RMS ≤0.004429 K/day. This is
not an observed uncertainty interval. There is no estimate of missing B.

For r=γ/(ρcpH), nominal zero-donor time is 1/(r+λ) seconds, not the
realized persistence under advection, diffusion or correlated inputs.
Exchange dominates r over 19.90% of area, 26.03% of volume and 91.87% of U.
Mean atmospheric time 372.2 days becomes 281.1; deep 697.6 → 472.5.
Dominant area rises from 7.6 to 35.2% shallow to deep, 13.8 to 49.2%
slow to fast. Rate ratios, not ratios of averaged times, determine dominance.

## 4–5 · How much damping, and on which state?

[Work figure](../runs/a09/figures/work.pdf) · [baseline](../runs/a09/baseline.json)
· [endpoint work](../runs/a09/model_work.csv)

The primary comparison keeps Θ, U, geometry, masks, dates and weights fixed;
no other physical term changes. At each 1° footprint A sums overlap imports,
divides by footprint volume for λ and normalizes donor temperature by those
imports. Of 22,052 evaluation footprints, 19,177 complete positive ones
carry 805.352963 Sv. B's broader base-only support adds 2.433199 Sv.
For each native overlap j in solver cell i, bⱼ=Uᵢ×overlap area/active areaᵢ.
B sums valid bⱼBⱼ, **never** extends the covered average over missing water.
540,223 of 649,536 overlaps qualify. The prescribed flux is ρcpΣbⱼBⱼ/areaᵢ;
the full sink remains. Coarse reduction then volume mapping does not commute
with the A diagnostic (B reported 0.000815 K/day RMS difference).

|A/O 180 months|RMS zero → mapped (K/day)|Pooled Cov(Θ,E), K²/day|Positive work|
|---|---|---|---:|
|Area|.00487379 → .00196585|−.00105866 → +.00003511|42.81%|
|Incoming|.01745449 → .00653039|−.00681921 → +.00024519|43.61%|
|Deep incoming|.01526710 → .00555034|−.00507687 → −.00005274|41.92%|
|Deep <7 d incoming|.03490936 → .02197009|−.00770457 → −.00298536|25.33%|

Uncentred area work agrees at shown precision on this long record. Volume
work −.00099546 → +.00002043 K²/day integrates for mapped water to
+2.578×10¹⁵ m³ K². The locally centred descriptive −Cov(Θ,E)/Var(Θ)
is −.000167/day globally by area, +.000203/day deep by import. Neither
is a fitted replacement rate; do not invert it. First strictly deeper
recorded levels and area-weighted base instead give .00208510 and
.00194133 K/day on the same 19,177. The sign of tiny net work is fragile:
after forming tendencies locally, 456 complete 4° boxes give −.00002088
versus +.00002852 on their fine constituents; shifted boxes also reverse.
Only 18 original 8° boxes remain. See [scale controls](../runs/a09/work_scales.csv).

The distinct solver diagnostic trapezoids **work** at both endpoints
against that month's actual source, including fallback, day × volume over
51,938 importing cells. Holding each saved history fixed, zero → prescribed
in 10⁻³ K²/day: B0 −.217 → −.131; B1 −.440 → −.082; D0 −.337 → −.288;
D1 −.527 → −.206. Fully covered B0 −.215 → −.120, D0 −.308 → −.254.
Unlike the observed comparison, B0 RMS rises .00241 → .00813 K/day:
weaker negative work need not mean smaller tendencies on a different state.
These are not substep integrals. The half-day ABA solver (CFL .25) applies
monthly prescribed heating once through implicit quadrature, the sink at
Crank–Nicolson stage mean with native mass reduction including the shared
cap degree of freedom. No subsurface reservoir is debited.

## 6–7 · Where and when, and what controls sensitivity?

The rate multiplies the covariance; H affects both volume and the sampled
contrast. No independent ranking of correlated drivers follows. Of summed
absolute local time-mean volume donor work, 7–30 and 30–90 d account for
18.6% and 36.4%; deep H 43.7%. The largest 192 footprints carry 40.1%.
A08 fast layer flow (835 footprints) carries 44.1% on 4.33% of area;
upper area quartile of G mean layer gradient carries 71.6% on 22.7%.
Both exceed the frozen twice-area criterion. These are overlapping masks,
not independent replications or the solver E3 speed. Even within 30–90 d,
fast versus slow work relief is .01568 versus .00120 K²/day (265 versus
56); middle versus deep .01177 versus .00677 (485 versus 336). The three
<7 d footprints are all deep and descriptive only.

|Area mask|n|Work zero → mapped (10⁻³ K²/day)|Reinforce %|
|---|---:|---|---:|
|Gulf Stream|154|−8.903 → +.695|45.8|
|Extension|187|−10.435 → +.132|47.8|
|Kuroshio|625|−3.865 → +.344|46.8|
|Agulhas|840|−3.222 → +.106|46.3|
|Q3 complete Q90 subset with import|88|−3.807 → +.126|44.2|
|Southern Ocean ≤45°S|6,625|−.653 → −.013|40.7|
|Supported interior|16,725|−1.088 → +.041|42.6|
|Support boundary|1,396|−.852 → −.006|44.3|

Local winter/summer (DJF/JJA reversed south) mapped RMS .001600/.002191,
work +.00000274/+.00004716 and reinforcement 42.45/42.86%. Season affects
magnitude more than frequency of reinforcement. Across 2004–08, 2009–13,
2014–18 area RMS falls 56.9/59.0/61.7%; incoming 59.1/62.1/64.9%.
Omitting each block gives area reductions 58.1–60.5%; 2008+ gives 60.4%.
Both weights pass ≥25% RMS reduction and ≥50% removal of negative mean
work (sign reversal counts as full relief) in all three blocks, not just
the required two. Thresholds test material fractions of O's large effects,
not significance. Common climatology and spatial dependence preclude
independent-trial uncertainty claims.

## 8 · How independent are the temperatures?

[Overlap](../runs/a09/overlap.csv) · [level covariance](../runs/a09/level_covariance.csv)

RG ArgoClim 2019 monthly mapped analyses, January 2004–December 2018,
58 pressure levels: reconstruct ARGO_TEMPERATURE and ARGO_SALINITY from
their MEAN + ANOMALY fields. As in O01-T, the in-situ ITS-90 and Practical
Salinity interpretation is qualified, not newly provider-certified. Use
SA_from_SP at the recorded location and pressure and pt0_from_t to 0 dbar
**before** vertical interpolation. Depth is −gsw.z_from_p at local latitude.
Use the exact depth or adjacent valid levels bracketing each native H,
linear in depth, no missing bridge or extrapolation. The layer instead
uses a surface cap, piecewise linear integral through H and volume weighting.
Require all 180 months and subtract separate 15-member calendar means.
The June 2007 flagged value stays unchanged. B is a mapped geometrical
base sample, not a finite-thickness reservoir, trajectory or upstream float.

For transformed levels X, Θ=wᵀX, B=vᵀX, so Cov(Θ,B)=wᵀΣv. Reconstructing both
absolute fields from 306,155 used level/column pairs per month passed all
180 months. Weighted mean shared levels 3.145 (multiple native H per column),
weight cosine .227, layer weight on donor levels .146 (.300/.148/.127 by
increasing H; .161 north/.138 south, .192 Extension). Equal-month covariance
.202587 K² splits into .043246 from the layer's shared levels against B
and .159341 from the rest. Neither is an error fraction. For hypothetical
unit independent level errors, mean wᵀv=.04898 and contrast variance .54238;
a unit common additive error gives covariance one and zero contrast error.
Actual mapped error Σ is unavailable. Shared salinity, interpolation,
reference, mapping and genuine vertical coherence all matter.

Day-weighted, locally centred receiver/donor variances .21043/.26198 K²,
covariance .202653 K², r=.8631, B-on-Θ slope .9630, variance ratio 1.245.
O1 found no independent deep rapid matches; an isolated trajectory elsewhere
does not validate crossing temperatures. Separating errors would need
withheld collocated profiles or compatible error covariances; identifying
actual donors would also require independently constrained crossing paths
and rates. No such input was invented.

## 9 · Fast variability or slow memory?

[Memory figure](../runs/a09/figures/memory.pdf) · [lags](../runs/a09/lags.csv)
· [seasons](../runs/a09/season.csv) · [cospectra](../runs/a09/cycles.csv)

Positive lag means B precedes Θ. Equal-month, locally centred area correlations
at +1/−1 are .434/.483 and +12/−12 .029/.066. Lag-one B, Θ and mapped E
autocorrelations are .501, .550 and .246. Pooled winter-to-winter B→Θ
correlation .020 versus summer .028: no special winter return or longer
donor persistence here. Shared mapping and atmospheric history confound
direction. Missing periods never supply adjacent pairs.

Demean locally, divide real FFT by record length, double positive paired
bins except Nyquist, sum real conjugate products then area average. Parseval
and both signed identities checked; apply each k **before** aggregation.
Equal month spectra need not equal calendar-day work.

|Period|Θ / B / cross (K²)|E₀ / S / 2 cross / Eᵦ (10⁻⁶ K²/day²)|Cov(Θ,E₀) → Cov(Θ,Eᵦ) (10⁻⁶ K²/day)|
|---|---|---|---|
|<1 yr|.09941 / .13558 / .09865|15.519 / 20.160 / −32.949 / 2.731|−632.02 → +32.71|
|1–7 yr|.07059 / .08377 / .06537|5.638 / 7.206 / −11.912 / .932|−287.87 → +5.23|
|>7 yr|.04037 / .04254 / .03856|2.595 / 2.878 / −5.271 / .202|−138.45 → −2.87|

Fast donor power is large but cancellation is strong in every band.
Relative attenuation is greatest in just two slow bins, not evidence for
decadal skill. The 60-month integrations have no >7-year bin. Their
variance recovery preferentially affects interannual rather than fast power.

## 10–11 · Integrated historical response and the remaining gap

[Response figure](../runs/a09/figures/response.pdf) · [states](../runs/a09/trajectories.csv)
· [paired changes](../runs/a09/pairs.csv)

B uses annual24 intercept-free turbulent and anomalous Ekman reconstruction;
D uses original unreconstructed ERA5 counterparts. Each pair has its own
contemporaneous no-advection/no-obduction control with damping and diffusion,
common physical-time interpolated artificial inflow, local outflow and zero
initial anomalies. Both use fixed CNES/E3, γ=16.072239642825945 W m⁻² K⁻¹,
ρ=1025 kg/m³, cp=3990 J kg⁻¹ K⁻¹, κ=1000 m²/s. Only 1 enables the same
source (SHA-256 `8156d7cc93134afabe4cd8a12144b2e09b061c4c41e16f24e3515066a664ed4e`).
Checked all 480 hemisphere/case/month identities, applied tendencies and
mapped endpoints. No refit or five-year source recentering; annual24 keeps
its 1979–October 2026 reference. February 2008–January 2013 forcing labels
pair 60 completed states (1 March 2008–1 February 2013) with monthly Argo,
not the initial zero or synchronous instantaneous observations. O02 volume
mapping then area-weighted local temporal variance, equal monthly samples.

|Pair|Zero → prescribed K²|Observed K²|Increase K² (%)|Gap closed|Remaining K²|
|---|---|---:|---|---:|---:|
|B|.042920 → .053469|.181189|.010549 (24.58%)|7.63%|.127720|
|B deep|.021705 → .038506|.159940|.016801 (77.40%)|12.15%|.121433|
|D|.066085 → .073237|.181189|.007152 (10.82%)|6.21%|.107953|
|D deep|.026282 → .038846|.159940|.012564 (47.80%)|9.40%|.121094|

Gap closure divides change by observed minus zero, not by zero. For paired
difference δ, change=Var(δ)+2Cov(zero,δ): .0083304+2(.0011093) for B,
.0083346+2(−.0005913) for D. Var(δD−δB)=.00000204 K², whereas D minus B
variance gain is −.003397 K². Covariance, not a large nonlinear state
interaction, explains much of the nonadditivity.

Regional-mean variance B .000598 → .000620, D .000831 → .000945 versus
.001026 K²; spatial departures account for .010527/.007038 K² of gains.
Variance-map correlations improve .243 → .515 and .265 → .444; locally
centred target r .350 → .442 and .251 → .346, RMS .414 → .391 and
.450 → .426 K. Yet persistence .794 → .810 and .740 → .747 moves away
from observed .576. Subannual gap closure 3.20/3.11%, 1–7 yr 15.02/12.10%;
connected 1°–4° within-box contrast recovery 2.91/2.13%, shifted 2.79/2.03%.
Thus geographical correspondence improves as well as amplitude, but both
pairs fail the ≥20% fast and contrast recovery requirement despite ≥.1
pattern gain and ≤.02 lag-one increase. D changes the control too; neither
pair tests prediction independent of the mapped target.

## 12 · Does this fix A08?

[Matched G comparison](../runs/a09/budget.csv). No. Use actual B solver
source, mapped by G's volume operator and averaged over adjacent half-months
with their actual durations; not A's footprint contrast. On 59 shared
intervals, 18,513 footprints, required Y unchanged, evaluated pair T=A+E₀,
R₀=Y−T, Rᵦ=R₀−S=Y−(T+S). RMS .0290964 → .0285680 K/day reproduces G.
Locally centred Cov(R₀,S)=+.00002038 K²/day²; Cov(Y,T) −.00001548 →
−.00000907. Projection Cov(Y,T)/Var(T) −.02758 → −.01665, r −.04282 →
−.02547. For 7–30 days (53, mapped constant-tracer sink) slope −.0141 →
+.0096, ≥1095 days −.0363 → −.0344. Complete 8° boxes .0820 → .1044,
shifted .0967 → .1176. No tested global scale/origin reaches both +.2
slope and +.1 correlation. This is not A08's full record or independent
evidence of corrected dynamics.

## 13 · Rate variability versus donor variability

[Regional O products](../runs/a09/variable.csv). On O's 304 thermal
four-face locations use area-base minus absolute layer C and that operator's
positive divergence. For equal-year calendar means (bar) and departures,

    (kC)' = k̄ C' + k' C̄ + k'C' − mean_calendar(k'C').

The three terms and all pairwise cross products reconstruct the squared
day-area RMS. Deep DUACS with conditional shear (122) gives .007664,
.061573, .009279 K/day respectively; full .062793 versus .012066 using
only kC'. All 122 switch incoming eligibility. Mean positive divergence
exceeds positive mean divergence by 42.898 Sv summed here; constant CNES
surface gives zero difference. Rate fluctuations acting on background
contrast matter greatly in this conditional calculation. It neither measures
true rates nor licenses changing the fixed historical operator.

## 14–15 · Limiting case and decision

For the isolated column dΘ/dt=F−rΘ+λ(B−Θ), harmonics with exp(iωt) give

    Θ̂ = (F̂+λB̂)/(r+λ+iω)
    PΘ = (PF + λ² PB + 2λ Re PFB) / ((r+λ)²+ω²).

[Dimensionless examples](../runs/a09/transfer.csv) use r=1, unit forcing.
At λ=1 and zero frequency, zero, in-phase, quadrature and opposing unit
donors give power .25, 1, .5 and 0. Independence removes the expected cross
term, not donor power. A persistent donor contributes at low frequency;
high-frequency power falls as ω⁻² for fixed inputs. λ→0 recovers the
atmospheric response; large λ tracks prescribed B at fixed ω. B=αΘ instead
changes the denominator to r+λ(1−α)+iω; α=1 cancels exchange, not independent
forcing. One layer cannot store a separate water parcel's thermal history.
This does not prove a second prognostic layer necessary.

**B.** Zero is defensible as an explicit no-incoming-anomaly limit only.
A mapped replacement is neither self-contained nor independently validated.
V04-C's authenticated held-out constrained tendency MSE gain (13.7793%)
did not resolve transfer: generalized exchange variance roughly sixfold the
observed comparator, weak state transfer and excess persistence. No specific
independent replacement is established as necessary before V05. Do not
compensate with stochastic atmospheric variance or assume independent
innovations: donor–forcing covariance changes power. No accounting defect
found. Recommend only A10/F13, the paired heat–volume reference-invariance
audit of Q2b/Q3 attribution. No later stage authorized or begun. V04-R
remains after audits before deferred V05; historical γ through replay,
16 W m⁻² K⁻¹ only for the future V05 reference.

## Reproduction and preservation

Use the project venv at the A08 base with only new A09 code/config overlaid,
original evidence paths and a fresh output location in a separate checkout.
Original freeze: `python -B experiments/a09.py`; for replay **instead** place
the original declaration in fresh runs/a09 (free space is host-dependent).
Never replace an existing product. From the repository root in zsh:

```sh
export PYTHONDONTWRITEBYTECODE=1 OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 MPLBACKEND=Agg MPLCONFIGDIR=$TMPDIR/a09mpl
py=.venv/bin/python
$py -Bu experiments/baseline_a09.py gates
$py -Bu experiments/baseline_a09.py bench
$py -Bu experiments/baseline_a09.py native
$py -Bu experiments/observed_a09.py bench
$py -Bu experiments/observed_a09.py variable
$py -Bu experiments/observed_a09.py all
$py -Bu experiments/solver_a09.py budget
$py -Bu experiments/solver_a09.py inventory
$py -Bu experiments/response_a09.py
$py -Bu experiments/levels_a09.py bench
$py -Bu experiments/levels_a09.py all
$py -Bu experiments/assess_a09.py
$py -Bu experiments/plot_a09.py
export SSTA_A02B_HISTORY=1 SSTA_A02C_HISTORY=1 SSTA_A05_HISTORY=1 SSTA_A05B_HISTORY=1 SSTA_A05C_HISTORY=1 SSTA_A06_HISTORY=1 SSTA_A07_HISTORY=1 SSTA_A08_HISTORY=1 SSTA_A09_HISTORY=1; /usr/bin/time -l .venv/bin/python -B -m pytest -p no:cacheprovider -q tests/test_{donor_work,argo_fixed_layer,argo_thermodynamics,paired_exchange,prescribed_subsurface,subsurface_anomaly,subsurface_memory,vertical_exchange_adequacy,transport_sampling,feedback_identification,surface_feedback,effective_surface_exchange,expanded_annual_forcing,expanded_forcing,forcing_characterization,forcing_representation,atmosphere_skill,pressure_ridge,constrained_pressure,unreconstructed_forcing,radiative_forcing,fixed_layer_baseline,fixed_layer_depth_audit,reference_integrity,wet_faces,connectivity_response,observation_uncertainty,observed_heat_budget,spatial_temporal,long_reference_analysis,transport_representativeness}.py
.venv/bin/ruff check --no-cache .
.venv/bin/ruff format --check --no-cache .
```

Scaled identities rtol 10⁻¹⁰, absolute 10⁻¹³ near zero, variance floor 10⁻¹⁶.
[Tests](../runs/a09/finaltests.log): 298 passed, one existing Starlette
deprecation warning. The initial checker compared inactive NaNs to geometry
placeholders; the corrected gate verifies the exact finite mask and every
active value. A benchmark duplicate column name was corrected before the
matrix. Keep first logs and draft plates as non-authoritative; use gates2,
verticalbench2 and figures. No historical evidence was rewritten.

Measured with /usr/bin/time -l: two-month native and raw-level probes 3.63
and 3.93 s, 1,000-footprint probe 3.29 s. Full native 16.19 s, observed
47.48 s, streamed levels 21.85 s, inventory 18.20 s, response 9.73 s,
budget 5.45 s. Peak analysis RSS 1.182 GB, including regression runs
1.660 GB. Below 4 GB and 1 GB retained limits. Compact tables, masks and
figures only; generated evidence local, outside Git.

Publication-only: run [seal script](../experiments/seal_a09.py) with
`verify` after live updates, `seal` after staging and `complete` after
verified push. [Integrity](../runs/a09/integrity.json) records source and
output hashes, lengths and exact predecessor document transitions;
[completion](../runs/a09/completion.json) binds publication and integrity.
The [decision checks](../runs/a09/decision.json) are separate from publication.
