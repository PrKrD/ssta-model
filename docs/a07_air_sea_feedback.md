# A07 — What does the pressure-driven surface exchange identify?

28 December 2026 · independent audit F04 · offline, historical

**Outcome B. Retain the historical configuration as conditional emulation.**
The estimated damping is reproducible. It is not a universal causal feedback.
Pressure predicts part of the observed SST signal, but this prescribed
component is not a second derivative of exchange with respect to the simulated
state. Adjusting the source and restoring observed SST improves withheld
exchange. With a fixed-layer observation instead, the gain is small and can
reverse. Neither experiment predicts the change in an ocean trajectory.

## Scope, evidence and decision criteria

Clean main and remote started at A06
`7f299cf209a29cbbea14d9813cd504cb52530f40`, [receipt](../runs/a06/completion.json)
SHA-256 `7edcf297e32b7f96bd0271a0130f2668c05e209b75d5cee3da9b5ed8508aff73`.
That is the analysis base, not the numerical version that generated B0.
[Declaration](../runs/a07/declaration.json) SHA-256
`cf6a86d07990a10a93855aa440b9e96909a5f7c6b22bff5cd0198a5508ee9bf3`
froze [design](../configs/a07.toml) and 7,310 input identities before
new results. It carries forward A06's three explicit document transitions,
the original audit (F04, H2 and Appendix 2), model notes, retained data and
historical seals. Only current histories and F04 register entries transition
at closeout. No retired repository access, restoration, new datasets,
production changes, tuning, trajectories or subsequent investigations.
Use A01b case verification, no substitution of A02-corrected trajectories.

Practical screens, not significance levels: 2 W m⁻² K⁻¹ scalar movement
(about a quarter of the J2 one-sided bracket), 5 W m⁻² RMS substitution
error (below V03-H winter mismatch), 10% combined variance or contrast
change (below V03-G's original 25% combined tendency change), and 1%
aggregate same-target MSE gain with improvement in at least four of five
blocks including the last. Inspect geography, sign and comparisons with
the same ocean information. A conditional gain alone cannot promote a new
source. [Decision record](../runs/a07/decision.json).

## Three questions, three estimands

* **A — historical emulation:** what exchange patterns accompany the
  observed pressure sequence under the historical closure? Correlated ocean
  information is permissible if disclosed. This is not a free forecast.
* **B — autonomous forcing:** what would heat an independently evolving
  ocean? Requires separation of atmosphere-driven variability from the
  realized ocean response, including pressure feedback and residual memory.
* **C — effective exchange:** what predicts realized exchange given a
  fixed-winter-layer anomaly? A regression or lag ratio need not measure
  a physical response to an intervention.

The [original notation](notation.md) distinguishes surface S from Θ, the
potential temperature anomaly (0 dbar) averaged through geographically
varying fixed late-winter H. No changing mixed-layer depth. Monthly
downward-positive ERA5 latent **avg_slhtf** plus sensible **avg_ishf**
(235034/235033) gives realized turbulent Q in W m⁻², no sign reversal or
accumulation conversion. The working Annual24 model uses

    turbulent exchange = P(Q) − γ Θmodel
    total surface-related source = P(Q) + P(E) − γ Θmodel
    local temperature tendency = 86400 × source / (1025 × 3990 × H)  K/day.

E = −ρcp M·∇Θ̄, M=(τy,−τx)/(ρ f), from anomalous stress on ocean
(235041/235042, N m⁻²), with the original fixed wet gradient and zero
unsupported contribution. No radiative term here. Native 0.25° rates
average by active spherical area into 0.5° parents. Parent mass geometry
is volume V=ΣAH. [Diffusion step](../src/ssta_model/core/diffusion.py)
uses γA/(ρcp V) relaxation with the Crank–Nicolson stage average, not a
second application at the saved endpoint. Actual transport, boundaries
and calendar steps are unchanged. The all-month ice screen calibrates
γ; it does not switch production damping off seasonally.

[Annual24](v03b2_expanded_annual_forcing.md) is the year-round experimental
reference, not the original 12-PC default or rejected seasonal fit. Each
hemisphere separately, all longitudes including land, 20–90°, monthly
MSLP Pa/100 to hPa, subtract gridpoint training calendar means and multiply
by √cos(latitude), exact pole zero. Leading 24 temporal Gram modes yield
sample-SD-one scores Z. Intercept-free slopes Z_trainᵀY_train/(n−1)
for training anomalies; apply to each month's pressure scores. No response
information selects scores. Sign flips cancel in the projection. Unresolved
Q−P(Q) is not by definition independent atmospheric noise.

If Q=F−γS for some scalar γ, then P(Q)=P(F)−γP(S). F defined by Q+γS
always exists algebraically; calling it autonomous is a **physical
assumption**. At the same Θ, adjusted minus current is P(Q+γS)−P(Q)
=γP(S), verified by direct refits. With varying coefficients retain P(γS)
unless commutation through all spatial and temporal processing is proved.
The derivative at fixed prescribed pressure and SST histories remains
−γ, not −2γ. Neither the sign of Cov(P(Q),γP(S)) nor greater adjusted
power identifies double counting.

## Historical calibration and sensitivity (B, not a causal estimate)

[M04 source registry](../configs/m04_scientific_sources.json) and declaration
bind the original ERA5 SST/ice, land mask, rates/stress and pressure uploads.
The 574 common monthly labels January 1979–October 2026 match by calendar,
SST 00 UTC and rates 06 UTC; last two months provisional. SST parameter
34 K (subtract 273.15 before anomalies), siconc 31 fraction. No lag from
label hours. The separate January 1940–October 2026 SST archive and
1979–2025-reference processed SST are not the calibration pair. No earlier
coincident flux record. The original signed estimates file is not accessed;
[V03-G](v03g_surface_feedback.md) authenticated it as
`fd7a8e2c9d8e77d1ce0311060c317de94cea56373f2287fdf1fcf5f6fa3d9489`.
A07 independently recomputes turbulent ratios. Original joint net-branch
finiteness and individual map bytes cannot be independently rechecked;
the selection count, area, percentiles and scalar agree.

Require ocean lsm<.5, centre |latitude|≥20°, complete finite fields and
ice ≤.05 throughout. Subtract own calendar means over all 574 months.
For each k=1,2,3, SST leads; use the **same 571 response months** April
1979–October 2026, paired means removed, sample covariance. D=Cov(S[t−k],S[t]),
N=Cov(S[t−k],Q[t]); γ̂=−N/D. No division at |D|≤10⁻¹⁴ K². Require
SST sample SD≥.1 K, positive D, lag r≥.2 and finite ratio at all three
lags. Zero and negative values remain in signed results; high and
lag-sensitive estimates are not winsorized. No H or regression mask.
The historical scalar selects positive lag-one reliable estimates to impose
a dissipative uniform term, not to maximize temperature skill. Weights are
exact spherical rectangles, R=6,371,229 m, full ±20° edge cells.

511,042 eligible cells (230.019 million km²) → 184.497 million km² open
→ 304,877 jointly reliable (177.314 million km²) → 303,211 positive
(176.800672 million km², **76.8634%** of eligible). Thus 45.52 million
km² fail initial coverage/ice and 7.18 million km² more fail joint
reliability. Lag-one nonpositive removal loses .514 million km². Positive
N/S means 15.05586/16.70783; global 16.072239642825938 vs configured
**16.072239642825945** W m⁻² K⁻¹. Positive sample p05/median/p95
6.393/15.205/25.824. Precision preserves identity, not physical accuracy.

|S lead, months|Mean D K²|Mean N K W m⁻²|Mean r|Signed|Positive|−ΣAN/ΣAD|D p05 / median / p95 K²|
|---:|---:|---:|---:|---:|---:|---:|---|
|1|.352|−5.705|.738|16.020|16.072|16.219|.128 / .288 / .829|
|2|.257|−3.910|.540|15.429|15.526|15.211|.093 / .205 / .615|
|3|.206|−2.885|.431|14.610|14.887|14.021|.070 / .160 / .507|

All ratio columns W m⁻² K⁻¹. Signed lag-one p05/median/p95
6.16/15.16/25.81 (unweighted spatial quantiles); the pooled ratio gives
more weight to persistent, variable locations. Positive-only selection adds
**.0523** at lag one; lag-specific rather than joint screening gives
16.312 signed on 184.48 million km². Mean lagged variances .477/.476/.475
K². Negative areas .514/.971/2.650 million km². Diagnostic zero and
reverse-one signed ratios 5.99 and −2.28 (571/570 responses), not damping
choices. [Native ledger](../runs/a07/epochs.csv) includes valid area,
quantiles, numerator, denominator and lag-specific composition.

### Epochs, trends and geography

The NetCDF identifies ERA5 but does not label the upstream SST analysis per
month. [ECMWF's SST/SIC technical report](https://www.ecmwf.int/sites/default/files/elibrary/2016/16555-sea-surface-temperature-and-sea-ice-concentration-era5.pdf)
documents 1 September 2007 as the HadISST2→OSTIA switch. Compare January
1979–August 2007 (344 months) and September 2007–October 2026 (230);
no simultaneous versions here, so no direct estimate of a product jump.
Each epoch uses its own calendar means and all-month screen. Linear trend
is residualized against the month indicators. Fixed intersection requires
open water and joint reliability across all full/epoch/trend/reference
cases, 112.05 million km².

|Signed estimate|Own support lags 1 / 2 / 3|Fixed support lags 1 / 2 / 3|Detrended lag 1 own / fixed|
|---|---|---|---|
|Full|16.02 / 15.43 / 14.61|14.36 / 14.05 / 13.36|16.41 / 15.25|
|Early|17.05 / 17.76 / 17.73|15.60 / 16.39 / 16.63|16.81 / 15.94|
|Late|14.95 / 13.11 / 11.45|14.29 / 12.86 / 11.44|16.20 / 15.97|

Keeping full-record climatology gives early/late lag one 17.11/15.05;
holding open water alone gives 17.08/15.05. Full-record detrending reduces
joint area to 152.49 million km². The early–late lag-one difference
crosses the 2-unit screen on own support but not fixed; on fixed support
detrending nearly erases it. Late lag-three positive-only gives 13.27 vs
11.45 signed. These are selection, trend and period sensitivities, not a
homogenization or evidence for a new γ.

Native signed lag-one N/S 14.93/16.71; O02 basin boxes North Atlantic/
Pacific 15.96/14.46; Gulf Stream/Extension/Kuroshio/Agulhas
25.13/24.73/18.03/22.37. Gulf Stream early→late 33.50→23.41; Extension
26.55→26.71. Do not equate box definitions or unweighted legacy summaries
with native area means. [Matched footprint ledger](../runs/a07/lag.csv)
uses direct wet-overlap area S and Q, then screens ratios. Original O02
coverage and stricter every-contributor open coverage are separate, not
partial renormalization. Local winter is response DJF north/JJA south,
summer opposite, no seasonal stitching; each ratio uses the actual preceding
month. Seasonal eligibility is recomputed, not a pure within-mask effect.

|All-record open footprint group|Signed 1 / 2 / 3|Winter / summer lag 1|
|---|---|---|
|All|15.82 / 15.43 / 14.66|18.01 / 13.47|
|Q90 complete Atlantic|13.48 / 14.30 / 10.21|20.21 / 7.46|
|Southern 45–65°S band|12.41 / 12.17 / 11.51|13.43 / 11.33|
|Supported interior|15.95 / 15.59 / 14.68|18.11 / 13.59|
|H<50 m|16.37 / 15.70 / 15.75|18.77 / 12.21|
|50–<150 m|16.15 / 15.65 / 14.94|18.31 / 13.93|
|≥150 m|14.86 / 14.79 / 13.75|17.10 / 12.39|

Original O02 lag-one 15.29 vs open 15.82. The southern band is an exploratory descriptive
subset of the declared southern support, not a new scalar selection.
Q90 uses the A03 complete subset within 48–56°N, 45–30°W; no recutting
L. Full seasonal pairs 141–144 per hemisphere, only about 45 in the
Argo overlap. Sparse or unreliable ratios remain absent.

## Why lagging need not identify feedback (B)

For the same centred pairs, substitution gives

    γ̂(k) = γ − Cov(S[t−k],F[t]) / D(k).

Identification requires exogeneity at that lag, stable local linear γ,
consistent observations and nonweak D. Persistent weather, atmospheric
response to upstream SST, teleconnections and shared drivers can all
violate orthogonality. Transport affects D and may correlate with future
forcing. SST errors can enter both realized ERA5 flux and the denominator;
serially correlated errors need not cancel. A seasonal or spatial mixture
need not estimate the arithmetic mean coefficient. Weak D magnifies both
finite-sample uncertainty and nonzero numerator bias. Longer records do
not cure structural bias. The observed declining full and late ratios,
unlike early ratios, do not follow a universal simple exogenous slab.

### Synthetic check, not an empirical correction

Let C=1025×3990×H J m⁻² K⁻¹, b=γ/C (convert to days), a=1/τ.
For stationary dS/dt=F/C−bS and OU F, stationarity of S² gives
Cov(S,F)=γ Var(S). Future F covariance with present S therefore decays
as exp(−as). The normalized positive-lag SST covariance solves
R′+bR=b exp(−as), R(0)=1, so

    R(s) = [a exp(−bs) − b exp(−as)]/(a−b).

At equality use (1+as)exp(−as). For two nonoverlapping width-D boxes
integrate exp[−x(kD+v−u)] over u,v∈[0,D], divide by D². This gives
gₖ(x)=exp[−(k−1)xD] [(1−exp(−xD))/(xD)]². Thus

    γ̂/γ = 1 − (a−b) gₖ(a) / [a gₖ(b) − b gₖ(a)].

Use expm1 and the g−ag′ covariance limit. Instant-to-instant replaces g
by exp(−xkD); prior SST endpoint vs current S and Q averages uses **one**
box factor with gap (k−1)D. Both signals sampled at their interval ends
are the instantaneous case. Independent continuous Lyapunov covariance,
matrix exponential propagation and direct triangular quadrature tests
verify timing. [Verified results](../runs/a07/slab_verified.csv), H
50/100/150/300 m, τ 5/10/20 days, D 28–31 days, leads 1–3.

At H=100 m, τ=10 d, D=30 d, box estimates **14.34252, 15.97723,
16.06700**; instant 15.215/16.025/16.070; mixed endpoint 10.841/15.787/
16.057. Changing D from 28 to 31 changes box lag one 14.144→14.431.
At D=30, τ=5→20 changes it 15.589→11.535. The central 1.73-unit bias is
below our 2-unit flag, but longer persistence readily crosses it.

Box forcing variance relative to instantaneous is 2(x−1+exp(−x))/x²
from integrating the triangular lag kernel, x=D/τ. Divide g₁ by this to
get r₁=(1−exp(−x))²/[2(x−1+exp(−x))]. At x=3, instant .04979 vs
box **.22024**. Subsequent rₖ=r₁ exp[−(k−1)x], not r₁ᵏ. Thus relative
zero-frequency power 1+2r₁/(1−exp(−x))=**1.46357**, not the fitted
AR(1) value (1+r₁)/(1−r₁)=1.56490. Actual [PC lag-one correlations](../runs/a07/pc.csv)
have N/S medians .073/.035 and ranges −.076… .317/−.109… .320.
Pooled local turbulent lag correlations realized .098/.102, reconstructed
.089/.060, adjusted .108/.077. Neither pressure nor exchange is the
unobserved OU driver. V05 would need a declared time operator, validated
joint spectra and residual cross-covariance, not a universal monthly AR(1).

## SST is not the fixed layer (C)

On A06's 22,052 footprints, January 2004–December 2018, compare
area-overlap S with qualified mapped Argo θ integrated to native winter H
and volume averaged. Fit both calendar means over these same 180 months.
[Layer table](../runs/a07/layer.csv): area means of local correlations
and S-on-Θ slopes, ratio of area-mean variances, RMS of differences.
Tendency uses 86400γ(S−Θ)/(ρcp H_eff). This is the change in damping
flux from using Θ instead of S, not observed forcing error.

|Local season|Var S / Var Θ|r|Slope|RMS K|RMS W m⁻²|RMS K/day|
|---|---:|---:|---:|---:|---:|---:|
|All|1.724|.555|.866|.527|8.47|.00192|
|Winter|1.502|.641|.882|.440|7.07|.00167|
|Summer|2.197|.461|.870|.643|10.34|.00229|

All-month flux difference variance 71.69 W² m⁻⁴; covariance with Q
−20.67, with Q+γS +34.44, neither an observed autonomous covariance.
Open-only 18,789 cells: 8.66 W m⁻². Shallow/middle/deep 9.30/8.43/8.46;
deep winter/summer r .575/.409. Q90, Gulf Stream, Extension, Kuroshio,
Agulhas and interior RMS 13.79/12.46/17.19/14.38/11.52/8.60 W m⁻².
[Paired band and scale moments](../runs/a07/scales.csv) instead pool
centred products before normalization. Local >7 yr, 1–7 yr and subannual
r .818/.614/.312, RMS 2.50/4.82/6.49 W m⁻². Only two slow bins.
Connected 1° minus 4° contrasts have nearly equal variance (ratio .975)
but r=.303; fast contrast r=.242. Use A03 wet-area projections, monthly
one-sided FFT with DC removed and Nyquist counted once.

Volume SST sensitivity reproduces V03-G r=.5546, ratio 1.7234, 8.465
W m⁻². [V03-H](v03h_effective_surface_exchange.md) instead held out five-year
blocks with separate training climatologies, monthly .4887 and 9.27 W m⁻²;
its proposed season/H closures failed joint criteria. [V04-H2](v04h2_coeval_surface_reference.md)
tests **velocity** representativeness, not this thermal identity.
[A06](a06_observational_uncertainty.md) mapping, sampling, smoothing and
temperature-convention limitations remain; these differences conflate
surface-to-depth physics and observational representation.

On **identical** open and jointly reliable S and Θ support (12,267 cells,
110.94 million km²), [signed Q ratios](../runs/a07/paired.csv) at 1/2/3
months are 15.53/14.35/14.46 for S, 15.05/16.11/14.93 for Θ. Mean D at
lag three .154 vs .083 K². Positive-only Θ gives 15.96/18.29/18.83.
These effective associations neither validate γΘ nor identify a substitute.

### Aggregation is another approximation

Within a parent with fixed active children and normalized area weights,

    ΘV = ⟨HΘ⟩ / ⟨H⟩
    −γΘV + γ⟨Θ⟩ = −γ Cov_A(H,Θ) / ⟨H⟩.

Equal areas, H=(50,250) m, Θ=(+1,−1) K give area damping zero, volume
state −2/3 K and coarse damping **+10.71483 W m⁻²**. No independent
resolved child fixed-layer Θ exists here. Do not copy parent temperatures
or use finer SST as Θ. By Cauchy–Schwarz, magnitude ≤γ CV_A(H) SD_A(Θ).
[Actual geometry](../runs/a07/geometry.csv) verifies active area and
volume sums. N/S area-mean CV .0177/.0160, maxima .253/.190. Parent p95
bounds per K of child SD: North .78, Stream .89, Extension 1.11, Kuroshio
.81, South .66, Agulhas .70 W m⁻² K⁻¹. Local sharp gradients matter;
the bound gives neither actual sign nor typical child variance.

## Pressure overlap and withheld exchange (A/C, conditional on B)

Rebuilt full scores from authenticated A05b pressure Grams, matched A05
Annual24 up to sign, checked independently projected SST against V03-G
coefficients and runtime raw+γ SST against stored adjusted maps. Use A05
paired hemisphere products (both previously verified against native rates
and stress). Apply parent tendencies before O01 volume mapping, then
multiply by ρcp H_eff/86400 to report **flux equivalents**. SST in that
path undergoes the same area, inverse-H and volume operations, not a direct
surface measurement. A separate direct native wet-area path is used for
the observed layer comparisons. No thermal response is filtered across
training or validation boundaries.

[Full 574-month population variances](../runs/a07/source.csv), W² m⁻⁴,
centred locally then area averaged. Δ=γP(S) for projected rows; for the
realized diagnostic Δ=γS. Adjusted = raw + Δ, combined includes unchanged
Ekman. Verify Var(adjusted)=Var(raw)+Var(Δ)+2Cov(raw,Δ), including Ekman
cross terms in combined totals.

|O02 equivalent|Raw|Var Δ|Cov(raw,Δ)|Adjusted|Combined raw → adjusted|
|---|---:|---:|---:|---:|---:|
|Realized|656.40|110.10|−44.19|678.12|950.02 → 994.04|
|Projected|267.74|15.35|27.44|337.97|482.70 → 583.11|
|Projected winter|427.70|22.24|43.74|537.42|774.23 → 929.44|
|Projected summer|139.91|10.26|14.99|180.15|242.80 → 299.73|
|Projected 1–4°|10.85|1.20|−1.24|9.57|33.74 → 33.93|

Combined variance rises **20.8%**, but combined contrast only .57%;
turbulent contrast falls. Combined shallow/middle/deep 295→371,
387→480, 768→889. Positive covariance drives much of the local increase.
No fraction of the A03 deficit is thereby recovered. The external H2
distinction between spatial compression and predictive skill remains;
none of these fits projects held responses to obtain pressure scores.

### Blocked evaluation

Use 1979–88, 1989–98, 1999–2008, 2009–17, 2018–Oct 2026 outer holds
(120/120/120/108/106 months). Remove three adjacent months on training
sides. Training n=451/448/448/460/465. No lags bridge gaps: require the
four consecutive dates ending at each response. Train-only monthly
climates, EOFs, scaling, slopes and independently reselected positive
native γ for each lag. Training calendar subtraction cancels any fixed
monthly reference in the retained Gram or A05 fields. Fixed historical
γ **is** full-record conditioned. Fixed geographical masks are not fitted
predictors; open-only uses the full-record screening as a descriptive
subset. Final block trains only on earlier dates. These are reused blocks,
not fresh external validation. No bootstrap crossing gaps, no independent
pixel/month claims. Training complements overlap.

[Fold scalar ranges](../runs/a07/training.csv) 15.69–17.03, 14.99–17.23,
14.21–17.27. [Scores](../runs/a07/scores.csv) and [aggregates](../runs/a07/aggregate.csv)
use identical Q targets, area × months, MSE including bias. For the primary
comparison evaluate P(Q) vs P(Q+γS)−γS. Only the former uses pressure
alone. Never score P(Q+γS) itself against Q.

|γ scenario|Held flux MSE reduction % by increasing block|All %|
|---|---|---:|
|Fixed|13.77 / 11.58 / 12.01 / 13.68 / 15.16|13.26|
|Training lag 1|13.88 / 11.62 / 12.25 / 13.79 / 13.98|13.12|
|Training lag 2|14.55 / 12.15 / 12.55 / 13.98 / 13.70|13.40|
|Training lag 3|14.68 / 12.56 / 12.91 / 14.24 / 13.66|13.62|

Fixed training 379.36→332.18 vs withheld 467.19→405.22 W² m⁻⁴.
Training-lag-one held 467.19→405.91. Fixed N/S gains 8.27/17.32%,
open 14.31%, shallow/middle/deep 13.59/11.93/18.06%. Direct area
held 474.75→408.54. The 1% criterion passes **with observed SST**.
[Additional conditioning check](../runs/a07/conditioning.csv): holding
that information fixed, P(Q)−γS already gives 420.63; adding γP(S)
reduces this to 405.22 (3.66%). Equivalent tendency MSE direct raw /
raw minus S / adjusted minus S 27.32/25.16/24.32 ×10⁻⁶ K²/day².
V03-G's original all-parent, unbuffered 13.34% flux but 2.00% tendency
gain does not transfer quantitatively to the depth and coverage mix of
O02. Do not replace its result with these different-support scores.

Direct matched 2004–18 only, using training-only θ calendars outside each
hold and buffer: 60/108/12 withheld months in the last three blocks.
Fixed flux MSE P(Q) **473.06**, adjusted minus observed S **404.39**,
current minus observed Θ **476.08**, adjusted minus observed Θ **471.55**.
Same-Θ gain **.95%**, block gains .98/.87/1.50%; Q90 **−4.35%**, deep
+.47%, shallow +1.82%. Training lag 1/2/3 gains .97/1.00/1.03% rounded.
Only three partial blocks and just one final year; not a robust alternative
by the declared rule. The SST gain relies mainly on observing the surface,
not on improved independent prediction.

## Saved states and thermal response

[Historical checks](../runs/a07/historical.csv): native active-parent
V02-R forcing months Feb 1979–Jan 1984 reproduce V03-G 250.2190→315.0123
W² m⁻⁴, Δ variance 15.9435, cross +24.4249. B0 Feb 2008–Jan 2013 gives
256.1801→322.3121, Δ variance 15.5625, cross +25.2848. Distinct dates.
On the 60 **unchanged completed B0 states**, sampled at following
boundaries with the corresponding month's rates, [work ledger](../runs/a07/work.csv):

|Term|Mean square|Variance|Cov(Θ,Qᵢ)|RMS K/day|ΣAΘQᵢ / 10¹² W K|
|---|---:|---:|---:|---:|---:|
|Raw projection|264.13|256.18|1.496|.00378|396.94|
|Adjustment|17.20|15.56|.264|.00133|80.97|
|Explicit damping|14.64|10.82|−.673|.00121|−207.81|
|Ekman|132.40|127.23|.676|.00244|187.17|
|Net turbulent|222.85|218.90|.823|.00329|189.13|
|Adjusted net|282.03|276.55|1.087|.00386|270.10|
|Net + Ekman|405.07|398.50|1.499|.00408|376.30|
|Adjusted + Ekman|492.46|481.60|1.763|.00467|457.27|

First two columns W² m⁻⁴, covariance K W m⁻². Last column is time-mean
temperature half-square work with heat-capacity weighting, not heat
content (Σρcp VΘ, J), heat rate (ΣAQ, W), CN step work or a causal
variance response. No substitution into the evolving ocean.

For piecewise constant heating, u=γD/C, z=exp(−iωD), p=exp(−u).
Solving each scalar interval gives transfer functions (K per W m⁻²)

    continuous = 1 / [γ(1+iωD/u)]
    end = (1−p) / [γ(1−pz)]
    mean = 1/γ + (z end − 1/γ)(1−p)/u.

[Independent 5,000-interval recurrence](../runs/a07/thermal_verified.csv)
uses the integrated balance for the mean. At H=150 m, D=365.25/12 days,
end/mean power relative to continuous at 3 cycles/year **1.23363/.61690**;
at 1/7 **1.00047/.99907**. The [periodic A05 endpoint filter](../runs/a07/filtered.csv)
applied before footprint mapping reproduces the saved raw combined field;
full-record variance .10257→.13585 K². This scalar illustration omits
transport, unequal months and transients. It is not a new ocean integration.

## Interpretation and disposition

[V03-F](v03f_radiative_forcing.md) failed its radiative gate. V04-D/E/F
and A05–A05c separate source power from skill; no further regularization.
V04-G/G2 budgets and lifting do not isolate atmospheric causation.
[V04-J](v04j_complete_flux_replay.md) changed radiation and damping together;
[J2](v04j2_damping_sensitivity.md) at 8/24 changed local variance
+39.93/−21.15% with competing persistence and control-boundary responses.
K/L finite windows, M/N geometry tests and A04b numerical work cannot
identify F. No tuning to compensate for these effects.

A conditional emulator is defensible for describing the specified historical
pressure sequence and closure, not as observationally validated autonomous
heating. An autonomous claim would require credible independent atmospheric
innovations or controlled forcing perturbations, a validated surface-to-layer
response including season, scale and lag, and independent joint exchange,
stress, residual-memory and thermal checks. V05 must distinguish pressure
memory from heating memory, codependent SST from feedback, and monthly
means from endpoints. No generator, replacement γ or new confirmation
branch justified by these data. **Recommend only A08, F06: test scale and
phase of unresolved transport against the required tendency.** Not authorized
or started. V04-R historical visualization and scientific replay remains
planned after the audit programme and before deferred V05.

## Reproduction and integrity

Use an isolated exact base plus A07 code/config/tests (not later live
documents) and authenticated local files. Original freeze command:
`.venv/bin/python -Bu experiments/a07.py`. For reproduction place the
original declaration in an otherwise empty runs/a07 (free bytes vary),
then verify it rather than regenerating its hash:

```sh
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1
export PYTHONDONTWRITEBYTECODE=1 MPLBACKEND=Agg MPLCONFIGDIR="$TMPDIR/a04mpl"
export SSTA_A02B_HISTORY=1 SSTA_A02C_HISTORY=1 SSTA_A05_HISTORY=1
export SSTA_A05B_HISTORY=1 SSTA_A05C_HISTORY=1 SSTA_A06_HISTORY=1 SSTA_A07_HISTORY=1
PYTHONPATH=experiments:src .venv/bin/python -Bu -c 'import a07 as a; a.a03.verify(a.read(a.D/"declaration.json")["inputs"])'
.venv/bin/python -Bu experiments/native_a07.py bench
.venv/bin/python -Bu experiments/native_a07.py full
.venv/bin/python -Bu experiments/slab_a07.py
.venv/bin/python -Bu experiments/epochs_a07.py bench
.venv/bin/python -Bu experiments/epochs_a07.py full
.venv/bin/python -Bu experiments/map_a07.py
.venv/bin/python -Bu experiments/layer_a07.py
.venv/bin/python -Bu experiments/paired_a07.py
.venv/bin/python -Bu experiments/work_a07.py
.venv/bin/python -Bu experiments/blocked_a07.py bench
.venv/bin/python -Bu experiments/blocked_a07.py full
.venv/bin/python -Bu experiments/assess_a07.py
.venv/bin/python -Bu experiments/plot_a07.py
.venv/bin/python -B -m pytest -p no:cacheprovider -q tests/test_{feedback_identification,surface_feedback,effective_surface_exchange,expanded_annual_forcing,expanded_forcing,forcing_characterization,forcing_representation,atmosphere_skill,pressure_ridge,constrained_pressure,unreconstructed_forcing,radiative_forcing,fixed_layer_baseline,fixed_layer_depth_audit,reference_integrity,wet_faces,connectivity_response,observation_uncertainty,observed_heat_budget,spatial_temporal,long_reference_analysis,transport_representativeness}.py
.venv/bin/ruff check --no-cache .
.venv/bin/ruff format --check --no-cache .
```

Measured /usr/bin/time -l: [preflight](../runs/a07_preflight.log) 27.10 s,
192 GiB free; native benchmark 7.72 s, full 96.93 s; training/epoch
benchmark 25.61 s, full 485.02 s; mapping 111.60 s; layer 42.70 s,
paired 6.58 s, fixed work 35.46 s; pressure benchmark 9.85 s, full
85.69 s, peak individual RSS 2.291 GB. Additional same-S/tendency
comparison 87.91 s also numerically verified earlier scores, maps and
source rows. About 453 MiB retained. [Regression](../runs/a07/regression.log)
208 passed, [style](../runs/a07/finalstyle.log) clean.
[Completion](../runs/a07/completion.json) binds checksums, publication,
outputs, logs and exact transitions; no generated results committed.

Execution corrections, not historical defects: the initial synthetic
implementation misplaced the box gap by one interval in both analytic
and matrix paths. The audit example caught it; corrected to k−1 and
added independent triangular quadrature tests. **Discard from interpretation**
the retained first slab.csv and thermal.csv; use only the verified tables
linked above. Initial mapping sought an absent single-hemisphere scratch
path; reran from A05 paired inputs. First work assertion compared B0 to
V02-R dates; corrected the reference window, preserved both results and
the original tolerance. No production or predecessor edits.

PDF/PNG figure families (rendered proofs inspected): [exchange and decision](../runs/a07/figures/exchange.pdf),
[signed maps](../runs/a07/figures/native.pdf), [calibration](../runs/a07/figures/calibration.pdf),
[epochs](../runs/a07/figures/epochs.pdf), [synthetic recovery](../runs/a07/figures/synthetic.pdf),
[layer and geometry](../runs/a07/figures/layer.pdf), [projected overlap](../runs/a07/figures/overlap.pdf),
[source power](../runs/a07/figures/sources.pdf), [blocked exchange](../runs/a07/figures/blocks.pdf),
[thermal and memory](../runs/a07/figures/thermal.pdf).
