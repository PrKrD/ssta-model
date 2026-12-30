# E04g-5b · Coupling interval and transport subcycling

30 December 2026 · [Measurements](e04g5b_results.json) · [Controlled tests](../../experiments/e04g5b_controls.py) · [Driver](../../experiments/e04g5b.py) · [Comparisons](../../experiments/e04g5b_compare.py) · [Modes](../../experiments/e04g5b_modes.py) · [Results](../../experiments/e04g5b_results.py) · [Figures](../../experiments/e04g5b_figures.py) · [Tests](../../tests/test_e04g5b.py)

**Keep half-day coupling and CFL 0.25 in production.** Raising only
the experimental CFL to 0.50 saved 19 s of 126 s per year. Daily
coupling at 0.50 saved 55 s but failed the developed Gulf Stream test
even against the finer transport comparator. The promising 18 h/.50
compromise has sparse common dates. No new method or default adopted.

## What is held fixed

Started clean at main and upstream `f1fd00e5396b8986196e2b1f5bb38049d3cb9f1b`.
Verified [5a publication](https://github.com/PrKrD/ssta-model/actions/runs/52717532609),
its tree, seals (3,275 completion entries), exact prior-byte transitions,
the [E04f](e04f_integrated_qualification.md) CG64 native annual and split,
NumPy year and 4a pins. [5a](e04g5a_timestep.md) and its [measurements](e04g5a_results.json)
give 23.98→16.25 s integration (1.476×), 2,880→2,760 transport steps
and daily B0/contrast relative volume RMS 0.0364/0.186% against 6 h.
Not multipliers for this investigation.

Both 141 × 720 extratropical arrays; geographically varying, fixed late-winter
H. Temperature anomaly is a layer mean. Keep Annual24, original mean Ekman
and anomalous Ekman mean-gradient heating, CNES/E3 wet-pairs-v2, paired
vertical exchange, zero subsurface donor anomaly, κ = 1000 m² s⁻¹,
γ = 16.072239642825945 W m⁻² K⁻¹ (not 16), ρ = 1025 kg m⁻³, cp = 3990
J kg⁻¹ K⁻¹. Use [4d D](e04g4d_full_precision.md), strict Stream SIMD with
reusable Direct LU64, full float64 diagnostics. Keep native CG64 as the
independent numerical anchor. This tests temporal error, not observation
skill or recalibration.

### Regression: why a daily result needs a local test

[N01](../n01_numerical_convergence.md) distinguished physical closure from
temporal accuracy. [N02](../n02_higher_order_coupling.md) favoured symmetric
CN/ABA over BE/Lie in its windows; [N03](../n03_refined_baseline.md) used
three days and [N04](../n04_extended_coupling.md) rejected longer policies.
These do not transfer unchanged to the later circulation. [V01-G2](../v01g2_targeted_convergence.md)
needed 6 h for signed stress fields. [G3](../v01g3_zero_initialized_policy.md)
supported daily coupling from zero. [V02](../v02_fixed_layer_baseline.md)
then failed from a developed state and [V02-R](../v02r_fixed_layer_baseline.md)
recovered at 12 h (same-date p99 0.00161616 K). [A02b](../a02b_muscl_connectivity_correction.md)
later corrected wet reconstruction. The [regional pilot](../archive/investigations/advection_scheme_comparison.md)
chose MC/SSP-RK2 to avoid excessive donor-cell smearing and used the
conservative absolute-face limit, not a proven sharp CFL.

Rechecked the [V02 definition](../../configs/v02_fixed_layer_baseline.toml),
134 archived source hashes (base `f7de53cd3884374e940b03d74a72c15ad75f4086`),
all 758 local manifest products and 114 exact absent paths and hashes
against [M03](../m03_external_scientific_archival.md). The external drive
was not mounted: 54 state, 54 tendency and six stage cubes, including the
warm start, control brackets and daily/fine February states, are not local.
This is **recovered original evidence**, neither a new 1980 integration
nor verification of USB bytes. Original geometry identities agree, but
that alone cannot equate old directional connectivity, historical PC
heating, dates or initial states with the 2008 Annual24 application.
No transplantation or placeholder files.

V02 started at zero on 1 February 1979. After 12 months with original
mean circulation and historical PC/Ekman forcing, both February 1980
integrations started from the identical developed daily state and used
the same one-day control's January/February endpoint pair. CN/ABA, MC
SSP-RK2 at 0.25, CG relative 10⁻¹⁴. At each of 29 common completed daily
times, area-weighted RMS, p99 of absolute error (sorted, interpolated at
midpoints of cumulative area) and local absolute maximum were checked
individually. The risk mask is **active cells within five grid indices**
of 36.125°N 73.875°W, not the broad Atlantic box. Verified it pointwise
for this study. Day 11, 12 February 00:00: 0.00186547 / **0.01131908** /
0.01329937 K versus 0.005 / 0.010 / 0.050 K. At 36.625°N 73.875°W
daily −0.15961038 K vs six-hour −0.17290975 K. Not a control substitution
or conservation failure. No unique attribution to splitting, thermal loss,
limiter behaviour or old connectivity is possible. Passing a new window
does not overturn the failed historical gate.

## Frozen design and experimental safety

Before examining candidates, froze the comparison plan and inputs in
the local declaration. Separate coupling-only 6/12/18/24 h at 0.25,
transport-only 12 h from 0.125 to 0.50, then joint daily trials. Keep
the previous 36–72 h findings, not another multi-day search. Compare
February–March 2008 from zero, August–September from the common E04f July
endpoint and December–January from November (opposite winter seasons).
Annual candidates instead evolve continuously from zero to 1 February
2009. Thermal control has neither advection nor obduction. Complete
policies regenerate its endpoints. Fixed trials consume original E04f
brackets for B0 only. No intermediate control bracket substitution.

At each positive common B0 endpoint apply the original thresholds by
hemisphere and mask, including all sensitive sites, E3, interior, artificial
edge, strong-current decile and basins. Supplement with 5a rapid obduction
(top 1%), shallow <50 m, deep ≥150 m, polar row, |latitude| ≥65° and
cardinal wet edge. Count failing **mask/date** rows, not independent
events. The augmented gate is diagnostic, not new production acceptance.
No interpolation: use gcd of piece counts, require matching calendar
timestamps and elapsed seconds within 1 µs. Intensive B0 samples cover
February, March, August, September, December and January. Other months
and control products are endpoints. An 18 h maximum yields only one
February coincidence with 12 h; apparent success is weak evidence.
Use [E04g-1](e04g1_numerical_fidelity.md) field metrics; combine disjoint
supports with area or volume × actual month seconds at monthly endpoints.
Relative RMS divides by the corresponding reference RMS; form B0 minus
its own control **before** differencing. Finer clocks are finite references.

Production [advance](../../src/ssta_model/physics/advection.py) still
rejects MC targets >0.25. Only isolated trials install a checked scheduling
function on the trial grid, calling the same guarded integer-step loop.
The frozen parent case records 0.25; trial and monthly experimental fields
specify the actual override. [Independent audits](../../src/ssta_model/monthly_audit.py)
check the declared ceiling (never >0.50), achieved CFL and physical tests;
the driver checks exact counts. Above 0.25 is reported separately, not
called production-compliant. Reject invalid support, nonfinite states,
envelope violations, runaway stages (>10 K), failed solver checks
(10⁻⁶ W m⁻² maximum, 10⁻¹⁰ relative), stage/transport residual >10⁻¹⁰,
monthly >10⁻⁸, source, donor, topology or cell closure failures.
No clipping, retry under another solver or accepted history.

## Two clocks, discrete savings

For S calendar seconds, maximum Hₜ, N = ceil(S/Hₜ), Δ = S/N. Each ABA
interval advances transport Δ/2 then thermal Δ then transport Δ/2;
elapsed time is Δ. Heat flux is held at the monthly PC sample; the
thermal solve uses midpoint losses. Open-face donors interpolate the
face-averaged control endpoints at each RK start/end over the **entire**
month. Each A uses n = max(1, ceil((Δ/2)/(target/r))), δ = Δ/(2n),
two RHS evaluations per step. No optional maximum step is supplied;
zero rate takes one. With r = max Σ|F|/(area H), the exact threshold
for n steps is Δr/(2n), subject to floating-point rounding at equality.
Northern/southern rates 6.0376233/6.6990729 ×10⁻⁵ s⁻¹. At 12 h,
three steps require 0.434709/0.482333. At 24 h those are the six-step
breakpoints. Intermediate 0.33 and 0.44 exploit asymmetric transitions.

| Target | 12 h n north/south | 24 h n north/south |
|---:|---:|---:|
| .125 | 11/12 | 21/24 |
| .25 | 6/6 | 11/12 |
| .30 | 5/5 | 9/10 |
| .33 | 4/5 | 8/9 |
| .375 | 4/4 | 7/8 |
| .44 | 3/4 | 6/7 |
| .50 | 3/3 | 6/6 |

Do not merge across B. Adjacent A calls at an interval boundary could
save at most one step per join by rounding jointly, but would generally
change RK times, extrema checks and the completed-state observation.
No such fusion. At 0.50 the 12 and 24 h clocks have identical 2 h
transport steps. At 0.25 the northern daily half uses 11 not 12, so
coupling-only there includes an internal-step change. Exact repeated
Δ reuses factors per hemisphere and phase; non-divisor 18 h needs
different systems for 29/30/31 days.

### Controlled transport before coupled trials

In −Σ F(q−T)/V with outward-positive F, incoming MC traces lie between
donor and receiver; outgoing half-slopes are bounded by the opposite
upstream jump and point toward it after the minus sign. Disabled slopes
and open outflow give zero correction; open inflow is prescribed. With
positive volumes and valid wet directional stencils, Euler neighbour
weights are nonnegative and total ≤δr. Thus δr≤1 suffices for the range
and nonnegative-data positivity; SSP-RK2 averages two such Euler updates
with the start. Not a proof of nonlinear monotonicity, TVD, accuracy or
coupled stability. Divergence correction preserves constants; content
change equals import minus export plus correction, not necessarily zero.

Two days on both actual graphs: uniform, smooth, discontinuous, positive
pulse at each limiting cell, signed pulses including Kuroshio/high
latitude and developed July fields; varying open donors for noncompact
nonconstant cases. Compare to 0.125. Test traces, both Euler stages
and every RK result. Constants exact, worst face excursion 2.78×10⁻¹⁷ K,
relative closure <4×10⁻¹⁵. Verified 0.25 against guarded native transport.
At 0.50 rather than 0.125 northern pulse peak 0.68914 vs 0.68990 K,
southern 0.50863 vs 0.51037 K. Volume-weighted width 2.24535 vs
2.24472 and 2.48012 vs 2.47924 grid cells; centroid differences
<0.0005 cell. Transition cells (|T|<0.9 K) increased by one per
hemisphere. Northern front donor-equality switches 6,177→6,112 (a
limiter proxy with fewer samples, not a switch probability). Developed
volume RMS at 0.50 reached 39.9/12.3 µK. Boundedness alone would miss
the small extra smoothing.

![Integer RK schedules and two-day transport tests](e04g5b_transport.png)

At 6 h the .25 halves use 3/3 steps and .125 uses 6/6. An 18 h
ceiling gives 39, 40 and 42 pieces for 29, 30 and 31 days: 17.846,
18 and 17.714 h. Each half uses 8/9 steps at .25 or 4/5 at .50;
thus even at exactly 18 h, δ is 2.25/1.8 h at .50. The 12 h/.25
and 6 h/.25 pair holds the internal step at one hour. All breakpoints
can be recovered from the per-month clocks in the measurements.

## The failure is local, seasonal and reference-dependent

![V02 and three current Gulf Stream regressions](e04g5b_risk.png)

From zero, daily .25 versus six-hour .25 reached 3.684 mK p99 in
northern rapid obduction on 4 March, with pooled volume RMS 0.0418 mK.
August–September's worst p99 was 5.267 mK (Gulf Stream, 10 August).
December–January gave an entirely different decision. Below are maxima
of the **individual** Gulf Stream p99 values, not pooled quantiles.
Counts are failed dates against each six-hour comparator.

| Maximum h / target | Shared dates | vs .25 (mK) | failures | vs .125 (mK) | failures |
|---|---:|---:|---:|---:|---:|
|12 / .25|124|2.978|0|3.030|0|
|12 / .375|124|2.992|0|3.043|0|
|12 / .50|124|2.956|0|3.007|0|
|18 / .25|4|5.615|0|5.566|0|
|18 / .50|4|5.356|0|5.307|0|
|24 / .25|62|10.513|7|10.464|7|
|24 / .375|62|10.392|6|10.343|5|
|24 / .50|62|10.316|5|10.268|4|

Daily .25 first failed at 00:00 on 26 January 2009, then through
1 February. At the peak, RMS 1.763 and maximum 12.548 mK passed;
the local maximum was at 35.625°N 74.375°W. Only p99 failed. The
half-day comparator gives just 8.262 mK p99. Thus neither the domain
volume RMS (0.0558 mK vs six hours) nor the half-day screen protects
this front. After this result we extended to the two 18 h winter
trials and six-hour .125. The 18 h clock also shares just three dates
with six hours in February–March (1.555 mK worst at .25). No inferred
pass between samples or in an untested 18 h southern holdback.

At fixed 12 h, .50 versus .25 peaks at 0.0872 mK p99 from zero,
0.0881 in August–September and 0.289 in December–January. The latter
has just 0.00128 mK pooled volume RMS. Even the six-hour comparator
moves by 0.082 mK Gulf p99 under transport refinement. Winter .25
errors fall about 3.5-fold going daily to half-day against six hours;
this is not an order estimate against an exact solution.

### Donors and interactions

With daily .50, regenerating rather than fixing E04f brackets in
February–March changes B0 by 0.226 µK area RMS (0.586 near the
artificial boundary, 0.091 in the safe interior, maximum 19.42 µK).
Daily .25 is almost identical in this diagnostic; six-hour .25 gives
0.057 µK overall and half-day .50 stays below 1.3 × 10⁻¹⁴ K locally.
The growth toward the edge is consistent with imported control error.
It does not explain the much larger short-window coupling error.
These are not winter fixed-bracket measurements.

At matched month ends subtract **fields**, with R = 12 h/.25,
C = changed clock, A = changed target, J = both. For daily .50 at the
end of the common northern winter, Gulf area RMS of C−R, A−R, J−R and
J−C−A+R is 1.389, 0.0428, 1.361 and 0.00646 mK. The first two fields
oppose on 28% of the area, with mean product −4.12 × 10⁻⁸ K², but
reinforce on average at northern wet edges (+5.71 × 10⁻¹¹ K²).
March Gulf products are −9.03 × 10⁻¹⁰ K² with either donor design.
The small non-additive term is distinct from cancellation. Fewer
failed days do not validate larger CFL as a cure. At .50, 12 and 24 h
have identical internal steps: the changed thermal solve and placement
of transport around it remain. Thermal-only control bounds one part;
it lacks the B0 losses and cannot isolate a pure splitting commutator.

## Stiffness: a severe synthetic response, weak natural excitation

![Synthetic checkerboard and forced modal projections](e04g5b_modes.png)

For mass M and loss plus diffusion K, solve the symmetric problem
M⁻¹ᐟ² K M⁻¹ᐟ² for three leading modes (relative residual <10⁻⁸).
Northern B0 λ = 0.030208 s⁻¹ (33.1 s), southern 3.096 × 10⁻⁵ s⁻¹
(8.97 h); control 0.030208 and 3.092 × 10⁻⁵. A unit mode retains
exp(−λΔ) analytically, versus (1−λΔ/2)/(1+λΔ/2) in CN. In the
north even one hour should leave <6 × 10⁻⁴⁸, yet CN gives −0.964.
After a day, 1/6/12/24 h integration gives +0.414/+0.976/+0.994/−0.998.
Two flips can hide the problem. Southern daily B0 gives −0.144
instead of +0.069. Bounded does not mean physically damped.

A separate ±1 K 3 × 9 checkerboard around the peak, without forcing
or A, retains 4.87/80.20/93.99/98.14% of northern mass-weighted
squared amplitude after one day. Daily signed overlap −0.986; peak
outside the patch 0.077 K. Southern daily retains 2.64% (12 h 1.85%),
with 0.225 K outside. This tests spatial spread, not a realistic source.

For actual B0, mass project saved fields onto unit-peak modes and track
the signed power-mode proxy after each B, counting within-month sign
changes separately. In the December–January daily trial the northern
proxy flips 60/60 times but the largest of three completed coefficients
is only 5.53 × 10⁻¹¹ K; south 24.3 µK, versus 22.6 µK at half-day.
Fastest-mode signed heat magnitude stays below 0.003 J north and
2.1 × 10¹¹ J south there; cancellation in its spatial integral is expected.

As a broader check subtract the two wet zonal neighbours' mean within
2° of the peak latitude; inspect the 2–4° ring and half the second
time difference at actual cadence. In January, half-day → daily southern
volume RMS peaks rise 263→267 µK, temporal differences 2.74→6.64 µK,
noise/field squared ratio 0.00773→0.00814%, adjacent ring 1.285→1.287 mK.
Local noise maxima remain ~3 mK. Northern RMS stays 4.26 µK, adjacent
17 µK. These include resolved curvature and cadence effects, not a
causal measure of leakage. No evidence that this polar memory drives
the midlatitude failures or demands a different solver by itself.

## Matched service and performance frontier

Apple M1, 16 GiB, battery, numerical libraries single-threaded. No
recorded thermal warning in annual snapshots. Fresh D processes, warm-up
then forward/reverse blocks for principal short comparisons. The 18 h
joint extension is a later pair. Medians ± median absolute deviation
in seconds, not confidence intervals. Integration includes monitors and
diagnostics; wall includes setup, reference reads, computation, output,
independent verification and final input checks, not Python launch,
post-processing or production transaction publication. Same reporting
per step including extra saved samples; no interactive latency inference.

| h / target | Feb–Mar integration | wall | RK2 steps | peak CFL | B0 / contrast relative volume RMS (%) vs 6 h/.125 |
|---|---:|---:|---:|---:|---:|
|6 / .125|29.24 once|44.93|5760|.121|0 / 0|
|6 / .25|24.34 once|40.04|2880|.241|.00025 / .00129|
|12 / .125|20.51 once|31.11|5520|.121|.00848 / .04323|
|12 / .25|14.86 ± .02|25.44|2880|.241|.00843 / .04302|
|12 / .30|14.16 ± .21|24.67|2400|.289|.00840 / .04284|
|12 / .33|14.91 once|25.61|2160|.326|.00836 / .04264|
|12 / .375|13.43 ± .22|24.10|1920|.362|.00835 / .04262|
|12 / .44|13.28 once|23.81|1680|.435|.00824 / .04204|
|12 / .50|12.98 ± .19|23.63|1440|.482|.00823 / .04198|
|18 / .25|13.12 ± .04|22.06|2754|.242|.02002 / .10215|
|18 / .50|11.54 ± .61|21.34|1458|.485|.01973 / .10067|
|24 / .25|10.63 ± .08|18.87|2760|.241|.03637 / .18557|
|24 / .30|9.50 ± .05|17.59|2280|.290|.03634 / .18539|
|24 / .375|8.92 ± .20|17.05|1800|.373|.03622 / .18481|
|24 / .50|8.31 ± .01|16.44|1440|.482|.03614 / .18437|

![Short accuracy, model predictions and measured runtime](e04g5b_frontier.png)

The plotted short points include failures. The machine-readable E04g-1
frontiers exclude policies with observed gate failures and mark absent
seasonal checks insufficient. Evaluable means compared, **not approved**;
18 h coverage is sparse. Against the combined fine clock, 12/.50
dominates 12/.25 and .375 and 18/.25 on short integration versus volume
error and worst p99. Yet .50 moves B0 by 1.094 µK volume RMS against
12/.125 and smooths pulses more. The apparent improvement is not uniform
convergence. The 0.33 single-run inversion also cautions against ranking
small cost differences. Gradient change is a roughness proxy, not an
inferred physical diffusivity.

## One continuous year, February 2008 through January 2009

| h / target | integration s (×) | wall s (×) | solves / RK2 | LU builds / setup s | peak RSS GB | B0 volume / area error % | contrast volume % | peak p99 mK |
|---|---:|---:|---:|---:|---:|---:|---:|---:|
|12 / .25|91.05 (1)|125.68 (1)|2928 / 17568|4 / 1.19|1.63|0 / 0|0|0|
|12 / .50|72.86 (1.250)|106.66 (1.178)|2928 / 8784|4 / 1.01|2.27|.000690 / .000820|.00158|.339|
|18 / .50|58.06 (1.568)|87.66 (1.434)|1972 / 8874|12 / 3.03|2.56|.01059 / .01206|.02420|3.111|
|24 / .25|58.38 (1.560)|84.00 (1.496)|1464 / 16836|4 / .97|1.99|.02526 / .02886|.05772|8.264|
|24 / .50|45.15 (2.017)|70.97 (1.771)|1464 / 8784|4 / .97|2.09|.02509 / .02865|.05733|8.068|

One process per policy in order base, daily .50, half-day .50, daily
.25, 18 h .50. All annual differences are against the D base, not
six hours. D versus E04f CG64 B0 volume RMS 2.75 × 10⁻¹⁵ K, maximum
2.69 × 10⁻¹³ K. The .50 arms exceeded .25 on all 2928/1972/1464
transport halves respectively, peaking at .48233/.48905/.48233.
RHS calls are twice RK2 steps. Daily halves the 5,856 stage observations
and halves time resolution of those records. CFL alone keeps B cadence
but halves internal RK sampling. Extra calendar systems at 18 h raise
factor storage from 122 to 368 MB, not enough to erase the savings;
March costs 5.77 s versus 4.56 in January after reuse.

Base → daily .50: transport excluding probe 26.28→12.96 s, probe
9.26→4.50, implicit excluding records 19.85→10.09, solve records
12.61→5.95, stage monitoring 7.44→3.63, cell diagnostics 7.07→3.52,
output 17.97→12.86 and audit 12.74→9.04. The frozen 5a component
model, adjusting transport by actual steps at the prior per-step rate,
predicts 136.21/109.60/87.03/93.58/68.95 s in table order. Absolute
costs transfer poorly; ratios 1.24/1.57/1.46/1.98 are more useful.
At .50 daily removes no more transport steps than half-day. Measure
joint savings directly; speedups are not independent multipliers.

![Annual hemispheric errors, heat and Gulf interaction](e04g5b_annual.png)

The 372/35/189 matched dates (half-day/18 h/daily) include monthly-only
sampling outside intensive windows. Half-day .50's maximum local error
was 0.367 mK on 1 December. Daily .50 had northern RMS peaks in November
and January, southern in September, not monotonic growth. At the final
northern endpoint, bias −1.65 µK, MAE 14.5 µK, volume RMS 78.1 µK,
area p95/p99 60/265 µK, correlation 0.99999996 and variance ratio
1.000038 coexist with a 9.705 mK departure at 35.625°N 74.375°W.
The control alone changes by 0.842 µK pooled volume RMS (zero for CFL
alone); advection, obduction and splitting matter beyond control error.
Annual peak three-mode amplitude across both domains was only 26.1 µK.

Terminal combined heat differences in table order after base are
−1.26, −47.69, −117.66 and −118.91 × 10¹⁵ J. Positive adds layer heat.
For daily .50, peak absolute monthly hemispheric differences in air–sea
damping, obduction, horizontal advective flux and divergence correction
are 7.26, 50.08, 67.65 and 54.40 × 10¹⁵ J. Import/export differences
peak at 1.03/68.40 × 10¹⁵ J. Split quadrature mismatch changes by up
to 85.59 × 10¹⁵ J versus 1.16 for half-day .50. Do not sum unsigned
peaks from different months. Diffusion redistributes heat (net difference
<735 J here); atmospheric and Ekman integral differences ≤1.32 × 10⁶ J
are rounding on ~10²⁰ J scales. The zero subsurface input stays zero.
Across all trials independently checked relative source/boundary errors
were <10⁻¹⁵, stage and transport <6 × 10⁻¹⁵, monthly <1.5 × 10⁻¹⁵,
cell closure <10⁻¹⁵ K and physical residual <1.01 × 10⁻¹⁰ W m⁻².
These establish accounting, not temporal accuracy.

Fresh processes verified the persisted December endpoints, identity and
inputs for 12/.50 and 18/.50. January control and B0 time and temperature
arrays matched continuously evolved counterparts exactly in both domains.
This is deterministic bounded continuation, not a new restart protocol.

## Decision

* **Retain 12/.25.** Best conservative CFL-only step is .375 if limiting
  transport perturbation; .50 is the stronger qualification candidate
  on speed, dense holdbacks and annual evidence. Neither is adopted.
* **18/.25** is the most promising coupling-only increase not already
  contradicted by testing; **18/.50** is the leading combined research
  candidate, not qualified on four winter dates. Daily .50 is fastest
  and potentially useful for exploratory visualisation only, not a
  scientific or interactive default. Daily .25 already fails; the extra
  speed from daily subcycling cannot justify ignoring those failures.
* **Immediate next investigation: E04g-5c**, narrowly compare a modified
  splitting schedule against CN/ABA at matched transport work in the
  failed winter window. Require dense exact dates and include diagnostic
  cost. The daily payoff and persistent frontal error justify that test,
  not a broad solver search or an assumption that splitting is the sole
  cause. No alternative implemented. Qualification, E04g-6 execution
  modes and E05 storage remain separate. One year cannot establish
  multidecadal equivalence.

## Reproduction and evidence

Use an empty `runs/e04g5b` in a separate research checkout, not the
original evidence directory. Follow [5a reproduction](e04g5a_timestep.md)
for the editable environment, verified E04f and 4a histories/cache,
4c build and retained 4d and 5a measurements, forecasts and masks.
Also requires local V02 records, M03 inventory and archived source.
The measured source tree was `8f5ca3e63eaf28474d057f5e697f930c7560ec96`
(parent plus three shared source changes); trial records additionally
pin experimental code, controls, inputs, resolved cases and outputs.
Reproduction at publication creates new identities and timings.
Use ordinary Python with assertions enabled, from the repository root:

```sh
set -eu
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 MKL_NUM_THREADS=1
export VECLIB_MAXIMUM_THREADS=1 NUMEXPR_NUM_THREADS=1 MPLBACKEND=Agg
mkdir runs/e04g5b
python -B experiments/e04g5b_controls.py
tags="w12500 a12250 a24250 a06250 a18250 a12125 a12300 a12330 a12375 a12440 a12500 b12500 b12375 b12300 b18250 b24250 b12250
s12250 s24250 s06250 s12500 n12250 n24250 n06250 n12500 s12375 n12375
a06125 a24300 a24375 a24500 b24500 b24375 b24300
f06250 f12250 f24250 f12500 f24500 s24500 n24500 s24375 n24375
n18250 n18500 n06125
a18500 b18500 y12250 y24500 y12500 y24250 y18500 r12500 r18500"
for tag in $tags; do python -B experiments/e04g5b.py "$tag"; done
python -B experiments/e04g5b_compare.py $tags
python -B experiments/e04g5b_modes.py $(printf '%s\n' $tags | grep '^[asny]')
python -B experiments/e04g5b_results.py
python -B experiments/e04g5b_figures.py
python -m pytest -q tests/test_e04g5b.py
```

This replays the selected matrix. In exploration, controls, diagnostics
and comparisons were reviewed in stages before expanding it. Tags encode
warm-up w, short a/repeat b, seasonal s/n, fixed f, year y or continuation
r, two digits of hours and three of CFL thousandths. R denotes E04f.
Pairs are reference first; signed differences are candidate minus
reference. Endpoint arrays list volume bias, MAE, RMS, area absolute
quantiles (K), maximum (K), latitude and east longitude (degrees),
volume correlation, standard deviation and variance ratios and signed
heat difference (J). Interaction arrays follow C, A, J differences from
R, then I. Full time series, original declaration and extension, operating
conditions, before-images, hash transitions and integrity records remain
local. No generated state histories are committed.

Validation: 11 focused tests, including production rejection and
experimental limits; 836 targeted passes, 77 frontend tests and build.
The source edits expose the original guarded loop, permit explicit
evaluation ceilings and verify extra completed samples. No production
clock, reporting reduction, historical evidence, backend selection,
physical parameter, storage policy or ENG-014 status changes.
