# E04g-6b · What accuracy buys interactive speed?

31 December 2026 · [Driver](../../experiments/e04g6b.py) · [Comparisons](../../experiments/e04g6b_compare.py) · [Tests](../../tests/test_e04g6b.py)

**Keep D50 for science and exact interaction.** Test the seeded predictor
SX1 at 12 h for responsive high fidelity and at 24 h only for rapid
exploration. Neither is a converged solver. Neither is adopted. This is a
comparison to a numerical model, not to SST observations or human judgement.

## What changed

Started from clean main `ec0c0eef95bef64a735e5b55e212db1ff4a03c4d`.
Verified [6a](e04g6a_services.md), its two seals, all 6,203 completion
products, live transitions, tree, upstream and [CI](https://github.com/PrKrD/ssta-model/actions/runs/52823360003).
No production code, defaults, historical files or scientific thresholds
changed. The [5d D50](e04g5d_decade.md) trajectory, not the CG reference,
is the temperature comparator. [N01](../n01_numerical_convergence.md),
[V02](../v02_fixed_layer_baseline.md) and [V02-R](../v02r_fixed_layer_baseline.md)
motivate explicit checks in developed fronts; a good global score cannot
overrule a local fine-grid-in-time failure.

Same Annual24 forcing, zero start 1 February 2008, both hemispheres,
141 × 720, wet support and fixed late-winter H. No change to mean flow,
anomalous mean-gradient heating, subduction, zero incoming subsurface
anomaly, matched time-interpolated control, γ=16.072239642825945 W m⁻² K⁻¹,
κ=1000 m²/s, ρ=1025 kg/m³, cp=3990 J kg⁻¹ K⁻¹. Strict float64 Stream
MUSCL–MC SSP-RK2, original ABA. Suffix = physical hours between solves;
24 is genuine daily, not Q6. At CFL .50 both do 8,784 RK2 steps per
paired leap year but 2,928 versus 1,464 thermal solves. Every timed
candidate evolves its own two controls before B0. No new coupling,
precision, spatial approximation, painting, backend dispatch or frontend.

Reused the [3 solver definitions](../../experiments/e04g3_solver.py):
CG64 line-preconditioned CG (rtol 1e−14, atol 0, cap 500); LU64
MMD_AT_PLUS_A sparse LU once per system; FCk starts at area × old
temperature and applies x ← x + M(b − Ax) k times. M is the natural
longitude-line inverse with full diagonal, using the existing compiled
CSC forward/backward substitutions. The small off-line coupling explains
rapid convergence, but missing meridional corrections can modify numerical
damping in either direction, as in the [two-box analysis](e04g3_implicit_solver.md).
Residual is a signed artificial source, not a change to prescribed γ or κ.

**Temporal reuse.** In scaled coordinates let δ be solved minus incoming
thermal state, not the entire ABA increment. P1/P2 add the previous δ to
the initial guess before one/two corrections. X1 predicts 2δ₋₁ − δ₋₂
with zero missing history. SX1 instead uses ordinary FC3 for each month's
first two solves, then X1. Reset predictor history, not the state, at
forcing changes. Each runner owns its increments. In exact arithmetic
the error is (I−MA)ᵏ times the guess error. Smooth increments make a
second difference much smaller than the original increment. The argument
does not ensure stability for discontinuous input. In particular X1's
small endpoint errors can hide large cancelling startup errors.

## Controls before timing

Separate experimental path only. First verified candidate-specific CFL
dispatch: the discarded pilot replaced its grid after binding and used
.25. Its outputs are isolated, not in any comparison. The corrected
driver binds after constructing the observing grid and checks work and
clocks offline. Main benchmarks use the persistent interactive service
without the extra scalar observer. The full scientific service remains
strict. The pre-run exploratory ceilings were |T| 50 K (the inherited
10 K runaway guard is stricter), relative physical residual 0.1, maximum
100 W m⁻², area-mean absolute algebraic heat defect 1 W m⁻² per solve.
These are gross-failure stops, not tolerances for science: local O(100)
flux errors, domain-wide sustained injection or a tenth of RHS magnitude
must not pass. Require finite values and non-increasing squared correction
norm weighted by diag(A) within 1e−22; one step has no trend test.
Retain input, solver status, transport, CFL, clock and state checks.
Record every physical face residual, separately evaluate Ax−b on
approximate paths, and count strict failures rather than calling a
fixed-count completion convergence. No approximate arm is accepted evidence.

February and August 2010 started from matching authenticated 6a monthly
states, not from annually reset histories. On each system warmed the first
real RHS seven times and checked deterministic repeats, measured factor
storage and setup, and compared each solve to LU on the same incoming
state. Extra audit LU, ledger and timings excluded from annual trials.
Temperature errors include evolved controls unless explicitly marked
fixed donor. In February north B0, FC1's 15.833 mK peak endpoint error
vs same-clock LU at 12 h fell to 0.152 mK with P1; the worst X1 error
across systems was 5.024 µK. SX1 cut the peak physical defect from
7.64 to 0.070 W m⁻². At 24 h FC1 reached 30.54 mK. The measured
half-day northern B0 median linear costs were CG 14.35, LU 5.57,
FC3 4.91, FC2 3.26 and FC1 1.85 ms. Avoiding another correction matters;
the residual pass and non-solver work do not disappear.

## Paired year · February 2008–January 2009

Apple M1 16 GiB, arm64, one numerical thread. Warm screens then two
fresh-process blocks in opposite order. AC at 32 of 39 annual launches;
seven late reverse launches on battery. Six of 13 long launches on battery.
No recorded thermal warning. Background activity uncontrolled. Median and
MAD of two observations are descriptive; they are not uncertainty bounds.
Same monthly snapshots and daily February B0 observations for interactive
trials. Offline comparison excluded. Wall includes admission, preparation,
integration, final checks and benchmark endpoint writes in block A only;
both retain state digests. Scientific also samples half-days in February
and retains budgets. H is one fresh isolated historical E04f full-service
year (197.60 s integration, 275.68 wall), not multiplied prior speedups;
scientific D50 median 58.05 s integration, 63.70 wall. Ratios compare
integration, not equal reporting or equal mathematics across services.

| Method | s | MAD | Wall s | vs LU12 | vs scientific | vs H | B0 area RMS % | Peak mK |
|---|---:|---:|---:|---:|---:|---:|---:|---:|
| CG64-12 | 73.86 | 0.84 | 79.44 | 0.66 | 0.79 | 2.68 | 1.989e-12 | 2.691e-10 |
| CG64-24 | 51.01 | 1.34 | 56.71 | 0.96 | 1.14 | 3.87 | 0.02885 | 9.910 |
| LU64-12 | 48.93 | 0.44 | 54.64 | 1.00 | 1.19 | 4.04 | 0.000 | 0.000 |
| LU64-24 | 35.40 | 0.94 | 41.01 | 1.38 | 1.64 | 5.58 | 0.02885 | 9.910 |
| FC3-12 | 49.22 | 1.25 | 54.91 | 0.99 | 1.18 | 4.01 | 0.0001773 | 0.003662 |
| FC3-24 | 33.74 | 0.59 | 39.46 | 1.45 | 1.72 | 5.86 | 0.02883 | 9.907 |
| FC2-12 | 41.91 | 0.15 | 47.61 | 1.17 | 1.39 | 4.71 | 0.01304 | 0.2726 |
| FC2-24 | 33.19 | 2.02 | 38.98 | 1.47 | 1.75 | 5.95 | 0.05737 | 9.801 |
| FC1-12 | 37.34 | 0.18 | 42.92 | 1.31 | 1.55 | 5.29 | 0.9627 | 21.36 |
| FC1-24 | 29.82 | 2.31 | 35.69 | 1.64 | 1.95 | 6.63 | 1.905 | 42.24 |
| P1-12 | 38.34 | 0.87 | 44.00 | 1.28 | 1.51 | 5.15 | 0.01281 | 0.1803 |
| P1-24 | 28.23 | 0.07 | 33.90 | 1.73 | 2.06 | 7.00 | 0.05841 | 9.883 |
| P2-12 | 43.44 | 1.98 | 49.15 | 1.13 | 1.34 | 4.55 | 0.0001722 | 0.002296 |
| P2-24 | 31.01 | 0.29 | 36.62 | 1.58 | 1.87 | 6.37 | 0.02885 | 9.909 |
| X1-12 | 38.05 | 1.22 | 43.92 | 1.29 | 1.53 | 5.19 | 0.0001256 | 0.004906 |
| X1-24 | 30.29 | 2.09 | 35.95 | 1.62 | 1.92 | 6.52 | 0.02893 | 9.911 |
| SX1-12 | 37.85 | 0.48 | 43.84 | 1.29 | 1.53 | 5.22 | 0.00006680 | 0.003846 |
| SX1-24 | 28.53 | 0.16 | 34.27 | 1.71 | 2.03 | 6.93 | 0.02881 | 9.908 |

Plain FC3 has no resolved half-day advantage now; FC2 saves 14.4%.
At daily cadence FC3 and FC2 save only 4.7% and 6.3% versus daily LU.
Removing reporting exposes solver cost, but also makes the fixed-cost
guard material. Daily LU saves 27.7% vs half-day LU; SX1 saves 22.7%
at half-day and 41.7% daily. Annual SX1 linear / total thermal / transport
seconds were 5.88 / 16.84 / 19.72 half-day and 3.09 / 8.60 / 18.66 daily.
Even free daily SX1 linear work would save only another 10.8% with
everything else fixed. Peak median process RSS 928 / 925 MiB vs 1,084
for half-day LU. The existing compiled line path plus temporal prediction
is sufficient to expose transport as the main remaining cost.

**Empirical frontier.** Minimise annual integration and relative B0 area
RMS: LU64-12, SX1-12, SX1-24, P1-24. Same for volume and own-control
contrast. All other arms are dominated on these projections. Peak or
Gulf Stream p99 instead brings in P2-12 and FC2-24 and drops SX1-24.
Including all resource, latency, residual and field objectives leaves all
18 non-dominated: not a useful single decision rule. No arbitrary weights.
P1-24 wins the annual median by only 0.31 s versus SX1-24 and loses
sustained throughput; it doubles annual relative RMS and greatly increases
residuals. FC1, P1, X1 and SX1 have overlapping ranges in several pairs;
don't turn small timing distinctions into separate modes.

Guideposts, not gates: SX1-12, X1-12, FC3-12 and P2-12 below 0.001%;
P1/FC2 half-day near 0.01%; daily LU and SX1 between 0.01 and 0.05%;
daily FC2/P1 just above 0.05%. None between 0.1 and 0.2% or 0.2 and
0.5%; FC1-12 near 1% and FC1-24 above 1%. A single fidelity percentage
would conceal both regional error and artificial heating.

## Five-year operation

Thirteen paths ran continuously through January 2013 (1,827 days).
Actual paired wall includes monthly preparation, both controls, B0 and
benchmark output. South B0 milliseconds are warm prepared-donor calls
after the first month. A daily advance advances twice as much time but
can feel slower per call. No rendering, serialization or input latency.

| Arm | Wall s | Years/h | Days/s | South p50 / p95 / p99 ms | Peak physical W m⁻² |
|---|---:|---:|---:|---:|---:|
| SX1-12 | 198.50 | 90.68 | 9.20 | 21.04 / 25.76 / 42.64 | 0.2281 |
| SX1-24 | 152.64 | 117.92 | 11.97 | 35.37 / 41.77 / 47.17 | 0.7035 |
| LU64-24 | 176.61 | 101.92 | 10.35 | 39.22 / 42.28 / 45.46 | 1.971e-10 |
| FC2-12 | 219.22 | 82.11 | 8.33 | 22.99 / 24.72 / 27.93 | 0.3692 |
| FC2-24 | 160.26 | 112.32 | 11.40 | 36.38 / 41.37 / 49.47 | 1.363 |
| FC3-24 | 174.11 | 103.38 | 10.49 | 38.84 / 40.50 / 43.43 | 0.02954 |
| FC3-12 | 270.07 | 66.65 | 6.77 | 25.32 / 43.38 / 60.52 | 0.004280 |
| P1-24 | 161.78 | 111.26 | 11.29 | 36.04 / 53.75 / 88.68 | 68.35 |
| P1-12 | 204.44 | 88.05 | 8.94 | 22.00 / 28.49 / 47.42 | 35.02 |
| X1-12 | 200.88 | 89.61 | 9.09 | 21.60 / 26.95 / 33.75 | 35.11 |
| X1-24 | 150.14 | 119.89 | 12.17 | 35.24 / 39.08 / 49.60 | 68.66 |
| P2-12 | 222.20 | 81.01 | 8.22 | 22.97 / 26.52 / 39.94 | 0.3692 |
| LU64-12 | 255.00 | 70.59 | 7.16 | 25.06 / 28.68 / 51.51 | 1.731e-10 |

Advance plus snapshot p50/p95/p99 was 21.04/25.82/42.23 ms for SX1-12
and 35.37/41.80/46.83 for SX1-24. Median copy alone ~0.022 ms.
Ten years at those five-year rates would take ~397 and ~305 seconds
(extrapolation, not a decade test). All 14,616 half-day or 7,308 daily
approximate solves per sustained arm missed at least one original physical
threshold; neither LU path did. SX1 mean absolute area defect averaged
equally over systems and solves was 3.07e−5 / 2.27e−4 W m⁻²; P1 daily
0.0163. The retained physical limits are 1e−6 W m⁻² and 1e−10 relative.

### Energy and controlled attribution

For each seasonal solve recompute heat change plus net diffusive export,
damping and obduction removal minus prescribed input using midpoint
temperature and face differences. Positive defect is unexplained heating.
Independently compare the algebraic norm, then reconcile endpoint heat with
thermal change and actual RK inflow − outflow + upward − downward terms.
Signed anomalies need not yield positive flux integrals. Global diffusion
cancels to roundoff, not local zero. In February 2010 northern B0, SX1-12
prescribed −8.36479e20 J, damping removal −1.88653e20, obduction removal
3.476e18, gross absolute diffusion 9.890e20, net −21 J. The residual
supplied +1.455e14 J (absolute 1.284e16); SX1-24 +1.676e15 J
(absolute 9.367e16). FC2-12 gave +1.256e17 J. These are sample-specific,
not a constant forcing correction. Peak same-RHS SX1 solve error was
7.14 µK at half-day and 57.30 µK daily. Replacing only the candidate's
donor bracket with same-clock LU changed its northern B0 February endpoint
by up to 0.744 and 4.35 µK respectively (FC2-12 121 µK, FC3-12 1.64 µK).
These are diagnostic interventions, never performance shortcuts.

On **1 March 2010** compare continuously evolved B0 with the retained
[5d finite comparator](e04g5d_decade.md) (6 h/.125, one month from
the historical reference, not truth). Gulf Stream RMS / area p99 / max
in mK: SX1-12 1.750 / 9.022 / 10.549; SX1-24 9.882 / 56.585 / 69.220;
daily LU 9.885 / 56.593 / 69.229. FC2 daily slightly reduces p99 to
56.296, FC3 daily to 56.585. No rescue: daily misses all three gates
(5 / 10 / 50 mK). SX1-12 passed all sampled masks on this date.
This is not evidence for every date, or permission to use an inexact
solve for research budgets.

## What happens at a forcing change?

The predictor estimates the *thermal* increment in area-scaled coordinates.
If consecutive increments vary nearly linearly, the two-increment predictor
leaves a second difference for the line correction, rather than the whole
increment (FC1) or its first difference (P1). This works best within a
month of prescribed forcing. It is not a bound on the solution error:
advection, the changing donor and sharp fronts can all break that smoothness.
With zero prior increments X1 starts like FC1 and then doubles a lone
increment. SX1 spends four extra corrections per system-month to supply
two accurate increments from the **current** forcing. It neither resets
the temperature nor reuses an obsolete increment across months.

Peak instantaneous physical defect across all four systems and 60 months,
W m⁻². Columns group by solve number *within each month*, not elapsed year.

| Method | First | Second | Third | Fourth onward |
|---|---:|---:|---:|---:|
| X1-12 | 35.025 | 35.111 | 1.197 | 0.416 |
| SX1-12 | 0.00428 | 0.00426 | 0.228 | 0.0832 |
| X1-24 | 68.386 | 68.662 | 4.618 | 1.711 |
| SX1-24 | 0.0295 | 0.0294 | 0.703 | 0.358 |

The largest seeded defect occurs on the first one-correction solve.
The peak over the **last** solve of each month falls to 0.0191 / 0.0721
W m⁻² (12 / 24 h). The maximum over year one vs year five was
0.110 / 0.130 half-day and 0.344 / 0.426 daily, below the intervening
maxima. These are recurring transition effects, not a single cold start.
P1 has large first-step peaks too (35.02 / 68.35); FC3 avoids them at
the cost of three corrections everywhere.

For B0, integrate the signed and absolute **area means** of ρcp(Ax−b)
over actual solve durations, separately per domain. The scaled system
makes this a flux per area; it has the same sign as the independent
face residual. Over five years SX1-12 gives +2.32 / +3.41 J m⁻² north /
south vs absolute 7,070 / 7,174. SX1-24 gives +20.75 / +28.56 vs
50,806 / 52,138. Positive steps: 1,788 / 1,980 of 3,654 half-day;
891 / 984 of 1,827 daily. A small net heating remains after strong
cancellation; the defect is not a uniformly signed heat source.
At the northern B0 half-day peak of 0.199 W m⁻² the mean absolute
defect is just 0.000458 W m⁻². This indicates strong spatial variation;
the scalar logs do not locate the residual cells. Temperature maps below
are **not** maps of residuals.

An instantaneous flux imbalance is not a temperature increment. The
solve error is the inverse operator applied to the residual, then divided
by area; the heat-capacity term scales as ρcp H/Δt. Subsequent forcing,
transport and damping evolve that error. A small, short-lived defect
can miss a very strict flux tolerance on every step yet leave very small
monthly state errors. Integrated defects are not the endpoint heat-content
difference and cannot replace a coupled heat ledger.

## Do the annual rankings survive?

[Measurements](e04g6b_results.json) · [Reducer](../../experiments/e04g6b_results.py) · [Publication projection](../../experiments/e04g6b_summary.py) · [Figures](../../experiments/e04g6b_figures.py)

![Annual integration, historical acceleration and prepared B0 latency](e04g6b_cost.png)

![Annual cost versus four error measures](e04g6b_frontier.png)

The next table uses both hemispheres at 60 common **completed monthly**
timestamps, weighted by calendar duration and active area or volume (area
× fixed H). Percentages are 100 × RMS(error) / RMS(reference) for the
same field, not a correlation score. Contrast subtracts each arm's own
control. The final column compares first and fifth February–January
blocks in absolute B0 RMS. No missing timestamps were interpolated.

| Method | B0 area % | B0 volume % | Control area % | Contrast area % | B0 max mK | Year 1 → 5 µK |
|---|---:|---:|---:|---:|---:|---:|
| LU64-12 | 0 | 0 | 0 | 0 | 0 | 0 → 0 |
| FC3-12 | .0001646 | .0001689 | .0001624 | .0001820 | .00388 | .309 → .347 |
| FC2-12 | .01210 | .01237 | .01190 | .01330 | .298 | 22.75 → 25.49 |
| P1-12 | .01208 | .01265 | .01283 | .01544 | .303 | 22.35 → 25.22 |
| P2-12 | .0001625 | .0001705 | .0001729 | .0002082 | .00410 | .301 → .339 |
| X1-12 | .0001107 | .0001085 | .0000638 | .0001251 | .01146 | .219 → .237 |
| SX1-12 | .00005368 | .00005651 | .00002146 | .00008356 | .00570 | .117 → .118 |
| LU64-24 | .04277 | .03608 | .000442 | .07304 | 58.678 | 50.35 → 81.61 |
| FC3-24 | .04276 | .03608 | .001217 | .07312 | 58.674 | 50.32 → 81.59 |
| FC2-24 | .06299 | .05970 | .04619 | .09169 | 58.537 | 100.13 → 127.09 |
| P1-24 | .06427 | .06205 | .05136 | .09837 | 58.538 | 101.94 → 129.03 |
| X1-24 | .04281 | .03611 | .000814 | .07305 | 58.691 | 50.48 → 81.69 |
| SX1-24 | .04276 | .03606 | .000336 | .07303 | 58.669 | 50.29 → 81.58 |

**Growth and seasonality.** SX1-12 annual RMS was 0.117, 0.127, 0.133,
0.142, 0.118 µK. SX1-24 rose to 167.38 µK in year three then fell to
98.18 and 81.58. Daily LU follows almost exactly. Every non-reference
path peaked before year five by annual RMS. There is no sustained monotonic
growth here, not a proof of asymptotic stability. Grouping by forcing
month, daily SX1 RMS peaks in February (154.66 µK) vs September
(73.06 µK); half-day varies from 0.114 to 0.141 µK. A single annual
benchmark understates mature daily error.

![Monthly errors, interaction and finite-reference stress comparison](e04g6b_growth.png)

**Localisation.** SX1-12 peaks at 5.695 µK on 1 March 2011 at
43.625°S, 58.625°E. Daily SX1 peaks at 58.669 mK on 1 March 2010
at 36.625°N, 286.125°E. At most 0.695% of either hemisphere's active
area exceeds 1 mK for daily SX1, 0.0257% exceeds 10 mK; no sampled
sign flips where |D50| > 0.1 K for either SX1. Five-year regional RMS
(µK, equal monthly weights within region):

| Mask | SX1-12 | SX1-24 |
|---|---:|---:|
| Gulf Stream | 0.353 | 2,100 |
| Kuroshio | 0.146 | 177.3 |
| Agulhas | 0.276 | 209.9 |
| Southern limiting cells | 0.094 | 2,186 |
| Northern wet edge | 0.181 | 144.4 |
| Northern rapid obduction | 0.330 | 1,033 |

For the finite 1 March 2010 check all seven half-day paths pass all
43 masks; all six daily paths fail the same seven northern masks:
E3 support, safe interior, strongest current decile, North Atlantic,
Gulf Stream, rapid obduction and full active. These overlapping masks
are not independent events. All other masks pass, including the artificial
boundary neighbourhoods, depth extremes, wet edges, high latitudes,
Kuroshio, Agulhas and southern limiting cells. The test compares continuous
trajectories with a fine month started from the historical reference;
it includes inherited differences. It is not a same-start solver test.

![Local errors against D50, not against the fine month](e04g6b_space.png)

**Variability, heat and stiff modes.** SX1-12 / SX1-24 pooled B0 signed
bias is +0.000115 / −1.254 µK. Largest absolute hemispheric endpoint
heat-content differences are 7.28×10¹⁴ / 2.24×10¹⁷ J. The corresponding
worst absolute departure of the spatial variance ratio from one is
9.22×10⁻⁷ / 1.48×10⁻⁴. RMS changes of local temporal standard deviation
are at most 0.070 / 82.74 µK across hemispheres. Changes in lag-one
correlation of the deseasonalised full-domain means are at most
1.87×10⁻⁸ / 2.19×10⁻⁶; across all 13 paths the latter stays below
2.77×10⁻⁵. Five annual cycles cannot establish climatological equivalence.
No convincing large-scale damping shift is apparent. P1-24 changes
variance ratios by up to 0.001364 despite similar peak frontal error.

Project B0 errors onto the [three stiffest B0 modes](../../experiments/e04g5b_controls.py)
in each hemisphere (mass projection, unit-peak modes). Largest coefficient
discrepancies are 6.52×10⁻¹⁰ K half-day and 4.12 µK daily, the latter
essentially shared by daily LU. Peak RMS change in maximum four-neighbour
jump is 0.181 versus 535 µK. These samples do not rule out alternating
submonthly or externally excited transients. The other phase projections
use the same B0 basis for comparison, not separate control eigenvectors.

## Attribution and selection

Let T = LU24 − LU12, S = candidate12 − LU12 and D = candidate24 − LU24.
Combined error is T + D; interaction is D − S. We verified the squared
norm identity including 2⟨T,D⟩ at every mask and month. Below, RMS in µK
over northern B0 (area weights; equal weight per month). T alone is 146.322.

| Solver | S | D | T + D | D − S | Positive cross terms / 60 |
|---|---:|---:|---:|---:|---:|
| FC3 | .484 | 3.707 | 146.285 | 3.223 | 12 |
| FC2 | 35.652 | 138.591 | 199.487 | 102.939 | 13 |
| P1 | 35.116 | 141.012 | 201.923 | 105.896 | 18 |
| X1 | .337 | 2.728 | 146.450 | 2.392 | 54 |
| SX1 | .150 | 1.222 | 146.280 | 1.074 | 10 |

SX1's cross term is positive in 8 southern months but 23 Gulf Stream
months. In that mask it reinforces in two of five Februaries and no
Septembers. FC2 slightly reduces Gulf Stream RMS (2,100 to 2,092 µK)
yet raises southern RMS from 58.86 to 107.77 µK. Cancellation is not
a transferable accuracy improvement. The daily SX1 solver discrepancy
is much smaller than the daily splitting discrepancy. Improving the
initial guess cannot recover the missing half-day coupling.

![Five-year speed and signed-field decomposition](e04g6b_sustained.png)

**Five-year frontier.** Minimising paired wall and B0 area RMS, volume
RMS or own-control contrast gives LU64-12, SX1-12, SX1-24 and X1-24.
The other nine are dominated on these projections. Maximum error also
admits P2-12 and FC2-24. The full joint vector eliminates only X1-12.
P1-24 loses its annual speed lead and has larger sustained RMS, physical
defects and tail latency than SX1-24. X1-24 saves 2.50 s in five years
but its peak defect is 98 times larger; mean absolute defect is 0.02784
vs 0.000227 W m⁻². Mixed power, single long runs and overlapping annual
ranges leave close speed ranks unresolved. The choice does not depend on
resolving them, so no additional timings were run.

SX1-12 / SX1-24 initialisation took 5.47 / 5.08 s. Monthly preparation
across all 240 records took 6.18 / 6.21 s inside integration. Median
paired month 3.16 / 2.42 s vs 4.04 for D50; wall per year 39.70 /
30.53 vs 51.00 s. Sampled process high-water marks from months 4 to
60 rose from 815 to 839 / 897 to 932 MiB. This includes growing timing
logs, not a leak test. South B0 advance-only and combined samples number
1,798 each at half-day and 917 / 881 daily (alternation resets monthly).

**Decision for E04g-6c:** compare LU64-12 with SX1-12 for high fidelity
and SX1-24 for rapid exploration. Do not add a separate balanced mode.
Retain scientific D50, strict verification and historical production
unchanged. An external edit, donor discontinuity or restart without
matching history must invalidate the predictor and reseed before reuse.
Test this against stale-history behaviour, sharp painted fronts and
polar alternating modes. No user-input, rendering or visual-fidelity
claim follows from smooth historical forcing.

## Reproduction and recovery

The original declaration, plan, brief, launch logs and implementation
snapshots remain under ignored `runs/e04g6b/`. A failed macOS framework
load in the restricted environment stopped the combined reduction **at
interpreter launch**, after the last 60-month run. This does not establish
why the session ended. Kept the failure log, rejected pilot, interrupted
drafts and annual reduction. Verified the same interpreter outside that
restriction. No integration or timing was repeated. Recovered all 4,268
non-pilot float64 endpoint files against their state digests, including
the warm-up; reverse interactive trials intentionally retain hashes only.
Both scientific years matched all 48 corresponding D50 budgets. Rechecked
the isolated E04f journal at its original pin. Both scope reductions now
coexist; replacement brackets must match February's common January endpoint
and the same-clock February LU control end, with correct duration. Annual
rows, screens, frontiers and signed decompositions reproduced exactly;
annual field summaries also matched apart from adding the seasonal cycle.

Use the [6a environment and dependencies](e04g6a_services.md#reproduce),
including the 4d reconstruction, 5d fine and daily histories, 6a lS,
5b mode weights, Stream matrix build and 3 line library. Keep assertions
enabled. For **analysis only**, use a separate copy of the retained
evidence in a checkout with the same relative paths, without existing
analysis destinations. From repository root:

```sh
set -eu
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 MKL_NUM_THREADS=1
export VECLIB_MAXIMUM_THREADS=1 NUMEXPR_NUM_THREADS=1 MPLBACKEND=Agg
python -B -c 'import numpy, scipy, matplotlib, xarray, ssta_model'
python -B experiments/e04g6b_results.py
python -B experiments/e04g6b_summary.py
python -B experiments/e04g6b_figures.py
python -m pytest -ra tests/test_e04g6b.py
python -m pytest -ra
ruff check .
ruff format --check .
```

For an independent new campaign only, use a fresh destination in a
separate checkout. Run these trials **before** the analysis commands
with the same environment. Never write into the original evidence.
The release driver supports all tags. The first 28 screens used driver
171c2b1b, X1 screens, warm-up and first eight interventions 9a2b0ffe,
the rest 56b00b53 (SHA-256 prefixes). The successive changes add X1
then SX1, not different earlier correction definitions. Exact old bytes
and tree identities are recorded locally. New timings and identities
will not be identical.

```sh
run_trial() {
  (date; uptime; pmset -g batt; pmset -g therm; memory_pressure -Q) > "runs/e04g6b/$1.host"
  if [ "$1" = yH ]; then
    python -B -I experiments/e04g6b_history.py yH
  else
    python -B experiments/e04g6b.py "$1"
  fi
}
for b in u v; do
  for h in 12 24; do
    for m in LU64 CG64 FC3 FC2 FC1 P1 P2; do run_trial "$b$m-$h"; done
  done
done
for t in uX1-12 uX1-24 vX1-12 vX1-24 dFC2-12 dFC3-12 dFC2-24 dFC3-24 \
  dP1-12 dP1-24 dX1-12 dX1-24 wLU64-12 uSX1-12 uSX1-24 vSX1-12 vSX1-24 \
  dSX1-12 dSX1-24; do run_trial "$t"; done
reverse=""
for t in LU64-12 FC3-24 P1-12 CG64-24 SX1-12 FC2-24 X1-12 FC1-24 P2-12 \
  LU64-24 FC3-12 P1-24 CG64-12 SX1-24 FC2-12 X1-24 FC1-12 P2-24 S; do
  run_trial "a$t"
  reverse="b$t $reverse"
done
run_trial yH
for t in $reverse; do run_trial "$t"; done
for t in SX1-12 SX1-24 LU64-24 FC2-12 FC2-24 FC3-24 FC3-12 P1-24 P1-12 \
  X1-12 X1-24 P2-12 LU64-12; do run_trial "l$t"; done
```

**Reading the JSON.** Raw timings s, bytes, latency percentiles p50/p95/p99
in ms (monthly integration in s), masks on the established active grids,
east longitudes, K and J unless labelled. Trial tags u/v = February/August
2010; d = controlled February donor; a/b = opposing annual blocks; l =
continuous. Cycle starts with February forcing. Regional arrays are RMS,
peak, RMS change in local standard deviation, bias and signed SD change
(K). Named lag pairs are reference/candidate lag-one correlations after
removing the monthly climatology. Interaction arrays: month count,
RMS T, S, D, combined and interaction (K), positive cross-term count,
mean cross term (K²). Screen maxima: relative physical, peak W m⁻²,
absolute and absolute-valued signed means W m⁻², relative algebraic,
same-RHS peak K. Thermal arrays: change, input, damping, obduction,
net and gross diffusion, signed and absolute defect (J); transport:
up, down, export, import (J). Full monthly records and uncondensed
reductions stay local. Absence of a coupled ledger is not zero error.

**Local checks.** 22 focused tests including deliberate wrong donors,
clock errors, signed cancellation and dual-scope retention. The 6a
acceptance file set plus the new tests passed 889; repository suite
1,591 passed, 12 unchanged skips, one existing Starlette warning. Ruff
lint and formatting passed (711 files); retained frontend run 77 passed,
none failed. No frontend or shared scientific code changed. The 46
seasonal/intervention screens' maximum relative algebraic and physical
residuals agree within 6.6×10⁻¹⁶ absolute. No experimental health stop.
This is engineering evidence, not independent E06 qualification.
