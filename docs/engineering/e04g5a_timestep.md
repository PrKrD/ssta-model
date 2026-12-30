# E04g-5a · How often must the model advance?

30 December 2026 · [Measurements](e04g5a_results.json) · [Clocks and trials](../../experiments/e04g5a.py) · [Physical limits](../../experiments/e04g5a_limits.py) · [Comparisons](../../experiments/e04g5a_compare.py) · [Figures](../../experiments/e04g5a_figures.py) · [Tests](../../tests/test_e04g5a.py)

**Retain 12 h and CFL 0.25.** Daily coupling reduced two-month trial
wall time from 36.27 to 26.49 s. It merits qualification, not adoption:
48 h already missed a developed-state regional criterion. The main
saving is fewer thermal solves and observations, not less transport.

## What is the reference?

Started from clean main and upstream `28929292c0e993610f1e24c174b6dfba70dcc61e`.
Checked [4d CI](https://github.com/PrKrD/ssta-model/actions/runs/52710295127),
both local seals, all 17,893 completion entries, prior live-file transitions
and E04f full/split history pins. The [4d annual comparison](e04g4d_full_precision.md)
and [measurements](e04g4d_results.json) give **140.76 s** reconstructed
E04f, **122.90 s** contemporary native CG64 (R), **96.95 s** Stream +
reusable global Direct LU64 (D; 128.30 s trial wall). 1.452× is an earlier
matched integration ratio, not a multiplier for this screen. The historical
numerical anchor below is the original [E04f](e04f_integrated_qualification.md)
native CG64 trajectory, not D and not observational truth.

February 2008 through January 2009, exclusive 1 February 2009: 366 days,
two 141 × 720 extratropical arrays. Temperature anomaly is a fixed-layer
mean, not skin SST. Retain the original active cells, geographically varying
late-winter H, ρ = 1025 kg m⁻³, cp = 3990 J kg⁻¹ K⁻¹, κ = 1000 m² s⁻¹,
γ = **16.072239642825945** W m⁻² K⁻¹ (not V05), mean circulation including
mean Ekman, Annual24 turbulent and anomalous Ekman mean-gradient heating,
corrected wet-pairs-v2, paired vertical exchange and zero incoming
subsurface anomaly. No salinity, coefficient fitting or changed masks.
Control omits advection and obduction. B0 uses the matched control for
artificial inflow. Start both at zero. Full float64, compact integer indices,
full scientific observations. R uses CG relative tolerance 10⁻¹⁴; D changes
the kernel and linear solution, **not** the physical acceptance criteria.

## Why these clocks survived

- [Regional scheme comparison](../archive/investigations/advection_scheme_comparison.md)
  (source change `29636d4`) compared explicit and implicit donor transport
  with MC MUSCL/SSP-RK2. Gaussian RMS 0.01278 versus explicit donor
  0.05248 illustrated less smearing. MC limits extrema; RK2 allows two
  bounded Euler updates rather than an unrestricted high-order extrapolation.
  The absolute-face 0.25 choice was deliberately stricter and passed divergent
  front tests and the [global pilot](../archive/investigations/global_muscl_advection_pilot.md).
  No evidence establishes 0.25 as a sharp limit or cost optimum.
  [A02b](../a02b_muscl_connectivity_correction.md) later removed reconstruction
  across dry apertures; old trajectories are not interchangeable with this one.
- [N01](../n01_numerical_convergence.md) found material local three-day
  BE/Lie error. Half versus quarter day passed its bounded comparisons;
  quarter day was a finer finite check, not truth. [N02](../n02_higher_order_coupling.md)
  compared BE/CN and splitting orders including BAB. Three-day CN/ABA
  achieved worst RMS/p99/peak 0.001375/0.006601/0.016550 K at 47.3% of
  half-day BE/Lie time. Observed RMS orders 1.57–1.89. [N03](../n03_refined_baseline.md)
  carried it through five years with its own control. [N04](../n04_extended_coupling.md)
  rejected all 5–30 day extensions; five days saved only 11.2%. Different
  circulation and fields prevent transferring the three-day decision.
- [V01-G2](../v01g2_targeted_convergence.md) needed six hours for demanding
  signed perturbations. [V01-G3](../v01g3_zero_initialized_policy.md) supported
  daily CN/ABA from zero but not three days. [V02](../v02_fixed_layer_baseline.md)
  then **failed** on developed Gulf Stream structure: daily vs six-hour
  p99 0.01131908 K on 12 February 1980. [V02-R](../v02r_fixed_layer_baseline.md)
  recovered at half day, first keeping control brackets fixed then confirming
  its own trajectory (worst northern p99 0.00222037 K). Thus today's half
  day is an application-specific accuracy decision, not an explicit
  stability limit. The historical per-scope RMS/p99/local criteria
  0.005/0.01/0.05 K motivate comparison, not automatic new authorisation.
- E04f and [E04g-1](e04g1_numerical_fidelity.md) preserve actual endpoint
  clocks, a fixed-bracket February refinement and independent audits.
  [2](e04g2_diagnostic_overhead.md) isolates observation costs,
  [3](e04g3_implicit_solver.md) motivates reusable factors and
  [4a](e04g4a_memory.md), [4b](e04g4b_precision.md), [4c](e04g4c_simd.md)
  distinguish memory changes from arithmetic and strict vectorisation.
  None qualifies a new interval. Monthly sample-and-hold is a forcing
  convention, not a claim that submonthly weather is resolved.

## One calendar, several operator clocks

![One completed clock](e04g5a_clock.png)

[Annual24](../../src/ssta_model/data/annual24.py) reconstructs the PC row
at index i for the month labelled i (January 2008 is the initial bracket,
index 1 is February). Both W m⁻² fields are held over [month start, next
start); positive heats water. [Coupling](../../src/ssta_model/core/higher_order_coupling.py)
sets N = ceil(S / maximum seconds), Δ = S/N. Over interval k, A advances
from kΔ to (k+½)Δ, B uses Δ from kΔ with midpoint losses and constant
sources, then A advances from (k+½)Δ to (k+1)Δ. These advances overlap;
**not** 2Δ elapsed. Control takes B only. The [donor](../../src/ssta_model/core/preview.py)
is the arithmetic mean of the two native cells touching each open face at
each control endpoint, linearly interpolated with fraction (half-step
offset + local stage seconds)/S, never a new bracket per half-step.
Outflow takes the interior tracer. Separate import quadrature checks test
the whole-month linear donor. Changes in integrated atmospheric or Ekman
input beyond roundoff would be errors, not timestep benefits.

Each A independently sets n = max(1, ceil((Δ/2)/(0.25/max r_abs))),
δ = Δ/(2n); sample inflow at jδ and (j+1)δ. The general
[advance](../../src/ssta_model/physics/advection.py) also supports an optional
maximum step (not supplied here), one step for zero rate, an inward rule
for donor advection and no explicit limit for implicit transport. No
additional one-hour cap. At 12 h, 28/29/30/31 days give 56/58/60/62
pieces, 43,200 s each and **six** 3,600 s substeps per half in both
hemispheres. At 72 h the same months give 10/10/10/11 pieces of
67.2/69.6/72/67.636… h. The 28-day case is illustrative, not in this year.

Each actual stage produces a monitor and process increments, each B a
solve record. Only completed states are comparable. Production retains
monthly endpoints, detailed February B0 and separate 6 h B0 verification
against the 12 h control (116 extra solves per hemisphere, 696 substeps
each). Control precedes dependent B0. A restart is from committed monthly
transactions, not a split stage, at unchanged policy. The annual primary
has 48 phase/hemisphere months; fine work is separate. Trials here write
monthly products, neither accepted receipts nor restartable checkpoints.

## Stability is not a timestep choice

For oriented outward volume transport F (m³ s⁻¹), V = area × H (m³),
r_in = Σ max(−F,0)/V, r_out = Σ max(F,0)/V and r_abs = r_in + r_out
(s⁻¹). Local absolute Courant number is δ r_abs; its maximum over the
advected core controls the entire hemisphere. Signed divergence is
r_out − r_in, not a bound. In balanced flow absolute counts twice inward.
Fixed-volume evolution uses −Σ F(q−T)/V: shared face flux plus divergence
correction. Thus constant T with equal donors is invariant, while integrated
content changes by minus external export plus the correction. Paired
obduction loss belongs to B; do not insert it again as explicit inflow.

**Sufficient range bound in exact arithmetic.** An incoming internal MC
trace lies between upstream donor and recipient: half the limited slope
cannot exceed the donor-to-recipient jump. Its contribution is a nonnegative
multiple of donor minus centre, coefficient ≤ |F|/V. On an outgoing face
the correction −(q−T) points towards the opposite upstream neighbour:
MC requires agreeing differences and the half-slope is also bounded by
that upstream jump. Same coefficient bound. Missing eligible wet pairs,
extrema or zero jumps give zero slope. Open outflow cancels, open inflow
uses the prescribed value. Summing yields an Euler convex combination if
δ r_abs ≤ 1 at every cell. Apply twice with each available inflow then
average with the original state. This proves an envelope (and positivity
for nonnegative data), **not** monotonicity of the nonlinear map in every
argument, multidimensional TVD, accuracy or necessity. It assumes the
[actual directional stencil](../../src/ssta_model/physics/masked_advection.py),
positive finite volumes, correct orientation and valid donors. No division
by a vanishing polar distance is needed. Production still enforces 0.25,
finite values, both Euler and final envelopes (2×10⁻¹¹ K slack) and
content residuals without clipping.

## Where the steps are spent

![Geographic limits and cumulative distributions](e04g5a_limits.png)

Local 0.25 ceilings in hours, over E3 only. Circles mark the minima.
The following are fractions **below 2 h**, not percentages of the
larger thermal grid. Machine results also partition 2/4/6/12/24/48 h,
give weighted quantiles and retain the ten most restrictive cells.

| Core | Cells | Minimum h | Median area / volume h | <2 h cells / area / volume (%) | Limit excluding first 1 / 10 / 0.1% / 1% (h) |
|---|---:|---:|---:|---:|---:|
| North | 44,177 | 1.1502 | 40.63 / 38.03 | 0.208 / 0.317 / 0.179 | 1.186 / 1.292 / 1.602 / 3.633 |
| South | 66,380 | 1.0366 | 36.38 / 30.70 | 0.110 / 0.119 / 0.086 | 1.135 / 1.298 / 1.974 / 3.357 |

At 35.625°N 74.375°W in the Gulf Stream (H 50.20 m, area 2,513 km²)
the signed outward W/E/N/S fluxes are −1.417/+2.724/+1.308/−2.168 Sv
(1 Sv = 10⁶ m³ s⁻¹). One nonzero internal face hop from an open cell;
top 1% active obduction rate. Off South Africa, 34.625°S 26.125°E
(H 46.69 m, 2,544 km²), +2.722/−3.147/−0.931/+1.157 Sv; northern
inflow is open but only ~12% of the absolute sum. Neither is polar or
a cardinal wet-mask edge. Both are strong-current decile cells in the
artificial-boundary neighbourhood, with ordinary four-face connectivity.
Large throughflow divided by modest volume matters more here than polar
convergence, extreme divergence or one bad face. Max absolute vs max
inward rates are 6.038 vs 2.930 and 6.699 vs 3.434 ×10⁻⁵ s⁻¹ respectively.
Exclusions are sorted diagnostics only. A small tail controls the
hemisphere but removing one bottleneck would give little relief. No cells
or currents changed. Packed maps retain both rates, outward difference,
volume, area, coordinates and shortest undirected nonzero-face graph
distance to open support; no implication of actual downstream travel time.

## Thermal memory: stable can still be wrong

With thermal volumes M (diagonal, shared cap pooled), symmetric diffusion
graph L and area A, the heat equation divided by ρcp has loss
K = L + diag(Aγ/(ρcp) + M r_ob). Use the actual reduced mass-weighted
obduction term; zero in control. Thus τ_surface = ρcp H/γ, not a global
constant. Local reciprocal diagonal rates measure removal **before**
neighbour replenishment, not eigenmode lifetimes. Volume medians and
shortest times (days):

| Process | North median / minimum | South median / minimum |
|---|---:|---:|
| Surface | 335.54 / 30.27 | 436.72 / 62.93 |
| Diffusive diagonal | 6.24 / 0.000765 | 5.78 / 0.730 |
| Obduction, nonzero only | 275.46 / 1.007 | 340.96 / 2.292 |
| Control diagonal | 6.13 / 0.000765 | 5.71 / 0.730 |
| B0 diagonal | 6.02 / 0.000765 | 5.61 / 0.700 |

Sparse symmetric largest eigenpairs of M⁻¹ᐟ² K M⁻¹ᐟ² (relative residual
<10⁻⁹) give B0 rates 0.030208 and 0.000030960 s⁻¹. Row-sum upper bounds
from loss + twice diffusion diagonal are 0.030267 and 0.00003232 s⁻¹.
Control rates 0.030208 and 0.000030924. Strongest eigenvector components
near 89.625°N and 78.125°S implicate narrow high-latitude zonal spacing,
not the transport bottlenecks. Slowest rates lie between minimum local
loss and its mass-weighted mean (constant Rayleigh trial): B0 north
3.28×10⁻⁹–7.57×10⁻⁸, south 7.16×10⁻⁹–5.75×10⁻⁸ s⁻¹.

![Decay versus CN](e04g5a_thermal.png)

For z = λΔ, exact exp(−z) versus (1−z/2)/(1+z/2). CN is linearly stable
but changes sign above 2 and tends to −1, retaining spurious alternating
memory rather than eliminating grid noise. Fastest northern B0 e-folding
~33 s: even 6 h gives −0.994; daily −0.9985 instead of effectively zero.
Southern fastest mode at 12 h gives +0.199 vs exact 0.263; daily −0.144
vs +0.069, three days −0.601 vs +0.00033. Neither hemisphere's spectral
extreme describes the amplitude actually excited. Smooth low modes make
daily coupling plausible, but not uniformly accurate; even a perfectly
solved LU system cannot remove this risk. Multiple days also approach
the fastest obduction timescale.

## Why fine transport does not fix a coarse split

For advective generator A and diagonal loss D, (AD−DA)ᵢⱼ =
Aᵢⱼ(dⱼ−dᵢ). Moving a parcel then damping it differs from damping it
at its origin; spatial H alters velocity per volume, surface loss and
source per volume. Obduction sharpens loss contrasts. Mixing across
different gradients need not commute with advection either. Even with
constant velocity, heating a pattern then translating gives a shifted
source, unlike heating at destination. A changing inflow can be imported
before or after a thermal update. Symmetric splitting cancels leading
ordering error for smooth autonomous operators, not nested commutators.
Limiter switches, changing brackets and integer subcycling complicate
nominal second order. Front displacement, damping and attribution can
change without violating conservation. The 6→12 h pair keeps identical
one-hour explicit steps: differences there cannot be explained by changing
δ, but include CN and splitting together. Larger intervals also alter δ.
Two months cannot establish phase spectra or persistent pathway changes.

## Work forecast

Annual primary sums across hemispheres; solves include equal control and
B0 counts, explicit steps are B0 only. Each B0 interval has two A calls,
each RK step two RHS evaluations. One monitor and process ledger per
stage; one solve record per B. Distinct factors count separate thermal
systems, each also builds the existing line factor. No per-step checkpoint.

| Max h | B solves | RK steps | RHS | Monitors | Global factors | Predicted integration s |
|---:|---:|---:|---:|---:|---:|---:|
| 3 | 11712 | 23424 | 46848 | 23424 | 4 | 397.9 |
| 6 | 5856 | 17568 | 35136 | 11712 | 4 | 217.5 |
| 12 | 2928 | 17568 | 35136 | 5856 | 4 | 136.2 |
| 18 | 1972 | 16762 | 33524 | 3944 | 12 | 110.9 |
| 24 | 1464 | 16836 | 33672 | 2928 | 4 | 93.6 |
| 36 | 988 | 16756 | 33512 | 1976 | 12 | 83.6 |
| 48 | 748 | 16576 | 33152 | 1496 | 12 | 76.3 |
| 72 | 508 | 16362 | 32724 | 1016 | 12 | 69.0 |

Before trials, priced each hemisphere/phase from the 4d yD primary
component totals: setup per new Δ, transport including observer per
internal step, remaining integration per interval. This individual run
is not the matched 4d median; no fine verification, output, admission
or audit is in that estimate. These are counts and predictions, **not**
annual benchmarks. At 3 h, each 1.5 h half needs two steps; 6 and 12 h
tie on transport. Even 72 h removes only 6.9% of 12 h RK steps. At
24 h, 11 north and 12 south per half give *more* annual explicit work
than 18 h. Daily avoids extra LU builds. Reuse by exact recurring Δ
is already included, not a separate speedup.

## Bounded measurements, not a new default

Apple M1 arm64, 16 GiB, AC, Python 3.11.6, NumPy 1.26.4, SciPy 1.17.1.
Single-thread numerical libraries; identical pinned strict Stream library
and Direct LU64. No profiler in measured runs. One full 18 h warm-up,
then fresh processes in order 12/72/6/48/18/36/24 and reverse, plus
48/12/24/72. No simultaneous analysis or acceptance tests during those
timing blocks. Independent fixed-bracket and seasonal trials below are
**not** timing replicates. Full stage diagnostics and February completed
B0 states, ordinary March outputs. No independent reporting reduction;
fewer stages inherently give fewer opportunities to see extremes. Full
trial wall includes admission, setup, reference reads, output, independent
monthly audits and final input recheck; excludes interpreter startup,
post-timing factor export, comparative analysis and journal service.
No separate refinement job folded into the timings.

| Max h | B solves / RK steps | Predicted s | Integration median [range] s | Wall median s | LU builds / median s | Peak MiB |
|---:|---:|---:|---:|---:|---:|---:|
| 6 | 960 / 2880 | 37.07 | 37.88 [37.85,37.91] | 54.27 | 4 / 1.65 | 1789 |
| 12 | 480 / 2880 | 23.74 | 23.98 [23.47,23.99] | 36.27 | 4 / 1.51 | 1468 |
| 18 | 324 / 2754 | 20.77 | 20.84 [20.74,20.93] | 32.16 | 8 / 3.26 | 1562 |
| 24 | 240 / 2760 | 16.75 | 16.25 [16.22,17.82] | 26.49 | 4 / 1.53 | 1240 |
| 36 | 164 / 2748 | 16.30 | 16.01 [15.74,16.28] | 25.87 | 8 / 3.24 | 1386 |
| 48 | 124 / 2728 | 15.13 | 14.96 [14.41,15.71] | 24.24 | 8 / 3.04 | 1382 |
| 72 | 84 / 2686 | 13.89 | 13.48 [13.11,13.83] | 22.52 | 8 / 3.19 | 1373 |

![Counts, prediction, measured costs and preliminary frontiers](e04g5a_trade.png)

Daily saves ~32% integration and ~27% wall versus 12 h, despite just
4.2% fewer RK steps. Illustrative first block 12→24 h exclusive seconds:
transport excluding observer 6.47→6.04, observer 2.20→1.90, implicit
excluding record 6.49→3.84, solve diagnostics 3.19→1.55, cell diagnostics
1.73→0.87, monitor 1.77→0.90, other coupling 2.12→1.14. These include
setup where incurred; do not add LU again. Median output 4.47→3.29 s,
audit 2.96→2.17 s, admission/setup ~4.2 s each. A distinct set of four
global factors costs ~117 MiB exported payload, excluding workspace
and line factors. Storing fewer February samples can offset this in RSS.
The 24 and 36 h timing ranges overlap; small rank differences are weak
evidence. No annual or interactive timing inference.

## What changing the transport target alone buys

In isolation only: 24 h on both actual packed grids using NumPy MC
reconstruction, signed pulses at the two limiting cells, smooth wave,
sign front and uniform tracer. Nonconstant tests prescribe a linear
−1 to +1 K inflow; constant +1 K uses matching inflow. These are controlled
stress fields, not observed anomalies. Deduplicate identical integer
schedules within each domain. Check each Euler stage against the initial
and already admitted inflows and integrate the shared-face export and
divergence correction with RK weights. The 0.25 replay agrees with the
guarded implementation within 2×10⁻¹³ K. No coupled guard was bypassed.

| Target | Steps N/S | Actual max N/S | Front volume RMS vs 0.125 (µK), N/S |
|---:|---:|---:|---:|
| 0.125 | 42/47 | .124/.123 | 0/0 |
| 0.20 | 27/29 | .193/.200 | 6.49/3.65 |
| 0.25 | 21/24 | .248/.241 | 14.1/6.41 |
| 0.30 | 18/20 | .290/.289 | 20.6/10.4 |
| 0.375 | 14/16 | .373/.362 | 37.9/17.7 |
| 0.50 | 11/12 | .474/.482 | 64.1/33.7 |

Last three rows exceed the original limit. Constants remained exact,
no envelope failure, worst relative closure <2×10⁻¹⁵. At 0.50 northern
front peak error reached 0.00459 K. The tests include limiter changes,
repeated steps and inflow/outflow but not long coupled trajectories.
The day here is one uninterrupted A interval; two 12 h or four 6 h
calls round independently. Fewer steps justify investigation, not a
general safety or accuracy claim.

## Accuracy at the same physical time

![B0 discrepancies at matched times](e04g5a_space.png)

Compare the two monthly endpoints with weights 29 and 31 days times
cell area or volume, not an unweighted mean of hemispheric percentages.
Relative RMS divides pooled error RMS by pooled reference RMS on the same
support. Compare B0−control **after** forming the paired difference.
February detailed B0 matches use gcd(N₁,N₂) positive common endpoints:
for 6/12/18/24/36/48/72 h vs 6 h these number 116/58/1/29/4/1/2 per
hemisphere. Compare exact rational positions and verify accumulated seconds
within 1 µs and calendar labels equal. No interpolation or nearest-time
substitution. Sparse coincidence is a limitation, especially 48 h.
Monthly labels below refer to the interval ending the next first of month.

**Regenerate both trajectories**, compared with complete 6 h D. RMS in
µK; last two columns K. Regional p99 is the worst February common-date
area-weighted value over the retained comparison masks, not a pooled
percentile. Self-comparison at 6 h is zero by construction.

| h | Control volume RMS | B0 area / volume RMS | B0 relative volume % | Contrast relative volume % | B0 peak | Regional p99 |
|---:|---:|---:|---:|---:|---:|---:|
| 12 | 0.210 | 12.78 / 9.70 | .00845 | .0431 | .00110 | .000586 |
| 18 | 0.546 | 30.57 / 23.02 | .0201 | .102 | .00267 | .00143 |
| 24 | 1.053 | 55.91 / 41.80 | .0364 | .186 | .00477 | .00266 |
| 36 | 2.336 | 116.31 / 86.44 | .0753 | .384 | .00908 | .00589 |
| 48 | 4.138 | 195.05 / 144.93 | .126 | .644 | .01549 | .00984 |
| 72 | 9.116 | 386.34 / 289.26 | .252 | 1.286 | .03177 | .02216 |

At 24 h the February peak lies near Japan (33.125°N 135.125°E);
the largest pooled regional RMS is Gulf Stream 470 µK. Strong currents
162, wet edge 88, open neighbourhood 121, rapid obduction 381, shallow
82, ≥65° absolute latitude 21 and polar row 0.40 µK. Thus the largest
spectral risk need not dominate actual forced errors. Area bias −0.537 µK,
MAE 8.68 µK. Northern February whole-field area p95/p99 0.0000437/
0.000236 K hide larger local errors. Endpoint volume correlations exceed
0.9999998 and centred standard deviation ratios span 1.000008–1.000021.
Terminal signed heat differences are −4.41×10¹⁶ J north and −1.60×10¹⁶ J
south. Small relative RMS does not bound local error or preserve a much
smaller contrast automatically.

Against **E04f CG64** the D 12 h B0 volume RMS difference is 2.01×10⁻¹⁵ K;
maximum over all detailed February states <1.3×10⁻¹³ K. D 6 h with the
original brackets matches E04f's separate fine run within 3.8×10⁻¹³ K.
Daily vs E04f B0 and contrast are 0.0286% and 0.146% relative volume
RMS. The observed 24/12/6 h complete-policy log₂ ratio of successive
B0 volume RMS differences is **1.76** on identical month ends. This is
a two-month endpoint estimate over one trajectory, not formal order:
north δ changes at 24 h, limiter branches change and 6 h is finite.

**Hold E04f control brackets fixed** throughout both months and advance
only B0. Relative to fixed 6 h, volume RMS at 12/24/48/72 h is
9.70/41.80/144.90/289.19 µK. Changing from fixed to regenerated brackets
at the same 24/48/72 h gives 0.137/0.643/1.488 µK RMS, up to 0.000206 K
locally at 72 h. A small but measurable boundary contribution, not
pure splitting error. These are separate comparisons, not additive norms.

**Developed state:** initialise both fields from the verified E04f July
endpoint and regenerate controls and B0 for August–September (31/30 days).
Versus E04f, B0 RMS 36.75 and 157.39 µK, contrast 0.0498% and 0.213%
at 24 and 48 h. August Gulf Stream p99 **0.00256 and 0.01140 K**.
The second exceeds the historical criterion even against 12 h. In February
72 h exceeds both RMS (0.00638 K) and p99 limits in the Gulf Stream.
These are accuracy warnings despite passing physical checks, not formal
requalification. Neither sparse endpoint success nor a different year's
daily result overturns V02.

**Accounting.** Across warm-up, repeats and secondary cases, maximum
absolute CFL 0.248406 or less; maximum stage/month relative residuals
3.43×10⁻¹⁵ / 6.07×10⁻¹⁶ or less. Maximum thermal residual 1.01×10⁻¹⁰
W m⁻², cell closure 6.67×10⁻¹⁶ K or less. Independent input-energy and
boundary-import relative errors <10⁻¹⁵ and <1.21×10⁻¹⁶. Daily vs 6 h
maximum monthly atmospheric/Ekman differences 1.51/1.25×10⁶ J are
summation roundoff on large flux integrals. In contrast, obduction,
export and split-quadrature mismatch differ by up to 5.78/8.59/9.92
×10¹⁶ J: evolving state and sample times matter. Closure checks internal
consistency, not equality of heat pathways.

## Decision and next work

E04g-1 nondominance on median integration versus each of area/volume
relative RMS, contrast, peak and worst regional RMS leaves **all seven**
on the preliminary error frontier. The 6 h point is its own anchor.
Against memory or factor count only 24 and 72 h survive. This arithmetic
does not overrule the 72 h accuracy failure or resolve overlapping
timings. No universal fidelity cut. **Keep 12 h and 0.25.** Half day
looks conservative for these smooth windows but not demonstrably
unnecessary. Daily is the strongest candidate for qualification;
18 h a smaller change at extra setup cost, 36 h little extra measured
reward, 48–72 h risky even for visual exploration of fronts.

1. **E04g-5b only next:** test 12/18/24 h with targeted developed-state,
   current, boundary and stiff-mode holdbacks, retaining 6 h checks.
   First optimise uniform integer subcycling; separately test modest
   0.30/0.375 targets with full physical guards and fixed brackets before
   any joint work. Highest potential per implementation effort. Reuse
   factors only on identical operators and Δ.
2. Narrow conditional E04g-5c to stiff decay or splitting if those block
   useful intervals. Analytical local damping alone misses diffusion and
   source/transport commutators; an L-stable alternative may over-damp.
   Moderate complexity, uncertain net gain. Do not schedule by default.
3. Defer local, regional or asynchronous multirate stepping. Concentration
   offers theoretical savings but reconciling shared fluxes, limiter halos,
   RK times and artificial boundaries is high risk and high effort.
   E04g-5d would qualify integrated choices over longer histories before
   adoption. E04g-6 automatic D/C capability selection, reference R and
   exact A, fixed-correction experiments and interactive services are
   recorded in the [roadmap](../../PROJECT_STATE.md#roadmap), not implemented.

## Reproduction and limits

Requires the research inputs, independently verified E04f histories,
4a cache, strict 4c build and qualified host described in [4d](e04g4d_full_precision.md).
Use a fresh research checkout with these dependencies and an empty
`runs/e04g5a`, never overwrite historical evidence. Original qualification
tree `d116e4c09277fa6109c5cd107d601732c71dfc6b` was the parent plus the
two evaluation audit changes; trial identity additionally binds the driver
and implementation. The inherited 60-month case describes the available
forcing, not the executed window. The trial's first index, hours and fixed
flag plus actual monthly records specify execution. In fixed trials the
original control is matched in physical time, **not** regenerated at trial
cadence. Experimental acceptance remains false. Run at repository root
with the editable scientific environment; pin the five thread settings:

```sh
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 MKL_NUM_THREADS=1
export VECLIB_MAXIMUM_THREADS=1 NUMEXPR_NUM_THREADS=1 MPLBACKEND=Agg
mkdir runs/e04g5a
python -B experiments/e04g5a.py forecast
for tag in w18 a12 a72 a6 a48 a18 a36 a24 b24 b36 b18 b48 b6 b72 b12 r48 r12 r24 r72 f6 f12 f24 f48 f72 s12 s24 s48; do
  python -B experiments/e04g5a.py "$tag" || exit 1
done
python -B experiments/e04g5a_limits.py
python -B experiments/e04g5a_compare.py
python -B experiments/e04g5a_figures.py
python -m pytest -q tests/test_e04g5a.py
```

[Monthly audit](../../src/ssta_model/monthly_audit.py) and
[representative checks](../../src/ssta_model/representative.py) verify
the actual equal subdivisions, accumulated elapsed seconds and rounded
calendar labels for evaluations. The 6 h trial is primary, not the usual
refinement job. Production admission and guards remain unchanged.

Results keys: w warm-up, a/b reversed blocks, r repeats, f fixed, s seasonal;
R historical. Pair keys reference–candidate. Endpoint vectors: area and
volume RMS, area p95/p99 absolute errors, peak (all K), heat difference J,
volume correlation, standard deviation and variance ratios. Raw timing
seconds, RSS bytes, rates s⁻¹, thermal quantiles days; distribution
quantiles 0.1/1/10/50/90/99%. Full regional, date, process, input and
state evidence retained locally; hashes in measurements and local seals.
No annual alternative integration, changed production limit, interactive
benchmark, or E04g-5b implementation.
