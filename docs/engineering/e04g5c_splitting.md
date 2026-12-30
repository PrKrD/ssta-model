# E04g-5c · Can daily coupling recover the Gulf Stream front?

30 December 2026 · [Measurements](e04g5c_results.json) · [One-day tests](../../experiments/e04g5c_diagnose.py) · [Driver](../../experiments/e04g5c.py) · [Comparisons](../../experiments/e04g5c_compare.py) · [Extra sites](../../experiments/e04g5c_sites.py) · [Reduction](../../experiments/e04g5c_results.py) · [Figures](../../experiments/e04g5c_figures.py) · [Tests](../../tests/test_e04g5c.py)

**Daily endpoints can pass, but the inexpensive one-solve method did not.**
Two positive compositions recovered the tested regional gates. The best
(Q6) is half-day evolution with adjacent transport combined, not a way
to eliminate a thermal solve. Its annual wall saving versus 12 h/.50
was 9.4%, with fewer completed states. Keep 12 h/.50 as the preferred
scientific candidate, not a production change.

## What failed and what was held fixed

Started clean at `f788ecb0d07a1684f4eb6f8e95f0834fe616ad1b`, matching
upstream. Verified the [5b publication](https://github.com/PrKrD/ssta-model/actions/runs/52728135722),
tree, 9,797 completion products, before-images, E04f annual and split
histories and 4a pins. Recomputed **every** winter gate against the
retained fine run before alternative trials, matching the original rows.
[5a](e04g5a_timestep.md) explains the clocks; [5b](e04g5b_cfl.md)
established the local failure and the weak excitation of the polar modes.

The user retains 12 h/.25 for historical reproduction and production,
selects 12 h/.50 for subsequent scientific qualification and leaves
24 h/.50 experimental. Retire all 18 h policies: irregular common times,
extra calendar factors and interpretation cost. Preserve their evidence.
No new intermediate or multi-day runs. This supersedes 5b's recommendation
to pursue the 18 h compromise, not its measurements.

All policy runs use [4d D](e04g4d_full_precision.md), strict Stream SIMD
and reusable Direct LU64 with full diagnostics and one numerical thread.
The CG64 E04f trajectory remains the historical anchor. Both 141 × 720
arrays retain fixed late-winter H, Annual24, original mean Ekman and
anomalous mean-gradient heating, E3 wet-pairs-v2 MC MUSCL, SSP-RK2,
paired exchange, zero subsurface donor anomaly, κ = 1000 m²/s,
γ = 16.072239642825945 W m⁻² K⁻¹, ρ = 1025 kg/m³, cp = 3990 J kg⁻¹ K⁻¹.
This tests temporal fidelity, not observational skill.

**Frozen design.** Use 6 h/.125 as a finite comparison, never exact
truth. From common E04f November endpoints, use December 2008–January
2009 for diagnosis; hold back February–March from zero and August–September
from July. Regenerate each policy's control and B0; compare B0 and its
difference from its own control. At every exact shared completed B0
time, check each hemisphere and 5b mask separately using area weights:
RMS ≤5, interpolated p99 absolute error ≤10 and absolute maximum ≤50 mK.
Sort absolute errors, place them at cumulative area midpoints, interpolate
at 99% of total area. No state interpolation. Gulf Stream = active cells
within radius five grid indices of 36.125°N 73.875°W. Also examine
Agulhas (50–30°S, 10–60°E) and the ten recorded southern limiting cells
separately. They supplement, never replace, the original masks.
Use [E04g-1](e04g1_numerical_fidelity.md) month-end field metrics weighted
by physical month duration and area or volume. Rank first by local gates,
then broader field, contrast and mode effects, then reproducible savings.
Stop on physical failure; retain accuracy failures. No fitting to January.

| Original ABA | Winter Gulf p99 vs fine (mK) | Failing dates, 00 UTC |
|---|---:|---|
| 12 h/.25 | 3.030 | none |
| 12 h/.50 | 3.007 | none |
| 24 h/.25 | 10.464 | 26–31 Jan and 1 Feb |
| 24 h/.50 | 10.268 | 29–31 Jan and 1 Feb |

The last row first failed on 29 January and peaked on 1 February:
1.728 mK RMS, 12.300 mK maximum. This echoes [V02](../v02_fixed_layer_baseline.md)
(11.319 mK p99, 12 February 1980) and the improvement at half-day in
[V02-R](../v02r_fixed_layer_baseline.md) (1.616 mK). It does not prove
identical causes: different initial conditions, forcing and pre-correction
wet connectivity. Rely on [5b's recovery](e04g5b_cfl.md) of original
records and archive inventory, not a purported replay of USB fields.

## Where the error comes from

![Regional regression and fixed-start diagnostic omissions](e04g5c_mechanism.png)

The worst cell, 35.625°N 74.375°W, is also the northern CFL bottleneck.
H = 50.20 m and volume 1.262 × 10¹¹ m³. Signed **outward** W/E/N/S fluxes
−1.417/+2.724/+1.308/−2.168 Sv imply throughflow east and north. The
full stencil in the measurements gives, at the end of January:

| Quantity | West | Centre | East |
|---|---:|---:|---:|
| Fine anomaly (K) | −.736 | −.473 | −.221 |
| Daily minus fine (mK) | −.463 | −12.300 | −.338 |
| H (m) | 40.47 | 50.20 | 63.26 |
| Obduction rate (day⁻¹) | .074 | .306 | .224 |

The east–west change is 0.515 K over two cells. The centre loses
anomaly to obduction on a 3.27-day timescale versus surface relaxation
0.00676 day⁻¹. With a negative anomaly these terms warm the layer.
Snapshot diffusion is +0.00304 K/day; January atmospheric and Ekman
heating are −37.16 and −112.73 W/m². An open cell is just one face away.
The west donor slope is disabled; the other three end on the centred MC
branch. Completed daily ABA states show 0/0/3/2 local branch switches
over winter, Q4 0/0/4/1. This is not a record of all internal stages.
The strongest centred gradient in the mask stays at index (110,569)
(zero-based); 0.50845 K/cell fine, 0.50915 daily, 0.50843 Q4. No
whole-cell peak displacement or evidence of gross artificial smoothing;
this cannot exclude subcell shifts.

**Reset experiment.** Start 1, 15, 26, 29 and 31 January independently
from that day's fine initial state. Hold the fine December–January
control endpoints fixed, retaining the entire month as donor clock.
An independent sparse CN implementation with the same reduced masses
and full operator reproduces original daily endpoints from their own
starts and donors to 2 × 10⁻¹² K. The diagnostic centre errors (mK):

| Day advanced | Accumulated daily | Reset daily | Reset half-day |
|---|---:|---:|---:|
|1|−4.572|−4.748|−.960|
|15|−10.535|−10.308|−1.980|
|26|−11.872|−11.600|−2.229|
|29|−12.119|−11.837|−2.273|
|31|−12.300|−11.989|−2.304|

Most of the final error is generated anew within the last day, not
inherited from weeks of anomalous transport. This does not exclude
advection across the local stencil within a day. On 31 January:

* Changing only to daily control donors moves the reset result −0.00114 mK.
  Refining B in place into four CN steps changes the original minus refined
  result by +0.207 mK. Pure thermal daily minus two halves is +0.731 mK.
* With 1 h RK steps throughout, daily minus four six-hour compositions
  is −12.214 mK. Six-hour .25 minus fine is +0.044 mK. Thus neither the
  .50 ceiling nor thermal truncation alone accounts for the discrepancy.
* With identical 2 h RK steps daily minus half-day is −9.685 mK.
  Omitting obduction reduces this to −1.312 mK, removing prescribed heat
  gives −7.324, removing diffusion −9.105 and removing surface loss
  −9.811. These are separate counterfactuals, **not additive fractions**.
  Only these offline diagnostics omit physical terms. They implicate
  transport across heterogeneous obduction, with source placement also
  important. No recalibration or production omission follows.

## Why changing the order matters

Write A for horizontal anomaly transport and B(T) = q − LT for the
thermal tendency. Here q includes prescribed heating divided by ρcpH
and L includes positive losses and the diffusion stiffness operator.
With a locally linear A, the difference A(B(T)) − B′(T)A(T) is
Aq + (LA − AL)T. A parcel heated upstream is not heated at its
destination; spatially varying H changes both heating and loss. Loss
before transport samples a different rate from loss afterwards. Wet
geometry and variable transport likewise prevent diffusion from commuting
with A. The controlled BA minus AB endpoint is −111.26 mK at the centre.
That measures ordering sensitivity, **not** the error of symmetric ABA.

For smooth autonomous operators, reversing a symmetric composition
cancels the leading order-dependent term, leaving nested commutators
at cubic local order plus the individual CN/RK errors. MC branch changes,
open donors and changing monthly forcing limit this argument. Formal
order is not a local guarantee. [N02](../n02_higher_order_coupling.md)
measured manufactured orders 2.0061 BAB and 1.9987 ABA but one-day
p99 1.487 versus 0.902 mK, with 35.98 versus 23.83 core seconds.
Its fine CN comparison reversed an earlier BE-reference cancellation.
Those timings are context only. N01, N03 and N04 do not qualify a
larger clock on this corrected circulation.

![Positive compositions and actual integer work](e04g5c_schedules.png)

The two clocks each cover 24 h; they are not added. In execution order:

* Daily ABA: A12 B24 A12. BAB: B12 A24 B12.
* Q4: A4 B12 A16 B12 A4. Q6: A6 B12 A12 B12 A6.
  These are positive palindromes. Q6 puts the two thermal samples at
  the quarter points. Q4 is the adjacent earlier two-hour grid node to
  the first Gauss point (5.07 h), mirrored about noon. It brackets
  the exact second moment with Q6: normalized mean squared distance
  from noon 1/9 and 1/16 versus 1/12. This motivates a placement test,
  not a claim of Gaussian accuracy for noncommuting flows.
* Q6 combines adjacent transport calls from two half-day ABA pieces.
  Both calls use 2 h steps and the same physical donor times. This
  preserves the state here, not the noon observation. Q4 and BAB each
  use 11 northern and 12 southern steps versus 12/12 for Q6 and both
  .50 ABA baselines. Q4 northern 2+7+2 means the middle step length
  is 16/7 h (peak CFL .49681). BAB uses 24/11 h there. Forcing all
  three to exactly 12 steps in the last-day diagnostic gives BAB
  +21.581 and Q4 +4.163 mK versus +21.625 and +4.214 with normal
  ceilings. Ordering, not the one-step difference, dominates.

For decay z = λΔ the CN multiplier is C(z) = (1−z/2)/(1+z/2).
C(z/2)² ≠ C(z); substituting a full solve between adjacent BAB steps
changes evolution and loses the physical endpoint. The inhomogeneous
source increment also changes, particularly across month boundaries.
Reuse factors, not solutions. A staggered restart would still require
a physical endpoint solve. A cheap source-only correction leaves the
large unforced discrepancy; splitting obduction off would require a
new paired exchange quadrature. Neither is supported as a shortcut
by the reset tests. No negative stages or new solver.

Each actual B uses the old/new midpoint for damping, diffusion and
obduction and its own duration for input energy. Each A uses both
SSP-RK2 stages and linearly interpolated face donors at actual offsets.
The A and B exchange quadrature difference is retained explicitly.
The [audit](../../src/ssta_model/monthly_audit.py) constructs expected
offsets independently of the [driver](../../experiments/e04g5c.py);
[verification](../../src/ssta_model/representative.py) checks transport
records, solve duration and budgets. The [monthly writer](../../src/ssta_model/monthly.py)
samples only after the last actual stage. All controls in the modified
methods perform two B halves. Parent case metadata records the original
policy; experimental split, target, stages and trial specify the override.
All alternatives remain unaccepted research products.

## Regional recovery and independent holdbacks

![Three seasonal screens and measured wall trade-off](e04g5c_screen.png)

Worst individual regional p99 in mK versus 6 h/.125. The daily methods
share 60, 61 and 62 exact dates respectively; 12 h samples twice as
often. Daily passes do not certify intermediate states.

| Method (.50) | Feb–Mar | Aug–Sep | Dec–Jan | Winter RMS / local maximum, worst mK |
|---|---:|---:|---:|---:|
| Original daily ABA | 3.581 | 5.307 | 10.268 | 1.728 / 12.300 |
| BAB | 8.301 | 6.478 | 22.780 | 4.135 / 26.418 |
| Q4 | 1.740 | 1.773 | 5.036 | .971 / 5.554 |
| Q6 | 1.049 | 1.763 | 2.935 | .566 / 3.187 |
| Half-day ABA | 1.049 | 1.767 | 3.007 | .592 / 3.276 |

BAB failed 44 winter mask/dates, including the very first day.
Its opposite-signed error is not an improvement. The ten southern
limiting cells also fail on 29 dates (peak p99 16.851 mK). Q4 and Q6
pass all three windows, including every additional southern check.
Across the three windows their worst limiting-cell p99 values are
4.246 and .888 mK. The broad Agulhas box alone would miss BAB's failure.

Winter northern Q4/Q6 peak p99 (mK): rapid obduction 2.951/1.346,
Kuroshio .369/.172, strong currents .783/.383, artificial boundary
.280/.138. Q4 is better than original daily here, worse than half-day.
At the terminal Gulf cell Q4 overshoots the fine value by +4.393 mK,
versus −2.393 for Q6. The smaller absolute discrepancy is not uniform
cancellation of this error with donor error: all three modified controls
follow half-day CN, and the reset comparison reproduces the sign reversal.
The Q6 gain over half-day in peak p99 is **only sampling**. Every shared
state and timestamp matched exactly, including both hemispheres and
controls. BAB was not carried into the year.

## Cost of recovering accuracy

Apple M1, 16 GiB, battery, numerical libraries single-threaded, no external
profiler. Fresh processes, warm half-day run then forward/reverse order.
Full per-stage service, no diagnostic thinning. Integration includes
monitoring. Wall includes admission, setup, reads, computation, output
and independent verification, excluding interpreter launch, later analysis
and production transaction publication. Short medians ± MAD and wall
ranges are observations from two runs, not confidence intervals.

| Method | Integration s | Wall range s | Wall median s | Daily saving retained, integration / wall |
|---|---:|---:|---:|---:|
| 12 h/.25 | 16.24 ± .40 | 26.65–27.93 | 27.29 | — |
| 12 h/.50 | 12.47 ± .14 | 22.87–22.96 | 22.92 | 0 / 0% |
| Daily ABA | 8.28 ± .004 | 16.27–16.36 | 16.31 | 100 / 100% |
| BAB | 11.40 ± .10 | 19.32–19.44 | 19.38 | 25 / 54% |
| Q4 | 12.14 ± .08 | 19.96–20.18 | 20.07 | 8 / 43% |
| Q6 | 12.59 ± .32 | 20.32–21.21 | 20.77 | −3 / 33% |

Retained saving = (half-day .50 time − candidate time) / (half-day
.50 time − daily ABA time). Integration gain for Q6 is not resolved.
The [E04g-1 frontier](../../src/ssta_model/analysis/pareto.py) uses
worst fine-window discrepancies with separately measured short and
annual costs, not a fictional fine annual trajectory. Failed policies
are shown but excluded from ranking. Short integration versus B0 volume
error favours half-day .50 and Q4, not Q6; the single annual timing
puts Q6 ahead of both. The latter ordering is too close for a durable
performance claim. Short-window worst relative B0/contrast volume RMS
is .00823/.04198% for half-day and Q6 versus .01531/.07807% Q4 and
.03614/.18437% original daily. There is no single accuracy percentage.

![Annual performance, polar response and physical consequences](e04g5c_annual.png)

One continuous year from zero in order half-day .50, Q4, daily ABA,
Q6. Four LU builds each (~1 s factorisation, 122–123 MB of factors).
All .50; counts include both domains and matched control. RHS and
RK donor-time evaluations are twice RK2 steps. No extra source corrections.

| Method | Integration / wall s | A calls / RK2 | B solves / monitored stages | Peak RSS GB |
|---|---:|---:|---:|---:|
| Half-day | 72.83 / 106.51 | 2928 / 8784 | 2928 / 5856 | 2.85 |
| Daily ABA | 45.06 / 70.75 | 1464 / 8784 | 1464 / 2928 | 2.21 |
| Q4 | 70.51 / 96.90 | 2196 / 8418 | 2928 / 5124 | 2.32 |
| Q6 | 70.25 / 96.54 | 2196 / 8784 | 2928 / 5124 | 2.30 |

Q6 retains 9.3% of the integration saving and 27.9% of the wall saving;
Q4 retains 8.4% and 26.9%. Against 12 h/.50, Q6 delivers 1.037×
integration and 1.103× wall; it costs 1.56× and 1.36× original daily
times. For half-day → Q6, transport/probe 13.45/5.42 → 13.04/4.93 s,
thermal/records 19.22/12.33 → 19.25/12.41, stage/cell diagnostics
7.18/6.97 → 6.31/6.35, other coupling 8.27 → 7.96. Output falls
17.52 → 13.18 and verification 12.27 → 9.16 s. Much of the gain is
from fewer intermediate records and samples, not faster thermal physics.

### Annual science and persistence

Shared dates with half-day: 189. Q6 exactly reproduces every shared
control and B0 array. Fresh half-day and daily ABA also match 5b.
A fresh Q4 continuation from persisted December matched all January
times and arrays. Q4 against half-day .50 changes control by zero,
B0 area/volume RMS by 30.90/23.34 µK (.01771/.01514%), contrast
volume RMS by .03461%. Peak Gulf p99 6.644 mK on 1 December, versus
6.984 against historical 12 h/.25. At the final northern endpoint
Q4 volume bias −.181 µK, MAE 6.93 µK, area p95/p99 26.6/122.5 µK,
correlation .999999982 and variance ratio .999999794 coexist with
a 6.786 mK local error. Seasonal peaks recur, not steady drift.

Final combined heat differences from half-day (.50), positive into
the layer: Q6 zero, Q4 −8.68 and original daily −117.65 × 10¹⁵ J.
For Q4 the largest absolute monthly hemispheric differences in surface
damping, obduction, advective flux, divergence correction and split
quadrature mismatch were 1.07, 5.97, 16.00, 14.52 and 19.88 × 10¹⁵ J.
These are not additive. Export changed by up to 16.00 × 10¹⁵ J;
import by ≤65,536 J (roundoff), atmospheric and Ekman totals by zero.
Diffusion redistributes heat; net differences <911 J. No residual was
assigned to physics. Across trials, peak source and boundary relative
errors <6 × 10⁻¹⁶, algebraic <1.7 × 10⁻¹⁵, physical <8.73 × 10⁻¹¹
W/m², stage/transport <4.7 × 10⁻¹⁵, monthly <1.48 × 10⁻¹⁵,
cell closure <9 × 10⁻¹⁶ K. All original 5b guards remained active.

All modified methods have the same pure B propagator as half-day.
Reuse [5b's controlled tests](e04g5b_results.json): fastest northern
mode retains +.99389 per day versus −.99847 daily; synthetic polar
checkerboard retains 94.0% versus 98.1% squared amplitude. Southern
checkerboard retains 1.85% versus 2.64%. Slow-mode log decay error
per day falls from −z³/12 to −z³/48 at leading order. Two flips
can mask stiff memory. Annual saved three-mode peaks stay below
1.06 × 10⁻¹⁰ K north; south 24.21 µK half-day/Q6, 20.44 Q4,
26.00 daily. Q4's southern stage proxy flips 36 times versus three
at half-day; peak band RMS .544 versus .546 mK. Q6's daily sampling
alone doubles the southern second-difference proxy to ~10 µK despite
identical shared fields. No evidence that unresolved polar modes
cause the winter Gulf error. Sharp painted anomalies could behave
differently; retain that test for E04g-6/V04-R, not a solver search.

## Decision

**Q6 is the best daily-output configuration, not a new cheaper daily
thermal method.** Q4 genuinely changes placement and recovers the
tested gates, but its extra regional error buys no robust advantage
over Q6. Neither justifies maintaining a separate production backend.
Original daily .50 remains exploratory only. This does not establish
long-history equivalence or interactive latency.

**Immediate next investigation: E04g-5d** — integrated qualification
of the user-preferred 12 h/.50 against the retained references. Keep
Q6 as a daily-output comparison, not a replacement for required noon
states. No adoption. E04g-6 retains D/C capability selection, explicit
override, recorded identity, CG64, LU64 and three/two fixed float64
correction arms; E05 retains archival precision.

## Reproduction and limits

Use a fresh checkout with the qualified editable environment, builds,
cache, scientific inputs and verified local histories described in
[5b](e04g5b_cfl.md), including 5a spectra, masks and limits. Do not
overwrite prior evidence. The measured source tree was
`3d6fe576ba9c64715a48f90e6bfcc7be005f486b` (parent plus the four
shared source changes), with trial hashes for the driver and D identity.
A published checkout creates new run identities. From the repository
root with assertions enabled:

```sh
set -eu
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 MKL_NUM_THREADS=1
export VECLIB_MAXIMUM_THREADS=1 NUMEXPR_NUM_THREADS=1 MPLBACKEND=Agg
mkdir runs/e04g5c
python -B experiments/e04g5c_diagnose.py
python -B experiments/e04g5c_diagnose.py --placement
for tag in nBAB nQ4 nQ6 sF sQ4 sQ6 sBAB wH aH aD aQ4 aBAB aQ6 aR bR bQ6 bBAB bQ4 bD bH yH yQ4 yD yQ6 rQ4; do
  python -B experiments/e04g5c.py "$tag"
done
python -B experiments/e04g5c_compare.py n06125-nBAB n06125-nQ4 n06125-nQ6 n12500=nQ6 nBAB nQ4 nQ6
python -B experiments/e04g5c_compare.py aH=bH aD=bD aR=bR aBAB=bBAB aQ4=bQ4 aQ6=bQ6 aH=aQ6 s12500=sQ6 a12250=aR a12500=aH a24500=aD a06125-aBAB a06125-aQ4 a06125-aQ6 aBAB aQ4 aQ6 sF-sBAB sF-sQ4 sF-sQ6 sF-s24500 sF-s12250 sF-s12500 sBAB sQ4 sQ6 aH-aQ4 aR-aQ4 n12500-nQ4 n12250-nQ4 s12500-sQ4 s12250-sQ4 n12500-nBAB n12250-nBAB aH-aBAB aR-aBAB s12500-sBAB s12250-sBAB
python -B experiments/e04g5c_sites.py
python -B experiments/e04g5c_compare.py yH=yQ6 yQ4=rQ4 y12500=yH y24500=yD yH-yQ4 y12250-yQ4 y12250-yQ6 yH-yD yH yQ4 yQ6 yD
python -B experiments/e04g5c_results.py
python -B experiments/e04g5c_figures.py
python -m pytest -q tests/test_e04g5c.py
```

This replays the matrix selected in stages. Trial prefixes: w warm-up,
a/b February–March repeats, n northern and s southern winter, y year,
r January continuation. F fine, R historical clock, H preferred clock,
D daily ABA (not the backend). Numeric suffixes refer to retained 5b
runs. Pair names give reference first; equals checks exact shared states.
Annual gate counts cover six intensive months and six endpoint-only
months, not daily samples for the whole year. Monthly B0 vectors:
volume RMS, bias, MAE, area p95 and p99, local maximum (all K),
latitude/longitude (degrees N/E), volume correlation and variance ratio,
signed heat difference (J). Stencil rows run north to south, west to
east; fields are T and daily error (K), H (m), volume (m³), obduction
(day⁻¹), diffusion (K/day), atmospheric and Ekman heat (W/m²), surface
loss (day⁻¹). Site switches count changes of active limiter branch at
saved times, not identical-cadence switch probabilities.

Predeclaration, exact prior bytes, live digest transitions, trial records
and full series remain in local research storage. No generated state
histories committed. No change to historical acceptance, solver selection,
archival precision or engineering finding status.
