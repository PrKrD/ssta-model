# E04g-5d · Does faster transport change a decade of results?

31 December 2026 · [Measurements](e04g5d_results.json) · [Trial driver](../../experiments/e04g5d.py) · [Historical service](../../experiments/e04g5d_history.py) · [Comparison](../../experiments/e04g5d_compare.py) · [Extreme](../../experiments/e04g5d_peak.py) · [Reduction](../../experiments/e04g5d_results.py) · [Figures](../../experiments/e04g5d_figures.py) · [Tests](../../tests/test_e04g5d.py)

**Recommend D50 for future scientific work, without changing production.**
Direct matched annual integration was **1.79×** faster than freshly
reconstructed [E04f](e04f_integrated_qualification.md). Across February
2008–January 2018 the area RMS difference was 2.51 µK. The largest
monthly cell difference was 1.45 mK, not a drift of the whole ocean.
Genuine daily coupling gave a very different answer at the same front.
For historical reproduction keep native CG64 at 12 h/.25; D25 is a
near-equivalent accelerated historical clock, not a bitwise substitute.

## Design and evidence

Started at clean main and upstream `e24d2ff54e11424f615809c50ea783cbe5c0238a`.
Checked [5c CI](https://github.com/PrKrD/ssta-model/actions/runs/52771740993),
completion SHA-256 `1d53aeb545962a7de19a5599d4e4211f1915d0a14e9b0419d7b665bc90cef44f`,
5,657 product records, exact old/live transitions, E04f native, split and
NumPy histories and 4a pins. Retain all predecessors, six new live preimages
and their transitions locally. No scientific source or configuration changed.

Both signed Annual24 series cover January 1979–October 2026 (574 months).
Before results, chose the original comparison start, five and ten February–January
years and the last Aug–Sep and Dec–Jan windows. Both grids have 141 × 720
cells. Reverified maps and all 61 original PC labels including the unused
January 2008 anchor. No resampling, cloned years or observational fit.
Zero on 1 February 2008, then **3,653 days** per arm with its own independently
evolved control and matched boundary brackets. Month 13 reloads each arm's
own signed January endpoint; months 13–120 run without a break. At month 60
another process later restarted D50 for February–March 2013: all eight
endpoint arrays matched uninterrupted execution exactly. Research replay,
not a new production checkpoint format.

As in [5b](e04g5b_cfl.md) and [5c](e04g5c_splitting.md), retain fixed
late-winter H, E3 wet-pairs-v2 connectivity, mean Ekman and geostrophic
circulation, atmospheric and anomalous mean-gradient heating, zero incoming
subsurface anomaly, paired subduction/obduction, γ = 16.072239642825945
W m⁻² K⁻¹, κ = 1000 m²/s, ρ = 1025 kg/m³ and cp = 3990 J kg⁻¹ K⁻¹.
Float64 MC MUSCL, SSP-RK2 and Crank–Nicolson throughout. No relaxed
thresholds. Each experiment retains stage monitors, source and physical
ledgers, solver checks, independent monthly audits and lossless float64
endpoints. Dense B0 states only in February 2008 and the two late windows.
Experimental acceptance flags remain false by design; physical breaches
abort, not convert into a production receipt.

## Direct service comparison

H below means the isolated historical executable for R, **not** another
physical policy. Reused the [4d reconstruction](e04g4d_full_precision.md):
source revision `2ccb4fc`, qualification tree `a350a9b`, published
`601de0a`, original binary and input pin. R in the common harness uses
native transport, original CG64 line preconditioning (rtol 1e−14, atol 0,
500 iterations maximum). Both H years reproduced all 164 saved R fields
each, including dense February. D = [strict Stream](e04g4c_simd.md) plus
reused Direct LU64, not a synonym for daily. ABA unless noted.

Apple M1, 16 GiB, Python 3.11.6, NumPy 1.26.4, SciPy 1.17.1. Fresh
processes, warm caches, one numerical thread. H short warm-up, H, D50
warm-up, forward then reverse R/D25/D50/Q6/D24, H. A preliminary R reached
month 12 but called a Stream-only postcheck on a native function; retained
that attempt, scoped the check as in 4d and repeated from scratch.
Admission still verifies the native binary. Host switched power between
launches of Q6 and D24 in block A. Block B entirely on AC. No recorded
thermal warnings; power and background load were not controlled.
Two observations describe spread, not confidence intervals.

| Arm | Integration A / B (s) | Median ± MAD | Wall A / B (s) | Median ± MAD | Peak MiB¹ |
|---|---:|---:|---:|---:|---:|
| H |129.06 / 204.64|166.85 ± 37.79|178.96 / 282.94|230.95 ± 51.99|2304|
| R 12/.25 |111.77 / 175.77|143.77 ± 32.00|132.89 / 208.50|170.69 ± 37.80|1787|
| D25 12/.25 |87.16 / 134.28|110.72 ± 23.56|108.70 / 166.88|137.79 ± 29.09|2139|
| D50 12/.50 |73.39 / 113.27|93.33 ± 19.94|95.34 / 145.91|120.62 ± 25.28|2023|
| Q6 24/.50 |108.34 / 105.66|107.00 ± 1.34|137.31 / 136.09|136.70 ± 0.61|2094|
| D24 24/.50 |73.07 / 67.93|70.50 ± 2.57|104.88 / 98.17|101.53 ± 3.36|1868|

¹ Maximum across annual and continuation processes. Timers exclude imports,
cold compilation, factor export for sizing and offline analysis. Original
E04f was 231.367 s integration, 298.668 s elapsed including explicit prefix
comparison. Do not divide that old observation by today's fastest trial.
H includes publication, refinement and verification outside the 48 primary
integrations. Contemporary wall includes admission, extended input checks,
writing, audit and rechecks, not a production journal. **1.91× H/D50 wall
is a different-service ratio**, not a promised production gain.

Median integration ratios: H/R 1.16 (including reporting improvements),
R/D25 1.30 (backend and solver), D25/D50 1.19 (transport subcycling),
R/D50 1.54 and H/D50 1.79 (direct blocks 1.76 and 1.81). H/D25 1.51.
The 73.52 s median H→D50 saving comprises 23.08 s to the contemporary
reference, 33.05 s to D25 and 17.39 s to D50. On AC, R→D25 linear work
fell 44.54→17.41 s and advection excluding probes 49.53→38.90 s.
D25→D50 advection including probes fell 52.04→29.50 s.

![Annual measurements and separate service trade-offs](e04g5d_cost.png)

Block B D50: 5.05 s setup including inputs, 113.27 s integration,
16.02 s output, 9.88 s independent audit and checks, 1.69 s residual.
Inside integration: advection 21.31 + probe 8.19, implicit 28.95
(including matrix setup 1.63, of which LU 1.51, and linear solves 17.81),
solver records 19.77, cell diagnostics 10.92, stage monitors 10.98,
coupling remainder 13.16 s. Probes and reporting together cost 49.86 s.
No isolated input-only timer. Four systems per process; no refactor per step.

| Annual service | A calls | RK2 steps | CN solves | Completed intervals | Monitor records | MiB B |
|---|---:|---:|---:|---:|---:|---:|
| R / D25 |2928|17568|2928|2928|5856|236|
| D50 |2928|8784|2928|2928|5856|236|
| Q6 |2196|8784|2928|1464|5124|210|
| D24 |1464|8784|1464|1464|2928|202|

Q6 uses A6–B12–A12–B12–A6 hours with actual donor times, 3/6/3
transport substeps versus D50's 3/3 twice. All **784** shared saved
fields matched exactly including controls and window starts. This is not
equality of every ledger reduction or availability of noon output.
Block B D50/Q6 1.07 integration and wall, D50/D24 1.67 and 1.49.
These are reduced observation services. Q6 saved 2.5% wall in the nine-year
continuation but not over the mixed-condition decade. Keep as an option
when daily output suffices, not a separate scientific method.

| Arm | Measured ten years (s) | Years/hour | Estimated minutes 10 / 50 / 100 |
|---|---:|---:|---:|
| R |2013|17.88|34.8 / 173.7 / 347.3|
| D25 |1636|22.00|28.3 / 141.0 / 281.9|
| D50 |1362|26.43|23.4 / 116.9 / 233.7|
| Q6 |1372|26.24|22.9 / 113.9 / 227.6|
| D24 |943|38.19|15.5 / 77.1 / 154.2|

Measured = A + continuation. Estimates = one continuation setup plus N/9
times its remaining wall, including writing and audits; small factor setup
amortised within that rate. Not forecasts of forcing availability or
interactive latency. Initial budget ~2 h, 15–25 GB, ~3 GB peak with 117 GiB
free. The campaign took about 2½ h including repeats and references;
~13.4 GiB allocated including failed attempts and local checks, 104 GiB
free afterwards. No old products retired.

## Do errors accumulate?

At each exact next-month boundary use [E04g-1](e04g1_numerical_fidelity.md)
field moments with the original wet mask, cell area and area × H; pool
disjoint domains by weight and interval days. No interpolation. Both
domains together are not a global ocean. Absolute cell maximum is not
a quantile. Relative RMS divides by reference RMS, not individual
temperatures; 1e−14 K conditioning floor, not a gate.

| Candidate − R | Area RMS µK | Volume RMS µK | Area relative RMS | Area MAE µK | Bias µK | Peak mK |
|---|---:|---:|---:|---:|---:|---:|
| D25 B0 |1.02e−8|7.81e−9|4.33e−14|4.42e−9|−2.08e−10|7.76e−10|
| D50 B0 |2.513|1.802|1.063e−5|0.245|−0.0084|1.451|
| D50 B0 − own control |2.513|1.802|1.800e−5|0.245|−0.0084|1.451|
| D24 B0 |87.12|66.23|3.684e−4|12.15|−0.843|59.33|
| D24 B0 − own control |87.12|66.23|6.240e−4|12.10|−0.841|59.34|

D25→D50 reproduces the D50 difference to displayed precision; control
RMS versus R is only 5.86e−14 K. D50→D24 B0 RMS is 87.26 µK:
the material change is the daily splitting/thermal clock, not the
higher transport ceiling. D50 monthly hemisphere maxima of area p95
and p99 are 2.08 and 14.63 µK; minimum spatial correlation 0.9999999995,
spatial variance ratio 0.99999921–1.00000155. D24 p99 peaks at 681 µK.
These domain summaries miss the front.

![Monthly errors and heat; logarithmic magnitudes, symmetric log signed axes](e04g5d_growth.png)

D50 annual RMS in µK: **1.43, 1.99, 4.57, 2.91, 2.43, 2.13, 2.27,
2.55, 1.51, 1.87**. Zero-start year one understates mature error.
Years 1–5 versus 6–10: 2.87→2.10 (north 3.98→2.58, south 1.85→1.72).
February intervals average 3.35 versus August 1.86. D24 also falls,
101.66→69.61 µK. Episodic seasonal amplification and decay, no evidence
of steady accumulation or persistent broad warming; neither an asymptotic
bound nor proof of saturation. Both maxima occur on 1 March 2010:
35.625°N 74.375°W (D50), 36.625°N 73.875°W (D24).

![Cellwise peak over 120 endpoints, common logarithmic scale](e04g5d_space.png)

Equal-month regional area RMS (µK) for D50: Gulf Stream 48.72,
Kuroshio 5.01, Agulhas 6.70, southern limiting ten 87.41. North/south
rapid obduction 25.34/14.35, strongest current decile 10.98/5.49,
shallow (<50 m) 2.50/8.82, deep (≥150 m) 1.71/0.64, artificial boundary
6.14/5.16, wet edge 2.11/2.13, high latitude 0.53/0.07.
[Equal-cell check](../../experiments/e04g5d_gradients.py): unweighted RMS
2.15 µK D50 and 77.22 µK D24. Ranking valid R four-neighbour jumps
within each hemisphere/month, the steepest decile accounts for 84.8%
and 81.0% of area-weighted squared error respectively. This is a grid
contrast proxy, not a metric gradient. February 2010 northern peaks
have R jumps 0.172 and 0.269 K versus a 0.095 K decile cutoff.

## What would we conclude about circulation?

For each mask compute monthly area means, cell temporal population SD
and its area-weighted RMS change. Compare raw extrema, SD of the 12
calendar means, SD of ten February–January means and Pearson correlations
of paired lag segments after subtracting each series’ own calendar means.
First integer lag ≤1/e through 12 months only; no forced extrapolation.
Across 43 domain/region masks D50 B0 changed regional SD by at most
1.88 µK, annual-mean SD 4.49 µK, seasonal SD 1.59 µK and either extreme
by ≤30 µK. Largest RMS change in cell SD 55.8 µK (D24 1461 µK).
Maximum absolute lag 1–12 change 2.74e−5 B0 and 8.86e−5 for the contrast
(D24 0.000433 and 0.00304). No B0 crossing changed. Disregard Black Sea
contrast persistence: R SD 3.48e−14 K, D50 exactly zero, so a nominal
three-month crossing in R is meaningless. No other contrast crossing changed.

![Regional circulation contrasts and lag differences](e04g5d_statistics.png)

Gulf Stream control/B0/contrast regional SD 0.76077/0.43139/0.36663 K,
lag one 0.881/0.777/0.948, first crossings 8/4/10 months. Agulhas SD
0.17711/0.11139/0.09200 K, lag one 0.915/0.805/0.986; only B0 crosses
within a year (month 5). D50 preserves these interpretations: reduced
regional variability and shorter persistence in B0 versus control,
with a persistent difference. Contrast includes all paired changes,
not additive variance attribution to one process. The 120 months are
autocorrelated, with ten samples per calendar month and one forcing
realisation. No interdecadal spectral inference, climate equivalence,
observational skill claim or direct comparison to differently supported
validation errors. The evidence concerns numerical changes to this model.

## Where daily coupling fails

Against finite 6 h/.125 from the same **R** start, test every common
positive completed B0 date and mask separately: area RMS ≤5, area
midpoint-interpolated p99 ≤10, absolute maximum ≤50 mK. The first
three windows reuse authenticated [5c results](e04g5c_results.json)
from identical initial states (zero, July, November respectively).
Late F starts at R's preceding endpoint; candidates carry their own
histories. Also reset D50 alone to R in both late windows. These are
local convergence tests, not limits on monthly decade statistics.
Use all 5b masks including the active radius-five grid disk about
36.125°N 73.875°W, plus Agulhas and the ten southern limiting cells.

| Window | D50 worst RMS / p99 / max, mK | D24 worst p99, mK |
|---|---:|---:|
| Feb–Mar 2008 |0.215 / 1.049 / 2.754|3.581|
| Aug–Sep 2008 |0.309 / 1.767 / 2.655|5.307|
| Dec 2008–Jan 2009 |0.592 / 3.007 / 3.276|10.268|
| Aug–Sep 2017 |0.385 / 1.150 / 2.020|4.325|
| Dec 2017–Jan 2018 |0.942 / 5.532 / 6.907|12.142|

First three rows give original mask extrema; additional southern masks
also passed. D25, D50 and Q6 pass all five; R passes both new windows.
Reset D50 p99 1.150 and 5.532 mK: prior error is not driving the winter
signal. In late winter D50 p99 at Kuroshio/Agulhas/limiting ten was
0.208/0.387/2.596 mK. D24 failed four Gulf Stream dates each winter,
plus 18 southern limiting dates in the second winter (10.135 mK peak).
That is 22 overlapping region–date failures on 18 late dates. Q6 samples
only 62 versus 124 half-day dates in that window.

**Retrospective stress check**, not used to select clocks: starting F
from R after January 2010, examine just the 1 March endpoint identified
above. Worst RMS/p99/max (mK) R 1.768/8.960/9.896,
D50 1.750/9.023/10.551, D24 **9.885/56.593/69.229**. Seven
overlapping masks fail; strongest cell 36.625°N 73.875°W. D50's margin
is narrower here. This confirms the [5c mechanism](e04g5c_splitting.md)
is consequential in a mature front: changing thermal placement across
heterogeneous exchange matters even at identical RK work. Do not infer
every unsampled half day passed.

## Conservation and decision

Actual face ceilings reached 0.24117 or 0.48233, not the nominal targets.
D50 continuation maxima: algebraic relative residual 1.15e−15,
physical 1.74e−10 W m⁻² or less, stage/advection relative errors
6.04e−15/3.59e−15 or less, monthly relative budget 4.29e−15,
cell closure 2.25e−15 K, independent source and boundary errors
below 1e−15. No rejected solve or physical breach. Independent checks
use actual source and donor clocks, not cancellation of signed totals.

R decade B0 heat changes +6.0304e20 J north and −2.2384e21 J south.
D50 minus R −5.30e14 and −4.16e14 J; peak absolute monthly
hemisphere heat difference 3.72e15 J (D24 2.27e17 J).
D50 net horizontal diffusion within 386 J of zero per hemisphere.
Signed import differences within 1.5e9 J, export differences +1.26e16
and −3.06e16 J. D50 minus R up/down transport-stage exchange
−1.41/−1.13e16 J north and −2.42/−1.44e16 J south.
Split quadrature mismatch changes −4.28e15 and −5.03e16 J
(D24 −4.02e17 and −3.85e18 J). The split exchange difference is not
unexplained heat loss. Full component sums in `decade_J`.

Reused the [5b projections](../../experiments/e04g5b_modes.py) at
monthly endpoints. Maximum of three southern stiff B0 modes by half
decade: 61.38→54.06 µK D50 versus 61.38→54.07 R and 64.44→56.30
D24. Northern D50 below 3e−11 K. Continuation thermal-stage monitor
peak 16.45 µK D50, 18.38 µK D24. Weak natural excitation, not proof
of damping for sharp painted anomalies.

[Frontier](../../src/ssta_model/analysis/pareto.py) minimises annual
wall, measured decade wall, peak memory, continuation output and audit
time, pooled area RMS, worst regional cell-SD RMS change and worst
predeclared fine p99 within each output class. R has zero self-error;
its fine p99 covers only the two new windows. All three half-day arms
are nondominated on those objectives, Q6 is the eligible daily arm,
D24 fails despite being fastest. Choose D50 for its useful measured
savings, small bounded observed differences and preserved inferences,
not a universal ordering. Retain D24 only for lightweight exploration.

**Next: E04g-6**. Qualify explicit scientific and interactive services,
especially reporting costs, real responsiveness and sharp inputs. Keep
the [roadmap](../../PROJECT_STATE.md#roadmap) D/C admission, override,
recorded selection, no silent switches, CG64, Direct LU64 and experimental
three/two-correction policies. Leave compression, chunking and archival
precision to E05; preserve full-precision restart and reference data.

## Reproduction

Use an unoptimised interpreter (no Python -O) with the editable scientific
environment, source at the stated parent plus these experiments, authenticated
local scientific data, [4d historical tree and caches](e04g4d_full_precision.md),
[5a masks](e04g5a_timestep.md), 5b controls, weights and signed inputs,
and retained 5c summaries. Use a fresh checkout/evidence destination;
never overwrite the original. Copy the frozen plan and declaration to
the new ignored runs/e04g5d directory for reduction. The local seal binds
trial identities, raw measurements, comparison files, plots and prior
hashes. Start at repository root:

```sh
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 MKL_NUM_THREADS=1
export VECLIB_MAXIMUM_THREADS=1 NUMEXPR_NUM_THREADS=1 MPLBACKEND=Agg
set -e
for t in sH yH; do python -B -I experiments/e04g5d_history.py "$t"; done
for t in wD50 aR aD25 aD50 aQ6 aD24 bD24 bQ6 bD50 bD25 bR; do
  python -B experiments/e04g5d.py "$t"
done
python -B -I experiments/e04g5d_history.py zH
for t in lR lD50 lD25 lD24 lQ6 rD50 uF uD50 vF vD50; do
  python -B experiments/e04g5d.py "$t"
done
for step in compare peak gradients results figures; do
  python -B "experiments/e04g5d_${step}.py"
done
python -m pytest -ra
```

Machine keys: a/b annual, l years 2–10, u/v late summer/winter
(northern calendar), reset common start, H reconstructed E04f, F fine.
Times seconds, RSS and storage bytes, field statistics K, variances K²,
heat J. Error keys reference–candidate denote candidate minus reference.
Older gate prefixes a/s/n are Feb–Mar, Aug–Sep, Dec–Jan. Local monthly
and regional files retain all supports; tracked summaries select key sites.
