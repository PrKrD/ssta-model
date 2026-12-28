# A08 · Can sampling hide the mean transport signal?

28 December 2026 · offline F06 / H4 · **Outcome B**

The measured discrepancy persists. Averaging over the same ocean locations
changes the sign of a very small projection, but does not restore agreement.
Even the 8° paired correlation is only 0.030. Neither this result nor a
manufactured sign reversal identifies the error in the prescribed circulation.
No velocity correction, change to the historical configuration or new run
follows. V04-R remains planned after the audit programme and before deferred V05.

## Evidence and scope

Clean main and live origin/main were A07
`c6ca7642632fff938d84eadc543b1a7039428506`. The [declaration](../runs/a08/declaration.json)
(SHA-256 `812b581b59eaa1bfe9a9b98793872b2ee6ede3b52cf272fd1e17f102af564a4b`)
froze [choices](../configs/a08.toml), free space (205.4 GB) and 11,721
verified inputs before new responses. It carries the A07 receipt
`5ae27b3754651b75f9c4e8ff271c79b3d863db498af5ea74e3f3355a4ba11979`,
its publication, exact live changes, archived evidence and document identities.
No A07 synthetic value is used. Original audit SHA-256
`4d107860b125379d95809caaa34f25387af9c2859f026ed4f88c15900ad3ccde`,
F06, H4 and Appendix 3 motivate the comparisons, not a velocity fit.

* The updated fixed-layer notes (eqs 1–6), S01, V01/E/F/G, V02-R and
  V03-C/D/E establish the depth average, numerical reference, divergence
  closure and interface limitations. Convergence, signed heat closure and
  disabling explicit diffusion do not establish adequate transport.
* [G](v04g_observed_heat_budget.md) compared approximate budgets and one
  longer interval; [G2](v04g2_transport_representativeness.md) omitted
  processes algebraically and diagnosed smooth saved trajectories. Neither
  isolated spatial selection from aggregation or constrained aliasing on
  rough anomalies. A01/A01b case and cache protections remain unchanged.
  G was published at 5808f42; G2 used that base. Their receipt-bound
  integrity maps authenticate local products and executed source archives.
  A02–A02c distinguish historical core-only reconstruction from the later
  wet-face correction. A08 uses the **historical** G2 recovery source for
  snapshot replay, not current production faces or corrected trajectories.
* V04-A/B and O show that donor conditions matter, not an independently
  known exchange rate. H/H2 test mean anchors and shear; I/I2 demonstrate
  sizeable, operator-sensitive anomalous geostrophic terms, not an identified
  missing residual. K/L initialization and long-window results, M/N depth
  sensitivity and Q2b/Q3 matched heat ledgers do not independently validate
  true fixed-layer transport. A03 supplies connected partitions; A04a–c
  distinguish numerical work from resolved power. A05–c concern atmospheric
  skill, A06 mapped-target uncertainty, A07 conditional exchange. None is
  a correction applied here.
* No external acquisition, retired checkout, integration or data change.
  M02 retired F0 states/increments; sealed G2 summaries remain (F0 snapshot
  advection error 0.0008313 K/day, lifted residual 0.00087846). A new F0
  scale matrix would need those original states and increments, not an
  inferred substitute. Archived L trajectories are unnecessary.

## Historical equation and reproduction (questions 1–2)

The anomaly Θ is O01-T mapped potential temperature in K, integrated through
geographically varying, temporally fixed late-winter H with native overlap
volumes and local 2004–18 calendar climatology. Not SST. Let W be the original
footprint-by-model overlap-volume matrix, M its row normalization, P the
row-normalized transpose of W. Lift with P only on fully covered cells,
evaluate each state rate on the historical 0.5° grid, then map by M with
complete dependencies. Do not normalize over missing neighbours. Effective
H = W1 / wet area. Of 22,052 common footprints 18,513 survive all G masks
(86.49% area). The constant-preserving lift conserves represented volume,
not unknown native structure. Round trip RMS 0.048092 K on 20,442 valid
footprints; dominant-overlap versus primary snapshot A RMS 0.008253 K/day.

180 decoded calendar midpoints January 2004–December 2018 give 179 adjacent
gaps d = 29.5–31 days, total 5,448 days. Positive means warming. In K/day,

    Y = (Θ[i+1] − Θ[i])/d
    C = raw turbulent + raw anomalous Ekman + explicit damping + diffusion
    R = Y − C − A − E
    Y_A = Y − C − E = R + A ; Y_AE = Y − C = R + A + E

Raw monthly rates use the two half-month lengths as weights; original
source anomaly references are unchanged. Ekman anomaly heating is the
negative anomalous Ekman transport dotted into the fixed background
temperature gradient, converted to a layer rate. Mean Ekman transport is
already in the CNES surface-through-H plus mean Ekman circulation. No
second anomalous advection term. State rates use endpoint trapezoids:
damping −86400 γΘ/(ρ cp H) **before** mapping, γ=16.072239642825945
W m⁻² K⁻¹, ρ=1025 kg/m³, cp=3990 J kg⁻¹ K⁻¹; historical varying-H
harmonic-face diffusion κ=1000 m²/s; MUSCL advection A and paired E.
B includes neither radiation nor the D incoming anomaly source. Raw
turbulent exchange may contain SST feedback; retaining explicit damping
reproduces B, not an assertion of independence.

With outward signed face transport F (including opens), D=ΣF, V=area H,
up=max(D,0), down=max(−D,0), downward-positive Su=−D/area.
In K m³/s the paired identity is

    V(A+E)/86400 = −Σ F Θface + up Θbase − down Θcell
                 = −Σ F (Θface−Θcell) + up (Θbase−Θcell).

Thus A already contains the divergence correction. Subduction exports
local water; obduction admits the prescribed zero anomaly in B. Unknown
artificial inflow and affected stencils are masked, not set to zero.
Outflow is included once. The pair vanishes for a common constant and is
invariant when all tracers, donors and boundaries shift together. The
zero-base limiting anomaly equation alone is not invariant to moving only
the layer. The [replay](../runs/a08/snapshot.log) matches all 180 snapshots
(max paired discrepancy 9.53e−16), timestamps, masks, areas, volumes, H,
G component RMS and signed covariance matrices, G2 omissions and all 12
groups' within-block RMS. Nothing was integrated forward.

For each footprint subtract its own duration mean; average the resulting
time covariances by physical overlap area. This is a common slope with
location intercepts, **not** an average of local slopes. For T=A or A+E,
b=Cov(R+T,T)/Var(T)=1+Cov(R,T)/Var(T). Correlation uses the same pooled
within-location moments. Amplitude is SD(required)/SD(evaluated). Global
single-intercept and through-origin paired alternatives are −0.03076435
and −0.03076409. Signed means, uncentred RMS and centred variance are
separate. Variance ≤1e−16 (K/day)² is not used as a projection denominator.

| Support | N | b A | b A+E | Appendix bound recomputed | paired r |
|---|---:|---:|---:|---:|---:|
| Combined |18513|−.028325|−.030765|−.049177 to −.030765|−.0483|
| H <50 m |184|−.274743|−.312018|−.333858 to −.312017|−.1232|
| 50 ≤ H <150 m |12423|−.039378|−.040419|−.058665 to −.040419|−.0621|
| H ≥150 m |5906|−.004163|−.009314|−.028053 to −.009314|−.0157|

[Full precision](../runs/a08/appendix.csv). The audit used zero to RMS²
for Var(E); the measured variance nearly reaches its upper limit. In
(K/day)² Var(A)=.000551117735, Var(E)=.000010003777, Cov(A,E)=+.000004469942,
so Var(A+E)=.000570061396. Cov(R,A)=−.000566728394 and
Cov(R,E)=−.000020871036. RMS Y .014218, raw combined .004434, damping
.001353, diffusion .004265, A .023477 and E .003163. RMS R .02893270,
R+A .0159598, R+A+E .0152288. Omission changes the definition, not the ocean.

## Spatial averaging versus selection (3–4)

[A03](a03_spatial_temporal_variability.md) labels use 0° and 1° shifts
and actual wet native edge connectivity. Require exactly n² connected
one-degree children, all eligible throughout and individually ≥99.99%
wet by original spherical area (radius 6,371,229 m). No joining fragments.
Aggregate each rate before centering. Each matched row recomputes the fine
statistic over those exact children. Whole-region means are area summaries,
not connected stencils. Volume sensitivity changes both weights together.

| Width, origin 0 | boxes | G area % | volume 10¹⁶ m³ | matched fine b AE | box b AE | b A | r AE | centred RMS K/day |
|---|---:|---:|---:|---:|---:|---:|---:|---:|
|1°|18513|100|2.298|−.0308|−.0308|−.0283|−.0483|.02892|
|2°|4303|93.06|2.171|−.0289|−.0213|−.0137|−.0295|.02231|
|4°|994|86.65|2.017|−.0273|.0099|.0335|.0097|.01280|
|8°|178|63.50|1.496|−.0221|.0544|.1197|.0301|.00693|

At 8°, +.00868 comes from selection and +.07646 from averaging.
Required variance falls from .00020066 to .00003768, evaluated from
.00041051 to .00001156: strong cancellation, not recovery. Amplitude
ratio rises to 1.81. On the strict 8° children the 1/2/4/8° sequence is
−.0221/−.0130/.0147/.0544. Shifted 8° retains 169 boxes (60.75%);
−.0248/−.0139/.0106/.0508 on its own nested support. Both origins share
10,115 fine children (b=−.02227); shifted edges cannot tile their
intersection with the same complete 8° boxes. Volume 8° slopes .0732/.0663.
Whole-domain mean b=−.704, r=−.140; cancellation makes the regional
denominator small. No box width is interpreted as a wavelength.

## Clock and phase (5–6)

For n gaps compute the endpoint increment over Σd; independently sum
each of six rate integrals Σd X and divide by Σd. This reproduces the
duration average of R to 1e−13 K/day. One gap is forward at its interval
centre, two a centred secant about the intervening map (not necessarily
symmetric in days). Rolling windows retain 179/178/177/174 samples; matched
single-gap weights count each constituent occurrence, not an unrelated
calendar. Disjoint windows start at the first midpoint.

| Gaps | b AE | r AE | centred RMS K/day | 8° b AE |
|---|---:|---:|---:|---:|
|1|−.0308|−.0483|.02892|.0544|
|2|−.0364|−.0794|.02415|.0358|
|3|−.0419|−.1051|.02104|.0162|
|6|−.0479|−.1401|.01598|−.0157|

Disjoint windows (29 nonoverlapping six-gap samples) give −.0505.
Smoothing shrinks errors but strengthens negative correlation. For offsets
−2/−1/0/+1/+2 (positive means evaluated **later**), identical 175 central
targets give paired b=−.0045/+.0246/−.0308/−.0793/−.0287 and
r=−.007/+.039/−.048/−.125/−.045. The −1 asymmetry also occurs at 8°
(r=.057), not strong evidence of a common time correction. Five disjoint
35-gap demeaned rectangular segments from the start (four trailing gaps
unused), equal month index, 12/year: one-sided conj(required) × evaluated
power per bin, spatial and segment averaging **before** squared coherence.
Quadrature is imaginary, phase in radians; positive angle leads for a
sinusoid. Native paired coherence .004–.031; phases from near opposition
toward quadrature are weakly constrained. Not a fitted delay. Calendar
spacing is approximate only here. A06 does not establish a uniform Argo
time kernel; no fabricated submonthly samples.

## Displacement and geography (7, 10)

Use supported 0.25° total transport divided by each native H, not a new
current product. For box n, average hypot(u/(n Δx),v/(n Δy)) by overlap
volume then multiply by mean actual gap in seconds. Δy=πR/180, Δx=Δy cos
(footprint latitude), R=6371 km. Frozen classes; actual min/max clock
crossings, mean distance, area and volume speeds, speed-weighted speed
and net vector norm in [inventory](../runs/a08/observed_boxes.csv).
Opposing velocities cannot cancel the primary norm. A04b absolute-transport
weighted face medians .0553/.0868 m/s north/south are distinct from these.
[Additional check](../runs/a08/support.csv) uses four supported face
magnitudes |F|/(supported wet length × local H), averaging opposite
magnitudes per axis before the norm and mapping, requiring all contributors.
Partial apertures and child cancellation preclude calling this parcel speed.

| χ class | 1° b / r | 2° b / r | 4° b / r | 8° b / r |
|---|---|---|---|---|
| <.25 |−1.780/−.125|−.946/−.112|−.511/−.085|−.115/−.028|
| .25–.5 |−.889/−.122|−.404/−.099|−.070/−.028|.065/.044|
| .5–1 |−.427/−.114|−.173/−.081|−.008/−.007|.087/.081|
| ≥1 |−.029/−.051|−.016/−.028|.021/.031|none|

Small χ is not preferential recovery. At 1° the 599 slow-crossing
footprints have a small denominator; face sensitivity gives −1.763,
r=−.126. At 4° matched gains for small/large χ are −.080/+.038 and
correlation gains .023/.070, below the .2/.1 preference contrast;
shifted gains −.044/+.038. At 8° only 13 boxes reach .5 and none
reach one. Classes change geography with scale; this is not a wave census.

Native b AE: north/south −.047/−.019, Q3 complete Q90 −.057,
Gulf Stream/Extension/Kuroshio/Agulhas −.024/−.038/−.057/−.022,
interior −.030, boundary −.020 (55), rapid obduction (<30 days)
−.023 (53), slower −.032, speed ≥.2 m/s −.018, <.05 −.344, upper
area quartile of background layer gradient −.026. Groups overlap.
At 4° only 6/4/3 complete Gulf Stream/Extension/Q90 boxes; no complete
rapid boxes at 2°. Deep 8° gives .117 (24 boxes, r=.081). Never infer
homogeneous regional evidence from mixed boxes. Fewer than ten boxes or
24 intervals is descriptive only.

## Manufactured translation and reconstruction (8–9)

At midpoint phase p, ω=kU, z=ωΔt/2, endpoint phases p+z,p−z.
Differencing cosines gives D=ω sin(p) sinc(z) with sinc(z)=sin(z)/z;
trapezoiding the exact derivative ω sin(p) gives ω sin(p) cos(z).
Their projection is tan(z)/z, tending to 1+z²/3. In each positive
integer-to-half-integer crossing interval the sign agrees; the next half
reverses. Magnitude above/below one means apparent amplification/attenuation.
Half-integers kill the trapezoid, nonzero integers kill the increment.
Zero speed gives no signal. A common width h multiplies both by
sinc(ωh/2); its zeros erase both. Unequal widths leave a cosine component,
so no common cancellation. In [waves](../runs/a08/waves_verified.csv)
first/last, midpoint and exact columns project the sampled increment on
each comparator; exact means **unfiltered** analytic interval derivative.
Calendar rows group identical ordered widths with their actual counts.

128 phases, direct endpoint subtraction vs analytic integration and
independent dot products, 1e−9 relative / 1e−11 absolute ratio tolerances,
relative amplitude floor 1e−12. At .1 m/s, 30 days, 259.2 km, wavelength
345.6 km: **−.42441318**, versus +1 with exact integration. At 28→31
days averaging widths the projection is −.44192. Just below/above half a
crossing (.49999/.50001) it exceeds +20,000/falls below −20,000;
singularities are flagged, not clipped. This proves possibility only.

At equatorial 0.5° spacing, exact face differences recover the analytic
cell-average derivative. Compare inner cells away from the periodic seam,
map adjacent pairs to 1°, and separately replicate that average back
before the same MUSCL snapshot. At 345.6 km, relative RMS gradient errors
are .162 centred, .162 MUSCL, .901 lifted; footprint amplitude gain .838.
At 200 km lifted gain is negative. This is an idealized uniform-volume
roughness test, not production attenuation or a geographic error estimate.

G2 retained 60 February 2008–January 2013 calendar intervals, including
the verified initial state for differencing only. Check actual native
increments including numerical residual, map true changes and rates,
retain actual sources, replace state rates by trapezoids on known native
and lifted states. B0/D0 advection error against applied rates .000342/
.000696 K/day becomes .000614/.001116 after lifting; same-time spatial
errors .000578/.001001. Artificial residual .000358/.000728 becomes
.000619/.001129. Paired required slopes 1.021/1.013 become .890/.947
(r=.868/.866), then 1.011/1.023 at 8°. Direct applied-pair versus
lifted-pair slopes .899/.959 differ because other state errors are held
out. Smooth recovery cannot bound rough-field error. The clocks differ
from G; do not subtract these controls from G.

## Attribution and decision (11–14)

If required = true transport + U, bilinearity gives Cov(required,T)
= Cov(true,T)+Cov(U,T). **Only if true=T**, Cov(U,T)=(b−1)Var(T),
so Cauchy–Schwarz requires SD(U) ≥ |b−1| SD(T), also a lower bound
on RMS. Combined A/AE require −.00056673/−.00058760 (K/day)² and at
least .02414/.02461 K/day; paired 8° .00321. Not measured missing physics.
[Controls](../runs/a08/identification_verified.csv): cancelling 98% of
correct transport gives .02; tripling evaluated amplitude leaves r=1
but b=⅓; equal independent noise power halves b; shared quadrature errors
give 1.5 or −.5. Phase orthogonality here does not imply real independence.

Anomalous geostrophic motion, mean shear, eddies, depth-varying gradients,
vertical covariance and donor anomalies can project on mean transport.
Surface forcing error, diffusion closure and common mapping errors can do
likewise. None is isolated. The three 59-gap blocks (2004–08/09–13/14–18)
give −.0334/−.0253/−.0317; 8° −.0104/+.0948/+.0710. Modern 2008+
−.0301, leave-one-block-out −.0331 to −.0289, left-month seasons −.0378
to −.0235. No crossing gaps spliced. Spatial dependence, shared observations
and overlapping intervals rule out treating these as independent trials.
Ranges describe sample sensitivity, not mapping or structural uncertainty.

The [36 checks](../runs/a08/criteria.csv) require ≥.2 movement toward
one and b≥.2, Δr≥.1, ≥10% centred discrepancy reduction, ≥25% G area,
both applicable origins and at least two blocks. These demand a meaningful
fraction of the missing unit slope beyond audit rounding, with the O
10% yardstick and independent amplitude/alignment checks. **None passed
even individually.** G/G2 remain evidence of a diagnostic mismatch,
not physical invalidity, a multiplier, or quantified recovery of the
model–Argo deficit. Before V05 retain conditional interpretation and
pairing. Recommend only A09: F07 incoming-water evidence, not started.

## Reproduction and retained evidence

[Budget](../runs/a08/figures/budget.pdf) · [sampling](../runs/a08/figures/sampling.pdf)
· [decision](../runs/a08/figures/decision.pdf). [Observed matrix](../runs/a08/observed_metrics.csv),
[spectra](../runs/a08/observed_spectra.csv), [model controls](../runs/a08/controls_metrics.csv),
[applied comparisons](../runs/a08/controls_applied.csv), [receipt](../runs/a08/completion.json).
Child indices are zero-based O02 common-grid positions. Rates K/day,
variances/covariances squared; area m², volume m³. Missing region rows
mean no eligible boxes. Only base-lag rows carry simultaneous cross terms.

Use a separate exact A07 base with A08 source/config/tests overlaid,
original retained evidence and a fresh output destination; never overwrite
the frozen run. Single-thread BLAS/OMP/Accelerate, bytecode disabled,
Agg. The historical import below selects only archived package source.

```sh
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 MPLBACKEND=Agg PYTHONDONTWRITEBYTECODE=1
py=.venv/bin/python
# Original freeze only: $py experiments/a08.py
# Replay: place the original declaration in the fresh runs/a08 directory.
PYTHONPATH=experiments $py -c 'import a08; a08.a03.verify(a08.read(a08.D / "declaration.json")["inputs"])'
legacy=$PWD/runs/scientific_analysis/v04g2_transport_representativeness/execution_sources/perfect_model_recovery_1/src
for mode in observed B0 D0; do PYTHONPATH=$legacy $py experiments/replay_a08.py "$mode"; done
for mode in bench observed controls; do $py experiments/analyse_a08.py "$mode"; done
$py experiments/waves_a08.py
$py experiments/verify_a08.py
$py experiments/plot_a08.py
```

For replay use the original declaration, verified by digest, rather than
regenerating machine-specific free-space metadata; freeze is the original
creation command. [Tests](../runs/a08/regression.log): 223 passed including
history gates; [style](../runs/a08/finalstyle.log) clean. Benchmark 11.63 s,
1.68 GB RSS; observed matrix 109.83 s, 1.98 GB; highest measured RSS
2.53 GB. About 144 MiB retained, above 100 MB estimate due to two mapped
control bundles, below 1 GB. Three four-panel plates inspected. Initial
G2 perfect_model archive lacked the load_states import; use the sealed
recovery_1 source. No failed B0 output used. First synthetic limit loop
included a zero-duration argument; retain original warning and tables
but use only *_verified.csv (zero speed at positive duration, finite
long-wave limit and explicit near-pole rows). No change to historical results.
