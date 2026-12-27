# A04a — Numerical attenuation on controlled wet grids

**28 December 2026 · analytical and synthetic only · F08 and F20**

The external ring experiment reproduces. At 0.1 m/s for 30 days, a 320 km
wave on 40 km cells retains **43.0%** of its spatial variance with no
physical diffusion. Halving the time step twice raises this to **43.03%**;
halving the grid spacing instead raises it to **89.6%**. This loss persists
when judged on identical footprints, including in an example with physical
diffusion. Signed heat conservation is compatible with that loss.

The result establishes a vulnerability, **not the share of the historical
variance gap caused by numerics**. A single translated field's spatial
variance is not A03's temporal variance of departures in a forced ocean.

## Scope and precommitment

Accepted base `d6b21ec084064e405d13c53dc12b524768e87030`. N01–N04 tested
time policies; V01 established the applied transport support. V02 and
[V02-R](v02r_fixed_layer_baseline.md) distinguish rejected and accepted
time policies. The V04-L temporal checks do not establish spatial
convergence. [V03-D](v03d_zero_diffusion.md) removed explicit diffusion,
not dissipation by the limiter. A02 located disconnected slopes, A02b
corrected eligibility, and A02c bounded that change for the tested B0
history. Here every synthetic slope neighbour is wet: the failure mode
is different. No corrected states are substituted into historical evidence.

[Plan](../configs/a04a.toml) frozen before the matrix in
[declaration](../runs/a04a/declaration.json), SHA-256
`7bf10a3df1971c7fbdb40f994b88bb4cd89bbf82049c23a579a6f36267b6313c`.
4,918 inputs including verified A03 chain, independent audit, numerical
sources, configuration and documentary identities. C build in a fresh
directory: Apple clang 14.0.3 arm64, -O2 -fno-fast-math -ffp-contract=off
-dynamiclib -fPIC, [source/build/binary identities](../runs/a04a/build.json).
No production changes, physical retuning, cache migration, historical
trajectory, external disk, archive, downloads or new dependency.

* Exact references and algebra below are mathematical statements. Engineering
  gates: six-decimal audit ±5.1×10⁻⁷ (half last digit plus roundoff margin),
  backend/repeat 10⁻¹¹ K, uniform 10⁻¹² K, normalized signed volume drift
  10⁻¹⁰ K each split stage and total, audit relative budget 10⁻¹⁰,
  analytical, Parseval and scaled work closures 10⁻¹⁰. Production CFL,
  envelope, CG and physical residual guards remain enabled.
* Descriptive H3: (fine − coarse)/|fine|, report signed absolute change too;
  flag magnitude **>10%** in common contrast power only when genuine time
  refinement changes it **<1% on both grids**. Not significance. Floor
  10⁻¹² for power and denominators; withhold phase for unresolved signals
  (amplitude threshold 10⁻⁸, power threshold 10⁻¹²) and Nyquist. No
  extrapolation through a kernel zero. The [final changes](../runs/a04a/final/changes.csv)
  supersede the first tabulation: mask extinguished analytical and numerical
  signals, retain absolute deltas, and include further time checks. No change
  in cases selected for the primary screen or tolerances.

## Operators and independent references

East x, south y, metres, seconds, Kelvin; uniform fixed unit depth and
unit cross-section for rings. No surface, damping, exchange, imposed
divergence or open flux in periodic tests. Use
[packed wet-pairs-v2](../src/ssta_model/physics/masked_advection.py)
and [C kernel](../src/ssta_model/physics/muscl_kernel.c). MC sets opposing
differences to zero, otherwise takes the signed minimum of twice either
magnitude and the centred magnitude. A trace uses donor ± half a slope;
eligibility requires core neighbours and both connected interfaces.
The production latitude edge is not periodic. To close the synthetic
torus, sum two packed cyclic directional rates (transpose for y) **inside**
each shared [RK stage](../src/ssta_model/physics/advection.py), not two
successive directional time steps. Tests compare against the middle of
a triply tiled packed sheet and native periodic face reconstruction.
This is a geometry adapter, not production latitude wrapping or polar tests.

[ABA schedule](../src/ssta_model/core/higher_order_coupling.py): A half,
B full, A half; outer 12 h, then 6 and 3 h, selected 1.5 h. For each
A call H, n = max(1, ceil(H × 2(|u|/dx + |v|/dy)/0.25)), dt = H/n.
Production SSP-RK2 uses two Euler stages and averages the original and
second state. With constant coefficients the stored call count, step
count, dt and absolute-face CFL specify the full time history. B uses
[production CN](../src/ssta_model/core/diffusion.py), CG relative tolerance
10⁻¹⁴, ρ = 1025, cp = 3990, zero forcing and relaxation, κ = 1000 m²/s
or B omitted for κ = 0. BAB is a diagnostic only, changing call durations
as well as order. Clocks overlap; neither operator doubles elapsed time.

A Fourier component with wavevector k at centre x has cell mean

    Re{ A exp[i(k·x + φ − k·u t)] exp(−κ|k|²t) Π sinc(k_j Δj/2) },

where sinc(z) = sin(z)/z. Check factors by independent 32-point Gauss
quadrature and exact coarse means by summing child cells. Pure translation
conserves resolved amplitude and variance, pure diffusion has no phase
advance. Spatial power ratio is exp(−2κ|k|²t). Use population variances,
average ring ratios over nondegenerate phases. DFT normalized by sample
count; conjugate pair power 2|z|² (Nyquist once), Parseval checked.
Fundamental retention divides by initial variance for waves; the residual
is redistributed power, not extra heat. Phase is wrapped numerical minus
exact; phase near extinction is of little practical value. Gradient is
RMS of forward face differences per metre. RMS and maximum errors compare
to the translated and, where applicable, diffused cell means on each grid.

## External gate: Appendix 1, Test 1

Eight independent cyclic rows, 256 points, cos(2πiΔx/λ + jπ/8), j = 0…7.
East 0.1 m/s, 30 days (259.2 km), no B. **Point sampling only here**.
[Ledger](../runs/a04a/atlas/audit.csv), phase-mean variance retained:

|λ km|40 km / 6 h|40 km / 3 h|20 km / 6 h|10 km / 6 h|
|---:|---:|---:|---:|---:|
|160|.000205|.000209|.178297|.793527|
|320|.429776|.430161|.896733|.987294|
|640|.949751|.949774|.993951|.999290|
|1280|.997097|.997097|.999657|.999959|

All 24 configurations (including 20/10 km at 3 h) × three paths:
NumPy v2, C v2 and NumPy core-only-v1. Maximum final field difference
zero, maximum per-call relative heat residual 1.02×10⁻¹⁵. In table order,
actual RK hours 6/3/6/3, counts 120/240/120/240, CFL .108/.054/.216/.216.
At 10 km requesting 3 h instead of 6 h **does not refine** the RK step.
No discrepancy requiring a solver correction.

## Finite-volume response: space, time, speed

Subsequent waves use a common 2,560 km domain, eight phases as above
but centres (i+½)Δx and exact area means. Translation, 30 days east
0.1 m/s, production outer interval. Changes from the gate reflect the
phase alignment and domain convention; sinc alone cancels in a linear
amplitude ratio. Fewer than two cells omitted; † Nyquist stress only
(the sampled cosine can vanish or change variance as it translates).

|λ km|80 km grid|40 km|20 km|10 km|
|---:|---:|---:|---:|---:|
|80|—|5.85e−12†|3.39e−8|.030923|
|160|2.37e−6†|.000205|.178297|.793297|
|320|.014478|.429776|.896404|.987262|
|640|.664970|.949501|.993940|.999289|
|1280|.975362|.997078|.999657|.999959|
|2560|.998579|.999832|.999980|.999998|

Four-cell waves suffer severe loss. At eight cells retention varies from
.031 to .665; at sixteen, .793 to .975. Both resolution **and distance
in wavelengths** matter. At 40 km / 320 km, total .429776 includes
.427336 fundamental and .002440 other modes. Phase −.01074 rad, gradient
ratio .6645, RMS .2411 K, max .3909 K. The 160 km remnant has +1.624 rad
phase error. Initial MC slope differs from centred by >10⁻¹² K at 50%,
25%, 25%, 12.5% of cells for 160/320/640/1280 km. This is initial
activation, not a time-averaged or historical limiter census.

For pure A, κ_equiv = −ln(R_total)/(2|k|²t) gives 1062, 423, 104 and
23 m²/s respectively. These are elapsed-time, field and mode dependent;
they are not corrections to subtract from κ. At 320 km, 40 km spacing:

|Speed m/s|1 day|7 days|30 days|90 days|
|---:|---:|---:|---:|---:|
|0|1|1|1|1|
|.01|.9974|.9830|.9298|.7916|
|.05|.9876|.9179|.6650|.2781|
|.10|.9761|.8365|.4298|.0751|
|.25|.9413|.6179|.1159|.00147|
|.50|.8821|.3704|.01297|~.000002|

Westward reversal agrees within 1.2×10⁻¹⁶ in phase-mean retention for
resolved 40 km-grid waves. Equal translation in grid units at eight
cells/wave (40 km grid at .05 versus 80 km at .10) gives .66497 in
both. Faster and longer trials are exposure sensitivities, not separately
time-converged estimates.

At 40/320 km, outer 12/6/3 h gives .429776/.430161/.430258; last change
+.0000974 (+.0226%). At 40/160 km the last change is +8.75×10⁻⁷
(+.417%). Spatial loss dominates here. For 80 km waves, 6→3 h pure-A
changes of 3.64% and 1.45% at 20/10 km required 3→1.5 h checks
(.816% and .375%). At 10 km the combined 320 km RMS error still changed
−.0000709 K (−1.86%) at 3 h, then −.455% at 1.5 h. No inference for
extinguished 80 km physical signals or identical substeps. At fixed
3 h outer (5400 s actual), pure A 1280 km RMS errors .007376/.002190/
.000646 K at 40/20/10 km imply pairwise log₂ orders 1.75/1.76.
CFL doubles with each spatial halving. These are not universal orders.

## Diffusion and splitting

For constant volume V the [symmetric geometry](../src/ssta_model/physics/horizontal_diffusion.py)
uses Cartesian face conductances G_j = κV/Δj² here. Opposite paired
differences give positive symbol r_h = Σ 4κ sin²(k_j Δj/2)/Δj² after
division by V. CN midpoint balance gives gain g = (1−r_h H/2)/(1+r_h H/2).
Compare exp(−2r_h t) with g^(2t/H) separately from the continuum.
Maximum pure-B field discrepancy from repeated discrete gain was
5.59×10⁻¹⁴ K in the main matrix; 2D eigenmode also tested. This bounds
solver/rounding effects, not truncation error.

|λ km, 40 km grid|Continuum|Spatial symbol|CN only|ABA, .1 m/s|ABA − A×B|
|---:|---:|---:|---:|---:|---:|
|160|.000337|.001534|.001531|.00000031|≈0|
|320|.135526|.149876|.149870|.068596|+.004185|
|640|.606744|.610632|.610632|.581730|+.001935|
|1280|.882574|.882928|.882928|.880477|+.000129|
|2560|.969255|.969279|.969279|.969121|+.000005|

Spatial discretisation underdamps short waves; positive CN gains here
slightly overdamp relative to the spatial exponential. For 320 km the
split result is .066930 below physical retention but **above** the isolated
product. BAB gives .068324. Continuous constant operators commute, but
limiting acts on a changing shape; neither ordering difference nor excess
is a pure splitting-error estimate. A 5 km Nyquist stress case with 12 h
B has g = −.55117, variance .30379 versus continuum 1.54×10⁻¹⁵ after
one step. The mode flips each step: bounded magnitude does not imply
monotone damping, positivity preservation or accuracy. No such reversal
in the main 1D grid suite. Not a polar stability assessment.

## Two-dimensional test and common-support screen

960 km square, oblique (east .08, south .06) m/s, 30 days. Smooth
cos(2π(2x+y)/L+.3), wavelength L/√5; sharper x front is a periodic
±1 square convolved with a Gaussian σ=20 km. Use odd sine coefficients
4/(πm) times exp[−(2πmσ/L)²/2], m≤64. Broad σ=80 km. The Gaussian
is a separable periodized σ=80 km bell centred in the box (unit
unwrapped peak), same Fourier cutoff; neglected narrow-front exponential
factor <10⁻¹⁵. Mixed tracer = cos(4πx/L)+½cos(12πx/L). Apply exact
translation, diffusion and cell integration to every component. Fine
front harmonics above grid Nyquist enter the cell means, not separate
resolved-mode claims. Aggregate first to identical 12×12 aligned 80 km
cells, then take spatial variance. Three-to-1.5 h outer refinement used
throughout this table: at 10 km 6→3 h left RK dt at 5400 s, so the extra
level (2700 s) was necessary. Largest last common power change
3.23×10⁻⁶ K² (.000834%). No replacement of the 12 h baseline.

|Common power K²|40 km|20 km|10 km|Exact|40→20 change|20→10 change|
|---|---:|---:|---:|---:|---:|---:|
|Smooth A|.387285|.438044|.444752|.445623|+.050759 (11.59%)|+.006708 (1.51%)|
|Smooth ABA|.132136|.145468|.146758|.146811|+.013332 (9.16%)|+.001290 (.88%)|
|Front A|.777728|.827065|.837299|.834351|+.049338 (5.97%)|+.010234 (1.22%)|
|Front ABA|.617334|.630996|.632177|.632202|+.013663 (2.17%)|+.001181 (.19%)|

Only the first 40→20 patch pair flags. Narrow A slightly overshoots exact
common power at 10 km despite losing native variance. Its gradient retention
.753/.874/.967 and RMS .12690/.05717/.02596 K show substantial shape
error even below the variance screen. Smooth A phase errors −.02168/
−.00992/−.00313 rad, RMS .06665/.02140/.00661 K. Front width (2 K
divided by maximum face gradient) at 40 km is 123 versus exact 68 km
without diffusion and 208 versus 193 km with it. Physical broadening
must not be counted as numerical loss.

At production timing on 40 km cells with no B, the broad front retains
.989, narrow .894, Gaussian .896 and mixed .684. Gaussian peak .775
versus .950 K, circular centroid error (+.301,+.225) km; with B .502
versus .537 K and (+.578,+.478) km. The constant stays constant.
Smooth wave east/west .845/.845 versus north/south .990/.990 reflects
twice the x wavenumber, not a preferred compass sign. Oblique .871
becomes .978 at 20×40 km. These directional contrasts are tracer specific.

## F20: signed heat is not a square budget

E = ½Σ VT² (K² m³). A shared conservative face F from left to right
contributes Fq(T_R−T_L) to its derivative. Subtract the midpoint term
F(T_R²−T_L²)/2, which telescopes on a divergence-free periodic ring.
The remainder F(q−midpoint)(T_R−T_L) has units K² m³/s. Donor gives
−|F|(T_R−T_L)²/2 for either sign. Compare direct V T·RHS and face sums.
At 40/320 km initially across all eight FV rows, donor −7.12047,
MC −1.48780, midpoint zero; 128 of 512 MC contributions are positive.
The midpoint is a diagnostic, not a replacement scheme.

With stage rates a,b, y=T+dt a, the **exact** SSP-RK2 change is

    ΔE = dt/2 [〈T,a〉V + 〈y,b〉V] + dt²/8 ||a−b||²V.

For CN, m=(old+new)/2 gives ΔE = −dt Σ G(m_i−m_j)² up to solve
residual, checked against mᵀLm and total split change. Stored E terms
are divided by total volume (K²). For the same mode, pure A stage works
−.0677147, −.0676880, remainder +.0000257, net −.1353771 K² despite
signed content drift −4.97×10⁻¹⁰ K m³. ABA terms −.0311625, −.0311148,
+.0000125 and CN −.1588601 sum to −.2211249. This is a trajectory
budget under splitting, not additive independent diffusivities.

[Bounded check](../runs/a04a/verified/bounded.json): three unit volumes,
east fluxes 2,3,1,2 m³/s, T=(.5,1,−.25) K, inflow 1.5 K, outflow local,
D=(1,−2,1) m³/s. Actual paired exchange uses zero subsurface anomaly.
The gradient and conservative forms agree. Combining internal midpoint
work with divergence leaves open outward ΣF_out(T²/2−Tq) and vertical
−Σ|D|T²/2. Internal residual −1.15625, boundary +1.1875, vertical
−1.15625 give −1.125 K² m³/s. No historical face-work partition claimed.

## Exposure targets, not historical attribution

The applied 0.5° computational grid (not the 0.25° source grid) spans
roughly 55.6 km meridionally and 55.6 cos(latitude) km zonally away from
caps on a 6371 km sphere: ~34 km zonal at 52° and 19 km at 70°. A 320 km
axis-aligned wave thus has ~5.8 meridional cells versus ~9.4 zonal at
52°. The 20×40 km test illustrates anisotropy, not that exact geometry.
Actual local Courant rates depend on face volume transports and H.

Verified [A03](a03_spatial_temporal_variability.md) median √area at
1/2/4/8° is 95/187/364/682 km overall, 86/173/234/309 km in Q3. The
all-cell subannual gap fell .02758 K² at 2→4°. A box of width W applied
to a wave retains sinc²(πW/λ) in phase-average power. For λ=320 km,
80/160/320 km bins retain .811/.405/0 of point variance. Unlike
the idealized boxes, A03 partitions are irregular connected wet groups.
**2–4° is not a wavelength.** At 0.1 m/s the 320 km passage period
is 37.0 days, not the 30-day experiment duration or a forcing period.

On common 80 km bins, final 3 h outer level, 320 km wave:

|Process|40 km K²|20 km K²|10 km K²|40→20 Δ K² (% fine)|20→10 Δ K² (% fine)|
|---|---:|---:|---:|---:|---:|
|A|.173556|.361996|.399868|+.188440 (52.06%)|+.037872 (9.47%)|
|B|.060742|.056348|.055280|−.004394 (−7.80%)|−.001068 (−1.93%)|
|ABA|.027780|.051268|.054689|+.023488 (45.81%)|+.003421 (6.26%)|

ABA 6→3 h changes were +.00000745 and +.00000392 K² (.0268%, .0076%)
on 40 and 20 km grids. Both A and ABA flag at 40→20 km. At 640 km,
ABA changes +.010812 K² (3.77%); at 160 km +.0000222 K² (99.71%):
a large percentage can be a tiny absolute signal. See the full ledger
for 80/160/320/640 km boxes, including nulls. This is stronger evidence
of selectivity than a single nominal resolution cutoff.

Historical priorities are **measured** power and gradients at 1→2 and
especially 2→4°, 4→8° and slower residuals as controls, deep and frontal
versus interior, projected 4–16 cells/wave where supported, path length,
orientation, actual limiter work, physical CN work and paired open/base
terms. Test whether appreciable signal occupies those regimes before
assigning importance. No estimate here of historical exposure, attribution
to forcing, mapping or missing physics, true polar behaviour, optimal κ,
or need for a scheme change. No A04b/A04c/A05/V05 execution.

## Evidence, verification and replay

[Benchmark module](../src/ssta_model/analysis/attenuation.py) ·
[runner](../experiments/a04a.py) · [refinement](../experiments/a04a_refinement.py) ·
[plots](../experiments/plot_a04a.py) · [regressions](../tests/test_attenuation.py).
Local artifacts remain out of Git. [Mode matrix](../runs/a04a/atlas/modes.csv)
and [patch table](../runs/a04a/atlas/patches.csv) include signed heat K m³,
times s (h is outer hours), distances km, velocities m/s, gradients K/m,
phase radians, per-phase ratios and work. Only the single-mode experiments
interpret nonfundamental power as generated harmonics. Additional
[short-wave and RMS refinements](../runs/a04a/final/further.json);
[verified run](../runs/a04a/verified/receipt.json);
[closeout](../runs/a04a/completion.json) binds all files and live document
transitions. In the changes CSV, dx is the spatial coarse grid for a
halving, h the finer time level, delta fine minus coarse; blank flag
means not applicable or unscreenable. Only final/changes.csv is authoritative.

For exact local replay use a separate tree with the accepted base documents,
retained inputs, frozen declaration and verified build identity, adding
only these new utilities. Assertions on, project Python 3.11.6, BLAS/OMP
one thread and Agg. From the repository root in that fresh tree run:

    .venv/bin/python -B experiments/a04a.py verified
    .venv/bin/python -B experiments/a04a_refinement.py final
    .venv/bin/python -B experiments/plot_a04a.py

The sealed runner checks exact local input and compiler artifact identities;
do not overwrite originals or substitute a new binary under its old identity.
The synthetic module and tests require no historical arrays. Main matrix
364 modes + 49 patches (413, slightly over the <400 planning estimate,
plus 72 audit paths); 84,816 main RK steps plus 14,400 audit steps.
12 extra patch and 10 extra wave checks. Initial run 82.74 s, repeated
with common-bin diagnostics 70.22 s, final refinement 21.31 s, atlas
9.12 s. Peak RSS under 260 MB, output ~10 MiB, free ~195 GiB. Main
maximum CFL .2376, split-stage mean drift 4.69×10⁻¹⁷ K or less,
total <3×10⁻¹⁶ K, work closure <1.89×10⁻¹⁴ K². Repeated mode retentions
identical, replicated patch fields within 1.12×10⁻¹⁵ K. Common-power
repeats agree to roundoff, not necessarily byte-identical.
[95 tests passed](../runs/a04a/final_tests.log), one unrelated client
deprecation warning. Original and intermediate runs retained.

Inspected rendered panels (legends repositioned in final set), PDF and
PNG: [audit and resolution](../runs/a04a/atlas/audit.pdf),
[wavelength and equivalent diffusivity](../runs/a04a/atlas/waves.pdf),
[speed, duration and vulnerability](../runs/a04a/atlas/exposure.pdf),
[refinement, phase and harmonics](../runs/a04a/atlas/refinement.pdf),
[physical and coupled decay](../runs/a04a/atlas/diffusion.pdf),
[profiles](../runs/a04a/atlas/profiles.pdf),
[oblique fields](../runs/a04a/atlas/oblique.pdf),
[common power](../runs/a04a/atlas/footprints.pdf),
[stage budgets](../runs/a04a/atlas/budget.pdf).

**A. Substantial production-relevant synthetic attenuation established; proceed to A04b to quantify historical exposure.**
