# A04c — Does finer spacing restore February contrast?

28 December 2026 · Q3 North Atlantic · 28 days from 1 February 2009

**B. No robust material positive gain within this interval and configuration.**
At 600 km halo and 12 h coupling, Q90 time-mean 1°–4° contrast changed
from **0.0019112523 to 0.0019102722 K²**. The difference was
**−9.8013 × 10⁻⁷ K²**, or **−0.05131%** relative to fine and −0.05128%
relative to coarse. The small negative monthly sign survived both time
steps, halos and child transport reconstructions on the primary footprint.
It did **not** generalize to other partitions or even to the final week.
The main result is the absence of a >10% gain, not evidence that resolution
systematically reduces variability.

[Decision](../runs/a04c/science/decision.json) ·
[monthly results](../runs/a04c/figures/monthly.csv) ·
[figure atlas](../runs/a04c/figures/) ·
[completion and hash transitions](../runs/a04c/completion.json)

## Scope and predeclaration

Started clean on main at `abeb24e072cc4466df81ee4c528d59e4393e0181`,
verified against remote main. This is the accepted audit code, not the
historical numerical version. Checked [A04b](a04b_historical_numerical_attenuation.md)
completion SHA-256 `1fc34a7eac88a35d435fdfe23a3ea8eef523beca9414dafea94bc2fae772850b`
and its 6,782 inherited identities including the external audit, previous
source, evidence and explicit live-document transitions. Added the
[configuration](../configs/a04c.toml). The [frozen declaration](../runs/a04c/declaration.json)
SHA-256 `390e4c71555ed07c9a1e44058c8a2e52855497a51e06cbfbab82b850d4245673`
preceded all regional response measurements. Original manifests unchanged.

The independent audit's H3, F08 and F20 motivate a common-support test.
[A01](a01_historical_result_identity.md) and [A01b](a01b_case_selection_cache_correction.md)
require actual B0, not control substitution. [A02](a02_dry_face_connectivity.md),
[A02b](a02b_muscl_connectivity_correction.md) and [A02c](a02c_connectivity_trajectory_sensitivity.md)
separate historical reconstruction from the corrected stencil. V01
support and V02-R, N01–N04 time studies do not establish spatial
convergence. [A03](a03_spatial_temporal_variability.md) fixes the evaluation
partitions; [A04a](a04a_numerical_attenuation.md) supplies a synthetic
materiality threshold, not a forecast. A04b's 21.11% global and 15.21%
Q3 ratios measure endpoint MC work relative to explicit diffusion work,
not recoverable variance.

[Case loader](../src/ssta_model/analysis/regional_case.py): V04-B B0 north
index 13; completed January 2009 state exactly equals February node zero.
57 float64 nodes through 1 March 00:00 at 43,200 s intervals. Both
bounding Q3 native states and mapped temperatures checked. The preflight
comparison correctly rejected using the application preview's core
(20,900 different mask entries). That cache supplies thermal geometry
and diffusion only; as in production, apply the authenticated E3 core
and transports, rebuild paired exchange and require the execution
geometry digest. No cache edits or trial results from the wrong mask.
Verified configuration, disabled incoming source and provider identities.
Original Annual24 PCs and intercept-free coefficients at index 13,
turbulent and anomalous Ekman heating held fixed, missing Ekman treated
as in production. No assimilation, new physical inputs or parameters.

## What was refined

[Geometry](../src/ssta_model/analysis/regional_mesh.py) ·
[support](../runs/a04c/figures/support.pdf) ·
[connectivity](../runs/a04c/figures/connectivity.pdf) ·
[geometry checks](../runs/a04c/figures/geometry.csv)

Keep whole active parents whose centres lie within 600 or 900 km minimum
great-circle distance of 48–56°N, 45–30°W (radius 6371 km). For the
closest longitude clamp to the box, then maximize spherical dot product
over the latitude interval. These are separate regional solves, not crops
of one solution. No polar or seam treatment is needed in this box.

|Halo km|Thermal parents / core|Thermal children|Advective cuts parent / fine|Real opens parent / fine|Diffusive cuts parent / fine|
|---|---:|---:|---:|---:|---:|
|600|2292 / 2269|9139|188 / 376|35 / 68|200 / 395|
|900|3505 / 3397|13888|220 / 440|95 / 186|234 / 464|

Use retained spherical 0.25° areas, active mask and ocean pairs within
each 0.5° parent, not native H, temperatures or currents. Of the 600/900
km active parents, 13/64 have fewer than four active children. Two
diagonal-only parents at 900 km are thermal fringe: no cross-diagonal
diffusion and no advection. No additional coastal connection invented.
Partial children inherit the same parent H, T and two W/m² densities
as full children. Check sums of area, volume, VT and each heating rate
per parent. Restrict by ΣVᵢTᵢ/Vₚ. This preserves content, not squared
temperature. Refinement resolves within-block separations that the
parent could not represent, including coastal isolation.

Retain the production parent conductance G. Split across actual active
child pairs in proportion to spherical length/normal-distance metric,
multiplying total G by two for the halved centre distance. Inside parents
use κH times the spherical metric (H identical on both sides). Thus the
outer-face integrated coefficient at parent distance is unchanged; no
subgrid depth contrast imported. This is a declared discretization of
the same physical diffusion, not identical diffusive work.

### Transport constraints and non-uniqueness

Split signed external transports by ocean-pair wet length (equal lengths
along each parent edge); check against A02 supported lengths. Reject
nonzero flows without active pairs. Orient internal edges east then
south, with incidence B positive at the upstream coordinate end, negative
at the other, regardless of flow sign. Solve

    bᵢ = Dₚ Vᵢ/Vₚ − outward external transportᵢ
    minimize ||f − f₀||² subject to Bf = b
    f = f₀ + B⁺(b − Bf₀)

in m³/s. Require residual consistency separately at every child, so an
imbalanced disconnected component fails. Rank = vertices minus components.
A full square has rank three and one cycle (1,−1,−1,1); trees have no
freedom. At 600/900 km, 2268/3395 full core squares and 1/2 two-child
trees. The latter have identical solutions. Do not interpret a padded
four-edge dot product on trees as circulation.

Linear targets average opposite split boundary transports along each row
or column. The alternative estimates transverse shear from MC slopes of
parent mean oriented transports using full adjacent core parents only.
At offsets ±¼ parent add ±slope/8 to the target (half face width);
otherwise no adjustment. This tests locally smooth shear rather than
assuming no unresolved rotation. Projection retains only the feasible
cycle difference. No history-dependent fitting. Linear full-square cycle
RMS <6 × 10⁻¹² m³/s; shear RMS 31,431/34,720 m³/s, nonzero above
10⁻⁸ on 1771/2680 squares. Relative internal flux RMS changes
**8.919/8.929%**, well above 0.1% distinctness. No sign reversals of
paired divergence; maximum absolute child D discrepancy 1.29 × 10⁻⁹
m³/s or less, scaled by gross flow within 10⁻¹⁰. Both positive and
negative parts verified. Internal equivalent speed ≤0.514 m/s versus
0.543 maximum overall. At 600 km median/p95 speeds are .0255/.1619
parent, .0250/.1595 linear, .0250/.1598 shear (m/s; |F| divided by
aperture and donor H). These are proxies, not observed velocities.

## Boundary and integration checks

[Regional stepper](../src/ssta_model/analysis/regional_step.py) implements
the production MC function and ABA schedule on packed cut domains.
Historical recovery uses core-only-v1, scientific arms wet-pairs-v2.
Initial parent RHS checked against both production NumPy paths at
10⁻¹⁸ K/s absolute plus 10⁻¹² relative tolerance. All core neighbours
are checked, including the exterior donor's second neighbour. Ghost
values use linear interpolation of retained half-day B0 at actual RK
times, constant within exterior parents. Artificial boundaries use
ordinary reconstructed fluxes in either direction and exterior CN
midpoint diffusion. Real open imports use the original control pair
mean interpolated over the full month; exports use the core donor.
Fringe retains heating, damping and diffusion, not core transport.
This does not prescribe a fine exterior trajectory.

Forward A half, full CN B, second A half with second clock starting at
the half interval. 56 × 12 h and 112 × 6 h; six SSP-RK2 steps per A
parent (3600/1800 s), seven fine (3085.714/1542.857 s). Maximum absolute
face CFL at 12 h .12369/.22430/.22570 parent/linear/shear, halved at
6 h. At 600 km median/p95 CFL .00975/.05092, .01643/.08575,
.01648/.08638. CN loss diagonal × dt/V ≤.735. One cached sparse LU
factorization per arm, one direct solve per B instead of iterative CG;
relative equation residual ≤2.95 × 10⁻¹⁶ (limit 10⁻¹²).
ρ=1025 kg/m³, cp=3990 J/kg/K, γ=16.072239642825945 W/m²/K,
κ=1000 m²/s. No production code change.

### Legacy recovery before scientific comparison

[Recovery evidence](../runs/a04c/recover/) ·
[errors](../runs/a04c/figures/recovery.pdf) ·
[distance bands](../runs/a04c/figures/recovery.csv)

|Q90, regional minus archive|600 km|900 km|
|---|---:|---:|
|Contributor volume RMS K (reference .106421)|7.0824e−9|4.4570e−12|
|Relative RMS %|6.6551e−6|4.1881e−9|
|Mapped RMS K|4.6444e−9|3.3062e−12|
|Mean K|−1.5722e−10|+1.8543e−13|
|Departure variance K²|+5.7483e−11|−7.0660e−14|
|1°–2° K²|−7.2697e−12|+3.4675e−15|
|2°–4° K²|+3.8123e−12|−2.2491e−15|
|1°–4° K²|−3.4574e−12|+1.2186e−15|
|Relative contrast error %|−1.8090e−7|+6.3762e−11|

Both <1% gates passed. At 600 km mapped RMS grew from roundoff to
1.77e−11 K day 14 and 2.46e−8 K day 28. Final whole-domain errors
concentrate near artificial cuts: outer 100 km volume RMS 11.42/9.85 µK
versus 3.16/1.15 µK farther inside. Largest visible errors lie along
the northern/southwestern margins, not a coherent Q3 offset. Both halos'
corrected 12 h parent Q3 arrays equalled their legacy counterparts exactly.
This local agreement does not reopen F10 or change the historical case.

## Short-term response

[Metric implementation](../src/ssta_model/analysis/regional_response.py) ·
[fields](../runs/a04c/figures/temperature.pdf) ·
[evolution](../runs/a04c/figures/evolution.pdf) ·
[scale decomposition](../runs/a04c/figures/scales.pdf)

Apply the identical V04-Q3 volume map to restricted parents, then A03
wet-area weights, 90 complete cells first, all 120 including clipped
second. Both partition origins use the sealed labels. For each nested
group average by wet area; evaluate between-group variance with summed
areas. Verify preservation of weighted mean and total variance =
within + between. C(t) = variance at 1° minus variance at 4°, also
C12 + C24. Trapezoidal mean on common half-day samples **before**
computing G = (fine − parent)/fine. Not variance of a time mean,
a February climatology, an identified wavelength or a skill test.
Require ≥10⁻⁸ K² (0.1 mK contrast RMS) and ≥10⁻⁴ K reference RMS to
quote ratios. Smallest sampled scientific contrast 0.0014997 K².
Linked times and nested footprints are not independent replicates.

|600 km linear, 12 h|Parent K²|Fine K²|Δ, 10⁻⁶ K²|G %|
|---|---:|---:|---:|---:|
|Day 0|.00196919|.00196919|0|0|
|1|.00186304|.00181992|−43.12|−2.369|
|3|.00169914|.00164781|−51.33|−3.115|
|7|.00154135|.00150701|−34.34|−2.279|
|14|.00163772|.00163885|+1.13|+.069|
|21|.00216949|.00219456|+25.07|+1.142|
|28|.00286771|.00292716|+59.44|+2.031|
|First week|.00169743|.00165471|−42.72|−2.582|
|Final week|.00252045|.00256382|+43.37|+1.692|
|First half|.00162612|.00159641|−29.71|−1.861|
|Second half|.00219638|.00222413|+27.75|+1.248|
|Month|.00191125|.00191027|−.980|−.051|

The largest fractional decline was on day 3. Contrast differences
crossed zero around day 14 and were still increasing at the end.
Shear also reversed (−2.539% first week, +1.477% final week). The
near-zero average is cancellation, not identical trajectories. The
piecewise-constant start concentrates jumps at existing parent edges:
native RMS gradient on nonzero internal transport faces initially
.0936 vs .1316 K/100 km, already .0907 vs .0969 day 1. This is
consistent with early grid adjustment; no separate causal estimate.
Day 28 parent/linear/shear gradients .06529/.07035/.07043 K/100 km,
RMS jumps .03007/.01626/.01628 K on different spacings. The fine
within-parent volume variance discarded at day 28 was .00007256 K²
(linear), not a gain in the matched observable.

Monthly Q90 mean −.057121→−.057030 K; departure variance
.00711078→.00715482 K². C12 .000458237→.000457143 and C24
.001453015→.001453129 K². The weak positive 2°–4° increment does
not offset the finer-scale decline. Mapped RMS difference .001584 K;
whole contributing parent [area/volume RMS](../runs/a04c/figures/paired.csv)
.002912/.002468 K. Linear G is +.092% for shifted Q90, +.925/+.365%
for primary/shifted Q120. Across **all** windows of spatial support
and origin for the monthly matrix the maximum gain is .974%. The sign
of a tiny difference depends on support, but not the materiality decision.

### Controls and decision

[Acceptance summary](../runs/a04c/figures/decision.pdf) ·
[full matrix](../runs/a04c/science/)

|Halo km / ABA hours|Parent K²|Linear K²|Shear K²|Linear G %|Shear G %|
|---|---:|---:|---:|---:|---:|
|600 / 12|.0019112523|.0019102722|.0019089612|−.051308|−.120016|
|600 / 6|.0019109510|.0019103982|.0019091900|−.028937|−.092240|
|900 / 12|.0019112523|.0019102720|.0019089610|−.051316|−.120028|
|900 / 6|.0019109510|.0019103981|.0019091897|−.028945|−.092254|

Maximum temporal changes relative to shorter-step C: parent .01577%,
linear .00660%, shear .01199%, each <1%. The temporal effect is not
negligible **relative to the small difference**. Maximum halo change
.0000141 percentage points (<1), reconstruction change .06872 points
(<2) with the same classification. Neither extrapolation to zero step
nor asymptotic spatial convergence is established. All controls passed;
none of eight primary gains exceeded +10%.

## Native process accounting

[Work comparison](../runs/a04c/figures/work.pdf) ·
[integrated ledgers](../runs/a04c/figures/work.csv)

For volume V, track content ΣVT (K m³; multiply by ρcp for J) and
E = ½ΣVT² (K² m³). For oriented transport F and trace q, split internal
FqΔT into midpoint and MC residual F(q−mid)ΔT. Add +ΣDT² for outward
divergence and −Σ F_out q T_inside separately for real and artificial
opens. No local telescoping assumed. Paired upward sink −max(D,0)T²
is evaluated at CN midpoint; downward exchange already enters through
the conservative and divergence terms. Incoming anomaly zero. Both RK
stages contribute dt/2 times instantaneous work plus dt²||a−b||²_V/8.
CN internal diffusion −ΣGΔT², cut G(T_ext−T_inside)T_inside, forcing,
damping and actual linear residual use midpoint T. Content uses signed
fluxes without tracer multiplication, opposite internal faces cancel.
Check face versus direct RHS products, both finite-step changes and
endpoint totals. Restriction is diagnostic only; no cap or prognostic
projection. Residuals are not assigned to a process.

|600 km, month, 10⁹ K² m³|Parent|Linear|Shear|
|---|---:|---:|---:|
|MC residual|−509.14|−214.61|−209.73|
|Internal midpoint|−566.62|−351.30|−359.03|
|Divergence|+349.17|+401.26|+406.50|
|Real open|+176.99|+142.03|+142.02|
|Advective cut|+405.06|+129.81|+135.06|
|RK stage 1 / 2 (subtotal of above)|−73.74 / −70.80|+51.52 / +55.68|+55.26 / +59.56|
|RK remainder|+.00066|+.00197|+.00198|
|Internal physical diffusion|−1535.24|−1744.53|−1748.51|
|Diffusive cut|−11.76|+16.18|+15.40|
|Upward exchange|−2351.86|−2396.84|−2400.37|
|Damping|−886.14|−886.93|−886.90|
|Atmosphere|−3257.07|−3234.02|−3233.53|
|Ekman|+3240.92|+3198.85|+3198.50|
|ΔE|−4945.68|−4940.10|−4940.58|

In unscaled K² m³, solver work −.0060/−.0136/−.0149 and remaining
closure discrepancies +.000028/+.00223/+.00342. Maximum scaled step
errors 3.22e−15 E and 2.55e−15 content, face checks ≤1.34e−15,
versus 1e−10 using absolute terms and unit floor. Large differences
in cut work are for the **whole halo**, not the interior signal.
The independent larger halo is crucial.

MC removed less in the refined run both early (first week −97.95 vs
−165.68) and late (final week −36.04 vs −104.90), while diffusion
removed more (−544.60 vs −474.31; −387.15 vs −346.25, same table units).
The observable reversed sign despite these persistent work directions.
Changing gradients, boundary fluxes and physical work preclude attributing
the common-support change to MC alone.

## Reproduction, preservation and limits

Use a fresh isolated copy with declared predecessor inputs, including
the pre-update live documents at the base commit and authenticated
external audit path. Overlay A04c source/configuration and place the
original frozen declaration alone in the fresh output root. Do not
regenerate the historical freeze (it records free space). From repository
root with the project environment and assertions enabled:

    export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1
    export PYTHONDONTWRITEBYTECODE=1 MPLBACKEND=Agg SSTA_A02C_HISTORY=1
    python -B experiments/a04c.py bench
    python -B experiments/a04c.py recover
    python -B experiments/a04c.py science
    python -B experiments/plot_a04c.py figures
    python -B -m pytest -p no:cacheprovider -q tests/test_{regional_refinement,historical_work,attenuation,spatial_temporal,connectivity_response,dry_face,advection,masked_advection,paired_exchange,higher_order_coupling,horizontal_diffusion,reference_integrity,ecco_comparison,long_reference_analysis,argo_fixed_layer}.py
    ruff check --no-cache .
    ruff format --check --no-cache .

[Driver](../experiments/a04c.py) and [postprocessing](../experiments/plot_a04c.py).
Each arm suffix 1/2 denotes 12/6 h. Metrics compare fine to same-step
parent and parent to archive; time tables compare 6 h to 12 h. Native
tables contain half-day content, E, within-parent loss and gradients;
budget rows are per outer step. Samples retain only Q contributors and
final parent restrictions. Stage receipts bind source and files.
[Benchmark](../runs/a04c/bench/receipt.json) first half-day solves
including setup .017–.076 s each, making the matrix feasible. Wall
seconds including authentication: benchmark 13.99, recovery 12.83,
science 35.77, final figures 11.96. Peak experiment RSS 441 MB;
~12 MiB retained including earlier graphics proofs, 195 GiB free at
preflight. The 10–60 minute estimate was conservative for these packed
domains. Earlier renders retained; use **figures** only: full-square
cycles exclude trees and raster cells remove marker gaps. All eight
final figures inspected.

[Manufactured tests](../tests/test_regional_refinement.py) and
[history-enabled results](../runs/a04c/verified.log): 233 passed, one
unrelated Starlette deprecation, 33.37 s, peak test RSS 1.505 GB.
Ruff lint and formatting clean. No historical writer, production change,
new data, archive restoration or follow-on execution.

**Interpretation and next action.** The experiment tests one developed
month starting from an already smoothed field, with no new subgrid
information. It cannot determine how much previously removed power can
regenerate, the sustained response, or any recoverable fraction of the
model–Argo variance deficit. The late increase is not a five-year rate.
Proceed to **A05 atmospheric forcing basis and truncation** with these
numerical limitations retained. V05 remains deferred.
