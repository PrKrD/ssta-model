# A04b — Historical numerical work and exposure

**28 December 2026 · legacy B0 · fixed endpoints and isolated retained intervals**

The internal MUSCL face residual removed temperature half-square in **every
one of 60 endpoint samples in each hemisphere**. Its mean net magnitude was
**21.11% of explicit diffusion work** across the thermal domain, **15.21%**
on the preselected Q3 contributors. Independent half-day replay confirms
net removal along the actual numerical path in the two retained Februaries.
Signed heat closure does not preclude smoothing.
There is still **no measured recoverable
fraction of the model–Argo variance gap**.

## Design, continuity and identity

Accepted starting HEAD `110450581afb4fbe742ec5c3c02e2d00c27313b8`, not
the historical executable. [Declaration](../runs/a04b/declaration.json)
SHA-256 `8a29606b222a5d6fe52fb393984f0b08ef38d8303de76912d0a19412ca0f2596`
froze [choices](../configs/a04b.toml) and 6,684 input identities before new
exposure statistics. The chain includes [A04a](a04a_numerical_attenuation.md)
and [A03](a03_spatial_temporal_variability.md) receipts with explicit live
document transitions. Rechecked V04-B integrity entries, archived Python
against month-specific execution hashes, geometry and circulation selection,
Annual24 and zero-source identities, timings and case. A01b selection and
cache protections stand: native B0 reaggregation matches compact B0 exactly;
the original control is resolved natively, **not** by relabelling B0.
L is used on compact support only. No historical writer or archived history
restoration. N01–N04 and V02-R address time convergence, not spatial
adequacy; V01 fixes transport support; V03-D does not disable limiter work.

Use the [V04-B](v04b_prescribed_subsurface.md) CNES/E3 supported core,
native applied 0.5° cells, geographically varying fixed winter H, original
zero anomalies and February 2008–January 2013 forcing labels. Historical
**core-only-v1** instantiated explicitly with the production float64 C
kernel; contemporary **wet-pairs-v2** only for sensitivity. As in A02
the old binary itself is not separately sealed: this is operator and
execution-route evidence, not proof of original binary bytes. New local
[build](../runs/a04b/dense/build.json) uses clang, -O2, no fast math or
contraction. [North](../runs/a04b/fixed/north_operators.json) and
[south](../runs/a04b/fixed/south_operators.json) bind both reconstruction
identities. No updated case replaces the original.

## Geometry, transport and limiter

129,365 active thermal cells, 2.2821×10¹⁴ m², 2.8838×10¹⁶ m³; 110,557
core cells, 2.1139×10¹⁴ m² and 2.7619×10¹⁶ m³. The rest are active
thermal fringe, not an extrapolated circulation. Of 225,256 nonzero faces,
216,179 are internal and 9,077 open; 790 additional known zero transports
touch the core and are not reconstructed. Internal interfaces include
189 with partial wet aperture. Use A02 finite native wet lengths and
transport sums, not a nominal rectangular face area.

|Statistic|North|South|
|---|---:|---:|
|Nonzero internal / open|84,817 / 6,460|131,362 / 2,617|
|Zonal spacing km, area p05/50/95|11.0 / 43.1 / 51.7|22.1 / 41.2 / 51.5|
|H m, area p05/50/95|30.6 / 82.6 / 243.6|56.1 / 122.6 / 317.7|
|Turnover days, area median|13.54|12.13|
|Surface damping days, area median|243|361|
|Proxy m/s, donor-area median|.0153|.0187|
|Proxy m/s, absolute-transport median|.0553|.0868|
|30-day proxy km, transport p05/50/95|24.8 / 143 / 1048|33.6 / 225 / 816|
|Maximum actual absolute-face CFL|.21735|.24117|

Nominal meridional spacing 55.60 km, zonal multiplied by cos(latitude).
These are centre metrics, not partial wet widths; actual central differences
use latitude coordinates. The face proxy is |F|/(supported wet length × donor H);
it can conflate depth, apertures and opposing child flows. Donor area is
repeated per face, whereas the cell distributions count each cell once.
The transport is fixed; state gradients, work and tracer alignment vary.
At 1/7/30 days median extrapolations are 4.78/33.4/143 km north and
7.50/52.5/225 km south, not parcel paths or residence. Turnover = 2V/Σ|F|,
CFL = dt Σ|F|/V, upward rate = max(D,0)/V, damping time = ρcpH/γ,
diffusion rate = ΣG/V on the shared thermal DOF. See inventories
[north](../runs/a04b/fixed/north_inventory.json) and
[south](../runs/a04b/fixed/south_inventory.json): p05/50/95, face arrays
ordered donor area then |F|. Companion geometry archives contain masks,
coordinates, H, wet support, rates, faces, signs and apertures.

At the completed endpoint use that month's forcing and terminal control
reservoir. For each oriented, nonzero internal face compare the actual
eligible MC slope with half the sum of the two one-sided differences.
Limited means absolute change >10⁻¹² K, excluding both differences within
that floor. Strict sign reversals and zero-product plateau edges are
separate overlapping diagnostics: a symmetric extremum can have zero
centred and MC slopes. Core fallback is not limiter activation. Open
inflow uses the control pair, outflow the adjacent core cell.

* 212,310 eligible; 3,869 core fallback. Mean 61,120 limited faces
  (**28.27%** of active internal faces, **28.38%** of |F|); ~32,650
  strict extrema; no locally constant eligible endpoints on average to
  displayed precision. Zero initialization is a control, not an endpoint.
  Mean |F|-weighted absolute change of face trace versus eligible unlimited
  reconstruction .000370 K (fallback unchanged).
* Limited faces carry 17.9% of transport-weighted squared face gradients
  but 52.8% of weighted absolute second differences. These are geometry
  and state diagnostics, not a measure of dissipated variance.
  3,081 faces limited ≥45/60 times (1.43%), 208,719 intermittent,
  4,379 never, including fallback. Persistent faces carry 12.63% of
  absolute work; never-limited faces still carry 12.74%.
* Same-state v2 changes eligibility on just three northern outgoing
  paths, none south. Maximum absolute net direct work change 27.18
  K² m³/s. With the retained [A02c](a02c_connectivity_trajectory_sensitivity.md)
  corrected northern endpoints, corrected minus legacy work averages
  −4.85 K² m³/s, maximum magnitude 24.05, versus −1.2772×10⁶ legacy.
  F10 does not account for the general effect; F10 and F11 remain closed
  on their original scopes.

## What was measured

E = ½Σ VT² in K² m³, not joules, with instantaneous work in K² m³/s.
For left→right signed F, shared trace q and jump J=T_R−T_L, conservative
face work is FqJ. Subtract midpoint F(T_R²−T_L²)/2 to obtain
**W = F(q−(T_R+T_L)/2)J**. On the full core the midpoint sum equals
−ΣDT²/2 + Σ_open F_out T²/2, not zero. D is outward divergence including
opens. The actual gradient correction adds ΣDT². Open conservative work
is −Σ_open F_out Tq. With upward U=max(D,0), downward L=max(−D,0)
and incoming anomaly zero, implicit exchange adds −ΣUT². Hence the
simultaneous combined contribution is

    Σinternal W + Σopen F_out(T²/2 − Tq) − ½Σ(U+L)T².

The downward loss is already present; do not subtract it again. In equilibrium
form the incoming donor would add ΣUT T_in, here identically zero.
Verified midpoint cancellation, this basal identity and direct ΣVT·RHS
independently. Donor residual = −|F|J²/2; unlimited uses centred slopes
only where historically eligible. Neither alternative was integrated.

**Mean of 60 simultaneous endpoint rates**, summed hemispheres (10⁶ K² m³/s):

|Term|Signed rate|
|---|---:|
|Actual internal W|−1.9053|
|Open import / export / midpoint edge|+44.508 / −31.092 / −4.281|
|Combined basal (up / down)|−35.837 (−16.115 / −19.723)|
|Prescribed diffusion|−9.0272|
|Surface damping|−50.812|
|Turbulent atmospheric / anomalous Ekman|+97.057 / +45.765|

For comparison only: divergence correction −7.216, upward sink −32.230;
these are **not additional** to the combined form. Positive W +.39677,
negative −2.3021, absolute 2.6989 (29.4% cancellation). Donor −8.9545,
unlimited −1.5784, midpoint residual zero. MC minus donor +7.0491,
MC minus unlimited −.3270. An unlimited trace is not truth. Net W/E
using mean E=6.4962×10¹⁴ is −.0002534/day, not a trajectory decay law.
The sampled physical and numerical rates need not balance at an endpoint.

The diffusion identity is mᵀ(−Lm)=−Σ G(m_i−m_j)² on the full active
thermal graph. Use volume-reduced polar DOFs and physical cell volumes,
not repeated cap degrees of freedom. Attribute half each negative edge
term to each end and shared-DOF work by volume. Assign internal W to
donor and open terms to core owner. Regional totals below are contributions
to the **full** budget, never closed regional budgets. Masks overlap.
[Monthly ledgers](../runs/a04b/fixed/) store net, positive, negative and
absolute terms in that order. [Rate table](../runs/a04b/summary/rates.csv)
includes integrated area/volume denominators, hemispheres, windows and
alternate traces. Fringe receives −.693 million diffusion work but no W.

### Where and when

|Support|Limited by count|W (10⁶ K² m³/s)|Net sink / diffusion|
|---|---:|---:|---:|
|North / south|see ledgers|−1.277 / −.628|22.86% / 18.26%|
|H <50 / 50–<150 / ≥150 m|24.9 / 28.6 / 28.8%|−.202 / −1.036 / −.668|22.8 / 18.9 / 25.0%|
|Supported interior|29.0%|−.812|13.57%|
|Coast ≤100 km|23.4%|−.498|31.72%|
|Upward timescale <30 d|35.5%|−.210|52.39%|
|Gulf Stream / Extension|37.8 / 36.2%|−.151 / −.104|58.56 / 22.54%|
|Kuroshio / Agulhas|34.5 / 33.8%|−.124 / −.212|27.85 / 36.57%|
|O02 / Q120 / Q90 contributors|29.4 / 32.7 / 33.0%|−1.751 / −.0339 / −.0261|22.20 / 15.21 / 14.89%|

The North Atlantic contributes −.885 million (29.6% of assigned diffusion),
North Pacific −.271 (14.6%), South Atlantic −.073 (27.3%), southern Indian
−.278 (22.1%). High absolute work need not imply high fractional work.
The top tenth of faces by mean absolute work within each hemisphere
accounts for 88.02% of absolute work. At <.05/.05–<.10/≥.10 m/s the
net terms are −.448/−.463/−.995 million; the strongest class is only
6.67% of faces but carries 50.6% of transport-weighted squared gradients.
Meridional W (−1.352 million) exceeds zonal (−.553 million). Orientation
mixes regional gradients, speed and grid anisotropy.

Global monthly net sinks range .639–5.613 million; ratios 14.4–27.4%.
DJF/MAM/JJA/SON ratios 22.4/20.3/20.3/21.1% (calendar seasons, opposite
local seasons across hemispheres). Five February–January blocks give
20.1/17.5/24.0/21.2/19.8%; joint leave-year-out 19.8–21.8%, excluding
the initialization year 21.3%. Q120 sink in all five blocks, ratio
13.4–22.4%, leave-year-out 14.8–18.0%. Descriptive only: 60 linked
dates, not millions of independent samples.

### Actual finite intervals

[Dense ledger](../runs/a04b/summary/dense.csv) and [intervals](../runs/a04b/dense/):
each 43,200 s isolate starts from its **own stored state**, including
the verified prior boundary. Production c2 ABA, control face arithmetic
means interpolated at true month-relative stage times, fixed Annual24
sources, ρ=1025, cp=3990, γ=16.072239642825945 W m⁻² K⁻¹, κ=1000 m²/s,
CG rtol 10⁻¹⁴. Both 21,600 s A calls take six 3,600 s SSP-RK2 steps each,
with 43,200 s CN between them; not a day of elapsed time. All 58+56
steps in **each hemisphere** reproduced the saved next array exactly.
Only verified intervals enter monthly sums.

For rates a,b and y=T+dt a, sum dt/2(〈T,a〉V+〈y,b〉V) and
+dt²‖a−b‖²V/8. Reconstruct both rates' face terms, not endpoint proxies.
CN uses m=(T_before+T_after)/2 on shared DOFs, explicit projection and
expansion changes of E, and m times the measured mass-equation residual.
Do not collapse A divergence and B exchange at different quadratures.
Maximum scaled closure discrepancy 2.14×10⁻¹² or less, below 10⁻¹⁰;
original physical guards unchanged.

|Both hemispheres, **10¹² K² m³**|Feb 2008 zero start|Feb 2009 developed|
|---|---:|---:|
|MC residual|−.9461|−3.9064|
|Internal midpoint / divergence|−1.284 / −.502|−2.916 / −7.209|
|Reservoir import / export|+18.129 / −14.488|+82.168 / −60.351|
|RK stage 1 / 2 (subtotal decomposition only)|+.444 / +.465|+3.883 / +3.903|
|RK remainder|+.00000288|+.00001616|
|CN diffusion / upward|−3.811 / −9.260|−20.257 / −69.537|
|Damping|−13.733|−115.84|
|Atmosphere / Ekman|+154.80 / +26.887|+176.79 / +72.575|
|Actual ΔE|+155.79|+51.515|
|MC / diffusion|24.83%|19.28%|

Stage subtotals replace, not supplement, the first three rows. Absolute
MC work was 1.298/5.808 in table units. Net projection, expansion and
solver contributions each below 1 K² m³ in each monthly total. Unassigned
residuals −.031/+.261 K² m³ are **not** attributed to MC. Both months
have net numerical removal in every isolate. Neither is an annual sample.

## Spatial signal, source and response

Rechecked A03 input gates, both partition origins and local, regional,
departure and band powers on the retained supports. [Scale ledger](../runs/a04b/structure/scales.csv):
loss columns subtract current from preceding finer level. Use the same
wet weights and time samples within a comparison. The regional mean
survives aggregation, so local losses are departure losses. These are
variances, not amplitudes. O01-T is mapped fixed-layer potential temperature,
not SST, independent point samples or error-free truth.

Q3 (48–56°N, 45–30°W) uses five realizations per calendar month for each
field's own climatology, February 2008–January 2013. Q120 includes 30
clipped matches. Use only the 90 complete cells for paired applied sources.
B mean is a trapezoidal proxy (dense for the two Februaries, bounding
states only for 58 months); distinguish ECCO monthly means and completed
B0 and control endpoints. Primary local powers and 1° decomposition (K²):

|Q120|1°|2°|4°|8°|Regional|Departure|
|---|---:|---:|---:|---:|---:|---:|
|Argo|.43247|.32864|.23277|.14058|.09413|.33834|
|B mean|.09408|.09242|.08886|.08311|.07573|.01835|
|ECCO mean|.16122|.15640|.14957|.12754|.11059|.05063|
|B0 endpoint|.10145|.09959|.09571|.08956|.08116|.02029|
|Control endpoint|.29345|.29055|.28841|.27925|.26965|.02380|

At **2°→4°**, subannual / 1–7 year losses are .067115/.028748 for
Argo, .000844/.002713 B mean and .001718/.005112 ECCO (K²).
The fast contrast is particularly weak even compared with ECCO; the
regionally coherent component alone obscures this. Five years resolve few
slow modes. Neither temporal band identifies a spatial wavelength.

Annual24 applied turbulent and anomalous Ekman terms use 86400 Q/(ρcpH)
in K/day before O01 volume aggregation. Sum before computing variance:
cross-covariance matters. On Q90 the 1°→4° loss is 4.46% atmospheric,
16.58% Ekman, 6.78% combined (3.8172 to 3.5584 ×10⁻⁵ (K/day)²).
Shifted combined loss 11.06%. B0 endpoint losses primary/shifted
5.66/5.73% Q120 and 5.98/5.83% Q90. Both state and input retain
contrast, but forcing power is not temperature power. Removing transport
**and** paired exchange changes the entire control state, not just MC.

On 22,052 common O02 cells use A03 supplied anomalies with temporal means
removed, forcing-month labels and corresponding completed states (+1
boundary). B0 local 1°→4° .04292→.04091 K² (4.68%), control
.06034→.05769 (4.40%), Argo .18119→.10899 (39.85%). Atmospheric /
Ekman / summed losses 5.28/19.23/8.44%, deep ≥150 m 3.77/17.17/7.14%,
Gulf Stream 7.09/31.38/11.23%. L comparisons use compact January
2004–December 2018 and January 2008–December 2018 windows only, including
matched controls. In 180 months L0 .05124→.04899 (4.39%) vs Argo
.20596→.13398 (34.95%); fast 2°→4° loss .000421 versus .028006 K².
This extends the scale comparison, not the B0 process budget.

[Increments](../runs/a04b/structure/increments.csv) follow straight connected
east/north paths of 1, 2, 4 or 8 links, weighting by mean endpoint area;
use parallel or meridian distances and check squared differences against
both second moments minus twice their cross moment. Q120 one-link RMS
east/north K per 100 km: Argo .543/.503, ECCO .089/.118, B mean
.046/.071. Pair support changes with lag. Irregular masks, variable
spacing and few wavelengths across Q3 make a regional FFT unreliable;
no zero filling or interpolated spectrum.

[Native diagnostics](../runs/a04b/native.csv) instead use connected core
central differences with opposing neighbours on both axes. Project onto
the nonzero direction from opposing signed transports normalized by wet
aperture and local H. Area-weighted RMS along/across (K per 100 km):
.0392/.0420 overall, .0725/.0766 Q120 contributors, .0911/.0833 Gulf
Stream, .0360/.0407 supported interior. Q120 combined forcing .00243/.00234
K/day per 100 km. Neither predominantly transverse structure nor a
one-dimensional uniform current describes the whole sample.

## Overlap and decision

Recomputed the [synthetic screen](../runs/a04b/structure/synthetic.json)
from verified modes against authoritative [A04a changes](../runs/a04a/final/changes.csv).
At 320 km, .1 m/s for 30 days translates 259.2 km. ABA with κ=1000,
40→20 km spacing, common 80 km support: +.02349 K², 45.81% of finer
power versus 52.06% without diffusion; time changes .0268/.0076%.
Oblique smooth sensitivity falls from 11.59% to 9.16% with diffusion,
narrow from 5.97% to 2.17%. Shape and direction can change the decision.

[Exposure intersections](../runs/a04b/summary/persistence.csv): a **hypothetical**
320 km wave spans 4–16 coordinate spacings on 91.47% of internal faces.
Requiring also ≥.05 m/s leaves 17.29% by count, 65.00% by |F| and
75.72% by absolute W. Q120 uses 527 whole contributing cells, not the
clipped observation area; median zonal spacing 34.13 km and H 197 m,
30-day transport-weighted p05/50/95 displacement 29/192/556 km.
302 fast faces contribute −19,787 net and 31,297 absolute versus
−33,900 and 52,129 K² m³/s total. These are overlaps of exposure
proxies, not an estimate of power in a 320 km wave.

All [declared gates](../runs/a04b/screen.json) pass: synthetic >10%
with both time changes <1%; ≥5% historical loss under both origins;
Q3 sink in five of five blocks (required four), 15.21% versus 1%
minimum of assigned diffusion and nonzero fast overlap. Reproducible
inputs and dense boundaries make the following test feasible. Q3 was
chosen for existing paired support, not maximal discrepancy.

**Evidence limit.** Instantaneous and two-month finite-step removal
are demonstrated. The same region and years exhibit weak 1°–4° and
subannual contrast. Accumulated damping is plausible, but its frequency
response, all-season integral, spatial convergence and counterfactual
variance are unknown. Already-smoothed states cannot rule out earlier
loss. No fraction of the deficiency is causally assigned, and the large
source, exchange and damping terms leave other explanations open.

### A04c proposal only — not implemented or authorized here

* Use developed February 2009 (28 days), the Q3 box plus 600 km halo,
  repeat with 900 km. Compare with the displacement range above and
  √(2κt) ≈70 km; neither buffer guarantees isolation. Use identical
  interpolated half-day B0 exterior states for artificial cuts (including
  diffusion and stencil ghosts), retain original control reservoirs at
  real opens. First recover retained coarse legacy core states; require
  volume RMS discrepancy <1% of reference RMS, otherwise revisit boundaries.
* Compare corrected wet-pair MC at 0.5° and 2×2 child subdivision (0.25°),
  not new fine currents. Preserve masks, supported lengths, wet area,
  V and H, piecewise constant initial T and source densities, conserving
  VT and integrated heating. Split parent transports by supported length;
  solve internal flux constraints to reproduce parent divergence per
  volume, minimizing departures from linear face interpolation. Preserve
  dry faces, zero incoming anomaly, exchange, γ and κ; check parent
  sums to scaled 10⁻¹⁰. Reject infeasible geometry or changed physical inputs.
* Restrict both to identical Q90 footprints by volume, Q120 clipped
  sensitivity. Compare time-mean instantaneous 1° minus 4° spatial
  variance and its two increments, gradients and process work, not a
  new monthly climatology. Require stable nonzero denominators, verified
  budgets, actual step and subcycle halving changing contrast <1% at
  **each** resolution, >10% gain relative to finer contrast and same
  sign with <1 percentage point halo sensitivity. Otherwise no robust
  material gain established. Even a pass tests resolution, not MC alone.
* Order 10⁴–10⁵ cells, 56 half-days per baseline arm; stream reductions.
  Allow roughly 0.1–0.5 GB storage, <2 GB RAM and 10–60 minutes for
  arms and checks based on dense replay cost with smaller domains but
  repeated solves. Unbenchmarked; preflight before any future execution.

## Reproduction and verification

[Atlas](../runs/a04b/atlas/) (PDF and PNG, inspected):
[maps](../runs/a04b/atlas/maps.pdf) spacing, transport, limiter and signed work;
[process](../runs/a04b/atlas/process.pdf) regimes and sinks;
[dense](../runs/a04b/atlas/dense.pdf) integrated closure;
[structure](../runs/a04b/atlas/structure.pdf) scales and separation;
[overlap](../runs/a04b/atlas/overlap.pdf) synthetic and historical exposures;
[support](../runs/a04b/atlas/support.pdf) regional geometry. Use atlas, not
first render: the initial work range obscured spatial variation. Colour
limits are display choices only.

In an isolated copy with declared base versions of the three maintained
documents, authenticated local inputs at declared paths, A04b code and
configuration, and only the original declaration in the new output tree,
run from repository root with project environment, assertions enabled,
bytecode disabled, single-thread BLAS and Agg:

    python -B experiments/a04b.py dense dense
    python -B experiments/a04b.py fixed fixed
    python -B experiments/a04b.py fixed repeat
    python -B experiments/analyse_a04b.py
    python -B experiments/summarize_a04b.py
    python -B experiments/native_a04b.py
    python -B experiments/plot_a04b.py atlas

Do not regenerate the original freeze: it records contemporary free disk.
Wall seconds respectively 98.88, 57.92, 108.51, 75.18, 7.16, 20.13,
25.25; peak RSS 1,344,847,872 bytes, retained ~100 MiB, 195 GiB free.
Fixed monthly, map, inventory and geometry files reproduced byte for byte.
C/NumPy traces checked exactly and rates within 10⁻¹² K/s; algebraic
checks use 10⁻¹⁰ scaled by absolute terms with unit floor. No residual
reassigned. [New tests](../tests/test_historical_work.py) complement
historical execution gates and existing synthetic and geometry suites.

[Initial tests](../runs/a04b/tests.log): 222 passed, opt-in history skipped.
[History-enabled attempt](../runs/a04b/full_tests.log): 222 passed, one
A04a exact dictionary comparison failed only in phase and ring phases
(mean −.0030287897385035947 versus −.003028789738503597 rad).
Consistent with reduction roundoff; cause not isolated. With Accelerate
also limited to one thread (VECLIB_MAXIMUM_THREADS=1, OPENBLAS_NUM_THREADS=1,
OMP_NUM_THREADS=1, SSTA_A02C_HISTORY=1), unchanged [rerun](../runs/a04b/verified_tests.log)
223 passed, one unrelated Starlette deprecation. No threshold relaxed.
Ruff lint and formatting clean. [Completion](../runs/a04b/completion.json)
binds publication, products and exact authorized live-document transitions;
original evidence remains immutable. No subsequent stage started.

**A. Historical exposure and available evidence justify a bounded regional spatial refinement investigation in A04c.**
