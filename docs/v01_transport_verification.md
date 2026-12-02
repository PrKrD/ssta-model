# V01 — Physical transport verification and ocean coverage

V01 verifies the existing **fixed late-winter layer temperature anomaly** Θ′,
not strictly SST. ERA5 SST agreement is not an acceptance criterion and no skill
figures or physical parameter fitting are performed. The existing transport is
mathematically consistent with its stated gradient-form equation and, when paired
with the existing vertical closure, with discrete fixed-volume continuity.
**Conservation accounting does not validate the circulation, boundary reservoirs
or zero-subsurface-anomaly assumption.** Production transport remains unchanged.

The main findings are:

- Real-grid diffusion conserves signed anomalous heat to about 2e-15 relative,
  while the peak falls from 1 to 0.32557 K and spread grows from 160.6 to 380.8 km.
- Old paint-drop heat losses are accounted for by their recorded external export
  and horizontal divergence correction. Peak decay is not a heat-loss diagnostic.
- Paired exchange gives the intended instantaneous conservative heat/volume
  identity. Actual A–B–A ledgers also close; their differing stage quadratures
  must be retained rather than cancelled at mismatched temperatures.
- Current coarse advection covers **72.217%** of active model area. A complete-
  known-face donor/hybrid support candidate covers **77.291%**, an offline gain
  of 5.074 percentage points (11.58 million km²), requiring further validation
  and approval. **22.702%** still lacks at least one required coarse outer-face
  transport; first-order reconstruction cannot supply that information.
- Large polar/enclosed-sea gaps originate in the old MDT/derived velocity
  support. Native/coarse exterior-ring and complete-child rules add losses.
  Obtain an actual modern MDT mask/quality subset before deciding to rebuild.

## Conserved and descriptive quantities

For every active **computational** cell, use the represented physical model
area A_i, fixed H_i and water volume V_i=A_i H_i. With C=ρc_p,
ρ=1025 kg/m³ and c_p=3990 J/(kg K),

\[
E_i=C V_i\Theta'_i,\qquad E=C\sum_i V_i\Theta'_i.
\]

E is signed anomalous heat, J. The unweighted sum of anomalies is not heat.
Positive heat is CΣV max(Θ′,0); negative heat is CΣV min(Θ′,0), a nonpositive
quantity; absolute anomaly content is their difference. Also retain ΣVΘ′/ΣV,
ΣVΘ′² (K² m³), extrema and an absolute-anomaly/volume weighted spherical-vector
centroid and great-circle RMS spread. Spread is descriptive, not a parcel
trajectory, and a centroid can be ambiguous for separated lobes. Absolute
content, peak and square norm are not generally conserved like signed heat.

Real V01 cases use N03's original 0.5° **computational** geometry: A and AH are
exact sums over active 0.25° source children. A coarse H is volume/area. These
are not Cesium tiles or display overlaps. The represented wet area follows the
existing binary ERA5 ocean classification, not a newly estimated exact shoreline.
Areas use the existing 6,371,229 m radius; transport-face geometry uses the existing
6,371,000 m radius. Neither is changed. Native 0.25°, computational 0.5° and viewer
geometry remain distinct throughout the products.

For isolated diffusion, the existing symmetric nonnegative face conductances
form a graph Laplacian L with 1ᵀL=0. With M=diag(V), M Θ′_t=−LΘ′ gives

\[
\dot E=-C\,\mathbf1^T L\Theta'=0,\qquad
\frac{d}{dt}\sum_iV_i\Theta_i'^2=-2\sum_{(i,j)}g_{ij}(\Theta'_i-\Theta'_j)^2\le0.
\]

Multiplying the CN update by 1ᵀ likewise preserves ΣVΘ′ algebraically. Finite
solver/reduction roundoff remains measurable. Only represented valid shared faces
participate, so land/inactive barriers are not crossed and longitude wraps;
weighted polar reduction preserves cap heat. These identities concern signed
heat and the square norm, not arbitrary-step positivity.

## What the current transport equation actually conserves

The implementation is already a shared-face finite-volume MUSCL method. At a
face there is one signed water transport F and one reconstructed trace Θ′_f;
the two adjacent cells receive opposite tracer fluxes. Its equation is

\[
V_i\dot\Theta'_i=-\sum_fF_{if}\Theta'_f+\Theta'_iD_i,
\qquad D_i=\sum_fF_{if}.
\]

Outward water transport F has units m³/s. Separate the raw shared/internal flux,
external tracer flux and divergence correction. Summing actual cell contributions
cancels internal raw fluxes, giving

\[
\dot E=-C\sum_{f\in\mathrm{external}}F_f\Theta'_f
       +C\sum_i D_i\Theta'_i.
\]

The correction term need not vanish in a closed domain. Closed *nondivergent*
transport conserves E for any tracer. Divergent transport alone conserves E only
when its actual correction integral happens to vanish. A matching constant
tracer is preserved by this gradient equation even with D≠0, but this alone
does not establish a physically consistent fixed-volume water budget.

The continuous relationship for geographically varying fixed H is

\[
-\frac1H\nabla\cdot(H\mathbf v\Theta')
=-\mathbf v\cdot\nabla\Theta'-\frac{\Theta'}H\nabla\cdot(H\mathbf v),
\]
\[
-\mathbf v\cdot\nabla\Theta'
=-\frac1H\nabla\cdot(H\mathbf v\Theta')
+\frac{\Theta'}H\nabla\cdot(H\mathbf v).
\]

Even ∇·v=0 does not imply ∇·(Hv)=0 when v crosses H gradients. Thus signed heat
changes from the correction are properties of this equation, not proof that
MUSCL lacks fluxes or that numerical diffusion destroyed heat. Spatial error can
alter tracer/flow correlations, but the actual implemented correction remains
separately measurable.

Independent real-geometry assembly bins incoming/outgoing internal face fluxes
into cells before summation. Residuals are 2.79e-9/5.82e-9 K m³/s north/south,
or 0.0114/0.0238 W, only 7.58e-19/4.21e-19 of absolute transported content rate.
The initial coverage table also retains a direct equal-face cancellation check;
the independently cell-assembled verification is the stronger test.

## Vertical exchange and finite-duration ledgers

Use the existing actual horizontal graph, including known open faces:

\[
B_{up}=\max(D,0),\quad B_{down}=\max(-D,0),\quad
D=B_{up}-B_{down},\quad \lambda=B_{up}/V.
\]

The instantaneous conservative form is

\[
V_i\dot\Theta'_i=-\sum_fF_{if}\Theta'_f
+B_{up,i}\Theta'_{b,i}-B_{down,i}\Theta'_i.
\]

Expanding the actual gradient-form plus paired exchange gives exactly

\[
-\sum_fF_{if}(\Theta'_f-\Theta'_i)
+B_{up,i}(\Theta'_{b,i}-\Theta'_i)
=-\sum_fF_{if}\Theta'_f+B_{up,i}\Theta'_{b,i}-B_{down,i}\Theta'_i.
\]

Both are K m³/s, and multiply by C for watts. Actual-geometry maximum floating
cell differences are 5.82e-11/2.33e-10 K m³/s, with aggregate relative differences
below 1.82e-18. D=up−down is exact on the stored arrays. Domain horizontal net
outflow equals net upward-minus-downward exchange to floating precision: the
northern absolute volume residual is 1.86e-8 m³/s on O(1e8) m³/s transports;
the southern residual is zero in this reduction.

Divergence requires upward replacement water; convergence requires downward
export. Θ′_b=0 means zero **subsurface anomaly**, not zero absolute temperature.
Heat transfers are signed: removing a cold anomaly removes negative anomalous
heat, so zero-anomaly upwelling can warm a cold anomaly toward zero.
Subducted anomalous heat leaves the represented layer, and its subsequent fate
and re-emergence are not tracked. Raw conservative horizontal flux alone, with
D≠0 and no vertical water balance, is not a physically valid fixed-volume ocean
model merely because its global tracer integral is constant.

The existing closure takes positive/negative parts of *net coarse* divergence,
not native gross exchange. Cancelling unresolved native flows and assuming a
zero-anomaly reservoir remain physical approximations compatible with the
[Czaja-aligned notation](notation.md), not independently validated observations.

### Actual A–B–A accounting

All new coupled process tests use CN/ABA, maximum three-day calendar subdivision,
CFL 0.25 and CG rtol 1e-14, preserving physical residual and heat guards. For B,
use actual reduced old/new-average temperature. For A, a diagnostic subclass
observes the original RHS and returns its result unchanged; its exact SSP-RK2
quadrature separately records ∫up Θ′_A and ∫down Θ′_A, open export/import and
correction. A unit test recovers original states and ledgers bit for bit.

At finite duration, let U_A, L_A and U_B be these positive-up, positive-down
signed anomaly-work integrals evaluated using the actual A and B temperatures.
For the zero-anomaly reservoir,

\[
\Delta E=-E_{out}+E_{in}+U_A-L_A-U_B
=-E_{out}+E_{in}-L_A+(U_A-U_B).
\]

The final bracket is the measured **split-quadrature mismatch**, not an
unexplained source. Instantaneous algebra does not justify erasing it.
In the 90-day paired case L_A=1.5974135e19 J and U_A−U_B=3.98786e14 J,
3.66e-6 of initial heat. The actual net loss is 1.5973737e19 J; boundary export
is only 0.035 J and import is zero. No balancing rescale is applied.

Existing N03 stage ledgers are reanalysed read-only. Global A correction is
+4.362912e21 J, B obduction work −6.577209e21 J and net external advective work
−1.947302e21 J. These signed contributions use different stage states; scalar
old ledgers cannot uniquely reconstruct geographical or per-cell downward heat
histories. V01 does not invent them. The new isolated A4 probes provide the
additional matching quadrature for their own cases.

## Reusing the four original paint drops

All 262 original snapshots per region and original interval ledgers are reused;
none is rerun. Their circulation includes original monthly variable Ekman flow,
whereas the new A4 comparison uses fixed N03 mean circulation. They are not
identical-input sensitivity trajectories.

| Region | Initial heat (1e20 J) | Final heat (1e20 J) | Initial content remaining | Export (1e20 J) | Correction (1e20 J) | Final peak K | Spread initial → final km |
|---|---:|---:|---:|---:|---:|---:|---|
| Atlantic | 1.090732 | 0.173881 | 15.942% | 0.112869 | -0.803981 | 0.167605 | 160.6 → 556.3 |
| North Pacific | 0.636223 | 0.073394 | 11.536% | 5.65e-13 | -0.562829 | 0.221238 | 160.4 → 219.4 |
| South Atlantic | 1.083713 | 0.149421 | 13.788% | 0.000188 | -0.934104 | 0.188004 | 159.4 → 4481.6 |
| Southern Indian | 1.882260 | 0.229847 | 12.211% | 0.786246 | -0.866168 | 0.074526 | 153.0 → 2078.8 |

All initial peaks are 1 K. Initial/final positive, negative and absolute anomaly
content, volume means/norms and spherical spread are retained for every frame.
Signed import is exactly zero by the prescribed incoming anomaly; net outward
ledgers therefore give signed export. No geographical export history is inferred.
Maximum scale-aware residuals are 8.87e-15, 1.09e-14, 4.49e-14 and 6.49e-13.
The final absolute residuals are 32,768 / 16,384 / 0 / 147,456 J, respectively,
small at O(1e20 J) content. This is no unexplained systematic heat loss: the
recorded equation accounts for it, predominantly through divergence correction.

## Controlled and real-process verification

- **A1 synthetic variable depth:** volumes 1 and 3 m³, a declared 1 m³/s exchange
  conductance, initial anomalies 1 and 0 K. The analytic equilibrium is the
  volume mean 0.25 K, not the unweighted mean 0.5 K. CN dt=0.1 s converges to it,
  conserves heat and decreases the weighted square norm.
- **A1 large-step counterexample:** the same isolated existing CN solver at dt=10 s
  produces −0.304348 and +0.434783 K. Signed heat is conserved; square norm falls
  to 0.659735 of initial, while positivity fails and absolute content grows.
  No clipping is used. Conservation and A-stability do not prove a maximum principle.
- **A2 closed nondivergent periodic transport:** existing analytic ring/Gaussian
  benchmark, impermeable latitude walls, one 360-day circuit. Relative signed
  heat change is −6.54e-16; peak falls 0.99723→0.95106 K with RMS translation
  error 0.012784 K. Compatible constant and zero fields remain exact.
- **A3 closed divergent two-cell test:** V=[2,2] m³, one internal face q=1 m³/s,
  initial [1,0] K. Gradient-only exact states are [1,1−exp(−t/2)], giving heat
  growth. Pure horizontal flux-only diagnostic states [exp(−t/2),1−exp(−t/2)]
  conserve signed heat but do not balance fixed water volumes or preserve a
  constant field. Paired conservative exact states [exp(−t/2),(t/2)exp(−t/2)]
  export anomaly downward. Actual gradient and paired kernels are compared with
  these analytical solutions and their integrated ledgers, with no new solver.
- **A5 boundaries:** existing and new focused tests cover interior shared faces,
  impermeable land/walls, inactive ocean, core/fringe opens, longitude seams and
  missing reconstruction neighbours. Unknown touching-face transport is rejected;
  known zero faces are omitted. Donor/MUSCL comparisons reuse the rectangular
  operator. Current masked MUSCL already sets unavailable slopes to zero, so
  a hybrid illustration can match donor traces there without creating velocities.
- **A6 compatible states:** zero sources and incoming anomalies preserve zero.
  Nonzero constant preservation requires compatible horizontal inflow and, with
  upwelling, a matching reservoir anomaly. A constant field with Θ′_b=0 is not
  required to persist where upwelling occurs. The known production nullspace
  relative-work rejection is retained: a synthetic constant diffusion step changes
  temperature by only 5.59e-12 K and heat by −9.15e-5 J, but its negligible-work
  relative stage ratio fails. No production guard is weakened to accept it.

A signed warm/cold ring test has about 6.8771e18 J absolute content but nearly
zero signed total. Direct global reductions give initial/final approximately
+79/−61 J, whereas summing cellwise changes gives −0.95 J; these reductions have
different cancellation roundoff. Their larger change is only about 2.04e-17 of
absolute content. Both absolute and scale-aware checks are retained; dividing by
a nearly zero signed total would be misleading.

The real Atlantic patch is the original selected footprint, on unchanged N03
mean-flow/H geometry. Atmospheric/Ekman heating, surface damping and unrelated
processes are disabled as specified:

| Case | Duration / states | Heat remaining | Final peak K | Final spread km | Square norm / initial |
|---|---|---:|---:|---:|---:|
| Pure diffusion, kappa=1000 m²/s | 365 days / 128 | 100% within roundoff | 0.325566 | 380.8 | 0.171290 |
| Mean advection only | 90 days / 33 | 92.4487% | 1.000000 | 272.0 | 0.601831 |
| Mean advection + paired exchange | 90 days / 33 | 85.3550% | 0.994601 | 264.3 | 0.530889 |

All start with 1.090731885e20 J and spread 160.6 km. No real saved negative
anomaly or overshoot occurs in these cases. Diffusion net physical exchange sums
to about −219 J (face-cancellation roundoff); independent heat reductions differ
by O(1e5 J), only O(1e-15) relative. There is no systematic drift or rescaling.
The 90-day advection-only loss is almost entirely its −8.23646e18 J correction,
not export through the boundary. Paired transport adds physical exchange;
its net correction/up-removal is −1.59737e19 J, as accounted above.

Maximum real split-stage heat relative residual is 3.63e-14; independently checked
whole-trajectory relative residuals are below 1.6e-15. The recorded diffusion
maximum physical residual is 3.46e-11 W/m². Existing physical guards are enforced
in every B call. The first A4 observer retains exact heat ledgers but not per-B CG
summaries; unrecorded physical-residual extrema are not inferred. Intermediate
real snapshot labels are rounded to the nearest second; exact floating step
durations are in the ledgers and monthly/final endpoints are exact. All isolated
process fields/flows are time invariant, with no crossed forcing discontinuity.

## Coverage: missing data versus imposed support

Individual masks overlap; `native_masks.nc` retains them independently. A separate
first-failure attribution gives mutually exclusive causes. Source raw/derivative
stages use the nearest original MDT node within its actual latitude span; subsequent
interpolation uses the *actual retained strict positive-corner support*. Therefore
an interpolation loss can still originate in a neighbouring raw/source derivative
gap; it is not necessarily recoverable without new information.

Native global area waterfall, normalized to original active model area:

| Stage | Cells | Model wet area (million km²) | % active area |
|---|---:|---:|---:|
| Original classified ocean | 686392 | 362.877 | 159.012 |
| Extratropical centres | 511042 | 230.019 | 100.794 |
| Finite positive H | 509157 | 229.047 | 100.368 |
| All regression coefficients finite | 509157 | 229.047 | 100.368 |
| Historical initialization finite | 506921 | 228.222 | 100.007 |
| Original retained temperature domain | 506881 | 228.207 | 100.000 |
| Nearest raw MDT available within source latitude span | 351628 | 194.822 | 85.371 |
| Source geostrophic derivatives available | 336561 | 187.420 | 82.127 |
| Strict remapped geostrophic vector | 331615 | 185.000 | 81.067 |
| Mean Ekman vector also available | 331615 | 185.000 | 81.067 |
| Complete native shared faces | 321623 | 179.685 | 78.738 |
| Native MUSCL/exterior-ring core | 313474 | 175.319 | 76.825 |
| Final 0.5° applied core | — | 164.804 | 72.217 |

Original ocean exceeds 100% because the denominator excludes tropical and other
inactive temperature cells. Forty otherwise finite cells remain excluded by the
original temperature-domain restriction. They are not activated. No *additional*
Ekman loss after geostrophic filtering does not imply no Ekman gaps: its separate
mask includes the original latitude restrictions, overlapping prior exclusions.
Regional/hemisphere counts, incremental excluded area and volumes where H is
defined are retained in CSV. Unknown H volume is not assigned an invented value.

Static's source-derived mean-velocity availability and its preview MUSCL-core
layer have different support definitions. Source gaps and subsequent numerical
fringes must not be assigned the same coverage percentage merely because both
appear missing on the globe. The native/coarse masks here preserve that distinction.

The stored `circulation_valid` product flag is not identical to the applied
combined-face criterion. It requires separately differentiated S_geo and Ekman
pumping and has 321622 cells. Applied complete faces have one additional cell
at 33°S, 52.5°W, with valid geostrophic/Ekman velocity but unavailable pumping
stencil. No transport was filled: paired exchange uses its actual known faces,
not the independent pumping product. This definition discrepancy is preserved.

### Connected unsupported patches and actual boundaries

Components use cardinal ocean connectivity, cyclic longitude and no latitude
wrap. Minimal circular longitude arcs handle dateline crossing. Current-core and
source-vector components are kept separately. Thin coastal/stencil fringes can
connect otherwise distant gaps, so a component bounding rectangle is not its
missing area. Source components include:

| Source-vector gap | Area (million km²) | Geographic extent / dominant origin |
|---|---:|---|
| Large northern connected network | 20.755 | Nearly all longitudes; polar MDT limit connected to coastal gaps; dominant raw-source support |
| Mediterranean | 1.659 | 30.5–45.75°N, 5.5°W–36°E; raw MDT support, land touching |
| Baltic | 0.347 | 54–65.75°N, 10.25–30°E; raw MDT support |
| Black Sea | 0.291 | 41–47°N, 27.75–41.5°E; derivative support dominates |
| Southern high-latitude network | 14.495 | 78.25–59.25°S, nearly all longitudes; raw source/coastal support |

The actual Maximenko MDT spans only **66.5°S to 77.5°N**, at 0.5° source spacing.
It cannot provide original information beyond those limits. Coastal/enclosed-sea
source gaps and derivative/interpolation requirements further restrict coverage.
A separate 0.444 million km² coarse unsupported patch near 49.625–54.625°N,
170.625°E–172.875°W is dominated by the extra coarse stencil, showing that not all
large visible patches require a new circulation source. All patch extents, cause
area fractions and land/cutoff-touch flags are retained, not just these examples.

Six face groups are audited: internal supported, classified coastline, geographic
outer edge, missing-data boundary, supported open, and unsupported ocean. Zero
transport and unknown transport remain different. Native and coarse category masks
include zero geometric faces; the actual transport graph retains only nonzero
known faces. Report both full geometric length and resolved native wet aperture;
these are grid-model lengths, not a measured shoreline.

| Coarse nonzero open boundaries | North | South |
|---|---:|---:|
| Faces | 2356 | 2544 |
| Geometric / known wet length, km | 103101 / 103101 | 111369 / 111369 |
| Inward water transport, Sv | 216.336 | 229.967 |
| Outward water transport, Sv | 194.822 | 199.067 |
| Net outward transport, Sv | -21.513 | -30.899 |
| Paired upward / downward transport, Sv | 130.726 / 152.239 | 397.808 / 428.707 |

1 Sv=1e6 m³/s. Every nonzero open face's immediate outside neighbour has complete
known faces: **100%**. These computational boundaries sit within a conservative
support buffer, not directly on an invented zero velocity. Using the original
paint-audit geographic-fringe band, 354 northern and 471 southern open faces
are near the imposed extratropical cutoff; the others are internal source/stencil
fringes. Median distance to currently unknown-vector centres is 104.7/117.0 km;
this is a geometric distance, not a flow path, and geographic fringes can be far
from a genuine velocity-data gap.

Boundary-adjacent cells account for 10.73%/3.47% of upward and 10.57%/3.75% of
downward exchange north/south. An **offline counterfactual**, not adopted,
subtracts open-face contributions from D. Closing all these faces would change
1226/1456 upward-rate cells and raise total upward transport to 251.767/563.727 Sv;
downward totals would match those closed-domain sums. Closing artificial edges
therefore changes the physical circulation and vertical closure, not just a tracer
plot. Unknown fluxes are never inferred from these known open transports.

## What happens when a warm anomaly reaches a boundary?

| Boundary | Current behaviour | Interpretation / desirable policy |
|---|---|---|
| Classified land coast | Known zero normal water flux; no diffusion link through land | Impermeable represented coastline; resolution/mask still approximate |
| Completely inactive ocean | No temperature state or diffusion exchange; transport unknown where source/H support is unavailable | Preserve missing status; obtain data or an explicit physical boundary model |
| Active ocean missing circulation | Forcing/damping/diffusion can still act; no applied advection or paired exchange | Transport coverage limitation, not a stationary observed current |
| Artificial core outflow | Uses actual core tracer; outgoing anomalous heat leaves the advection core | It is not deposited into neighbouring active fringe by advection |
| Artificial core inflow | Prescribed face anomaly from the no-advection/no-obduction matched control, interpolated in physical time | Hypothetical source/diffusion reservoir, not actual neighbouring prognostic water or observations |
| Longitude seam | One periodic shared face, equal/opposite contributions | No physical wall or gap; preserve periodic connectivity |

```mermaid
flowchart LR
  L[Classified land] ---|Known zero normal flux| C[Advected core cell]
  C -->|One shared flux, opposite cell signs| N[Other core cell]
  C -->|Known outflow removes core anomaly heat| F[Active fringe: no advective receipt]
  R[Matched-control reservoir] -->|Prescribed inflow anomaly| C
  F -.->|Own sources and diffusion, if enabled| F
```

The present core often ends before the resolved coastline because source/stencil
support fails; an anomaly may encounter a prescribed open boundary before land.

To deposit outgoing heat into neighbouring active ocean, that neighbour must
participate in the same conservative shared-face update and a complete fixed-
volume budget. Its other required faces must be known, its A/H volume defined,
and paired vertical exchange recomputed from its actual D. A new transport-domain
and inflow policy, reconstruction support and tracer coupling require approval
and verification. Merely adding heat without water/vertical consistency is not
a physically justified repair.

## Recoverability and data strategy

| Coarse area coverage | North | South | Global |
|---|---:|---:|---:|
| Current core | 60.320% | 79.778% | 72.217% |
| Complete-native-face plus known-coarse-outer-face candidate | 66.685% | 84.032% | 77.291% |
| Outer-face-only optimistic bound | 66.698% | 84.035% | 77.298% |
| At least one required outer face unknown | 33.302% | 15.965% | 22.702% |

The first recovery candidate uses existing valid transports, with no new velocity
information. It is an eligibility bound, not validated new production support.
The unknown-face percentage includes source information and imposed active-domain/
complete-support constraints; it is not a raw-velocity missing-data percentage.
Changing the temperature domain or a face-support definition is a separate
physical/numerical decision. Retaining donor reconstruction cannot fix an unknown
physical face. The more
optimistic outer-face-only count can include unresolved internal child support
and is not equivalent to safe full-cell activation.

Native exterior-ring exclusions remove 4.365 million km² beyond complete known
native faces. Coarse rules discard another 10.516 million km² of already-supported
native-core area. Of that, 2.418 million km² is lost directly through the complete-
child rule; remaining losses arise from additional outer-face/stencil constraints.
These categories overlap the recovery candidate and must not be added to its
11.58 million km² as independent gains. Static masks retain supported-child area
lost in each coarse parent. No active temperature cell or production core changes.

### Limited withheld-MDT feasibility

Six offshore experiments withhold known 0.5°, 1.5° and 2.5° squares at 40°N,
40°W and 160°W. The deliberately simple harmonic test uses an unweighted cardinal angular-grid
Dirichlet graph, not a validated ocean-pressure constraint. It uses connected finite source
neighbours; actual hole and collar locations are independently confirmed ocean.
No true missing region is filled, and no interpolation crosses a land/unknown
boundary. Withheld height candidates, original patches, native velocities and
masks are separate from authoritative data.

| Withheld width | Atlantic velocity RMS error cm/s | Pacific velocity RMS error cm/s | Atlantic total-D RMS error % | Pacific total-D RMS error % |
|---|---:|---:|---:|---:|
| 0.5° | 0.0870 | 0.0380 | 5.54 | 4.73 |
| 1.5° | 0.7126 | 0.1231 | 21.33 | 17.80 |
| 2.5° | 0.9381 | 0.2079 | 32.34 | 23.53 |

Velocity error uses the affected patch plus derivative/interpolation support.
Face/divergence RMS uses the common supported 8° neighbourhood, including
unchanged cells. Percentages divide error RMS by reference D RMS, not pointwise
relative errors near D=0. At the largest Atlantic hole, face error RMS is
13,726 m³/s, maximum 78,893 m³/s; upward/downward exchange RMS errors are
1057/2253 m³/s with the unchanged mean Ekman component included. Smooth-looking
height, with height RMS below 1 cm, is not adequate validation of inferred exchange.

The first feasibility CSV/figure-7 inset isolates geostrophy. The supplementary
`07b_total_current_gap_sensitivity` and CSV explicitly add unchanged original
mean Ekman before taking positive/negative D. Linear D-error agrees, but up/down
errors need not, because taking positive parts is nonlinear. No reconstruction
or trajectory is rerun to make this comparison. These two offshore trials do
not validate coastal, high-latitude or large-gap filling, nor establish the old
MDT itself as observational truth.

### Alternatives: published metadata versus local arrays

No CNES-CLS22, DUACS or GLORYS candidate arrays were located under repository
raw/processed data or the recorded old circulation-source directory. Their actual
missing masks were **not** assessed. No large dataset was downloaded.

| Candidate | Published properties | Framework and uncertainty assessment |
|---|---|---|
| CNES-CLS2022 MDT | Nominal global 1/8°; 1993–2012 mean reference | Surface mean geostrophy; first choice for a source/mask comparison. Published independent validation and Arctic improvements coexist with coastal and short-scale noise limitations. Actual distributed mask/error fields require inspection. |
| DUACS absolute geostrophic velocities | Nominal global 0.25° daily, 1993 onward; product SEALEVEL_GLO_PHY_CLIMATE_L4_MY_008_057 | Request absolute geostrophic velocity, not anomaly-only fields. Surface geostrophic flow remains a layer-average approximation. Official quality documents assess mapping/velocity errors; nominal extent does not guarantee coast/ice coverage. |
| GLORYS12V1 | 1/12°, 50 levels, daily/monthly from 1993, nominal 80°S–90°N | Total reanalysis ocean currents need thickness-weighted integration to fixed H, valid-bottom handling and new consistent faces. QUID provides validation context; no local uncertainty/mask arrays were inspected. Adding the old analytical Ekman transport would risk double counting. |

Metadata sources: [AVISO MDT](https://www.aviso.altimetry.fr/en/data/products/auxiliary-products/mdt/mdt-global-cnes-cls.html),
[MDT reference-period description](https://www.aviso.altimetry.fr/en/data/products/auxiliary-products/mdt/mdt-global-cnes-cls/description.html),
[publisher data paper](https://essd.copernicus.org/articles/18/2285/2026/index.html),
[DUACS product](https://data.marine.copernicus.eu/product/SEALEVEL_GLO_PHY_CLIMATE_L4_MY_008_057/description),
[DUACS quality summary](https://documentation.marine.copernicus.eu/SQO/CMEMS-SL-SQO-008-057.pdf),
and [GLORYS product/documentation](https://data.marine.copernicus.eu/product/GLOBAL_MULTIYEAR_PHY_001_030/description),
reviewed 1–2 December 2026. These are metadata/validation sources, not newly verified
local ocean coverage.

Request a small regional CNES-CLS22 MDT subset with its masks and distributed
quality/error definitions first, including one internal gap/coastal region and a
high-latitude edge. Test source support, derivatives, known faces and D uncertainty
before authorizing global preparation. Specific initial subset bounds are the
Mediterranean (30–46°N, 6°W–37°E), Nordic/Arctic edge (65–85°N, 20°W–40°E),
and a Southern source edge (55–75°S, 70–30°W). Request documented height/mean
geostrophic fields, fill/land/ice masks and supplied quality information; verify
actual header variable names and uncertainties rather than guessing them.
The reference period differs from the old
declared Maximenko/Niiler 1992–2002 background and 1979–2025 mean winds.

For resource planning, a nominal full 1/8° global float64 field is about 33 MB;
a 0.25° field about 8.3 MB. Dense GLORYS two-component float32 velocity at 50 levels
is roughly 3.5 GB per time slice before compression/masking. These are geometric
array-size estimates, not verified download sizes. Prefer regional/monthly and
limited-depth subsets; do not acquire large archives as an implicit next step.

## Formulation and boundary decisions

| Option | Conservation / consistency | Benefit and cost |
|---|---|---|
| Existing gradient MUSCL + paired exchange | Shared-face heat budget and fixed-volume algebra close; compatible constants require matching reservoirs | Retain as verified reference. Known artificial inflow, coarse net exchange and incomplete support remain physical assumptions. |
| Explicit conservative horizontal + vertical form | Instantaneously identical when faces, D and tracer states match | Clearer integrated accounting is useful; rearrangement alone does not change physics or recover data. Joint stage quadrature/grouping would need separate numerical verification and approval. |
| Expanded support / hybrid reconstruction | Potentially sound only with complete known face/volume budgets and explicit incoming tracers | Can recover existing-data area, with greater donor-cell numerical diffusion at affected faces. Current missing-slope fallback already exists; relaxing domain support is a separate decision. |
| Improved circulation source | Rebuild known faces and vertical closure from consistent new depth-integrated flow | Required for genuinely absent source support. Needs mask, epoch, uncertainty, depth/bottom and Ekman double-counting decisions; largest implementation/data cost. |

Recommended boundary policy: retain impermeable represented land and periodic
longitude. Preserve unknown data explicitly in internal holes and high-latitude
gaps pending source/reconstruction evidence. Use a declared, sensitivity-tested
reservoir or expanded joint prognostic domain at artificial edges; neither close
every edge nor assign unknown velocity zero. Keep the extratropical boundary as
an explicit modelling choice. Any change to face transports changes D and thus
subduction/obduction; a global divergence-free projection is not a neutral heat fix.

Keep the current implementation as the verified reference. Prioritize data/support
and boundary decisions. For a future approved implementation, an explicit combined
shared-horizontal/vertical ledger and matched joint quadrature are preferable for
physical transparency; they can address the measured split mismatch, without
claiming a different instantaneous equation. This is a proposal, not a V01 change.

User approval is required before choosing a replacement circulation/depth average,
changing transport support or artificial inflow/exchange policies, filling true
source gaps, regrouping production conservative operators, or adding subsurface
anomaly memory. V01 implements none of these. It does not begin V02, S06, a
zero-initialized baseline or any new five-year run.

## Products, verification and remaining limits

Independent outputs: `runs/scientific_analysis/v01_transport_verification/`.
The [tracked configuration](../configs/v01_transport_verification.toml) and thin
[driver](../experiments/run_v01_transport_verification.py) reuse original numerical
kernels and data loading. `controlled/` and `controlled_supplement/` contain
analytic checks and retained rejection; `real/` contains full float64 trajectories,
exact duration/stage budgets and statistics; `paint/` reanalyses original movies;
`coverage/` stores independent native/coarse cause and face masks, regional
waterfalls and periodic components; `gaps/` and `diagnostic_completion/` hold
separate withheld candidates, total-current sensitivities and supported-child
losses. The root units/sign registry accompanies the immutable phase files,
including component versus total-current velocities and oriented face fluxes.
`assessment/` contains source decisions, physical summary tables and
seven figure families, with the total-current companion in family seven.
No SST-skill or Cesium assets are generated.

Use stage commands only on a new workspace with exact preserved inputs and no
V01 outputs:

```sh
OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 .venv/bin/python experiments/run_v01_transport_verification.py prepare
# Then controlled, supplement, real, paint, coverage, gaps, figures, completion.
```

For this completed evidence, verification is read-only:

```sh
OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 .venv/bin/python experiments/run_v01_transport_verification.py verify
```

Existing stage directories refuse overwrites. The initial preparation needed the
retained MDT manifest's nested SHA-256 field, corrected before scientific products
were created. No missing input was replaced. All 4,260 inventoried original
baseline, Paint Drops, S01–S05, N01–N04, source/cache, old audit and provenance
files remain unchanged, including the exact original MDT. Original kernels,
active domain, defaults and Cesium catalogue remain unchanged. Generated data
stay Git ignored and outside interactive clearing/retention.
**29 focused tests and 369 full Python tests** pass, with Ruff lint and formatting
(**221 Python files**). The existing Starlette/httpx deprecation is non-failing.
Results and check commands accompany the final verification manifest.

Mathematical closure is established for the represented model and tested kernels.
Remaining physical limits include coarse net versus native gross exchange,
source/epoch/depth-average uncertainty, unresolved coast geometry, missing
currents, imposed external tracer reservoirs, zero subsurface anomaly and lost
subducted memory. The synthetic and short real-process tests do not establish
full-ocean realism, large-gap reconstruction accuracy or multidecadal behaviour.
They provide a physical basis for a subsequent user-approved coverage/formulation
decision, without changing the production reference now.
