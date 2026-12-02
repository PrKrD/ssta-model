# V01-F — Physical circulation and boundary consistency

## Decision

**Keep CNES-CLS22 supplied velocities as the preferred independent candidate;
do not approve a new scientific baseline or replace production circulation yet.**
E3 is computationally feasible with the existing MUSCL operator and its existing
directional donor fallback. It genuinely internalizes former E1 boundaries, but
moves the unresolved exterior edge. Coastal velocity/land-mask consistency,
depth representativeness and interior geostrophic-divergence residuals remain
physical uncertainties. A small bounded V01-G preflight is justified after the
user accepts the explicit physical configuration below; V01-G is not implemented.

V01-F reuses immutable [V01](v01_transport_verification.md) and
[V01-E](v01e_modern_circulation.md) arrays. There are **zero temperature
trajectories**, no new circulation dataset, no source replacement, no E3
activation, no H/coastline/default/operator change and no Cesium publication.
The scientific target remains the geographically varying fixed late-winter layer
anomaly Θ′, not strictly SST. Observational agreement was not an acceptance test.

## 1. Continuous and actual discrete exchange

With downward-positive S_u and outward-positive horizontal volume divergence,

\[
S_u=-\nabla_h\!\cdot(H\mathbf v_g+\overline{\mathbf V}_{Ek})
=-H\nabla_h\!\cdot\mathbf v_g-\mathbf v_g\!\cdot\nabla_h H
-\nabla_h\!\cdot\overline{\mathbf V}_{Ek}.
\]

Velocity divergence requires vertical replacement even for constant H. Flow
across the fixed geographically varying layer depth changes horizontal water
transport without requiring divergent velocity. Ekman transport divergence
supplies a third signed contribution. Positive net horizontal divergence requires
upward replacement (S_u<0); convergence requires downward export (S_u>0).
These are inferred fixed-layer water budgets, not observed ventilation rates.

The principal audit uses the **same actual native shared faces** as the saved
candidates. For a wet face i→j, let L be its face length, n the outward normal
and v_n the corresponding signed component. Then

\[
F^g_{ij}=\tfrac12(H_i v_{n,i}+H_jv_{n,j})L,\quad
F^v_{ij}=\tfrac12(v_{n,i}+v_{n,j})L,
\]
\[
D_g=H_iD_v+D_H,\qquad
D_H=\sum_{j\in\mathrm{wet}}\tfrac12(H_j-H_i)v_{n,j}L.
\]

Both velocity-only and geostrophic land faces are **known zero**, so their
contribution to this remainder is zero; no velocity through land is invented.
Unknown ocean faces stay unknown. The independent neighbour expression for D_H
is checked against D_g−H_iD_v, not an unrelated differentiated H approximation.
The three saved signed exchange components are
−H_iD_v/A_i, −D_H/A_i and −D_Ek/A_i in m/s.

| Identity, all three routes and both hemispheres | Maximum absolute residual |
|---|---:|
| D_total = H D_v + D_H + D_Ek | 4.17×10⁻⁹ m³/s |
| Independent neighbour D_H versus subtraction | 2.45×10⁻⁹ m³/s |
| Sum of native-child D versus actual coarse face D | 2.80×10⁻⁹ m³/s |

Signed contributions are summed over actual active native A and AH footprints
before division by coarse area. Only after **total signed aggregation** are
B_up=max(D,0), B_down=max(−D,0) and λ=B_up/(AH) calculated. Positive parts of
the three components are never added and called obduction. No component-removal
counterfactual was substituted for the physical candidate.

Native gross exchange uses all complete native faces; coarse decomposition fields
extend over complete-native-face/known-outer-face eligibility. Their field support
is broader than the existing E1 core. Exact E1/E3 core populations are separately
evaluated in `paired_decomposition_comparisons.json`; they must not be confused
with the broader decomposition support.

## 2. What changes under CNES?

All paired statistics use **identical finite physical support for both members**,
with new support reported separately. Areas use the unchanged R=6,371,229 m
coverage convention; face lengths use R=6,371,000 m. H, mean Ekman transport,
active domain and represented coastline are unchanged.

| Common native-face population; RMS m/year | Old North | CNES North | Old South | CNES South |
|---|---:|---:|---:|---:|
| Geostrophic velocity-divergence contribution | 284.06 | 978.06 | 336.72 | 511.81 |
| Exact H-variation contribution | 595.88 | 666.36 | 396.97 | 512.42 |
| Ekman contribution | 37.52 | 37.52 | 36.28 | 36.28 |
| Total signed exchange | 645.27 | 1175.97 | 517.69 | 726.56 |

For RMS, ⟨S²⟩=Σ⟨s_i²⟩+2Σ_{i<j}⟨s_i s_j⟩. For centred variance the cross
terms are covariances. Both uncentred second-moment and centred covariance
matrices are saved, alongside signed means, mean absolute magnitude,
area-weighted p1/median/p99, extrema and their coordinates. Squared component
RMS values are not assumed independent.

Of the **increase in total squared RMS** on common native support, changes in
the velocity-divergence self term account for 90.62% North / 57.17% South,
H-variation self terms 9.20% / 40.40%, and changed cross terms 0.17% / 2.43%.
Ekman self terms are unchanged on this common support. These are an algebraic
second-moment accounting, not causal observational attribution.

Regional increased squared-RMS contributions (velocity self / H self / cross):
Gulf Stream 59.58/38.60/1.82%, Labrador–Greenland 88.24/11.94/−0.18%,
Kuroshio 74.93/24.19/0.88%, ACC 57.09/40.42/2.49%. Mean H is not adjusted;
stronger or differently directed currents cross the same H field. Newly
supported coastal/polar ocean has additional rates, separately reported rather
than assigned to common-support changes. At the particular Gulf Stream extreme,
H variation dominates even though velocity divergence explains more of the
regional increase.

## 3. Geostrophic consistency and preparation

For smooth geostrophy away from missing stencils and boundaries,
u=−g η_φ/(Rf), v=g η_λ/(Rf cosφ). Spherical velocity divergence is

\[
\nabla_h\!\cdot\mathbf v
=\frac{\partial_\lambda u+\partial_\phi(v\cos\phi)}{R\cos\phi}
=-\frac{\partial_\phi f}{Rf}\,v
=-\frac{\beta}{f}v,\qquad\beta=2\Omega\cos\phi/R.
\]

Mixed height derivatives cancel when η is sufficiently differentiable, constants
and geometry agree and ordinary geostrophy applies. This does not require
globally divergence-free velocity, and says nothing about H-gradient transport.
Discrete interpolation, different derivative/face operators, quantization,
coastal conditions and source velocity estimation can break the discrete identity.

For comparison with actual D_v/A, the beta expectation is multiplied by
(R_face/R_area)² to retain the original area convention. Safe-interior masks
require four cardinal erosion rings of source/active vectors and |latitude|<80°.
They identify stencil-safe populations, **not** demonstrated dynamical independence
from coastlines. At high latitudes four zonal cells represent a shorter distance.
Source-grid supplied/reconstructed comparisons and paired native comparisons use
common support within each stage; source and native safe populations are not
identical physical samples.

| Beta residual RMS, s⁻¹ | North | South |
|---|---:|---:|
| Supplied velocities, source common safe support | 1.63×10⁻⁷ | 1.05×10⁻⁷ |
| Reconstructed velocities, source common safe support | 1.71×10⁻⁹ | 9.05×10⁻¹⁰ |
| Supplied, native own safe support | 1.59×10⁻⁷ | 1.13×10⁻⁷ |
| Reconstructed, native own safe support | 1.31×10⁻⁷ | 9.03×10⁻⁸ |

Native supplied land-adjacent residual RMS is about 1.82×10⁻⁶ North /
1.64×10⁻⁶ South s⁻¹, much larger than its own safe-interior values. Important
residuals also remain in strong-current interiors. Region/population tables
separate Gulf Stream, Kuroshio, Labrador–Greenland, ACC and high latitudes.
Old/new coastal populations differ greatly in coverage; they are not a paired
observational comparison. Source-grid residuals already present in supplied u/v
cannot be blamed entirely on remapping or the model coastline.

Reconstructed source velocities obey the expected relation much more closely,
but this advantage largely disappears after point remapping and the different
native face-divergence operator. These results identify preparation/operator
compatibility uncertainty; they do **not** prove supplied velocities wrong or
justify choosing the route with the smaller inferred exchange. V01-E's documented
multivariate supplied geostrophic estimate remains the primary candidate.

### One bounded remapping sensitivity

The existing route is 0.125° point velocities → strict 0.25° bilinear sampling →
native H v plus unchanged Ekman shared faces → summed 0.5° outer faces. The first
step is not conservative transport remapping. Outer-face summation conserves
signed represented volume transport; it cannot recover unresolved fine-scale
velocities or vertical exchange.

One alternative was assessed only around Canadian Arctic, Gulf Stream and
Antarctic coastal extremes: strict spherical-area averaging of the four source
pixels that exactly tile each target footprint. The source/target alignment makes
the original interpolation their **unweighted** average. Thus this tests latitude
area weighting, not a wider smoothing filter. Every source corner must remain
finite, H is constant within each existing native model cell, original masks and
Ekman transport are retained, and there is no invented finer H or bathymetry.
Changes are confined to ±2° windows; statistics use central ±1° support, avoiding
the join with unchanged surrounding velocities.

| Region | Native velocity-change RMS, m/s | Native D-change RMS, m³/s | Native minimum τ point→footprint, days | E3 coarse minimum τ point→footprint, days |
|---|---:|---:|---:|---:|
| Canadian Arctic | 0.000395 | 58.96 | 0.78545→0.78462 | 1.00722→1.00683 |
| Gulf Stream | 0.0000607 | 13.55 | 2.31504→2.31472 | 3.21797→3.21778 |
| Antarctic coastal window | 0.0000618 | 63.51 | 5.77175→5.76797 | 31.23886→31.28745 |

These are window minima, not all the same exact cell or support as the four
extreme targets. Coverage is unchanged. Native/coarse face-change fields and
lambda changes are saved. The large diagnosed rates persist. No alternative is
selected because it reduces a rate, and no global reprocessing is performed.
This small sensitivity does not bound aliasing, source errors or depth/mask errors.

## 4. Exact extreme cells and coastlines

Indices below are the actual saved hemispheric arrays, not nearest guessed points.
All contributions are outward-positive 10³ m³/s; negative D means subduction.

| Case / exact row,column | H m | H D_v | D_H | D_Ek | D_total | Positive obduction τ |
|---|---:|---:|---:|---:|---:|---|
| Native Canadian, 48,1078; 78°N 90.5°W | 38.302 | 91.272 | −0.780 | 0.195 | 90.687 | 0.78545 d |
| E3 Canadian, 24,539; 78.125°N 90.375°W | 38.391 | 142.457 | −1.052 | 0.364 | 141.769 | 1.00722 d |
| E1 Gulf Stream, 108,572; 36.125°N 73.875°W | 61.507 | 131.792 | 415.022 | 5.566 | 552.379 | 3.21797 d |
| Native Antarctic, 225,1230; 76.25°S 52.5°W | 282.819 | −606.951 | 2.273 | 0.456 | −604.221 | No positive obduction |

The Canadian native cell has land immediately north, with exactly zero north
face flux. Wet-face inflow is 71,141 and outflow 161,828 m³/s, requiring upward
replacement. Its southward source velocity points **away from** the northern
land face: the one-sided H v·n L indicator there would be −153,583 m³/s
(hypothetical incoming water). Blocking that indicated inlet produces strong
outward imbalance. At E3 scale, east and south faces are remaining artificial
opens; west is internal and north remains known-zero land.

The Antarctic cell has land south and source velocity directed **toward** it.
Wet inflow is 1,042,104 versus outflow 437,882 m³/s. Its one-sided blocked-land
indicator is +673,767 m³/s. Imposing no-through-land therefore removes an indicated
outlet and leaves strong convergence/downward export. These indicators expose
source-current/coast geometry mismatch; they are **not known fluxes in land**,
valid alternative boundaries, or a prescription to allow through-land flow.
Unresolved channels and differing source/model coastlines are plausible issues,
not established bathymetric facts.

All four Gulf Stream coarse faces are shared internal faces. About **75.1%** of
its D_total is the exact H-variation term, rather than an immediate zero-land-face
effect. Sharp fronts and H gradients remain relevant away from land. Native
gross extreme rates and coarse rates differ through aggregation; native complete-
face diagnostics do not imply those cells belonged to the old native MUSCL core.

Exact source MDT, supplied/reconstructed velocity and target H/mask/face crops
are retained under `extremes/`, with face directions, neighbours and units.
Figure 2 supplies face-level budget diagrams; figure 2b separates raw source
routes. Arrows over coarse H are source velocity overlays, not invented coarse
cell-centred velocities. Arrow lengths are qualitative on longitude/latitude axes.

### Depth representativeness remains unresolved

H v_surface assumes the surface geostrophic estimate represents the full fixed
layer. Actual transport is ∫_{−H}⁰ v(z) dz; shear can change its magnitude/direction,
and a shallow bottom can invalidate the nominal layer volume. Inspected local
raw data contain ERA5 SST, mixed-layer-depth climatology, surface MDT/current
fields and two-dimensional partner H/current arrays. No local depth-resolved
velocity or bathymetric field was found in the inspected raw/processed catalogue.
This is not a machine-wide absence claim. H/MLD and a land mask do not supply
bottom depth or a velocity profile. No attenuation factor, profile, bathymetry,
H change or depth-resolved reanalysis was invented or acquired.

Depth/bottom information is needed to resolve actual layer transport definitively
in problematic coastal/strong-shear regions. It is not needed to demonstrate
the present numerical graph identities, but those identities cannot remove this
physical uncertainty.

## 5. Short rates, geography and aggregation

| Configuration / τ threshold | Cells | Wet area km² | Eligible area % | Volume 10¹² m³ | Upward Sv | Total upward % | Largest connected patch, cells |
|---|---:|---:|---:|---:|---:|---:|---:|
| E1 <3 d | 0 | 0 | 0 | 0 | 0 | 0 | 0 |
| E1 <7 d | 26 | 41,286 | 0.02095 | 5.168 | 11.393 | 1.348 | 8 |
| E1 <30 d | 914 | 1,621,435 | 0.82296 | 225.474 | 147.139 | 17.414 | 24 |
| E1 <90 d | 6481 | 11,212,961 | 5.69114 | 1718.005 | 451.207 | 53.399 | 61 |
| E3 <3 d | 7 | 3372 | 0.001595 | 0.143 | 0.812 | 0.08768 | 3 |
| E3 <7 d | 65 | 76,969 | 0.03641 | 8.229 | 18.145 | 1.959 | 8 |
| E3 <30 d | 1312 | 2,208,396 | 1.04471 | 270.175 | 182.449 | 19.694 | 25 |
| E3 <90 d | 7878 | 13,345,628 | 6.31332 | 1888.665 | 513.423 | 55.419 | 61 |

E3 North <30-day cells occupy 1.574% of its eligible area but provide 29.421%
of upward transport; South values are 0.745% and 14.080%. Their effects cannot
be dismissed from small area alone. The most extreme <3-day population is small
and fragmented (five global patches, largest three cells), while longer-threshold
patches extend into connected frontal/coastal structures and alternating bands.
It is not defensible to describe all short rates as isolated pixels or all as
physically coherent circulation.

Coarse represented-coast/artificial-open distance medians in E3 are 27.8/12.4 km
for <3 days, 139.0/64.2 km for <7 days, 292.5/168.1 km for <30 days and
512.5/313.8 km for <90 days. E1 <30-day medians are 461.7/253.8 km. Distances
are spherical centre-to-resolved-face-midpoint geometry, not water-path distance
or demonstrated dynamical influence. Coarse zero-ocean coastline classification
does not resolve all native/subgrid shoreline apertures. Hemispheric counts,
volumes, weighted distance distributions and periodic patch membership/area are
saved, including explicit empty-population results. Global distance medians are
computed from pooled cell weights, never averages of hemispheric medians.

On the **same E3 footprints**, native gross upward exchange is **1279.37 Sv**,
while coarse net upward is **926.44 Sv**: **352.93 Sv** in each direction cancels
under aggregation. Cancellation is 77.66 Sv in the established North Atlantic
region, 12.93 Gulf Stream, 50.82 Labrador–Greenland, 14.70 Kuroshio and 121.88 ACC.
Regions overlap and must not be added as disjoint partitions. Signed native sums
still reproduce coarse divergence to roundoff. Native gross and coarse net are
different unresolved-mixing approximations; a gross closure would require
consistent unresolved horizontal/tracer transfers and cannot simply replace λ.

## 6. E3 graph feasibility and boundary transitions

E3 retains 92.630% eligibility with the exact saved masks and faces. Verification
recomputes complete active-native-child face support, checks known coarse outer
faces and positive A H, and constructs the existing graph without inventing any
transport. A physical land face stays zero; a genuinely unknown ocean face stays
NaN and is rejected if it touches a proposed advected cell.

**No new hybrid scheme is needed.** `MaskedMUSCL` sets the x/y slope to zero
when either directional neighbour is absent. Internal donor traces therefore
fall back in that direction; current open faces use cell outflow/prescribed
inflow. E3 North has 2120 cells without an x slope, 4285 without a y slope and
1516 without either; South has 830/1821/542. This is existing functionality,
not equivalent to treating unknown physical faces as supported.

| Transition | Faces | Wet length km | New absolute transport Sv |
|---|---:|---:|---:|
| Reference→E1, old open becomes internal | 3983 | 167,133 | 871.68 |
| Reference→E1, previously unknown becomes internal | 41,346 | 1,538,531 | 2937.11 |
| E1→E3, old open becomes internal | **7696** | **288,670** | **1017.46** |
| E1→E3, known unapplied becomes internal | 10,797 | 476,448 | 1501.04 |
| E1→E3, known unapplied becomes new open | **9077** | **331,407** | **967.33** |

These are oriented computational-face graph categories, not independent net
basin transports or mutually additive circulation totals. E1→E3 creates no
previously unknown transport and turns no existing internal face into an open.
All E1 opens internalize, but 9077 new outer faces remain: the boundary moves.
Regional old-open internalizations/new outer faces are Gulf Stream 79/75,
Labrador–Greenland 382/360, Kuroshio 224/248, ACC 497/346, Canadian Arctic 356/828.
All transition directions, including losses under source replacement, have
separate masks, signed/absolute transport and regional tables.

For an internal face use a single reconstructed trace and heat flux
ρc_p F Θ_f with equal/opposite updates. With Θ_b=0,

\[
\mathcal V_i\dot\Theta'_i=-\sum_fF_{if}\Theta'_f
+B_{up,i}\Theta'_b-B_{down,i}\Theta'_i.
\]

This is instantaneously identical to the existing gradient-form advection plus
paired obduction. Removing its divergence correction while keeping the same
obduction term would be inconsistent. E3 graph audits verify internal cancellation,
water continuity, zero-state preservation, matching horizontal/vertical constant
reservoir behaviour, the expected relaxation with a zero subsurface anomaly,
and explicit external/downward heat transfer. These are instantaneous synthetic
RHS calculations, not real-grid temperature trajectories. Largest absolute heat-
ledger residual is 1.30e-7 K m³/s and every relative check is below the 1e-12
scale-aware bound. No demand for conserved layer heat is made when it leaves
downward or through an external edge.

Finite CN/ABA stages still evaluate different tracer states: retain actual
advection/exchange quadratures as established in V01. An explicit conservative
notation does not create different instantaneous physics or eliminate that split
quadrature difference. Existing spatial operators suffice for the proposed graph;
regrouping time operators would be a separate numerical change, not a V01-F fix.

### Remaining boundary policies

| Policy | Accounting and implementation consequence |
|---|---|
| Matched prescribed inflow; model outflow | Retains a declared external reservoir with explicit signed heat ledger and paired water balance. It is not prognostic transfer to neighbouring full-active fringe. Keep as the initial controlled comparison at genuinely unresolved outer edges. |
| Read prognostic fringe temperature for inflow only | Creates feedback, but remains one-way bookkeeping unless the fringe receives the opposite face heat and complete corresponding volume/exchange budget. Do not call this conservative coupling by itself. |
| Expand to complete-known-face cells | E3 permits two-way prognostic shared flux through all former E1 opens, with paired exchange recomputed from actual faces. Surface/diffusion remain on the original active domain; new outer edges still need a declared reservoir. |
| Explicit unresolved external reservoir at real data/domain limits | Honest about missing currents and imposed extratropical/high-latitude limits. Requires declared tracer inflow and signed outgoing/vertical ledgers; it does not supply missing interior velocities. |

Diffusion remains an independent conservative exchange over the unchanged active
temperature domain. It can cross an advection-core/fringe boundary without making
the open advective transport prognostically two-way. Do not deposit exported heat
into unsupported cells without defining their entire water/heat budget; do not
close artificial faces or replace missing velocities with zero.

## 7. Numerical implications and proposed V01-G specification

At the three-day maximum, A half-stages last at most 1.5 days. Actual monthly
subdivision can be shorter (e.g. 28/10=2.8 days for B). With CFL 0.25:

| Graph | North A-half substeps | South A-half substeps | Maximum dt λ North / South |
|---|---:|---:|---|
| Reference | 15 | 15 | 0.309 / 0.317 |
| E1 | 32 | 29 | 0.932 / 0.984 |
| E3 | 32 | 35 | 2.978 / 1.309 |

The SSP-RK2 driver uses a global maximum rate per hemispheric A stage; these are
offline worst-case counts, not measured runtime. Per-cell subcycling requirements
and area-weighted distributions are saved. CG rtol remains 1e-14; no new CG solves
or solver acceptance claims are made.

Scalar relaxation has R_CN=(1−dtλ/2)/(1+dtλ/2), which becomes negative for
dtλ>2. **One E3 northern cell**, the Canadian coarse extreme, has that risk at
three days: 321.36 km², dtλ=2.978 and R≈−0.197. E1 has no scalar-relaxation
sign reversal. Even at February's 2.8-day B interval the E3 cell crosses two.
This is a ringing preflight concern, not instability or proof CN/ABA is unsuitable.

Original diffusion conductances/masses and surface damping were reused without
integration. Maximum local dt times (diffusion diagonal + relaxation + damping)
is 3.18/1.20 Reference North/South, 14.07/4.10 E1 and 19.70/4.28 E3. These
are **local diagonal estimates, not coupled eigenvalues or actual modal
amplifications**. Advection, diffusion coupling and forcing can change the observed
response. No solver replacement, clipping, damping fit or tolerance relaxation is
authorized by these estimates.

Recommended **conditional, opt-in V01-G preflight specification**, not implemented:

1. Source: exact supplied CNES-CLS22 u/v, with preserved H, original mean Ekman,
   constants, coastline, active domain, tropics and polar treatment. Preserve
   reconstructed velocities as diagnostics, not a newly selected tuned source.
2. Support: exact E3 complete-native-face/known-coarse-outer-face mask; unchanged
   existing MUSCL directional fallback. All internal faces update both prognostic
   cells using one trace. Do not add unsupported fringe cells or unknown faces.
3. Boundary: retain parameter-matched float64 prescribed control inflow with the
   existing physical-time interpolation and model outflow on remaining known opens.
   Record these as external reservoirs. No fringe-temperature substitution or
   through-land flow. Any alternative boundary model requires separate approval.
4. Vertical closure: net **coarse actual total-face divergence**, B_up/B_down as
   above, zero incoming subsurface anomaly. Retain actual split-stage ledgers;
   do not substitute native gross exchange or independently differentiated pumping.
5. Numerics: existing CN/ABA, CFL 0.25, CG rtol 1e-14 and unchanged physical guards.
   Before any zero-initialized baseline, run at most one real-calendar month of
   bounded 3-day versus 1-day preflight, with consistent controls. Include the
   Canadian/Gulf/Antarctic risk cells and localized signed perturbations using
   existing monitoring; retain zero RHS checks separately. Report RMS, p99,
   **maximum local differences and locations**, budgets, extrema, roughness and
   oscillation persistence. Reuse N02's declared accuracy criteria. Only if needed,
   one bounded finer check diagnoses an unresolved result; do not reopen its matrix.

Production adoption and a new baseline remain conditional on user acceptance of
surface-through-H/depth uncertainty, interpretation of geostrophic residuals,
coastal-mask consistency and the declared remaining reservoirs, plus passing
the bounded numerical gate. Depth-resolved/bottom information is necessary for
definitive physical transport validation in suspect areas. It is not silently
required or acquired merely to test an opt-in numerical configuration.

## 8. Products and verification

Outputs: `runs/scientific_analysis/v01f_circulation_consistency/`. No complete
candidate datasets are duplicated. Float64 decomposition/cancellation fields,
mask/risk maps, source/target extreme crops, face budgets, paired statistics,
boundary transitions, patch tables and bounded sensitivity crops are independent.
Five figure families cover decomposition, coastal/extreme cells, aggregation/
preparation, boundary transitions and physical/numerical risk. Shared scales and
explicit display limits retain missing values/physical zeros; saved fields are
never clipped. There are no ERA5 skill figures or Cesium assets.

Use the [configuration](../configs/v01f_circulation_consistency.toml) and
[thin driver](../experiments/assess_v01f_circulation_consistency.py). Fresh-output
stages are prepare, analyse, completion, figures; existing output verification is
read-only:

```sh
OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 .venv/bin/python experiments/assess_v01f_circulation_consistency.py verify
```

The primary execution record predates the optional regional footprint test;
the supplement records the later decision and execution explicitly. Neither
record is rewritten. The exact principal numerical-analysis source snapshot is
retained against its execution hash; final source fingerprints additionally cover
diagnostics, unit metadata, figures and stronger verification. A missing diagnostic
import was corrected before that supplementary stage wrote any product; previous
fields were not regenerated. All stages refuse output overwrites.

Read-only integrity checks confirm **5,366 protected original files unchanged**,
including all V01/V01-E candidates/evidence, raw sources, earlier scientific
products, caches/provenance and existing tracked code/configuration/documentation.
All existing production files remain unchanged. New controlled tests verify
spherical geostrophic signs, the exact H remainder, covariance cancellation,
aggregation before positive parts, existing graph fallback/heat accounting and
strict footprint averaging. **19 focused tests and 381 full Python tests pass**;
Ruff lint/format pass (232 Python files). One existing Starlette/httpx deprecation
is non-failing. No frontend changes require browser/frontend checks.
