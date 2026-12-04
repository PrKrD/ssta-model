# V03-E — Transport-support and artificial boundary diagnosis

**The sharp-interface limitation is predominantly local under κ=1000 m²/s
for the evaluated statistics.** Removing boundary-adjacent observational
footprints does not repair the variance deficit, excessive local persistence,
EOF concentration or spatial coherence. Retain annual24 with κ=1000 as the
candidate; V03-D remains a zero-diffusion limiting case. The reservoir carries
substantial anomalous heat exchange, and its indirect global causal influence
cannot be isolated by this offline analysis.

This bounded diagnosis uses accepted V03-B2 and V03-D full/control trajectories,
actual monthly integrated increments and existing CNES/E3 geometry. There are
**zero new integrations**, no regenerated circulation/forcing/observational
products, no altered physical parameters and no change to the primary O02 mask.
[V02-R](v02r_fixed_layer_baseline.md) remains the original accepted reference.

## Evidence and definitions

Inputs and interpretation follow [V03-D](v03d_zero_diffusion.md),
[V03-C](v03c_temperature_variability_budget.md),
[V03-B2](v03b2_expanded_annual_forcing.md),
[V01-E](v01e_modern_circulation.md),
[V01-F](v01f_circulation_consistency.md),
[V01-G](v01g_expanded_cnes_transport.md),
[O02](o02_statistical_evaluation.md), [O01-T](o01t_argo_potential_temperature.md)
and [notation](notation.md). Original execution sources, accepted-month recovery
paths and immutable fingerprints are retained by reference. The read-only V03-D
verification succeeded before processing. The analysis loads its authoritative
full-precision trajectories and physical ledgers; it does not restart runners.

Statistics exclude initialization and use 60 completed monthly endpoints.
Histories retain all 61 states. Temperature differences are K, local temporal
variances K², area m², volume m³, transport m³/s and anomalous heat exchange J.
Population normalization is 1/N. Native pair weights are products of original
physical cell areas. Identical pairs and weights are used across all four
trajectories. Distance bins are 0–25, 25–50, 50–75, 75–100, 100–150 and
150–200 km; empty bins remain empty. Regions and pair-mean H bins follow O02.
Thresholds 0.5/1/2 K are descriptive, not numerical acceptance criteria.

For a pair difference d, RMS² = E_pair[mean_time(d)²] +
E_pair[var_time(d)]. This separates persistent spatial mean contrasts from
fluctuations. It is not a dynamical process-variance decomposition. Native
interface signs are unsupported minus supported; absolute statistics do not
depend on orientation. Affected physical area is the union of cells touching
exceeding pairs, not the product-area pair weight used for roughness.

## Geography and transport support

The two original 141×720 hemispheric arrays contain 129,365 active temperature
cells: 60,172 north and 69,193 south. Their physical area is 228.2071 million
km² and volume 2.883814×10¹⁶ m³. The supported core occupies 92.6302% of active
area; unsupported prognostic cells occupy 7.3698%.

| Mutually exclusive cell class | Cells | Area, million km² | Volume, 10¹⁵ m³ |
|---|---:|---:|---:|
| Unsupported, not support-adjacent | 12,178 | 6.940679 | 0.443169 |
| Unsupported, support-adjacent | 6,630 | 9.877825 | 0.775917 |
| Supported, adjacent to actual open | 6,872 | 10.677090 | 0.879540 |
| Supported, closed adjacency only | 5 | 0.001761 | 0.000081 |
| Supported, nonadjacent, <100 km from open | 9,981 | 14.387439 | 1.384014 |
| Supported, nonadjacent, ≥100 km from open | 93,699 | 186.322270 | 25.355418 |

Distance is saved great-circle distance to an actual open face, not ocean-path
distance or proof of dynamical insulation. Both sides of geographical support
adjacency occupy approximately 9.008% of active area.

There are **9,077 actual nonzero artificial open faces**: 6,460 north and 2,617
south. Their geometric length is 343,780 km; known native wet aperture is
331,407 km. There are another **52 geographical support adjacencies with zero
transport** (45 north, 7 south), geometric length 1,139 km, all with zero known
native wet aperture. These are not open reservoirs: coarse geographical
adjacency can bridge native land separation.

The inventory distinguishes 6,844 represented physical-coast faces, length
243,054 km, from 809 active/inactive wet edges, geometric length 32,781 km and
zero known wet aperture. Native represented ERA5 land edges number 13,959 with
243,027 km length. These are mask-resolution coast measures, not true coastline
lengths. Physical land is determined from the original ocean mask, never inferred
from missing circulation. Partially wet coarse cells can contain unresolved
coasts. The tropical array edges (498 north/553 south) and shared north-polar
thermal degree of freedom are listed separately; independent pole texture pairs
are excluded. No absent across-array transport is invented.

Face lengths use the existing 6,371,000 m transport radius; physical areas retain
the original 6,371,229 m geometry. Native aperture calculations reuse saved
native masks, finite faces and mapping. Transport construction is inspected
without evaluating or advancing the dynamical RHS. Regional/H inventories,
face indices, classifications and lengths are saved in compact JSON/NetCDF.

## Native adjacent contrasts

SS means supported–supported, UU unsupported–unsupported, and interface includes
actual opens plus closed support adjacency. There are respectively 216,182,
27,267 and 9,129 retained native pairs.

| Trajectory | Interface RMS / p99 / max K | SS RMS / p99 / max K | UU RMS / p99 / max K |
|---|---:|---:|---:|
| B2 full, κ=1000 | 0.04053 / 0.15769 / 1.48999 | 0.02354 / 0.08126 / 1.46269 | 0.03287 / 0.12839 / 1.06494 |
| B2 control | 0.03739 / 0.14323 / 1.02006 | 0.02621 / 0.09042 / 1.42793 | 0.03429 / 0.13331 / 1.20779 |
| D full, κ=0 | 0.15634 / 0.60616 / 5.26582 | 0.03960 / 0.13865 / 2.34643 | 0.13550 / 0.53236 / 7.65729 |
| D control | 0.15391 / 0.61149 / 3.99488 | 0.06522 / 0.22767 / 4.49493 | 0.13550 / 0.53236 / 7.65729 |

The B2 full interface median absolute contrast is 0.01219 K and p95 is
0.07366 K. Persistent mean contrasts account for 10.51% of its interface mean
square; 89.49% comes from temporal fluctuations. For D full these shares are
21.70% and 78.30%. Interface difference variance rises from 0.001470 to
0.019139 K², and mean local contrast lag1 from 0.5275 to 0.8118.

Interfaces supply **7.90% of B2 full pair-weighted roughness**, versus 85.14%
SS and 6.95% UU. For D full the shares become 24.66%, 50.55% and 24.78%.
Severe contrasts are enriched at interfaces but **are not confined to them**:
D's largest UU contrast exceeds its largest interface contrast, and the same UU
trajectory exists in its control. Of D full pair-time events above 2 K,
48.13% of weighted occurrence is interface, 45.30% UU and 6.57% SS. No B2
full pair exceeds 2 K. These percentages are pair-weighted occurrences, not
fractions of ocean area.

For B2 full, interfaces above 1 K touch **0.0002015% of active area in the
mean month and 0.004030% at any saved month**. No interface exceeds 1 K in
30 of 60 months; the maximum occurrence is 3/60. For D full, corresponding
areas are 0.02975%, 0.27734% and 0.004469% persistently affected; the most
persistent interface exceeds 1 K in 38/60 months. B2's interface-above-0.5-K
area is 0.002901% monthly mean/0.06979% ever. Monthly endpoints cannot exclude
short-lived within-month extremes.

The B2 full support-adjacent cells on both sides contribute 10.86% of native
area-weighted local temperature variance on about 9.008% of area. Supported
cells ≥100 km away supply 78.26% of variance. Sharp boundary cells do not
dominate the global variance measure.

| Interface RMS K | B2 full | D full |
|---|---:|---:|
| North Atlantic | 0.05130 | 0.21514 |
| North Pacific | 0.04786 | 0.17647 |
| South Atlantic | 0.03919 | 0.12140 |
| Southern Indian Ocean | 0.03636 | 0.15308 |
| Pair-mean H <50 m | 0.05506 | 0.19779 |
| H 50–150 m | 0.03266 | 0.13100 |
| H ≥150 m | 0.02604 | 0.16352 |

For native interface distances 0–25/25–50/50–75 km, B2 RMS is
0.01256/0.04462/0.04020 K and D is 0.09023/0.19782/0.14479 K. Full
class-specific distance/region/H tables include both controls. Depth, frontal
geography and support are correlated; these descriptive strata do not isolate
causation or equate all physically real fronts with artifacts.

## Gulf Stream: March 1983

The fixed centre is 35.625°N, 75.375°W, original flat index 79049,
H=31.850003 m. It is an **unsupported prognostic temperature cell**. At the end
of March (1 April 1983), temperatures are 1.629744 K B2 full, 3.787264 K B2
control and 5.982437 K in both D full/control.

| Actual March increment, K | B2 full | B2 control | D full/control |
|---|---:|---:|---:|
| Turbulent atmosphere | +0.553479 | +0.553479 | +0.553479 |
| Anomalous Ekman heating | +1.763452 | +1.763452 | +1.763452 |
| Surface damping | −0.531713 | −1.232439 | −1.914186 |
| Horizontal diffusion | −1.714241 | −0.934357 | 0 |
| Mean advection / paired exchange | 0 / 0 | 0 / 0 | 0 / 0 |

State-update residuals here are about 10⁻¹⁴ K; polar projection is zero at this
cell. The retained histories use actual integrated increments, not snapshot
tendencies. Across all 60 intervals, common turbulent/Ekman increments total
+0.820645/+11.307417 K. B2 full cumulative damping/diffusion are
−1.098411/−10.309593 K, B2 control −4.360831/−6.320579 K, and D
−9.891584/~0 K. Final temperatures are 0.720058, 1.446653 and 2.236478 K.
The histories therefore show sustained source excitation and different removal,
not a single anomalous March step.

In κ=0, unsupported full/control cells share zero initialization, forcing, H,
damping and the same diagonal CN recurrence: they have no advection, paired
exchange or physical diffusion. Their maximum difference over the complete
unsupported domain is 7.55×10⁻¹⁵ K. This agreement is physical/operator evidence;
a lag estimate of their roundoff difference has no meaningful persistence.
For κ=1000, diffusion communicates different surrounding supported states and
changes subsequent damping; unsupported full/control differ by up to 2.164724 K.

The east supported neighbour (35.625°N, 74.875°W) receives artificial inflow,
with outward-supported transport −120,591 m³/s. Its end-March temperature is
0.797235 K B2 / 1.171067 K D. North and south supported neighbours have
outward transports +101,458 and +82,297 m³/s: they are **outflows**, not
reservoir-heated cells. Their temperatures are 2.416967/2.344474 K north and
0.508396/0.716620 K south (B2/D). West is unsupported and has no artificial
advective open with the centre. Opens act on supported cells and the independent
external reservoir; they do not debit or credit the centre prognostic cell.

The inflow temperature is G(t)=linear_time[½(C_supported+C_unsupported)], using
the existing physical-time control interpolation. East-face end-March G is
3.872291 K B2 / 7.163853 K D. Even when D's unsupported T equals its control,
G differs from it by 1.181417 K because G also averages the supported control.
**The actual unsupported temperature and prescribed external reservoir are not
interchangeable.** Reservoir values at north/south outflows are unused and do
not establish applied temperature discontinuities. Physical fronts and genuine
inflow differences need not satisfy temperature continuity across every face.

Five additional cases follow the predeclared deterministic rule: highest D-full
RMS interface in each of four O02 basins, ≥500 km from prior cases, plus the
highest eligible zero-flux adjacency. Their D RMS values are 1.64480 K North
Atlantic, 1.46120 K North Pacific, 0.81237 K South Atlantic, 0.95058 K Southern
Indian and 0.20465 K closed adjacency. The last has zero known wet aperture and
cannot be attributed to an open reservoir. Six compact case files retain centre
and surrounding H, masks, full state/increment histories and touching-face
reservoir/transport values. This is not an exhaustive catalogue.

## Artificial reservoir and saved heat exchanges

There are 4,374 inflows carrying 496.286 Sv and 4,703 outflows carrying
471.049 Sv under the original face orientation. Their imbalance is part of the
existing circulation/paired-exchange geometry, not a newly imposed condition.
For inflow, the prescribed linear control endpoints and saved uniform RK timing
allow independent exact signed integration and exact discrete absolute input.
The latter includes the small correction when a linear prescribed anomaly
crosses zero within a substep. Monthly/hemispheric signed inputs agree with the
saved ledgers at rtol=10⁻¹¹, atol=10⁵ J; contiguous stage coverage is checked.

| Five-year anomalous exchange, J | B2 κ=1000 | D κ=0 |
|---|---:|---:|
| Signed prescribed inflow | −3.255060×10²¹ | +2.781783×10²⁰ |
| Absolute prescribed inflow, actual RK sampling | 6.505817×10²² | 8.274038×10²² |
| Saved signed outward export | −1.800525×10²¹ | −1.269031×10²⁰ |

Signed export follows the original outward anomaly convention: a negative value
can export negative anomaly. Gross absolute input and signed cancellation must
not be conflated. Exact absolute prognostic outflow is unavailable from monthly
retention; only its lower bound, absolute total signed export, is available.
No unavailable within-month outflow is reconstructed from monthly means.

Across inflow faces, volume-flux-weighted endpoint RMS G−supported T is
0.06174/0.12666 K (B2/D); p99 is 0.22426/0.49379 K and maxima
3.07506/5.99279 K. G−unsupported T RMS is 0.07028/0.13247 K and maxima
2.31897/1.99744 K. Generic saved pair-summary keys in this reservoir table
use |F| weights, not physical-area products. The large gross exchanges show a
thermodynamically active reservoir, but do not establish erroneous exchange or
its counterfactual contribution to global variance. Outflow reservoir mismatch
statistics concern an unused hypothetical G and must not be interpreted as
applied outflow forcing.

## Common-footprint observational context and exclusion sensitivity

All model and original O01-T Argo fields use the original O02 linear volume
operator, 22,052 common finite footprints and 43,023 identical cardinal pairs.
There are 1,977 resolved pairs connected by native support interfaces, 2,087
boundary-touching footprints, and 1,162 footprints containing an interface
internally. Positive overlaps on both sides are required; there is no missing
observation interpolation or one-sided comparison.

| Same resolved interface pairs | RMS K | p99 absolute K | Maximum absolute K |
|---|---:|---:|---:|
| B2 full | 0.04658 | 0.18576 | 1.16232 |
| B2 control | 0.04884 | 0.19267 | 1.19073 |
| D full | 0.09040 | 0.34770 | 2.02482 |
| D control | 0.10490 | 0.40593 | 2.53331 |
| Argo A | 0.19199 | 0.75276 | 3.69562 |
| Argo B | 0.20339 | 0.79318 | 3.74516 |

These are aggregated 1° footprint comparisons, **not** native 0.5° model versus
1° observations. Argo is noncoeval (2008–13/2013–18 versus 1979–84), smoothed
and subject to mapped-field/source-convention qualifications retained in O01-T,
including its flagged sub-freezing mapped temperature. Fixed H and frontal
geography affect footprint contrasts. Observed extremes are not validation of
the March 1983 event or proof that an artificial interface is physically correct.

The original primary area is 191.6188 million km². Excluding every adjacent
footprint retains 19,965 footprints and 175.8692 million km². A stricter fully
supported ≥100 km sensitivity retains 18,598 and 163.3597 million km². Each
sensitivity applies the identical selection to all models and observations;
the primary evaluation remains unchanged.

| Trajectory | Primary variance K² | Exclude-adjacent variance K² | Primary → exclude local lag1 | Primary → exclude EOF5 |
|---|---:|---:|---:|---:|
| B2 full | 0.044641 | 0.043845 | 0.8093 → 0.8102 | 73.74% → 74.18% |
| B2 control | 0.066271 | 0.065707 | 0.8529 → 0.8551 | 80.68% → 81.46% |
| D full | 0.048167 | 0.046666 | 0.8115 → 0.8117 | 73.93% → 74.13% |
| D control | 0.074285 | 0.072663 | 0.8581 → 0.8597 | 81.85% → 82.55% |
| Argo A | 0.181189 | 0.186164 | 0.5759 → 0.5720 | 35.94% → 35.55% |
| Argo B | 0.221601 | 0.227891 | 0.5959 → 0.5919 | 38.16% → 37.63% |

B2 full supplies 24.64%/20.14% of Argo A/B variance on the primary support,
23.55%/19.24% after exclusion and 22.71%/18.55% in the stricter interior.
North Atlantic 400–800 km coherence remains excessive: B2/A/B is
0.755/0.461/0.484 primary and 0.785/0.412/0.446 after exclusion. Thus removing
the directly affected geography does not reverse the existing scientific
conclusions. Mask sensitivities are descriptive; they are not a dynamical
counterfactual or causal removal of reservoir influence propagated downstream.

## Decision, limits and next action

Under κ=1000, direct sharp-interface contamination is geographically small and
statistically insufficient to explain the global variance deficit. Diffusion
limits endpoint contrasts effectively in this evaluated sense, without proving
that all individual coastal values or reservoir exchanges are physically valid.
Under κ=0, strong contrasts arise at interfaces and among unsupported cells,
with persistent source/H structure and absent smoothing also relevant.

The existing controls jointly change transport, paired exchange and artificial
boundary treatment; they cannot isolate these effects individually. Saved
monthly evidence cannot determine exact face/time absolute outflow, resolve
unsaved extremes or establish the global causal effect of replacing the
reservoir. Those limitations remain explicit rather than prompting new runs.

**One subsequent action:** retain annual24/κ=1000, document this local limitation
and move on to the remaining surface-exchange/subsurface-memory investigations.
No boundary correction, support filling, reservoir redesign or additional
experiment is implemented or authorized by this diagnosis.

## Products, verification and retention

Products are in
[`runs/scientific_analysis/v03e_transport_boundary_diagnosis/`](../runs/scientific_analysis/v03e_transport_boundary_diagnosis/).
They include compact support maps/face classifications, pair and area summaries,
regional/H tables, six selected case histories, reservoir evidence and common-mask
sensitivities. Three figure families show support/contrast statistics, Gulf
histories/signed inflow, and evaluation-mask sensitivity (PNG/PDF, inspected).
No raw data, geometry, existing trajectories or forcing cubes are duplicated.

Preflight estimated ≤85 MB, 120–480 s and 2.5 GB peak memory, with 34.31 GB
free. The one offline analysis took **74.565 s** and retained **15,438,019 bytes
before final sealing**; publication source archives and logs remain below the
100 MB cap. Follow [M01](m01_storage_cleanup_completion.md): compact retained
evidence, immutable execution archives and no retroactive deletion.

Focused verification covers face/land/open classification, unknown-flux rejection,
fixed-mean versus fluctuating contrasts, exact prescribed absolute RK input,
reservoir/control distinction and symmetric observation overlap mapping, alongside
existing variability tests. The focused suite passes 21 tests. Final Ruff lint
and formatting checks and saved read-only preservation verification are recorded
in `software_verification.json` and finalization logs. Finalization seals the
report, code, source archives, diagnostics and acceptance without changing any
historical manifests. It verifies 21,079 inherited preservation records and
recursively invokes the existing V03-D/C/B2 integrity chain, including protected
scientific inputs, earlier products and unchanged globetest evidence. Acceptance
requires all those checks to succeed; failures are not waived. Generated products
remain Git ignored; publication uses only explicit source/test/report paths.
