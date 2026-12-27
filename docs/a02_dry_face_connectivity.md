# A02 — dry-face connectivity and MUSCL reconstruction, 2026-12-28

**F10 confirmed.** Three northern E3 pathways use an anomaly across a dry
interface. Changing only slope eligibility changed 27 of 36 sampled traces.
The six directly affected cells lie outside O02 and Q3. The global signal
is small, but the local tendency difference is large relative to advection
there. This audit does not measure accumulated trajectory error.

## What was checked

The starting point was clean main `adacda0cfccb82c1c9f037aedf5de299646e9ab6`,
after [A01](a01_historical_result_identity.md) and [A01b](a01b_case_selection_cache_correction.md).
F11 stays resolved. Neither the loaders nor v2 cache protocol changed.
The supplied independent audit (SHA-256 in the [register](a01_findings.json)),
F10, H3 and Appendix 1 Test 2, examined ca3933a. Git comparisons show no
change in the two physics operators or RK advance from V04-B publication
85fcf48 through that revision and A01b. Publication alone is not execution proof.

For each selected B0 month and hemisphere the sealed execution record agrees
with the B production archive and live Python for masked and base advection,
preview aggregation, circulation selection, paired exchange, historical
transport, acceleration wrapper, monthly inflow and fixed-layer runner.
The historical context loads C, selection passes that kernel to the E3 grid
and the monthly diagnostic grid inherits it. The B production Python archive
does **not** independently seal the loaded binary or C source. The C file
(SHA-256 `92f26c7d891a7881a17b601fad6ba424808d1da49f3efbd80702be5cf4ae4226`)
is identical at all three Git revisions. A02 compiled it in isolation,
not from the historical cache. The defect is in the authenticated Python
slope masks shared by both backends; backend agreement does not validate them.

[Native support](../src/ssta_model/physics/masked_advection.py) uses a cyclic
0.25° grid. East and south transports are face length times the mean of
adjacent H u and −H v respectively. Land zeros and unavailable-ocean NaNs
are distinct. [Block aggregation](../src/ssta_model/data/preview.py) preserves
the single polar row, active area and volume, and sums child transports
before taking signs. E3 uses all active children face-supported and all
outer faces finite, not the stricter preview core. The supplied CNES vectors
already include mean Ekman transport in the saved faces. No velocities
were re-estimated. See [V01](v01_transport_verification.md),
[V01-E](v01e_modern_circulation.md), [V01-F](v01f_circulation_consistency.md),
[V01-G](v01g_expanded_cnes_transport.md) and [V03-E](v03e_transport_boundary_diagnosis.md).

The [runner](../experiments/a02.py) verifies the pinned B integrity manifest,
external-input mapping, state index, monthly execution selections, candidate
provenance and individual files. It rebuilds both grids from the original
supplied native fields. Mappings match the B-bound preview arrays. Coordinates,
H, area, active and E3 masks, signed transports, packed divergence, upward
and downward exchange, relaxation rates and both runtime geometry identities
match exactly. The frozen L inputs and A01 evidence bind the O01 weights,
O02 common grid and Q3 matched product. Q3 positive-overlap node sets were
independently checked against the original mapping for both subsets.

## Wall test and isolated correction

The packed graph drops known zero fluxes, but tests only for core IDs on
both sides when admitting a slope. Thus land need not carry any flux for
a disconnected anomaly to affect the *opposite* trace. For same-sign
differences a,b, MC uses sign(a) times min(2|a|,2|b|,|a+b|/2); otherwise
zero. Both [NumPy](../src/ssta_model/physics/masked_advection.py) and
[C](../src/ssta_model/physics/muscl_kernel.c) use the donor plus or minus
half that slope internally. External outflow uses donor value, inflow the
prescribed reservoir.

The [audit-only reference](../src/ssta_model/analysis/dry_face.py) counts
cardinal pairs of ocean children crossing each block edge using native
mapping IDs, wrapping longitude only. For each axis intersect existing
eligibility with **at least one connected wet pair on each side**. Otherwise
zero that axis alone. The V03-E supported wet-length calculation independently
agrees on all known faces. Unknown supported-face data must fail, not become
land. No change to grid membership, signs, transport, paired exchange,
boundary conditions, CFL, RK stages or orthogonal slopes. This is donor-cell
(first-order face accuracy) locally instead of nominal smooth second-order
reconstruction; it does not resolve separate water bodies inside a block.

The exact external geometry uses eight rows 45°N − 0.25° × row, 1,440
longitudes, dry column 5 only, H 100 m, u 0.1 m/s, v 0, spherical cell areas
and factor two. All coarse columns initially zero except column 2 (west)
and column 4 (+1 K). Row 1 column 3 sees zero western transport and
+555,974.633 m³/s east. Six-hour SSP-RK2, CFL 0.25:

| Rule; west K | Eligible | a,b K | MC K | East K | Initial K/s | Final donor K | Signed residual K m³ | Relative |
|---|---|---|---:|---:|---:|---:|---:|---:|
| Original −1 | yes | 1,1 | 1 | 0.5 | −1.258097e−6 | −0.0262517983 | +1.1444e−5 | 1.625e−16 |
| Original +1 | yes | −1,1 | 0 | 0 | 0 | 0 | +2.2888e−5 | 3.295e−16 |
| Reference −1 | no | 1,1 | 0 | 0 | 0 | 0 | +3.8147e−6 | 5.492e−17 |
| Reference +1 | no | −1,1 | 0 | 0 | 0 | 0 | +2.2888e−5 | 3.295e−16 |

Residual is content change plus outward export minus divergence correction.
Both six-hour implementations agree exactly. [Wall figure](../runs/a02/sealed/wall.png).
[Permanent tests](../tests/test_dry_face.py) cover four directions including
both seam orientations, differing H, partial cells, dry/partial/full faces,
wet zero velocity and opposing cancelling child flows, core/fringe fallback,
constants, linear local gradients and extrema (−2, −0.125, +0.25, +1 K).
Connected controls retain the original reconstruction even at zero net flux;
uniform tendencies vanish, fluxes and orthogonal masks are unchanged.

## Production exposure

Count an oriented neighbour of a core centre once. Two such directions
share an axis slope. **A** is a dry core–core adjacency, **B** one eligible
to enter MC, **C** one with a nonzero outgoing internal flux on the opposite
side. **D** below requires an actual changed trace. A physical interface
appears twice in A; a directed transported flux is counted only once in C.

| Domain | Active / E3 cells | Eligible x / y axes | Eligible directions | A / B / C | Unique donors / receivers | Internal nonzero faces |
|---|---:|---:|---:|---:|---:|---:|
| North | 60,172 / 44,177 | 42,057 / 39,892 | 163,898 | 6 / 5 / 3 | 3 / 3 | 84,817 |
| South | 69,193 / 66,380 | 65,550 / 64,559 | 260,218 | 0 / 0 / 0 | 0 / 0 | 131,362 |
| Combined | 129,365 / 110,557 | 107,607 / 104,451 | 424,116 | 6 / 5 / 3 | 3 / 3 | 216,179 |

The 216,182 geographical supported pairs in V03-E reconcile to 216,179
nonzero pairs plus three dry pairs. Separately recovered 45/7 closed
core–fringe adjacencies and 6,460/2,617 actual opens north/south. Neither
category supplies a two-sided internal reconstruction across that boundary.

| Domain | Union / active cells | Union / active area | Union / active volume | Exposed / internal absolute transport |
|---|---:|---:|---:|---:|
| North | 0.009971% | 0.002934% | 0.001463% | 0.0001202% |
| South | 0 | 0 | 0 | 0 |
| Combined | 0.004638% | 0.001140% | 0.0004604% | 0.00002920% |

The disjoint donor/receiver union covers 2.601431e9 m² and 1.327621e11 m³;
combined active denominators 2.282071e14 m² and 2.883814e16 m³ include
fringe, not land or unrepresented water. Exposed 14,618.29 m³/s divided
by sums of absolute **net coarse internal** fluxes (north 1.216118e10,
south 3.789314e10 m³/s), excluding reservoirs and duplicate sides.
[Domain map](../runs/a02/sealed/domain.png) · [Path maps](../runs/a02/sealed/paths.png).

All three paths, descending absolute transport. Coordinates °N, °E; signed
m³/s positive east/south. Wet counts are behind → outgoing; coast distance
is donor/receiver centre to closest native ocean–land face midpoint on a
6,371 km sphere, not an observed shoreline or path distance.

| Map / packed face | Donor → receiver | H donor m | Wet | m³/s | Coast km | D / 12 | Peak absolute Δrate K/day |
|---|---|---:|---|---:|---|---:|---:|
| 1 / 22109 | 52.625,5.125 → 52.625,5.625 | 23.46 | 0/2 → 1/2 | +10,574.09 | 8.44 / 8.44 | 7 | 0.003197 |
| 3 / 50517 | 80.625,52.625 → 81.125,52.625 | 69.12 | 0/2 → 2/2 | −2,470.54 | 27.89 / 42.85 | 10 | 0.000410 |
| 2 / 50000 | 81.125,55.625 → 81.625,55.625 | 62.23 | 0/2 → 2/2 | −1,573.66 | 2.14 / 31.30 | 10 | 0.000611 |

Below 50 m: A/B/C = 2/2/1, two affected cells. At 50–<150 m: 4/3/2,
four cells. At ≥150 m: none. Path 1 donor alone intersects the established
rapid-obduction mask (λ > 1/30 day⁻¹; 1,312 core cells). Geographically
one path is in the Netherlands coastal sector and two in the high Arctic.
None fall inside the established North/South Atlantic, North/South Pacific
or Southern Indian boxes; all six are in the residual, not reassigned to
a convenient basin. Zero intersections with 22,052 O02 footprints (88,135
positive-weight nodes, 85,011 core), Q3 120 (527 nodes) or 90 complete
(403). Masks overlap; their totals are not additive.

## Realised effects, not accumulated errors

[Predeclared design](../runs/a02/design.json) and [dates](../runs/a02/sealed/selection.json):
January–December 2012 forcing, completed at 00:00 on the first of February
2012 through January 2013. Last complete forcing year after 47 preceding
intervals. Each hemisphere uses its own sealed B0 endpoint and corresponding
control endpoint averaged across open faces. These are not monthly means
or historical split-stage states. Hold that endpoint reservoir fixed for
one isolated SSP-RK2 step per copy, dt = 0.25/max absolute face rate
(4,140.702 s north, 3,731.860 s south). No chaining or state writes.
All differences are reference minus original, not errors against observations.

Of 60 eligible disconnected axis-samples, 35 original slopes were nonzero
(14 x, 21 y). Only 36 samples feed outgoing reconstructed fluxes; **27
changed**, in 11 of 12 months. The other nine had zero MC slope. No
unexposed trace changed. Heat uses 1025 × 3990 J m⁻³ K⁻¹ times signed
volume transport times Δtrace. Face summaries include all 36, not only hits.
Cell summaries pool all 12 dates equally; weights are active area or AH
over the E3 core. Ratios divide RMS by identically weighted original RMS.

| Difference | Signed mean | Mean absolute | RMS | Max absolute |
|---|---:|---:|---:|---:|
| Trace K | +0.009168 | 0.015820 | 0.025480 | 0.065705 |
| Face heat MW | −131.00 | 201.13 | 364.82 | 1,637.39 |
| Tendency K/s, cells | −7.665e−15 | 1.564e−13 | 5.065e−11 | 3.700e−8 |
| Tendency K/s, area | −1.396e−16 | 3.655e−14 | 2.488e−11 | 3.700e−8 |
| Tendency K/s, volume | +6.860e−31 | 1.068e−14 | 1.113e−11 | 3.700e−8 |
| One step K, area | −4.780e−13 | 1.511e−10 | 1.028e−7 | 1.525e−4 |
| One step K, volume | +1.585e−14 | 4.419e−11 | 4.599e−8 | 1.525e−4 |

54 of 1,326,684 core cell-times changed instantaneously, all on the six
cells. One step changed 108 cell-times including second-stage propagation;
maximum 0.109% of local 12-endpoint population SD (not climatological
variability). No change even after that step on O02, either Q3 set, any
named basin box, the deep class or the south.

| Support | Area RMS Δrate K/s | % of original area RMS |
|---|---:|---:|
| Both hemispheres | 2.488e−11 | 0.1083 |
| North | 4.141e−11 | 0.1354 |
| South | 0 | 0 |
| Six exposed cells | 7.094e−9 | 66.85 |
| Rapid obduction | 1.653e−10 | 0.1082 |
| H <50 m | 9.598e−11 | 0.2571 |
| H 50–<150 m | 7.676e−12 | 0.0329 |
| Outside basin boxes | 6.244e−11 | 0.3672 |

Volume RMS ratios were 0.0581% combined and 0.0767% north. Signed internal
volume-integrated Δrate was at most 4.27e−14 K m³/s in magnitude versus
peak absolute sum 892.63 K m³/s. Maximum relative step residual 4.63e−15.
The first diagnostic attempt rejected bitwise equality of RHS values:
NumPy adds two separately reduced bins, C accumulates right terms onto the
left sum. Replaying C order matched exactly. All traces agreed exactly;
ordinary RHS differences ≤2.383e−22 K/s within the local rounding bound,
and backend step differences ≤1.111e−16 K. C is used for reported rates
and steps. Independent repeat output arrays and pooled/monthly metrics
matched exactly; the initial failed attempt is not evidence of equivalence.

**F08/F20 context only.** For an internal left-to-right face, the change in
the tendency of Σ V T²/2 is F Δq (T_right − T_left). It was negative on
all 27 changes (minimum −17.73 K² m³/s), zero otherwise. The fallback can
increase local numerical mixing even while preventing nonphysical coupling.
Signed heat closure cannot test this. This is neither a complete split
variance budget nor a resolution/attenuation experiment (reserved for A04).

## Decision and correction specification

**C — historical exposure and uncertain accumulated effects justify a bounded
paired trajectory sensitivity after correction.** The 66.85% local ratio,
repeated activation and rapid-obduction overlap justify checking coastal
variance, contrasts and downstream coherence. The very small transported
fraction and zero direct common-support response argue against a broad
immediate explanation for the published variance deficiency. Neither result
bounds multi-step propagation. No annualisation, attribution, invalidation of
published comparisons or claim of trajectory equivalence follows.

If separately authorized, derive two static wet-edge masks from the
versioned native ocean mask and exact block mapping; bind them to geometry
and operator identity, verify known support, and gate only the packed x/y
slope booleans. Keep partially wet and cancelling faces; never use flux
magnitude for connectivity. Both kernels already accept these flags.
Require the wall and connected controls, shared-face conservation and new
execution identities. A subsequent matched original/reference comparison
would need identical initial conditions, forcing, control and numerics,
with local and common-support endpoints reported separately. Neither
production correction nor follow-on work is authorized here. V05 postponed.

## Reproduction and evidence

From the repository root, in the existing environment with a C compiler,
run `OPENBLAS_NUM_THREADS=1 .venv/bin/python -B experiments/a02.py repeat`
using a **new** run name. Original local B inputs and exact mapping paths
are required. The runner refuses existing destinations. No network, archive
restore, production execution, historical cache writes or new dependencies.
The [evidence directory](../runs/a02/sealed/) is local, not committed:

- [Before](../runs/a02/sealed/before.json) and [after](../runs/a02/sealed/after.json):
  120 identical SHA-256 entries, including 48 exact state paths; measured
  helper hashes are distinct from externally pinned publication evidence.
- [Geometry](../runs/a02/sealed/geometry.json), [north](../runs/a02/sealed/north.npz)
  and [south](../runs/a02/sealed/south.npz): W,E,N,S × row × column,
  row-major hemisphere-local IDs. Classes −1 exterior, 0 inactive, 1 fringe,
  2 core. Potential/physical wet pair counts, known wet length m, signed
  outward, absolute net and gross child m³/s, eligibility, dry and A/B/C
  flags; receiver refers to opposite outgoing flux. NaN transport is
  unknown, never dry by inference. No wrapping across latitude boundaries.
- [Synthetic rows](../runs/a02/sealed/synthetic.json) and [ledger](../runs/a02/sealed/sensitivity.json):
  per-date slopes, trace inputs, traces, power, budgets and norms. The
  hemisphere effects NPZs store time × packed cells (rate K/s, step K)
  and time × exposed faces in packed order (trace K, heat W).
- [Receipt](../runs/a02/sealed/receipt.json) SHA-256
  `02f373b48fc902ee160b255ea463cb40df22c83e7736261a81f027a1aae0bec6`
  binds code, compiler, figures, inventories and outputs. Internal runtime
  18.14 s; [process](../runs/a02/sealed_run.txt) 21.09 s wall, peak RSS
  768,245,760 bytes. All A02 attempts together about 77 MiB retained;
  no independent transient disk high-water measurement.
- [201 tests passed](../runs/a02/verified_tests.txt), one existing Starlette
  deprecation warning, 33.29 s wall, 256,573,440 bytes peak. Ruff check
  and format check passed. [Closeout](../runs/a02/closeout.json) records
  live document transitions from adacda0 and exact tests. Historical seals,
  execution archives and the prior A01/A01b reports remain unchanged.
