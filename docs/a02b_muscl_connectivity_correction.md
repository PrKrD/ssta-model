# A02b — Production MUSCL connectivity correction · 2026-12-28

**F10 is corrected prospectively.** The corrected E3 operator matched the
independent [A02 reference](a02_dry_face_connectivity.md) at every tested
face, cell and isolated step. Historical products still describe the legacy
scheme. The effect of accumulating these differences is unknown.

## Scope and implementation

Clean main at `5593ca96e9e08b7b8e05ee3dfc7d4ce289551d29` was the accepted
starting point, after [A01](a01_historical_result_identity.md),
[A01b](a01b_case_selection_cache_correction.md) and A02. This is not a claim
that B ran that commit. For the independent audit's F10 / Appendix 1 Test 2
see the [register](a01_findings.json). Only the reconstruction gate changed
numerically. The F11 case selection and reference cache safeguards remain.

[WetFaces](../src/ssta_model/physics/masked_advection.py) takes native physical
ocean support, not velocity validity or model activity. Native indexing is
one cell per pixel; aggregation requires the exact ordered rectangular block
map. At each last child column compare to the next (modulo longitude);
OR wet pairs over child rows. At each last child row compare southwards
over child columns, without wrapping latitude. The last south edge is absent.
This includes singleton polar bands. Missing or nonbinary support, masked
entries, malformed maps, incompatible shapes and nonzero transport across
a dry used face fail. Unknown transport touching core still fails separately.
No threshold: a single wet pair suffices even with zero or cancelling flow.

For each core donor, x eligibility is the old two-core-neighbour test AND
wet west AND wet east; independently for north/south in y. A failed gate
sets only that slope to zero. Connected directions retain the identical MC
formula. Static masks are copied into immutable storage, packed eligibility
is read-only and both backends consume the same arrays. No C edits, new
per-step geometry work or changes to time integration. This does **not**
prove connectivity between two separate water bodies inside one block.

Native, aggregated, circulation-selection, historical, fixed-layer, preview,
paint and diagnostic callers supply support explicitly. Fully wet synthetic
grids opt into `idealized`; no unspecified coarse fallback. The physical
geometry identity remains comparable. The separate `masked_advection`
record distinguishes `masked-muscl-mc/wet-pairs-v2` from
`masked-muscl-mc/core-only-v1`. It includes SHA-256 of canonical native mask,
map, east/south support, active indices, volumes, endpoints, axes, transports,
x/y eligibility, Python operators, NumPy version and backend (C wrapper,
source, build key and binary when used). Array hashes include shape and dtype.
Monthly execution and restart checks reject missing or mismatched identities.
Historical analysis is not a restart.

Preview v2 fingerprints sources and verifies product membership and bytes,
retaining the native mask for reconstruction. It does not trust the old
timestamp index; this adds source hashing on cache lookup, not measured in
the operator timings below. Pinned historical static arrays remain readable
with support reconstructed from verified native circulation and exact mapping.
The compiled cache uses a separate verified-v2 directory and checks binary
receipts; partial or inconsistent entries fail. No historical cache migration.

For legacy reproduction use the predecessor source and the pinned B production
archive identified in [A02](a02_dry_face_connectivity.md), or explicitly use
`MaskedMUSCL.legacy` with that geometry. S01 reproduction uses the historical
rule; its recorded code hashes are checked against matching retained production
sources rather than changed live code. New context grids use v2. The [A02
loader](../experiments/a02.py) verifies archived sources against execution
records and records live hashes separately. A02b verifies the compatibility
route against sealed numerical effects, not the identity of a lost historical
binary. The isolated Apple clang 14.0.3 build used unchanged C, -O2,
no fast math and no FP contraction. See [backend ledger](../runs/a02b/sealed/backends.json).

## Geometry and fixed states

[Geometry ledger](../runs/a02b/sealed/geometry.json): exact comparisons of
native mask, mapping, coordinates, active and core (hence fringe), physical
area, fixed late-winter H, represented volume, both signed transports,
packed topology, open fluxes, divergence, inward and absolute CFL rates,
up/down exchange, relaxation and diffusion arrays including sparse indices
and coefficients. All unchanged. Both physical masks matched independent
A02 child-pair counts everywhere; both packed eligibility arrays matched
the audit-only gate everywhere.

| E3 | Directed dry core pairs | Previously eligible | Used fluxes | Donors / receivers | Eligible x / y before → after |
|---|---:|---:|---:|---:|---|
| North | 6 | 5 | 3 | 3 / 3 | 42057 / 39892 → 42055 / 39889 |
| South | 0 | 0 | 0 | 0 / 0 | 65550 / 64559 → unchanged |

A dry neighbour matters only if both core neighbours originally qualified,
the opposite open physical interface carries outflow from that donor, and
MC returns a nonzero slope. Here the three used faces are internal, not
reservoir edges. [Fixed-state ledger](../runs/a02b/sealed/fixed_states.json):
A = legacy, B = A02 independent oracle, C = corrected production. Compare
A/B, A/C and B/C on January–December 2012 completed B0 months (February
2012–January 2013 endpoints) with corresponding fixed control reservoirs,
both hemispheres. Each SSP-RK2 step starts afresh at 0.25 / max absolute
transport rate. No chaining. A/B equals sealed A02, A/C equals A/B, and
B/C is exactly zero for trace, heat flux, tendency and step differences.

27/36 candidate traces changed, nine had zero limited slope. No other trace
changed. Peak absolute changes: 0.065705 K and 1.6374 GW. Only 54 of
1,326,684 cell-times changed directly, on the same six northern cells;
108 after stage-two propagation. No O02/Q3 intersection. Southern differences
were zero. RMS over all core cell-times follows from exact reproduction
of A02's fields; the ledger also compares per-hemisphere weighted statistics.

| Quantity | Area RMS | Volume RMS | Max absolute |
|---|---:|---:|---:|
| Δadvective tendency (K/s) | 2.488e−11 | 1.113e−11 | 3.7003e−8 |
| Δone step (K) | 1.028e−7 | 4.599e−8 | 1.5248e−4 |

The area RMS tendency difference was 0.1083% of original globally but
66.85% on the six cells. Neither ratio estimates trajectory sensitivity.
A preliminary pooled reduction differed at roundoff because memory order
differed; reproducing A02's boolean-indexed column order restored exact
agreement without changing fields or loosening tolerances.

## Numerical interpretation and checks

For signed left-to-right volume flux F, changing the trace by Δq subtracts
FΔq from left content tendency and adds it to right. Thus a wrong trace can
pass heat closure. With reservoirs and divergence terms unchanged, peak
absolute signed integrated tendency difference was 4.27e−14 K m³/s or less;
relative step residual below 4.63e−15 (limit 1e−12). The change in the
instantaneous volume-weighted T²/2 budget is FΔq(T_right−T_left). It was
negative on 27 samples, zero on nine, minimum −17.729 and mean −2.403
K² m³/s across 36. Local first-order donor reconstruction removes the
unphysical slope and can increase numerical mixing. This is not a cumulative
variance budget or a refinement study.

The wall test varied only the disconnected west anomaly (−1/+1 K).
Legacy east traces were 0.5/0 K; corrected trace, affected tendency and
six-hour donor response were identically zero for both inputs. Tests include
both axes/signs and seam orientations, simultaneous walls, orthogonal
eligibility, partial, zero and cancelling wet faces, variable H, fringe,
uniform fields, extrema, signed gradients, unknown metadata and cache failures.
At accepted CFL the existing stage and final inflow-envelope checks passed.
NumPy/C traces and C-order replay were exact. Separately reduced NumPy
bins differed by at most 2.383e−22 K/s, bounded locally by
8ε × absolute rate × (max |q| + |T|); step maximum 1.111e−16 K or less,
bound 8ε max(1,max |T|), double precision. No relaxation for failed checks.

## Cost, reproducibility and retention

[Warmed medians](../runs/a02b/sealed/performance.json), 11 repeats in ms,
legacy → corrected, first retained endpoint. Preparation excludes connectivity.

| Grid / backend | Pack | RHS | Isolated step |
|---|---:|---:|---:|
| North NumPy | 9.13 → 9.73 | 2.73 → 3.05 | 6.03 → 6.33 |
| North C | 9.79 → 9.95 | 1.36 → 1.36 | 3.14 → 3.13 |
| South NumPy | 11.58 → 12.36 | 4.08 → 4.04 | 8.63 → 8.38 |
| South C | 11.06 → 11.77 | 1.75 → 1.71 | 4.19 → 4.02 |

Connectivity cost 6.97/6.60 ms north/south once, 203,040 bytes of masks
per hemisphere plus 404,640 bytes for a native mask in new preview caches.
No material compiled stepping regression observed. North NumPy RHS was
about 12% slower in this sequential sample; not consistent across hemispheres
and not evidence of a universal penalty. No end-to-end trajectory benchmark.
Verification took 14.85 s wall, peak RSS 653,459,456 bytes. Retained audit
files under 2 MB; no bulk state copies. Tests used temporary synthetic data
and isolated builds, peak RSS 656,736,256 bytes.

Run from repository root with the existing environment, assertions enabled,
one BLAS thread and a **fresh** output name:

```sh
OPENBLAS_NUM_THREADS=1 .venv/bin/python -B experiments/verify_a02b.py repeat
SSTA_A02B_HISTORY=1 .venv/bin/python -B -m pytest tests/test_wet_faces.py tests/test_dry_face.py
```

[Verification receipt](../runs/a02b/sealed/receipt.json) SHA-256
`72fe0d552ca83935fc370fec3629c11e7f1f8ea6b8b17fdf06a7fde1294a2f11`
binds products and [137 rechecked inputs](../runs/a02b/sealed/inputs.json).
A02 receipt SHA-256 `02f373b48fc902ee160b255ea463cb40df22c83e7736261a81f027a1aae0bec6`.
[Completion](../runs/a02b/completion.json) accounts for predecessor and
published bytes, including authorized live-document changes. Generated
records remain local under runs. Focused and broader numerical suite:
332 passed, one unrelated Starlette deprecation warning; Ruff lint and
format checks passed.

F08 and F20 remain open. No trajectory, restoration, data acquisition or
follow-on investigation undertaken. V05 remains postponed.

**A. Production correction verified; proceed to A02c paired historical trajectory sensitivity.**
