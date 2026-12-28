# E02a-2 · Scientific case and input qualification

**29 December 2026 · Outcome B.** Proceed to numerical interface qualification,
not profiling. Six findings are corrected within the tested boundaries;
ENG-005/006/007 remain partial. The [register](engineering_findings.json)
now has 8 verified, 3 partial and 12 open. This is input admission, not
evidence of a new ocean run or an end-to-end equivalence claim.

## Predecessor and evidence

Clean local main and remote main started at
`840c3fe0cbc2bb8dd3597c71b8960b952eecc583`. The [E02a-1](e02a1_verification_hardening.md)
completion receipt (SHA-256 `fb51d7d031021c3f24de00767bc6564831d64c33f09ecc01eb44def2766cdc98`),
integrity, tree, transitions and [push run](https://github.com/PrKrD/ssta-model/actions/runs/52390176969)
agree: both Python versions 949 passed/15 skipped, lint and format successful,
frontend built and 77 tests passed. ENG-001's pending amendment stands as
history; the dated verification is now carried forward. ENG-002 remains
verified for unoptimized package execution, not arbitrary detached source.
No interpreter guard was removed.

Before edits, `runs/e02a2/declaration.json` froze source/config identities,
predecessor receipts, fixtures, scope and tolerances. The old provider returned
donor 59 at index zero; a NaN reduced two-point support to 0.5. Other
exposure assessments below use [the original evidence](e01_evidence.md),
source inspection, mutations and retained readback, not claims of historical
failure. The base revision preserves every old reader and preflight; use
the actual execution revisions and sealed manifests for historical questions.

## Reusable admission contract

[Resolved B](../../src/ssta_model/b_case.py) admits the exact
[B TOML](../../configs/v04b_prescribed_subsurface.toml), not arbitrary numeric
overrides. Previously the B declaration, legacy baseline parameters and
runner literals had separate owners. The [B driver](../../src/ssta_model/prescribed_subsurface_experiment.py)
now passes the resolved parameters to the [runner](../../src/ssta_model/fixed_layer_baseline.py),
which checks its constructed stepper, scaled conductance, exchange selection,
actual face/operator identity, backend, c2 schedule, CFL, dates and provider.
Its effective record feeds the existing monthly metadata writer. This trace
does not certify a native executable, completed boundary sequence or output.

| Identity | Required match |
|---|---|
| Case | Historical B0 and B_control: sealed core-only-v1 generation (B revision 85fcf48863dd478cb6b6b82d7a8638f629582cac). Prospective B0 and control: wet-pairs-v2 generation. Control in either pair executes neither advection nor paired exchange. Never infer operator from case name. [A01b selectors](../a01b_case_selection_cache_correction.md) remain separate. |
| Prepared inputs | Hemisphere, grid shape and ordered latitude/longitude, active and E3 masks, fixed late-winter H (m), area (m²), physical volume (m³), CNES CLS22 supplied circulation, signed faces, wet connectivity, packed operator, diffusion matrices and exchange. Match the independently supplied SHA-256 of sorted JSON; array digests bind shape, dtype and bytes. A new self-computed digest is not provenance. |
| Thermal and time | 1025 kg/m³, 3990 J/kg/K, γ 16.072239642825945 W/m²/K, κ 1000 m²/s; CN/ABA 0.5 day (0.25 reference), CG rtol 1e−14, absolute-face CFL 0.25. NumPy fixture versus explicitly selected native driver. Float64 zero on 1 February 2008; January slot is not forcing. 60 real months through January 2013, completed endpoints; matched float64 control endpoints bracket each active interval. |
| Sources | Original hemisphere-specific Annual24 turbulent and gradient slopes, no intercept, no PC recentering; B0 zero incoming anomaly, B1 covered incoming transport with zero fallback, unchanged full sink. D1 shares only the donor contract, not the Annual24 atmosphere. |

### Dependencies and command boundaries

- **A physical / B numerical:** prepared fields above, exact scores/maps, enabled
  donor only, grid and solver. The portable fixture constructs both real
  runners from arrays and a copied TOML, validates area and volume reductions,
  graph and exchange, then prohibits stepping. Its idealized grid is not
  observed CNES data. A trusted production manifest still needs independent
  extraction and approval.
- **C evidence / D evaluation:** S01, pinned baseline, V02-R, original locations,
  code archives and case seals remain required where historical checks use
  them. O01/O02 masks and Argo are evaluation inputs, not prognostic forcing.
  Compact A01b/L checks cannot certify absent native files.
- **E display / F lineage / G obsolete:** overlap weights, static frontend and
  viewer exports do not enter the fixture. Disabled donor provenance still
  appears in legacy runs. Sibling Git status is not a physical input. Do not
  remove the wet footprint or complete-child restrictions with display code.

The static path inventory is local (`routes.json`); the following classification
is by **action**, not a blanket endorsement of every mode of a script.

| Commands or actions | Classification and root |
|---|---|
| Prepared B admission, labelled V03-B2/B/L readers, B1/D1 donor, heating v2, M04 source verification | Current, within the contracts above. Derive checkout from project root, not shell location. Configs, pinned outputs and runs remain local. [Canonical data reads](../../src/ssta_model/data/original_sources.py) permit an absolute SSTA_DATA_ROOT instead of data, not two copies. Original M04 keys select only pinned logical destinations, byte lengths and SHA-256. No free-form absolute input or search. |
| A01 reconciliation, sealed L analysis, retained local manifest checks | Compact review only with exact evidence. Separate native and sealed modes. Never dispatch sibling verification as a fallback. |
| S01/S02, V02-R, V03-B2 materialization, B/D/L production, A02c comparison | Historical layout only. Mixed transport setup refuses a root override; CNES selection, pinned baseline, old preview/heating hashes and diagnostics remain checkout-bound. The old dual-operator B constructor is not a prospective entry point. Use frozen revisions for provenance. |
| V03-A alternatives, V03-B, old B preflight, D raw preparation and V04-E target reconstruction | Require unavailable retired layout or evidence. V03-A and B preflight explicitly refuse; other historical scripts still contain old absolute/sibling names. Do not launch them. M04 relocation is not blanket recovery. |
| Raw model/circulation, O01/O01T, PC stress preparation, baseline generation, interactive validation/export | Separate preparation or display workflows, not qualified research launchers. Existing generic path aliases and explicit external imports are not identity credentials. Old cache-only hits and viewer-driven research execution are unsupported. |

E03 owns portable extraction and mixed-root dispatch. Existing datasets,
registry, historical manifests and caches were not relocated or rewritten.

## Verification matrix and historical impact

| ENG | Exposure and preserved result | Accepted / refused controls |
|---|---|---|
| 005 | Split parameter ownership; no wrong historical run found. | Construct both NumPy solvers; reject changed damping, diffusivity, split, tolerance, dates, count, backend, phase, operator, support or step. Writer and command remain partial until E02a-4/E03. |
| 006 | Historical setup still needs pinned results and display-era caches. | Admit prepared pair without those directories; refuse geometry, exchange, mask and forcing drift. Not a portable integration. |
| 007 | Mixed paths and historical sibling references remain outside the supported boundary. | Alternate root and exact registry lookup; reject escape, symlink, ambiguity, changed mapping, same-size substitution, absence and insufficient capacity. No general relocation claim. |
| 004 | Caller starts at one, but zero wrapped to final donor. | Check 60 midpoint labels, units, flattened North then South cells and retained digest. Both providers resolve 1 and 60, February 2008 has 29 days; reject 0, negative, 61, non-integer, shifted, reversed, duplicate and exchanged halves. |
| 032 | Shape-only contraction lost labels. [Pair pins](../../src/ssta_model/data/annual24.py) recover legacy map hemisphere/sign from L preflight, not invented attributes. | Check 574 ordered month starts Jan 1979–Oct 2026, 24 ordered standardized scores (ddof 1), mode-first slopes in W/m² per PC, grid/seam, masks, bracket and original climatology via exact files. Reject transposition, unit/time/mode/grid edits, unpaired signs or changed hashes. Paired sign reversal contracts identically but fails historical identity. |
| 015 | NaN formerly implied omission. | Require finite heating by default; native wet centred gradient and 10–85° transport support define eligibility, not stress finiteness. Test missing required stress, zero, dry, unsupported, both signs. With areas 1,2,4 and depths 2,3,5, supported fluxes 0,7 give 14 W over 28 m³, not 14 W over supported volume alone. Multiply by 29×86400 s and divide by ρcₚ times volume for ΔT. |
| 031 | E01 exposed an empty inventory hit, not a damaged real cache. | [Heating v2](../../src/ssta_model/data/ekman_mean_gradient.py) binds base geometry, climate, circulation, stress manifest/fits and implementation. Require north/south NPZ and native NetCDF plus complete manifest, exact files, sizes, digests, dimensions, labels, units and support. Cold/warm exact; reject omission, extras, swap, symlink, tamper, stale schema or interrupted build. Changed generator selects another key. Stage privately, validate before rename; preserve conflicts. Capacity estimate covers uncompressed fields, not filesystem overhead. No upstream preview certification. |
| 033 | Odd tile splits a parent. No historical non-default width evidenced. | Check ordered two-child rows including polar grouping and seam before creation. Widths 2, 4, 8, 240 agree with direct unsplit weighted means including dry and unequal children; zero, odd and shifted fail. |
| 034 | Old L Argo JSON gave the comparison endpoint only. | [Clock v2](../../src/ssta_model/analysis/long_reference.py) separates quantity, monthly sample, labels, derived RG bounds/midpoints and model starts/endpoints. All eight overlap windows, 180 months 2004–18, 28–31 days; Feb 2008 midpoint 15th 12:00 vs 1 March 00:00. Reject changed times/order. No model averaging, interpolation, normalization or band change. A03/A12 historical analyses are not rewritten. |

Local Python 3.11.6: **235 focused passed**; **1,004 passed, 12 skipped**
in the full suite. Both emitted one Starlette TestClient/httpx deprecation
warning. Skips require retained scientific evidence; no native compiler skip.
Repository lint and formatting passed. Read-only M04 verification checked
all 20 files (7,653,949,781 bytes) against the frozen registry. No external
archive availability is implied. [A03](../a03_spatial_temporal_variability.md)
separates proxies and endpoints; [A12](../a12_low_frequency.md) distinguishes
RG midpoints from endpoints and B's two dense months plus 58 trapezoids.
None of those proxies replace the L series here.

Retained readback compared all three original score selections and both map
fields exactly in both hemispheres, including active masks (60,172 north;
69,193 south), 281×1440 parent mappings, 60-sample donor halves and all
observation windows. B/L contractions were identical at intervals 1, 13 and
60. Exact discrete identity and unchanged-path arrays were required; the
independent tile sum uses the declared 1e−12 relative bound. A14 E1–E3,
E5, E7–E8 and E10 apply here only to inputs, metadata and failure containment.
No new E4/E6 convergence, E9 timing, restart or E11 delivery evidence.

## Reproduction and decision

Use the [installation](../../README.md) with unoptimized Python. Run
`python -m pytest -ra`, `ruff check .` and `ruff format --check .`.
Start with [case controls](../../tests/test_case_qualification.py),
[heating inventory](../../tests/test_heating_inventory.py),
[source lookup](../../tests/test_original_sources.py) and the
[register join](../../tests/test_engineering_register.py). The local
`runs/e02a2/` bundle retains original bytes, fixtures, readback, skips,
warnings, diff, authorized transitions, integrity and the post-push receipt.
Publication evidence belongs there, not in a second self-referential commit.

No historical result was shown invalid. Exclude all mixed/history-dependent
launchers, unchecked prepared inputs, old cache reuse, display paths and
unqualified native/output/restart paths from E02b. E02a-3 is next, not
started. E02a-4 still owes the portable monthly and failure/restart fixture;
E03 owes command separation. The [U-series](../../PROJECT_STATE.md#roadmap)
is an owner-approved sequence change only.
