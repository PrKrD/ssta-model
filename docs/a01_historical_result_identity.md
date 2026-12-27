# A01 · Historical result identity and cache integrity — 28 December 2026

**Recommendation A — verified unaffected for F11/H0; correct prospectively.**
The missing-B0 branch really can label control as B0. The published short-window
results do not contain that substitution. Independently reconstructed B0 matches
the compact product exactly; both reconstructed cases reproduce their own
historical statistics, V04-L differences and V04-Q3 endpoints. There is no
scientific reason to replace these results. This is not a general validation of
model adequacy or authorization to implement the fix. **V05 postponed.**

[External findings and actions](a01_findings.json) transcribes section C of
the supplied independent audit (SHA-256 recorded there); only F11, MEDIUM/high,
was investigated. H0's criterion is absolute 1e-12 K on complete footprints,
not percentage agreement. The other proposals are neither adopted nor scheduled.

## Scope and evidence hierarchy

On entry the clean local main, origin/main tracking ref, live anonymous
GitHub refs/heads/main (prkrd/ssta-model), and auditor's revision were all
`ca3933aed43c1a60f28a7f3fdf42af228dffc0e5`. No checkout, fetch, credentials or
branch change. No differences in src, configs or tests. Last file commits:
B 85fcf48, J2 5fccd41, L 6216ba0, Q3 33ae119. These are publication history,
not evidence by themselves of what ran.

Paths below are relative to [scientific_analysis](../runs/scientific_analysis/):
B = v04b_prescribed_subsurface, J2 = v04j2_damping_sensitivity,
L = v04l_long_historical_reference, A = L/analysis, Q = v04q3/final.
The [local evidence](../runs/a01/sealed/audit.json) indexes exact paths, sizes,
SHA-256, checking manifests, variable dimensions, units and coordinates.
Read `files` with `dates`, `north`, `south`, `footprints`, `Q_coordinates`,
`complete` and `observation_sources`. Empty checks denote measured roots or
context, not an independent seal. Files are not self-authenticating. Root
trust is in retained publication records and cross-experiment evidence, not
an assertion of digital signatures or a syscall trace. JSON statistics inherit
their window and support from the recorded case, not embedded field coordinates.

* [V04-B](v04b_prescribed_subsurface.md): B/definition.json, archived
  configs/v04b_prescribed_subsurface.toml, monthly_state_index.json and
  integrity.json identify both phases and both hemispheres. Postseal evidence,
  L/frozen_retained_scientific_inputs.json and Q/inputs.json identify the same B
  manifest. The L freeze includes the B0 compact digest and both native chains;
  final_retained_input_verification.json records no unexpected changes or
  absences. B/response/B0_common_grid.nc is 9,107,017 bytes, SHA-256
  `f5ecd85ad4b7e7c239b765a35c66b773e7d1ecb21b251d3828e22459f52e4578`.
  No B_control compact product in the B seal or present locally; this is not
  proof of every past directory state. B produced B0/B1 compact outputs.
  The original control is the indexed **control** trajectory, not B1.
  Archived B analysis and current response source agree (de65fe21…);
  earlier preparation/production snapshots differ (d66e7bb4…).
* [V04-L](v04l_long_historical_reference.md#analysis-implementation-and-retained-failure-accounting):
  configs/v04l_long_historical_reference.toml, production_complete.json,
  completion_receipt.json, accepted receipts, integrity.json, phase and overall
  markers, pre-recovery inventory and Q inputs corroborate the two aggregates.
  L0_common.nc (216,887,804 bytes, c5558ecb…) and L_control_common.nc
  (70,952,558 bytes, ea9fd99e…) are not zero-start B products.
  [M03](m03_external_scientific_archival.md) removed the native L pairs locally:
  all 3,832 exact state/tendency inventory hashes agree with 1,916 local
  accepted receipts. Stop at that boundary: no fresh native-L reconstruction,
  external access or claim of current archive-byte verification.
  [M04](m04_globetest_retirement.md) retained the standalone B/control,
  observation geometry and compact L dependencies; no sibling tree needed.
* Actual L source: the sealed observation_product_source_versions.json
  binds 33 original records (including all seven Feb-2008 records) to
  `435a0e413005b9e56fd347e68444428171e9b9612ec2fb0f4a6703877ceb6750`
  (offline_analysis and before_long_EOF_recovery), nine to
  `c893f05ea00f49291b526d70502259fdeb3297e33c2f7a008daccd42ff366c95`
  (long_EOF_recovery). Original B0/B_control records ffd3e19c…/03fe3037…
  also match completed_analysis_before_EOF_recovery.json. The logged
  180-month EOF failure and analysis_source_version_accounting.json explain
  the recovery. Later long_statistics_and_spectra and completion archives,
  the audited commit and current file are
  `15f61b9251a79f4c639b894307a60372c244b72cc4b808d973053c0b009032f5`.
  Archive manifests, per-function syntax hashes and line numbers distinguish
  unchanged selection/aggregation from changed cache and EOF code. Attribution
  is receipt-based, not proof of process memory or which file was opened.
* [Q3](v04q3_ecco_comparative_diagnosis.md): declaration.md, inputs.json,
  receipt.json (sources and all listed outputs), matched.nc (10,257,243 bytes,
  d5157b7f…), anomalies.nc and states.json. Q explicitly binds B northern
  states/tendencies, B0 compact, geometry and L products. No L window JSON.
  The receipt identifies current matching and comparison code, not an
  independent archived snapshot of the interpreter.

## Execution paths and cache audit

Line numbers refer to the audited revision. In
[long_reference.py](../src/ssta_model/analysis/long_reference.py#L521),
43–46 checks production completion, 67–76 and 503–540 select exact forcing
months for L/Argo. Only O02_Feb2008_60 enters 541–549 (original archive
486–494): present files are read as unlabelled values, with no phase, unit,
date or cell check. Both misses request literal control. The
[native loader](../src/ssta_model/analysis/unreconstructed_response.py#L223)
uses that phase path, checks last time, concatenates north then south and
prepends a masked zero. The [operator](../src/ssta_model/analysis/variability.py#L11)
normalizes physical overlap volume; [1:] drops the initial state. Thus even
with native B0 available a missing compact B0 can produce control. Missing
native control instead can raise before cache lookup. The B0 label is not
evidence of its contents.

* Lines 193–330: aggregate reuse verifies listed product hashes, not required
  membership, marker complete, phase/date metadata, execution code or fresh
  input equivalence. Phase markers behave similarly. Fresh assembly checks
  accepted endpoint hashes per interval; this is not rechecked on reuse.
  Primary history 633–695 has separate output checks and explicit old phases.
* Lines 347–393, 528–560: observation base = SHA-256 of sorted JSON mapping
  aggregate marker, Argo and O02 grid paths to hashes plus definition digest;
  window/case or gap/window/phase appended. L products indirectly bound through
  marker; B0/control compact and native identities, selected route, actual dates,
  initial fields, O01 weights, active/support masks, basis and pair files,
  config and imported helpers absent as independent inputs. O02 binds its own
  area/H/coordinates. The original 346–383 hashed executing file bytes;
  recovery and current code hash the original archive. Only later writers
  also record actual source, not checked at reuse. A parseable matching key
  returns result even if incomplete or altered. Malformed JSON takes an
  archive/recompute path; different key raises. Observation marker 604–616
  is not revalidated there on reuse. External publication checks are stronger
  than these runtime checks. The historical report's “bind inputs” is therefore
  limited to listed dependencies, not all inputs.
* Lines 936–1053 and 1097–1159: spectra bind aggregate marker + observation
  + definition and append window/series/mode or cross/source labels; long
  statistics bind marker + definition and phase/window. Neither uses B
  comparisons. Geometry/group definitions and actual code can still go stale.
  Recomputed all 42 observation, 112 spectral and 14 long keys including
  suffixes, checked complete flags, source sidecar/inline versions, marker
  product hashes and L publication seal. No inconsistent retained record.
* Focused search found the same literal fallback at
  [damping_response.py:36–52](../src/ssta_model/analysis/damping_response.py#L36)
  in J2 analysis archive 5d6be6c0… and publication bc5a98f5…; no equivalent
  signature gate there. [Complete flux](../src/ssta_model/analysis/complete_flux_response.py#L83)
  selects the requested case or explicit control on miss (but only checks
  compact cells); [D](../src/ssta_model/analysis/unreconstructed_response.py#L286),
  [E](../src/ssta_model/analysis/forcing_representation_diagnostics.py#L596),
  [F](../src/ssta_model/analysis/f72_response.py#L78) read named compacts
  directly and load controls separately; [N](../src/ssta_model/analysis/fixed_depth_response.py#L31)
  names both phases. No second derived_json implementation found in analysis.

### Isolated characterization

[Tests](../experiments/a01/synthetic.py) compile only actual selection AST,
key assignments and cache helpers in temporary roots. Native fixture and
identity operator are stubs; no historical aggregate, writer or entry point.
The current J2 loop is also compared for each selection. Fixture values are
labels, not scientific parameters. [Observed output](../runs/a01/synthetic.json).

| Fixture | Required safe outcome | Actual B0 / control (original and current unless noted) |
|---|---|---|
| Both present | 11 / 22 | 11 / 22 |
| B0 absent | stop or verified B0 | **22 / 22** |
| Control absent | verified native control only | 11 / 22, no authentication |
| Neither compact | stop or recover each separately | **22 / 22** |
| Wrong B0 phase | reject | 11 / 22 accepted |
| Wrong time | reject | 11 / 22 accepted |
| Wrong cell | reject | 11 / 22 accepted |
| B0 changed | invalidate B0 | selected 111 / 22; cached 11 / 22 |
| Control changed | invalidate control | selected 11 / 122; cached 11 / 22 |
| Executing computation changed | invalidate both | original rejects; current reuses 11 / 22 |
| False complete, wrong actual digest | reject | matching key returns 11 / 22 |

**A** theoretical exposure includes missing dependencies and incomplete marker
membership. **B** reproduced: substitution, unchecked coordinates and stale hits
above. **C** historical inconsistency: none found; different source versions are
accounted for. **D** demonstrated historical scientific error: none. These
categories are distinct from the final recommendation.

## Independent numerical identity

[Reconciliation](../experiments/a01/reconcile.py) streams 240 B state files.
For each case use its own indexed last saved temperature anomaly (K), not
a monthly mean, plus the shared verified zero initial field. Match native
latitude and longitude to corresponding initial grids (141 × 720 each);
flatten north then south. Select O01 model_volume_weights.npz rows by the
22,052 ordered O02 cell IDs; check positive row volumes and finite contributing
values, multiply each endpoint by the sparse volume matrix and divide by row
volume. This uses actual contributing columns rather than reevaluating
off-support active cells. Use O02 active overlap area (m²) for statistics,
fixed late-winter H (m), deep H ≥150 m. O02's own 1979–84 model clock is
**not** the B clock. Match Argo bounds and theta_prime_candidate to all
60 forcing labels February 2008–January 2013. Completed endpoints are
1 March 2008–1 February 2013; 1 February 2008 is the extra initial boundary.
L endpoint indices 349–408, predecessor 348, verified against all 480 dates
and both native-history ledgers; only L0 stores a separate forcing coordinate.
Compare L minus corresponding B, not developed state against zero-start as
if equal. Q3 uses 527 northern nodes and clipped volume mapping on 120 cells;
only 90 complete cells (|coverage−1| < 1e-6) are comparable to O02.
Verify their IDs by original index and whole coordinate. Q means use actual
elapsed-time trapezoids including prior boundary, not endpoint substitution.

| Difference in K | Shape per comparison | Max absolute | RMS | Nonzero / above 1e-12 |
|---|---:|---:|---:|---:|
| B0 reconstructed − retained | 60 × 22,052 | 0 | 0 | 0 / 0 |
| Reconstructed L0−B0 and L_control−control vs stored delta_T, delta_C | each 61 × 22,052 | 0 | 0 | 0 / 0 |
| B0 and control vs Q native / mapped | each 61 × 527 / 61 × 120 | 0 | 0 | 0 / 0 |
| B0 reconstructed means vs Q B_mean | 60 × 120 | 0 | 0 | 0 / 0 |
| B0 O01 vs Q complete | 60 × 90 | 4.441e-16 | 6.723e-17 | 3,385 / 0 |
| Control O01 vs Q complete | 60 × 90 | 1.3323e-15 | 1.3328e-16 | 3,353 / 0 |
| L0 and L_control retained vs Q complete | each 61 × 90 | 0 | 0 | 0 / 0 |

No first discrepant location/time at tolerance (null throughout). Small nonzero
differences are consistent with arithmetic order. No invented control compact.

Population temporal variance per cell, area-averaged; lag 1 uses paired
Pearson with each segment separately centered. Regional statistics use the
area-mean series. No calendar removal for this primary L table.

| Series | Global local K² | Deep local K² | Global local lag 1 | Regional K² | Regional lag 1 |
|---|---:|---:|---:|---:|---:|
| Argo_A | .181189 | .159940 | .575925 | .00102579 | .826938 |
| B0 | .042920 | .021705 | .793537 | .00059819 | .925296 |
| B_control | .060342 | .040635 | .845864 | .00067370 | .928650 |
| L0 | .044352 | .022883 | .796457 | .00058939 | .923508 |
| L_control | .062930 | .046550 | .848712 | .00065047 | .924895 |

These reproduce [L's table](v04l_long_historical_reference.md#same-date-adequacy-original-o02-geometry-not-a-new-target)
and applicable B/J2 entries. Across global/deep comparisons maximum differences
in local variance, local lag 1, regional variance and regional lag 1 respectively:
0 K², 3.34e-15 or less, 3.47e-18 K² or less, 1.00e-15 or less.
(L0−B0)/(Argo−B0) in variance is **1.03562% global, 0.85183% deep**,
within 1.18e-15 in fraction of the independent primary-history record.
Substitution would instead raise the displayed B0 variance by .01742175
and .01892905 K² respectively and reverse the displayed direction of the
L0 contrast. That is a counterfactual, not a measured error.

As a second check, [statistics replay](../experiments/a01/records.py) isolates
the hash-pinned original statistical_record body with current read-only helpers,
original O02 bases, pairs and V03-E masks. No historical writer or aggregation.
All 16,488 numeric B0 entries reproduced exactly; of 16,488 control entries
only 41 coherence correlations and one variance-pattern correlation differed,
maximum 2.22e-16. Includes EOFs, projections, similarities, regional summaries,
distribution and sensitivity records. This is a replay, not an independent
derivation of EOF methodology. J2 cell variance maps differ by 0 and
6.67e-16 K² or less respectively.

For Q3 subtract each series' five-year calendar-month means, weight by
intersection area. Local/regional K²: Argo .432469/.094125, ECCO mean
.161218/.110589, B mean .094083/.075730, B endpoint .101447/.081157,
control endpoint .293447/.269652. Complete-only local B0/control
.112137/.325373 vs developed .117201/.321497. Largest tested variance
difference from states.json ≤5.56e-17 K². The 21.8% local retention uses
B **mean**, not endpoint. No new causal, uncertainty or process attribution.

## Dependency and impact matrix

Classification applies to F11 identity, not a repeat of unrelated experiments.

| Conclusion / publication | Classification | Dependency and reason |
|---|---|---|
| B baseline, B1 response context | VERIFIED UNAFFECTED | [B analysis](../src/ssta_model/analysis/prescribed_subsurface_response.py#L220) precedes L; B0 map inputs and baseline variance/persistence independently matched. B1 physics not reassessed. |
| J2 damping contrast and matched controls, K/J2 and L historical context | VERIFIED UNAFFECTED | Same vulnerable selector feeds J2 lines 110–205, statistics, case-minus-B0 identities and figures. Distinct sealed cell maps and global/deep summaries prove appropriate baseline identities. No J2 trajectory rerun. |
| L initialization memory, finite response, variance gap, family 1 and family 2 map panels | VERIFIED UNAFFECTED | Explicit native phases, independent of vulnerable window. Both full difference fields exact; gap fractions matched. Budget and native heat calculations do not consume the window. |
| L same-date adequacy, variance/persistence, H/basin, EOF, coherence, sensitivity, family 2 bars/ACFs | VERIFIED UNAFFECTED | Directly exposed B rows at lines 550–562; figure_draft.py:87–108 reads those JSON records. Full B-row replay above, including the control. |
| L gap JSON, later coeval windows, long variance and prefixes | NOT DEPENDENT | Lines 564–602 use only L and observed fields; B rows only in first window. Long statistics read L aggregates, not B. Separate general cache risk checked by seals and keys. |
| L bands, source cross-spectra and family 3 | NOT DEPENDENT | L/Argo and L applied sources only. All spectral keys and outputs checked, not independent spectral re-estimation. |
| Q3 state, 21.8% local result and complete-cell initialization comparison | VERIFIED UNAFFECTED | [Matching](../src/ssta_model/analysis/ecco_match.py#L65) and lines 241–364 directly use sealed B and L arrays. Endpoint, mean and variance checks above. |
| Q3 no-transport contrast | VERIFIED UNAFFECTED | Explicit control path, native nodes, clipped and complete endpoints and variance independently matched. |
| Q3 process/correction bounds, evidence panels and block analysis | NOT DEPENDENT | Q's own matched fields and increments, not L cached B records; checked Q output digests and 120 northern tendency identities, not a new inference audit. |
| Maintained B/J2/L/Q3 numerical summaries and initialization interpretation | VERIFIED UNAFFECTED | Same numbers and direction as reconstructed; small history effect remains. Previous suggestion to proceed to V05 superseded by user postponement, not by changed science. |

## Proposed correction only

1. Introduce a versioned, explicit case specification: B0 → B0; B_control →
   control. Apply to both L and J2. Resolve and authenticate before cache
   access. Mandatory absence raises a case/path error; only explicitly
   supported native recovery may take the exact phase from its sealed index.
   Require both hemispheres, verified initial state, all receipts, hashes and
   completed dates. No fallback on corrupt or contradictory metadata.
2. Require case, experiment, units, variable, dimension order, finite supported
   values, ordered unique cell IDs, geometry, masks, real forcing labels and
   endpoints. For legacy phase-less files require exact digest-to-phase
   manifest binding, never infer from filename alone. Preserve the difference
   between endpoint and monthly mean.
3. Canonical schema-v2 manifests should fingerprint resolved route and bytes,
   native chain or compact, parent receipts and required product set,
   ordered dates, phase, operator/weights, areas, H, geometry, masks, bases,
   pairs, observations, effective configuration and analysis options. Bind
   actual loaded source and helper versions plus runtime dependencies separately
   from scientific-definition hash; record dirty bytes, not just Git HEAD.
4. Verify schema, exact membership, completion, result checksum from an
   independently sealed receipt and all dependencies on every hit. Reject
   mismatches with diagnostics; never rename, repair or overwrite historical
   caches. Legacy v1 remains read-only evidence, never automatic v2 hits.
   New authorized derivations go in a separate versioned namespace with
   explicit comparison and supersession records.
5. Turn all characterization cases above into fail-closed regression tests,
   including valid native control recovery, distinct B0 recovery, wrong
   hemisphere/order, changed native state, mask, weights, basis, config,
   helper, missing marker member and tampered result. No historical reanalysis
   indicated for F11. No correction, follow-on investigation or V05 started.

## Reproduction and accounting

From repository root, with the retained inputs and original project environment
(Python 3.11.6), use a **new** run name; do not use optimized Python:

```sh
.venv/bin/python -B experiments/a01/synthetic.py
OPENBLAS_NUM_THREADS=1 .venv/bin/python -B experiments/a01/reconcile.py independent_repeat
.venv/bin/python -B -m pytest -q -p no:cacheprovider tests/test_long_reference_analysis.py tests/test_ecco_comparison.py tests/test_damping_sensitivity.py -k 'not implicit'
.venv/bin/ruff check --no-cache .
.venv/bin/ruff format --check --no-cache .
```

10 passed, nine implicit cases excluded to keep the investigation offline;
lint and 439-file format checks passed. No broad integration or frontend build.
[Sealed run](../runs/a01/sealed/audit.json), 2,577 paths, SHA-256
`06fc3b2e236822ec403c86d5ad0ee81ae26df159290e0c7d60c919dab9c924b5`,
27.438 s / 765,689,856 bytes process peak RSS; synthetic JSON
`c05417a2f796321f3bf397b7649ad0813d26334e62417853564e2c3e5cdfc614`,
2.33 s / 104,267,776 bytes. Repeats include variable runtime fields.
Seven reconciliation attempts total 137.91 s measured inside scripts, highest
RSS 903,757,824 bytes. Development stops preserved: check1 incorrectly tested
the old O02 clock as B time; check2 requested an L0-only forcing coordinate
from L_control. Corrected the audit assumptions from source, not historical
data; verified actual clocks using indices and ledgers. Only sealed is
authoritative. Audit outputs 18.28 MB before small closeout manifest, below
250 MB; no integrations, downloads, archive restoration or scientific writes.

[Closeout hashes](../runs/a01/closeout.json) bind utilities, findings, report,
local evidence and authorized append-only document transitions. Original live
document bytes remain available at the audited Git object. Historical manifests,
reports, caches, execution archives and receipts were not changed.
