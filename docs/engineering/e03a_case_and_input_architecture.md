# E03a · Canonical paired case and scientific input admission

**29 December 2026 · Outcome B.** The configuration and input boundary is
ready for E03b, not a new ocean command. Both hemispheres admit the
authenticated fixed-H B0-equivalent pair with wet-pairs-v2; only the
synthetic pair was advanced. The principal trade-off is slower admission
and rechecking rather than weaker evidence.

Reference: clean main 089d1ff5885c919dff8f4581ca4a8f9666cef9fe,
[E02b](e02b_performance_baseline.md), [E1–E11](e02b_equivalence.json).
Verified the completion SHA-256
8c17cac7669340cb287e520d6ac08fc878ae9a404eb042a6d066dd72c08f4307,
2,813 products, authorized transitions, benchmark reconstruction and
push 52417774316 (both Python jobs 1,267 passed, 15 skipped, frontend
77 passed). Before source edits, archived only Git source, configuration
and tests under runs/e03a/reference and froze scope, controls, identities
and rollback in the local declaration. No ocean datasets copied.

## Ownership and migration

| Concern | Before | Prospective boundary |
|---|---|---|
| B parameters | Legacy baseline TOML and experiment defaults; E02a already supplied a pinned B case, but portable resolution was separate and repeated | [Plan](../../src/ssta_model/prospective.py) expands the [frozen B configuration](../../configs/v04b_prescribed_subsurface.toml) once through [the existing case type](../../src/ssta_model/b_case.py). The portable adapter uses the same four resolved records for construction and comparison. |
| H and circulation | Historical transport context, baseline and display-era caches, merged with forcing and comparison preparation | [Direct extraction](../../src/ssta_model/data/scientific.py) reads pinned supplied native and E3 parent products. No raw preparation or fitted fields. |
| Annual24 | Numerical provider class inside the V03-B2 experiment | [Labelled pair and provider](../../src/ssta_model/data/annual24.py); the old module re-exports the identical class. |
| Provenance and time | Per-month package scans, historical order rebuilt repeatedly; old driver also scans per frozen entry | One ordered immutable tuple and canonical JSON identity per admission. Keep source checks, original runner hashes and independent v2 receipts. |
| Execution and publication | [MonthlyRunner](../../src/ssta_model/fixed_layer_baseline.py), case-specific controls, [portable fixture](../../tests/portable_history.py) and [journal](../../src/ssta_model/accepted_history.py) | [Qualification adapter](../../experiments/e03a.py) supplies admitted inputs to that same fixture and guards the existing transaction contract. No shared orchestration or general writer yet. |

The old [baseline](../../src/ssta_model/baseline_sst.py),
[historical transport](../../src/ssta_model/historical_transport.py),
[B experiment](../../src/ssta_model/prescribed_subsurface_experiment.py) and
[long reference](../../src/ssta_model/long_historical_reference.py)
are not redirected. Historical B revision 85fcf48863dd478cb6b6b82d7a8638f629582cac
and legacy core-only-v1 records remain distinct from prospective
masked-muscl-mc/wet-pairs-v2. Compact historical analyses retain their own
seals, exact-path retirement ledgers and original-layout requirements.
For rollback use the original Git revision and its dependencies in a
separate checkout; never edit a sealed receipt or resume one identity as
another. The E02a-4 adapter and package hashes necessarily change here;
old fixture roots remain readable under the frozen route only.

### What the plan means

Only the half-day B0-equivalent and matched transport-free thermal control
are admitted, north and south, with explicit NumPy or native selection.
B1, D1, historical L0, quarter-day verification and legacy previews are
not new commands. The inherited synthetic directory labels L0/L_control
are a file-layout translation only. Each month is north control, north
B0, south control, south B0. The first label (January 2008) supplies the
initial bracket, not an extra integration. The real plan has 240
transactions, 1 February 2008 through 1 February 2013 exclusive; portable
has eight through 1 April 2008 exclusive. Exact zero initial K anomaly,
float64, active mask and missing cells are bound. B0 uses both same-member
float64 control endpoints, a zero incoming anomaly and the full paired
sink. Control has no advection, obduction or donor.

Fixed late-winter potential-temperature anomaly, γ =
16.072239642825945 W m⁻² K⁻¹, κ = 1000 m²/s, ρ = 1025 kg/m³,
cp = 3990 J kg⁻¹ K⁻¹, CN/ABA, CG rtol 10⁻¹⁴, atol 0, maximum 500
iterations, absolute-face CFL .25. The request retains the original
solver guards; check the constructed scheme, active graph, coupling
clock, backend, tolerance, damping, conductance, exchange and effective
record, not just a TOML hash. Preserve all [E02b gates](e02b_equivalence.json)
including E02a3-OBS-01. No thresholds changed; γ = 16 remains future V05
only, never a historical or engineering override.

### Data, paths and identity

- Use an absolute, non-symlink checkout, not cwd. Config and source live
  there. The [M04 resolver](../../src/ssta_model/data/original_sources.py)
  remains authoritative for original keys, mapping, sizes and hashes.
  Prepared CNES logical data names use the same required-data-file policy
  and independent E02b SHA-256 pins, not a fabricated M04 relocation.
  SSTA_DATA_ROOT replaces data, not the repository. Never search an alias
  or sibling. Reject competition with a checkout copy, traversal, missing
  and changed bytes. The two exact Annual24 files per hemisphere remain
  under checkout-relative runs/scientific_analysis, not the data root.
  Alternative-root evidence is disposable, not a physical dataset move.
- [Fixed H preparation](../../src/ssta_model/data/model_inputs.py),
  [circulation preparation](../../src/ssta_model/data/circulation_selection.py)
  and [mean-gradient heating](../../src/ssta_model/data/ekman_mean_gradient.py)
  are upstream, not repeated. The extracted arrays preserve latitude and
  longitude order, active area A in m², H in m, volume AH, all-child
  eligibility and known outer faces, signed east/south transports in m³/s,
  native wet pairs including the seam, per-cell divergence, up/down rates
  and λ. The same [array-only block and projection functions](../../src/ssta_model/data/preview.py)
  retain polar reduction, harmonic face conductance and sparse line
  structure. Their display-era module name does not require display assets.
- Annual24 uses exact hemisphere score/map pair hashes and labelled 574-month
  calendar, modes 1–24, original standardization, ordered turbulent and Ekman
  slopes in W/m² per standardized PC, no intercept or refit. The B bracket
  selects 61 labels. B1 disabled-source lineage, observation comparisons,
  S01 reports, retained historical destinations, location files, viewer
  exports and retired paths are not scientific inputs for admission.
  Historical containers **are** required where they hold those coefficients.
  The array-only [synthetic generator](../../tests/scientific_inputs.py) is
  independently pinned to the original discrete fields, maps and graph;
  floating trigonometric diffusion coefficients are reconstructed locally
  and their actual bits bound separately.
- The absolute output directory is chosen by the caller, outside scientific
  identity. Use fresh scratch for builds; a new cache must not exist, and
  reuse requires a trusted external implementation pin, not a matching
  sidecar alone. The manifest binds compiler/version/options, C source,
  wrapper, build and actual library bytes. Do not copy caches between
  identities. A native cache hit with changed toolchain is not a fallback.

### Execution boundaries and limits

Initial admission checks Git revision, source set and actual blob contents
against the selected tree, hashes the package, configuration and portable
adapters, then compares them again with the prepared state. Normal access
uses HEAD. Development qualification explicitly uses the staged Git tree,
recording both its ID and base revision. It is not a historical snapshot
claim. The canonical string, frozen cases and schedule are immutable;
mutable scientific arrays are fingerprinted and rechecked, not assumed
immutable. Prepared inputs and output location are separate. No reliance
on timestamps or lengths.

New or resumed synthetic histories compare the expected identity with
inputs.json under the writer lock. The guarded journal checks the order,
manifest, loaded implementation, source set, effective runners, in-memory
inputs and complete prefix before acceptance, and again on final prefix
verification. The independently supplied monthly contract still verifies
file membership, dependencies, brackets, timestamps and audits. The
existing [code scans](../../src/ssta_model/boundary_consistency.py) and
numerical checks remain. No scan is removed on a cache hit. E03b must
enforce the same boundaries for a shared runner, including revalidation
before final publication. No real scientific publication path is approved.
This is content checking at defined boundaries in a trusted, single-writer
checkout, not a sandbox against malicious concurrent edit-and-restore,
in-memory code injection or a compromised compiler. Use a fresh process
from the verified revision. Do not develop in a running execution tree.

## Qualification evidence

The real-data check separately constructed both controls and B0 runners
in preflight-only mode on **both backends**. Compared exact coordinates,
fields, support, connectivity, packed arrays, projected diffusion, source
pins and reconstructed heat for February/March 2008 and February 2009
against [E02b](e02b_baseline.json) and its authenticated retained evidence.
No real step. The signed projection cache was consulted only by the
independent verification script, not by extraction. Preserved geometry:

| Grid | Active / E3 | SHA-256 |
|---|---:|---|
| North 141×720 | 60,172 / 44,177 | 6fa2cac83190bf3f0784c72ba8858a3062094faf01998204b5fd61076652ced1 |
| South 141×720 | 69,193 / 66,380 | 890deeb7143baefaf4cad23e813a8cb616e17bdbeea034c769488cec278979e7 |

Three serial complete synthetic comparisons per backend plus one matched
restart per backend. The old source ran in a separate interpreter from
the Git archive, not from the candidate import path. Native comparisons
reused the exact archived build, binary SHA-256
ff5128627d83435763206835f77e2410a911272637114834a47cb240fa8749e6.
[Comparator](../../experiments/e03a_compare.py): identical 140-file relative
sets per history, receipt membership, bracket dependencies, decoded NetCDF
and finite float64 bits (including signed zero), NaN masks, state differences,
process tendencies, physical audits, quadratic work, stable scientific
JSON and effective case metadata. Exclude only the independently verified
revision-specific code map and elapsed counters from monthly comparison.
Container bytes and publication timestamps are not cross-run identities.
The original portable audit and cross-backend regression remain active.

A first resumed-versus-uninterrupted comparison reported a difference:
the first March solve in each runner had matrix_reused=false rather than
true. A fresh process state must rebuild the system. Repeated the identical
February cut on the archived revision rather than excluding that field.
Both matched restart comparisons passed unchanged, with all four February
markers intact. No unexplained numerical discrepancy.

[Negative controls](../../tests/test_e03a.py) and retained
[case](../../tests/test_case_qualification.py),
[M04](../../tests/test_original_sources.py),
[journal](../../tests/test_accepted_history.py) and
[optimization-mode](../../tests/test_verification_modes.py) tests cover
configuration, effective damping, diffusivity, timestep, backend, scheme,
support, mask, coordinates, H, geometry, exchange, mode sign and map pair,
month, wrong control, member and stale manifest, schedule length/order,
missing/extra/replaced sources, changed configuration, same-size data
and binary replacement even with a matching sidecar, bad prefix, invalid
relocation and retired-root refusal. An isolated source checkout with
separate Git metadata succeeds from unrelated cwd without data, reports,
frontend, API, plotting or historical experiment imports. Removing a
required scientific product fails. Existing -O/-OO protection remains.

### Limited regression check

Same M1 and single-thread environment as E02b, fixture output and checks
preserved, alternating backend order, n=3 each. [E02b sample clock](../../experiments/e02b/common.py);
elapsed median [min–max], no trimming. Reference before candidate, no
cold OS-cache guarantee. Main timings exclude imports and initial compile.

| Seconds | Original | E03a |
|---|---:|---:|
| NumPy pair incl. admission | 2.480 [2.435–3.435] | 4.784 [3.928–5.081] |
| Native pair incl. admission | 2.935 [2.369–4.117] | 4.541 [3.566–5.947] |
| NumPy completed re-entry | .164 [.163–.180] | .746 [.549–.783] |
| Native completed re-entry | .207 [.204–.213] | .472 [.463–1.247] |

NumPy-trial subprobes in ms: one previous case .718 [.705–2.27] vs
four-case plan 1.04 [.905–1.10]; north synthetic construction 1.54
[1.53–4.78] vs construction plus validation 4.25 [3.60–5.46];
Python package scan 31.3 [30.1–50.1] vs expanded inventory 55.2
[44.3–76.6]; copying eight existing labels .0021 [.0016–.0172] vs
building eight canonical labels .0031 [.0030–.0040]. Different work,
not speed ratios. Candidate admission 198 [184–236] / 355 [212–507]
ms and recheck 53 [33–58] / 64 [42–69] ms NumPy/native respectively.
These calls overlap with totals. The original fixture scanned 255 Python
files nine times. E03a retains eight monthly scans of 257 Python files
and performs 13 inventories of 262 files (initial, post-build, adapter,
two prefix and eight acceptance checks), plus Git blob checks and prefix
reads. No source I/O reduction. Extra verification and larger receipts
cost time; this cannot predict global throughput or justify removing guards.

## Command and evidence matrix

Use an editable checkout with Git and development dependencies, assertions
enabled, outside unrelated jobs. From the repository root:

```sh
python -m pytest -ra tests/test_e03a.py tests/test_portable_history.py
python -m experiments.e03a "$PWD/runs/e03a-portable-new"
python -m experiments.e03a_compare /absolute/reference/output /absolute/candidate/output
python -m pytest -ra
ruff check .
ruff format --check .
```

| Command / interface | Purpose and environment | Inputs → writes | Verification / status |
|---|---|---|---|
| experiments.e03a | Local Python, Git, NumPy; portable qualification | Pinned config and fixture → chosen absolute synthetic history | Explicit matching identity for re-entry, v2 acceptance; not real B |
| prospective.admit(root, "numpy") | Scientific read-only preflight in editable checkout | Exact CNES and Annual24 pairs → in-memory records | Verify after creation and before reuse; no output, no integration |
| prospective.admit with native backend | Same plus compiler and private cache | Same products → build only | Supply cache and trusted expected pin for hit; never fall back |
| experiments.e03a_compare | Same-build cross-revision comparison | Two independently validated output roots → count on stdout | No file writes; not a substitute for validating each journal |
| Archived B/L scripts | Historical scientific reproduction only | Original revision, layout, dependencies → original experiment-specific destinations | Separate permission and eligibility; never target existing evidence |
| Legacy preview / API | Application environment only | Display assets and caches → application products | Not a benchmark, scientific restart or approved replay |

The local runs/e03a evidence includes freeze, archived reference, exact
admissions, matched restart and timing scripts, source transitions,
test logs, Actions and final receipt. To reproduce the cross-revision
comparison, archive the named base's src, configs, tests and experiments/e02b;
run its tests.portable_history.run in a separate interpreter with the archive
and its src first on PYTHONPATH. Use fresh outputs and the same trusted
native build when applicable. Compare only matching cut/schedule pairs.

## Decision and obligations

[Register](engineering_findings.json): 13 verified, five partial and five
open. Historical exposure and original verification requirements remain
in the [immutable audit](e01_original_findings.json).

- ENG-005 partial: canonical paired settings and effective comparison;
  E03b must bind shared execution and E03d qualify scale.
- ENG-006 partial: extracted arrays and forcing without historical setup;
  E03b still needs runner-level import and sample-site separation.
- ENG-007 partial: canonical data access and explicit prepared locations;
  E03c classifies mixed historical commands, E03d tests deployment.
- ENG-008 partial: bound schedule, source, binary and guarded restart;
  E03b must preserve mutation detection through shared orchestration.
  No historical scan removal or performance closure.
- ENG-009 partial: corrected active entry points only; E03c retains the
  wider historical documentation audit.

Reopen on any failed gate or scope expansion. E03d retains independent
representative command, scale and portability tests. ENG-014 stays open
for E04. No E03b runner, E05 redesign, visual restoration, new physics or
E06 holdback use.
