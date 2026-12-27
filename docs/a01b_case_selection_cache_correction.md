# A01b — prospective case selection and cache integrity, 2026-12-28

**F11 resolved prospectively.** The authorized intervention changes offline
selection and reuse, not physics, production configuration, the estimand or
the [A01 findings](a01_historical_result_identity.md). The original register
at 00f50d8 has SHA-256
`2bbf6a8f11349193602d355b33374dae7592be0013a0e77e353b80cb72e136f2`;
the [live register](a01_findings.json) preserves the earlier disposition
inside F11. No other finding is adjudicated here.

## Selection before reuse

Previously both analyses could return native control for a missing B0
compact file. L could reuse a window without binding the B trajectory, or
accept a partial aggregate inventory. Now [both callers share a resolver](../src/ssta_model/analysis/reference_cases.py):

* B0 → B0; B_control → control. Authenticate the approved B integrity manifest,
  publication binding, definition and exact product paths and bytes. A legacy
  file without phase attributes is identified by its sealed mapping, not
  shape. Explicit contradictory metadata, a present but unbound or corrupt
  compact file, or an unknown case fails. A new publication needs an explicit
  reviewed trust pin; simply adding a control compact file is insufficient.
* Prefer the requested compact endpoints; if absent reconstruct **only**
  that phase from its authenticated index and native files. Primary history
  explicitly needs native states. Check temperature anomaly in K, dimension
  order, ordered unique common IDs and geometry, coordinates, hemisphere,
  active support, accepted months and time order. The zero initial condition
  on 1 February 2008 is not an observation. February 2008–January 2013 forcing
  yields 60 endpoints on 1 March 2008–1 February 2013, not monthly means.
  Concatenate north then south and apply the original sparse volume weights.
  The actual arrangement is compact B0 plus native control.

## V2 schema and lifecycle

[Private stage protocol](../src/ssta_model/analysis/reference_cache.py):
under `runs/scientific_analysis_v2/`, L uses `v04l/{aggregate,primary,observations,long,spectra}`;
J2 uses `v04j2/response`. Each directory is one transaction. No independent
phase, window or file hits. SHA-256 of compact, key-sorted JSON (finite
numbers, ordered lists) identifies the following dependencies:

* `schema=ssta.reference-stage/2`, experiment and stage; `definition` has
  files (relative path → byte SHA-256), options and cases including requested
  label, phase, route and actual inputs. As applicable this covers production
  receipts and seals, parent identity, native states and ledgers, configuration,
  time vectors/windows, Argo observations, common grid and support, areas,
  depth, masks, exchange geometry, weights, bases and sampled pairs.
* `implementation` hashes live modules including numerical, projection,
  regional, geometry and I/O helpers, not an archived proxy or Git HEAD.
  Source edits including dirty edits invalidate reuse. Source-defined options
  are covered by those hashes. Loaded module paths and comparable function
  bodies are checked; use a fresh process, not hot reload. `runtime` records
  Python, NumPy, SciPy, xarray and netCDF4 versions. Whole-file hashing can
  conservatively reject harmless edits. Unrelated Git history, prose, UI,
  plotting style, host paths and timestamps do not define these statistics.
  Review the explicit helper inventory when changing computational imports.
* Build privately in a unique sibling directory. Derived JSON binds schema,
  signature/product key, completion, result structure and result checksum.
  Require the independently enumerated files (L respectively 6, 11, 42,
  14 and 114; J2 16). Write `complete.json` last with schema, complete flag,
  dependencies, signature, product hashes and integrity over the other fields;
  publish by atomic directory rename. On reuse recompute dependencies,
  membership, envelope checks and hashes. Interrupted private work is neither
  reused nor automatically deleted. Conflicts fail; preserve the conflicting
  tree and use a separate workspace for a different build. Checks detect
  ordinary corruption, not a malicious rewrite of payload and checksums.
  Assume stable inputs during execution. Local markers are not publication
  seals; historical trust derives from independently fixed digests.

### Migration and reproduction

No v1 migration. Inspect original results with their archived execution
sources. The A01 utilities now bind the characterized implementations to
those archives. Use a fresh destination for any replay. The L analysis CLI
retains its actions; by default derived phases require the v2 aggregate.
Explicit `--sealed-parent` on observations, long, spectra or figures selects
the verified published L aggregate as read-only data, **not** legacy cached
statistics. Figures require verified corrected stages; J2's analytical input
is separately authenticated. Historical verification and Q3 inspection
remain historical. No historical writer was run.

M03 L and M02 J2 native inputs are not fully local. Full native rebuilds
and figures requiring those stages were not attempted. Missing inputs block
reuse, not permission to restore them. J2 preflight rejected the absent
February 2008 J2-L north model state; sealed L derived preflights reached
the expected missing v2 stages. No historical cache was regenerated or
corrected cache populated on scientific data. Transaction, restart, changed
dependencies, semantic corruption, both compact cases and missing cases
were tested in [isolated fixtures](../tests/test_reference_integrity.py).

## Read-only scientific regression

From the repository root, run
`OPENBLAS_NUM_THREADS=1 .venv/bin/python -B experiments/verify_a01b.py`
and retain stdout at a **new** path. The [verifier](../experiments/verify_a01b.py)
checks A01 evidence, IDs, dates and published values. Differences below
are absolute in K; nonzero counts include roundoff. Limit 1e-12 K.

| Comparison | Shape | Maximum | RMS | Nonzero | Over limit |
|---|---:|---:|---:|---:|---:|
| Compact vs native B0 | 60 × 22,052 | 0 | 0 | 0 | 0 |
| L0 − B0 vs published ΔT | 60 × 22,052 | 0 | 0 | 0 | 0 |
| L_control − control vs published ΔC | 60 × 22,052 | 0 | 0 | 0 | 0 |
| B0 vs Q3 complete | 60 × 90 | 4.4408921e-16 | 6.7229423e-17 | 3,385 | 0 |
| Control vs Q3 complete | 60 × 90 | 1.3322676e-15 | 1.3327778e-16 | 3,353 | 0 |

For L and J2, both B arms × 16 groups: maximum absolute differences
were zero for area-mean local variance and regional-mean temporal variance
(K²), and both local and regional lag-one autocorrelations (dimensionless).
Both J2 local variance maps matched exactly. The batched sparse operation
preserves the published evaluation order. No material discrepancy. The A01
synthetic output matched byte-for-byte; isolated reconciliation matched
scientific sections (inventory and resource metadata are run-specific).

## Verification and receipt

Focused and broader tests: 153 passed, nine implicit-update cases excluded;
18.95 s wall, 332,038,144 B peak RSS. Ruff check and format check passed.
No integration, download, external storage access, restoration or new dependency.
Final comparison: 31.54 s, 1,248,624,640 B peak RSS; context 0.393 s,
compact B0 0.060 s, native B0 1.889 s and control 3.126 s including validation.
These are measured costs, not a cold-cache benchmark. A01 replay 25.08 s,
964,804,608 B peak RSS. Retained audit data including replay under 5 MB;
no large scientific writes; transient peak disk not independently sampled.

[Local completion receipt](../runs/a01b/completion.json) binds the tests,
output identities and change ledger. Of 2,586 pre/post identities only seven
changed: both live research documents (append only), register, two A01
utilities and two live analysis modules. Exact predecessors verified against
00f50d8; the receipt also covers files outside that inventory. A01 closeout,
report, original seals, execution archives and scientific inputs unchanged.
SHA-256 anchors (generated evidence stays outside Git):

- Before: `ead33f3a2eabb61acb716605f96914cd29b5b2e16a19b3bdff0573c2e23d1de5`
- After: `8c073f86272cabf31579c4836831cd76984f284f66feb60cadd83507794e1fb0`
- Verified comparison: `135ec60a5bc4f5589a63c7545a6bcace3a50ae5ff30889f9a1c970e7beedf2c7`
- A01 replay: `f064cf5c58cb3b50326860d332c88e5ae67b8801f6dce0dfc5de7e8227025a03`

A02 not initiated. V05 remains postponed.
