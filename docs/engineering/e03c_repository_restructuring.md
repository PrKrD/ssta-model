# E03c · Selective repository restructuring and historical isolation

**29 December 2026 · Outcome B.** The maintained pair no longer loads the
offline NetCDF preparation pipeline or retirement policy to hash a file.
Historical defaults now have a separate owner. The supported command,
scientific settings, numerical routines, analysis oracles, journal and
legacy dispatch are unchanged. Representative execution is not qualified.

[Command and ownership catalogue](command_catalogue.md) ·
[Source transitions](e03c_source_transitions.json) ·
[Execution diagram](../architecture.md) · [Register](engineering_findings.json)

## Reference and scope

Clean main, upstream and remote matched [E03b](e03b_shared_scientific_runner.md)
at 7b025f89a4072f7bc484eb98c984fc3203a95ffc. Verified the prior completion
SHA-256 0719338f333e38ca06773cc2816d2caf0d22d791316ec049889e7578e96dd923,
3,817 products, live transitions against parent bytes and
[push 52471116875](https://github.com/PrKrD/ssta-model/actions/runs/52471116875)
(1,318 passes and 15 skips on each Python job, frontend 77). Before edits
checked 703 archived paths against the working tree and froze the comparison,
rollback and migration in runs/e03c/declaration.json. About 190 GiB free,
incremental budget below 1 GB. No dataset copies or historical integrations.

The local inventory covers tracked names and 1,252 inspected text files:
imports and public definitions, executable and dynamic paths, source lists,
registries, package/build/CI settings, tests, documentation and application
references. It is not a deletion list. After migration there are 266 package
Python files, including 143 under analysis, 220 experiment Python files,
80 tracked configuration entries and 133 Python test files. The catalogue
classifies entry families by responsibility rather than inferring safety
from a filename. Preserve mixed and unclassified routes pending evidence.
[M04](../m04_globetest_retirement.md) and the [retention policy](../scientific_data_retention_policy.md)
govern layout and eligibility; no separate M05 document was found in the tree.

## What moved and what stayed

| Before | Now | Why |
|---|---|---|
| Preparation and retirement modules supplied equivalent 1 MiB streamed SHA-256 readers. | [File identity](../../src/ssta_model/file_identity.py) owns exact paths and the shared digest. Retirement re-exports both. Maintained consumers use these directly. | Identical bytes, exceptions and symlink rejection. No ledger policy or data processing on import. The original preparation checksum stays in its self-hashed two-file pipeline. |
| [Month](../../src/ssta_model/monthly.py) imported preview history, baseline settings, targeted locations and convergence forcing on legacy branches. | [Historical defaults](../../src/ssta_model/historical/monthly_defaults.py) delegates only the omitted arguments. | Same class, calendar, source index, sites and failures. Admitted cases provide every dependency explicitly. |
| B qualification imported re-exports from two experiment drivers. Headless preflight imported synthetic audits. | [B qualification](../../src/ssta_model/b_case.py) uses canonical types. [Headless](../../src/ssta_model/headless.py) loads portable checks only for execution. | No parallel implementation, public command or output change. |

The ledger maps multiple source and destination records, including compatibility
exports and unchanged pipeline endpoints. The separate local transitions
record covers documentation-only changes, exact prior bytes and additions
including the ledger. The completion receipt binds the tested tree and push.

**Retained by design.** Core and data preview names also own shared numerical
factories and projection. Moving them would affect explicit application cache,
heating and audit inventories. Keep the compiler wrapper, C source, flags,
physics, configuration, historical B/L and rejected V02 drivers in place.
Historical source manifests can cover the entire package: unchanged arithmetic
does not make a new tree interchangeable. Keep core-only-v1 apart from
wet-pairs-v2. Keep independent dry-face, divergence, QR, projection, thermal,
signed heat, quadratic, observation, clock, file membership and physical
checks separate from the calculations they test. No display restoration,
seal rewrite, source alias search, data movement or E06 holdback use.

## Qualification

Separate fresh interpreters loaded verified archive versus checkout sources.
Both used the same pinned compiled library, one-thread settings and
[E02b acceptance rules](e02b_equivalence.json). For each backend, compare
three full 6×12 histories, complete re-entries and matched fresh restarts
after northern control and after February (one and four committed cases).
Use the [decoded comparator](../../experiments/e03a_compare.py) on output
directories and [cross-backend checks](../../tests/test_portable_history.py).
Local trial, compare, work and ocean scripts retain the exact protocol.
Only volatile timing/receipt times and separately checked revision identity
were distinguished. First March control matrix reuse remained true after
continuous execution and false after February restart.

- **10/10 matched histories** with eight transactions and 140 files each;
  five cross-backend pairs passed. Exact finite float64 bits, signed zero,
  missing support, timestamps, state differences, tendencies, solver and
  advection ledgers, signs, control dependencies, budgets and proofs matched.
  Recomputed quadratic work/change/error matched across all 80 cases.
  Maximum cell closure 3.331e-16 K, boundary relative error 3.078e-16,
  heat-change relative error zero. No accepted prefix was replaced.
- **Real admission only:** eight combinations of backend, hemisphere and
  phase, 141×720 grids, 240 ordered transactions. Cases, masks, projected
  geometry, exchange, initial arrays, Annual24 and product identities matched
  E03b, accounting separately for source revision and authenticated binary.
  Month entry was trapped. All 20 M04 originals verified locally. Neither
  USB nor a sibling was consulted by the supported pair.
- **Historical compatibility:** both trees independently checked 143 baseline,
  153 N03 and 66 V02-R registered records, the same 14 registrations (seven
  visible), legacy locations, settings and 1,916 L keys. Two readers returned
  identical endpoints on four authenticated synthetic cases. Baseline verify
  passed. The retained L history has 1,916 older accepted records and zero
  v2 committed heads; status also reports historical completion. This is not
  an empty run or eligibility to resume. Never infer v2 acceptance from that
  progress flag. Historical B sibling checks and old source seals remain
  original-layout only.
- [Boundary tests](../../tests/test_e03c.py) reject changed baseline parameters,
  missing locations, altered failure plans, traversal and same-size comparison
  substitutions. Existing tests retain native, source, optimized-mode, data-root,
  journal and physical negatives. An unrelated cwd completed the package
  route without historical, application, test, observation or cache imports.
  The CLI-only checkout test omits unrelated assets. A fresh base-only
  editable environment passed pip check and eight synthetic transactions.
  Wheel inspection matched packaged Python and C bytes, import and help.
- Cross-checked the table against parsed registrations, request defaults,
  UI and resolved plan. Rechecked relative links and E00 archive/crosswalk.
  Use the catalogue for installation and test commands. Local Node 22
  clean install/build and 77 tests passed in a disposable tracked-source copy.
  npm reported existing Vite (critical) and transitive DOMPurify (high)
  advisories; no lockfile change, dependency upgrade or server launch.
  Treat application dependency remediation separately from scientific approval.

Local Python 3.11: 629 targeted tests passed; full collection 1,343,
1,331 passed, 12 retained-input skips and one existing Starlette TestClient
deprecation (unchanged from E03b). Ruff lint and format passed, 619 files.
Validated 486 local links and directory targets across ten edited documents.
The post-publication receipt records exact remote counts and the release
command checks without a self-referential commit hash.

## Verification cost passed to E04

[Exclusive-clock protocol](../../experiments/e02b/common.py), three serial
trials per backend, same output and pinned warm build. Full run excluding
admission, median seconds (MAD), E03b → E03c: NumPy 2.363 (0.007) →
2.500 (0.087), native 2.279 (0.078) → 2.423 (0.086). These small sequential
samples do not isolate causality or predict real-grid throughput. Loaded
package modules during portable execution fell from 38 to 36; this is a
count, not an import-time speed claim. Inventory rose from 265 files /
4,080,893 bytes to 268 / 4,082,009. Each run still made 29 inventories,
eight monthly scans, 58 prepared hemisphere records, 960 monitor calls,
ten prefix traversals and 44 receipt validations. Receipt sizes imply 730
logical file/dependency hash reads (about 20.1 MB), not physical disk I/O.

For n transactions (four per month), pre-accept prefixes plus new receipts
and final verification give **n(n+3)/2** checks. Every receipt embeds the
full identity, including month labels and ordered schedule, plus overlapping
source and case metadata. NumPy sample identity JSON grew from 87,540 to
88,272 bytes; eight marker files totaled 756,063 → 762,015 bytes. Holding
the first new receipt otherwise fixed and serializing only different requested
schedule lengths gave 95,098 / 95,249 / 95,551 / 104,007 bytes at n =
4 / 8 / 16 / 240. This is a serialization probe, not accepted evidence for
longer runs. At fixed source size the schedule is linear per receipt,
quadratic across receipts and potentially **cubic in cumulative metadata
bytes processed** when full prefixes are repeatedly read. Distinguish that
from quadratic product hashing at fixed product size. Measure parsing, hashing,
storage, observer and read costs separately; no verification was removed.

## Disposition and rollback

ENG-009 verified within the current route table and navigation scope only.
ENG-005/006/007 remain partial for E03d representative execution and
deployment; ENG-008 remains partial and ENG-014 open at E04. Totals:
14 verified, four partial, five open. Historical preparation, installation
outside the checkout and broader application eligibility remain distinct.
For rollback use the pinned predecessor in a separate clean checkout,
its editable environment, configuration, input pins and matching native
build. Use fresh destinations. For older experiments follow the original
report and source snapshot; missing prerequisites are not a waiver.

**Recommended immediate next action: E03d — equivalence, portability and representative-scale qualification.**
