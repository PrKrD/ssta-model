# Scientific data and generated-artifact retention policy

## Permanent evidence versus reproducible bulk

Preserve research source/tests/configurations/reports,compact quantitative values,
actual scientific decisions,source/units/coordinates/masks/reference conventions,
exact historical source versions,original integrity manifests/completion receipts,
acceptance/failure summaries and sufficiently detailed regeneration methods.
Retain irreplaceable raw inputs and all dependencies of the current reference,
observation target/operator,application and authorized next experiment.

A rejected/superseded label or an ignored/cache path does not make a file disposable.
Conversely,generated bulk arrays need not be retained forever once explicitly
authorized retirement preserves reproducibility and downstream dependencies.
No automatic cleanup is authorized by this policy.

## Required retirement procedure

1. Inventory both logical and allocated usage and actual free capacity. Do not follow
   symlinks outside authorized roots. De-duplicate hardlinks; APFS allocations are
   not uniquely reclaimable extents. Measure actual post-cleanup capacity.
2. Trace current configs/code/reports/manifests/receipts/operators/preservation checks
   and application/next-experiment dependencies. Retain uncertain files.
3. Protect all current required inputs and accepted reference comparisons. Raw inputs
   require either an independently hash-verified retained identical copy or a
   documented **verified exact-version recovery route**, including request,
   conventions,version,coordinates/dates,access requirements and expected fingerprint.
   A URL/product name is insufficient, especially for revised/provisional or manually
   subsetted products. Do not download large archives merely to prove recoverability.
4. Before deletion record exact root-relative file path,type,allocated/logical bytes,
   SHA256,experiment/original manifest,authorization/date,dependency conclusion,
   retained compact evidence,exact source/configuration/input fingerprints,
   regeneration procedure and original verification criteria. Distinguish bit-exact
   recovery from numerical reproduction; test inexpensive representative examples.
5. Save an immutable exact-path plan, revalidate each file and required-input
   exclusion, check active writers, and delete manageable individually verified
   batches only. Preserve outcomes/journal; no broad recursive deletion,git clean,
   reachable-object removal,history rewrite or unrelated user-change destruction.
6. Supplement—not rewrite—old integrity manifests/receipts with a checksum-bound
   immutable executed retirement ledger. Only exact authorized path+old hash may
   explain absence. Changed files and unexpected missing files still fail; required
   inputs never qualify for exemptions. New numerical-only regenerations need
   separate version/verification evidence, not altered old hashes.
7. Verify mandatory retained inputs,observation/reference/application dependencies,
   exact source/document versions,retirement-aware behavior and Git integrity.
   Report retained versus retired-output status accurately. Preserve user changes;
   stage only intended maintenance files. Keep unrelated incomplete experiments
   separate using reviewable stage-only document versions, or report a blocker.

## Current M02 registry and examples

[Retirement report](m02_artifact_retirement.md),[checksum registry](m02_retirement_registry.json),
[class/reproduction register](m02_retirement_classes.json) and[compact executed ledger](archive/m02_retired_artifacts.json.gz)
are authoritative for M02 only. Inventory classifications are NOT prefix-based
verification exemptions. Keep their source archives and exact older document
bytes even when bulk states are deliberately retired. Retain meaningful failed
and negative scientific results; do not silently discard or reinterpret them.

Use the explicit verification CLI documented in the report. Legacy whole-history
fully-retained verifiers are not expected to pass deliberate missing arrays;
current-input preflight must check actual required dependencies and independently
resolve exact retired paths. Old live-document/code version differences still
require their separately authorized original archives. Never add ignore-missing
or unrestricted hash exceptions to make a historical command appear to pass.

Future experiment planning should budget full-precision lossless monthly states,
necessary actual process increments/compact physical ledgers,selected detailed
checkpoints and decisive failures—not dense solver stages everywhere or duplicate
forcing cubes. Plan restart-safe execution and retention/potential retirement up
front,without automatically deleting any resulting artifact.
