# M01 — Conservative cleanup completion

The sixteen specifically approved actions completed successfully: **PACK-01
through PACK-15 and FINDER-REF**. No actions were skipped. No OPTIONAL, STAGE,
DUP or KEEP deletion, relocation, compression or consolidation was performed.
The [original reviewed proposal](../runs/maintenance/m01_storage_audit/proposed_cleanup_manifest_reviewed.json)
remains unchanged, independently of the
[append-only execution ledger](../runs/maintenance/m01_storage_audit/phase_b/execution_ledger.jsonl).

## Execution and measured recovery

Before removal, every approved exact path was checked for regular-file type,
symlinks, size, SHA256, modification time, inode stability and open handles.
Pack mtimes matched Phase A; all files remained stable through deletion.
No relevant active Git operation or operation lock was found. Both retained raw
wind-stress datasets matched the recorded redundancy-source hashes and original
relocation fingerprints. The Finder restoration backup matched its original
SHA256. Each deletion used one individually validated path, with no wildcard or
recursive removal. A final hash check preceded each unlink.

| Executed scope | Files | Exact apparent bytes removed | Allocated file bytes |
|---|---:|---:|---:|
| PACK-01…PACK-15 | 15 | 10,027,487,766 | 10,027,536,384 |
| FINDER-REF | 1 | 6,148 | 8,192 |
| Total | **16** | **10,027,493,914** | **10,027,544,576** |

The available and free counters were identical at these observations. Both roots
share a filesystem; their free-space figures must not be added together.

| Filesystem observation, ssta-model root | Available bytes | Decimal GB |
|---|---:|---:|
| Immediately before cleanup | 28,576,600,064 | 28.576600 |
| Immediately after cleanup | 38,601,551,872 | 38.601552 |
| End of verification | 38,667,923,456 | 38.667923 |

The immediate measured free-space increase was **10,024,951,808 bytes
(10.024952 GB)**. This is2,542,106 bytes below the removed apparent bytes and
2,592,768 below their allocated-file total. Audit output writes, filesystem
metadata/accounting and concurrent activity prevent assigning that small
difference to a single cause. No assumption about uniquely reclaimable APFS
extents or snapshots was substituted for measurement.

The later observed increase was10,091,323,392 bytes,66,371,584 above the
immediate increase. That is a global filesystem-counter observation, not evidence
of extra cleanup: only the sixteen approved files were removed. Background
activity or deferred accounting can affect it. Use the immediate **10.025 GB**
measurement as the conservative directly observed recovery.

| Repository | Before apparent bytes | Final apparent bytes | Before allocated bytes | Final allocated bytes |
|---|---:|---:|---:|---:|
| ssta-model | 37,071,711,443 | **27,045,307,247** | 37,569,810,432 | **27,521,708,032** |
| globetest | 37,482,822,082 | **37,482,815,902** | 37,532,057,600 | **37,532,049,408** |

Final combined apparent usage was **64.528123 GB**; allocated usage65.053757 GB.
These are metadata-walk estimates, including directory entries and existing
hardlinks, with the usual APFS shared-extent qualification. Small new maintenance
reports/logs explain why repository-size reduction is not exactly the sum of
removed file lengths. Measurements precede this completion document and final
receipt; those small audit outputs do not change the conclusion.

[Final measured results](../runs/maintenance/m01_storage_audit/phase_b/final_summary.json)
retain the exact snapshots and qualifications.

## Git integrity and preservation

Both repositories now pass `git fsck --full --no-progress` with exit0 and no
missing/corrupt object or invalid-ref errors. Removing the one approved
`globetest/.git/refs/.DS_Store` resolves its former `badRefName`/`badRefContent`
errors. Dangling objects were retained. No garbage collection, pruning,
repacking, history rewrite, force staging, untracking or configuration change ran.

HEADs remain unchanged:

- ssta-model: `aa182d034d02275229eddd18319dd27117c47e41`.
- globetest: `f3fb7ef74073ab21adeb0b186fdd4b01cc774795`.

Legitimate refs, reflogs, checkpoints, ordinary packs, loose objects, index,
configuration and the existing `REBASE_HEAD` retain their original bytes.
The existing sibling `.gitignore` modification is preserved exactly.

Immediately after deletion **all** nonapproved Git-file hashes matched. During
subsequent verification, the unrelated Finder metadata file
`globetest/.git/.DS_Store` changed from SHA256
`df876cae02b70983a342d49e91317d2cbc1fc442b3e19f6305c2a7afa544761c` to
`ead6d0d74067cdd4737fab1009f495ae171d72be0e23d1eb7082b7f0fa5a06b5`.
It remains in place. No maintenance code writes or deletes that unapproved
file; its writer was not observed. The discrepancy is recorded rather than
restored or concealed. All legitimate Git metadata still matches byte-for-byte.

## Scientific preservation and application checks

Existing read-only O02 verification passes: **11,534 original files and167
sealed O02 records** match. This includes retained numerical evidence and
scientific inputs/products. O01-T verification also passes, including original
O01 integrity, full joint support and the previously declared historical
layout-test source change. Both original raw wind-stress datasets were checked
again after cleanup. No scientific processing or model integration ran.

The historical V02-R CLI is **not reported as passing**. It stops at its old
whole-repository hash for `pyproject.toml`: O01 later added the existing optional
GSW dependency. The original failure log remains. Direct supplemental checks
then verify **3,962 sealed V02-R product records**, publication-source records,
all240 model/control monthly guard records, four recovery/confirmation guard
records, accepted refinement gates and original execution-source archives.
All original final V02-R package-module fingerprints still match; nine later
O01/O02 modules explain the expanded current package. Earlier snapshot
mismatches are listed explicitly, including intended V02-R changes, subsequent
configuration/test updates and incidental Finder metadata. No historical
manifest or execution fingerprint was rewritten to make the old CLI pass.

All **14 visible/archived pinned registrations** pass their original integrity
checks, including V02-R, original Baseline SST, N03 and all four Paint Drops.
The current preservation chain retains raw/processed scientific inputs,
O01/O01-T/O02, matched controls and original numerical verification evidence.
All optional-file and duplicate-candidate hashes remain unchanged after testing.
In particular, `globetest/.pytest_cache/finalize_sst_feedback.py` retains its
original SHA256 and remains untouched; no scientific interpretation of it was
needed to preserve it.

Lightweight functionality checks pass:

- ssta-model:20 existing API/pinned/layout Python tests and77 frontend tests.
- globetest:3 existing export/field Python tests and7 frontend tests.
- Both existing builds serve their HTML and referenced JS/CSS successfully over
  temporary loopback HTTP; Cesium worker assets remain present.
- The actual ssta-model read-only API catalogue and seven published child/case
  manifests return HTTP200, including the four Paint Drops.
- The sibling's existing64,109,469-byte runtime dataset parses successfully.

Pytest cache writes were disabled. No build, dataset export, simulation, run/clear
API request or new browser/WebGL study was performed. One initial sibling test
invocation used the wrong working directory and failed import collection; it
passed from the documented backend directory. The initial smoke harness also
needed to flatten the Paint Drops collection before requesting child manifests.
Those diagnostic logs remain alongside the corrected successful checks.

## Focused recurrence investigation

The fifteen files are interrupted Git object-ingestion containers carrying the
same two local wind-stress inputs, not fifteen independent scientific products.
Each retained complete payload or partial prefix was accounted for during Phase A;
the original datasets remain intact and hash-verified. Repeated interrupted
attempts explain the accumulating redundant containers.

Current `git ls-files --stage` contains neither dataset, and the available
all-ref/reflog path history shows neither current nor former `data/temp/` path
committed. Both current ignore rules and the existing historical commit
`6ec90d05a70b11cf794a257b18bcb9e3e4898579`, preceding the pack timestamps,
exclude `/data/*`. Therefore an ordinary ignore-respecting add of these
untracked files should not have selected them.

Existing `refs/agents/.../checkpoints/...` prove automated checkpointing was used
in this repository. They do **not** identify the process that created these
particular files. A force-add, direct object-ingestion or checkpoint path
bypassing normal exclusions is plausible; attributing the packs specifically to
Codex, VS Code, a manual staging command or another process is not established.
Visible repository configuration exposes no checkpoint-specific selection
policy. No unrelated personal configuration directories were searched.

**Recommended prevention:** keep raw inputs in the already ignored data tree;
stage explicit source/documentation/configuration paths and avoid forced staging
of raw inputs. Before publishing or checkpointing large file changes, inspect
`git check-ignore`, `git ls-files` and staged file sizes. If recurrence is observed,
separately review the checkpoint provider's ignore handling and binary-size
exclusions before it hashes inputs. Do not disable checkpointing or alter
configuration without approval. A read-only `git count-objects -v` is sufficient
to detect renewed accumulation; no automated deletion system was introduced.

## Retention guidance adopted

For subsequent experiment design, retain full-precision monthly scientific
states, necessary integrated process increments and compact heat/water-budget
and numerical monitors. Save detailed internal stages for explicitly selected
checkpoints and decisive failures. Reuse immutable raw inputs and geometry;
avoid redundant monthly reconstructions/window cubes. Keep preview retention
bounded. Archive superseded large diagnostics only with explicit justification,
original hashes and verified restoration; estimate storage before major runs.

This is adopted as guidance, not a retroactive retention change or automatic
cleanup policy. All remaining approved-plan groups stay in place. No V03 or
further scientific experiment began.
