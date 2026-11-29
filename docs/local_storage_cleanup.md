# Conservative local storage cleanup — 29 November 2026

Completed cleanup is distinct from the future archive proposal. Numerical code, API defaults, scientific configurations, source datasets, pinned products and unique validation evidence were not modified.

## Completed actions

- Viewer-only default: Variable Ekman circulation (PCs) OFF; atmospheric heat forcing, Ekman heating, horizontal advection and obduction remain ON. Original gamma/kappa defaults remain. Mean geostrophy and mean Ekman transport remain active; historical PCs still drive both heat sources. Saved experiment settings remain unchanged.
- Inventoried **27,877 files**, including ignored scientific inputs/results, installed dependencies, tool caches/build outputs, Git metadata, the tool sandbox and explicitly scoped task temporary logs. Source code, configuration, JSON/TOML manifests/provenance and NetCDF global metadata were inspected for file/directory references. Generic basename references are distinguished from exact/directory references.
- A saved **dry run preceded every cleanup deletion**. Removed **5,961 files**: 3 exact duplicate abandoned Git temporary packs; 5,584 source-backed Python bytecode caches; 359 build files; 15 test/lint/TypeScript cache files. Removed files total **2,016,831,125 logical bytes**; summed file allocation was **2,029,989,888 bytes**.
- Duplicate packs were SHA-256/size identical to retained canonical files, were unindexed Git temporary files, and had no open handles. Canonical copies were retained in place and rechecked before unlinking duplicates. No indexed Git object, ref or reflog was pruned; post-cleanup Git connectivity verification passed.
- The production build passed before deliberately removing its disposable output. Every copied Static build asset matched its retained public source byte-for-byte. Development serves the source/public assets and Cesium dependencies. Run `cd frontend && npm run build` to recreate production output when needed.
- No preview output was retention-eligible (zero recognized completed disposable runs). No simulation result was deleted. External task logs and cross-session tool/test artifacts were inventoried but retained. No protected product was moved or compressed.

## Measured savings

- Filesystem available space immediately before/after deletion: **51,364,950,016 → 53,382,279,168 bytes**, an observed increase of **2,017,329,152 bytes (2.02 GB decimal)**.
- After protected-data/browser verification and normal bytecode regeneration, the observed available-space increase was **1,988,009,984 bytes (1.99 GB)** relative to the same pre-deletion reading.
- Project file allocation fell by **1,937,379,328 bytes (about 1.94 GB net)** between the inventory snapshot and final validation. This accounts for retained audit reports and regenerated caches. Audit artifacts occupied about **66,826,240 allocated bytes**. Filesystem-wide free-space readings may also reflect concurrent system activity; the per-file deletion ledger supplies the independent accounting.

## Retained and proposed future work — no further deletion performed

- All raw/external/processed scientific inputs, original PCs/regressions, scientific source manifests/configurations, current Static source assets and all pinned science remain. Shared scientific input caches and compiler-keyed acceleration/provenance were retained despite regenerability because they have runtime and scientific-evidence consumers.
- **15 unique-hash temporary Git packs (10,027,487,766 bytes, about 10.03 GB)** remain. Git labels them garbage, but neither that label nor their temporary filenames establishes that their contained data are recoverable. The proposal is to preserve/optionally copy them to a verified external quarantine, inspect copies using an isolated repository, and identify contained objects/provenance before any separately approved removal. Do not run broad Git garbage collection or rewrite history as part of this task.
- **51 unknown files** remain for provenance/ownership review. The **522-file archive proposal** also lists unique non-pinned scientific validation evidence: copy-only verified external backups, retaining all existing consumer paths. It authorizes **zero additional recoverable bytes now**. Pinned packages and authoritative scientific input directories are excluded from relocation proposals.
- Temporary sandbox artifacts and external task logs remain because cross-session ownership or the need for unique evidence was not established. No installed dependency sources/binaries were removed; only source-backed bytecode was selected.

## Local evidence and full file-by-file ledger

Large machine-readable reports remain local and ignored under [runs/local_storage_cleanup/](../runs/local_storage_cleanup/):

- [inventory.csv](../runs/local_storage_cleanup/inventory.csv) / [inventory.json](../runs/local_storage_cleanup/inventory.json): original paths, logical/allocated sizes, relevant SHA-256 hashes, classifications, protection, references and duplicate relationships. This is a pre-deletion snapshot; audit artifacts created later are not retroactively part of that snapshot.
- [reference_index.json](../runs/local_storage_cleanup/reference_index.json): exact/directory references and separately indexed basename-only references.
- [dry_run.json](../runs/local_storage_cleanup/dry_run.json): inspected candidate set, exclusions and established retention check, before deletion.
- [deletions.csv](../runs/local_storage_cleanup/deletions.csv) / [deletions.jsonl](../runs/local_storage_cleanup/deletions.jsonl): **every actual unlink**, original path/size/allocation/hash, timestamp, justification and retained canonical copy when applicable. Some bytecode/tool caches may regenerate normally afterward.
- [archive_proposal.csv](../runs/local_storage_cleanup/archive_proposal.csv): retained paths, required consumer/provenance checks and copy-only future proposals, separate from completed deletions.
- [completed.json](../runs/local_storage_cleanup/completed.json) / [validation.json](../runs/local_storage_cleanup/validation.json): measured space changes, accounting and validation results.
- `pinned_before.json`, `pinned_after.json`, `static_before.json`, Git connectivity/object summaries, and the task-scoped audit script preserve the operational evidence.

## Validation

- Before/after verification matched **1,203 pinned integrity records**, including full baseline verification and all four paint drops. All **13 public Static source hashes**, **50 scientific input hashes**, and **16 tracked configuration hashes** are unchanged.
- Real browser checks after cleanup: Static loads; baseline plays through its final 1 February 1984 state; Atlantic, North Pacific, South Atlantic and Southern Indian paint drops play with their fixed 0–1 K scales. The normal baseline midpoint p2–p98 scale remains unchanged.
- The actual browser submission handler was exercised with the four toggles ON and PC circulation OFF. Captured request: `ekman_forcing="mean"`, both historical-PC heat sources ON, gamma=16.072239642825945, kappa=1000. The request was deliberately intercepted with a controlled validation response, so **no new scientific simulation was run**.
- **281 Python tests, 67 frontend tests, Ruff lint and format checks, and production build passed.** Build output was then intentionally removed as audited cache; active development assets/dependencies were retained. Existing non-failing Starlette deprecation and Cesium bundle-size advisories remain.
