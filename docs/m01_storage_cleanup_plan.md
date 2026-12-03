# M01 — Scientific storage cleanup plan (Phase A)

**Recommendation: approve the conservative option first.** It removes only the
15 individually audited abandoned Git temporary packs and one invalid Finder
metadata file. Expected apparent reduction is **10.027 GB**, about13.45% of the
combined footprint. No scientific product, legitimate Git object/ref/reflog,
environment, dependency installation or application asset is selected.

**Phase B has not begun. No file has been deleted or relocated.** The user must
approve specific action IDs before execution. This plan does not authorize V03,
scientific regeneration, model runs, history rewriting or external transfers.

The authoritative approval list is the
[reviewed machine-readable manifest](../runs/maintenance/m01_storage_audit/proposed_cleanup_manifest_reviewed.json).
It records exact paths, sizes, original hashes, dependency assessments,
restoration provisions, risks and per-file lists. The initial proposal draft is
retained separately; subsequent execution must produce a separate action ledger.

## Refreshed baseline and options

The snapshot is restricted to the two requested roots. Sizes below are decimal
GB; directory entries are included. Audit/report files created afterwards add a
small separate footprint. Apparent bytes are not equivalent to recoverable space.
Allocated bytes use `st_blocks × 512`; existing hardlinks and APFS shared extents
or snapshots can cause double-counting or delay actual recovery.

| Root | Apparent GB | Allocated GB | Git HEAD at inspection |
|---|---:|---:|---|
| ssta-model | 37.070155 | 37.568172 | `aa182d034d02275229eddd18319dd27117c47e41` |
| globetest | 37.482822 | 37.532058 | `f3fb7ef74073ab21adeb0b186fdd4b01cc774795` |
| Combined | **74.552977** | **75.100230** | — |

Both roots share the filesystem, with approximately **28.592 GB available** at
snapshot. Each contains12 normal Python/Node launcher symlinks and one pair of
hardlinked esbuild executable paths. Symlink destinations were not traversed.
Environments and installed dependencies remain intact. The sibling has an
existing user modification to `.gitignore`; it must remain untouched.

| Approval option | Scope | Apparent reduction GB | Allocated reduction upper bound GB | Estimated combined apparent GB afterwards |
|---|---|---:|---:|---:|
| Conservative | `PACK-01`…`PACK-15`, `FINDER-REF` | **10.027494** | 10.027545 | **64.525484** |
| Extended | Conservative plus `OPTIONAL-01`…`OPTIONAL-07` | **10.215737** | 10.217419 | **64.337241** |

Options are cumulative, not additive. The extended option adds only0.188243 GB
and requires regeneration of frontend builds before production preview use.
Neither option guarantees a particular free-space gain: actual recovery must be
measured after approved deletion. Groups B–E contribute **zero** to these savings.
No stage bytes or duplicate candidates are double-counted.

## A — Confirmed stale/disposable candidates

### Abandoned Git packs

All paths below are under `ssta-model/.git/objects/pack/`. Each is a separate
approval action with its full SHA256 and modification timestamp in the manifest.
All were last modified on **28November2026**, between15:07 and17:30 UTC, and
remained unchanged during content inspection.

| Action | Exact basename | Apparent bytes |
|---|---|---:|
| PACK-01 | `tmp_pack_5mKXpA` | 685,110,163 |
| PACK-02 | `tmp_pack_7rFTtA` | 486,539,276 |
| PACK-03 | `tmp_pack_GdnmKv` | 681,440,147 |
| PACK-04 | `tmp_pack_IEbrs9` | 714,601,363 |
| PACK-05 | `tmp_pack_Jq02dz` | 680,915,859 |
| PACK-06 | `tmp_pack_LGkyOl` | 717,616,019 |
| PACK-07 | `tmp_pack_LkOTMR` | 652,604,307 |
| PACK-08 | `tmp_pack_NUWgwm` | 708,965,267 |
| PACK-09 | `tmp_pack_UTMPe1` | 577,762,195 |
| PACK-10 | `tmp_pack_Wbznfs` | 575,927,187 |
| PACK-11 | `tmp_pack_aBvNyR` | 720,106,387 |
| PACK-12 | `tmp_pack_bV19Xq` | 709,489,555 |
| PACK-13 | `tmp_pack_dcUYqv` | 714,077,075 |
| PACK-14 | `tmp_pack_v23Exo` | 717,353,875 |
| PACK-15 | `tmp_pack_wmww1h` | 684,979,091 |
| Total | 15 exact files | **10,027,487,766** |

The removal assessment uses content and repository evidence, not filenames alone:

- Git reports exactly15 unregistered garbage files; legitimate packed/loose
  objects remain separate. `git fsck --full` exits0 in ssta-model, with dangling
  objects retained. All branch, agent-checkpoint and remote refs plus reflogs
  were inventoried. No pruning, repacking or history rewrite ran.
- Each stale header says PACK version2 with count1. Streaming inspection also
  accounted for data beyond the stale count. Fourteen files contain the complete
  first blob and a truncated second blob; one stops inside the first blob.
  Every decoded byte matches the corresponding retained original input.
- The first payload is the571,743,076-byte
  [original mean wind stress](../data/raw/partner_circulation/era5_mean_wind_stress.nc);
  its complete Git blob ID is`b47a39b3d53358731b7256333edb5c12eb5db037`.
  The second is a prefix of the570,338,406-byte
  [original wind stress](../data/raw/partner_circulation/era5_wind_stress.nc).
  Both full source SHA256 values match the original data-relocation ledger.
- The complete first blob is **not** in the registered Git object database.
  This is disclosed explicitly: its content is nevertheless retained exactly
  in the original scientific input and can reproduce the same Git blob if ever
  needed. No current ref/reflog requires a missing object; no unique decoded
  scientific content was found in the temporary containers.
- `lsof` found no open handles on any candidate. VS Code/Codex were running, but
  no persistent fetch/index-pack/repack operation or application server was
  observed. No index lock, rebase work directory or sequencer was present.
  An old `.git/REBASE_HEAD` remains and is **not** selected for deletion.
  The initiating historical process cannot be identified from the files alone.

Risk is low **after immediate rechecking** hashes, sizes, mtimes, open handles,
Git operations and refs. Exact invalid temporary-container restoration is not
promised; no purpose is served by archiving10 GB of redundant interrupted
container bytes. The authoritative original datasets and all legitimate Git
objects/history stay. Do not remove any ordinary pack, loose object, ref, reflog,
lock or other metadata under this approval.

[Complete payload checks](../runs/maintenance/m01_storage_audit/pack_entry_redundancy.json)
and [retained-source fingerprints](../runs/maintenance/m01_storage_audit/retained_pack_sources.json)
record the evidence for every file.

### Invalid Finder metadata in sibling Git refs

`FINDER-REF` selects exactly
[`globetest/.git/refs/.DS_Store`](../../globetest/.git/refs/.DS_Store), **6,148 bytes**.
It has the Finder `Bud1` header and is not a legitimate Git ref. Sibling
`git fsck --full` currently exits8, reporting only `badRefName`/`badRefContent`
for this file. It must not be described as a clean integrity result.

No missing reachable objects were found when enumerating valid refs/reflogs;
other reported dangling objects are retained. The exact Finder bytes were copied
into the audit output as a small restoration backup, with SHA256 recorded in the
manifest. After approval, remove only this file and rerun full Git verification.
The existing sibling `.gitignore` modification is unrelated and remains intact.

### Optional caches and frontend builds

| Action | Repository and exact relative path | Apparent bytes |
|---|---|---:|
| OPTIONAL-01 | ssta-model `.pytest_cache/` | 49,312 |
| OPTIONAL-02 | ssta-model `.ruff_cache/` | 19,481 |
| OPTIONAL-03 | ssta-model `frontend/node_modules/.vite/` | 33,145,346 |
| OPTIONAL-04 | globetest `.pytest_cache/` | 15,991 |
| OPTIONAL-05 | globetest `frontend/node_modules/.vite/` | 33,145,346 |
| OPTIONAL-06 | ssta-model `frontend/dist/` | 30,685,876 |
| OPTIONAL-07 | globetest `frontend/dist/` | 91,181,633 |

These paths have no entries in ssta-model's protected scientific ledger. The
manifest enumerates every exact regular file and SHA256; Phase B must not use a
broad recursive deletion pattern. Source/public assets, package installations,
Python environments, package lockfiles and configuration remain in place.
Pytest/Ruff/Vite rebuild their caches during ordinary use. Frontend recovery uses
`npm run build` within the corresponding frontend, using existing TypeScript,
Vite, Cesium and source/public assets. Build scripts and inputs were inspected;
builds were **not** rerun or overwritten during Phase A. Stop if restoration
prerequisites fail or a production preview is using the build. Cached scientific
geometry and published viewer assets are excluded.

## B — Reproducible scientific intermediates

**No scientific deletion is recommended.** The large diagnostics already avoid
full monthly reconstruction cubes. Recreating a unique result in principle does
not make its original execution evidence disposable. No product has been
classified as obsolete or temporary solely because it is old.

## C — Detailed numerical archives

There are **62 `stage_states.nc` files, 4,418,054,858 bytes**. All62 are included
in the existing protected-file ledger; the manifest records each exact path and
original SHA256. The largest concentration is V01-G2:22 files,2.891 GB.
Remaining files belong to V01-G/G3, V02 and V02-R verification cases.
N01/N02/N03/N04 scientific analysis directories use different compact products
and occupy approximately0.132/0.187/0.166/0.042 GB respectively; they are retained.
N03's full pinned publication is separately protected.

Stage NetCDFs already use lossless zlib compression. Five largest-file samples
used three2 MiB slices per file; compression level9 retained97.8–98.7% of the
sample bytes. Decompression restored all sample bytes exactly. This is a small
sample restoration test, **not a full-file archive/restoration demonstration**.
A new same-filesystem archive is unlikely to justify the risk or meaningfully
reduce space. No full archive was built, and originals remain in place.

If archival is considered later, an explicit destination and manifest must map
each original path to archive/member, bytes and original SHA256. Restore every
member into a new scratch directory and verify all original hashes before any
removal. Preserve online acceptance/failure decisions, actual integrated heat/
water ledgers, common physical dates, monitors, representative and critical
failed-case histories, configurations, execution sources, reports and figures.
Do not change historical manifests to hide a missing path. Existing read-only
verification expects original stage paths and would need an explicitly approved
restoration/archive-status workflow. No stage archival/removal is included in
either approval option; relocation on the same filesystem alone saves nothing.

## D — Duplicate consolidation

The existing46 O02 groups were reused without repeating duplicate discovery.
They contain approximately1.013 GB of nominal repeated content. Some esbuild
paths are **already hardlinked**, so that nominal value overstates potential
physical savings. No savings from duplicates are counted in this plan.

Large atmospheric-stress copies are independent authoritative inputs with
scientific provenance and downstream dependencies. Removing a copy or replacing
it with a cross-repository link would weaken portability and protection against
shared modification. Runtime/package copies remain with their applications.
No symlink or hardlink replacement is proposed. An optional future APFS
copy-on-write clone could preserve independent paths/content, but would need
explicit approval, metadata preservation and tested independent-write/physical-
space behaviour; it is not part of either option.

## E — Protected and unresolved scientific consumers

The sibling's four major categories are **unique spatial scientific products**:

| Category | Approximate GB | Contents and dependencies |
|---|---:|---|
| MSLP surface-regression sensitivity | 16.637 | Seasonal nested1/3/6/12-PC coefficients/intercepts, monthly12-PC metric maps, annual metrics, PC conditioning and regional series |
| Radiation | 4.686 | Five-fit12-PC coefficient files, variance/residual diagnostics, SW/LW/net alternatives; reuses baseline and seasonal turbulent fits |
| Surface regression | 4.142 | Individual/joint coefficients, climatologies, PC histories, masks and residual/variance diagnostics; joint stress files are imported by ssta-model |
| SST feedback | 2.917 | Feedback estimates, adjusted/raw forcing alternatives, coefficients, uncertainty/flags and residual/variance diagnostics; depends on radiation, PCs, SST/ice and saved ENSO |

Their generators, exact recorded commands, source inputs, versions, per-file
schemas and downstream dependencies are in the
[dependency assessment](../runs/maintenance/m01_storage_audit/diagnostic_dependency_assessment.json).
Recorded input/product paths exist and their recorded sizes/mtimes match.
Header inspection found **no full time×latitude×longitude reconstruction cube**
in these categories. The large files are coefficient or diagnostic maps; nested
seasonal fits cannot safely be replaced by truncating the12-PC coefficients.

Original ERA5 heat/stress, radiation, SST/ice, mask and EOF/PC inputs remain.
The recorded main calculation runtimes are approximately354 s for baseline
surface regression,1,612 s for sensitivity and609 s for radiation. These are
historical measurements, not new runs or promises of exact regeneration time.
No regeneration was attempted, and all alternative forcing representations,
PC histories, residuals and variance estimates relevant to V03 stay available.

Three recorded execution-source fingerprints differ from current generator
bytes. Exact matching historical source versions were found in existing Git:
`backend/app/mslp_surface_regression.py` at`7117d2098859b96201a088cb4e54f0ed941d71a9`,
and `backend/app/mslp_surface_sensitivity.py` plus its diagnostics module at
`77d5394494d85d1bbf63104dd8a4052b57c68927`. The entry-point script still matches.
This provenance distinction is preserved in the
[fingerprint diagnosis](../runs/maintenance/m01_storage_audit/source_fingerprint_discrepancy_diagnosis.json),
not “corrected” in historical metadata. For future reproducibility, recover
those bytes into a separate workspace using `git show`; do not change the
current sibling checkout. This is another reason to preserve Git history.

Both applications' source/public runtime assets, user-authored presentation
material, environments and dependency installations stay. Scientific application
cache is also retained: seven entries are directly referenced by the protected
ledger. Full V02-R baseline/control/publication, original baseline, N03, all four
Paint Drops, O01/O01-T geometry and datasets, O02, archived experiments, raw data,
H, circulation and current atmospheric inputs remain protected.

## Verification and execution conditions

The existing read-only scientific verification passed: **11,534 preserved files
and167 sealed O02 files** match their hashes. Both Git states/commits, refs,
reflogs, links, relevant processes, available space and integrity results are
saved in the [refreshed inventory](../runs/maintenance/m01_storage_audit/refreshed_inventory.json).
The sibling Finder error remains openly reported pending approval.

The reviewed proposal validates756 unique exact removable file paths across the
extended scope, with no overlap and **zero scientific deletions proposed**.
No model, observational processing, V03 experiment, cleanup, external transfer,
Git pruning or history rewrite ran. Existing source kernels were not modified.

For Phase B, recheck each approved path/hash/size/type, open handles and active
operations immediately before removal. Abort changed or in-use entries. Delete
only approved listed files; keep the proposal unchanged and record execution
separately. Measure filesystem free space afterwards, rerun both Git checks and
scientific/pinned integrity checks, confirm both applications function and run
relevant tests. Any archival requires complete restoration verification first.

## Proposed lightweight future retention policy

Keep full-precision monthly scientific states, required integrated process
increments, compact heat/water budgets and numerical monitors. Save full-grid
internal stages only for explicitly selected checkpoints, including decisive
failed cases. Reference immutable raw inputs and geometry; avoid duplicated
monthly reconstructions or rolling-window anomaly cubes. Keep disposable preview
retention bounded. Consider lossless archival of superseded diagnostics only
with proven dependencies, original hashes and restoration tests. Estimate storage
before substantial new experiments. **No retention behaviour changes automatically.**

## Approval requested

Approve the **conservative** action IDs, the **extended** scope, or a specific
subset. The user's M01 instruction explicitly requires approval before Phase B.
All other products remain retained unless separately justified and approved.
