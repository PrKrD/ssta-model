# M03 — External scientific data archival, 25 December 2026

**M03 complete. The user confirmed the verified USB transfer and local
staging removal.** The original staging folder was
`/Users/keisha/Desktop/MOVE THESE`, outside both repositories
and on the same APFS data volume. No scientific data was deleted, no USB
operation was performed, and no simulation, rebuild, new scientific data
preparation, commit or push was run. V04-M remains the latest completed
scientific milestone; its proposed V04-N comparison was not started.

## Fresh inventory and capacity

Both repository walks included hidden and ignored entries, Git objects, runtime
dependencies and symlinks, without following symlinks. The walks exclude only
M03's own maintenance evidence directory, symmetrically before and after. Logical
totals sum entry lengths; allocated totals use 512-byte block counts,
deduplicated by device and inode across both roots. These include directories;
directory metadata changes when the selected files leave. Twelve symlinks and
two multiply linked regular directory entries in each root remained in place.
Every selected file had a single link, was a regular file and was on the same
device as the staging parent.

| Repository | Before entries | After entries | Before logical bytes | After logical bytes | Before allocated bytes | After allocated bytes |
|---|---:|---:|---:|---:|---:|---:|
| ssta-model | 119,028 | 115,039 | 50,871,581,503 | 35,409,044,833 | 51,132,133,376 | 35,661,422,592 |
| globetest | 23,544 | 23,543 | 26,028,951,696 | 24,346,196,660 | 26,068,197,376 | 24,385,441,792 |

Both roots share one free-space counter. Immediately before staging the fresh
audit measured **117,228,089,344 bytes available**; after staging it measured
**117,224,251,392 bytes**. A later handover observation was
**117,214,801,920 bytes available** (decimal 117.21 GB). Same-volume renames
reclaimed **no scientific data storage**. Free-space fluctuations include
metadata, new evidence and unrelated filesystem activity.

Eventual recovery is estimated at **about 17.15 GB** after a verified USB
copy and deletion of the local staging folder (including emptying Trash).
There are no selected multiply linked files, but allocated file bytes are not
a guarantee of uniquely reclaimable APFS extents: clones, snapshots and other
activity can change the measured recovery. Measure it after local deletion;
the desired 15 GB is not yet a measured outcome.

## Exact staged scope

| Category | Files | Logical bytes | Allocated bytes | Dependency disposition |
|---|---:|---:|---:|---|
| V01-G2 convergence arrays | 38 | 3,777,231,600 | 3,777,302,528 | Detailed stage and selected trajectory arrays. The eight V01-G3 direct comparison/control states, masks, ledgers and gates stay local. |
| Raw daily DUACS | 5 | 3,366,415,522 | 3,366,420,480 | Original daily subsets only. Retained coeval monthly products and operators cover the completed comparisons. Exact remote reacquisition is not established. |
| Stopped V02 | 114 | 714,233,834 | 714,457,088 | State, tendency and stage arrays from the failed original gate. V02-R, the pinned display and the stopped-run evidence stay local. |
| Raw ERA5 radiation | 1 | 1,682,755,004 | 1,682,755,584 | Deferred research input in globetest, not turbulent forcing or an application runtime asset. Derived scientific products stay local. Exact remote reacquisition is not established. |
| V04-L full-resolution historical arrays | 3,832 | 7,604,528,066 | 7,612,530,688 | Monthly state/tendency pairs only from L0 and L_control accepted intervals. Common-grid data, primary variance maps, all numerical refinement products, receipts and compact budgets stay local. |
| **Total** | **3,990** | **17,145,164,026** | **17,153,466,368** | **Independently size- and SHA-256-verified in local staging.** |

No extra globetest diagnostics or application paths were selected simply to
increase the total. The scientific arrays are recoverable bit for bit from
the archive. Reproduction from historical code and inputs is a separate
numerical claim, not a promise of bit-identical regenerated NetCDF containers.
Protect the six raw archive files especially; do not treat an online catalogue
record as a backup of the supplied bytes.

The [immutable exact-path plan](../runs/maintenance/m03_external_scientific_archival/archive_manifest.json)
records file sizes and hashes, intended paths, evidence and recovery provenance.
Its SHA-256 is
`2471b7fffeb9973e1f8a92bbc14c14dc617c86f918b18290e615f5d945c4b12d`.
The [CSV](../runs/maintenance/m03_external_scientific_archival/archive_inventory.csv)
provides the same per-file inventory. An exclusive V04-L writer lock and
per-selection open-handle checks were used; no relevant writer or app listener
was observed. Source inode, device, modification time and size were checked
before exclusive no-overwrite same-volume renames. Each destination was
checksum-verified before its [append-only execution entry](../runs/maintenance/m03_external_scientific_archival/execution_ledger.jsonl)
was flushed. Restart validation distinguishes unmoved files, journaled verified
destinations and valid renamed destinations not yet journaled; it will not
overwrite or accept a modified or duplicate file. No symlink, placeholder or
compression was introduced. Manifest, CSV, ledger, restoration instructions and
verifier are copied to staging and retained separately in maintenance evidence.

## Preservation and historical verification

Original and alternative fixed H fields, Argo temperature and salinity,
O01/O01-T/O02 products and operators, CNES/E3 geometry and circulation, required
ERA5 SST/stress/pressure/turbulent flux, complete Annual24 sources and bases,
V02-R, B0 and matched control, V04-M outputs, and V04-L common-grid products
remain local. The actual original B0/V04-L input loader passed for both
hemispheres, including frozen geometry and Annual24 source identities, with zero
ocean steps. V04-N as recommended by V04-M uses the original B0 pair, native
geometry, observation inputs and linked H products, not the staged L trajectories
or the deferred raw datasets. Its future reconstruction and experiment acceptance
remain separate tasks.

Reports, figures, compact statistics, failure/acceptance statements, original
source archives, configurations, physical budget summaries, receipts and
historical integrity manifests remain local. Both Git histories passed full
fsck, HEADs stayed unchanged and the existing globetest tracked diff was
preserved exactly. Main HEAD: `ccb354b64c19c3f248b7f61b3eada74bc1b15fee`;
sibling HEAD: `f3fb7ef74073ab21adeb0b186fdd4b01cc774795`.

M02 previously retired 2,494 exact reproducible files; its registry and ledger
are unchanged. Those outputs are **retired**, not in this archive. The six
deferred raw files were listed in M02's historical retained-input inventory;
their present relocation is explicitly authorized by M03, not retrospectively
an M02 retirement. Strict M02 and V04-M preservation will require restoration of
those exact files; archive verification does not count them as locally present.
V04-L accepted-case validation and native-grid reanalysis need the corresponding
original states/tendencies restored; V01-G2 and V02 whole-product checks, and
V01-G3 checks of the complete G2 product manifest, likewise need their staged
files restored. Restore the original raw data before replaying affected
DUACS or radiative workflows. The original checks, seals and live tracked
historical document bytes were not changed. This maintenance report does not
change a scientific result or method.

## USB verification and restoration

1. Copy the entire Desktop staging folder to the USB drive. Allow room for the
   17.15 GB payload, filesystem overhead and metadata; the largest file is
   1,682,755,004 bytes. Do not merge it with an older archive.
2. Run the command in [RESTORE_INSTRUCTIONS.md](../runs/maintenance/m03_external_scientific_archival/RESTORE_INSTRUCTIONS.md)
   against the USB copy with the repository's retained manifest. Success must
   report **3,990 files, 17,145,164,026 bytes**. An offline volume, a missing
   file or a mismatched checksum is unverified.
3. Only after success, manually delete the Desktop staging copy and empty
   Trash to reclaim capacity. Keep the USB copy and the retained maintenance
   evidence. Prefer an independent second copy for the six raw files.
4. To restore, use the exact CSV destination as the key with the documented
   `--restore` command, repeating for each file in a dataset. It verifies
   the source and copied bytes and publishes the original repository-relative
   path without overwriting. Restore before invoking strict historical
   verification. M02 retirement and historical document-version requirements
   remain independent.

## Verification evidence

The [before inventory](../runs/maintenance/m03_external_scientific_archival/before_inventory.jsonl.gz)
and [after inventory](../runs/maintenance/m03_external_scientific_archival/after_inventory.jsonl.gz)
reconcile to the 3,990 approved absent paths, with no other removed or new
paths in the comparison scope. No repository symlink points at a staged
file. The only other non-directory stat change was the modification time of
ssta-model's Git `FETCH_HEAD` (same inode, 95-byte size and allocation);
the current record names the unchanged main HEAD. No M03 command fetched.
This incidental concurrent change is [recorded](../runs/maintenance/m03_external_scientific_archival/git_fetch_head_observation.log),
not reverted or treated as a scientific modification.

The [independent staged verification](../runs/maintenance/m03_external_scientific_archival/staged_verification.log)
verified the full manifest; the [temporary restoration exercise](../runs/maintenance/m03_external_scientific_archival/restore_verification.log)
verified one exact restored file, overwrite refusal and offline error behavior.
The [V04-M verification](../runs/maintenance/m03_external_scientific_archival/v04m_products_verification.log)
matched all 16 publication and 87 evidence fingerprints and both sets of
historical document versions. The [application checks](../runs/maintenance/m03_external_scientific_archival/application_verification.log)
verified 14 pinned registrations and both existing builds' entry-point assets.
The [corrected read-only route check](../runs/maintenance/m03_external_scientific_archival/runtime_api_verification_corrected.log)
expanded grouped catalogue entries, verified seven manifest routes, and parsed
the sibling's 64,109,469-byte runtime dataset. The initial route harness missed
the group structure; its log is retained separately.

The [full preservation comparison](../runs/maintenance/m03_external_scientific_archival/preservation_summary.json)
matched **73,501 locally present exact-path records** and **3,990 staged
exact-path records**, with no checksum or missing-file exceptions. It reconciles
the original M02 required-input list (including the six previously documented
incidental metadata versions), V01-G2/V02 product provenance and V04-L seals
and accepted-case file records against their actual local or staged bytes.
This is a staging-aware comparison, not a fully-retained historical pass.
Final post-staging Git fsck again exited zero for both roots.

## External transfer closeout — 25 December 2026

The user confirmed that they copied the complete staging folder to USB,
successfully verified the USB archive, and deleted the local staging folder.
At M04 preflight, the local staging path
was absent and the USB archive was present at `/Volumes/UTM/MOVE THESE`.
No M03 science files were restored.
