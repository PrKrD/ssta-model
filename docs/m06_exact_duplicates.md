# M06 · Exact local duplicate removal and closure

31 December 2026. **Closed.** M06a was a proposal, not authority to
remove anything. The owner subsequently authorised only Scenario B R1
files with a verified, protected local donor. No transfer, external
storage access, numerical-only retirement, changed scientific policy or
further cleanup. Next is U01, then the rest of U01–U06 before V04-R;
U07–U12 follow V04-R.

## Executed scope

| Exact-copy class | Paths retired | Logical bytes |
|---|---:|---:|
| Repeated engineering fields | 9,616 | 54,051,784,217 |
| Inactive UI dependencies | 95,800 | 3,337,629,460 |
| Inactive Python test installations | 17,918 | 687,119,835 |
| Historical analysis copies | 5 | 39,257,773 |
| **Total** | **123,339** | **58,115,791,285** |

No R1 exclusions (0 bytes). Rechecked separately and retained: 254 R2
screens (3,274,882,784 bytes), 864 archive proposals (2,895,392,411),
596 C-only files (1,616,708,790) and 2,161 holds (1,754,548,228).
No E04g-6b retirement. The five analysis copies are the V04I2 earlier
snapshot, V04O initial-calendar exchanges and V04Q3 preflight/trial
matches, not active observation or calibration inputs.

Attributed file blocks totalled 58,417,414,144 bytes. Available capacity
rose from 100,916,838,400 immediately before execution to 159,348,891,648
immediately after (+58,432,053,248 bytes). This is an observed volume
delta, not exclusive APFS extent accounting. After recovery checks,
the repository including ignored products, local audit evidence and Git
occupied 104,055,693,312 bytes (du -sk × 1024); 159,296,249,856 bytes
were available. These snapshots precede publication; caches, other
writers, snapshots and Git objects can change the figures.

## Authority, verification and recovery

The [registry](m06_registry.json) binds the [executed ledger](archive/m06_retired.json.gz)
and records SHA-256 transitions for the live state, provenance and index.
The sealed M06a inventory at 7b521b56a3529177b1db2b383a10b67c92e59924
was not regenerated. Its direct successor 944a56e5afd6e0cdadb14abf00428344cc033a70
changed only the study roadmap in PROJECT_STATE.md. Recover historical
bytes with git show REVISION:PATH, not the current document. M06b changes
the maintenance status only; it does not supersede E06 results.

The local audit in runs/m06a retains the original report, rules, path
manifests, revisions, source/configuration/input identities, receipt links
and checksums. The ledger summary pins that audit's completion record,
the read-only runs/m06b/plan.json, journal.json (batch and event hashes)
and install-donors.zip. Keep these records and the 12,081 named local
donors protected. The ZIP independently preserves installation donor
bytes against environment replacement; it is not a complete environment.

All selected paths and donors matched original sizes, SHA-256, inode
identities and single-link regular-file constraints. Checked active open
files, protected sets, installation links and 1,958 associated receipts.
Reopened each pair without following links and rechecked bytes and file
identities immediately before individual unlink. Reconciled all 247
batches with their exact plan positions, outcomes and actual absences.
Rehashed every donor after execution. Before and after removal, tested
one restoration per class, including file modes; reopened restored
NetCDF samples after removal.

The ledger's fields array names each entry column. Size and allocation
are bytes; mode is the original permission bits as a decimal integer.
For an original reader, reconstruct in an isolated tree: verify the
registry and ledger, copy the named donor to the exact original path
without overwriting anything, apply mode and check size and SHA-256.
Restore all required files and original links before using an old test
installation. Preserve original package and build identities. A matching
array is not a replacement for a file hash or a historical timing.

Run `python -B experiments/verify_m06.py` from the provisioned checkout.
The [read-only supplement](../experiments/verify_m06.py) verifies the ledger,
donors, linked receipts and eight runtime pins. Supply original path/hash
records and independently required inputs to verify additional manifests.
No general missing-file exemption. An intentional absence is not a fully
retained history. Unmodified legacy readers may require restoration.
[Tests](../tests/test_m06.py) cover damage, missing donors, altered receipts,
wrong paths/hashes, protected inputs and restoration.

Both checks of 32,025 protected files matched M06a, including E05/E06,
service evidence, reference states, pinned playback and application caches.
The existing 6,148-byte E04g-6b Finder metadata discrepancy is **not**
resolved or waived: completion and integrity expect
29cbecb2c6a9f2ae774ffed24000b99a83626d236340988d4081b141c88ef3a4;
observed 8c289f6d47e73978b85b8389a700cbff4ba448afe5e8200151f69aa2fb2b8b13.
The original seals remain unchanged. B0 geometry and forcing loaded;
scientific and interactive D runs advanced both hemispheres through
February 2008 to 1 March 00:00 with finite active control and B0 fields.
These are execution checks, not new scientific findings.
