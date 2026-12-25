# M04 — Globetest retirement and repository consolidation

**Completed locally.** Globetest is no longer on the main drive. The
preserved snapshot and its verification evidence are on UTM, while
ssta-model's ongoing model, application and proposed V04-N dependencies
were verified with both the original checkout and USB inaccessible.

## Preflight, 25 December 2026

The user confirmed successful M03 transfer and verification and deletion of
the Desktop staging copy. M04 independently confirmed the staging path was
absent and the USB's M03 manifest matched the retained plan. No M03 file was
restored.

The first successful joint device/Git check found **3,995,357,184 bytes**
available on the main APFS filesystem and **75,618,058,240 bytes** on the
FAT32 USB volume at `/Volumes/UTM`. Ssta-model was at
`ccb354b64c19c3f248b7f61b3eada74bc1b15fee` with only the M03 report
untracked. Globetest was at `f3fb7ef74073ab21adeb0b186fdd4b01cc774795`
with its existing local .gitignore modification. Both matched known upstream
tracking refs.

| Repository | Entries (excluding root) | Apparent bytes | Allocated bytes |
|---|---:|---:|---:|
| ssta-model | 115,079 | 35,426,916,510 | 35,679,395,840 |
| globetest | 23,543 | 24,346,196,660 | 24,385,441,792 |

Fresh walks include ignored paths, hidden files, Git objects and symlinks
(without following them). Allocation deduplicates device/inode pairs and
includes directory blocks. Small M04 evidence already present is included
in the ssta-model baseline. USB data streams directly with no local bulk
copy. The migration plan selects 7.02 GB for same-filesystem rename rather
than local duplication. Remaining Globetest allocations indicate about
17 GB of potential recovery, not a measured result.

## Dependency classification

| Source or consumer | Disposition |
|---|---|
| Original 0.25° ERA5 pressure, stresses and turbulent flux | Keep exact source files locally. MSLP is Pa, parameter 151; stress is N m⁻² and turbulent flux W m⁻². The surface forcing record is the original 574-month record; radiation is not substituted. |
| Matched ERA5 SST/sea ice and land-sea mask | Preserve the exact 574-month uploads locally for forcing and damping/support provenance. Do not equate them to a different local SST upload or derived mask. |
| Original 12-EOF products, PC diagnostics and original joint regression coefficients | Preserve original signs and mode/calendar order. Keep the two original EOF products and joint latent/sensible/turbulent products; reuse four exact local stress maps and two PC diagnostics. Other individual, pilot and rejected seasonal products are historical. Annual24 runtime maps and PCs remain distinct and unchanged. |
| Maximenko, MLD, CNES/E3 | Keep the small legacy MDT source; reuse the exact existing MLD source. CNES/E3, masks, areas, shared faces, both H representations and existing geometry kernels are already local. Archived Maximenko application code is not an E3 dependency. |
| Surface feedback/damping and deferred radiation | Keep accepted local damping, matched SST and turbulent flux, and completed V03-G/H and V04 diagnostics. Original sibling feedback fields and reports are historical. Raw radiation remains in M03. |
| Legacy scientific preparation | Preserve exact original producer source in the archive and existing coherent M02 source evidence. Only the pressure and rate-conversion functions reused by fitting are consolidated. Legacy sibling CLI/report generators remain historical. |
| Application | Ssta-model application runtime, caches and pinned exports are local. Globetest viewer assets, presentation, environments, transient diagnostics and build outputs are not dependency inputs. |
| Historical preservation | Full sibling checkout, absolute provenance, Git-status/ignore guards and legacy whole-tree verifiers remain historical requirements, not runtime requirements. Original manifests retain their original paths and checksums. |
| Proposed V04-N | Requires the original B0/control, Annual24 forcing, fixed H alternatives and linked native/coarse geometry, original Argo temperature and salinity, O01/O01-T/O02 observation and overlap products, and retained V04-L aggregate context. It does not depend on daily DUACS, raw radiation, or archived V04-L monthly state/tendency arrays. |

The original source/configuration/test reference scan and exact-path
dependency plan are retained in [M04 maintenance evidence](../runs/maintenance/m04_globetest_retirement/).
Historical text linking to Globetest is not an active runtime dependency.

## Restoration

See the [restoration instructions](../runs/maintenance/m04_globetest_retirement/RESTORE_INSTRUCTIONS.md)
for the split PAX archive. M04 is separate from M03. Restore Globetest to a
fresh APFS parent, verify checksums and Git, use the historical ssta-model
source version associated with the workflow, and restore exact M03 files
only when that check needs them. M01/M02 retirements do not become part of
M04's archive.

After verifying every part SHA-256 against the retained receipt, extract from
a fresh empty directory with at least 25 GB available:

```sh
set -o pipefail
archive='/Volumes/UTM/M04 Globetest Archive'
cat "$archive"/globetest.tar.part-* | tar -xpf -
git -C globetest fsck --full --no-progress
git -C globetest status --short --branch
```

Verify the restored filesystem against the inventory and expect the original
Globetest HEAD and local .gitignore modification. Do not extract the tar into
the current model repository or put a full copy back on the main drive just
to check the archive.

## USB verification

The complete Globetest snapshot was streamed directly into
`/Volumes/UTM/M04 Globetest Archive` without touching M03. The 13 PAX tar
parts total **24,425,175,040 bytes**. Read-back matched **23,544 original
entries**, including the root, Git history, local .gitignore modification,
ignored data, modes, link topology and the original file bytes. The archive
also contains macOS PAX/AppleDouble metadata; no FAT32 extraction or local
bulk staging was used. Source Git fsck exited zero before copying. The
[verification receipt](../runs/maintenance/m04_globetest_retirement/archive_verification_receipt.json)
binds all parts and the
[original exact-path SHA-256 inventory](../runs/maintenance/m04_globetest_retirement/source_sha256_inventory.jsonl).

The historical preservation comparison matched **46,839 local records** and
**754 Globetest records in the verified USB snapshot**. Six matching original
hashes are accounted for by the prior user-verified M03 manifest; their
payloads were not reread in M04. Two changed local Finder metadata files
(data and data/raw .DS_Store) are separately recorded, not passed as matching
historical hashes. No scientific checksum exception was needed. An offline
archive is not freshly verifiable, and these checks do not claim a strict
historical verifier still passes at absent original paths.

## Portable scientific inputs

Thirteen regular files (**7,020,177,986 logical bytes**) were moved to
specific raw and processed locations by exclusive same-filesystem rename.
Seven original sources were already present byte-for-byte; no second local
copy was made. Every destination passed size and SHA-256 comparison to the
verified archive. The [versioned source map](../configs/m04_scientific_sources.json)
and [executed relocation ledger](../runs/maintenance/m04_globetest_retirement/relocation_ledger.jsonl)
name the original and new paths, scientific role, original revision and hash
for every source. Original pressure and flux-preparation helpers were checked
for AST parity against the exact Globetest revision. Annual24 coefficient
preparation and PC stress preparation now use local sources; this did not
recompute any coefficient or change a numerical or physical convention.

Run `.venv/bin/python experiments/verify_retained_research.py m04-sources`
to verify the twenty local source identities, without the USB. This is separate
from the original strict `required` mode, which still checks original paths.
Use the [per-entry dependency inventory](../runs/maintenance/m04_globetest_retirement/dependency_inventory.jsonl.gz)
to distinguish original inputs, exact duplicates, historical products and
superseded application files. The classification is not a missing-file
exemption.

## Independence and retirement result

The original checkout was hidden by a reversible rename. The acceptance
processes were denied reads to the original path, the hidden checkout and
the USB. The original B0 and matched-control geometry and Annual24 runtime
and basis identities passed in both hemispheres with **zero ocean steps**.
The original E3 constant-tracer and paired-exchange checks passed. Original
Argo T/SP conventions, pressure-to-depth conversion, O01 sparse overlap
weights, both H representations, and V04-L aggregate files loaded. All
14 pinned registrations and seven exposed manifest routes verified.

The final isolated suite passed **632 Python tests**, **77 frontend tests**
and TypeScript checking, Ruff lint and formatting, and full Git fsck. The
frontend suite ran using the installed Node 20.8.0; this is a measured test
result, not a change to the declared Node engine. The first Python harness
put pytest scratch below a path containing `/runs/`, which triggered an
existing test's absolute-path assertion. Moving scratch to the system
temporary directory corrected the harness without changing that test.
The minimum observed main-drive availability during the corrected isolated
suite was **3,823,607,808 bytes**, above the required 3 GB reserve.

Only after acceptance, 23,531 exact archived entries (including the hidden
repository root) were removed under the
[retirement journal](../runs/maintenance/m04_globetest_retirement/retirement_execution.jsonl).
The 13 migrated paths were not deleted; their original bytes remain local.
The remote Globetest repository was not changed. Neither the original nor
the hidden checkout remains on the main drive.

| Storage observation | Available main-drive bytes |
|---|---:|
| Immediately before retirement | 3,822,964,736 |
| Immediately after retirement | 21,189,693,440 |
| After final inventory | 21,203,218,432 |
| **Measured immediate recovery** | **17,366,728,704** |

Final ssta-model inventory: **115,190 entries**, **42,466,952,576 logical
bytes** and **42,721,046,528 allocated bytes**, including the retained
maintenance evidence then present. Globetest has no remaining local tree.
The retire/restore procedure preserved the existing 12 ssta-model symlinks.
The estimate above was not substituted for the measured shared-volume
free-space gain.

V04-N is **dependency-ready**, not executed or scientifically accepted.
Its linked H-dependent geometry and qualified alternative observation target
still need to be constructed and checked in that separately authorized
experiment. No model integration, forcing refit, parameter change, or
historical manifest rewrite was performed. Exact prior and successor source
and document versions are bound in
[the M04 version record](archive/m04_predecessor_versions.json). The published
commit and remote verification are recorded in the
[completion receipt](../runs/maintenance/m04_globetest_retirement/completion_receipt.json).
