# M02 — Repository-wide scientific artifact retirement

## Completed scope and current readiness

The user's12December2026M02 authorization supersedes the earlier prohibition on
removing preserved outputs **only for individually eligible, dependency-audited,
reproducible artifacts**. It relaxes globetest's read-only rule only for local
storage cleanup. No scientific source/default/parameter was changed there, no
trajectory or dataset acquisition ran, and V04-L remains incomplete/unstarted.

**2,494 exact regular files were permanently deleted.** All45,366 mandatory retained
file fingerprints verify after cleanup. The V04-L resource gate now passes using
its **original**23.570GB requirement;
actual B0 source/geometry loading also passes with zero ocean steps. This does
not implement or accept L's still-required restart-safe production infrastructure.
M02 stops here rather than starting L or V05.

## What was deleted

| Retirement class | Files | Logical GB | Allocated file GB |
|---|---:|---:|---:|
| V03-D zero-diffusion bulk states/increments | 488 | 1.138322 | 1.139302 |
| F72/F0 bulk states/increments | 488 | 1.192261 | 1.193296 |
| J1 and fresh-control bulk states/increments | 496 | 1.418658 | 1.419747 |
| J2-L/J2-H and controls,including dense verification arrays | 992 | 3.007289 | 3.012313 |
| Globetest seasonal/annual regression diagnostic arrays | 30 | 11.453882 | 11.453940 |

For ssta-model these are only individually listed states.nc and tendencies.nc
bulk files in the four named experiments/verification folders; initial zero fields,
common-grid response products and all compact ledgers remain. For globetest these
are30individually listed *_diagnostics.nc/*_12pc_detail.nc files, never coefficient
maps. The plan was saved before deletion; each file was checked against original
SHA256,regular-file type,size,device/inode,mtime,one hardlink count,required-input
exclusions and open-handle checks. All ssta candidates matched original experiment
integrity entries. Each exact unlink has durable prepared/deleted journal records.
No directories, raw data, source archives, scientific summaries, Git objects or
reachable history were removed. No broad wildcard deletion or git clean was used.

## Actual storage, not inferred reclamation

Both roots share one filesystem; free-space counters must not be added together.
The lstat inventory includes hidden/ignored files and records symlinks without
following them. File allocation uses st_blocks×512 and de-duplicates hardlinks by
device/inode across both roots. APFS clone/shared/snapshot extents are not uniquely
measurable by this method, so allocation sums are not promised reclaimable bytes.

| Filesystem observation | Decimal GB free |
|---|---:|
| Before inventory | 22.948491 |
| Immediately before deletion | 22.891909 |
| After last deletion batch | 40.810959 |
| Later validation observation | 41.011212 |

The immediate counter increase was **17.919050GB**. Deleted logical
bytes total18.210412GB and allocated-file bytes18.218598GB; these are distinct
measurements. Background activity, metadata and shared extents prevent assigning
all discrepancies to one cause. Later increases are not evidence of additional
cleanup: only2,494files were removed. Summed per-batch observations are retained
separately, rather than silently attributed to unique per-repository extents.

| Repository | Before logical(per-path)GB | After logical(per-path)GB | Before unique-inode allocated GB | After unique-inode allocated GB | Deleted logical GB | Observed deletion-batch free change GB |
|---|---:|---:|---:|---:|---:|---:|
| ssta-model | 47.420144 | 40.715629 | 47.608746 | 40.897810 | 6.756530 | 6.759780 |
| globetest | 37.481913 | 26.028032 | 37.522113 | 26.068173 | 11.453882 | 11.158528 |

Inventories include newly created small M02 audit artifacts, so directory-size
changes are not identical to removed lengths. Installed Python/frontend dependencies,
builds and caches were inspected and retained; sufficient capacity was reclaimed
without uninstalling tools or breaking the current application. No abandoned Git
pack deletion was needed; reachable/dangling objects and history remain intact.

## What was retained and why

- All raw/processed source datasets, including both Argo raw files, all user-supplied
  DUACS daily files, original H/masks/geometry/areas/volumes and CNES/E3 fields.
- V02-R,annual24 full PCs/maps/bases,B0 and its matched control; B1,D0,D1 and their
  required comparisons remain intact. O01/O01-T/O02 observations,volume weights,
  masks,pairs,bases,statistics and all K/L evidence are protected.
- All original reports,configurations,research source/tests,exact phase source
  archives,integrity manifests,completion receipts,budgets,acceptance/failure
  summaries,compact scientific statistics and useful final figures remain.
- All pinned application datasets and runtime assets remain. Globetest's existing
  .gitignore modification is byte-identical; no sibling tracked file was changed.
- The3.366GB DUACS daily archive is retained. Product/version/coordinates/request
  provenance is good, but exact remote recovery of these manually subsetted files,
  including container metadata/fingerprints and provider access, is not independently
  established. A catalogue URL/DOI is not proof of exact recovery. No new download.
- Older4.424GB V01-G2 dense convergence evidence and0.739GB stopped V02 outputs
  remain: source/acceptance dependencies were inspected, but a broader complete
  retirement/recovery audit was not justified merely to exceed the achieved target.
  Pinned legacy transport cases remain current catalogue dependencies. I/I2 products
  are modest and useful operator/gradient evidence, so were retained rather than
  retired solely because the integration branch was deferred.
- The sole scientific script inside globetest/.pytest_cache remains byte-identical
  to M01's recorded hash. No cache directory was recursively classified disposable.

The complete A–F dependency classification and largest retained assets are in local
maintenance products. Byte-identical raw groups are reported separately; even a
verified duplicate is kept if both paths are active dependencies. Files of uncertain
recovery/dependency status were retained, never guessed disposable to meet a target.

## Reproduction and bounded checks

[Immutable compact ledger](archive/m02_retired_artifacts.json.gz) lists each exact
repository-relative path,type,original logical/allocated size,SHA256,class,reason,
authorization and successful retirement time. Its class references resolve to the
[reproducibility register](m02_retirement_classes.json), which records original
manifests,exact source/configuration identities,required input manifests,retained
evidence,regeneration commands and original verification criteria. The
[checksum registry](m02_retirement_registry.json) binds ledger,required-input
manifest and class definitions. Ledger bytes are deterministic gzip JSON, not data
arrays; no raw dataset or generated trajectory is published.

For model classes, restore the original production source/configuration archive in
an isolated fresh reproduction root, expose original retained inputs and source
preparations read-only, and run the original production entry point with its original
single-thread policy. Output directories/start markers must be fresh in that NEW
root only. Restore matching final analysis/publication sources for postprocessing;
later documented analysis fixes must not be confused with production source versions.
Do not overwrite retained historical evidence. Original numerical/physical guards,
original bounded refinement criteria and compact reported values remain the target.
Ensure the interpreter imports the reconstructed source tree, not the live editable
installation: set `PYTHONPATH="$PWD/src"` inside the fresh ssta-model reproduction
root and verify the imported module paths before running the original command.
The recorded class commands are original entry points, not permission to overwrite
the live output tree. For globetest run the original script from the NEW coherent
77d5394checkout, supplying retained raw/mask/PC/baseline paths explicitly; do not
run the historical command against the current live source just because its
original working directory is recorded. Keep software versions/units/calendars
as in retained original metadata and compare against original acceptance evidence.
No full trajectory regeneration was run during M02, and **bitwise reproducibility
of retired output containers is not claimed**.

For sibling diagnostics, current producer files were found different from original
completion hashes. All four exact original versions were recovered together from
coherent Git tree77d5394494d85d1bbf63104dd8a4052b57c68927, archived locally and matched
the recorded hashes. The class register specifies the exact original command,
raw surface/mask,original12PC bases and complete baseline regression dependencies.
Those inputs,all seasonal coefficient arrays and final reports/CSV/figures remain.
Regenerate into a NEW output path using that original tree and original tolerance,
not an assumed current-code equivalent or a newly fitted scientific model.

Bounded actual-data checks reproduced98 monthly/annual one-cell diagnostic values
with original guarded tolerances (max mixed-unit absolute difference1.59e−12),
and source increments for every model retirement class within original3e−14K/day
absolute/2e−12relative source tolerances. An initial new near-zero bias comparison
failed at7.55e−16W/m² because it imposed a relative tolerance on a roundoff-scale
quantity; bias is not in the original producer's baseline guard. The original
five guarded metrics were used, correlation/SD diagnostics retained, and the failed
source/log preserved. No original scientific test or criterion was weakened.
No ocean state was advanced and no expensive full dataset reconstruction ran.

## Retirement-aware verification and retained-history status

[Verifier](../src/ssta_model/artifact_retirement.py) permits intentional absence only
for an exact executed path **and its original expected hash** from the checksum-bound
ledger. Existing files still require their original hashes. Unexpected missing or
changed files fail. Required inputs can never receive a retirement exception.
Path traversal,symlinks,noncanonical aliases,duplicate/pending rows and tampered
ledger data fail. A regenerated file is fully restored to an old seal only if
its ORIGINAL hash verifies. Numerical-only reconstruction requires independently
verified separate version evidence, not silently replacing an original checksum.

Legacy strict preservation functions were left unchanged: they may correctly fail
when asked to prove that a deliberately retired experiment is still fully retained.
Authorized live-document/source-version accounting remains a separate exact-archive
requirement, not a retirement exemption for changed files. Original historical
completion is still true; current retention is now **verified with authorized
retirements**, not falsely labelled fully retained. There is no ignore-missing flag,
prefix exemption or generic preservation bypass.

```sh
.venv/bin/python experiments/verify_retained_research.py required
.venv/bin/python experiments/verify_retained_research.py v04l-inputs
.venv/bin/python experiments/verify_retained_research.py v04l-capacity
# For a repository-relative SHA map at a compatible historical document/code version:
.venv/bin/python experiments/verify_retained_research.py manifest --manifest PATH
```

All45,366required retained fingerprints pass, including all45raw-input files.
Actual B0 source/geometry loading passes without obsolete rejected trajectories
or ocean steps. Exact missing-file comparison found only the2,494authorized paths;
no unapproved scientific mutation. Both Git integrity checks exit0; dangling objects
are retained. Seven strict retirement tests and23retirement/API tests pass;
11sibling application/seasonal-method tests pass. Style checks pass. No build,
export,reconstruction,simulation or remote globetest publication was performed.

## V04-L readiness and separate publication

V04-L's original479interval/480endpoint,24bounded-check,precision/retention and
10GBsystem-headroom requirements are unchanged. Capacity is recalculated from
its frozen PRE-retirement file-size measurements—not the now-smaller retired
folders. The storage gate passes; its fresh restart-safe execution implementation,
scientific acceptance and final publication are still pending. **Do not start L
as part of M02.** No other physical investigation or V05 runs.

The existing uncommitted L configuration,report,preflight and full maintained-
document edits were archived exactly before M02 and retained. Shared documents
are staged as HEAD-at-start plus only common M02 additions; the working files keep
all original L content plus those same additions. Exact published/working hashes
and separation proofs are retained. The L configuration/report are NOT staged or
published. No reset,stash,discard or rewrite of L work is used. Globetest source,
HEAD,remote and its original dirty .gitignore state remain unchanged; no commit/push
there. Exact M02 commit,remote verification and remaining L working-tree status
are recorded in the local completion receipt after successful publication.

[Maintenance evidence](../runs/maintenance/m02_artifact_retirement/).
