# Repository structure and safe local paths

This reorganisation changes access paths and documentation organisation, not
physics, parameters, scientific inputs, saved results or experiment registrations.
The practical choice is to retain established scientific locations rather than
move gigabytes whose absolute paths appear in historical execution records.

## Directory guide

```text
configs/                         tracked scientific definitions and registries
  baseline_sst.toml              permanent baseline definition
  pinned_experiments.toml        protected baseline and four paint drops
  pc_ekman_*.json                original stress import/working-input identities
data/                            ignored scientific inputs; optional SSTA_DATA_ROOT
  raw/                           authoritative ERA5 SST and original MLD
  external/                      imported original stress regressions and PCs
  processed/                     H, ERA5 mask/SSTA, PCs, heat regressions, circulation
    pc_ekman/                    verified derived PC face-transport products
  temp/                          original supplied partner sources and legacy arrays
runs/                            ignored outputs; retained existing paths
  pinned_experiments/            protected baseline_sst and four regional paint drops
  interactive_damping/           disposable UUID previews; existing five-run policy
  application_cache/             source-bound preview, heating and exchange caches
  advection_kernel_cache/        source/compiler-keyed acceleration
  *_validation/, *_audit/        unique validation/diagnostic evidence, retained
  local_storage_cleanup/         prior inventory, deletion ledger and archive proposal
  repository_architecture_cleanup/ before/after inventory, hashes and functional checks
src/ssta_model/
  paths.py                       canonical current locations, without file mutation
  physics/, forcing/, core/      unchanged scientific responsibilities/public imports
  data/, analysis/               preparation/validation and offline diagnostics
  api.py, interactive*.py         optional local execution/retention adapters
experiments/                     unchanged thin command names, rooted at project
frontend/                        Cesium/Vite; Static assets and API URLs unchanged
tests/                           numerical, input, API, integrity and path tests
docs/
  model_data_and_process_provenance.md  current scientific lineage and limitations
  baseline_sst.md                 protected baseline verification instructions
  archive/investigations/         indexed historical circulation/advection reports
  archive/experiment_evidence/    pre-existing compact results and provenance
```

No empty conceptual `viewer/`, `parameters/`, `ocean/` or `atmosphere/` directories
were created. Public Python imports remain compatible. Existing API asset URLs,
Static membership, source manifests, pinned paths and scientific configurations
remain unchanged. `data/temp/` is an authoritative supplied-data collection despite
its misleading historical name; it is **not** disposable temporary storage.

## Dependency map and preservation decisions

The pre-move audit used the current architecture, process provenance, baseline
verification, prior cleanup ledger, configuration/source references and a fresh
whole-checkout inventory (including ignored dependencies, caches and Git metadata).
No Git object or unresolved temporary pack was opened for scientific processing,
relocated or deleted. The 15 unresolved packs remain outside this task.

```mermaid
flowchart TD
  raw[Raw ERA5 SST and original MLD] --> processed[Processed H, ocean mask and SSTA]
  heat[Original atmospheric PCs and heat regressions] --> processed
  partner[Supplied stress, MDT-derived currents and partner archives] --> circ[Prepared mean circulation]
  regression[Original external stress regressions and PC diagnostics] --> pc[Derived PC face transports]
  processed --> preview[Source-bound half-degree preview cache]
  circ --> preview
  processed --> heating[Ekman gradient-heating cache]
  regression --> heating
  preview --> runtime[Existing coupled model kernels]
  pc --> runtime
  heating --> runtime
  config[Tracked configurations and parameters] --> runtime
  runtime --> disposable[Unique interactive outputs and five-run retention]
  runtime --> pinned[Protected scientific baseline and paint drops]
  circ --> static[Permanent Static assets]
  pinned --> registry[Explicit pinned registry and integrity seals]
  registry --> api[Unchanged API URLs and Cesium playback]
  disposable --> api
  static --> api
  historical[Archived methods and compact evidence] -. reproduction commands .-> runtime
```

- **Authoritative:** all raw/external/partner inputs, original PCs/regressions,
  scientific manifests/configurations. Leave in place with before/after hashes.
- **Required derived inputs:** processed H (including original comparison variants),
  ERA5 mask/SSTA, circulation and PC face products. Leave in place; do not regenerate.
- **Source-bound caches:** preview/heating/exchange and compiler caches. Retain;
  changing adapter source may legitimately select a new cache identity on a future
  explicit run. Old identities/results are not rewritten or relabelled.
- **Protected evidence:** all pinned packages and unique validation/audit/historical
  results. Leave in place. Historical retirement records remain immutable evidence.
- **Disposable previews:** only the existing API policy determines eligibility;
  this task does not clear or prune them.
- **Temporary/build/dependency products:** inventoried and retained. No cleanup
  deletion is necessary for this architectural change.

## Current path resolution

[paths.py](../src/ssta_model/paths.py) provides `project_root`, `data_root`,
`processed_root`, `cache_root`, `pinned_root`, `interactive_root`, `validation_root`,
`resolve_path` and `source_key`. Defaults exactly preserve the existing layout.
Entry points no longer independently derive the checkout from their own filenames.
Runtime/preparation input consumers resolve repository-relative `data/...` paths
through the same small module. Configured absolute input paths remain explicit.
`validation_root` deliberately means the existing `runs/` parent of named packages;
no validation evidence was relocated merely to satisfy a conceptual tree.

To use an **already populated** alternative data directory:

```sh
export SSTA_DATA_ROOT=/absolute/path/to/data
python -m uvicorn ssta_model.api:app --reload
```

The directory must contain the existing `raw/`, `external/`, `processed/` and
supplied `temp/` hierarchy and compatible source manifests. Nothing is copied,
created, fitted or downloaded by path resolution. Relative overrides are rejected.
Results, configs, Static assets, pinned packages and retention boundaries stay
in the checkout. Omit/unset the variable for the original local layout. Legacy
standalone investigation commands with explicit CLI paths retain their documented
root-relative conventions; pass their source/output arguments explicitly when
using another data directory. This is not automatic migration of old records.

`source_key` retains logical `data/...` hash keys when a current input is external.
Historical manifests retain their original absolute execution paths and hashes;
this is separate from resolving current access. No symlinks are introduced.

## Relocation and audit records

[architecture_relocations.json](architecture_relocations.json) is the tracked
machine-readable relocation ledger: seven historical Markdown reports,
**227,354 original bytes**, zero scientific files/bytes. Each record includes old
absolute/relative paths, new paths, original hash, byte-identical relocation hash,
current post-link-repair hash and updated incoming-reference files. Markdown links
were resolved against the old document directory and repaired for the new one.
Scientific conclusions and recorded execution identities were not rewritten.
The [archive index](archive/investigations/README.md) links every moved report.

The local ignored audit directory contains full file-by-file before/after
inventories and classifications, protected SHA-256 maps, source reference scan,
full baseline/four-region integrity results, test logs and bounded model checks.
The initial snapshot contains **18,628 files, 17,609,309,316 logical bytes**;
1,286 original scientific/configuration/protected asset files were hashed.
Installed dependencies and unrelated Git objects are size-inventoried rather than
misrepresented as disposable science. No file was deleted or compressed.

## Verification

See the local `validation.json` for final counts and commands. Verify existing
pinned science without regenerating it:

```sh
python experiments/run_baseline_sst.py --verify
python experiments/run_atlantic_paint_drop.py --verify
python experiments/run_regional_paint_drop.py --region north_pacific --verify
python experiments/run_regional_paint_drop.py --region south_atlantic --verify
python experiments/run_regional_paint_drop.py --region southern_indian --verify
python -m pytest
ruff check .
ruff format --check .
cd frontend
npm test
npm run build
```

The bounded actual-data check reads existing caches directly, avoiding scientific
preparation and long reruns. It checks both hemispheres and mean/PC circulation
with atmospheric and Ekman heating, advection, diffusion and paired exchange;
mean-flow first-month results are compared with the protected float64 baseline.
It publishes no experiment and modifies no existing result. Synthetic numerical,
API/default, original-PC, source-identity and clear/pinned isolation tests remain
part of the complete suite.

### Completed validation

- **286 Python tests**, Ruff lint/format, **70 frontend tests**, production build
  and relocation-ledger verification pass. Existing Starlette deprecation and
  Cesium bundle-size advisories remain non-failing.
- Of the 1,286 initial hash records, **1,284 are byte-identical**. The only two
  differences are the deliberately updated directory guides `data/README.md` and
  `configs/README.md`; both old/new hashes remain in the audit. All scientific
  sources, JSON/TOML configurations, Static assets and pinned files are unchanged.
- Full baseline verification and all **1,203 pinned integrity records** pass
  before and after. No stored provenance, five-year output or colour asset changed.
- The bounded actual-data check took **5.42 seconds** for February 1979 in both
  hemispheres under both mean and PC-variable circulation. Mean-flow SST matches
  the protected baseline **bitwise (maximum difference 0 K)**. All four solves
  remain finite with unchanged support; maximum physical solver budget residual
  is **4.54×10⁻⁸ W/m²**, within the unchanged 10⁻⁶ W/m² limit. The original
  24-state PC prefixes match exactly. No long simulation was run.
- Real browser checks load Static, the baseline initial/final months and all four
  paint-drop regions with their unchanged 0–1 K scale. The actual preview submit
  handler sends the original gamma/kappa, four tendencies ON, mean circulation
  and three-day paired coupling. That request was intercepted with a controlled
  validation response; it did not start another simulation. The live clear-plan
  lists zero eligible runs and excludes all pinned products; isolation/retention
  behaviour also passes the API tests.
- **Zero scientific files moved; zero files deleted.** All seven report moves
  and repaired incoming links are tracked. No symlink dependency was introduced,
  no scientific input was regenerated, and all 15 unresolved Git packs remain.
