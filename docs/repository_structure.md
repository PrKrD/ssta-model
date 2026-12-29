# Repository structure and current local paths

See the [current route table](engineering/command_catalogue.md) before using
legacy scripts. [E03c](engineering/e03c_repository_restructuring.md) records
the tested boundaries and retained path exceptions.

Scientific data have exactly **two** top-level directories. Original imports and
partner-provided evidence live under raw; validated derived model inputs remain
under processed. [The data relocation report](data_directory_reorganisation.md)
and [per-file hash ledger](data_relocations.json) document the actual moves.

```text
configs/                         tracked scientific definitions and registries
data/
  README.md                      input guidance and historical preparation provenance
  raw/                           original ERA5 SST and MLD
    atmosphere/mslp_wind_stress_regression/  original stress fits/PC diagnostics
    partner_circulation/         all original supplied partner data and scripts
  processed/                     H, mask, SSTA, atmospheric PCs, heat regressions
    pc_ekman/                    verified derived PC face transports
runs/                            ignored results and validation; existing paths retained
  pinned_experiments/            protected Paint Drops, baseline, N03, V02-R and archived S cases
  interactive_damping/           disposable UUID previews; existing five-run policy
  application_cache/             source-bound preview/heating/exchange caches
  advection_kernel_cache/        source/compiler-keyed acceleration
  *_validation/, *_audit/        unique diagnostic evidence
  local_storage_cleanup/         original storage audit and deletion ledger
  repository_architecture_cleanup/  preceding architectural audit
  data_directory_reorganisation/    actual data moves and current verification
src/ssta_model/
  headless.py, prospective.py    maintained orchestration and admission
  monthly*.py, accepted_history.py  advancement, diagnostics, audits, restart
  file_identity.py               exact file hashes and bounded paths
  historical/                    omitted-argument adapters, not all past research
  paths.py                       application locations and historical access mapping
  physics/, forcing/, core/      scientific kernels and integration
  data/, analysis/               preparation/validation and offline diagnostics
  api.py, interactive*.py         optional local execution/retention adapters
experiments/                     historical, analysis and qualification commands
tests/                           numerical, input, API, integrity and path tests
frontend/                        Cesium/Vite; Static assets and API URLs unchanged
PROVENANCE.md                    current scientific lineage and limitations
docs/
  experiment_index.md            historical decisions and evidence
  baseline_sst.md                 protected baseline verification instructions
  archive/investigations/         indexed historical circulation/advection reports
  archive/experiment_evidence/    retained compact results and provenance
```

No empty conceptual source/configuration folders or new frameworks are introduced.
Public imports, numerical kernels, scientific parameters, API URLs and the
protected/disposable storage boundary remain compatible. Pinned packages were
not moved. Original partner products are supplied scientific evidence, not
production circulation or a replacement for the selected H.

## Dependencies and preservation

```mermaid
flowchart TD
  raw[Raw ERA5 SST and original MLD] --> processed[Processed H, ocean mask and SSTA]
  heat[Original atmospheric PCs and heat regressions] --> processed
  partner[Raw partner circulation sources and archives] --> circ[Prepared mean circulation]
  regression[Raw original stress regressions and PC diagnostics] --> pc[Derived PC face transports]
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
  registry --> api[Stable API URLs and Cesium playback]
  disposable --> api
  static --> api
```

- Raw/processed science, source manifests, original PCs/regressions and unique
  partner evidence are never disposable preview storage.
- Pinned baseline and all four paint drops remain under their established paths,
  hash-verified and excluded from Clear Experiments and retention.
- Source-bound caches retain their identities and existing products. Adapter/source
  changes may select new cache keys on future explicit runs; old evidence is not
  relabelled. No data were regenerated as part of the reorganisation.
- Unique validation and historical evidence remain accessible under their existing
  locations. No historical result, source manifest or scientific configuration was
  rewritten to claim it originally ran using a later location.
- The 15 unresolved temporary Git packs remain untouched.

## Prospective science versus application access

[E03a](engineering/e03a_case_and_input_architecture.md) takes an explicit
absolute checkout. Only declared data products use SSTA_DATA_ROOT; the
pinned Annual24 pair remains under its original checkout-relative runs paths.
Do not start a server, search external aliases or use an archived sibling for
scientific admission. Earlier preparation commands may still require their
original layout. Scratch, evidence, display and restart products are distinct.

[E03b](engineering/e03b_shared_scientific_runner.md) adds the package command
`python -m ssta_model.headless`. Its portable output root holds an output
subdirectory with v3 journals. Real preflight writes only a manifest and
lock, not states. Bounded [E03d](engineering/e03d_representative_scale_qualification.md)
adds real histories with separate numerical_verification products.
[E04f](engineering/e04f_integrated_qualification.md) uses the same layout
for a distinct annual identity. [Plots](../experiments/e04f_figures.py)
consume retained summaries and maps, never launch the model.
[E04a](engineering/e04a_history_verification.md) reads earlier headless v2 histories without migration.
[E04b](engineering/e04b_execution_identity_efficiency.md) keeps runtime bindings
in the headless process, not in a persistent cache. Use distinct absolute
roots under runs for each identity. [E04c](engineering/e04c_monitoring_and_diagnostics.md)
keeps observation in [monthly diagnostics](../src/ssta_model/monthly_diagnostics.py)
and cell accounting in [monthly advancement](../src/ssta_model/monthly.py).
[E04d](engineering/e04d_advection_optimisation.md) adds the native ledger pass to the
[existing C kernel](../src/ssta_model/physics/muscl_kernel.c), loaded through
[the checked interface](../src/ssta_model/core/advection_acceleration.py).
[E04e](engineering/e04e_thermal_optimisation.md) builds the
[thermal loops](../src/ssta_model/physics/thermal_kernel.c) into that same
optional library. Both translation units determine the build identity.

## Canonical access

The API example below concerns application access, not E03a.

[paths.py](../src/ssta_model/paths.py) exposes `project_root`, `data_root`,
`raw_root`, `partner_root`, `stress_regression_root`, `processed_root`, `cache_root`,
`pinned_root`, `interactive_root`, `validation_root`, `resolve_path` and `source_key`.
The former external/temp directory prefixes are current-access aliases to raw
subdirectories, not filesystem compatibility folders. Historical manifests retain
original values; the [data ledger](data_relocations.json) is the separate mapping.

To use another **already populated** data root with the same two-directory layout:

```sh
export SSTA_DATA_ROOT=/absolute/path/to/data
python -m uvicorn ssta_model.api:app --reload
```

Relative overrides are rejected. No copy/download/fitting occurs during path
resolution. Configurations, results, Static assets, pinned packages and retention
boundaries stay in the checkout. Other explicit absolute input paths retain their
meaning. Standalone historical commands with explicit source arguments keep their
CLI conventions; not all accept relocated inputs. Never redirect a sealed path.

## Audit records and verification

The preceding [architecture ledger](architecture_relocations.json) records seven
historical Markdown report moves (227,354 original bytes) and repaired links. Its
snapshot predates actual data relocation and is retained as historical evidence.
[The current data ledger](data_relocations.json) records all 24 actual input moves
(1,849,187,370 bytes), verified before/after hashes and the removal of Finder
metadata. No scientific file duplicates were found, and none were deleted.

Run tests and read-only package verification with:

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

The earlier relocation study (not a preflight command) validated relocated original regression/PC files
against their original hashes and existing face/heating caches, then advanced
February 1979 in both hemispheres with mean and PC-variable circulation, heating,
diffusion, advection and paired exchange. It compared mean-flow states with the
protected float64 baseline, without publishing experiments or rerunning five years.
The [data verification report](data_directory_reorganisation.md) points to current
ignored numerical, integrity, browser and test evidence.
