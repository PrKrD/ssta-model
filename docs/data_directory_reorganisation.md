# Verified two-directory scientific data layout

Completed 30 November 2026. Only `raw/`, `processed/` and `README.md` remain
immediately under `data/`. The old `external/` and `temp/` directories were
physically removed after verified same-filesystem moves; no compatibility folders
or symlinks were created.

```text
data/
├── README.md
├── raw/
│   ├── 78c42a1ddf5ba77c929fd589ff5d3c61.nc  # existing original ERA5 SST
│   ├── mld_dr003_ref10m_v2023.nc            # existing original MLD
│   ├── atmosphere/
│   │   └── mslp_wind_stress_regression/    # original fits, PC diagnostics, manifest
│   └── partner_circulation/                # all original supplied partner files
└── processed/                             # unchanged validated model inputs
    ├── *_pcs.nc, *_regression.nc
    ├── *_surface*.nc, *_era5_ssta.nc
    ├── era5_ocean_mask.nc
    ├── mean_circulation_era5_1979_2025.nc
    ├── pc_ekman/
    └── original scientific manifests/comparison products
```

## Actual relocation and scientific classification

| Original collection | Current collection | Files | Bytes |
|---|---|---:|---:|
| `data/external/mslp_wind_stress_regression/` | `data/raw/atmosphere/mslp_wind_stress_regression/` | 7 | 627,419,362 |
| `data/temp/` | `data/raw/partner_circulation/` | 17 | 1,221,768,008 |
| Total | Same filesystem; no scientific content rewrite | **24** | **1,849,187,370** |

The first collection contains four original twelve-mode NH/SH annual joint
stress-regression NetCDF files, two original PC-diagnostic NetCDF files, and its
unchanged import manifest. Their original upstream paths, fit periods, PC
standardisation and source hashes remain intact.

Every partner file was inspected: both Python scripts were read without execution;
all NPZ array names/shapes/dtypes and NetCDF dimensions/variables/units were
inventoried in the local audit. Both supplied ERA5 stress files, the partner's
mask, both mean-stress archives, all three pumping archives, geostrophic velocity,
H/velocity/subduction archives, all three Holte-labelled products and both scripts
are retained unchanged. These are **original supplied investigation inputs** even
when the partner computed them from another source. They are not automatically
validated model-ready products: several legacy branches have unresolved provenance
or inconsistent signs. Accordingly none was promoted into production `processed/`.
Existing validated circulation, H, forcing, mask and PC face products remain there.

SHA-256 comparison of **all 50 original data-tree files** found **no byte-identical
scientific duplicate files**. Similar arrays do not imply identical archives.
In particular the partner's land-mask payload resembles the production mask but
has different file metadata/bytes, and the Holte-labelled archives contain unique
legacy evidence. No scientific file was deleted. Only the **8,196-byte Finder
`.DS_Store` metadata file** was removed to satisfy exact top-level membership;
its original path, size, hash and reason are recorded in the ledger.

## Current access versus historical provenance

[paths.py](../src/ssta_model/paths.py) now provides raw, partner and stress-regression
roots, with `SSTA_DATA_ROOT` still optionally replacing the data root. The existing
`EXTERNAL` Python constant remains import-compatible but points to the new raw
regression directory. Runtime regression import/validation, variable Ekman faces,
Ekman-gradient heating and independent stress/circulation investigations use
current locations. Relevant CLI source arguments resolve historical locations too.
No scientific configuration/parameter or frontend URL changes.

The small `DATA_RELOCATIONS` prefix map translates historical repository-relative
paths and recorded absolute paths inside this checkout/configured data root when
**explicitly passed for current access** to `resolve_path`. It does not mutate a
manifest, rewrite upstream `globetest` paths, guess arbitrary external locations,
or create old directories. A historic absolute path from another checkout can
be resolved using its recorded repository-relative key in the ledger. Other
explicit absolute paths retain their original meaning.

Original input manifests, saved scientific outputs, execution fingerprints and
archived investigation text still describe their original runs. They retain old
source paths and hashes. The separate [machine-readable data ledger](data_relocations.json)
records old absolute/relative paths, new absolute/relative paths, byte counts,
classification and matching before/after hashes for every relocated file.
The earlier [architecture ledger](architecture_relocations.json) remains the
historical record of the preceding documentation-only reorganisation.

Scientific code/adapter changes may legitimately select new source-bound cache
identities on a later explicit run. No cache identity or historical hash was
rewritten to conceal that fact; existing caches and pinned results remain intact.
This task performs its bounded check by reading and validating existing caches,
not regenerating scientific input products or rerunning a five-year experiment.

## Local verification evidence

Ignored `runs/data_directory_reorganisation/` contains:

- `before_data.json`: all original input paths, sizes and SHA-256 values.
- `partner_metadata.json`: safe array/NetCDF inventory; no whole-array dumps.
- `duplicates.json`: empty list from exact file-hash comparison.
- `relocation_progress.json`: per-file before/after move records.
- `before_protected.json` / `after_protected.json`: full pinned/Static file hashes.
- `validation.json`, test/build logs, baseline/four-region checks and bounded
  actual-data model comparison.

Required final filesystem checks are explicit:

```sh
test ! -e data/external
test ! -e data/temp
python -c 'from pathlib import Path; assert {p.name for p in Path("data").iterdir()} == {"raw", "processed", "README.md"}'
```

No simulation, parameter, source NetCDF contents, processed scientific product,
pinned package, Static asset or unrelated Git temporary pack was changed.

## Completed results

- All **48 original scientific/input files** are SHA-256 unchanged at their
  retained or relocated paths. All **1,221 pinned/Static files** are byte-identical;
  full baseline verification and all **1,203 pinned integrity records** pass.
- **289 Python tests**, **70 frontend tests**, Ruff lint/format and the production
  build pass. Existing Starlette deprecation and Cesium bundle-size advisories
  remain non-failing.
- The real-input check took **10.07 seconds** including source validation. It
  opened the relocated fits and PC diagnostics, confirmed exact original PC
  values/time/modes and source hashes against existing face/heating caches, and
  advanced February 1979 under mean and variable circulation in both hemispheres.
  Both mean-flow fields match the protected float64 baseline exactly: **0 K maximum
  difference**. All active values are finite with unchanged support. The maximum
  physical solver budget residual is **4.54×10⁻⁸ W/m²**, below the unchanged
  10⁻⁶ W/m² limit.
- Static, the baseline and Paint Drops load in the browser; the fixed paint-drop
  scale remains 0–1 K. No frontend, API default, physics kernel or scientific
  configuration was changed.
- Both required absence checks and exact data-root membership pass. No symlink
  compatibility path exists, no scientific duplicate was deleted, and no unique
  evidence or unrelated Git temporary pack was touched.
