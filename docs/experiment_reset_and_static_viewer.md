# Experiment history reset and standalone Static viewer

## Purpose and result

The application now opens in **Static**, a non-temporal collection of fixed
scientific inputs and supported diagnostics. Nine previously selectable
experiments were retired. Old historical/pilot registrations and old interactive
UUID scans cannot repopulate the current history. Scientific equations, numerical
kernels, configurations, source data and processed physical inputs are preserved.

The reset removed **3,512,058,288 file bytes (3.512 GB; 3.271 GiB)** across 25
inventoried generated folders, including the old historical display export.
Immediately around deletion, filesystem free space increased by **3,520,253,952
bytes**; allocation, compression and unrelated filesystem activity make that
counter different from logical file sizes. Evidence, new Static assets and the
required application cache use some of the recovered space. This is a deliberate
retirement of generated results, not a deletion of research knowledge.

## Launch and future experiments

With the retained authoritative processed inputs installed, from the root:

```sh
python -m pip install -e ".[dev,api,visualization]"
python experiments/export_static_viewer.py
python -m uvicorn ssta_model.api:app --reload
```

In another terminal:

```sh
cd frontend
npm ci
npm run dev
```

Open the reported Vite URL, normally http://127.0.0.1:5173/. Static also works
without the API once assets exist. Its initial field is mixed-layer depth.
Select another fixed dataset to inspect it; there is no simulation date or
monthly playback. No monthly ERA5 anomaly buffer is loaded in this mode.

Fast preview is the initial simulation mode. Select **Horizontal advection only**,
**Obduction only**, or **No ocean circulation process**, adjust gamma/kappa, and
press **Run Simulation**. A successful validated result loads automatically and
appears as `Preview 001 · Advection` (or Obduction/Control). Parameters appear
separately. The 24 states retain January 1979 initialization through December
1980, with February first integrated; monthly interval-end timestamps are
unchanged. Model, ERA5, differences, matched controls, process coverage and
playback remain available. Selecting Static again removes temporal controls.
Native damping-only mode remains available, using standalone geometry too.

One active job, scientifically keyed result reuse, C MUSCL acceleration with
fallback, seven-day coupling, monthly-only output, failure reporting and bounded
five-completion disposable retention remain. Combined advection/obduction is
still rejected. Static is outside run retention. Cold-cache preparation or
compilation can add startup time; this reset does not establish a new two-year
runtime benchmark.

## Fixed fields and scientific meanings

All masks are fractions with a stated denominator, not unlabeled category codes.
Different native/preview definitions have separate selector entries.

| Dataset | Units | Meaning and aggregation |
|---|---|---|
| Mixed-layer depth H | m | Selected bilinear late-winter de Boyer Montégut H, averaged over finite positive-H native spherical footprints. The original containing-cell polar exception beyond ±89.5° remains. |
| Active SST model domain | fraction | Native active area / complete displayed footprint area. This is the prepared actual SST domain, including its extratropical/initial-data exclusions. |
| ERA5 ocean fraction | fraction | ERA5 `lsm < 0.5` ocean area / complete displayed footprint area. Ocean minus active is inactive ocean; one minus ocean is land within the tile. |
| Mean velocity availability | fraction | Finite combined geostrophic/Ekman vector area / active area, native 0.25°. This is not stencil support. |
| MUSCL core, native | fraction | Actual native 0.25° supported MUSCL core / active area. |
| MUSCL core, preview | fraction | Actual strict 0.5° preview stencil / active area, from the same `preview_inputs` used by the runner. |
| Obduction support, preview | fraction | Strict complete-active-child S_u support / active area. Zero coverage means unsupported, not physically zero exchange. |
| Known-zero obduction, preview | fraction | Supported exactly-zero-exchange area / all active area. |
| Positive obduction, preview | fraction | Supported positive-exchange area / all active area. This plus known-zero coverage equals support. |
| Equivalent obduction damping Γ_obd | W m⁻² K⁻¹ | Supported overlap-area mean of the prepared coarse coefficient. Candidate zero-subsurface-anomaly reservoir, not an observationally validated damping estimate. |
| Mean circulation speed | m/s | Both native combined velocity components are averaged on the same supported overlap area, then their vector magnitude is calculated. This is a native diagnostic on display tiles, not a reconstructed preview face velocity. |
| Total subduction / obduction S_u | m/year | Supported-area signed mean of the prepared native diagnostic, with 365.25 days/year used only for display conversion. Positive means downward subduction, negative obduction. Source remains m/s. |

Land/inactive/active fractions can coexist in coastal tiles. The existing
geometry contains only the original extratropical H tiles: bare land and omitted
tropical regions are not newly gridded or pickable land cells. The separate
ocean and active fractions identify the components **within** retained tiles;
no claim is made about masks outside them. This limitation preserves the exact
coastline geometry requested.

The obduction closure is unchanged:

\[
\lambda_{\rm obd,c}=\frac{\sum_{i\in c} A_i\max(-S_{u,i},0)}{\sum_{i\in c} A_iH_i},
\qquad
\Gamma_{\rm obd,c}=\rho_o c_o H_c\lambda_{\rm obd,c}.
\]

It requires all active native children to have valid support. Opposing signs of
S_u are not cancelled before extracting obduction. Lambda is volume-weighted;
Gamma is then calculated from coarse H. Displaying this coarse Gamma on viewer
tiles uses supported overlap area, with unavailable support excluded rather than
replaced by zero. Exactly zero remains a valid physical coefficient.

Signed S_u is the existing
\(S_u=-\nabla_h\cdot(H\mathbf v_{\mathrm{geo}})-w_{\mathrm{Ek}}\).
The display mean is not a new conservative divergence operator on the display
grid and must not be used as a replacement solver input.

## Provenance, grids and missing data

[The builder](../src/ssta_model/data/static_viewer.py) reads only:

- `data/processed/mean_circulation_era5_1979_2025.nc`;
- northern/southern selected `surface_h_era5_bilinear.nc`;
- northern/southern original `surface.nc` **only for the established geometry union**.

The circulation source SHA-256 remains
`75491b510183ea102b00a9e60b0a2473c32eaae6f344f34ef63f2bba90c21bfd`.
Its ERA5 stress period is 1979–2025; Maximenko velocities represent 1992–2002.
These are noncoeval mean diagnostic sources, not a newly fitted circulation.
The full per-input hashes are in the generated Static manifest and the durable
[protected-input inventory](archive/experiment_evidence/storage_inventory_before.json).

Geometry is reconstructed from processed inputs using the original half-degree
H-union cell membership, IDs, bounds, counts and order. All **128,762 cells**
were compared exactly against the pre-reset manifest before deletion. No camera,
Cesium globe, coastline primitive, coordinate convention or geographic target
was changed. Static was rebuilt successfully after all historical result and
display directories had been removed.

Native scientific fields use 0.25° centres; the preview uses its existing 0.5°
blocks with a separate exact polar row. The existing display tiles are offset
from preview centres. Both use the tested spherical footprint-overlap calculation,
including dateline wrapping, clipping and the assumption of a uniform classified
wet fraction inside each native footprint. They are never aligned by reshaping
or shifting array centres. Missing source vectors and coefficients remain
unsupported. Derived values are little-endian float32 with NaN missing; front-end
validation converts nonfinite values to null.

Sequential square-root colours are used for nonnegative fields. Support fractions
retain fixed 0–1 limits. S_u uses a symmetric diverging scale centred at zero.
Percentile limits affect colours only. Tooltips show the unsaturated field value,
units, bounds, provenance and the meaning of missing support. New SST/ERA5
comparisons share fixed symmetric colour populations; model-minus-control has
separate symmetric limits. These are display choices, not physical clipping.

The [static validation table](archive/experiment_evidence/static_field_validation.json)
records full ranges. In particular, Gamma reaches **3140.68 W m⁻² K⁻¹** on the
display grid, while signed S_u ranges from about **−25,519 to +20,169 m/year**.
Those strong candidate diagnostic extrema are preserved, not presented as
realistic validated exchange rates. See the existing circulation/obduction
reports for coastal gradients and closure limitations. At float32 precision,
positive plus known-zero support differs from total support by at most
**5.96 × 10⁻⁸**. Native and preview core fractions are demonstrably distinct.

## Registration and cache reset

[The tracked configuration](../configs/viewer_experiments.toml) now specifies
`static-reset-2026-11-29-v1` as the visible history epoch. There are no old saved
experiment registrations. API startup records, catalogue discovery and preview
result/control reuse all filter by this epoch. Protected flags on old results
cannot override it. Rebuilding identical Static assets now reuses a hash-validated cache even when
file modification times change; corrupted cached products are rejected.
The catalogue is served with `Cache-Control: no-store` and
requested without reuse; the frontend replaces the catalogue rather than merging
stale history. No browser selection storage is read. Static is a first-class
local collection, independently available even when the API is stopped.

The old explicit default-control UUID registration was removed. A preview can
calculate its own matched control or reuse a validated, parameter-compatible
control from the current epoch. Static/preview caches now live under
`runs/application_cache/`; they are required regenerable application products,
not experiment history. Their identities include authoritative data hashes and
relevant code/settings. They do not read the retired historical manifest,
monthly frames, native baseline cubes or protected UUID products. ERA5 monthly
display data are prepared only for simulations, not for Static initialization.

## Storage inventory, preservation and retirement

Machine-readable records are durable under [the evidence archive](archive/experiment_evidence/README.md):

- [Before inventory](archive/experiment_evidence/storage_inventory_before.json): every candidate file, size, symlink target, old catalogue and 38 protected scientific input hashes.
- [Verified evidence copies](archive/experiment_evidence/archive_manifest.json): source-to-archive mapping, sizes and SHA-256; exact duplicate evidence shares one copy.
- [Numerical output hashes](archive/experiment_evidence/retired_numerical_product_hashes.json): 1,097 discarded numerical products, without retaining their large arrays.
- [Deletion manifest](archive/experiment_evidence/deletion_manifest.json): exact retired paths, file bytes, reasons, evidence and reproduction commands; written before deletion and marked completed afterward.
- [Pre-cleanup checks](archive/experiment_evidence/pre_cleanup_checks.json), [updated report links](archive/experiment_evidence/updated_document_links.json) and [after inventory](archive/experiment_evidence/storage_inventory_after.json).

The [human-readable inventory](archive/experiment_evidence/storage_inventory.md)
classifies every retired directory. Largest removals were the historical baseline
(892 MB), old baseline display (611 MB), interactive UUID runs (532 MB), timestep
experiments including abandoned three-day partials (398 MB), browser layout
artifacts (263 MB), and performance outputs (175 MB). Validated global pilots
were intentionally retired only after preserving evidence. No ambiguous generated
run dependency remains in the current app; no old output folder was retained as
an unexplained exception. The newly required application cache remains (~71 MB),
and standalone Static assets occupy ~19 MB.

The archive preserves scientific JSON/CSV metrics, source hashes, resolved
configurations, completion/profiling/test records and figures/screenshots. 58
existing report links were redirected to verified archive files. Historical
reports have an explicit reset notice; their original numerical conclusions
remain intact. No complete simulation cube was moved into documentation.

The retirement helper validates the complete inventoried tree before its first
removal, refuses changed inventories and linked parent directories, and restricts
roots to an explicitly listed `runs/<folder>` or the obsolete baseline display.
Symlinks are inventoried with `lstat` and removed as links; targets are never
traversed. Archive sizes/hashes are rechecked. All 38 protected source/processed
files were hashed before and after, with identical results. Nothing under
`data/raw/`, `data/temp/` or `data/processed/` was deleted or edited; original
source files in the older workspace were untouched.

## Reproducing retired experiments

Tracked scientific definitions, source code, tests and input provenance remain.
To reproduce a historical baseline deliberately, restore its retained processed
inputs and run:

```sh
python experiments/run_historical_surface_flux.py --config configs/historical_surface_flux_bilinear_h.toml
```

The default output location is now absent and the runner can regenerate it.
This is a costly research action, **not** required to open Static or run current
previews, and it was not performed during this task. Exact bitwise reproduction
also depends on the recorded code revision, solver/library versions and original
inputs; output hashes and original resolved configurations are archived.

Legacy global/regional advection pilots and native performance/reference
comparisons require that baseline for prescribed inflow or comparison metrics.
[The global adapter](../src/ssta_model/core/advection.py) now raises an explicit
regeneration instruction when its saved baseline is missing. After reproducing
prerequisites, use the preserved commands in [experiments](../experiments/README.md)
and the original pilot/timestep reports. Legacy wind-stress/reconstruction
analyses may require their earlier generated diagnostic NPZs; regenerate them
in the documented order from retained raw/partner sources. These are not current
SST runtime inputs. No files were deleted from partner sources, selected H,
observed ERA5, PCs, regressions, masks, areas or the authoritative circulation.

## Verification and limits

- **199 Python tests**, **43 frontend tests**, Ruff checks/format checks and the
  production Vite build passed. Existing analytical numerical tests remain intact.
- New tests cover stale/protected history exclusion, restart persistence of new
  completions, concise names, safe manifest assets, Static outside retention,
  no legacy cache dependencies, exact archive copies, changed-inventory refusal,
  symlink-target preservation, weighted missing values and new monthly export
  using only standalone Static geometry.
- Existing spherical/dateline overlap, diffusion, MUSCL conservation, support,
  obduction closure, sign and parameter-isolation tests still pass.
- Actual-source **one February step** for both hemispheres passed for control,
  advection and obduction using newly rebuilt application caches. Active counts
  are 60,172 north and 69,193 south. The [smoke record](archive/experiment_evidence/reset_smoke.json)
  contains budgets and differences. No two-year/historical simulation was run.
- Cesium displayed all twelve Static fields, correct units/scale types and hidden
  playback; network inspection found **zero monthly/historical frame requests**.
  Geographic picking showed explicitly unavailable Gamma rather than zero.
  [Default H](archive/experiment_evidence/static_default.png),
  [Gamma](archive/experiment_evidence/static_gamma.png) and
  [signed S_u](archive/experiment_evidence/static_subduction.png) screenshots are retained.
- Browser completion/playback restoration is checked with a clearly labelled
  synthetic 24-frame API fixture, separately from the actual-source one-month
  numerical checks. It is not an additional scientific experiment or performance
  claim. The fixture uses temporary storage and is removed from the real app.

Remaining physical limitations are unchanged: incomplete coastal/velocity
coverage, noncoeval circulation climatologies, approximate preview spatial
connectivity, prescribed matched-control advection inflow, the zero-anomaly
subsurface reservoir assumption, and under-resolved strong exchange on seven-day
coupling. Static visual diagnostics do not resolve those uncertainties or enable
combined processes. The bare omitted tropical region and non-pickable land
outside retained H tiles are deliberate consequences of preserving geometry.

Storage totals above count explicitly inventoried retired files. Standard Vite
replacement of its regenerable build directory and installed dependency/toolchain
folders are outside that retired-run total. The existing Cesium bundle-size warning
remains; it does not prevent a successful production build.
