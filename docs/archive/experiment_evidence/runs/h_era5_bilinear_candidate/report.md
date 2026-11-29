# ERA5-targeted bilinear fixed-H candidate

**No historical SST or diffusion run was performed.** Runtime H, forcing, damping, diffusivity, polar-cap solver and Cesium are unchanged. Both the containing-cell baseline and previous MLD-mask bilinear products are preserved.

The candidate is recomputed from original de Boyer Montégut (2023) source monthly depths using mask==1, maximum positive finite monthly MLD, and the existing periodic mask-aware bilinear kernel. The target mask is the existing ERA5 lsm<0.5 classification, independently checked against stored ocean flags. No previous bilinear result is remasked. Invalid source corners are removed and positive weights renormalised. Wholly unsupported cells remain missing; no coastal filling or zeros are introduced.

For |latitude|>89.5° only, baseline H is retained exactly where baseline input_valid==1 and ERA5 ocean. This is a limited reuse of existing containing-cell values, not extrapolation. At these cells support_method=2 and bilinear weight/coverage remain zero. No diffusion polar-cap treatment changes.

## Coverage and domain

| Domain | ERA5 ocean | Candidate valid H | Newly valid / lost | Baseline active gaps | Polar retained | Unsupported ERA5 ocean |
|---|---:|---:|---:|---:|---:|---:|
| north | 235868 | 234020 | 43 / 0 | 0 | 2880 | 1848 |
| south | 275174 | 275137 | 3 / 0 | 0 | 0 | 37 |

All baseline active cells have positive finite candidate H: **True**. The unchanged baseline_input_valid is included for inspection; no runtime input_valid is recomputed or selected. Newly supported cells must remain inactive if the existing domain is to be preserved. Unsupported ocean coordinates and baseline-active status are listed explicitly in [unsupported_era5_cells.csv](unsupported_era5_cells.csv). If any row has baseline_input_valid=1, domain preservation is unresolved; no unsupported coastal filling is performed.

Coastal cells mean ERA5 ocean with at least one immediate native N/S/E/W land neighbour, with periodic longitude and no latitude wrap. Coverage details and area fractions of unavailable H appear in summary.json. Pure bilinear-support counts exclude the polar exception; final unavailable counts include it.

## Depth and gradient changes

Differences use common finite native cells. Means/RMS are weighted by existing spherical cell areas. Adjacent RMS jumps use common N/S and periodic E/W pairs. Physical gradients divide those temperature-independent depth jumps by meridional/parallel centre distances (m/km); co-located exact-pole zonal faces are excluded.

| Domain | Mean ΔH (m) | RMS ΔH (m) | Maximum absolute ΔH (m) | RMS adjacent jump old → new (m) | RMS gradient old → new (m/km) |
|---|---:|---:|---:|---:|---:|
| north | -0.14369 | 11.39769 | 365.50459 | 13.98843 → 6.82406 | 0.75464 → 0.36215 |
| south | 0.35305 | 8.84293 | 140.31106 | 10.91046 → 5.31513 | 0.47634 → 0.22954 |

## Coastal support and extrema

| Domain | Coastal ocean cells | Coastal H available | Coastal H missing | Partial-corner bilinear cells (whole domain) |
|---|---:|---:|---:|---:|
| north | 10642 | 9750 | 892 | 1218 |
| south | 3069 | 3034 | 35 | 783 |

Largest absolute difference in north: -365.50459 m at 56.0° N, 304.0° E (longitude convention 0–360°).

Largest absolute difference in south: 140.31106 m at -71.0° N, 342.75° E (longitude convention 0–360°).

## Inspection and use

Figures: [global original/candidate H](global_H_comparison.png), [North Atlantic detail](north_atlantic_H_detail.png), [candidate minus baseline](candidate_minus_baseline_H.png), [unavailable H in ERA5 ocean](unavailable_H_in_era5_ocean.png). Original/candidate depths share sequential limits; differences use a zero-centred scale. Tropical H is omitted to match the scientific model domain.

The candidate files are named north_surface_h_era5_bilinear.nc and south_surface_h_era5_bilinear.nc. H remains float64 in metres. Flags distinguish bilinear support, limited polar retention and missing H. baseline_input_valid is the exact preserved mask, not an activation request. Candidate data are not installed into the model by this preparation command. The current runtime validator expects input_valid to equal its automatically derived finite-H/forcing mask. Merely replacing H while retaining the old mask would therefore fail validation where additional H becomes finite; recomputing that mask would expand the domain. A later activation must explicitly support preserving the baseline mask (or explicitly mask candidate H outside it), without weakening other validation. No runtime code is changed here. Per-hemisphere automatic-mask gains/losses are recorded in summary.json.

Coverage compatibility does not establish scientific accuracy or unchanged dynamics. Bilinear H alters heat capacity and face conductances; it is not a conservative heat-capacity remap. Coastal renormalisation may use partial source support and does not resolve sub-grid barriers. The polar exception is explicit and exact. Any future rerun must deliberately preserve the baseline active mask and initial-condition policy rather than automatically admitting newly finite cells.

summary.json includes raw/target/baseline hashes, versions, generation time, code identity, output hashes, and post-generation verification of every existing processed scientific product. New NetCDF files passed exact decoded-value and coordinate round-trip validation. Generated products and diagnostics are Git-ignored.

## Independent actual-data checks and inspection

The North Atlantic detail and coverage map were inspected. Interpolation smooths interior 1° depth steps while retaining the ERA5 coastal footprint; remaining unsupported waters include inland lakes and small coastal features already outside the baseline active domain. The four native maps were generated without changing Cesium.

A separate scalar evaluation checked 170 native cells, including partial support, unsupported cells and locations absent from the earlier old-mask product. Maximum disagreement was zero metres. Direct recomputation supplies 71 northern and 2 southern supported nonpolar cells absent from the earlier old-mask product, confirming that remasking it would not reproduce this candidate. All 2880 retained polar values and both copied prepared active masks match the baseline exactly.

All 232211 northern and 274670 southern saved historical initialised active cells have finite candidate H (506881 total). This is a subset of the 509111 prepared baseline active cells, all of which are also covered. No active coastal gap requires filling. All four existing full historical output NetCDF hashes still match their execution summaries. See [independent validation](independent_validation.json).

Local checks passed: 51 Python tests; Ruff lint and formatting. No scientific model integration was invoked.

Final source commit pushed directly to main: [637263ef7045d6d07ab31ba84372aef1a0b84682](https://github.com/PrKrD/ssta-model/commit/637263ef7045d6d07ab31ba84372aef1a0b84682). Generation-time revision and implementation hashes remain in the products and summary.

GitHub [CI run 45917991453](https://github.com/PrKrD/ssta-model/actions/runs/45917991453) passed Python 3.11, Python 3.12 and frontend jobs after the push. Working tree and origin/main are synchronized.
