# Fixed H rebuild and explicit ocean-mask comparison

Proposed products only. **No historical SST or diffusion rerun was performed.** Baseline H, ERA5 masks, forcing, damping, existing scientific outputs and viewer assets are unchanged.

Source: local `data/raw/mld_dr003_ref10m_v2023.nc`, de Boyer Montégut (2023), https://doi.org/10.17882/91774. Source-ocean rule: `mask == 1`. H is the maximum available positive finite monthly `mld_dr003` value; source-land values are excluded before reduction. Partial-month support is retained; no n_obs threshold is added.

Methods adapt the inspected `globetest/backend/app/mld.py`: exact spherical overlap of rectangular source/target footprints, periodic longitude, target ocean at ≥50% area (ties ocean); bilinear interpolation of source fixed H, removing invalid corners and renormalising remaining positive weights. No low-pass filter or nearest-valid search is applied. A numerical tie tolerance of 16 float64 eps protects mathematical half-area ties.

The current target includes polar centres absent from the old interpolation grid. Source centres stop at ±89.5°: proposed H is missing beyond them, without extrapolation. The ocean mask still covers clipped polar footprints. Latitude order and all 0.25° native centres are preserved.

## Mask statistics

Northern hemisphere includes the equator; southern hemisphere is latitude <0. Extratropical summaries use inclusive ±20° centre selection. Cell fractions divide by all selected cells; area fractions divide by the entire selected spherical domain. Union-ocean area fractions are provided separately in summary.json.

| Domain | ERA5 ocean | MLD ocean | ERA5 only | MLD only | Disagree | Cell fraction | Domain area fraction |
|---|---:|---:|---:|---:|---:|---:|---:|
| global | 686392 | 728549 | 2198 | 44355 | 46553 | 4.4838% | 4.2591% |
| north_hemisphere | 323080 | 352407 | 1958 | 31285 | 33243 | 6.3949% | 5.8581% |
| south_hemisphere | 363312 | 376142 | 240 | 13070 | 13310 | 2.5675% | 2.6531% |
| north_extratropics | 235868 | 260375 | 1919 | 26426 | 28345 | 7.0050% | 6.6951% |
| south_extratropics | 275174 | 284377 | 39 | 9242 | 9281 | 2.2936% | 2.1917% |
| high_latitudes_abs_ge_60 | 179659 | 199521 | 333 | 20195 | 20528 | 5.8907% | 7.4126% |

The mask maps should be inspected for coastal belts, marginal seas, inland waters and high-latitude geometry. These are different mask definitions/resolutions, not evidence that one product is universally preferable. Counts overrepresent high latitudes relative to area; the separate |latitude|≥60° row makes that distinction explicit.

## H comparison

Depth differences use common finite support only; separate coverage counts expose domain changes. Adjacent RMS jumps use exactly the same unweighted native N/S and periodic E/W pairs in both fields; they measure grid-scale roughness in metres, not a physical gradient per kilometre or area-conservation property.

| Domain | Current / proposed valid cells | Common cells | Mean ΔH (m), area weighted | RMS ΔH (m), area weighted | Adjacent RMS jump, old → new (m) |
|---|---:|---:|---:|---:|---:|
| north | 233977 / 257495 | 231052 | -0.1438 | 11.3987 | 14.0781 → 6.8678 |
| south | 275134 / 284377 | 275134 | 0.3531 | 8.8429 | 10.9105 → 5.3151 |

## Products and interpretation

Proposed hemispheric products `data/processed/north_surface_h_bilinear.nc` and `south_surface_h_bilinear.nc` contain float64 H (m), minimum contributing month count, valid-corner weight and remapped MLD mask. They deliberately omit runtime input_valid: selecting a future model domain requires an explicit decision about ERA5/MLD disagreement, forcing coverage, observed initialization and polar support. `data/processed/mld_mask_remapped.nc` contains both masks, overlap fraction, agreement/disagreement flags, four directional categories and cell areas. Baseline surface files remain the explicit reference.

Figures: [global H comparison](global_H_comparison.png), [North Atlantic H detail](north_atlantic_H_detail.png), [global masks](mask_comparison.png), [North Atlantic masks](north_atlantic_mask_detail.png). H panels use shared sequential limits; differences have their own zero-centred range. Tropical H is omitted to match the baseline's extratropical scope; masks cover the full sphere.

Bilinear interpolation redistributes source values without creating values outside valid corner ranges. It is not heat-capacity-conservative regridding and should not be treated as a validated improvement in physical accuracy. Mask changes alter geographical support independently of interpolation; coastal weights can rely on a single source-ocean corner. Do not automatically replace the ERA5 mask or feed these proposed files into a run. Resolve the domain and polar policy before a controlled historical rerun.

summary.json records raw/baseline/product hashes, generation time, numerical/software provenance, coverage and reproducible statistics. All original processed NetCDF and JSON products were rehashed after generation. The raw source was also unchanged. Generated products and figures are Git-ignored.

## Actual inspection and independent verification

The generated global and North Atlantic figures were inspected. MLD-only coastal belts are extensive, with differences around the Canadian Arctic, Greenland/Nordic seas and the Antarctic edge. ERA5-only features include inland waters such as the Great Lakes and Caspian Sea. 20,528 disagreement cells (44.1%) lie at absolute latitudes ≥60°. These differing support definitions should be resolved explicitly, rather than judging the masks by visual smoothness.

A second full preparation run into separate verification directories produced bitwise-equal decoded arrays, coordinates, mask statistics and H-comparison statistics. NetCDF byte hashes differ because generation timestamps and execution metadata differ. An independent comparison against the inspected old implementation found zero mask discrepancies within its supported latitude range, bitwise-equal H on the same mask, and equal coverage counts; see [old-method parity audit](old_method_parity.json).

All four existing full historical SST NetCDF outputs still match their execution summaries. No model integration was invoked. Local checks passed: 48 Python tests, Ruff lint and formatting.

Implementation committed and pushed directly to main: [8a23db7435817095811a5f26bb8136f8347aed7e](https://github.com/PrKrD/ssta-model/commit/8a23db7435817095811a5f26bb8136f8347aed7e). The generation-time code revision and implementation hashes are retained in each product and summary.

GitHub [CI run 45912612234](https://github.com/PrKrD/ssta-model/actions/runs/45912612234) passed both Python 3.11/3.12 jobs and the frontend job. Working tree and origin/main were synchronized after the push.
