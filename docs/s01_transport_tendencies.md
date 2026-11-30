# S01 — Historical versus model-field transport tendencies

S01 evaluates the frozen five-year baseline's instantaneous transport operator on
its saved temperature anomalies and on historical ERA5 SST anomalies. It does
not integrate either field or implement observation-prescribed transport (Stage 2).
The evidence supports a **controlled Stage 2 investigation**, but does not show
that replacing transport will restore variance or improve the simulation.

## Method and provenance

The starting checkout is `598754a`, immediately after the requested reference
`559be97`; the intervening change clarified documentation. The protected
[baseline definition](baseline_sst.md), [notation](notation.md),
[process provenance](model_data_and_process_provenance.md) and
[paired discrete identity](combined_preview.md) determine the calculation.

Inputs are read without preparation or regeneration:

- `runs/pinned_experiments/baseline_sst/model/{north,south}.nc`: original float64
  model states, matched-control boundary states, area, fixed H, support and paired
  exchange coefficients. The full pinned-package integrity verifier runs before
  and after analysis; its seal SHA-256 is
  `bc74c1242a23cd507898d45acf70c8645bdac68e06289917f0747ae3ee79af83`.
- The original preview cache identified by
  `59956ce365fc664677ce92f0d2fc4988a2ab6eddea3c22c61640dee1dc877c92`:
  mean east/south face volume transports and native-to-computational block map.
  Every cached product hash is verified; no cache preparation is called.
- `data/processed/{north,south}_era5_ssta.nc`: the baseline's original ERA5
  SST anomalies relative to the 1979–2025 calendar-month climatology.
  These files' SHA-256 values are respectively
  `26bdf7b702e9363ec5698bd783c433754aca9cdd0644011f40d0c0df89c297e8` and
  `2375af6e0c61f06071d9bcdbb0a2e0c5bfd017c5aaf9b23bd96a0146cac014c7`.
- `data/processed/mean_circulation_era5_1979_2025.nc`, SHA-256
  `75491b510183ea102b00a9e60b0a2473c32eaae6f344f34ef63f2bba90c21bfd`:
  original native grid, active wet mask, cell areas, H and mean velocities.
  All three scientific input hashes must match the baseline preparation manifest.

ERA5 is mapped to the actual 0.5° computational blocks using original active
native wet children and volume weights A H, matching baseline initialization.
Every active wet child must be finite; incomplete blocks remain missing.
Computational coordinates, mapping, volumes, H, areas, active/core masks and all
60 saved paired coefficient maps are checked against the baseline/cache. Viewer
comparison tiles and float32 display assets are never used for calculations.

All 60 integrated labels, February 1979–January 1984, are used, excluding the
initialized January 1979 state. Exact interval-end timestamps are checked.
Winter selects 15 DJF samples north and 15 JJA samples south. The model describes
interval-end fixed-layer anomalies; ERA5 describes monthly-mean **surface**
anomalies. Both the temporal and vertical mismatches remain unresolved.

For each snapshot, `MaskedMUSCL.rhs` evaluates the existing MC reconstruction and
divergence correction without taking a time step. Circulation is the baseline's
mean geostrophy plus mean Ekman transport divided by fixed H. Obduction uses the
actual saved paired coefficient, checked against the same face graph:

```text
D = sum(outward face volume fluxes)
Bup = max(D, 0); Bdown = max(-D, 0); lambda = Bup / (A H)
A = MUSCL gradient-form horizontal tendency
O = -lambda * temperature anomaly
C = A + O; differences = historical-field minus model-field tendencies
```

The incoming subsurface anomaly is zero. The prescribed horizontal boundary face
anomaly is the spatial average of the two original float64 matched-control cells
at the snapshot's interval end, identical for both temperature evaluations.
This is the endpoint of the baseline's monthly linear interpolation, with its
existing inflow/outflow rule; no historical-field boundary reservoir is substituted.

At every evaluation, independently reconstructed shared face traces verify the
cellwise identity in K m³/s:

```text
(A + O) * volume = -sum(F * face_temperature) - Bdown * cell_temperature
```

The global external tracer-flux ledger is also checked. The largest relative
residual is **7.32e-15**, below the 1e-12 diagnostic gate. These instantaneous
products are distinct from the baseline's actual split, time-integrated process
ledgers, which sample different states during integration.

## Support and statistics

The paired domain covers **164.804 million km²**, or **72.217%** of the active
extratropical model domain. The primary reconstruction-safe interior covers
**145.417 million km²**, or **63.722%** of the active domain: 19,315 cells north
and 44,876 south. It excludes cells touching nonzero artificial open faces and
recipients whose upwind reconstructed donor slopes depend on those cells.
This conservative stencil exclusion applies regardless of whether a particular
MC slope happens to vanish. It does not remove boundary influence accumulated
in saved model states. The excluded supported fringe covers 8.495% of active area.

All primary findings below use this interior. CSV tables also retain the complete
supported domain and the excluded fringe separately. All selected cell-month
pairs in this dataset have finite common support (100% coverage); unsupported
cells never count as zero transport. Future missing tracers or prescribed inflows
invalidate every affected reconstruction recipient.

Maps and full-precision fields include all-month and winter signed temporal
means, temporal RMS magnitudes, RMS differences, RMS ratios and temporal
correlations. Ratios require model RMS > 1e-14 K/s and at least two pairs;
correlations require at least three pairs and both temporal standard deviations
> 1e-14 K/s. These are numerical reporting floors, not physical thresholds.
Flags and sample counts are saved. Constant zero obduction in inactive exchange
regions therefore has missing ratios/correlations, rather than a spurious 1 or 0.

Regional definitions reuse `analysis/era5_comparison.py`: full supported model
domain, each hemisphere, North Atlantic, North Pacific, South Atlantic and
Southern Indian Ocean. Bounds and cyclic longitude conventions are unchanged.
Months have equal statistical weight; areas are the original wet computational
areas, not volumes. Winter pools each hemisphere's own winter samples; it is not
a synchronous global winter time series.

`regional_statistics.csv` distinguishes three estimators:

1. `pooled_*`: statistics across area-weighted cell-month pairs; RMS ratios are
   ratios of pooled RMS magnitudes, and correlation is a pooled correlation.
2. `area_mean_local_*`: area-weighted averages of local temporal statistics,
   including local RMS ratios and local temporal correlations. These generally
   differ from the pooled estimators.
3. `spatial_mean_series_*`: statistics of common-support regional area-mean time
   series. Global winter series statistics are intentionally missing because
   DJF north and JJA south are not simultaneous; pooled/local winter statistics
   are still available. Calendar-aligned all-month series are saved separately.

## Quantitative findings

Interior pooled area-time magnitudes, K/day; ratios are historical/model RMS:

| Process and sample | Model RMS | ERA5-field RMS | RMS difference | RMS ratio | Pooled correlation |
|---|---:|---:|---:|---:|---:|
| Advection, all months | 0.001772 | 0.028153 | 0.028201 | 15.891 | 0.005 |
| Obduction, all months | 0.001334 | 0.003736 | 0.003588 | 2.801 | 0.288 |
| Combined, all months | 0.001713 | 0.028490 | 0.028514 | 16.635 | 0.016 |
| Advection, winter | 0.001894 | 0.029386 | 0.029413 | 15.518 | 0.018 |
| Obduction, winter | 0.001588 | 0.003723 | 0.003633 | 2.344 | 0.271 |
| Combined, winter | 0.001803 | 0.029785 | 0.029802 | 16.516 | 0.021 |

The area mean of local all-month advection RMS ratios is **11.269**, versus the
pooled ratio 15.891; the area mean local temporal correlation is **0.0247**.
Thus the large discrepancy is not simply a scalar amplitude rescaling. The
historical-field advection produces substantially different spatial tendencies.
Signed global interior advection means are small: −3.44e-6 versus −6.12e-6 K/day.

| Region, interior | All-month combined RMS difference (K/day) | Winter combined RMS difference (K/day) | All-month combined RMS ratio |
|---|---:|---:|---:|
| North Atlantic | 0.030082 | 0.031827 | 12.306 |
| North Pacific | 0.014602 | 0.015823 | 10.464 |
| South Atlantic | 0.030729 | 0.032305 | 17.918 |
| Southern Indian Ocean | 0.042026 | 0.043559 | 20.586 |

Among the requested boxes, discrepancies are largest in the Southern Indian
Ocean and increase modestly in winter. Maps concentrate large differences in
strong current/temperature-front bands, including the North Atlantic and the
Southern Ocean. Northern advection ratios fall from 10.43 all-month to 8.13 in
winter; southern ratios rise from 18.84 to 24.39, largely because southern model
winter tendencies are weaker. These four basins do not partition the full domain.

Spatial correlations of local combined RMS difference with physical covariates
(all-month interior, area weighted) are:

| Covariate | North | South |
|---|---:|---:|
| Mean circulation speed | 0.872 | 0.858 |
| Historical anomaly gradient temporal RMS | 0.756 | 0.809 |
| Model anomaly gradient temporal RMS | 0.665 | 0.431 |
| Paired obduction coefficient | 0.506 | 0.428 |
| H | 0.008 | 0.184 |
| Artificial-boundary index distance | 0.046 | −0.024 |

The exploratory covariate gradient reuses the strict centred spherical-gradient
routine, with incomplete/land/polar stencils missing; it is **never used to
calculate advection**. Circulation covariates are native volume-weighted vector
means, followed by speed. Boundary distance is cyclic cardinal index distance,
not kilometres, a wet-path distance or an along-current travel time. Quantile
bins and correlations are descriptive, have additional gradient finite support,
and do not isolate causality or control spatial autocorrelation.

Historical versus model interior gradient RMS is about **0.349 versus 0.0767
K/100 km north**, and **0.371 versus 0.0480 K/100 km south**. Historical temperature
RMS is only about 2.40/2.85 times model RMS north/south. Stronger/smaller-scale
historical gradients and their alignment with currents therefore warrant
attention beyond the model's overall anomaly-amplitude deficit.

Artificial boundaries materially affect some estimates: all-support combined
RMS ratio is 18.79, versus 16.64 in the interior and 31.66 in the excluded fringe.
Historical-field signed mean combined tendency is 0.00419 K/day in that fringe,
versus 0.000185 K/day in the interior. Weak interior correlations with distance
do not establish independence from boundary treatment.

### Amplification versus damping

Within active-obduction interior regions, historical-field obduction would
reinforce the existing simulated anomaly (`Theta_m * O_o > 0`) in **36.63%** of
area-months; **37.73%** in winter. Regional all-month/winter fractions are North
Atlantic 43.38/39.00%, North Pacific 34.35/33.75%, South Atlantic 44.96/46.60%,
and Southern Indian Ocean 37.56/41.73%. The denominator includes all valid
active-obduction area-months, including zero-anomaly samples as non-reinforcing;
inactive obduction is excluded. This fraction is not the fraction of net variance
input attributable to exchange.

Area-time mean signed contributions to the tendency of `Theta_m²/2`, K²/day:

| All-month interior | Model-field operator | Historical-field operator applied against Theta_m |
|---|---:|---:|
| Advection | +2.01e-5 | +7.0e-7 |
| Obduction | −1.129e-4 | −1.072e-4 |
| Combined | −9.28e-5 | −1.066e-4 |

Historical-field combined transport remains variance opposing globally despite
its much larger RMS magnitude. The sign can differ regionally: South Atlantic
winter combined contribution changes from **−6.46e-5 to +5.94e-5 K²/day**.
These are instantaneous products with the saved model anomaly, not integrated
variance changes or the variance response of a future hybrid integration.

## Reproduction, products and verification

Use the existing environment and preserved scientific data from the repository
root (no baseline run/preflight command is needed):

```sh
OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 .venv/bin/python experiments/analyse_s01_transport_tendencies.py
.venv/bin/python -m pytest -q
.venv/bin/ruff check .
.venv/bin/ruff format --check .
.venv/bin/python experiments/run_baseline_sst.py --verify
```

Output defaults to `runs/scientific_analysis/s01_transport_tendencies/`. Existing
analysis directories are refused; choose a new directory beneath
`runs/scientific_analysis/` with `--output` for a repeat. Missing or changed
scientific inputs cause failure rather than preparation/regeneration.

Products (Git ignored):

- `{north,south}_diagnostics.nc`: float64 instantaneous A/O/C, differences,
  temperature/variance products, covariates and spatial statistics. Tendency
  units remain K/s and variance-tendency units K²/s. Supported cells are packed
  using `native_index` into the supplied computational-grid masks/coordinates;
  initialize omitted grid cells with NaN when expanding. Do not fill them with 0.
- `regional_statistics.csv`, `regional_monthly.csv`,
  `obduction_reinforcement.csv`, `physical_relationships.csv`: compact tables.
- Nine figure sets, each PNG and PDF: advection/obduction mean and RMS comparisons;
  all three processes' differences and temporal correlations; RMS ratios;
  regional monthly comparisons; reinforcing obduction and boundary mask;
  physical covariate relationships. Maps use one equirectangular projection and
  the primary interior mask, with a separate all-supported boundary-mask panel.
  Tendencies use K/day. Comparable maps share scales; 99th-percentile limits
  clip display extremes only. Ratios use a shared logarithmic 1/64–64 range.
- `provenance.json`: scientific source/cache/seal hashes, software versions,
  execution parent revision, analysis/operator code hashes and output hashes.

Implementation is in [transport_tendencies.py](../src/ssta_model/analysis/transport_tendencies.py)
and [transport_tendency_figures.py](../src/ssta_model/analysis/transport_tendency_figures.py),
with a thin [runner](../experiments/analyse_s01_transport_tendencies.py).
The sole solver-file change extracts its existing NumPy reconstructed face
traces into a reusable method; reconstruction arithmetic and solver behavior are
unchanged. [Focused tests](../tests/test_transport_tendencies.py) cover zero flow,
matching constant tracer, advective/obductive signs, warm/cold relaxation,
identical fields, instantaneous budget consistency, missing stencil/inflow support,
boundary exclusion, RMS/correlation flags and calendar alignment.

All **294 Python tests** pass, including the existing paired exchange and
advection tests. Repository-wide Ruff lint and formatting checks pass. The
existing non-failing Starlette/httpx deprecation warning remains. The pinned
baseline's complete integrity verification passes before and after analysis.
No frontend/API, governing equations, parameters, source fields, forcing,
regression/EOF fit or protected baseline product was changed.

## Decision and limits

Proceeding to Stage 2 is scientifically justified **as a controlled diagnostic
experiment**: historical-field transport differs greatly in magnitude and
pattern, persists in winter and away from direct boundary reconstruction, and
sometimes changes the sign of anomaly-variance production. This is not evidence
that observation-prescribed transport will increase global temperature variance:
the present global signed combined variance contribution is more negative.

ERA5 SST remains a surface proxy; the monthly-mean/end-state mismatch, historical
in-sample climatology/forcing, five-year duration, incomplete mean-current support,
provisional coarse net exchange, prescribed inflow, zero subsurface memory and
baseline spatial/timestep limitations remain. Neither ocean heat-transport
observations, independent forecast skill nor hybrid-model improvement are
established. Stage 2 has not been implemented.
