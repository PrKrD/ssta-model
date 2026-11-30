# Permanent five-year notes-aligned baseline SST

Completed 29 November 2026. **📌 Baseline SST** is the protected reproducible fixed-layer temperature-anomaly baseline. It is **notes-aligned**, not an exact implementation of Czaja’s native mean subduction field and not an observationally validated SST forecast.

## Fixed definition

The tracked [configuration](../configs/baseline_sst.toml) fixes the existing 0.5° grid, native-derived bilinear H, original active domain, density 1025 kg/m³, heat capacity 3990 J/(kg K), gamma 16.072239642825945 W/(m² K), kappa 1000 m²/s, ≤3-day coupling, and CFL≤0.25. Atmospheric turbulent forcing, Task 2A Ekman mean-gradient heating, anomaly advection, paired obduction and diffusion are ON. **Variable Ekman circulation is OFF** (`ekman_forcing="mean"`).

The actual advecting flow is fixed mean geostrophy plus mean Ekman transport. All monthly horizontal flux and paired vertical exchange maps are exactly constant. Historical original NH/SH PCs still drive both atmospheric forcing and anomalous Ekman heating for every applied month; neither heating contribution is frozen or removed when velocity PC variability is off. No EOFs, regressions, circulation or H products are refitted/regenerated.

The initial January 1979 ERA5 anomaly is timestamped **1 February 1979**. Sixty real-calendar integrations cover **February 1979–January 1984**, ending **1 February 1984** after 1,826 days. There are 61 states labelled January 1979–January 1984. A January 1984 model state is the end of that forcing interval, not an ERA5 February mean. Original mode order, hemisphere and full PC time sequence are checked; the initial 24 PC states and observation-display prefix match the two-year cache bitwise.

The [Task 2B](combined_preview.md) operators are unchanged. On the existing complete MUSCL core, `D=ΣF_outward`, `Su=−D/A`, `Bup=max(D,0)`, `Bdown=max(−D,0)`, and `lambda=Bup/(AH)`. Thus horizontal and vertical volume transports share exactly the same faces. Upward exchange relaxes toward **zero subsurface temperature anomaly**, not zero absolute temperature. Downward departures carry local anomaly and add no independent local gradient-form sink.

The closure takes positive/negative parts of **net coarse divergence**, unlike native-derived gross exchange. Source support, coarse cancellation, artificial open-core boundaries and prescribed source-matched inflow remain provisional. Mean circulation does not make this an exact native mean-subduction implementation. The Task 2A background remains the equal-twelve-month 1979–2025 ERA5 **surface-temperature proxy**, not observed depth-average.

## Products, integrity and reproduction

Protected package: `runs/pinned_experiments/baseline_sst/` (approximately 547 MB), registered independently in [pinned experiments](../configs/pinned_experiments.toml). It lives outside the disposable preview UUID/retention namespace. **Clear Experiments cannot select or delete it.** Existing paths cause the driver to refuse all simulation overwrites, even if an earlier attempt was incomplete. Integrity failures must be investigated, never silently regenerated.

- `model/{north,south}.nc`: float64 model states, matched control and boundary states, fixed H/area/domain, monthly paired volume/exchange maps and supported/boundary flags.
- `comparison.nc`: compressed float64 model/ERA5 comparison fields, observation coverage and display-area weights, tied to the unchanged viewer geometry.
- `diagnostics.json`: compact monthly global/hemispheric statistics, four regional series, raw lag correlations/persistence, retrospective winter/year-round metrics and every individual heat-budget ledger.
- `preparation/history.npz`: verified original 61-month PC sequences and comparison fields. `preparation/manifest.json` records original input hashes, calendar checks and missing-observation policy. `ekman_heating_manifest.json` preserves original external stress-regression provenance and source hashes.
- `configuration.toml`, `preflight.json`, `summary.json`, `provenance.json`, `preservation.json`: exact settings, bounded preflight, software/source identities, execution fingerprints, timings and proof that 1,371 original pinned/two-year evidence files were unchanged.
- `display/` and `display/control/`: all 61 v4 float32 monthly display frames, fixed depth and coverage. Float32 is a viewing format; it does not replace the full-precision scientific results.
- `simulation_integrity.json` retains the model/display execution record; root `integrity.json` seals every scientific/configuration/provenance product. Publication verifies earlier hashes before adding metadata and seals atomically, so damaged science cannot be concealed by recomputing hashes. Execution and publication code fingerprints are distinguished.

On a **new workspace without these products**, run from the repository root:

```sh
OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 python experiments/run_baseline_sst.py --preflight
OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 python experiments/run_baseline_sst.py --run
```

For an existing baseline, verification is read-only:

```sh
python experiments/run_baseline_sst.py --verify
```

No existing baseline or preflight is overwritten. The five-year path reuses the same coupled runner with an explicit independently verified history and float64 storage. The interactive API/UI still creates its unchanged two-year, 24-state previews; its dates/default settings and float32 result convention remain intact.

## Validation and first diagnostics

The two-month real-input preflight passed before the complete integration. The integration/export stage took **174.22 s**; the recorded workflow through diagnostics took **181.31 s** (preflight excluded). Every hemisphere has exactly 60 monthly budget records and 61 finite model states. Initial arrays, H and active masks match the original cache exactly. Every paired D, Su, up/down flux and lambda map is bitwise constant over the 60 mean-circulation months. No native ERA5 comparison observations were missing in this five-year sample; the general comparison policy nevertheless leaves partially supported tiles missing rather than extrapolating.

Maximum relative monthly heat residual: **2.651e-12** (existing tolerance 1e−8). Maximum relative horizontal/vertical open-volume residual: **6.583e-17**. Maximum relative advection-stage residual: **8.891e-16**. Density/cp convert all heat ledgers to joules; atmospheric forcing, effective Ekman heating, surface damping, diffusion, horizontal flux/correction, open-boundary tracer heat, obduction and heat-content change are stored separately. The input PC sequence changes both heat sources while circulation remains fixed.

Global final area-weighted anomaly: **0.015132 K**; final spatial variance: **0.040495 K²**. Full-record model range: **-3.802083 to 4.458066 K**, including initialization. Monthly means, variances and extrema are retained, not just these endpoints.

| Comparison | RMS error (K) | Bias (K) | Model variance (K²) | ERA5 variance (K²) | Weighted correlation |
|---|---:|---:|---:|---:|---:|
| All 60 integrated months | 0.617922 | 0.179265 | 0.063556 | 0.404815 | 0.369947 |
| Winter only | 0.541637 | 0.162131 | 0.074261 | 0.318958 | 0.409787 |

Comparisons exclude initialization and use common complete wet-footprint support and spherical area weights. Winter means DJF north and JJA south, 15 applied months per hemisphere. Model interval-end fixed-layer anomalies are compared to ERA5 monthly-mean surface anomalies, an explicit temporal and vertical mismatch. Regressions/backgrounds include this historical sample: these are **not independent forecast skill**. No parameter was tuned from these results.

Regional boxes reuse the established definitions in `analysis/era5_comparison.py`, with inclusive latitude centres and cyclic west-inclusive/east-exclusive longitudes:

| Region | Latitude; longitude | Initial mean (K) | Final mean (K) | Raw monthly-mean lag-1 correlation |
|---|---|---:|---:|---:|
| North Atlantic | 20 to 65°; -80 to 0° (wrap if west>east) | -0.303522 | 0.126769 | 0.958111 |
| North Pacific | 20 to 65°; 120 to -100° (wrap if west>east) | -0.202090 | 0.006526 | 0.823907 |
| South Atlantic | -60 to -20°; -70 to 20° (wrap if west>east) | -0.205881 | -0.027585 | 0.898934 |
| Southern Indian Ocean | -60 to -20°; 20 to 150° (wrap if west>east) | 0.068563 | 0.043473 | 0.936419 |

Raw integrated-month global mean lag-1 correlation is 0.941696; the descriptive AR(1) e-folding estimate is 16.65 months. These short, non-detrended, non-seasonally-adjusted mean series can contain drift/seasonality and forced persistence. The estimate is **not a demonstrated physical memory time**. Lag-1 through lag-12 correlations and conditional positive-AR(1) estimates are retained for every region and the global mean. Five years is insufficient for robust interdecadal inference.

## Viewer and preservation

Start `python -m uvicorn ssta_model.api:app --reload`, then `cd frontend && npm run dev`. Choose **📌 Baseline SST** alongside Static/Paint Drops, before numbered disposable experiments. It uses the unchanged globe, picking and normal SST zero-centred midpoint p2–p98 scale, with midpoint reference 1 August 1981. It never adopts the paint-drop 0–1 K scale. Playback spans all 61 states to 1 February 1984. The visible simulation-input panel continues configuring **new two-year previews**, not rewriting the pinned baseline; loaded metadata shows the baseline’s actual mean-circulation settings.

Backend tests verify clear/restart protection and individual frame hash-serving. Browser checks verify actual 61-state loading, playback, final frame and registration after restart. Existing Static/Paint Drops, their scientific assets, fixed scales and two-year evidence remain unchanged. All 281 Python tests, 66 frontend tests, Ruff lint/format and the production build pass. Existing non-failing Starlette deprecation and Cesium bundle-size advisories remain.

Outstanding limitations remain those of the Task 2B three-day split, incomplete advection support and prescribed artificial-boundary inflow; net coarse exchange versus native gross exchange; zero-anomaly subsurface closure without memory; fixed-H/surface-temperature mismatch and provisional gradient background; empirical forcing/feedback independence; and short in-sample comparison period. The baseline is a reproducible workflow reference, not a claim of exact notes implementation or optimal observational accuracy. No long 1979–2026 run, stochastic forcing, extra memory model or numerical optimization was introduced.

## Canonical notation

Using [Czaja-aligned notation](notation.md), the baseline advects with the mean
\(\mathbf v_{\mathrm{geo}}+\mathbf V_{\mathrm{Ek}}/H\), while historical PCs
continue driving both \(F'_{\mathrm{turb}}\) and
\(Q'_{\mathrm{Ek}}=-\rho_oc_o\mathbf V'_{\mathrm{Ek}}\cdot\nabla_h\overline\Theta\).
PC-variable advection is a separate optional extension. The baseline's paired
coarse exchange is an approximation of the notes' mass-budget principle, not
identity with their native subduction diagnostic. No new stochastic process is
generated; \(\Theta'_b=0\) remains a zero-anomaly assumption.
