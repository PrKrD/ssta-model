# PC-reconstructed time-varying Ekman: implementation and controlled preview

## Result and use

Fixed mean circulation remains the default. The fast preview now offers
**Ekman forcing → Mean + PC-reconstructed monthly stress** under horizontal
advection only. Static remains the initial experiment, the user's fresh control
is preserved, and no old history was restored. Control and obduction hide this
setting; API requests without `ekman_forcing` retain `"mean"`. `"pc"` requires
advection and combined advection/obduction remains rejected.

Both requested January 1979–December 1980 cases completed through the normal API:

- **B: Preview 003 · Mean advection**, `4b8458ecae7c41e78b09fd3900b62581`.
- **C: Preview 004 · Variable Ekman**, `5d94ac83d9794749bf555be2c2e8634f`.

Select either in the existing viewer. They contain 24 states, January observed
initialization followed by 23 integrated months, with December ending on
1981-01-01. Playback, picking, H, process coverage and ERA5/control comparisons
use the unchanged globe geometry and common colour populations. No Atlantic
paint-drop, stochastic forcing, subsurface state or time-dependent obduction
was implemented.

Normal launch remains:

```sh
python -m uvicorn ssta_model.api:app --reload
# separate terminal:
cd frontend
npm run dev
```

On a new local setup with the original checkout available, run
`python experiments/prepare_pc_ekman.py` once to import/validate inputs and
prepare face bases. Normal previews thereafter use local imported/processed
inputs, without a runtime dependency on the old checkout. Methodology and the
complete two-branch lineage are in the **extended existing**
[master provenance document](model_data_and_process_provenance.md), §3.5 and §7.4.

## Exact recovered inputs and storage

All expected annual joint inputs were found under the upstream
`backend/diagnostics/mslp_surface_regression/`, at revision
`f3fb7ef74073ab21adeb0b186fdd4b01cc774795`. There is no seasonal fit dimension in
these selected coefficient arrays; separate seasonal and individual products
were left alone. The two global hemispheric predictor systems are alternatives,
used only in their respective model hemispheres, never added.

| Imported filename | Bytes | SHA-256 |
|---|---:|---|
| `north_eastward.nc` | 156,500,303 | `9a88a0e494fbef6b2e351ca53decee60cdcb97a86d2175601a7b5a6c1a17446d` |
| `north_northward.nc` | 157,296,194 | `cae527ba040b0852f8029286e0c0da0f76d62eec5f03f35f150e5fd45cec75b5` |
| `south_eastward.nc` | 156,369,357 | `a5edb54c7afe56a39d3fa46530a29744d413c0faaa6aece429ec99963c610c35` |
| `south_northward.nc` | 157,104,589 | `2cad19389ab34c1c2e8fa94a76462381a39b85ab6e898b04b774211343ea4b41` |
| `north_pc_diagnostics.nc` | 73,136 | `046eec506edb9a16e8528d7427275b28bce9f192beafdc3859e9e951bad5ae62` |
| `south_pc_diagnostics.nc` | 73,136 | `4c87967c04b1209230f61fc5d7ef1b34270d92991a90ecac873b69f0567b7b8d` |

The four NetCDFs retain their full original variables/attributes, including
intercepts, original monthly climatologies and saved fit diagnostics. The two
small PC diagnostics also retain exact bytes. Total copied scientific inputs:
**627,416,715 bytes** (627.4 MB). Free disk space was about 54 GB before copying.
No prior imported copies were found; source/destination hashes were verified,
and the old checkout remains unchanged. Sources live under ignored
`data/raw/atmosphere/mslp_wind_stress_regression/`.

The compact mode-dependent face inputs add **39,192,871 bytes**, including their
manifest, under `data/processed/pc_ekman/`. They do not duplicate full global
coefficients or construct a monthly stress cube. Their identity is
`3afa0aac02ac7e7805826c79f06529a88048858d176b335e4fd85de05cc3a24e`.
[Source hashes](../configs/pc_ekman_sources.json) and
[prepared hashes/support](../configs/pc_ekman_working_inputs.json) are tracked;
all NetCDF/NPZ inputs and generated SST products remain Git-ignored and outside
source-destructive retention. The original 3.77 GB ERA5 stress source was read
in place, not copied.

## Regression meaning and independent ERA5 validation

Imported PCs exactly equal current processed values, modes 1–12 and time
coordinates. Original signs/sample-SD scaling are preserved. Slopes reconstruct
calendar-month-deseasonalized stress anomalies, not absolute stress. Runtime
adds the **direct 1979–2025 annual mean** once, omits the measured negligible
intercept, and does not add twelve monthly background stresses or recenter the
original PCs. Heat-flux forcing is unchanged and uses the same historical PCs.

Original ERA5 `avg_iews`/`avg_inss` (GRIB 235041/235042) are forecast monthly
mean-rate stresses in N m⁻². Independent validation used all **574 months,
1979-01–2026-10**, and the exact imported original monthly climatology, in
storage-aligned 121×240 spatial tiles. It never constructed a global historical
stress cube. Saved joint-fit RMSE is reproduced within **5.56e-17 N m⁻²** and
R² within **4.11e-15**. These are **in-sample reconstruction diagnostics**, not
independent forecast skill.

| Predictor hemisphere / component | RMSE, N/m² | Explained variance | SD amplitude ratio | Mean pattern r | Mean local temporal r |
|---|---:|---:|---:|---:|---:|
| north eastward | 0.027888 | 0.6163 | 0.7850 | 0.6914 | 0.6766 |
| north northward | 0.025839 | 0.4707 | 0.6860 | 0.6071 | 0.5583 |
| south eastward | 0.028838 | 0.6167 | 0.7853 | 0.7512 | 0.7123 |
| south northward | 0.021981 | 0.5302 | 0.7281 | 0.6897 | 0.6139 |

RMSE is pooled wet-area/time weighted; explained variance uses area-weighted
local temporal residual/target variances. Amplitude is the reconstructed/observed
temporal standard-deviation ratio. Pattern correlation is the mean monthly
weighted spatial Pearson correlation; temporal correlation is the weighted mean
of finite local time correlations. Constant-target cells are excluded from
undefined correlations. Residual variance remains substantial.

| Hemisphere / component | Observed local variance, (N/m²)² | Residual local variance, (N/m²)² |
|---|---:|---:|
| north eastward | 0.0020269 | 0.0007777 |
| north northward | 0.0012613 | 0.0006677 |
| south eastward | 0.0021697 | 0.0008316 |
| south northward | 0.0010284 | 0.0004832 |

| Hemisphere / component | DJF R² | MAM R² | JJA R² | SON R² |
|---|---:|---:|---:|---:|
| north eastward | 0.6919 | 0.6013 | 0.2349 | 0.5568 |
| north northward | 0.5462 | 0.4582 | 0.1867 | 0.4284 |
| south eastward | 0.5474 | 0.6014 | 0.6409 | 0.6398 |
| south northward | 0.4289 | 0.5192 | 0.5573 | 0.5646 |

Season rows report prediction R²=1−MSE/within-season local target variance,
including any seasonal mean bias. They are distinct from the centered residual
explained-variance statistic. Original-PC annual fits are not silently replaced
with seasonal fits. Representative regional-mean temporal correlations and
regional RMSE are retained in the ignored `stress_validation.json`; rectangular
Atlantic/Indian/Pacific sectors are descriptive, not exact basin masks.
[Eastward](../runs/time_varying_ekman_validation/eastward_stress_skill.png) and
[northward](../runs/time_varying_ekman_validation/northward_stress_skill.png)
R² maps show heterogeneous spatial skill.

The maximum used-target intercept is **1.14e-16 N m⁻²**. Full-fit reconstructed
means have RMS 2.61e-18–5.07e-18 N m⁻². Over the shorter 564-month 1979–2025
background period their RMS is **0.000149–0.000406 N m⁻²**, because PC means over
that subset differ from the full-fit mean. This small offset is retained and
reported rather than tuned away. An annual mean plus anomalies also omits the
observed seasonal mean stress cycle. Reconstructing anomalies accurately does
not validate the resulting total monthly stress or long-term circulation.

## Ekman transport, support and timestep checks

The existing transport/pumping kernel, variable f and 10–85° cutoff are reused.
Zero PCs recover the saved mean transport, upward pumping and diagnostic total
S_u **bitwise** on model latitudes. Direct transport from mean-plus-anomaly
stress equals mean-plus-anomaly transport to at most **1.82e-15 m²/s** in the
sampled physical checks; pumping discrepancies are below **4.83e-20 m/s**.
Near-zero cancellation is checked against 64 machine epsilons times the input
field amplitude, not an ill-conditioned relative error at zero. Existing solver
and conservation tolerances were not changed.

Native volume-flux anomalies are formed before coarsening and summed on the
same boundary faces as the existing preview. Zero face anomalies recover mean
faces exactly. Imported regressions miss **zero** existing mean-vector cells;
finite faces and core stay identical across all 23 integrated months. Advection
covers **60.320% north**, **79.778% south**, **72.217% of combined active area**.
The full SST domain is unchanged, including unsupported circulation cells.

For February 1979, native Ekman anomaly speed RMS is **0.00751 m/s north** and
**0.00206 m/s south**, against mean Ekman RMS 0.00981 and 0.01018 m/s on common
support. August anomaly RMS is 0.00244/0.00480 m/s. Geostrophy is fixed. Monthly
face-transport amplitudes and native pumping/S_u diagnostics are recorded in
`physics_validation.json`. S_u(t) is never converted to a new SST damping rate:
a pumping divergence diagnostic alone does not close the full coarse tracer/mass
budget or reconcile the existing advective divergence correction and inflow.

A short February seven-versus-one-day check used **matching controls at each
policy**, constant monthly PCs/heat forcing and the unchanged MUSCL/RK2 solver.
For the *C−B response*, refinement changes SST by **0.002063 K RMS / 0.068278 K
maximum north** and **0.000435 K RMS / 0.010594 K maximum south**. This is a
material local numerical qualification, not evidence of exact time convergence.
The two-year controlled comparison deliberately retains seven-day coupling in
both cases. No two-year refined run was performed.

## Controlled SST comparison

Gamma=16.072239642825945 W m⁻² K⁻¹, kappa=1000 m²/s, selected fixed H, domain,
initialization, heat forcing, geostrophy, limiter, RK2 and CFL are identical.
Only reconstructed Ekman variability differs. C reuses B's source/kernel/parameter/
software-compatible **float64** monthly control states, verified exactly for all
24 frames. The user's older float32-only control was preserved but not treated
as exact float64 inflow; one required matched control was computed in B.
Prescribed control inflow remains an external tracer approximation.

| Difference | North RMS / maximum, K | South RMS / maximum, K | Combined RMS / maximum, K |
|---|---:|---:|---:|
| Variable C − mean B | 0.007618 / 0.390173 | 0.007420 / 0.109071 | 0.007498 / 0.390173 |
| Mean B − control A | 0.098037 / 2.351086 | 0.156690 / 2.395503 | 0.136916 / 2.395503 |
| Variable C − control A | 0.097655 / 2.359335 | 0.157091 / 2.378704 | 0.137091 / 2.378704 |

All comparisons below exclude January initialization and use equal weighting
of 23 monthly endpoints, with wet-area weighting inside the unchanged active
extratropical domain. “Combined” does not include tropical or inactive ocean.
SST model interval ends are compared with same-labelled ERA5 monthly means,
preserving the established temporal mismatch.

| Case versus ERA5 | North RMSE, K | South RMSE, K | Combined RMSE, K | Combined mean monthly pattern r |
|---|---:|---:|---:|---:|
| A | 0.676688 | 0.454910 | 0.551784 | 0.44826 |
| B | 0.680057 | 0.476817 | 0.564553 | 0.40346 |
| C | 0.679386 | 0.476923 | 0.564294 | 0.40287 |

Mean **monthly spatial** variance (K²), rather than pooled space-time variance:

| Case | North | South | Combined |
|---|---:|---:|---:|
| A | 0.076196 | 0.084287 | 0.084930 |
| B | 0.080068 | 0.074783 | 0.080269 |
| C | 0.080160 | 0.074537 | 0.080133 |
| ERA5 | 0.414644 | 0.246299 | 0.340613 |

C−B RMS by broad longitude sector is 0.00651/0.00385 K in the Atlantic sector,
0.00180/0.00601 K in the Indian sector, and 0.00869/0.00947 K in the Pacific
sector (north/south). On actual advection cores it is 0.00979/0.00827 K.
[December C−B](../runs/time_varying_ekman_validation/december_variable_minus_mean.png)
and the [monthly RMS evolution](../runs/time_varying_ekman_validation/monthly_variable_minus_mean_rms.png)
show a small broad response with larger local effects.

The combined ERA5 RMSE changes by only **−0.000259 K** from B to C; mean monthly
pattern correlation changes from 0.40346 to 0.40287. Neither is evidence of an
improved physical model or low-frequency predictive skill. The two-year period
lies inside the regression training record. C−B does not isolate an independent
atmospheric mode: heat and wind stress share PCs. It is not a fully coupled
wind-driven ocean response; geostrophy, H and prescribed PCs remain fixed.

## Cost, numerical budgets and application checks

| Case | Scientific worker time | API completion time | Peak worker RAM | Generated result bytes |
|---|---:|---:|---:|---:|
| B | 54.94 s | 56.17 s | 570.5 MB | 119,765,626 |
| C | 42.75 s | 43.99 s | 747.5 MB | 119,766,591 |

Single measurements, not repeated performance benchmarks. C benefits from
compatible-control reuse; these timings do not establish a general physical
speed advantage. Full stress validation took 56.46 s; short physics/refinement
validation took 20.45 s. The large-observation pass was not rerun to benchmark
its RAM; the peak figures above are measured SST worker RSS.

Maximum coupled monthly relative budget residuals are **1.50e-12 B** and
**1.51e-12 C**; advection budgets are below **9.34e-16**. Observed maximum inward
CFL is **0.12510**, within the unchanged 0.25 constraint. Monthly grid objects
recompute subcycling from actual transport. Uniform-tracer tests pass even for
divergent varying flow, retaining the original correction/flux accounting.

Browser checks verified Static default, fixed-mean default forcing, selector
hidden for control/obduction, variable-Ekman metadata, all 24 months and December
1980, playback and return to Static. Only the fresh control and these new
validated B/C previews appear. Diagnostics are not registered experiments.
The fixed mean circulation SHA remains
`75491b510183ea102b00a9e60b0a2473c32eaae6f344f34ef63f2bba90c21bfd`.
Imported and prepared inputs, selected H, Static and original source files are
unchanged. No atmospheric regression/EOF, circulation background or H was refit.

Reproducible commands and ignored evidence:

```sh
python experiments/prepare_pc_ekman.py
python experiments/validate_pc_ekman_stress.py  # original observations read in place
python experiments/validate_pc_ekman_physics.py # short-window tests only
```

Validation commands refuse existing evidence rather than silently repeating
expensive passes. To recompute saved SST comparisons without integration, use
`python experiments/compare_pc_ekman_previews.py --mean-run B_UUID --variable-run C_UUID`.
Two-year previews are requested through the normal API/UI;
request/completion records and `sst_comparison.json` are under ignored
`runs/time_varying_ekman_validation/`. No generated scientific arrays are tracked.

## Checks and remaining qualifications

**226 Python tests and 44 frontend tests pass; Ruff checks/format checks and the
production build pass.** Tests cover source identity/import immutability,
hemisphere/mode/scaling/units rejection, mean-plus-anomaly algebra, spherical
pumping and cutoffs, native/coarse sums, fixed-mean recovery, monthly CFL and
constant-tracer budgets, full-precision control reuse, cache identities, API
compatibility, process rejection and frontend monthly loading. Existing numerical
tolerances were not weakened. The inherited Starlette/httpx deprecation and
Cesium bundle-size warnings do not prevent passing checks/builds.

The complete 24-state float32 control also matches the user's previously
completed control exactly in both hemispheres. This does not authorize reusing
its rounded states as exact float64 boundary input. Further quantitative
coupling/timestep assessment, seasonal-background validation, unresolved stress
variance and discrete mass/exchange consistency remain open. Combined physics
and the Atlantic paint-drop test remain out of scope.
