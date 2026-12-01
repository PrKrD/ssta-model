# S02 — Observation-prescribed ocean transport

> Viewer status after [S05](s05_boundary_consistency.md): S02 Cesium registrations
> are retired. Scientific states, analyses, display assets and original integrity
> records remain preserved and protected. Viewer instructions below describe the
> original publication; read-only scientific verification remains available.

Three approved five-year integrations are complete and scientifically archived.
Every substitution increases temperature variance but worsens agreement with
ERA5. Prescribed advection produces implausible local extremes: **42.05 K** in
S02-A and **52.14 K** in S02-C. These results do not support replacing the frozen
baseline. They motivate a read-only audit of prescribed source balance and
artificial-boundary contributions before further integration experiments.

## Definition and numerical treatment

The [tracked matrix](../configs/s02_historical_transport.toml) retains the complete
[baseline definition](baseline_sst.md): original January 1979 initialization;
60 integrations February 1979–January 1984; 61 states ending 1 February 1984;
0.5° grid, original active/support masks, fixed geographically varying late-winter
H; rho=1025 kg/m³, cp=3990 J/(kg K), gamma=16.072239642825945 W/(m² K),
kappa=1000 m²/s; historical turbulent forcing and Ekman-gradient heating; fixed
mean geostrophy plus mean Ekman transport, with velocity PC variability OFF.

| Configuration | Advection | Obduction | Damping and diffusion |
|---|---|---|---|
| Frozen Baseline SST | A(Theta_m) | O(Theta_m) | Prognostic |
| S02-A | A(Theta_o), prescribed | O(Theta_m), implicit | Prognostic |
| S02-B | A(Theta_m), MUSCL | O(Theta_o), prescribed | Prognostic |
| S02-C | A(Theta_o), prescribed | O(Theta_o), prescribed | Prognostic |

Here A is the existing gradient-form discrete MUSCL operator, including its
divergence correction. O(Theta)=-lambda Theta, with zero incoming subsurface
anomaly. The actual baseline coarse paired coefficient remains
`lambda=max(D,0)/(A_cell H)`, where D is outward volume divergence from the same
mean face transports. Mean velocity remains `v_geo + V_Ek/H`.

For each experiment, the governing equation is

```text
dTheta_m/dt = (F_turb + Q_Ek - gamma Theta_m)/(rho cp H)
             + D_diffusion(Theta_m) + selected_advection + selected_obduction.
```

The equations differ only in the two selected transport tracer arguments above.
Neither the evolving model state nor the advecting velocity is replaced.

The runner verifies the complete [S01 provenance](s01_transport_tendencies.md),
all S01 output/input hashes and its baseline seal. It uses S01's **full supported
computational domain**, not just its primary interior. S01's native active
wet-child volume mapping, source dates, float64 K/s units, computational indices,
coordinates and paired rates are checked. Each of the 60 historical tendencies
is independently re-evaluated from the saved historical tracer and original
MUSCL graph; the paired instantaneous identity is checked again. No EOFs,
regressions, circulation, H, baseline simulation or ERA5 products are regenerated.

The historical February 1979 tendency applies throughout the February 1979
forcing interval; the initialized January field is not used as February forcing.
Each corresponding monthly tendency is **constant during its real-calendar
month**. There is no daily interpolation or smoothing. Its boundary convention
is S01's original matched-control endpoint face average, for both historical
operators. S02-B's prognostic advection retains the original baseline control's
monthly linear inflow interpolation. No new matched-control simulation is run.

Prescribed tendencies enter the existing surface/diffusion backward-Euler step
as separate known effective sources `rho cp H * tendency`, in W/m². They are
transport sources, not air–sea fluxes. The step retains ≤3-day coupling, then
applies prognostic MUSCL–MC/SSP-RK2 advection only in S02-B, with unchanged
CFL≤0.25. Prognostic obduction remains an implicit nonnegative diagonal only
in S02-A. Thus each prescribed term **replaces** its prognostic counterpart.
Keeping the coupling cadence in A/C preserves the baseline policy even though
there is no explicit advective CFL step in those cases.

Missing tendencies inside valid support cause failure. Unsupported cells retain
surface/damping/diffusion physics and have no applicable transport source;
scientific process fields retain missing support rather than reporting zero.
Diffusion can communicate the experiments' changed temperatures beyond transport
support; the active model domain itself is unchanged.

### Paired budgets and numerical checks

A/B intentionally evaluate horizontal and vertical terms on different tracers.
They do not retain a single-tracer combined transport interpretation. The paired
**volume geometry** and each constituent calculation remain verified; their
actual coupled heat budgets are checked without imposing a false shared-tracer
identity. C's two prescribed terms retain the S01 historical-tracer instantaneous
identity, but the evolving model is still a different tracer. C is not thereby
a self-consistent prognostic transport system.

Every month records signed joule ledgers for atmospheric forcing, Ekman heating,
surface damping, diffusion, prognostic horizontal flux/correction, prognostic
obduction, prescribed advection/obduction, heat-content change and residual.
Prescribed source energies are independently checked against
`rho cp sum(cell_volume * tendency) * actual_elapsed_seconds`.

| Experiment | Maximum relative monthly heat residual | Maximum independent prescribed-source energy error |
|---|---:|---:|
| A | 5.13e-12 | 7.00e-17 |
| B | 7.58e-12 | 3.24e-16 |
| C | 9.03e-12 | 3.24e-16 |

The original monthly heat tolerance 1e-8 and solver/CFL tolerances are unchanged.
All active scientific states are finite. The two-month real-input preflight
preceded the full runs and compared one-day versus three-day coupling:

| Experiment | North RMS difference (K) | South RMS difference (K) |
|---|---:|---:|
| A | 0.004309 | 0.004996 |
| B | 0.004183 | 0.003075 |
| C | 0.004565 | 0.005411 |

These are February–March 1979 endpoint differences, with each policy starting
from the same original state and using the same prescribed monthly tendencies
and original boundary states. They assess short-term sensitivity, not five-year
numerical convergence. No full one-day five-year run was performed.

## Scientific results

All results exclude initialization, use equal month weights and common finite
spatial samples. Winter is DJF north and JJA south, 15 samples per hemisphere.
The primary full-domain table uses the baseline's original active wet-footprint
viewer comparison, reproducing its published numbers. Separate computational-grid
statistics use S01's reconstruction-safe interior, with its original volume-mapped
ERA5 proxy. These two geometries/reference aggregations must not be conflated.

### Global full-domain, baseline-compatible comparison

| Case | RMSE (K), all / winter | Bias (K), all / winter | Pooled variance (K²), all / winter | Weighted correlation, all / winter |
|---|---|---|---|---|
| Baseline | 0.6179 / 0.5416 | 0.1793 / 0.1621 | 0.06356 / 0.07426 | 0.3699 / 0.4098 |
| A | 0.9770 / 0.9268 | 0.2355 / 0.2196 | 0.51564 / 0.53282 | 0.0235 / 0.0498 |
| B | 0.7223 / 0.6535 | 0.2204 / 0.2039 | 0.10629 / 0.11941 | 0.0916 / 0.1357 |
| C | 1.2932 / 1.2653 | 0.2977 / 0.2852 | 1.04439 / 1.08991 | −0.1034 / −0.0939 |

ERA5 pooled variance is 0.404815 K² all-month and 0.318958 K² in winter.
All-month model mean anomalies are −0.01557, +0.04070, +0.02555 and +0.10288 K
for Baseline/A/B/C, against an ERA5 mean of −0.19483 K on the same samples.
The RMS local-temporal-standard-deviation amplitude ratios to ERA5 are
0.409, 1.076, 0.501 and 1.417 for Baseline/A/B/C (all months); winter ratios
are 0.520, 1.278, 0.619 and 1.689. Matching an amplitude does not imply matching
patterns or anomaly timing: A roughly recovers overall temporal amplitude but
its pooled correlation is near zero. B improves amplitude less, while C overshoots.

All-month experiment-minus-baseline RMS is 0.6731 K (A), 0.2070 K (B),
and 0.9970 K (C). The nonadditive response
`C - A - B + Baseline` has global RMS **0.4496 K**, increasing to **0.4637 K**
in winter. The substitutions cannot be interpreted as additive perturbations
of a common unchanged prognostic operator.

### Regional all-month RMSE, K

| Region | Baseline | A | B | C |
|---|---:|---:|---:|---:|
| North Atlantic | 0.7099 | 1.3297 | 0.9740 | 2.0974 |
| North Pacific | 0.7498 | 0.9702 | 0.7968 | 1.0909 |
| South Atlantic | 0.5782 | 1.0063 | 0.6812 | 1.2701 |
| Southern Indian Ocean | 0.5282 | 1.1348 | 0.6327 | 1.4733 |

Every requested basin worsens. North Atlantic pooled variance changes from
0.1095 K² in the baseline to 1.0208/0.2664/2.8662 K² in A/B/C; corresponding
Southern Indian variances are 0.0433 versus 0.9999/0.0886/1.7438 K².
Full regional/hemispheric all-month and winter statistics and monthly anomaly
series are retained in the CSVs rather than selecting only favourable periods.

### Interior, fronts and boundaries

Global interior all-month RMSE is 0.6152 K (baseline), 0.9617 K (A), 0.7592 K
(B) and 1.2731 K (C). Deterioration therefore persists beyond cells directly
influenced by artificial-boundary reconstruction. The interior mask cannot remove
boundary influence accumulated in the evolved model through prior advection
or diffusion.

The overall maxima in A and C occur in **May 1983 at 36.125°N, 73.375°W**,
on an artificial open-core boundary cell. A ranges from −16.53 to +42.05 K;
C from −20.72 to +52.14 K. These are implausible temperature anomalies, retained
without clipping or parameter tuning. B ranges from −3.802 to +4.458 K including
initialization. A passing heat ledger does not establish physical credibility.

Prescribed advection also makes gradients too strong. Northern/southern interior
all-month gradient RMS, K/100 km, is approximately 0.694/1.059 in A,
0.122/0.093 in B, and 0.827/1.235 in C, compared with S01 baseline values
0.077/0.048 and historical-proxy values 0.349/0.371. Stronger gradients are not
restoration of the observed pattern. In the fastest native-mean-speed quartile,
A RMSE is 1.709/1.662 K north/south and C RMSE is 2.473/2.233 K. These strata
are descriptive; speed/front quartiles use fixed S01 covariates, not fitted
physical thresholds or independent causal tests. Front strata use historical
advection RMS as the selected transport/front-strength proxy.

### Reinforcement and second moments

Actual historical obduction reinforces the evolving anomaly in **50.67% (B)**
and **50.48% (C)** of interior active-obduction area-months, versus S01's 36.63%
against the frozen baseline trajectory. Winter fractions are 50.32% and 50.39%.
A's prognostic obduction always opposes the anomaly and has zero reinforcing
fraction. Zero-anomaly samples count as non-reinforcing; lambda=0 regions are
excluded from the denominator.

Area-time mean saved-endpoint products `Theta_m * selected_tendency`, K²/day,
on the common supported interior:

| Case | Advection | Obduction | Combined |
|---|---:|---:|---:|
| A | +0.014327 | −0.002045 | +0.012282 |
| B | +0.00000094 | +0.00012764 | +0.00012858 |
| C | +0.016555 | +0.00062081 | +0.017176 |

These are contributions to the instantaneous **uncentred second moment**
`Theta_m²/2` at saved states. They are not centred statistical-variance tendencies,
actual time-integrated variance budgets or substitutes for the separate integrated
joule ledgers. The positive prescribed-source products emerge after the model
responds to the sources; they do not contradict S01's negative global combined
product evaluated against its different, frozen baseline trajectory.

`statistics.csv` distinguishes pooled area-time variance, area means of local
temporal variance/std, mean monthly spatial variance, and regional-mean series
variance. The temporal amplitude ratio is the square root of area-mean local
model temporal variance divided by its ERA5 counterpart. The correlation is the
existing baseline pooled weighted definition. Global winter mean-series variance
is unavailable because the two hemispheres' winters are not simultaneous.
Monthly lag correlations remain raw, short-record descriptive statistics.

## Cesium and outputs

Start the ordinary local application, then select one of:

- **📌 S02-A — Historical Advection**
- **📌 S02-B — Historical Obduction**
- **📌 S02-C — Historical Transport**

The Dataset selector offers Model anomaly, ERA5 anomaly, Difference from baseline,
Difference from ERA5, Advection tendency and Obduction tendency. Tendency labels
identify prescribed ERA5 sources versus model-evaluated snapshots. The former
are the actual monthly sources used; the latter use saved interval-end states
and the baseline endpoint boundary convention. January tendency frames are
entirely missing and explicitly labelled unavailable. ERA5 fields are labelled
as monthly surface means, with their month-start reference date; model fields
retain interval-end timestamps. Compatible experiment/layer switches retain
the selected month, including switching to the baseline.

The common anomaly scale reuses the original baseline's midpoint model-only
p2/p98 zero-centred extent, about **±0.5564 K**. No baseline asset is changed.
All Stage 2 temperature differences share about ±3.204 K; horizontal and vertical
tendencies share fixed respective scales of ±0.1080 and ±0.02042 K/day.
Difference/tendency limits use the union of per-experiment 99th-percentile
absolute display populations. Saturation affects colour only; full values remain
in picking, scientific files and diagnostics. The extreme A/C amplitudes exceed
these fixed limits substantially; never infer maxima from colour saturation.
Paint Drops retains its separate 0–1 K scale.

Model and ERA5 display fields use the unchanged area-weighted viewer overlap.
Transport fields are area-weighted on supported overlap, with incompletely
supported tiles missing. Coverage is stored separately. The ordinary v4
model/ERA5 buffers are reused; baseline differences share the immutable baseline
reference through the existing control mechanism. No new simulation controls,
general experiment manager or historical-source API request fields were added.

Protected packages:
`runs/pinned_experiments/s02_{a,b,c}/`, each with float64 model states and
saved-state process diagnostics, actual joule ledgers, resolved configuration,
preflight, execution provenance, 61 display frames, both tendency sequences and
a whole-package integrity seal. The pinned registry protects these packages
from normal clearing and retention. Scientific tendencies remain K/s; viewer
tendencies are K/day. Incoming reservoir anomaly remains zero.

Analysis products in `runs/scientific_analysis/s02_historical_transport/` include
`comparison.nc`, `spatial_statistics.nc`, statistics/regional/monthly/physical
strata/nonadditive-response CSVs, descriptive lag JSON, seven PNG/PDF figure
sets, provenance and preservation/verification evidence. All generated products
are Git ignored. Scientific source and original protected input files are unchanged.

The final review corrected an inherited two-year preview end-date **metadata**
label in the new S02 packages. Integration had always used the explicit 61-state
five-year calendar. Original execution metadata and prior seals are retained in
each package alongside `metadata_correction_audit.json`; every numeric NetCDF
array was hashed before and after the correction and is exactly unchanged.
Resolved configuration/display/NetCDF attributes now agree on January 1984 as
the last integrated month. No baseline or S01 product was modified.

Implementation uses the thin [integration runner](../experiments/run_s02_historical_transport.py)
and [analysis runner](../experiments/analyse_s02_historical_transport.py), with
[fixed S02 orchestration](../src/ssta_model/historical_transport.py),
[scientific comparisons](../src/ssta_model/analysis/historical_transport.py),
[figures](../src/ssta_model/analysis/historical_transport_figures.py) and
[display publication/verification](../src/ssta_model/data/historical_transport_display.py).
The existing [coupling kernel](../src/ssta_model/core/coupling.py) accepts optional
separately labelled prescribed sources; omitted-source behaviour is unchanged.
The pinned asset route and existing frontend loaders/controls add conditional
S02 layer support without changing ordinary preview request fields.

## Reproduction and validation

From a fresh output location with the exact preserved baseline and S01 inputs:

```sh
OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 .venv/bin/python experiments/run_s02_historical_transport.py --preflight-only
# Inspect the bounded preflight before the complete integrations.
OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 .venv/bin/python experiments/run_s02_historical_transport.py
OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 .venv/bin/python experiments/analyse_s02_historical_transport.py
```

Existing experiment packages and completed analysis products are refused rather
than overwritten. A saved preflight is reusable only with identical input,
configuration and integration-code fingerprints. Existing results need only
read-only verification:

```sh
.venv/bin/python experiments/analyse_s02_historical_transport.py --verify
.venv/bin/python -m pytest -q
.venv/bin/ruff check .
.venv/bin/ruff format --check .
cd frontend
npm test
npm run build
# npm run dev; API: .venv/bin/python -m uvicorn ssta_model.api:app
```

Focused tests cover replacement/double-count rejection, K/s to effective W/m²
conversion and signed source energy, analytical constant-source integration,
calendar alignment, missing/support handling, unchanged omitted-source behaviour,
distinct configurations, pinned clearing/restart/tamper checks, display masks,
units and monthly-mean/interval-end dates. Existing paired-transport tests remain
unchanged. All **300 Python tests**, **72 frontend tests** and the production build pass; existing
Starlette/httpx deprecation and large Cesium bundle advisories remain.

Actual local-browser checks loaded all 18 experiment/layer combinations at the
final state, checked shared limits, source labels, dates, unavailable initial
tendencies and month preservation. All three controller playbacks reached frame
61. The embedded browser reports a hidden tab, so that playback check used a
visible-tab/timer clock harness; it does not establish real foreground rendering
performance. Normal hidden-tab suspension remains unchanged. After a real local
API restart, all three pins and six-layer menus were checked again. Static,
Baseline SST and the 262-snapshot Paint Drops loaded with their original scales.
A read-only inventory verified **1,203 original protected files** unchanged,
with baseline/S01 integrity checked before and after work.

## Interpretation and next investigation

No S02 formulation should replace the baseline. More realistic aggregate
amplitude alone is insufficient: every case has larger RMSE and weaker pooled
correlation, and the historical-advection cases generate implausible boundary
extremes and excessive gradients. The next investigation should first audit
monthly prescribed source mean/low-frequency balance and artificial-boundary
source contributions using these saved fields, alongside the surface-to-fixed-layer
observation mismatch. No longer run, recalibration, new memory process or
spatially smoothed source experiment was performed here.

ERA5 is both an input and the comparison target, so these are retrospective
observation-prescribed tendency experiments without independent forecast skill.
ERA5 monthly-mean SST is not interval-end fixed-layer temperature. The simplified
mean circulation, coarse net exchange, incomplete support, prescribed boundaries,
zero subsurface-anomaly closure and five-year duration remain material limits.
The sources are model operators evaluated on a surface proxy, not directly
observed ocean heat transport. Numerical energy closure does not validate their
physical substitution.
