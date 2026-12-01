# N03 — Refined five-year baseline SST

N03 is a completed continuous February 1979–January 1984 baseline using the
explicit N02 policy: **Crank–Nicolson, A–B–A Strang splitting, maximum three-day
coupling, CFL 0.25 and CG rtol 1e-14**. It uses its newly computed full five-year
float64 no-advection/no-obduction control for prescribed artificial inflow.
Recommend N03 as the scientific reference for S06 onwards, while retaining the
original frozen baseline and all default numerical policies.

**Numerical refinement does not materially remedy the SST variability deficit.**
The pooled all-month model variance changes by only 0.20%; the local temporal
amplitude ratio changes from 0.4087 to 0.4094. ERA5 agreement is slightly worse
globally. Improved numerical accuracy is distinct from observational skill.
No S06 experiment, extra five-year sensitivity run or physical recalibration ran.

## Definition, sources and execution

The [configuration](../configs/n03_refined_baseline.toml) fixes the approved
numerical policy and points to the unchanged physical
[baseline definition](../configs/baseline_sst.toml). The existing N02 array-only
coupler and sparse solver are reused without modifications. There is one
continuous control and one continuous main integration per hemisphere, rather
than warm starts at the N01 windows. Both start from the original January 1979
ERA5 initialization at 1 February 1979. Sixty actual Gregorian months total
1,826 days, with 61 float64 K states ending 1 February 1984, labelled January
1979–January 1984. Initialization is excluded from all performance statistics.

Physical inputs remain the original 0.5° grid, active/support/core masks and
volume geometry; geographically varying fixed late-winter H; fixed mean
geostrophic plus mean Ekman circulation; original historical atmospheric PCs;
original anomalous Ekman mean-gradient heating; gamma=16.072239642825945 W/(m² K),
kappa=1000 m²/s, rho=1025 kg/m³ and cp=3990 J/(kg K). Paired obduction uses the
same face-divergence lambda and zero incoming subsurface anomaly. Variable Ekman
circulation is off. No historical advection/blending, source regeneration,
forcing refit, boundary correction, clipping or smoothing occurs.

Both controls finish before either main trajectory. Controls retain both heat
sources, damping and diffusion, with no horizontal advection or obduction.
The main trajectories use their adjacent **new** float64 control states, with
the existing physical-time/RK-stage interpolation. The old backward-Euler
control remains read-only. Direct N03-control minus original-control RMS/max
are 0.001964/0.059020 K north and 0.001103/0.037187 K south. Thus N03 minus the
original baseline includes both changed main numerics and changed control;
these effects are not assigned a unique causal decomposition.

Measured single-thread month-loop runtimes, summed over both hemispheres:

| Phase | Integration with guards/monitors (s) | Complete phase including mode setup and output (s) |
|---|---:|---:|
| Matched control | 35.344 | 37.043 |
| Refined main model | 95.074 | 96.955 |

The loop timings include actual solver setup, budgets, scalar mode monitoring
and monthly roughness, but exclude initial context loading, sparse mode
construction and NetCDF export. These are measured five-year runtimes, not N02
extrapolations. `OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1` was enforced. Original
prepared caches and the existing compiled advection kernel were reused.

## Numerical verification and stiff modes

All **2,540** implicit solves (635 per hemisphere per phase) pass. Every phase
has 60 monthly ledgers and 61 states. Actual stages are checked as A(dt/2),
B(dt), A(dt/2), with boundary offsets t and t+dt/2; control contains only B(dt).
Each operator covers one physical month, and no interval crosses a forcing
month. The independent source energies agree with original PC contractions.
The actual reduced old/new average is used for CN damping/diffusion/obduction
work. Summed stage process ledgers match monthly ledgers. All active states are
finite; missing support, initialization, coordinates, H and area match exactly.

| Diagnostic | Observed maximum | Unchanged acceptance limit |
|---|---:|---:|
| Physical residual, W/m² | 3.818e-10 | 1e-6 |
| Physical norm-relative residual | 1.017e-14 | 1e-10 |
| Relative monthly heat residual | 3.468e-14 | 1e-8 |
| Relative split-stage heat residual | 6.309e-14 | 1e-10 |
| Absolute face CFL | 0.247721 | 0.25 |
| Independent prescribed-source relative discrepancy | 1.788e-16 | 1e-12 |

The CG maximum remains 500; no solve was retried with weaker settings.
Both source signs and units follow the original heat ledger: positive means
net heat gain. Global main-model accumulated energies, in 1e21 J:

| Process | Original | N03 |
|---|---:|---:|
| Atmospheric forcing | 7.623536 | 7.623536 |
| Ekman mean-gradient heating | -8.611968 | -8.611968 |
| Surface damping | 9.358847 | 9.359359 |
| Horizontal external advective flux | -1.994170 | -1.947302 |
| Gradient-form divergence correction | 4.418745 | 4.362912 |
| Obduction | -6.558299 | -6.577209 |
| Heat-content change | 4.236691 | 4.209328 |

Conservative global diffusion is roundoff (approximately -6,656/+6,250 J), not
a physical net source. Surface damping can give positive global signed work
when the integrated anomaly is negative. Process differences use actual
integrated work, not monthly endpoint approximations.

N02's deterministic 40-step sparse approximate stiff-mode diagnostic is reused
at every implicit stage; this is one mode, not a bound on all modes. The northern
main projection persistently alternates, with magnitude at most 2.606e-8 K,
decreasing to 1.907e-8 K at the final B stage. The southern B-stage projection
starts with a -4.789e-4 K excursion, decays rapidly and finishes at -1.048e-6 K.
The pre-integration southern projection was about 8.34e-4 K in N02. There is no
material anomaly-growth or grid-scale ringing pattern established here.
CN nevertheless remains A-stable rather than L-stable; N02's isolated stiff-mode
persistence and near-zero-work stage-guard limitation remain applicable.

Across all 60 months, maximum N03/original same-month ratios are:

| Diagnostic | North | South |
|---|---:|---:|
| Neighbour-contrast RMS | 1.009414 | 0.981572 |
| Maximum neighbour contrast | 1.037171 | 1.023513 |
| Strict spherical-gradient RMS | 1.014830 | 1.002027 |

The roughness stencil is the existing N02 four-neighbour contrast. Gradients
use the S01/S02 strict spherical stencil, excluding polar caps. Ratios are
descriptive, not invented universal acceptance thresholds. Integrated-month
saved extrema are -3.323512 to 4.170164 K for N03, compared with -3.280893 to
4.139696 K originally. B-stage extrema reach -3.328845 to 4.317193 K. Initialization
is identical and may exceed some integrated-state extrema. No growth correction
or temperature clipping was applied.

## ERA5 comparisons and variability

Reuse the original baseline/S02 wet-footprint geometry, physical area weights,
common finite original/refined/ERA5 support, region definitions and estimators.
"Global" means the established extratropical model domain, not the entire globe.
Each integrated month has equal weight times cell area. Winter is DJF north,
JJA south, 15 integrated months per hemisphere. Model interval-end fixed-layer
anomalies are compared with ERA5 monthly-mean surface anomalies.

| Sample | Baseline | ERA5 RMSE (K) | Bias (K) | Weighted correlation | Pooled model variance (K²) | ERA5 variance (K²) | Local temporal amplitude ratio |
|---|---|---:|---:|---:|---:|---:|---:|
| All months | Original | 0.617922 | 0.179265 | 0.369947 | 0.063556 | 0.404815 | 0.408668 |
| All months | N03 | 0.618031 | 0.179360 | 0.369658 | 0.063683 | 0.404815 | 0.409429 |
| Winter | Original | 0.541637 | 0.162131 | 0.409787 | 0.074261 | 0.318958 | 0.519590 |
| Winter | N03 | 0.541928 | 0.162209 | 0.409076 | 0.074728 | 0.318958 | 0.521531 |

Pooled variance is the area-time weighted variance about the pooled mean; it
contains persistent spatial structure as well as temporal changes. Local
population temporal variance is computed at each cell over common sampled
months (ddof=0), then area averaged. Its all-month area mean rises from
**0.048910 to 0.049093 K²**, versus ERA5 **0.292860 K²**. The reported amplitude
ratio is sqrt(area-mean local model variance / area-mean local ERA5 variance),
not the pooled-variance ratio or an unweighted average of cell ratios.
The separate area-mean local temporal std is 0.193399 → 0.193764 K, versus
ERA5 0.502615 K. Winter local variances are 0.054785 → 0.055195 K², versus
ERA5 0.202926 K². Maps retain local std rather than replacing it with pooled
spatial/temporal variance. Numerical refinement leaves a large variance deficit.

All-month regional comparisons (original → N03):

| Region | RMSE (K) | Bias (K) | Correlation | Local amplitude ratio |
|---|---|---|---|---|
| North | 0.737885 → 0.738210 | 0.355700 → 0.356023 | 0.336420 → 0.336007 | 0.436813 → 0.437716 |
| South | 0.528073 → 0.527994 | 0.067569 → 0.067519 | 0.390820 → 0.391132 | 0.376371 → 0.376960 |
| North Atlantic | 0.709922 → 0.710348 | 0.393341 → 0.393876 | 0.334940 → 0.334472 | 0.541066 → 0.541252 |
| North Pacific | 0.749780 → 0.750078 | 0.331165 → 0.331400 | 0.370156 → 0.369776 | 0.432844 → 0.434158 |
| South Atlantic | 0.578243 → 0.578112 | 0.041062 → 0.041361 | 0.163122 → 0.164202 | 0.328503 → 0.329228 |
| Southern Indian | 0.528202 → 0.528070 | 0.131057 → 0.130887 | 0.338024 → 0.338503 | 0.405326 → 0.405997 |

Hemisphere-specific winter results:

| Hemisphere | Baseline | RMSE (K) | Bias (K) | Correlation | Local amplitude ratio |
|---|---|---:|---:|---:|---:|
| North, DJF | Original | 0.613030 | 0.264463 | 0.469745 | 0.585735 |
| North, DJF | N03 | 0.613631 | 0.264730 | 0.468806 | 0.588476 |
| South, JJA | Original | 0.491105 | 0.097348 | 0.327115 | 0.439808 |
| South, JJA | N03 | 0.491154 | 0.097306 | 0.326921 | 0.440677 |

The CSV contains every regional winter result, pooled/local variance, mean
absolute and signed statistics. Regional series retain original/N03/ERA5 and
lags 1–12 with the existing conditional AR(1) e-folding estimate. Raw lag-1
correlations, original/N03/ERA5, are 0.95836/0.95725/0.77526 North Atlantic,
0.82518/0.82479/0.72520 North Pacific, 0.89760/0.89606/0.65028 South Atlantic,
and 0.93625/0.93541/0.70217 Southern Indian. These are descriptive, short-record,
non-detrended, non-seasonally-adjusted statistics; not established physical
memory times or independent forecast skill.

## Direct trajectory changes

On the common full-precision wet-footprint comparison geometry over all 60
months, N03 minus original has RMS **0.003097 K**, mean absolute **0.001696 K**,
signed mean **+0.00009476 K**, area-weighted p99 absolute **0.011463 K** and
maximum **0.169895 K**. Winter RMS/p99/max are 0.003531/0.013042/0.169895 K.

Computational-cell extremes must not be hidden by display aggregation. The
largest native absolute difference is **0.191943 K**, positive N03 minus original,
at **41.625°N, 48.375°W**, forcing-month **February 1979**, saved at
**1 March 1979**. Northern full-active pooled RMS/p99 are 0.004096/0.016034 K.
All native hemisphere/mask summaries retain maximum coordinates and dates;
monthly rows retain RMS, mean absolute, signed mean, p95, p99 and maximum for
full-active, supported, reconstruction-safe interior, boundary-influenced,
strongest-current and regional masks. Strong-current definitions and geometry
are reused from N01/S02. Difference maxima are not N03 absolute error estimates:
the original baseline is not a converged truth. N02 supplies the bounded
convergence evidence; no second long N03 timestep run was authorized or executed.

## Outputs, viewer and reproduction

Protected scientific/display package:
`runs/pinned_experiments/n03_refined_baseline/`.
Analysis: `runs/scientific_analysis/n03_refined_baseline/`.

The package contains `model/{control,model}_{north,south}.nc` float64 states,
exact configuration, pre-run execution fingerprints, per-solve diagnostics,
actual split-stage and monthly heat ledgers, per-B-stage mode/extreme records,
monthly texture, measured runtime, science integrity, publication provenance
and the final pinned integrity seal. `display/precision/` stores 61 float64
triplets N03/ERA5/original; v4 float32 compatibility frames and fixed depth are
retained separately. Subtraction uses the unrounded triplets for picking.
Every buffer is compared directly to `comparison.nc` in read-only verification.

Analysis contains full-precision comparison/std/RMS maps, all metrics and
native/monthly differences, regional series/persistence, gradients, extrema,
area-weighted p1/p2/p50/p98/p99 anomaly percentiles and integrated process work.
The appended `comparison_descriptives.csv` reports monthly extrema/percentiles
and strict spherical-gradient RMS for **original, N03 and ERA5** on identical
common wet-footprint/stencil support, separately from native model diagnostics.
Existing tile centres are rasterized without interpolation or new observations.
On that common comparison geometry, integrated-month extrema are
-3.202165/3.993067 K original, -3.245172/4.024053 K N03 and
-8.645330/5.406517 K ERA5. Area-time spherical-gradient RMS is
0.063512/0.063287/0.362286 K per 100 km, respectively. These aggregated
comparison gradients/extrema differ from the native model diagnostics above;
neither geometry is silently substituted for the other.
Six figure families are supplied as PNG/PDF: metrics; spatial trajectory RMS;
shared-scale all-month/winter temporal std; regional series; difference
evolution; stiffness/texture/extremes with the actual gradient companion 06b.
Grey indicates missing/omitted support. Map colour saturation never alters data.

Start the existing API and frontend, then choose **📌 N03 — Refined Baseline SST**.
Select Model anomaly, ERA5 anomaly, Difference from baseline (N03 minus original)
or Difference from ERA5, all in K. All 61 states are available. Anomaly limits
remain shared ±0.5564 K and difference limits ±3.204 K, inherited exactly from
the original S02 shared fixed populations. Compatible experiment/layer switches
retain the month. Static, four-case Paint Drops and original Baseline remain.
S02–S04 stay archived; N01/N02 acquire no visualizations. Ordinary two-year
interactive previews and their defaults remain available.

Only on a new workspace with the exact existing verified inputs and no N03
outputs, the one-run sequence is:

```sh
OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 .venv/bin/python experiments/run_n03_refined_baseline.py prepare
OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 .venv/bin/python experiments/run_n03_refined_baseline.py run
OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 .venv/bin/python experiments/analyse_n03_refined_baseline.py
OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 .venv/bin/python experiments/publish_n03_refined_baseline.py
# Register the approved N03 entry after successful publication.
```

For this completed package use only the read-only command:

```sh
OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 .venv/bin/python experiments/run_n03_refined_baseline.py verify
```

Existing directories cause a refusal, including partial/failed runs. Missing
inputs are blockers; the N03 path does not prepare replacement sources.
The offline scientific core remains independent of frontend/API publication.

## Preservation, evidence and checks

All **3,911** inventoried original baseline, Paint Drops, S01–S05, N01/N02,
input/cache and execution/provenance files remain byte-identical. N02's exact
old catalogue bytes are saved before the sole authorized N03 registration;
read-only validation compares parsed catalogues and rejects every other change.
Archived registrations remain intact. Earlier verifiers that require the old
catalogue hash will report this intentional extension; their execution evidence
is not rewritten. Current numerical-core fingerprints exactly match execution.
Execution, analysis and publication identities are separately retained.
Generated science and display data remain Git ignored and outside disposable
preview retention/clearing namespaces.

One analysis attempt stopped on an empty opposite-hemisphere regional mask
before writing scientific products. That missing-mask handling was corrected;
only analysis was repeated, with the failed log retained. Publication then caught
an append-only analysis-log discrepancy: its manifest hashed the empty redirected
stdout log before the final summary was printed. All other scientific hashes
verified unchanged. The original manifest/log are retained, a separate discrepancy
record identifies both hashes and cause, and `analysis_final_integrity.json`
seals the closed log and unchanged products. No original execution evidence or
scientific result was overwritten to reconcile hashes. Final review appended the
missing three-field descriptive table without rerunning analysis or integrations.
`completion_provenance.json` seals that supplement, final source/documentation
identities and all earlier seals; the first-seal documentation snapshot is retained. Fresh reproduction
excludes active logs from the analysis manifest.

Checks pass **359 Python tests**, **75 frontend tests**, Ruff lint/format and
the TypeScript/production build. Numerical, control-boundary orchestration,
precise four-layer subtraction, malformed metadata, protected clearing and
restart routes are tested. Existing Starlette deprecation and Cesium bundle-size
advisories are non-failing.

Actual application checks load all four N03 layers at initialization and final
state, confirm units/scales and month-61 preservation across compatible
experiments/layers, confirm the empty clear plan, and load Static and all four
Paint Drops. The integrated browser reports hidden visibility, correctly
suspending its normal playback clock. A temporary foreground/clock emulation
in the browser test advances the actual application from frame 60 to 61; source
files are unchanged, and reload removes the visibility shim. Normal visibility/
playback behaviour is separately covered by frontend tests. API restart loads
the protected N03 assets without integrating again.

Remaining limitations are CN's non-L-stable stiff behaviour, finite N02 reference
uncertainty and no independent full-five-year convergence run; the fixed-H versus
surface/interval-end versus monthly-mean observation mismatch; retrospective
in-sample forcing/background construction; incomplete current support and
artificial matched-control inflow; provisional net coarse paired exchange and
zero subsurface memory; and a short five-year record. N03 is a better numerically
supported reference for controlled physical sensitivity experiments, not an
observationally validated or physically recalibrated SST forecast. The original
baseline, default solver policies and closed S01–S05 investigations remain.
