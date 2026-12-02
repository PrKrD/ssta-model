# V02 — Fixed-layer temperature baseline: stopped at developed-state gate

## Decision and blocker

**V02 is not accepted or published.** The mandatory developed-state check fails
one Gulf Stream risk-scope/date criterion. The original one-day main and matched
control trajectories are preserved through **13 continuous months**, February
1979–February 1980, ending **1 March 1980**. The remaining 47 months were not
integrated. No quarter-day restart, policy splice, extra numerical matrix,
Cesium entry, V03 or S06 was started.

The authoritative [acceptance gate](../runs/scientific_analysis/v02_fixed_layer_baseline/acceptance_gate.json)
records `accepted=false`, `published=false` and `remaining_years_started=false`.
The [developed gate](../runs/scientific_analysis/v02_fixed_layer_baseline/developed_gate.json)
and [failure diagnosis](../runs/scientific_analysis/v02_fixed_layer_baseline/failure_diagnosis.json)
retain every per-date criterion and the exact failed point.

| Required check | RMS K | Area-weighted p99 K | Maximum local K |
|---|---:|---:|---:|
| Original limit | 0.005 | 0.010 | 0.050 |
| Gulf Stream risk scope, 12 February 1980 00:00 | 0.00186547 | **0.01131908 — fail** | 0.01329937 |
| Worst South metric across all dates/scopes | 0.00013941 | 0.00071146 | 0.00219911 |

The North failure occurs at elapsed **11 days** in February 1980. The maximum is
at **36.625°N, 73.875°W**, original row 107,column 572. One-day Theta′ is
**−0.15961038 K**, quarter-day Theta′ **−0.17290975 K**, so one-minus-quarter
is **+0.01329937 K**. RMS and maximum criteria pass; **p99 exceeds its limit by
13.19%**. One of 551 North scope/date rows fails; all 435 South rows pass. Neither
pooling dates nor using the larger geographical Gulf Stream box to dilute the
original five-cell-radius risk mask is permitted.

The failed point is E3-supported, in the original safe reconstruction interior
and top-decile current scope, outside the immediate artificial-boundary
reconstruction neighbourhood. This does not establish absence of accumulated
boundary influence. Both solutions use identical one-day control endpoints and
the same physical-time interpolation, so control-policy differences are excluded
from this principal numerical comparison.

This is a **local coupled temporal-accuracy failure**. Physical residuals, volume
geometry, heat closure and cellwise process accounting pass. No material
unexplained persistent numerical ringing was identified. The experiment does not
uniquely attribute the discrepancy to splitting, reconstruction/advection,
implicit diffusion or relaxation. Quarter day is a finite reference, not exact
truth; the declared pairwise gate still fails. No threshold was relaxed.

## What was executed

The [tracked configuration](../configs/v02_fixed_layer_baseline.toml) fixes exact
zero initialization, February 1979–January 1984 as the planned period, CN/ABA,
one-day maximum coupling, CFL0.25, CG rtol1e-14, and the February 1980 quarter-day
checkpoint. Physical settings are inherited without change from the verified
V01-G CNES/E3 selection and original physical configuration; their resolved
values, selected-source fingerprints and geometry identities are recorded in
`definition.json`.

- Supplied CNES-CLS2022 geostrophic velocities, E3 complete-known-face support,
  original mean Ekman and variable Ekman OFF.
- Original fixed late-winter H, active temperature domain, coastline, polar and
  extratropical conventions, MUSCL–MC/donor fallback and conservative diffusion.
- Original historical PC turbulent forcing and anomalous Ekman mean-gradient
  heating, gamma16.072239642825945 W/(m² K), kappa1000 m²/s, rho1025 kg/m³,
  cp3990 J/(kg K), paired net-coarse exchange and zero subsurface anomaly.
- E3 coverage remains North86.098894%, South96.781170%, combined92.630156%; the
  active temperature domain is larger than applied transport support.

No circulation data were reconstructed or repaired. Original source and runtime
selection compatibility are verified, and H/area/mask/face/exchange identities
are rechecked each month. Existing physically represented zero coastline fluxes
remain distinct from unknown transport outside E3.

Main and no-advection/no-obduction controls begin exactly zero on original active
cells, NaN elsewhere. The active domain comes from the original data, not the
new temperature values. No ERA5 SST anomaly enters initialization. Zero means no
departure from the prescribed reference, not absolute ocean temperature zero.
The SST-derived background gradient and damping approximations remain intact.

Each control and main advances continuously with the same retained stepper;
there is no monthly/yearly reset. The main uses its fresh one-day control's
float64 monthly endpoints for the original full-month physical-time interpolation.
The first February's main **and control endpoints are bitwise identical** to
both hemispheres' existing verified V01-G3 one-day own-control products. This
read-only comparison establishes that the added observer does not alter states;
those earlier trajectories were not rerun.

After 12 months, the actual 1 February 1980 main state is the common warm start
for the principal one-day month and one quarter-day verification month. The
actual one-day control's January/February endpoints supply both reservoirs.
The principal February integration is reused, not repeated. February 1980 has
29 real days, hence **29 exact common completed daily endpoints**. No physical
solution is interpolated from split stages. Full-precision daily/coupling and
actual internal-stage evidence is retained for this checkpoint; ordinary months
retain endpoints, scalar/local monitors and budgets rather than full stage cubes.

There are 26 completed main hemisphere-months, 26 control hemisphere-months and
two bounded finer verification runs. This is 13 months per main/control
hemisphere, not a five-year baseline. The script stops at the failed gate and
provides no action that continues remaining years or bypasses it.

## Scientific variable and available partial diagnostics

Theta′ is **fixed-layer temperature anomaly**, the temperature anomaly averaged
over geographically varying fixed late-winter H. It is not strictly SST. All new
fields use that interpretation, with K for states and K/day for actual
interval-mean tendencies. No depth-averaged observational validation dataset has
been selected, no ERA5 skill statistics were generated, and amplitude alone does
not diagnose over/underestimation of real-ocean variability.

The 14 monthly states (initial plus13 endpoints) have exact physical timestamps.
The initial state has **no preceding tendency interval**, so initial tendencies
are unavailable rather than invented zeros. Additional daily checkpoint states
are not monthly means. Scientific values are float64 and are not clipped to
figure colour limits.

Monthly tendency fields come from actual integrated operator increments divided
by real elapsed month duration: atmospheric heating, anomalous Ekman heating,
surface damping, gradient-form horizontal advection, paired vertical exchange,
conservative diffusion and net temperature tendency. Numerical residual and any
native shared-cap representation projection are stored separately. The
advection field retains divergence correction; it is not replaced by a flux-only
formulation. Unsupported-active cells have no **applied** advection/exchange;
that is not a claim of physically zero circulation.

Implicit contributions use the actual reduced CN old/new average and shared
thermal geometry. A shared polar cap is one DOF; expanding its tendency uniformly
in temperature preserves original physical volumes. Any native representation
projection is explicitly retained within geometry/diffusion redistribution.
Cellwise closure tolerances are derived from the unchanged 1e-6 W/m² physical
residual limit and floating-point accumulation, not a relaxed physical guard.

Native cell areas and fixed H define heat and variability statistics; Cesium
geometry is never used. “Global” refers to the modelled active extratropical
North and South domains, not the entire ocean. Positive/negative/absolute content,
volume mean, square norm and area means have distinct meanings.

At the stopped endpoint, **1 March 1980**:

| Anomalous content | North J | South J | Combined J |
|---|---:|---:|---:|
| Signed | −1.31806e21 | +1.51605e21 | +1.97992e20 |
| Positive | +1.82285e21 | +5.54852e21 | +7.37137e21 |
| Negative | −3.14091e21 | −4.03247e21 | −7.17338e21 |
| Absolute | 4.96376e21 | 9.58100e21 | 1.45448e22 |

Small signed global content coexists with much larger warm and cold anomaly
content. Hemisphere volume means are **−0.0355103/+0.0187576 K**. For example,
Southern Indian area-mean Theta′ is +0.0125861 K while its volume-mean is
−0.00722162 K; different H weighting can change even the sign. These are
model diagnostics, not observational performance statements.

At the stopped endpoint the North Pacific has area-mean −0.0597963 K and spatial
RMS0.303255 K; the North Atlantic has −0.0264934 K and RMS0.169318 K. The
Southern Indian and South Atlantic means are +0.0125861/+0.0069290 K. Maps and
regional histories document coherent evolving warm/cold structures, but this
short stopped record cannot establish robust persistence or decadal modes.

Initialization is excluded from ordinary temporal statistics. Partial regional
series, area-weighted percentiles/spatial variance, local temporal standard
deviation, pooled space-time variance, separately area-weighted local temporal
variance, hemisphere-specific winter summaries and raw descriptive lag
correlations are saved. No e-folding is interpreted as a spin-up timescale.
Anomaly development and seasonal evolution continue through this record;
initial-condition adjustment cannot be separated from forced evolution without
a suitable sensitivity experiment. One year is not declared an equilibrated
spin-up period.

## Actual physical budgets

All accepted monthly and finer integrations pass original physical guards:

| Maximum across completed integrations | Measured | Original limit |
|---|---:|---:|
| Implicit physical residual W/m² | 2.768e−10 | 1e−6 |
| Implicit physical relative residual | 9.910e−15 | 1e−10 |
| Split-stage heat relative residual | 7.914e−14 | 1e−10 |
| Integrated heat relative residual | 4.384e−14 | 1e−8 |
| Advective heat relative residual | 3.556e−15 | 1e−10 |
| Actual absolute-face CFL | 0.241167 | 0.25 |

Maximum native cellwise temperature closure residual is **1.6261e−12 K**.
Original fixed-volume/shared-face identities remain unchanged. Independent
prescribed-source energies use the real calendar. The stopped result's
`states.nc accepted=1` denotes original physical/operator guard acceptance,
not passage of the authoritative V02 temporal-accuracy/publication gate.

Actual SSP-RK2 reconstructed traces provide accumulated cellwise face-flux,
divergence, up/down and external import/export quadratures. Regional sums retain
fluxes through geographical boundaries: internal fluxes are not assumed to cancel
inside arbitrary regions. Conservative diffusive increments retain regional net
boundary exchange. A geographic mask cutting a shared polar DOF does not resolve
independent cap-sector boundary fluxes; its allocated native representation is a
stated limitation.

Across the completed13 months, combined signed process contributions are:

- Atmospheric heating **+2.68599e21 J**; anomalous Ekman heating **−2.24095e21 J**.
- Surface damping **+1.08272e20 J** net: damping cold anomalies can add signed
  anomaly heat, even though it relaxes temperature toward zero.
- Global horizontal diffusion approximately **−663 J**, roundoff-scale net;
  substantial local redistribution remains in spatial fields and regional budgets.
- External advective flux **+1.38268e20 J** net, from signed import1.56163e21 J
  minus signed export1.42336e21 J. This is material relative to the small final
  signed heat content, while much larger positive/negative contents coexist.
- Divergence correction **−7.14080e20 J** and implicit obduction
  **+2.20491e20 J**. These must retain their paired meanings.

Equivalently, combined transport is net external import minus actual down-A
anomaly departure **4.94024e20 J**, plus the retained finite split mismatch
**4.34386e17 J**. It totals about **−3.55321e20 J**. The mismatch comes from
actual SSP-RK2 versus CN-stage temperatures and is not forced to zero or added
twice. Subducted anomaly content leaves this modelled layer and is not tracked
in a subsurface state. Signed quantities are not gross absolute transfer
magnitudes; negative anomalies can reverse signed removal/import terms.

Forcing initially generates spatial structure from zero; Ekman heating, advection,
diffusion and rapid exchange reorganize it. Stored actual tendency fields and
cumulative ledgers support those statements. The stopped month contains local
advection/vertical contributions of order0.1 K/day that largely compensate;
large individual tendencies do not imply equally large accumulated anomalies.
No causal importance is inferred solely from correlation, and definitive
process-isolation experiments were not undertaken.

Stage extrema over completed data span **−2.37109…+2.03072 K**; maximum neighbour
contrast is **0.271805 K**, gradient RMS **0.0868144 K/100km**, approximate sparse
mode projection **4.7931e−5 K** (South August1979). There is no identified material
persistent checkerboard/ringing or unexplained extreme growth in this record.
These diagnostics do not certify local time accuracy; the actual Gulf Stream
comparison is sufficient to reject this baseline policy.

## Runtime, outputs and preservation

All integrations use `OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1`. Measured operator
loops include sampling/actual-ledger instrumentation; output is timed separately.

| Completed workload, both hemispheres | Loop s | Implicit s | Advection s | Cell diagnostics s | A/B monitor s | Output s |
|---|---:|---:|---:|---:|---:|---:|
| 13 main months | 183.670 | 25.334 | 133.639 | 6.201 | 13.672 | 13.489 |
| 13 matched-control months | 39.276 | 26.332 | 0 | 4.373 | 4.817 | 9.348 |
| Bounded quarter-day check | 24.631 | 6.460 | 10.854 | 1.823 | 4.067 | 17.753 |

Solver diagnostic time is already included within implicit time (6.987/7.140/
2.125 s by row), not double counted. Principal main/control each have788
hemisphere coupling intervals; main has18124 actual CFL substeps. The finer check
has232 intervals and1392 substeps. Detailed checkpoint stage compression explains
its larger output time. Loading, source archival, post-loop verification and
subsequent analysis are outside loop timings. Cesium publication was not performed.

**No full five-year runtime was measured.** V01-G3's12.44-minute combined estimate
cannot be compared as a completed V02 benchmark: this run stopped early and adds
cellwise diagnostics, with different monitoring/workload and host conditions.
No additional long integration or performance optimization was performed.

Independent stopped scientific products are under
[`runs/scientific_analysis/v02_fixed_layer_baseline/`](../runs/scientific_analysis/v02_fixed_layer_baseline/):
exact zero geometry/initial states, monthwise float64 main/control states and
actual tendencies, full checkpoint evidence, source/configuration fingerprints,
regional/native heat ledgers, monitors, comparisons, failure diagnosis, runtime,
metadata and integrity manifests. Original execution-source copies are retained;
new postprocessing source has separate final fingerprints. Initial geometry
variable units and support meanings are explicitly provided in
`scientific_metadata.json` alongside the original unmodified NetCDF files.

All six requested figure families are provided as **clearly marked partial,
stopped-run diagnostics**, not five-year baseline results. They cover anomaly
generation, heat content, process budgets, actual tendencies, partial variability
and regional evolution, and the failed developed-state gate.

No pinned V02 package or catalogue registration was created. Thus there are no
V02 layer/picking/playback/restart browser acceptance claims. Browser publication
checks were conditional on scientific acceptance, which failed. Existing Static,
all four Paint Drops, Baseline SST and N03 remain unchanged; Static continues
using its original Maximenko provenance, not relabelled CNES/E3. Archived S02–S04
entries were not restored and ordinary preview behavior is unchanged.

Read-only preservation verifies **6,574 original files unchanged**, including
all prior baselines, Paint Drops, S01–S05, N01–N04, V01-E/F/G/G2/G3, raw/processed
Maximenko/CNES inputs, caches, original source/configurations and execution hashes.
No existing source file or scientific output was edited. New work consists of
a diagnostic observer/driver, configuration, tests and this stopped-run report;
original numerical kernels and defaults are unchanged.

Checks pass **410 full Python tests**, **50 focused tests**, Ruff lint/format
(251 Python files), **75 frontend tests**, TypeScript and the production build.
One existing Starlette/httpx deprecation and the existing frontend large-bundle
advisory remain non-failing. Read-only state continuity, cellwise closure,
reference compatibility and original scientific integrity checks pass.

```sh
OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 .venv/bin/python experiments/run_v02_fixed_layer_baseline.py verify
```

V02 is **not suitable as a verified reference for V03**. Mathematical heat/volume
accounting passes; developed-state temporal verification fails. Physical modelling
assumptions and observational validation are separate questions. The retained
limitations include surface geostrophic velocity throughout H, unresolved
bathymetry, coastal source/geometry consistency, geostrophic divergence residuals,
net-coarse exchange, external prescribed reservoirs, zero subsurface anomaly and
SST-derived damping/background-gradient proxies. This stopped model experiment
has not validated real depth-averaged ocean temperature variability. Resolving
the declared numerical blocker requires a separately specified next task; no
automatic quarter-day restart or extra convergence experiment was undertaken.
