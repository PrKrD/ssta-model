# Interactive 0.5° SST preview

> History reset (2026-11-29): this report preserves the original experiment and
> measurements. Old default-viewer, retained-output and protection statements
> describe that earlier milestone. Generated runs are now retired; important
> evidence is [archived](archive/experiment_evidence/README.md). See the
> [Static viewer and reproduction prerequisites](experiment_reset_and_static_viewer.md).

This report records the original control/advection milestone. The current preview
also offers an independent [obduction-only experiment](obduction_only_implementation.md),
with combined advection/obduction explicitly rejected. The original cases,
measurements and native research model are retained.

## Working workflow and measured result

The existing Cesium application can now submit a **0.5° interactive preview**
with adjustable surface damping γ, horizontal diffusivity κ and an advection
switch. The current viewer defaults to Static and offers only the fast half-degree
simulation interface. Native damping remains a research/API capability, with no
viewer mode or native-resolution control. There is no new frontend framework or job platform.

One complete default January 1979–December 1980 preview was run through the
browser, including its matched control. **API execution took 50.23 seconds;
browser request to first monthly frame received took 53.72 seconds.** The
24-state sequence loaded automatically and playback, December, response,
coverage and picking were checked in Cesium. This achieves the approximately
60-second goal **with the prepared static cache and compiled kernel** on this
Mac. It is not a measured cold-machine or NumPy-fallback performance promise.

Validated run: `55fe4fae816a4600b1231ef030bc617a`. Its scientific/display
products remain in the existing ignored interactive hierarchy and have been
explicitly marked protected as validation evidence. The identical-result cache
test copied verified products without integration; its API request completed
in 3.33 seconds. No second two-year numerical integration, native experiment,
full-history run, atmospheric regression or circulation preparation was run.

Final provenance-only additions record component roles and explicit environment
versions. They do not change the numerical operators. Their source-key change
deliberately invalidates automatic reuse of the earlier development run, which
remains selectable as protected evidence. The 3.33-second cache measurement was
made before that final key hardening; the same integrity/copy path is retained.

## Launch and use

From the repository root, with the existing prepared local datasets installed:

```sh
.venv/bin/python -m uvicorn ssta_model.api:app --host 127.0.0.1 --port 8000
```

In another terminal:

```sh
cd frontend
npm ci
npm run dev
```

Open the Vite URL, normally http://127.0.0.1:5173/. **Static** opens with its
fixed-field Dataset menu and no timeline. **Fast 0.5° SST simulation** has no
mode selector. Set γ (0–40 W m⁻² K⁻¹), κ (0–5000 m²/s) and Ocean process:
no ocean circulation, horizontal advection, or obduction. Defaults retain
γ=16.072239642825945, κ=1000 and horizontal advection. Advection offers fixed
mean Ekman stress or mean plus PC-reconstructed monthly stress (default).
Other processes hide Ekman forcing. Dates and coupling policy remain fixed.

**Advection + obduction — not yet available** is visible and selectable, but Run
is disabled: horizontal and vertical transport budgets must be made consistent
before that experiment can run. The UI submits no combined request; the API
continues independently rejecting both flags. Selecting a supported process
restores Run. No combined physics or placeholder result is implemented.

Press **Run Simulation** for a supported process; parameter controls disable
until completion/failure. A successful completion becomes selected automatically
with **Model SSTA only**, kelvin, and a zero-centred diverging scale. Preview
Dataset selection is hidden. Existing 24-month results remain selectable under
Experiment; switching previews resets to their model field. Playback, dates,
percentile controls, geographic picking and metadata remain available. Returning
to Static restores its fixed-field menu and hides playback. Source-derived Static
diagnostics retain their scientific provenance and unchanged numerical assets.
The redundant native MUSCL support choice is hidden, while actual preview support
remains visible. Stored ERA5 comparisons, matched controls, budgets and provenance
are preserved; completed result formats and cache identities are unchanged.

Validation of this UI cleanup used the existing control, fixed-mean advection and
variable-Ekman previews plus synthetic request fixtures. No new scientific run or
preprocessing was performed. Historical measurements below describe the original
milestone and its then-available comparison layers.

Run one Uvicorn worker. The existing one-active-job policy covers both modes.
Development reloads can interrupt the API lifecycle; avoid editing/reloading it
during a calculation. Closing a page cancels its loading, not the server job.
The result can subsequently be selected from the completed-experiment list.

## Physics and numerical convention

The surface/diffusion/advection subproblem retains turbulent forcing, damping
and the conservative fixed-H diffusion operator. Separately enabled Ekman heating
adds \(Q'_{\mathrm{Ek}}/(\rho_oc_oH)\); paired exchange is described in
[combined preview](combined_preview.md). Using [canonical notation](notation.md):

\[
\partial_t\Theta' = (F'_{\mathrm{turb}}-\gamma\Theta')/(\rho_oc_oH)
 + H^{-1}\nabla_h\cdot(\kappa H\nabla_h\Theta')
 - \mathbf v\cdot\nabla_h\Theta',\qquad
\mathbf v=\mathbf v_{\mathrm{geo}}+\mathbf V_{\mathrm{Ek}}/H.
\]

ρₒ=1025 kg/m³ and cₒ=3990 J/(kg K). Historical standardized PCs and raw
year-round regression maps are reused, without fitting or changing forcing.
H remains geographically varying, temporally fixed maximum-month de Boyer
Montégut MLD, using the selected ERA5-targeted bilinear product. This historical subproblem has no exchange; the current combined preview can
enable paired obduction. H never evolves and no subsurface memory is introduced.

[core/preview.py](../src/ssta_model/core/preview.py) adapts arrays to the
existing [coupling](../src/ssta_model/core/coupling.py),
[implicit diffusion](../src/ssta_model/core/diffusion.py) and
[MUSCL–MC/RK2](../src/ssta_model/physics/masked_advection.py) implementations.
No research-model operator was changed. The original surface-then-advection
Lie split is retained. Each month is divided into equal intervals with
`ceil(month_seconds / (7*86400))` pieces. Gregorian month lengths, including
February 1980, are used. Monthly PC forcing is constant within the month.
MUSCL uses its existing CFL=0.25 subcycling, RK2 stage envelopes and budgets.
Short advection substeps alone do not remove coupling error; this is not a
Strang split or a proof of temporal convergence.

January 1979 is observed initialization, represented at 1 February. There are
23 integrations, February 1979 through December 1980; December's endpoint is
1 January 1981. Only monthly states are saved. No intermediate coupling states,
daily temperatures or RK stages are written.

## Coarse inputs, support and polar treatment

[preview_cache.py](../src/ssta_model/data/preview_cache.py) uses the established
[conservative preprocessing](../src/ssta_model/data/preview.py):

* Active wet area `A_c = Σ A_i`; volume `V_c = Σ A_i H_i`; `H_c = V_c/A_c`.
* Initialization uses volume weights, conserving initial mixed-layer heat content.
* Regression coefficients use active-area weights, conserving imposed integrated
  surface heat input for every original PC combination.
* Coarse face transports sum supported native **H×velocity×face length**, not
  mean H times mean velocity. Any unsupported source face stays missing.
* Diffusion sums native face conductance numerators, using coarse normal centre
  distances and spherical latitude metrics, retaining the selected κ. Its
  symmetric conservative graph uses the existing solver.

Exact polar rows remain separate, with the original active north cap reduced to
one diffusion degree of freedom. No polar advection or tropical extension is
invented. Coordinates retain descending latitude and cyclic longitude. Active
and ocean fractions record partial blocks. Original native inputs/masks remain
unchanged; the preview contains every parent active contribution in its volume.

Advection requires supported coarse faces, supported active children and an
exterior support ring. Applied coverage is therefore stricter: **60.32% north,
79.78% south** of preview active area, versus **66.13% and 83.62%** natively.
Remaining active cells still receive surface/diffusion. Coarsening can merge
disconnected ocean fragments, cancel unresolved counterflows and smooth fronts.
It is an approximate preview, not a resolution-equivalent research simulation.

## Parameter-consistent boundary and control

For every requested γ and κ, a no-advection control first runs on the **same
coarse grid, initialization, forcing and seven-day policy**. The advection run
then uses that control's consecutive monthly states to prescribe boundary-face
anomalies, averaging adjacent cells and interpolating linearly at the actual
RK2 stage times. Both calculations use the same selected physical parameters.
The control's float64 endpoints remain in memory until integration completes;
its float32 monthly sequence is saved for visualization.

This is a prescribed, parameter-consistent **monthly-control inflow** policy,
not a simultaneously evolving exterior tracer boundary. It does not supply
missing currents, create walls at artificial boundaries or make the truncated
circulation globally closed. Diffusion still spans the whole active coarse
domain. The original baseline-conditioned boundary remains untouched in the
native pilot adapter. New previews explicitly identify the changed policy.
With advection disabled, the model sequence is an exact copy of its matched
control, and applied coverage is zero. No second model integration is needed.

## Static and result caching

The ignored static cache under [interactive_sst_preview/](archive/experiment_evidence/runs/interactive_sst_preview)
contains coordinates, masks/fractions, volume-consistent H, wet area, regression
maps, PCs, initialization, supported transports, unit-κ diffusion connectivity,
display overlap matrices and matching ERA5 display states. Static preparation
does not depend on selected γ or κ. New diffusion steppers scale the cached
conductances by κ and build matrices/preconditioners for the actual γ and dt.
Compatible durations reuse factors within a run; parameter changes cannot
reuse another run's factorization.

Source/code SHA-256 hashes and the unchanged viewer geometry identify the
cache. Source size/mtime stamps provide the fast unchanged-source check;
changed stamps trigger full hashing/re-preparation. Cached product hashes are
checked on reuse. This assumes ordinary local filesystem updates, not deliberate
same-size tampering with restored timestamps. Corrupt/incomplete static caches
are rejected explicitly rather than silently repaired or served. Preserve the
reported cache directory for inspection and use a fresh cache hierarchy to
recover. Source inputs are never edited.

The result identity includes resolution, period, γ, κ, process switches,
coupling/order/CFL, boundary policy, H/mask/forcing/circulation and static-grid
identity, numerical/export source hashes, Python/NumPy/SciPy versions, engine,
compiler identity and output schema. Timing telemetry is excluded. Exact
completed matches are checked against per-file SHA-256, calendar and frame-size
records before reuse. A cache hit copies verified products into a new unique
run directory, preserving self-contained retention and avoiding fragile links.
Source/version changes deliberately invalidate older cache entries, including
development outputs. Protected older exports remain selectable.

## API and storage boundary

The existing endpoints are reused. Legacy gamma-only requests retain native
damping behaviour. A preview request is:

```json
{"mode":"preview","gamma_w_m2_k":16.072239642825945,"kappa_m2_s":1000,"advection":true}
```

`POST /api/run` queues it; `GET /api/status/{run_id}` returns status and selected
parameters; `GET /api/results/{run_id}` returns the completed manifest URL.
The existing background executor invokes a single-threaded child process for
scientific I/O and computation, keeping status responsive. Both modes share
concurrency protection. Invalid/nonfinite/string/boolean numerical parameters,
unsupported fields and wrong modes fail clearly. Failures retain request/log/
state evidence and discard only that disposable job's incomplete products.

Results live under unique UUID directories in the existing
[interactive_damping/](../runs/interactive_damping/) hierarchy. Monthly NetCDF
contains model, matched control, H, wet area, masks/fractions, calendar labels,
resolved parameters and identity; compact summaries retain numerical budgets.
Display products include model/ERA5 and control/ERA5 sequences, depth and
coverage. Integrity validation completes before the API publishes success.
Queued, failed or partial runs do not appear in the experiment list.

The existing five-completion retention is applied only to disposable interactive
outputs, protecting active responses. Explicitly promoted `protected` evidence
is excluded from pruning. Baseline, native research, partner data, circulation,
H, source observations and other experiment folders are outside this policy.
The validated default run was promoted; the cache-hit duplicate remains
disposable. Static input caches are not automatically deleted.

## Geographic export and display checks

Coarse centres are offset from the established display tiles. For each active
native footprint, the exporter calculates its intersection with each target
tile using **sin(latitude) area fractions and cyclic longitude overlap**.
Weights include only original active-ocean contributions. This assumes uniform
wetness within each classified native footprint; subcell coastlines are not
resolved. A sparse overlap matrix distributes each coarse block's constant
temperature onto those intersections. The unchanged viewer grid and coastline
geometry are never shifted or rebuilt.

ERA5 is aggregated on the same overlap/active support for all 24 matching months.
Missing model support is not filled with zero. Sparse arithmetic uses zero only
outside columns having physical support, never as a replacement for a missing
active scientific value. Active nonfinite SST fails export. Uniform-field and
area/scalar-conservation tests include both hemispheres, coast masks and the
dateline. Model and control use exactly the same weights and dates.

The fixed display geometry omits some footprint intersections at its outer
tropical/coastal edges. Displayed wet area is 87.994 versus 88.679 million km²
north and 138.996 versus 139.528 million km² south. These are **display-only
intersection losses**, not a changed simulation domain or lost model volume.
Conservation holds on represented intersections; it would be misleading to
claim every native footprint is fully represented by this fixed geometry.

The H viewing layer retains the existing native-H reference asset, explicitly
labelled as such; simulation coarse H is saved in NetCDF. Model/ERA5 and their
difference use the existing fixed populations. Advection response uses the
separate zero-centred diverging scale; coverage uses 0–1 sequential limits and
pauses playback. No color choices alter physical values. Tooltips identify
overlap aggregation rather than claiming the old native-cell count describes
preview weights.

Browser checks loaded the preview, played through months, selected December
1980 response, coverage and model SST, and picked a cell at **35.25°N, 15.25°E**
with January value **−0.74064 K**. The globe remained centred in its existing
canvas. Screenshots are retained in the ignored diagnostic directory.

## Bounded numerical validation

Before the full run, independent February and August 1979 clips were compared
with saved native seven-day B/A states. Each starts from the corresponding
previous native state aggregated onto the coarse grid; it is not an eight-month
coarse trajectory. August B and control A have their own native initial states.
Legacy monthly-baseline inflow is used for the like-policy native comparison;
the new matched-control policy is tested separately. No native runs were repeated.

| Hemisphere | Month | State RMSE K | Correlation | 30–60° Atlantic region RMSE K | Boundary-policy change RMS K |
|---|---|---:|---:|---:|---:|
| North | February | 0.03743 | 0.99779 | 0.03930 | 0.00222 |
| North | August | 0.01053 | 0.99926 | 0.01319 | 0.00916 |
| South | February | 0.02320 | 0.99880 | 0.03821 | 0.00106 |
| South | August | 0.01117 | 0.99929 | 0.01649 | 0.00975 |

The regional window is 80°W–0° in each hemisphere and includes strong gradients
and coastline complexity. Diagnostics additionally record spatial variance,
means, matched-control response and core coverage. The predeclared broad-pattern
gate was correlation ≥0.95 and state RMSE ≤0.2 K, alongside unchanged numerical
budget, finite and stage-bound checks. It passed; it is a preview screening gate,
not an observational skill criterion or proof of front-scale accuracy.

The complete new trajectory compared with aggregated saved native seven-day B
gives 23-integrated-month area-weighted RMS differences **0.02343 K north,
0.01864 K south**. This includes spatial approximation, stricter core coverage
and parameter-matched rather than original monthly-baseline inflow. It cannot
isolate resolution error. No γ/κ was tuned to reduce these differences.

Actual-input February parameter checks changed γ to 10 or κ to 500 separately,
with identical initial fields and forcing. The no-advection SST differences were
0.03183/0.01651 K RMS north/south for γ, and 0.03207/0.03192 K for κ.
Enabling advection with default parameters changed SST by 0.11828/0.15858 K.
Input digests were unchanged; distinct configurations had distinct identities.
Analytical tests also verify the selected γ backward-Euler damping and κ
sensitivity, leap-month coupling and constant-temperature transport.

## Full-run timing, memory and remaining cost

| Component | Measured seconds |
|---|---:|
| Cold static preparation, measured separately | 7.544 |
| First C compilation/load, measured separately | 0.944 |
| Warm static integrity check | 0.063 |
| Warm C load | 0.0028 |
| Per-run input/geometry/stepper setup | 0.110 |
| Matched no-advection control, both hemispheres | 8.069 |
| Advected model, both hemispheres | 36.570 |
| Monthly NetCDF writing | 0.753 |
| Display export | 1.834 |
| Complete scientific child, including integrity work | 48.761 |
| API worker through publication validation | 50.235 |
| Browser POST start to first frame received | **53.725** |
| Exact compatible result-cache request | 3.325 |

Rows overlap where noted; they must not all be added. Browser resource timings
include polling, both manifest transfers/parsing and first-frame transfer. The
automated browser waiting helper initially timed out before integration finished;
the page continued normally and loaded the result. Timing was recovered from
its actual `PerformanceResourceTiming` entries, not from a second numerical run.
The initial screenshot and subsequent state/playback inspection confirm rendering.

The full two-year **cold-cache path was not run again**. Adding the separately
measured cold preparation/compilation to warm latency suggests roughly **62 s**,
but this is an estimate, not a measured cold end-to-end result. Thus the warm
interactive target was achieved; a guaranteed first-use 60-second target was not.
NumPy fallback remains valid but is expected to be slower and has no measured
two-year latency claim. C compilation uses an existing compiler, requires no new
Python dependency and retains float64/non-fast-math settings. One stepper is
advanced serially; its working buffers are not shared concurrently.

Peak child-process RSS was **524.8 MB**. The complete run occupies **111.8 MB**;
its compatible static cache occupies **65.4 MB** once, shared across requests.
There are no daily/RK files. Both hemispheres completed 23 monthly intervals,
with 6654/6768 advection substeps. Maximum measured inward CFL was 0.1240/0.1251;
maximum whole-step relative budget residual was **1.50e-12**, below the existing
1e-8 coupling threshold. Stage envelopes, advection budgets and diffusion
residual checks passed without loosening tolerances.

Advection remains the main cost. Further work could reduce manifest duplication
or startup/transfer overhead without changing physics. Spatial resolution,
partial coverage, within-block barriers/counterflows and prescribed monthly
boundaries remain scientific limitations. Seven-day splitting reduces the
previously observed order sensitivity but does not establish convergence.
This task does not authorize a full historical research experiment.

## Reproduction and tests

The bounded validation is independently rerunnable:

```sh
.venv/bin/python experiments/validate_interactive_preview.py
.venv/bin/python -m pytest -q
.venv/bin/ruff check .
.venv/bin/ruff format --check .
cd frontend
npm test
npm run build
```

Validation is optional for normal viewing/running; first preview submission
automatically prepares compatible static inputs if needed. Missing local inputs
produce explicit errors; nothing downloads observations. The standalone validation
uses saved native references and the optional local C compiler available here.

Generated validation, actual-input parameter checks, full-trajectory comparison,
browser timing/screenshots, cache-hit record and test logs are under
[interactive_sst_preview/](archive/experiment_evidence/runs/interactive_sst_preview). The tracked
[validation driver](../src/ssta_model/analysis/preview_validation.py) and tests
cover parameter validation/sensitivity, scientific operator reuse, area/heat
consistency, spherical overlap, cyclic seams, missing support, month endpoints,
matched inflow, concurrency, failure handling, identity invalidation and protected
retention. Existing scientific/native/API/frontend regressions remain intact.

Final checks: Python **186 tests passed**; frontend **39 tests passed**;
production build, Ruff lint/format checks and `git diff --check` passed. The
existing Starlette/httpx deprecation and Cesium bundle-size warnings remain.
No new dependencies or scientific inputs were added.

## Pinned synthetic advection check and clearing

The viewer pins **📌 Static** (default) and a single **📌 Atlantic Paint Drop**:
PC-variable Ekman advection alone, from 1 February 1979 to 1 February 1984,
with 262 initial/weekly/final snapshots. The sparse synthetic anomaly retains
fixed 0–1 K colours; it is not a hindcast. Reproduce using
`python experiments/run_atlantic_paint_drop.py`, or verify with `--verify`.
Original 90-day demonstrations are archived, not current viewer entries.

Disposable previews use stable reusable 1–5 display slots. Confirmed
**Clear Experiments** deletes only eligible results, refreshes the catalogue and
returns a deleted selection to Static. Clearing all releases slot 1. Pinned
results, protected evidence, active jobs/downloads and shared inputs are excluded.
PC Ekman is the default UI advection choice, without changing legacy API semantics.
Ordinary colour controls use the nearest temporal-midpoint model population for
p2–p98, fixed during playback/reset, with reference timestamp in the metadata.
No existing simulations are rerun for this read-only display adaptation. Details
and deterministic fallback rules are in the [viewer instructions](../frontend/README.md).
