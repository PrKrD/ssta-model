# Global advection: viewer, shared timestep and storage review

> History reset (2026-11-29): this report preserves the original experiment and
> measurements. Old default-viewer, retained-output and protection statements
> describe that earlier milestone. Generated runs are now retired; important
> evidence is [archived](../experiment_evidence/README.md). See the
> [Static viewer and reproduction prerequisites](../../experiment_reset_and_static_viewer.md).

## Scope and launch

The completed monthly MUSCL pilot B is now viewable without rerunning it or
replacing the historical baseline. All experiments retain the original Cesium
globe, geographic camera target, 0.5° coastline geometry, late-winter H,
tooltips and playback. The default selection remains the historical baseline.

From the repository root, start the existing local services:

```sh
.venv/bin/python -m uvicorn ssta_model.api:app --reload
```

In another terminal:

```sh
cd frontend
npm run dev
```

Open the Vite URL (normally http://127.0.0.1:5173/). Under **Experiment**, select
**Global MUSCL pilot B · monthly coupling**, or a completed seven-/three-day
case. Reload once to discover exports that finished after opening the page.
Under **Dataset**, choose model SSTA, ERA5, model−ERA5, fixed H, or—on advection
experiments—**Advection response — model − matched control** and **MUSCL core
coverage**. Saved experimental views hide the damping-run controls, which still
operate normally on the default no-advection model.

Baseline viewing remains available without Python. Experimental assets require
the local API. [viewer_experiments.toml](../../../configs/viewer_experiments.toml)
allowlists existing export directories. Read-only `/api/experiments` and asset
routes serve only manifests, monthly binaries, depth and coverage; they do not
run a model or participate in interactive-run retention. No database, new
framework, scientific API parameter or general run manager was introduced.

## Visual validation and colour conventions

The original [B/display](../experiment_evidence/runs/global_muscl_advection_pilot/B/display) assets
are reused directly. The viewer's comparison loader now accepts a base URL;
the experiment adapter rejects different geometry and unmatched control dates.
The grid remains exactly the existing 128,762-cell grid. Each pilot has only
January 1979–December 1980: 24 represented monthly states, never padded into the
574-month historical timeline. January is initialization at 1 February;
December 1980 has endpoint 1 January 1981. The initial month is excluded from skill.

All model and ERA5 SST layers share the historical viewer's fixed SST colour
population. Model−ERA5 retains the historical difference population. The new
advection response has its own fixed population sampled from the original B−A
display sequence, reused across coupling policies; its diverging scale is locked
to zero-centred symmetry. Thus switching experiments does not silently rescale
SST or advection-response colours. Display percentiles do not clip scientific data.

The response operands are matched monthly **stored model aggregates**: the
monthly B uses the original baseline prefix (verified bitwise equal to monthly
control A); refined B/C use their own refined no-advection control. Missing
operands remain missing. Each underlying sequence caches at most three monthly
buffers. Coverage is the native applied core's fraction of active ocean area in
each display tile, not a new native mask or a fraction of land-inclusive area.
It is static, ranges from zero to one, and pauses playback while preserving month.

Browser inspection verified January and December model fields, signed response
colours, fixed H, coverage, and geographic picking. One December response tooltip
reported **−0.020204 K at 36.75°N, 7.75°W**. An isolated cached Chromium test
also advanced playback from April to June, paused, loaded December, switched H
and coverage, and loaded the seven-day model, without page errors. This isolated
browser did not alter the user's open page.

Evidence is retained under [viewer/](../experiment_evidence/runs/global_advection_timestep_review/viewer):
[response screenshot](../experiment_evidence/runs/global_advection_timestep_review/viewer/validated_response.png),
[coverage screenshot](../experiment_evidence/runs/global_advection_timestep_review/viewer/validated_coverage.png)
and `browser_validation.json`. Default SST limits were ±1.176 K; default response
limits were ±0.3579 K; coverage limits were 0 and 1. The initial B export's frame
hashes and unchanged grid were checked before any new simulation started.

## Numerical experiment

The governing equation, spatial discretisations, PC sequence, monthly forcing,
γ=16.072239642825945 W m⁻² K⁻¹, κ=1000 m² s⁻¹, ρ₀=1025 kg m⁻³,
cₚ=3990 J kg⁻¹ K⁻¹, fixed bilinear H, active SST domain and MUSCL coverage remain
unchanged. There is no obduction/subduction temperature tendency. The native
0.25° scientific grid remains distinct from the display aggregation.

The original monthly A/B/C cases were integrity-checked and reused. New policies
have three matched cases each: A (no advection), B (surface/diffusion then MUSCL),
and C (reversed order). A complete calendar month is divided into
`ceil(month_seconds / maximum_interval_seconds)` equal shared intervals.
Each original implicit physical update and advection update receives that shorter
duration. Atmospheric forcing is reconstructed once and held constant throughout
the calendar month. No Strang split or diffusion-solver replacement is used.

| Policy | Shared intervals within a month |
|---|---|
| Monthly | One interval, 28/29/30/31 days |
| ≤7 days | Four or five intervals; actual lengths 7, 5.8, 6, 6.2 days |
| ≤3 days | Ten or eleven intervals; actual lengths 2.8, 2.9, 3, 31/11 days |

[core/coupling.py](../../../src/ssta_model/core/coupling.py) orchestrates repeated calls
to the unchanged physical kernels. The original monthly path remains separate.
[AdvectionStepper](../../../src/ssta_model/core/advection.py) loads each pair of original
baseline endpoints once and interpolates inflow at `(shared_offset + RK_time) /
month_duration`. It checks contiguous subintervals and prohibits extrapolation.
The original monthly baseline remains the prescribed exterior for **all** policies;
refined controls are comparison references, not a changed boundary parameterisation.

MUSCL still uses MC slopes, SSP-RK2 and the validated absolute-face CFL ≤0.25.
Its subcycling completes each shared interval exactly. Integer substep counts can
change slightly because of that exact completion. Refinement therefore tests the
coupled time integration, including backward-Euler temporal error; it is not a
change of physical forcing or a pure isolated estimate of Lie-splitting error.

Every physical solve retains the existing CG and independent local/cap residual
checks. Monthly whole-domain budgets sum actual subinterval physical sources and
the RK-quadrature external flux/divergence-correction terms. A cancellation-aware
normalization includes `sum(V*abs(monthly temperature change))`; nearly cancelling
warming and cooling must not make a relative error appear singular. Raw budget
residuals and scales are retained. Temperature-content units are K m³; multiplying
by ρ₀cₚ=4,089,750 gives joules. These are split-stage budget contributions, not
an assertion that divergent temperature advection universally conserves HΘ.

The frozen core remains 313,474 cells / 76.8247% of active area. Masks, H, areas,
initial states, labels and bounds are compared exactly between all cases/policies.
Statistics distinguish parent, core, original-physics-only and four-ring interior,
with global and hemispheric breakdowns. Native active cells outside the core still
participate in the unchanged diffusion graph, so their SST can respond indirectly.

The seven-day global core order sensitivity was **0.007450 K RMS**, versus
**0.031426 K** monthly. Because this remaining difference greatly exceeds float32
storage precision, the third temporal level was necessary; the decision is saved
in `three_day_decision.json`. No further temporal level or full-record run is part
of this study. Comparisons against the finest available level are differences,
not known errors against an exact coupled solution.

## Reproduction and monthly storage

```sh
.venv/bin/python experiments/run_advection_timestep_review.py --days 7
.venv/bin/python experiments/run_advection_timestep_review.py --days 3
.venv/bin/python experiments/compare_advection_timesteps.py
```

The [tracked study definition](../../../configs/global_advection_timestep_review.toml)
fixes the two-year period and output root. The three-day command requires a
completed seven-day analysis. Completed native cases are reused only after
summary, file-hash, period and coupling-policy checks. Existing incomplete or
inconsistent outputs are preserved and cause an error, never silently overwritten.

Each successful new case automatically receives the existing v4 monthly display
export. Existing exports are reused only after frame/source integrity checks.
There are 23 compressed float32 native integrated frames plus the original
float64 initial field, and 24 display buffers. No daily fields, RK stages or
coupling-substep temperature files are saved. New configurations/results live
under [global_advection_timestep_review/](../experiment_evidence/runs/global_advection_timestep_review),
separate from the original pilot and default viewer assets.

## Storage inventory and cleanup recommendations

The read-only [inventory command](../../../experiments/inventory_generated_storage.py)
records all immediate generated directories, apparent/stat-block bytes and report
references. It hashes only relevant scientific pilot copies; browser profiles
are measured without reading their personal/cache contents. It has **no deletion
operation**. No files were removed during this task.

| Existing folder | Initial apparent MB | Authority / recommendation |
|---|---:|---|
| historical_surface_flux_bilinear_h | 892.174 | Authoritative baseline; preserve. Needed for boundary inputs and scientific reproduction; current static viewer itself uses its separate exported assets. |
| interactive_damping | 321.450 | Existing retained interactive runs; leave five-run policy unchanged. |
| global_muscl_advection_pilot | 163.155 | Validated A/B/C, budgets, report figures and B display; preserve all. B display is required by the new selector. |
| frontend_layout | 263.443 | Preserve screenshots/measurement evidence. Browser profiles and tool dependencies are conditional cleanup candidates. |
| eof_wind_stress_investigation | 123.865 | Unique report diagnostics/figures; reproducible only with recorded original sources and code. Preserve evidence. |
| circulation_reconstruction | 121.991 | Unique source-recovery and circulation comparison evidence; preserve. |
| era5_mean_stress_verification | 58.914 | Unique source-chain verification and maps; preserve. |
| circulation_physical_sensitivity_audit | 40.428 | Authoritative sensitivity diagnostics and linked figures; preserve. |
| advection_scheme_comparison | 16.275 | `validated/` is authoritative; root and `final/` contain exact duplicated numerical products alongside distinct provenance/cost records. |
| archived_historical_sensitivity | 14.241 | Unique summaries/figures for retired native runs; preserve. |
| repository_cleanup | 7.261 | Historical inventories and screenshots; preserve unless separately reviewed. |
| historical_retirement | 5.641 | Unique provenance and deletion records for retired runs; preserve. |
| advection_scheme_comparison_development | 4.506 | Earlier limiter prototype: some inputs duplicate canonical files, but outputs/provenance can be unique. Do not delete the directory wholesale. |
| partner_circulation_audit | 1.911 | Unique partner audit evidence; preserve. |
| mean_circulation_preparation | 1.873 | Candidate provenance/figures; preserve. |
| h_era5_bilinear_candidate | 1.848 | H validation evidence; preserve. Processed H outside runs is protected separately. |
| h_rebuild_comparison | 1.480 | Unique comparison figures/summary; preserve. |
| global_muscl_advection_pilot_preflight | 0.172 | Coverage copies; exact matches are recorded in the duplicate inventory. |
| advection_MC_benchmarks | 0.026 | Small benchmark products; canonical benchmarks also exist with the regional report. |

The inventory found **25 exact duplicate groups**, with **9.482 MB** of redundant
pilot copies. Canonical paths and SHA-256 hashes are recorded individually;
examples are repeated regional `inputs.npz` and identical monthly NetCDF products
in the root/`final/` versus authoritative `validated/`. Distinct JSON costs,
implementation hashes, prototype outputs and unique plots are not declared
disposable merely because another folder is newer. The MC benchmark can be
regenerated from committed code; the uncommitted earlier limiter prototype is
not assumed exactly reproducible from the final code. Removing duplicate paths
still requires preserving/repairing any provenance references.

An additional **250.913 MB** consists of old layout-testing browser profiles
(236.940 MB) and a local `browser-tools/node_modules` directory (13.973 MB).
These are non-scientific conditional cleanup candidates, not proven identical
directories. Retain screenshots/JSON evidence and check no browser uses the
profiles before any later cleanup. The dependency copy was reused for isolated
browser verification here; it can be removed only once that check has finished.
No browser executable or dataset was downloaded. APFS clones, snapshots and
filesystem allocation can change actual reclaimed space; these are estimates,
not a guarantee of free-disk gain. The two candidate categories do not justify
deleting validated global runs or unique scientific evidence.

Reports depending on local figures/diagnostics include the partner circulation,
circulation reconstruction, EOF stress, mean-stress verification, H rebuild/H
candidate, circulation preparation/physical sensitivity, regional advection,
global MUSCL and historical-retirement reports. JSON inventory rows list their
specific references, including paths mentioned in code-formatted tables.

## Final numerical results and readiness

The study was stopped at the user’s request. Seven-day A/B/C and their exports
are complete. Three-day A is complete; B/C ended with `KeyboardInterrupt` and
retain partial monthly files. They are not published as completed experiments.
No final three-day convergence conclusion is available.

The completed comparisons found global-core operator-order RMS sensitivity of
0.03143 K for monthly coupling and 0.00745 K for seven-day coupling. Shorter
shared intervals reduce that sensitivity, but this does not establish convergence
or remove prescribed-boundary limitations. No physical parameter was tuned.
All partial outputs are preserved. See the subsequent
[performance study](../../sst_performance_and_fast_preview.md) for bounded one-month
measurements; it does not complete or restart these two-year runs.
