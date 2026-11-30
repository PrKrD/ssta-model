# First paired advection–obduction preview (Task 2B)

Completed 29 November 2026. This is a functioning, numerically verified **exploratory fixed-layer temperature-anomaly workflow**, not an observationally validated SST model. The physical target is a depth average over fixed late-winter H; ERA5 surface initialization/comparison and the Task 2A background are proxies. No 1979–2026 simulation was run.

## Discrete volume and temperature closure

For each supported coarse cell, the actual monthly `MaskedMUSCL` graph supplies outward horizontal volume divergence `D=ΣF` in m³/s, **including prescribed-open-boundary faces**. Physical land faces remain known zero. Set `Bup=max(D,0)`, `Bdown=max(−D,0)`, `Su=−D/A` and `lambda=Bup/(AH)` (s⁻¹). Exactly `D=Bup−Bdown`, so net inward vertical transport balances outward horizontal transport. Only complete existing MUSCL-core cells receive paired exchange; unsupported ocean remains missing and active under its selected original source/diffusion physics.

At the same instantaneous state, the tested equivalent temperature-content tendencies are:

\[
-\sum_f F_{if}(\Theta'_f-\Theta'_i)
+B_{\mathrm{up},i}(\Theta'_b-\Theta'_i)
=-\sum_f F_{if}\Theta'_f+B_{\mathrm{up},i}\Theta'_b
-B_{\mathrm{down},i}\Theta'_i.
\]

This is \(\mathcal V_i\,\partial_t\Theta'_i\) for the transport/exchange
subproblem, in K m³/s; \(\mathcal V_i=A_iH_i\), not vector Ekman transport.

`Θ′_b=0` means **zero subsurface temperature anomaly**, not zero absolute temperature. Divergent cells (D>0) receive upward zero-anomaly water and relax warm and cold anomalies toward zero. Convergent cells export local anomaly downward; no extra local gradient-form sink is imposed. The advection divergence correction is not a second independent water source. Both coefficients come from the same face sums.

**Net coarse approximation:** taking the positive part after coarse-face aggregation cancels unresolved simultaneous upward/downward native exchange. It is not the old native-derived gross-obduction estimate. No independent pumping-derived lambda is substituted, and no native gross terms are invented. Old mean obduction-only datasets, closures and evidence remain unchanged.

## Integration, heat ledger and compatibility

The surface/damping/diffusion update uses the existing backward-Euler operator with nonnegative paired lambda on its diagonal. It precedes unchanged MUSCL–MC/SSP-RK2 advection, CFL≤0.25, with existing C acceleration. Monthly PC faces rebuild the transport object and its exchange together. Mean-only selection retains geostrophy plus mean Ekman flow. Calendar-month forcing and the Task 2A coefficients/proxy/stencil/support are unchanged.

The matched no-advection/no-obduction inflow control has identical total heat forcing, gamma, kappa, H, grid, calendar and coupling. Float64 states provide the existing intermediate-time linear inflow. Control identities distinguish atmospheric and Ekman-heating switches. A separate atmospheric-only surface/damping/diffusion run is also preserved, avoiding confusion with the matched heating control that includes Q_Ek.

The whole-step joule ledger is:

```text
Delta heat = atmospheric + Ekman heating + surface damping + diffusion
           + obduction − external outward advective tracer heat
           + actual RK horizontal divergence correction + residual.
```

Individual implicit and RK stages evaluate tracer at different split times, so their actual ledger is retained rather than falsely cancelling correction and exchange at mismatched states. Instantaneous algebraic equivalence is independently verified. The existing relative whole-month tolerance (1e−8), solver tolerances and advection tolerance (1e−10) are unchanged.

Legacy omitted API settings retain atmospheric forcing ON, Ekman heating OFF, mean circulation, obduction OFF and ≤7-day coupling. Omitted scheme for mean obduction-only selects `legacy`; combined or PC-variable obduction selects `paired`. Explicit legacy+advection or legacy+PC-obduction is rejected. New UI requests explicitly select paired even for obduction-only. Saved manifests remain readable. Task 2A February fields at seven days are reproduced bitwise (both hemispheres). Unverified independently supplied additional damping is still rejected alongside advection.

## Controls and reproduction

The visible input order is exactly: atmospheric heat forcing; Ekman heating; synchronized surface gamma slider/number; horizontal advection; variable Ekman circulation (PCs); obduction; horizontal diffusion kappa. All five viewer toggles start ON, gamma=16.072239642825945 W/(m² K), kappa=1000 m²/s. The viewer chooses ≤3-day coupling. Gamma/kappa zero disable their terms; every toggle is independent. PCs are not disabled globally when turbulent heat is off. Heating can use historical PC wind anomalies even with circulation PC variability or advection off. Tooltips explain these distinctions and the provisional closure. No subduction toggle is added.

Launch the API from the root with `python -m uvicorn ssta_model.api:app --reload`; in `frontend/`, use `npm run dev`. Run with the default complete menu, then uncheck Obduction for the matched incremental comparison. Normal numbered entries, clearing/reset, Static, Paint Drops, original pinned hashes and fixed colours are preserved. Loaded ordinary metadata identifies all switches and numeric values; dropdown names remain concise.

Equivalent full API request:

```sh
curl -X POST http://127.0.0.1:8000/api/run -H "Content-Type: application/json" -d '{"mode":"preview","gamma_w_m2_k":16.072239642825945,"kappa_m2_s":1000,"atmospheric_forcing":true,"ekman_mean_gradient":true,"advection":true,"ekman_forcing":"pc","obduction":true,"obduction_scheme":"paired","max_coupling_days":3}'
```

Change only `obduction` to false for the matched advection case. For atmospheric-only surface/damping/diffusion, also set `advection=false`, `ekman_mean_gradient=false`, `ekman_forcing="mean"`. All settings are stored in requests, status, NetCDF metadata, v4 manifests and source/code/parameter identities.

Preflight: `python experiments/validate_combined_preview.py`. Comparison: `python experiments/validate_combined_preview.py --combined runs/combined_preview_validation/combined --advection runs/combined_preview_validation/advection`. Existing evidence is never overwritten by those commands.

## Real-input preflight and timestep sensitivity

Before full integration, controlled tests passed for zero flow, constant matching tracer/reservoir, divergent/upward and convergent/downward signs, equality of both temperature forms, open/closed volume balance, zero land fluxes, unsupported ocean, actual monthly PC updates, exact mean recovery, disabled exchange, stationary all-off evolution and warm/cold relaxation. All 32 boolean process combinations validate independently and have distinct identities. The real February preflight also verifies unchanged Task 2A first-month float32 states against preserved scientific products.

Each policy below uses its own same-policy matched control; monthly forcing remains unchanged. RMS differences are over the **entire unchanged active area**, relative to one-day coupling:

| Hemisphere | 7−1 day RMS (K) | 3−1 day RMS (K) | Largest absolute 3−1 day difference (K) |
|---|---:|---:|---:|
| North | 0.014608 | 0.004543 | 0.115440 |
| South | 0.009419 | 0.002987 | 0.083643 |

Three days reduces the tested RMS discrepancy substantially, so the complete pair uses three days. Local differences remain appreciable; this is **not quantitatively timestep-converged**. The fastest monthly lambda is about 1.23e−6 s⁻¹ (~9.4 days). A one-day full comparison remains appropriate before quantitative claims.

## Coverage and legacy comparison

Paired support is 164.803734 million km² of 228.207065 million km² active area (72.217%). Active model cells and scientific/display geometry are unchanged.

| Hemisphere | Paired cells | Paired / active area | Boundary-adjacent / paired area | Mean-flow paired lambda (s⁻¹) | Legacy lambda (s⁻¹), its own support | Common-support rate difference RMS (s⁻¹) |
|---|---:|---:|---:|---:|---:|---:|
| North | 23,399 | 60.320% | 6.496% | 1.61263e-08 | 2.25903e-08 | 8.18208e-09 |
| South | 49,898 | 79.778% | 3.766% | 2.17058e-08 | 2.77404e-08 | 9.70798e-09 |

The supports differ: legacy complete-native-child obduction covers 59.1352 million km² north and 117.2482 million km² south; paired support covers 53.4908 and 111.3130 respectively. Full-support means in the table therefore are not paired estimators; the final column uses common support. On common support the mean net-minus-legacy rate is −3.86135e−9 s⁻¹ north and −5.03597e−9 south. Mean-flow paired rates are positive on 36.63%/42.52% of supported area versus 69.09%/73.92% for legacy on its own support. Cancellation after coarsening, different numerical operators and support semantics all matter; these are not identical fields. Spatial distributions are retained explicitly in the monthly coarse-grid NetCDF maps and quantified in `preflight.json`.

Boundary-adjacent cells contribute 10.65% of integrated upward volume north and 3.44% south over the full run. Paired-minus-advection SST RMS on boundary cells is 0.04042/0.03872 K north/south, versus 0.09284/0.10176 K in the core interior. This stratification diagnoses boundary influence; it is **not** an alternative-boundary-condition rerun or proof of boundary independence. Matching inflow remains externally prescribed; rates near artificial core edges are not observed obduction.

## First complete pair

- Combined UUID `7dde9c14956e4ae69143f4068c6e8670`, displayed as 1 at validation.
- Advection comparison UUID `8dd9a14363d448dfa80400f3066c1045`, displayed as 2.
- Atmospheric-only surface control UUID `c92d9ef2adde47b8b919d2e7b904587f`, displayed as 3 after catalogue refresh.
- Integrity-verified scientific copies: `runs/combined_preview_validation/{combined,advection,surface}/`, outside clearing/retention, with no new permanent viewer registration.
- Both principal files retain the additional same-source matched control (including Ekman heating), float64 control boundaries, original January initial state, 23 integrations and 24 monthly display states. January is initialized at February 1; February is the first forcing month; December 1980 is the January 1, 1981 endpoint.
- Monthly `paired_S_u`, `paired_divergence_m3_s`, `paired_up_m3_s`, `paired_down_m3_s`, `paired_lambda`, support and boundary maps retain units and missing-data semantics. January exchange maps are missing because no integration occurred. No arbitrary last-month coefficient is presented as a static obduction-gamma layer.

| Hemisphere | Combined−advection SST RMS (K) | Final difference RMS (K) | Full combined SST range (K) |
|---|---:|---:|---:|
| North | 0.070936 | 0.086843 | -3.58374 to 4.45807 |
| South | 0.089630 | 0.104545 | -3.80208 to 2.35993 |

Global area-weighted incremental SST RMS over the 23 integrated months is **0.082868 K**. All active states are finite. January initial fields and matched float64 control trajectories are bitwise identical between paired runs. Added zero-reservoir relaxation removes warm and cold anomalies: integrated exchange heat is +2.78893e21 J north (net relaxation of cold anomaly) and −5.19964e21 J south. It is not necessarily a negative global heat source.

The largest full coupled relative month residual is 2.108e−12; largest advection-stage relative residual is 9.190e−16. Cellwise `D=Bup−Bdown` is exact in saved fields. Maximum normalized monthly open-volume residual is 6.50e−17; small signed absolute residuals are floating-point summation roundoff, not invented mass sources. Source, damping, diffusion, flux/correction and exchange ledgers in `summary.json` and `comparison.json` retain joules separately.

## Retrospective ERA5 proxy diagnostics

Common finite unchanged viewer wet-footprint support, area weighting, February 1979–December 1980; initialized January is excluded. Model interval-end fixed-layer proxy versus ERA5 monthly-mean **surface** SST is a temporal and vertical mismatch. Both forcing regressions/background use historical reanalysis including this period. These are not independent forecast skill or proof of physical improvement; winter SST remains the preferred qualified surface comparator.

| Case | RMS error (K) | Mean error (K) | Model variance (K²) |
|---|---:|---:|---:|
| Combined | 0.549021 | 0.126417 | 0.073863 |
| Advection without obduction | 0.556745 | 0.127710 | 0.100525 |
| Matched heating/diffusion control (Q_Ek on) | 0.545017 | 0.128764 | 0.106844 |
| Atmospheric-only surface control (Q_Ek off) | 0.549511 | 0.147946 | 0.085564 |

ERA5 variance on this same area-time sample is 0.344816 K². Combined/advection/matched-control pooled weighted correlations are 0.417430/0.407363/0.445959. Lower error and variance alone do not establish a better physical closure.

## Verification and limits

All 272 Python numerical/API tests and 65 frontend tests pass; `ruff check .`, `ruff format --check .` and production build pass. Non-failing existing Starlette deprecation and Cesium bundle-size advisories remain. Browser checks cover all seven displayed inputs, independent toggles with no silent reset, real full combined submission, automatic loading, playback, final December frame, and switching through Static/Paint Drops while controls remain visible. Original paint-drop data and fixed 0–1 K scale are preserved; ordinary midpoint p2–p98 is unchanged. Existing single-process tests now explicitly reject unsafe **legacy** combinations while accepting the newly verified paired path; no tolerances are relaxed.

The workflow is complete enough to serve as a reproducible exploratory baseline. It is not a quantitatively converged or observationally validated full ocean model. Unresolved issues include native gross exchange cancellation, the zero-anomaly reservoir and lack of subsurface memory, artificial open-core inflow, incomplete circulation support, fixed-H versus seasonal surface temperature, provisional annual surface proxy, regressions/feedback independence and nonlinear reference-state versus strict temporal-mean covariance. No full historical extension is attempted here.

## Notation and notes alignment

See [notation](notation.md). Mean advection uses
\(\mathbf v=\mathbf v_{\mathrm{geo}}+\mathbf V_{\mathrm{Ek}}/H\);
PC-variable advection adds \(\mathbf V'_{\mathrm{Ek}}(t)/H\) as a project
extension. Both prescribed historical-PC heat sources remain independent:
\(F'_{\mathrm{turb}}\) excludes separately applied \(Q'_{\mathrm{Ek}}\).
The paired coarse closure approximates the mass-budget principle of notes
Eq. (12); it is not identical to the native diagnostic of Eq. (7).
