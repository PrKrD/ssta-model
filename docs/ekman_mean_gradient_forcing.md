# Optional anomalous Ekman mean-gradient heating — Task 2A

Task 2A was implemented and validated locally on 29 November 2026. This report records that experiment unchanged. [Task 2B](combined_preview.md) subsequently makes the source independently selectable and introduces the paired combined workflow; its new viewer defaults supersede the original control restrictions below.

## Definition and provenance

`Q′_Ek = −ρₒcₒ V′_Ek · ∇ₕ Θ̄` is effective horizontal transport heating in W/m². Positive values warm the layer. The temperature source is `Q′_Ek/(ρₒcₒH)` in K/s; it is not an air–sea turbulent flux.

Θ̄ is the equally weighted mean of all twelve existing calendar-month `sst_climatology` maps in `data/processed/{north,south}_era5_ssta.nc`, with the 1979–2025 reference. It is a **provisional ERA5 surface-temperature proxy for the fixed-layer mean**, not a measured depth-average. All twelve months must be finite. No smoothing, ocean filling or seasonal background evolution is introduced.

The native gradient uses R=6,371,000 m, radians, strict five-wet-point centred stencils, cyclic longitude and signed latitude spacing. Artificial extratropical edges, missing neighbours and exact poles are unsupported. Existing Ekman transport support stops at ±85°. No gradients or currents are extrapolated. The original hemisphere-specific, standardized twelve PCs and annual joint wind-stress slopes are reused without refitting or sign changes. Only slope-reconstructed anomalous transports enter Q; mean Ekman transport and regression intercepts do not.

Coarse source coefficients conserve the supported native integral: `Σ_supported A Q / Σ_active A`. Partial support is therefore diluted by the full active area rather than renormalized to imply complete observed support. Missing coefficients remain NaN; the explicit solver omission retains all active cells. Native support, gradients and coarse support fractions remain saved. Zero PC transport yields zero only on supported cells.

Implementation and full equations: [provenance §8.1](model_data_and_process_provenance.md#81-optional-anomalous-ekman-mean-temperature-gradient-forcing-task-2a). The corrected provenance document supplies the interpretation of Czaja’s 25 November 2026 notes. A standalone copy of the notes was not located locally, so no direct PDF verification is claimed. The implemented equation follows Task 2A and the corrected reference-state expansion; it does not subtract the temporal mean of the nonlinear anomaly–anomaly covariance.

## Real-data preflight and two-year pair

The preflight integrates February 1979 on both real hemispheres with unchanged gamma, kappa, H, forcing, mean+PC transport, MUSCL-MC/SSP-RK2 and matched monthly inflow. All states are finite; relative whole-month budget residuals are 3.63e−13 north and 5.98e−13 south.

Both full runs retain 24 states, January 1979–December 1980. January is identical observed initialization at February 1, February is first integrated month, and December ends January 1, 1981. Atmospheric forcing and each new PC source are calendar-month constant. Coupling remains ≤7 days with original CFL≤0.25. Density=1025 kg/m³, cp=3990 J/(kg K), gamma=16.072239642825945 W/(m² K), kappa=1000 m²/s; selected fixed bilinear H and domain are unchanged. Obduction is off. Each run has its own forcing-matched no-advection inflow control. Thus the paired SST response includes the consistent change to prescribed inflow as well as interior heating.

- Enabled API UUID: `bf333b2301684841ada5b49ca047699e` (viewer slot 1 at validation).
- Disabled API UUID: `0b4e93027d3c4666b4886a0ff287aaa3` (viewer slot 2 at validation).
- Immutable validation copies: `runs/ekman_mean_gradient_validation/{enabled,disabled}/`; outside ordinary preview clearing/retention, not new pins.
- Each retains request, monthly scientific NetCDFs, control, float64 inflow boundaries, display manifests/frames, integrity hashes, summaries and budgets. Preparation and code fingerprints are in the same validation root and the source cache `runs/application_cache/ekman_mean_gradient/<identity>/`. Generated outputs remain Git-ignored.

## Coverage and numerical results

All statistics below exclude January initialization; forcing summaries weight 23 months equally and use spherical ocean area. Native source statistics describe actual supported points. Coarse source statistics describe effective supported-heat-per-entire-active-tile-area, including partial tiles.

| Domain | Native supported cells | Supported / active area | Native Q RMS (W/m²) | Warming / cooling area-time | SST on−off RMS (K) |
|---|---:|---:|---:|---:|---:|
| North | 192,118 | 93.839% | 11.1409 | 47.17% / 52.61% | 0.111208 |
| South | 270,417 | 98.508% | 10.4772 | 48.27% / 51.73% | 0.108313 |

Global supported native area is 220.661412 million km² of 228.207065 million km² (96.694%). Coarse partial-source tiles: 4,325 north and 1,544 south. Active model cells are never removed.

Global native Q RMS=10.732318 W/m², mean=-0.562429 W/m²; warming 47.857%, cooling 52.060% (small remaining exact-zero fraction). Native extrema -337.865 to 763.524 W/m². Coarse effective Q RMS=10.503926 W/m². Strong local gradients and regression variability give large local values; no clipping or tuning is applied.

Global SST on−off RMS=0.109447 K and mean=-0.020465 K. Local differences range -1.412732 to 1.525798 K across 23 months. Final-month RMS is 0.153356 K north and 0.163008 K south. Monthly fields, masks, H and January initialization were checked directly; initialization is bitwise identical.

## Separate monthly heat input

Q heat input is `Δt_month Σ A_coarse Q_coarse` in joules, summed over actual coupled source stages. All 46 hemispheric month integrals independently agree with native supported coefficient reconstruction to rtol 1e−12. Atmospheric forcing, damping, diffusion, external advection and divergence correction are separate ledgers. Maximum relative monthly budget residual is 1.61e−12, within the existing 1e−8 acceptance threshold.

| Month | Global added heating (10²⁰ J) |
|---|---:|
| 1979-02 | 4.80937 |
| 1979-03 | -5.87527 |
| 1979-04 | -3.47476 |
| 1979-05 | -6.54814 |
| 1979-06 | -12.52330 |
| 1979-07 | -3.44721 |
| 1979-08 | 14.25371 |
| 1979-09 | -6.01284 |
| 1979-10 | -5.51020 |
| 1979-11 | 0.16476 |
| 1979-12 | 0.73586 |
| 1980-01 | 3.45180 |
| 1980-02 | -2.43328 |
| 1980-03 | -4.19471 |
| 1980-04 | -9.39069 |
| 1980-05 | -6.88002 |
| 1980-06 | 4.11899 |
| 1980-07 | -4.10370 |
| 1980-08 | -8.18531 |
| 1980-09 | -9.32904 |
| 1980-10 | -8.37006 |
| 1980-11 | -7.14171 |
| 1980-12 | 0.53767 |

Total integrated added source: −7.534809e21 J (north −3.229015e21; south −4.305794e21). This is the added source contribution, not total heat-content change, which also includes damping, diffusion and the existing open/divergent advection ledger. Full monthly hemispheric budgets are in `comparison.json`.

## Retrospective ERA5 comparison

Common finite viewer wet-footprint support, spherical area weights, February 1979–December 1980; comparing model interval-end states to ERA5 monthly means. The source regressions and background share historical reanalysis and include this period, so these are **not independent forecast skill**. There is also a vertical mismatch: a fixed-layer mean proxy is compared to surface SST, especially problematic in summer. Winter SST is the preferred qualified surface check; this year-round metric is exploratory.

| Case | RMS error (K) | Mean error (K) | Weighted correlation |
|---|---:|---:|---:|
| Disabled | 0.561865 | 0.147963 | 0.394810 |
| Enabled | 0.556686 | 0.127409 | 0.407377 |

## Validation, use and limitations

Analytical/controlled tests cover zero transport, constant background, warming/cooling signs, spherical K/m units, cyclic seam and both latitude orientations, missing/land/polar stencils, supported native/coarse heat equality, zero-initial-anomaly generation, repeated-run determinism, disabled-path equality, source/energy identities, API validation and flag propagation. Real-input February disabled coupling was also compared bitwise with the previous committed kernel. All original solver tests are retained. Validation passed: 264 Python tests, 66 frontend tests, Ruff and the production build. The existing Cesium bundle-size advisory and Starlette test-client deprecation warning remain non-failing.

In the existing viewer choose Horizontal advection → Mean + PC-reconstructed monthly stress, then check **Anomalous Ekman heating across mean temperature gradient** and Run Simulation. It defaults unchecked. API: add `"ekman_mean_gradient":true` to an otherwise normal PC-advection preview request. Native requests and incompatible/obduction/combined selections are rejected. The enabled source is named in loaded metadata. Ordinary names, clearing, retention, midpoint p2–p98 and pinned 0–1 K paint-drop assets remain unchanged.

Launch from repository root: `python -m uvicorn ssta_model.api:app --reload`; in `frontend/`, `npm run dev`. Preflight: `python experiments/validate_ekman_mean_gradient.py`. Read-only comparison: `python experiments/validate_ekman_mean_gradient.py --enabled runs/ekman_mean_gradient_validation/enabled --disabled runs/ekman_mean_gradient_validation/disabled`. Existing evidence is protected against accidental overwrite.

Limitations: a surface climatology is only a provisional proxy for fixed-layer temperature; gradients near fronts/ice/coasts can be noisy and large, with no observational depth-average validation. Strict support leaves gaps, especially northern high latitudes. Partial coarse cells omit unsupported source rather than estimating it. The 10–85° convention is inherited, not newly physically validated. PC variability, historical interval-end/monthly-mean mismatch, seven-day splitting, limited two-year sample, prescribed control inflow and incomplete advection core remain. No combined advection/obduction, subsurface memory or vertical exchange is implemented. The small retrospective metric improvement does not establish physical completeness or justify a long historical run by itself.

Notation follows [Czaja](notation.md): anomalous transport is V′_Ek (m²/s),
while the independent turbulent source is F′_turb (W/m²). Historical PCs drive
both sources; PC-variable anomaly advection is an extension of mean advection.
