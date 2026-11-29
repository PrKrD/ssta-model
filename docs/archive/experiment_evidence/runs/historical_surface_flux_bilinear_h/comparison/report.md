# Controlled historical SST sensitivity to bilinear fixed H

Experiment C uses existing ERA5-targeted bilinear H with diffusion. B is the preserved original-H diffusion run; A is the preserved original-H no-diffusion run. **Only selected H changes between B and C.** No candidate preparation or raw MLD loading was performed. All generated scientific outputs, reports, figures and static browser assets remain Git-ignored.

## Domain, inputs and configuration

January 1979 ERA5 SSTA initializes the identical state at the 1 February boundary. February 1979–October 2026 provides 573 integrations per hemisphere, ending 1 November 2026. Masks, initial temperature arrays, cell areas, interval boundaries, forcing inputs and parameters pass exact controlled-pair checks. Northern active cells remain 232211 and southern cells 274670 (506881 combined). The 46 newly finite candidate locations stay inactive. Later observations never enter dynamics.

The loader validates the original complete finite-H/forcing/ERA5 input mask before selecting H. Candidate coordinates, dimensions, metre units, baseline/target checksums, copied mask, active-cell positivity and polar values/flags are then checked. The observed-initialisation intersection remains unchanged. Neither arbitrary incomplete masks nor zero filling is accepted.

H is maximum valid monthly de Boyer Montégut (2023) MLD; source mask==1 defines donors, while ERA5 lsm<0.5 defines target ocean. The existing periodic mask-aware bilinear candidate is read directly. The original containing-cell H is retained exactly at 2880 active northern cells outside ±89.5° source-centre support. No other extrapolation is used; the existing complete polar cap is unchanged. Bilinear interpolation adds no new observational resolution to the original 1° climatology.

| Selected H product | SHA-256 |
|---|---|
| data/processed/north_surface_h_era5_bilinear.nc | f4bf9bcb2fee07c7554e9bb50522eb0768967dbf4c0975db3a71876ee0564096 |
| data/processed/south_surface_h_era5_bilinear.nc | 8650a89a295bf30845df9ef6a1e800083095495a9c4636e85cbc10fa52fc4432 |

Configuration: [historical_surface_flux_bilinear_h.toml](../../../configs/historical_surface_flux_bilinear_h.toml). rho=1025 kg/m³, cp=3990 J/kg/K, gamma=16.072239642825945 W/m²/K and kappa=1000 m²/s are unchanged. Historical ordered 12-mode turbulent forcing retains no intercept or feedback correction. The spherical conservative operator is rebuilt from selected H once per hemisphere: both AH heat capacity and harmonic face conductances change. No forcing fit, advection, subduction, seasonal H or new process was introduced.

## Numerical execution and verification

The short actual-data check integrated February–April 1979 in 6.64 s, converged in at most 50 CG iterations and closed the physical budget within 4.34e-9 W/m². The full run completed in 589.80 s. Geometry, no-flux/periodic boundaries, polar treatment, CG/preconditioner and tolerances are unchanged: rtol=1e-12, maxiter=500, independent relative flux residual ≤1e-10 and maximum budget residual ≤1e-6 W/m². No tolerances were relaxed.

| Domain | Active cells / independent DOFs | Mean / max CG iterations | Max independent relative residual | Max physical budget residual (W/m²) |
|---|---:|---:|---:|---:|
| north | 232211 / 230772 | 49.058 / 52 | 2.26184e-12 | 4.13805e-09 |
| south | 274670 / 274670 | 48.173 / 51 | 9.98877e-13 | 4.33230e-09 |

No active state became NaN/inf. The numerical state stays float64; checked float32 NetCDF storage error was below 1.192e-7 K and never fed back into integration. A separate pure-diffusion actual-grid check with new H, zero forcing/damping and a 31-day step found exact matrix symmetry and no new extrema. Relative heat-content changes, scaled by initial sum(abs(AHTheta)), were 1.8774e-14 north and 1.0770e-14 south. A uniform state changed by at most 5.44e-13 K. See [actual numerical verification](actual_diffusion_verification.json). Constant rho*cp cancels in this heat-content measure.

Controlled automated tests retain the original baseline solution and independently test diffusion-off/zero-kappa with both H variants, uniform pure diffusion, general variable-H heat conservation, spherical face symmetry, complete budgets and failed-solver rejection. H tests reject changed units, coordinates, copied masks, invalid active depths and altered polar values.

## ERA5 agreement: A, B and C

All skill statistics exclude the observed initial month. Spatial Pearson r and population SD are unweighted; means, bias and each monthly RMSE are area weighted on common finite native ocean. The RMSE summary is the RMS of monthly RMSE, with equal month weights. Model interval-end states are compared with ERA5 monthly means by the existing explicit calendar-label convention. This is retrospective ERA5-related comparison, not independent prediction validation.

| Domain / experiment | Mean monthly spatial r | RMS monthly RMSE (K) | Mean area bias (K) |
|---|---:|---:|---:|
| north / A: original H, no diffusion | 0.283398934 | 0.777949955 | -0.016306279 |
| north / B: original H, diffusion | 0.304289684 | 0.774286183 | -0.016314798 |
| north / C: bilinear H, diffusion | 0.304275716 | 0.774285443 | -0.016303948 |
| south / A: original H, no diffusion | 0.254294427 | 0.569013289 | -0.006012339 |
| south / B: original H, diffusion | 0.271059467 | 0.565812007 | -0.006010945 |
| south / C: bilinear H, diffusion | 0.270948842 | 0.565830974 | -0.006015674 |

| Domain | Δ spatial r / relative change | Δ RMSE (K) / relative change | Δ mean bias (K) / relative change |
|---|---:|---:|---:|
| north | -1.3968043e-05 / -0.0045904% | -7.4003413e-07 / -0.0000956% | +1.0850101e-05 / +0.0665047% |
| south | -0.00011062466 / -0.0408120% | +1.8966728e-05 / +0.0033521% | -4.7290525e-06 / -0.0786740% |

Relative changes above are (C−B)/abs(B), including signed bias. Bilinear H does not produce appreciable hemispheric skill improvement: northern RMSE falls by only 0.000000740 K, southern RMSE rises by 0.000018967 K, and mean spatial correlations decline slightly in both hemispheres. These numerical differences are not significance tests. The much larger effect of introducing diffusion (A→B) remains distinct from the small H-representation sensitivity (B→C).

## SST magnitude and geographical response

- north: mean monthly spatial variance changes by -0.2550%. Maximum absolute native C−B effect over all months is 0.259387 K. Its signed extremum is -0.259387 K at 40.25° N, 26.25° E in 2016-02; local H changes from 22.7153 to 31.9217 m.
- south: mean monthly spatial variance changes by -0.1528%. Maximum absolute native C−B effect over all months is 0.095310 K. Its signed extremum is +0.095310 K at -39.0° N, 306.0° E in 1979-02; local H changes from 89.2688 to 63.0997 m.

Inspected North Atlantic panels show smoother H around the Labrador/subpolar depth maximum but nearly overlapping large-scale B/C SSTA patterns on identical colour limits. The difference panel reveals local warming/cooling bands around those H gradients, including western Greenland/Labrador features, rather than a uniform temperature shift. The final October 2026 map is the accumulated trajectory difference, not a time integral. Both model versions retain substantially weaker temporal variability than ERA5 and do not repair its long-term warming behaviour. The largest native SST sensitivity is not at the largest absolute H difference; H changes heat storage and face exchange together, and this experiment does not separately attribute their contributions.

## North Atlantic and monthly persistence

Diagnostic boxes: Labrador Sea 50–65°N, 65–45°W; subpolar North Atlantic 45–65°N, 65–10°W. These are rectangular diagnostic selections, not exact basin boundaries or model parameters.

| Region | Model mean-series SD, B→C (K) | ERA5 SD (K) | Model–ERA5 temporal r, B→C | Lag-one monthly r, B→C |
|---|---:|---:|---:|---:|
| North Atlantic | 0.063725 → 0.063831 | 0.350442 | -0.003606 → -0.003876 | 0.942215 → 0.942499 |
| Labrador Sea | 0.263890 → 0.264640 | 0.687839 | 0.405264 → 0.402745 | 0.951187 → 0.951970 |
| Subpolar North Atlantic | 0.170756 → 0.171384 | 0.511489 | 0.481237 → 0.480774 | 0.955445 → 0.955398 |

Labrador mean-series SD increases by 0.2843% and subpolar SD by 0.3678%, while their temporal correlations with ERA5 decline slightly. Lag-one monthly correlations change only marginally. Raw monthly persistence includes seasonal, trend and initial-transient influences; it does not establish a decorrelation timescale or statistical improvement. Complete regional/hemispheric metrics and series are saved in [h_sensitivity_summary.json](h_sensitivity_summary.json) and adjacent CSVs.

Figures: [global H/SSTA comparison](global_H_SST_comparison_1980-05.png), [North Atlantic H/SSTA detail](north_atlantic_H_SST_detail_1980-05.png), [final H effect](final_H_effect.png), [shared temporal SD](H_controlled_temporal_variability.png), [regional series including Labrador/subpolar boxes](H_controlled_regional_series.png), [hemispheric series](H_controlled_hemispheric_series.png). Additional C/ERA5 native comparison figures are generated by the unchanged ERA5 analysis.

## Static Cesium export and actual browser inspection

The v3 export has 128762 occupied 0.5° cells and 574 states, six monthly SST arrays (C, B, ERA5, C−ERA5, C−B, A) and two static H arrays. Monthly binary bytes total 1773825312; each static H array is 515048 bytes. Scientific fields remain at 0.25°. Independent coordinate checks verified 576 aggregates to 3.33e-16 K; maximum float32 display rounding is 4.77e-07 K. See [export audit](display_export_report.json).

The production build was served at localhost:4175 and inspected in a browser. All eight layers loaded, retained May 1980 (index16) through switching, and showed the correct units/timestamps. C/B/A/ERA5 shared ±0.8597 K default p2–p98 limits; the difference and H-effect groups had independent fixed symmetric limits. Both static H layers shared p2–p98 limits 26.62…386.7 m, sequential colour type, disabled playback and no state timestamp. Returning to SST restored the same month.

Actual picking at centre 35.25°S, 30.25°E showed bilinear H=96.745 m versus original H=91.035 m, C SSTA=−0.032023 K and C−B=−0.0025731 K for May 1980. Previous/next, speed selection and play/pause state were exercised. The shared browser tab reports hidden visibility, so visible-tab timed autoplay was not directly observed; deterministic timing/hidden-tab tests pass. No frontend redesign or runtime API was introduced.

## Preservation, tests and limits

Both previous full scientific runs, both candidate H products and all earlier H/mask products match their saved checksums; see [preservation audit](preservation_audit.json). No candidate was regenerated, no old run overwritten, no raw dataset restored/read by integration, and no scientific source file altered. New H identities are copied into execution provenance and checked after the run.

Final local checks: 57 Python tests; Ruff lint/format; 27 frontend tests; production build passed. The existing Cesium large-bundle warning remains. Generated data remain local and ignored; another checkout needs existing processed inputs and regenerated static exports.

Limitations remain: provisional fixed kappa and damping, maximum-monthly-climatology H as a winter-depth proxy, no added observational resolution, coastal corner renormalisation and unresolved sub-grid barriers, explicit polar baseline exception, artificial tropical no-flux edges, incomplete turbulent forcing proxy, omitted advection/subduction, and interval-end versus monthly-mean comparison. This controlled H change has a small overall response but locally measurable effects; smoothness is not evidence of improved physical accuracy.

Final implementation committed and pushed directly to main: [8104179554d5002c6af2b91e951e124eb073fafd](https://github.com/PrKrD/ssta-model/commit/8104179554d5002c6af2b91e951e124eb073fafd). Execution-time source hashes and dirty revision remain in provenance.json; they were not rewritten after the run.

The full recorded software environment, diffusion-geometry builder, independent-cell integration, forcing and surface-flux kernel hashes match B. The combined solver file has since acquired SPD-parameter/state-shape validation and float64 input conversion; removing exactly those non-mathematical additions reproduces B’s source SHA-256. Its numerical solve/budget code is unchanged, and both historical runs use float64 state. See [solver source audit](solver_source_audit.json).

GitHub [CI run 45928309020](https://github.com/PrKrD/ssta-model/actions/runs/45928309020) passed Python 3.11/3.12 and frontend jobs. Working tree and origin/main are synchronized.
