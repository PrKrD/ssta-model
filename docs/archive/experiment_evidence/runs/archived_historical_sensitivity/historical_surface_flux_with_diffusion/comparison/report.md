# Conservative horizontal diffusion: completed historical experiment

Final source commit: [c0c265187b611cfd8ef140e3434bff4fbed1c1a5](https://github.com/PrKrD/ssta-model/commit/c0c265187b611cfd8ef140e3434bff4fbed1c1a5), pushed directly to main. The run itself records its execution-time working-tree source hashes and software versions in provenance.json.

Configuration: [historical_surface_flux_with_diffusion.toml](../../../configs/historical_surface_flux_with_diffusion.toml). Numerical method: [surface-flux model](../../../docs/surface_flux_model.md). Generated scientific results and display assets remain Git-ignored.

## Numerical method and provenance

The fixed-depth equation uses (1/H) div(κ H grad Θ), following equation (16) of the supplied updated Czaja supervisor notes dated 25 November 2026. κ = 1000 m²/s is provisional and was not fitted against ERA5. The historical 12-mode forcing, γ = 16.072239642825945 W m⁻² K⁻¹, ρ = 1025 kg m⁻³ and cp = 3990 J kg⁻¹ K⁻¹ are unchanged.

Spherical finite volumes use stored cell areas and symmetric harmonic face depths. Face exchanges are paired and opposite. Longitude is periodic; land, missing/inactive cells and artificial extratropical edges are impermeable. Backward Euler solves (M/dt + γA/(ρcp) + L) Θnew = M Θold/dt + AF/(ρcp), with M = AH. Geometry and sparse operators are reused. A symmetric area congruence and longitude-line block Jacobi preconditioner support conjugate gradient. CG rtol is 1e-12, maxiter 500; every step independently requires physical relative residual ≤1e-10 and maximum heat-budget residual ≤1e-6 W m⁻².

The 1440 fully active wedges centred exactly at 90°N share one polar-cap temperature degree of freedom, with summed AH, A and forcing. Their native H values remain unchanged. No zero-distance zonal edges are used. The southern polar row is inactive. A partly active exact-pole row is rejected rather than connected through land. Budget residuals at the pole describe the pooled control volume. Turning diffusion off or setting κ=0 retains the original independent-cell update exactly.

H is the existing maximum of 12 monthly de Boyer Montégut (2023) climatological depths, density threshold 0.03 kg m⁻³ relative to 10 m: [dataset DOI](https://doi.org/10.17882/91774), [product description](https://www.seanoe.org/data/00806/91774/data/103668.pdf). Its existing 1° containing-cell mapping onto 0.25° is unchanged. The original atmospheric/MLD raw inputs were neither restored nor reprocessed.

## Execution and numerical verification

A three-step actual-data check (February–April 1979) passed before the full run: 6.95 s, at most 50 CG iterations and 4.05e-9 W m⁻² maximum budget residual. The full run completed in 604.98 s with 573 integrated months per hemisphere, February 1979–October 2026, from the unchanged January 1979 ERA5 anomaly initial field. January is displayed as an initial state, not an integrated month. Model states use interval-end timestamps; October 2026 ends on 1 November 2026.

| Domain | Active native cells | Solver DOFs | Mean / maximum CG iterations | Maximum physical relative residual | Maximum budget residual (W m⁻²) |
|---|---:|---:|---:|---:|---:|
| North | 232211 | 230772 | 49.17 / 52 | 2.2811e-12 | 4.0169e-9 |
| South | 274670 | 274670 | 48.39 / 51 | 9.9982e-13 | 4.0411e-9 |

No active state became non-finite. Integration uses float64; the established float32 NetCDF output convention introduces at most 1.192e-7 K storage error. Controlled tests cover flux symmetry, variable-depth heat conservation, uniform fields, spreading, extrema, barriers, tropical boundaries, periodic longitude, poles, nonconvergence and recovery of both disabled/zero-κ paths.

A separate pure-diffusion 31-day solve on the actual domains (F=γ=0) conserved ΣAHΘ with relative changes 1.5844e-14 north and 1.1323e-14 south, scaled by Σ|AHΘold|; neither domain created new extrema. Constant ρcp cancels from this measure. See [conservation verification](conservation_verification.json). Heat-content conservation does not require the unweighted or area-only temperature mean to stay fixed where H varies.

## Agreement with ERA5

These statistics use the 573 integrated months, common valid ocean masks, unweighted monthly spatial Pearson correlation and area-weighted monthly bias/RMSE. The RMSE summary is the RMS of monthly RMSE values, with equal month weights. The initial state is excluded. This is a retrospective ERA5-related comparison, not independent forecast validation.

| Domain | Spatial r, without → with | RMSE (K), without → with | Bias (K), without → with | Spatial variance change |
|---|---:|---:|---:|---:|
| North | 0.2834 → 0.3043 | 0.77795 → 0.77429 | -0.01631 → -0.01631 | -13.93% |
| South | 0.2543 → 0.2711 | 0.56901 → 0.56581 | -0.00601 → -0.00601 | -12.00% |

Diffusion modestly improves the mean spatial correlations and reduces RMSE by 0.00366 K north and 0.00320 K south. The small RMSE changes should not be interpreted as broad scientific validation. It smooths sharp neighbouring contrasts and diminishes extremes; the largest native with-minus-without effects over the run are 1.705 K north and 1.737 K south. The May 1980 maps show redistribution around higher-latitude and coastal gradients; the broad anomaly patterns remain close to the baseline. Both model versions have much weaker temporal variability than ERA5, including the observed frontal regions.

The regional and hemispheric traces largely overlap between model versions. Regional temporal agreement does not improve consistently:

| Region | Temporal r, without → with | Model temporal SD (K), without → with |
|---|---:|---:|
| North Atlantic | 0.0044 → -0.0036 | 0.06414 → 0.06372 |
| North Pacific | 0.1474 → 0.1481 | 0.06114 → 0.06108 |
| South Atlantic | 0.2484 → 0.2380 | 0.05009 → 0.04969 |
| South Pacific | 0.0609 → 0.0540 | 0.04572 → 0.04583 |
| Southern Indian Ocean | -0.2165 → -0.2127 | 0.04740 → 0.04684 |

For example North Atlantic correlation slightly worsens and North Pacific slightly improves. Hemispheric mean correlations remain weak/negative (north −0.0364 → −0.0354; south −0.5034 → −0.4974). Diffusion does not repair the missing long-term warming or establish improved anomaly persistence. The series permit inspection of persistence, but no significance or decorrelation-timescale claim is made. The saved ERA5 summary also provides the existing January 1981 onward sensitivity (550 months), without claiming complete spin-up.

Figures: [native H with mapping detail](fixed_H_native.png), [May 1980 five-field comparison](diffusion_comparison_1980-05.png), [shared-scale temporal standard deviations](controlled_temporal_variability.png), [regional series](controlled_regional_series.png), [hemispheric series](controlled_hemispheric_series.png). Directly comparable SST fields and temporal-SD panels share colour limits. Difference panels use separate symmetric limits.

## Cesium display and checks

The default historical viewer now has five monthly SST layers (with diffusion, baseline, ERA5, with−ERA5, with−baseline) and one static H layer. 128737 occupied 0.5° display cells include H-only coastal tiles; SST remains missing wherever its three-way common support is absent. 574 states include January initialization and 573 integrated months. Monthly arrays total 1477900760 bytes; the one-time static H array is 514948 bytes. These are display products only; scientific fields retain native 0.25° resolution.

The three direct SST layers use one fixed shared sampled colour population over all months; each difference group has its own fixed symmetric limits. Static H uses its full finite population and a sequential scale in metres. The manifest discloses percentile sampling and all source hashes. Independent coordinate selections verified 480 SST aggregates (maximum error 4.45e-16 K) and 48 H aggregates (zero error). Float32 display error is at most 4.77e-7 K and 7.15e-6 m respectively. See [display audit](display_export_report.json) and [H audit](static_H_audit.json).

Actual browser inspection at localhost:5173 confirmed a rendered globe and static H colour structure, six-way layer switching, retained May 1980 selection, shared SST limits, separate effect/difference limits, tooltip coordinates/values/units, static H provenance without a state timestamp, disabled static playback, and restoration of the same month when returning to SST. Previous/next, timeline scrubbing to the last frame, speed selection, play/pause state and percentile reset were exercised. The shared tab reports document.visibilityState=hidden, so visible-tab timed autoplay was not verified through the browser; deterministic playback tests pass.

Final local checks: 42 Python tests passed; Ruff lint and format checks passed; 26 frontend tests and the production build passed. GitHub [CI run 45902529284](https://github.com/PrKrD/ssta-model/actions/runs/45902529284) passed both Python 3.11/3.12 jobs and the frontend job after the push. The established Cesium large-bundle warning remains.

## Preservation, retirement and limits

[Preservation audit](preservation_audit.json) verified all seven original processed products, both ERA5 anomaly/climatology products and both full baseline NetCDF outputs against their saved SHA-256 values. Controlled comparison also requires identical geometry, state boundaries, masks, H and initial fields between model versions.

The completed 24-month 1979–1980 pilot, its verified precommit duplicate and its display JSON were explicitly identified and removed: 81486693 logical bytes (81.5 MB). All three paths and the obsolete production-build copy are absent. The synthetic frontend generator/routes and pilot-only exporter, configuration and tests were removed; useful generic rendering/playback tests remain. [Retirement audit](../../retired_demo_assets.json) records exact paths and sizes. This is file-size accounting, not a claim about net APFS free-space change while new outputs were being written.

Limitations: constant provisional κ; fixed climatological maximum-depth proxy; no advection or subduction/obduction; impermeable artificial tropical edges at the outer faces of the ±20° centred cells (±19.875°); native grid masks can omit narrow connections; polar-cap pooling is an explicit approximation and partially active exact-pole rows are unsupported. ERA5 monthly means are compared with model interval-end states under the existing calendar-label convention. Numerical verification establishes conservation and solve accuracy; it does not establish full physical realism or independent predictive skill. Generated outputs and display assets remain local and ignored; another checkout needs existing processed inputs and exports.
