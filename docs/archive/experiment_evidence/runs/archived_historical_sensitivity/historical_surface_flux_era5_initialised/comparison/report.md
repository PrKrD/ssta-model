# ERA5 retrospective SST comparison

Implementation commit: `e13568a749c3a960269cc762f5a7695a9d5d6fff`. Run provenance retains the execution-time source hashes and precommit working-tree status.

Supplied SST: January 1940–October 2026; retained common monthly anomalies January 1979–October 2026. Separate calendar-month climatologies use 1979–2025, 47 complete years. Native source/model coordinates match exactly at 0.25°. No detrending, smoothing, amplitude fitting or new ocean/ice mask. Original source remains unchanged.

January 1979 ERA5 SSTA initializes the model at the 1 February start boundary. February 1979–October 2026 supplies 573 backward-Euler integrations; 574 states are displayed including initialized January. January is excluded from skill. Later observations never enter the dynamics. Existing forcing, fixed H, rho=1025, cp=3990 and gamma=16.072239642825945 are unchanged.

## Hemispheric results (573 integrated months)

| Metric | North | South |
| --- | ---: | ---: |
| Mean monthly unweighted spatial pattern correlation | 0.283399 | 0.254294 |
| RMS of monthly area-weighted RMSE, K | 0.77795 | 0.569013 |
| Mean monthly area-weighted bias, K | -0.0163063 | -0.00601234 |
| Temporal correlation of hemispheric mean series | -0.0363882 | -0.503412 |
| Integrated model minimum, K | -3.4566 | -3.59912 |
| Integrated model maximum, K | 4.31007 | 2.41446 |
| ERA5 minimum on compared ocean, K | -13.7331 | -6.43008 |
| ERA5 maximum on compared ocean, K | 14.2629 | 8.55615 |

Active initialized model cells: north 232,211, south 274,670; combined 506,881. 2,230 additional original model cells remain missing because January ERA5 SST is unavailable. Including the initial field, the full displayed model range is −4.02656 to +4.52495 K; integrated states range −3.59912 to +4.31007 K.

## Sensitivity after the first 24 calendar months

January 1981–October 2026 has 550 months. The initial January was already excluded, so this removes 23 integrated months. This is an arbitrary sensitivity and does not prove complete spin-up.

| Metric | North | South |
| --- | ---: | ---: |
| Mean monthly unweighted spatial pattern correlation | 0.279932 | 0.246138 |
| RMS of monthly area-weighted RMSE, K | 0.781639 | 0.572974 |
| Mean monthly area-weighted bias, K | -0.0286802 | -0.00888182 |
| Temporal correlation of hemispheric mean series | -0.198183 | -0.531518 |

## Regional evolution

| Region | Temporal r (all / sensitivity) | Model / ERA5 temporal SD ratio (all) |
| --- | ---: | ---: |
| North Atlantic | 0.0044 / -0.0978 | 0.1830 |
| North Pacific | 0.1474 / 0.1189 | 0.1604 |
| South Atlantic | 0.2484 / 0.2370 | 0.2243 |
| South Pacific | 0.0609 / 0.0790 | 0.2311 |
| Southern Indian Ocean | -0.2165 / -0.2019 | 0.2269 |

Region bounds and statistic definitions are in [summary.json](summary.json). Regional series retain the warming signal; the ratios include both trend and other variability. The model reproduces some broad spatial structure (positive average pattern correlations), but regional mean evolution is weakly reproduced and substantially smaller in magnitude. The South Atlantic has the strongest of these regional mean correlations (about 0.25), North Atlantic is near zero, and Southern Indian Ocean is negative.

Small full-record mean biases partly reflect centring against the long reference climatology; they do not demonstrate correct temporal evolution.

ERA5 shows sustained late-record hemispheric warming that the model does not reproduce: model means relax toward near zero while reference means rise. Native variability is much weaker in the model, particularly relative to the stronger ERA5 frontal variability visible near western boundary-current regions and the South Atlantic. This is consistent with the limited turbulent-forcing proxy, damping/fixed-depth assumptions and omitted processes, but does not isolate a single missing physical mechanism. No parameters were tuned to improve agreement.

## Source extrema and numerical checks

Large ERA5 extrema were checked directly against the uploaded source SST and independently recalculated 47-year monthly climatology. All four hemisphere extrema satisfied source SST minus climatology exactly (0 K discrepancy). Northern extremes include July 2016 at 53°N/141.25°E (−13.7331 K) and August 2025 at 66.5°N/72°E (+14.2629 K). These coastal/estuarine or ice-influenced locations warrant source-quality and representativeness follow-up; extremes were neither capped nor excluded cosmetically. See [source checks](source_extreme_checks.json).

Maximum unrounded discrete heat-budget residual: 5.95323e−13 W m⁻². No non-finite active model state appeared. Independent 573-step recurrences at 64 cells per hemisphere agreed with final saved SST within 1.67e−8 K. January initial values match ERA5 exactly. Source hashes prove the original seven processed inputs and prior pilot remain unchanged. See [numerical audit](independent_numerical_audit.json). Initial boundary metadata assignment was audited without changing scientific values; see [boundary audit](initial_boundary_audit.json).

Simulation runtime: 65.152 seconds. NetCDF sizes: north 433,789,946 bytes; south 504,662,694 bytes.

## Display and figures

0.5° display: 128,381 occupied cells, 574 calendar states, three selectable datasets on one timeline. Native common finite-ocean areas weight both fields; difference is Model−ERA5 on identical support. Empty tiles/values remain missing. 288 independent coordinate-based aggregate checks had maximum error 2.22e-16 K. Monthly binary data total 884,288,328 bytes, with a 17,281,833-byte manifest; the browser caches at most three months. Display colour percentiles are sampled approximations; source/tooltip values are not adjusted. See [export report](display_export_report.json).

Browser inspection verified real three-layer rendering, May 1980 month preservation on switching, identical model/ERA5 limits (±1.178 K), separate difference limits (±1.459 K), end-of-record scrubbing, 0.5° tooltips, and pilot/demo links. The integrated browser reported the tab hidden, so automatic advancement was suspended as designed; playback timing and visibility behaviour are covered by the automated tests rather than claimed as visually timed.

42 Python tests, 32 frontend tests, Ruff checks and production build passed. The generated scientific files and display assets remain ignored by Git.

- [Native three-panel May 1980 map](maps_1980-05.png)
- [Hemispheric anomaly means](hemispheric_means.png)
- [Native temporal standard deviation maps](temporal_variability.png)
- [Monthly spatial pattern correlation](pattern_correlation.png)
- [Regional anomaly series](regional_time_series.png)

This is retrospective comparison of ERA5-related inputs and references, not independent forecast validation. Monthly model boundary states are compared by calendar label with ERA5 monthly means; this approximation, shared data origins, initial-condition effects, provisional damping, raw turbulent forcing overlap, fixed H and omitted physics constrain interpretation.

Launch: from frontend/, run npm run dev; default loads the generated comparison. Navigation preserves access to the previous pilot and synthetic demo. Reproduce stages using experiments/compare_era5_sst.py as documented in docs/era5_comparison.md.
