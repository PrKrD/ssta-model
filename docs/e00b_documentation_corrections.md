# E00b · Scientific wording and index corrections

29 December 2026 · **Outcome A**. This dated clarification supersedes
ambiguous wording, not results, in E00
`acb6b08c5ce67013e9280af46eac875158afb57b` and the cited historical
reports. [A14](a14_scientific_synthesis.md) remains the scientific synthesis.
No new physical assumption, computation, calibration or model run was needed.

## Corrections

1. **[Ekman heating](../PROVENANCE.md#atmosphere).** Read the background
   gradient in [A14 §3](a14_model_specification.md#3-weather-not-an-identified-innovation)
   as the prescribed ERA5 SST proxy, not a measured layer gradient or the
   prognostic anomaly. [Stress rotation](../src/ssta_model/analysis/circulation.py),
   [heating](../src/ssta_model/physics/ekman_mean_gradient.py) and
   [target reconstruction](../src/ssta_model/analysis/atmosphere_targets.py)
   distinguish equivalent heat flux from the tendency after division by
   heat capacity. Unsupported contributions do not shrink the active
   denominator. [A07](a07_air_sea_feedback.md) did not validate gradients.
2. **[Circulation](../PROVENANCE.md#circulation).** The legacy Maximenko/Niiler
   height derivatives are not the source of CNES-CLS22 velocities.
   [V01-E](v01e_modern_circulation.md) assessed the latter;
   [V01-G](v01g_expanded_cnes_transport.md) implemented expanded support.
   [V02-R](v02r_fixed_layer_baseline.md) and subsequent B/D/L transport
   references extend surface velocity through H, not a validated depth mean.
3. **[Numerical attenuation](../PROVENANCE.md#numerics).** “320 km translation”
   in [A14's component table](a14_scientific_synthesis.md#mechanisms-and-component-decisions)
   means wavelength, not travel. The [A04a definition](../configs/a04a.toml)
   gives 0.1 × 30 × 86,400 = 259,200 m east. The [finite-volume rows](a04a_numerical_attenuation.md)
   retain 0.429776 and 0.896404 at 40 and 20 km without physical diffusion.
   The separate point-sampled check gives 0.896733 at 20 km. Neither
   measures the fraction of the historical deficit caused by numerics.
4. **[Spectra](../PROVENANCE.md#t--memory-is-not-power).** In
   [A14 support T](a14_model_specification.md#4-support-and-sampling-index--f15),
   averaging before transformation means forming the selected spatial
   support, not collapsing all cells to one series. [A03](a03_spatial_temporal_variability.md),
   [V04-L](v04l_long_historical_reference.md) and [A12](a12_low_frequency.md)
   distinguish averaged local powers from power of the regional mean.
   The [estimator](../src/ssta_model/analysis/low_frequency.py) checks their
   difference against departure power. The matched slow band still has
   only two bins; a larger fraction need not mean greater absolute power.

## Editorial and preservation checks

The [index](experiment_index.md) keeps the 115 previous destinations and
statuses in order, including all 85 A14 genealogy reports, and adds one
maintenance entry. Corrected spacing, case names, units and denominators:
[V04-B](v04b_prescribed_subsurface.md) compares local variances with B0 on
sampled extratropical support, not gap closure; [J1](v04j_complete_flux_replay.md)
extremes are anomalies; [J2](v04j2_damping_sensitivity.md) reports deep
variance relative to observations. No scientific discrepancy was identified.

Verified the E00 receipt, manifest, sources, products and transitions before
editing. Both [original snapshots](archive/pre_e00/archive_manifest.json)
match their A14 Git objects. Historical reports, the coverage record, the
[legacy navigation page](model_data_and_process_provenance.md), the twenty
[A13 dispositions](a13_audit_register_closure.md) and both damping conventions
remain unchanged. Local `runs/e00b/` holds exact predecessor copies,
SHA-256 transitions, verification logs and publication evidence.
[Current state](../PROJECT_STATE.md#roadmap) places E01 next, not started.
