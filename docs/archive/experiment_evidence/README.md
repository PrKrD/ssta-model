# Preserved experiment evidence

This archive contains compact evidence from retired generated runs, not complete simulation cubes. Original source datasets and authoritative processed inputs remain outside this archive and unchanged. The [reset report](../../experiment_reset_and_static_viewer.md) explains interpretation, limits and regeneration.

The [archive manifest](archive_manifest.json) maps each original path to its verified archived copy and SHA-256. Identical evidence shares one file; use that manifest rather than assuming every original duplicate path still exists. Old reports are historical records, not current viewer instructions.

| Original group | Evidence records | Logical bytes before duplicate sharing |
|---|---:|---:|
| `runs/advection_MC_benchmarks` | 1 | 13,181 |
| `runs/advection_scheme_comparison` | 77 | 4,260,341 |
| `runs/advection_scheme_comparison_development` | 18 | 1,149,078 |
| `runs/archived_historical_sensitivity` | 65 | 14,240,876 |
| `runs/circulation_physical_sensitivity_audit` | 9 | 2,955,789 |
| `runs/circulation_reconstruction` | 12 | 2,922,760 |
| `runs/eof_wind_stress_investigation` | 7 | 2,842,163 |
| `runs/era5_mean_stress_verification` | 6 | 1,271,117 |
| `runs/frontend_layout` | 89 | 13,686,001 |
| `runs/global_advection_timestep_review` | 86 | 7,186,829 |
| `runs/global_muscl_advection_pilot` | 49 | 2,757,592 |
| `runs/h_era5_bilinear_candidate` | 8 | 1,848,475 |
| `runs/h_rebuild_comparison` | 8 | 1,479,861 |
| `runs/historical_retirement` | 13 | 2,209,337 |
| `runs/historical_surface_flux_bilinear_h` | 38 | 9,327,643 |
| `runs/interactive_damping` | 44 | 733,416 |
| `runs/interactive_sst_preview` | 16 | 2,293,860 |
| `runs/mean_circulation_preparation` | 7 | 1,872,589 |
| `runs/obduction_only_validation` | 16 | 3,226,485 |
| `runs/partner_circulation_audit` | 9 | 1,886,788 |
| `runs/repository_cleanup` | 12 | 3,252,002 |
| `runs/sst_performance_study` | 19 | 249,323 |
| `frontend/public` | 1 | 1,237 |

See [storage decisions](storage_inventory.md), [before](storage_inventory_before.json), [after](storage_inventory_after.json), [deletion manifest](deletion_manifest.json), [discarded numerical hashes](retired_numerical_product_hashes.json), [source checks](pre_cleanup_checks.json), and [one-month smoke budgets](reset_smoke.json).

The archive intentionally keeps scientific figures and validation screenshots even when generated arrays have been retired. Old absolute local paths in original JSON are provenance, not active dependencies. Reproduction commands may first require regenerating the saved historical baseline; no new scientific model parameters are inferred from these archived outputs.
