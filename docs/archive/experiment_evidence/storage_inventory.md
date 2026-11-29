# Storage inventory and dependency decisions

Logical file bytes; inventory includes link sizes without following link targets. All old generated directories below were retired after verified evidence archival.

| Path | Bytes | Classification and dependency decision |
|---|---:|---|
| `runs/advection_MC_benchmarks` | 25,676 | Regenerable experimental output; compact evidence archived; source definitions retained. |
| `runs/advection_kernel_cache` | 16,835 | Regenerable benchmark/cache; current application builds its own source-bound caches. |
| `runs/advection_scheme_comparison` | 16,274,582 | Regenerable experimental output; compact evidence archived; source definitions retained. |
| `runs/advection_scheme_comparison_development` | 4,506,481 | Regenerable experimental output; compact evidence archived; source definitions retained. |
| `runs/archived_historical_sensitivity` | 14,240,876 | Regenerable experimental output; compact evidence archived; source definitions retained. |
| `runs/circulation_physical_sensitivity_audit` | 40,428,164 | Regenerable experimental output; compact evidence archived; source definitions retained. |
| `runs/circulation_reconstruction` | 121,991,266 | Regenerable experimental output; compact evidence archived; source definitions retained. |
| `runs/eof_wind_stress_investigation` | 123,865,195 | Regenerable experimental output; compact evidence archived; source definitions retained. |
| `runs/era5_mean_stress_verification` | 58,914,337 | Regenerable experimental output; compact evidence archived; source definitions retained. |
| `runs/frontend_layout` | 263,443,074 | Disposable browser profiles/dependencies plus archived validation screenshots; no application runtime dependency. |
| `runs/global_advection_timestep_review` | 398,427,486 | Regenerable experimental output; compact evidence archived; source definitions retained. |
| `runs/global_muscl_advection_pilot` | 163,155,450 | Regenerable experimental output; compact evidence archived; source definitions retained. |
| `runs/global_muscl_advection_pilot_preflight` | 172,441 | Regenerable experimental output; compact evidence archived; source definitions retained. |
| `runs/h_era5_bilinear_candidate` | 1,848,475 | Regenerable experimental output; compact evidence archived; source definitions retained. |
| `runs/h_rebuild_comparison` | 1,479,861 | Regenerable experimental output; compact evidence archived; source definitions retained. |
| `runs/historical_retirement` | 5,640,659 | Regenerable experimental output; compact evidence archived; source definitions retained. |
| `runs/historical_surface_flux_bilinear_h` | 892,174,177 | Regenerable scientific result; legacy inflow prerequisite explicitly documented; no current preview or Static dependency. |
| `runs/interactive_damping` | 531,637,298 | Retired generated interactive results, including protected evidence runs; current epoch prevents rediscovery. |
| `runs/interactive_sst_preview` | 67,724,360 | Old validation/cache outputs; evidence archived; current application cache rebuilt independently. |
| `runs/mean_circulation_preparation` | 1,872,589 | Regenerable experimental output; compact evidence archived; source definitions retained. |
| `runs/obduction_only_validation` | 8,915,413 | Old validation/cache outputs; evidence archived; current application cache rebuilt independently. |
| `runs/partner_circulation_audit` | 1,911,036 | Regenerable experimental output; compact evidence archived; source definitions retained. |
| `runs/repository_cleanup` | 7,261,361 | Regenerable experimental output; compact evidence archived; source definitions retained. |
| `runs/sst_performance_study` | 174,661,448 | Regenerable benchmark/cache; current application builds its own source-bound caches. |
| `frontend/public/data/era5_comparison` | 611,469,748 | Obsolete display assets; exact geometry reconstructed and compared before deletion; source H retained. |

Protected inputs: all 38 files with their before/after verified hashes are listed in [the before inventory](storage_inventory_before.json). These include raw MLD, partner files, observed/prepared ERA5, PC/regression products, all selected/original H/masks and the authoritative circulation. Scientific code/configurations/tests and documents were preserved. No source path is a deletion candidate.

## Required products after cleanup

| Path | Bytes | Classification |
|---|---:|---|
| `runs/application_cache` | 71,141,298 | Required regenerable application/static asset, not retired experiment history |
| `frontend/public/data/static` | 19,313,748 | Required regenerable application/static asset, not retired experiment history |

## Other preserved classes

| Class | Location / decision |
|---|---|
| Scientific code, configurations and tests | Tracked source at pre-reset revision `5533485`; numerical kernels preserved. New changes are application/export boundaries, diagnostics and explicit legacy-prerequisite reporting. |
| Frontend and optional API | Required application source, retained and updated. Existing Cesium geometry reconstructed exactly from retained H; no model outputs required. |
| Scientific source / processed input | All `data/raw`, `data/temp`, `data/processed` files retained with the 38-file hash inventory. Existing older-workspace raw sources untouched. |
| Scientific reports and figures | Reports retained; essential generated evidence copied and hash-verified before old output deletion. |
| Installed tooling | Python environment and frontend dependencies retained. They are necessary tooling, not experimental history. |
| Production build | `frontend/dist` is regenerated by Vite; ordinary build-directory replacement is excluded from retired-run byte accounting. |
