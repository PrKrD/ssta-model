# Generated scientific outputs

All contents except this README are Git-ignored. The explicit
[history reset](../docs/experiment_reset_and_static_viewer.md) retired old historical,
pilot, interactive and benchmark outputs after verified evidence archival.
[Metrics, figures, provenance and deletion inventories](../docs/archive/experiment_evidence/README.md)
are permanent documentation. Raw and processed scientific inputs remain under
`data/`; they are never interactive-retention or cleanup candidates.

Current required regenerable products:

- `application_cache/preview/`: source-bound half-degree fixed inputs, overlap,
  projected diffusion and simulation-only monthly ERA5 display comparison.
- `application_cache/obduction/`: independently keyed strict-support coefficients.
- `application_cache/kernel/` or `advection_kernel_cache/`: compiled acceleration,
  regenerable from preserved C source; NumPy fallback remains available.
- `interactive_damping/<uuid>/`: new explicitly requested runs, with unique
  model/display products, completion status, parameters and current history epoch.

Static assets live separately under `frontend/public/data/static/` and can be
rebuilt with `python experiments/export_static_viewer.py`; no old run is required.
Static is permanent and never counts against interactive retention.

The API retains five disposable completed interactive runs, protects queued/active
work and responses in transit, and cleans failed partial model/display products
while retaining their request/error records. Protected scientific evidence is
normally excluded from automatic pruning; the intentional history reset was an
explicit separate retirement. Only current-epoch completions enter the catalogue
or compatible-result reuse. Old/protected UUID scans cannot restore retired history.

Research runners refuse existing output directories. Preserve configuration,
source/preprocessing hashes, code revision, solver/software versions, monthly
calendar labels and budgets for every deliberate experiment. Current previews
save only monthly states, never daily/intermediate MUSCL stages. Missing support
stays NaN. January 1979 is the observed initial state; February is the first
integrated month and interval-end timestamps remain explicit.

To reproduce legacy global pilots, first regenerate their prescribed historical
baseline with `python experiments/run_historical_surface_flux.py --config
configs/historical_surface_flux_bilinear_h.toml`. That costly research action is
not required for Static or new parameter-matched fast previews. See the reset
report and preserved original experiment reports for exact dependencies.

See the [repository directory/dependency guide](../docs/repository_structure.md)
for current path resolution, preservation rules and the historical report index.
