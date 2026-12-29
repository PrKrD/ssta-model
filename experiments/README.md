# Historical, analysis and qualification commands

For maintained execution see the [command catalogue](../docs/engineering/command_catalogue.md).
These scripts include reproduction-only commands, not a sequence to run.
Setup, verification and analysis can write files; original paths and seals may
be required. A retained definition does not imply that retired outputs exist.

Reusable scientific calculations live in `ssta_model`. Check the owning report before selecting inputs.

## Current Static viewer and retired experiments

Build fixed fields without integrating any model:

```sh
python experiments/export_static_viewer.py
```

Static needs retained processed H and circulation, not historical SST results.
The [history reset](../docs/experiment_reset_and_static_viewer.md) retired old
generated cubes and display exports; [compact evidence](../docs/archive/experiment_evidence/README.md)
is permanent. The default historical configuration remains
[bilinear H with diffusion](../configs/historical_surface_flux_bilinear_h.toml).
The following commands intentionally regenerate retired scientific outputs;
**they are not viewer launch steps**:

```sh
python experiments/run_historical_surface_flux.py --config configs/historical_surface_flux_bilinear_h.toml
python experiments/export_historical_viewer.py
```

Regenerate that baseline before legacy prescribed-inflow global pilots,
regional comparisons or native performance/reference validation. Current fast
previews calculate matched controls directly and need none of these results.

To reproduce a scientific integration deliberately, choose a new output directory
in a copy of the tracked configuration, then run:

```sh
OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 python experiments/run_historical_surface_flux.py --config PATH
```

The runner refuses existing outputs. Test with pytest/Ruff and a short
actual-data solve before a long integration. Thread settings avoid BLAS overhead;
physics, conservation and solver tolerances stay in the scientific package.

## Optional global-grid advection pilot

`run_global_muscl_pilot.py` uses the tracked two-year definition to run a matched
control, MUSCL–MC/SSP-RK2 and reversed monthly splitting, with existing prepared
circulation and saved baseline inflow. `analyse_global_muscl_pilot.py` reads the
completed monthly outputs. Both default to the ignored
`runs/global_muscl_advection_pilot/`; existing runs are never overwritten.
The default historical model and current viewer remain unchanged. See the
[coverage, boundaries and numerical limitations](../docs/archive/investigations/global_muscl_advection_pilot.md)
before considering a longer experiment.

## Archived sensitivity workflows

Original containing-cell H with and without diffusion are retired from local
native storage and the active viewer. Their configurations and all numerical
implementations remain reproducible. Summaries, model–ERA5 metrics, monthly CSVs,
provenance and unique scientific figures are archived permanently under
`docs/archive/experiment_evidence/runs/archived_historical_sensitivity/`. [Recorded conclusions](../docs/historical_retirement.md)
explain their limitations. Short completed check outputs were also retired after
preserving validation records.

`compare_bilinear_h.py --stage analyse` requires reproduced A/B/C native runs.
`compare_diffusion.py --stage analyse` requires reproduced A/B. Their `export`
stages produce only archived old-format assets under
`runs/archived_historical_sensitivity/`, never the current viewer. The original
`compare_era5_sst.py` retains its explicitly invoked preparation/run/analysis stages
for reproducing the no-diffusion reference. These are archived research commands,
not prerequisites for the current application. Original-H processed inputs remain
required by runtime validation and those configurations.

## Input/H preparation (not run for viewing)

`finalise_h_candidate.py` prepares ERA5-targeted bilinear H from the original MLD
source with limited baseline polar retention. `rebuild_h_field.py` prepares the
old-mask comparison and static diagnostics. Both are separate from integration;
see [candidate provenance](../docs/h_era5_candidate.md) and
[H reconstruction](../docs/h_rebuild.md). Existing processed H/mask comparison
products, original raw MLD and ERA5 SST are preserved. Do not recalculate H,
climatology, forcing regressions or damping simply to regenerate the viewer.

See the [repository directory/dependency guide](../docs/repository_structure.md)
for current path resolution, preservation rules and the historical report index.
