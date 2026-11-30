# Historical circulation and advection investigations

These reports preserve the original findings, uncertainties and local evidence
paths. Relative documentation links were repaired after relocation; scientific
conclusions, source hashes, original execution paths and results were not revised.
The current model is described in the [process provenance](../../model_data_and_process_provenance.md)
and [architecture](../../architecture.md).

| Investigation | Scope and status |
|---|---|
| [Partner circulation audit](partner_circulation_audit.md) | Original supplied scripts/arrays; unresolved provenance and sign risks |
| [Circulation reconstruction](circulation_reconstruction.md) | Maximenko recovery, spherical diagnostics and support limitations |
| [EOF stress investigation](eof_wind_stress_investigation.md) | Tested regression hypotheses; does not establish mean-stress provenance |
| [ERA5 stress verification](era5_mean_stress_verification.md) | Later supplied source verification; resolves earlier reproduction questions |
| [Advection scheme comparison](advection_scheme_comparison.md) | Regional numerical method comparison, not the current combined baseline |
| [Global MUSCL pilot](global_muscl_advection_pilot.md) | Original two-year split-operator pilot and coverage limitations |
| [Visualisation/timestep review](global_advection_visualisation_and_timestep_review.md) | Pilot display, coupling refinement and storage evidence |

These methods remain executable through the unchanged experiment command names.
Some historical result cubes were retired by an earlier, separately documented
[history reset](../../experiment_reset_and_static_viewer.md). This reorganisation
deleted no results or code. Retained compact figures, metrics and execution
identities live in [experiment evidence](../experiment_evidence/README.md).

Historical references to `data/temp/` now resolve to `data/raw/partner_circulation/`;
imported stress fits formerly under `data/external/` now live under
`data/raw/atmosphere/`. Original report text/source paths remain historical
records. See the [current-location ledger](../../data_relocations.json).
