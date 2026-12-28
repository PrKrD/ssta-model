# Development guidance

- Respect the boundaries in [architecture](docs/architecture.md). Keep scientific
  logic independent of the frontend and any future API.
- Keep scripts thin and reusable calculations inside the Python package. Avoid
  duplicate workflows, speculative modules and unnecessary abstractions.
- Add dependencies only with a concrete justification. Prefer incremental,
  understandable changes and avoid unrelated edits.
- Preserve the geographically varying, temporally fixed late-winter mixed-layer
  depth framework unless explicitly instructed otherwise. Salinity is optional.
- Never invent scientific parameter values or dataset specifications. Document
  units, coordinates, masks, assumptions and physical sign conventions.
- Prioritise scientific correctness, numerical stability and reproducibility.
  Add or update relevant tests when implementing functionality, using analytical
  or controlled cases where possible.
- Keep generated data, diagnostics and results out of version control. Track
  experiment definitions and configurations; write generated outputs to `runs/`.

## macOS toolchain troubleshooting

Command Line Tools is installed on this Mac. Sandboxed commands have previously
reported misleading errors such as "invalid active developer path", missing
executables and unavailable npm. Before diagnosing missing software, retry the
failing command outside the sandbox through the normal approval process and
compare results. Do not recommend reinstalling tools based solely on a sandbox
failure.

## Documentation responsibilities

Before substantial work read [current state](PROJECT_STATE.md), then the
relevant topics in [scientific provenance](PROVENANCE.md). Follow the
[experiment index](docs/experiment_index.md) to applicable reports, source,
configurations and evidence. Consult immutable originals for historical
questions; routine onboarding does not require the entire archive.

- [README](README.md) is the overview, installation, usage and navigation entry.
- Replace superseded state with current scientific and engineering authority,
  latest completed milestone, decisions, limitations and roadmap.
- Maintain root provenance by topic when methods, data or assumptions change.
  Explain significant supersessions with dated amendments and evidence links.
- Add a concise index entry after each completed scientific experiment and
  important engineering or maintenance milestone. Keep detailed methodology,
  quantitative outcomes, rejected proposals, decisions, limitations and
  reproduction instructions in individual reports. Distinguish observation,
  inference, proposal and authorization. Minor engineering needs no research diary.
- Preserve exact archives and execution evidence. Account explicitly for
  authorized live-document hash transitions. Never rewrite historical manifests,
  substitute a redirect for historical bytes or bypass a mismatch.

## Deliberate scientific artifact retirement

Follow [the retention policy](docs/scientific_data_retention_policy.md). Permanently
retain compact scientific evidence,exact source/config/input identities,original
seals/receipts and required current/reference/observation/application dependencies.
Explicitly authorized reproducible bulk artifacts may be retired only after exact-
path dependency/recovery audit,pre-deletion SHA/size records and an immutable
executed retirement ledger. Rejection or a cache directory name alone is not
eligibility. No automatic cleanup or blanket ignore-missing/prefix exception.
Retirement-aware checks must still reject unexpected absence/modification and
protect required inputs. Preserve historical findings and exact document versions;
report retired-output status separately from fully retained scientific evidence.
