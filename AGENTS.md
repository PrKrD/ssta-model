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

## Research provenance maintenance

Before substantial research work, read [PROJECT_STATE.md](PROJECT_STATE.md) and
[the cumulative research provenance](docs/model_data_and_process_provenance.md).
Update both incrementally when completing every experiment or material
methodological change; the experiment is not fully documented until both reflect
its findings and decisions. The provenance document is the principal cumulative
research-history/methodology record for the master's dissertation. Record
scientific reasoning, significant user decisions, negative results, limitations,
acceptance/rejection/deferral and authoritative evidence. Use dated corrections or
explained superseding decisions rather than silently revising historical findings;
keep original execution evidence immutable. Account explicitly for authorized
live-document hash changes; never rewrite historical manifests or ignore mismatches.
Distinguish results, hypotheses, proposals and authorization. Minor engineering
without scientific relevance may use a brief note or Git history instead of
adding routine provenance noise.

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
