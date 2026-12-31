# Engineering evidence and ownership

**[E06 · engineering closed](e06_closure.md)** · [Measurements](e06_results.json)
· [Run the model](command_catalogue.md#historical-execution). M06 is next.
Twenty-two findings verified within scope; ENG-024 remains with V04-R.

**E01 closed, Outcome C (29 December 2026).** The owner accepted Astra Pro's
independent audit at its stated scope, not the software for broad changes.
All 23 findings were open: 2 High, 17 Medium, 4 Low. E01b-01 was sufficient;
no further general investigation is required. Neither invalid historical B/L
results nor permission to implement changes followed from the audit.

Read the unchanged [audit](e01_independent_audit.md), [evidence](e01_evidence.md)
and [original records](e01_original_findings.json). Their original filenames
and SHA-256 identities are in the [qualification report](e02a1_verification_hardening.md).
The original acceptance flag records engineering acceptance, not audit closure.

**[E05 closed](e05_storage.md).** [Policies and measurements](e05_results.json)
and [usage](command_catalogue.md#observation-collections). ENG-021–023 corrected
and verified for new products. Twenty-two verified within scope; only ENG-024
remains open (V04-R). Historical counts below describe their own milestones.

**E04 closed · [E04g-6c synthesis](e04g6c_closure.md).** [Maintained usage](command_catalogue.md#maintained-paired-year)
and [annual measurements](e04g6c_results.json). Scientific is the new annual
research default, not a replacement for historical journals. Nineteen verified
within scope; ENG-021–023 were deferred to E05 and ENG-024 with V04-R.

[E04g-6b](e04g6b_lightweight.md) compares nine solvers at two clocks.
[Measurements](e04g6b_results.json) include 13 continuous five-year paths.
Carry SX1 to sharp-input testing only; no scientific acceptance.

[E04g-6a](e04g6a_services.md) separates verification, scientific and
interactive services. [Measurements](e04g6a_results.json) include annual
costs, five-year comparisons and warm snapshot latency. No default change.

[E04g-5d](e04g5d_decade.md) compares five paired decade integrations
and fresh E04f timings. [Results](e04g5d_results.json) support D50
for future science, Q6 for daily sampling and D24 only for exploration.

[E04g-5c](e04g5c_splitting.md) isolates the daily frontal error.
[Matched measurements](e04g5c_results.json) support half-day CFL 0.50
for qualification, not adoption; 18 h policies are retired.

[E04g-5b](e04g5b_cfl.md) tests complete and fixed-control policies.
The [measurements](e04g5b_results.json) distinguish the daily winter
failure from transport acceleration. No default or finding status changed.

[E04g-5a](e04g5a_timestep.md) separates clock sensitivity, fixed donors
and isolated CFL tests. [Measurements](e04g5a_results.json) support
further investigation, not production changes or wider ENG-014 closure.

[E04g-4d](e04g4d_full_precision.md) closes computational precision work
at float64. [Factorial results](e04g4d_results.json) separate common
integration from unequal checkpoint services. ENG-014 scope unchanged.

[E04g-4c](e04g4c_simd.md) isolates compiler and SIMD experiments.
[Measurements](e04g4c_results.json) include generated instructions,
paired full-service years and independent conservation stops.

[E04g-4b](e04g4b_precision.md) measures mixed-precision transport and
thermal errors. [Results](e04g4b_results.json) distinguish experimental
trajectories from reference qualification.

[E04g-4a](e04g4a_memory.md) qualifies compact transport and exact diagnostics
against E04f. [Data](e04g4a_results.json) separate estimated reads from RSS.

[E04g-3](e04g3_implicit_solver.md) compares sparse direct, preconditioned and
inexact solves. Experimental results are not scientific histories.
See the [roadmap](../../PROJECT_STATE.md#roadmap) for joint lightweight qualification.

[E04g-2](e04g2_diagnostic_overhead.md) measures exact diagnostic reuse
and an optional reduced service. ENG-014 retains its full-service scope.

[E04g-1](e04g1_numerical_fidelity.md) adds read-only comparison evidence
to ENG-014, without changing its verification boundary or authorizing
reduced coverage. E05 storage options remain proposals.

**30 December 2026 · [E04f](e04f_integrated_qualification.md), Outcome A.**
Nineteen corrected and verified (001–015, 031–034), four open. The bounded pair is not historical replay.
See the [command catalogue](command_catalogue.md) and [migration ledger](e03c_source_transitions.json).
The table shows current ownership; the E01 records preserve original ownership.

## How to read and update the register

The [live register](engineering_findings.json) is an amendment layer. Resolve
each original JSON pointer and check its ID before inheriting the fields
listed in `inherited`. The original verification text is the minimum, not a
claim that it passed. Keep the original severity, numbering gaps and historical
exposure separate from prospective correction. Append dated evidence, scope,
risk, actions and reopening criteria; never overwrite the originals. Assign
new issues distinct IDs outside this snapshot. The table below projects title,
severity and proposed owner only; the JSON controls disposition.

**Open** means unresolved. **Investigating** records active work; **partially
mitigated** requires a named residual route. **Corrected pending verification**
does not authorize reliance. **Corrected and verified** applies only to the
tested scope. For ENG-001 apply the register's publication gate: the final
local receipt supplies the dated closing amendment for that exact commit,
without a second commit changing the tested SHA. Without matching evidence
retain pending status. Reopen on regression.

## Ownership and sequence

| ID | Severity | Owner | Original title |
|---|---|---|---|
| ENG-001 | High | E02a-1 | Published Python CI cannot collect the scientific suite |
| ENG-002 | High | E02a-1 | Python optimisation can remove scientific acceptance gates |
| ENG-003 | Medium | E02a-4 | The open end of a restart journal trusts its own file inventory |
| ENG-004 | Low | E02a-2 | The donor API accepts the placeholder month as the final donor sample |
| ENG-005 | Medium | E03d | Declared B settings and executed settings have separate owners |
| ENG-006 | Medium | E03d | The research runner depends on retained historical experiments and display-era caches |
| ENG-007 | Medium | E03d | Historical preparation and current access resolve different data roots |
| ENG-008 | Medium | E04b | The long driver repeatedly hashes the package and rebuilds the case order |
| ENG-009 | Low | E03c | Active guidance mixes historical viewer policies with current routes |
| ENG-010 | Medium | E02a-4 | No direct research runner fixture was found in the inspected portable tests |
| ENG-011 | Medium | E02a-3 | The packed step can return a different heat change from the one it reports |
| ENG-012 | Medium | E02a-3 | A higher-order step can close its heat budget with exchange attached to the wrong cells |
| ENG-013 | Medium | E02a-3 | Unused control values at outflow can conceal a stage extremum |
| ENG-014 | Medium | E04c | Research timings include overlapping diagnostics and repeated face work |
| ENG-015 | Medium | E02a-2 | The generic thermal path cannot tell missing required Ekman heating from unsupported heating |
| ENG-021 | Medium | E05 | The preview preparation key omits inputs used on a cold build |
| ENG-022 | Medium | E05 | Preview result verification can accept an incomplete file inventory |
| ENG-023 | Low | E05 | One control reuse path writes rounded values as float64 boundary states |
| ENG-024 | Medium | V04-R | The playback date can move ahead of the displayed field |
| ENG-031 | Medium | E02a-2 | The Ekman heating cache can accept unverified products |
| ENG-032 | Medium | E02a-2 | The V04-B Annual24 loader loses predictor and map labels |
| ENG-033 | Low | E02a-2 | Longitude chunk boundaries can split a parent during Annual24 preparation |
| ENG-034 | Medium | E02a-2 | Argo spectral records carry model endpoint times without observation times |

Follow the [roadmap](../../PROJECT_STATE.md#roadmap). The bounded pair now uses v3 incremental checks.
ENG-008 is verified for new headless runs; ENG-014 was reverified for native cell accounting and the direct monthly pair. E05 tests cache invalidation, inventory completeness and full-precision control lineage. Never promote legacy display fields to reference boundaries. E06 and
V04-R are separate gates. Apply E10 (reproducibility and failure containment)
and E11 (end-to-end scientific delivery) alongside [A14 E1–E9](../a14_engineering_handoff.md);
these are acceptance families, not milestones.
