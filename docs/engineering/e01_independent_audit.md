# E01c · Independent scientific software and engineering audit

**Hybrid Statistical-Dynamical Modelling of Global Sea Surface Temperature Anomalies**  
29 December 2026 · Consolidated audit following E01b-01 · Engineering acceptance withheld  
[PrKrD/ssta-model at the reviewed revision](https://github.com/PrKrD/ssta-model/tree/801b2a583727659a90fa37abe21498c1a0449222)  
`main` resolved to `801b2a583727659a90fa37abe21498c1a0449222`, the expected E00b commit.

## 1. Decision for the researcher

**Outcome C. Investigate bounded correctness and reproducibility issues before broad optimisation or restructuring.** The independent audit is complete at the stated scope. No engineering change, performance claim, historical replay or long-run launch is approved. The next useful work is a separately authorised E02a qualification step.

The returned evidence confirms the target revision and identifies a viable starting point for small tests. I checked the additional source paths, compared the historical operator directly with the published implementations, and reconciled the missing files with the retention record. None of the 23 open issues was resolved by a repair or disproved. The two high-priority failures still block an unconditional baseline. I found no evidence that either invalidated a published trajectory.

**Three decisions follow from the local evidence.**

- Preserve separate historical and corrected cases. The supplied masked-advection source hash matches both the B and L publications. In 32 synthetic configurations the explicit legacy path reproduced the published traces, tendencies and one-step arrays exactly. The corrected path suppressed the exposed dry-wall response. This supports a reference fixture, without certifying a full historical execution.
- Treat the four missing native L files as consistent with M03. Do not start a native L restart or substitute compact outputs. The independent evidence needed for a read-only compact analysis is different.
- Plan for the measured 16 GiB Apple M1 and about 206 GB free at collection. A four-member paired full-output design would require 409.34 GB uncompressed before spin-up and temporary files. Prototype a selective output policy and measure actual disk use before committing to a production workload.

Keep the fixed-layer model and its deliberately separate comparison routes. The main scientific risk is that a new driver could run a different experiment while passing the old heat checks. In a tiny test, moving an exchange rate one cell changed which water cooled, yet both runs closed their heat budgets to about one part in 10¹⁵. In a second test, the advection routine reported virtually zero change but returned an integer array that had lost the entire anomaly. Current B initialisation uses floating-point state, and the E3 selector recomputes the exchange. These examples expose reusable interfaces. **I found no evidence that either error affected the published B or L trajectories.**

The immediate failure is visible on GitHub. [CI run 52370040505](https://github.com/PrKrD/ssta-model/actions/runs/52370040505) stopped Python 3.11 during collection. Both Python jobs logged missing Matplotlib and GSW. The 3.12 job was cancelled. The frontend built and all 77 tests passed. A second issue affects the evidence itself. A reader rejected a deliberately invalid CFL of 0.5 in ordinary Python and returned it under optimised compilation. Some scientific checks use removable assertions. A third affects future restart. A malformed last journal receipt could omit its state entry and still pass the prefix verifier. Published histories have additional independent seals.

**Recommended order under separate authorisation**

1. Authenticate one eligible local case and build. Restore Python test collection and make verification survive interpreter flags. Keep the unmodified reference tree.
2. Freeze separate historical and corrected cases. Drive a tiny fixture through the real monthly runner, writer, receipt and reload path. Test invalid inputs as carefully as expected answers.
3. Profile those identifiable paths only after the reference is trustworthy. Measure end-to-end costs, observers, storage and restart together. Existing C acceleration and implicit-system reuse are worth retaining.
4. Extract a shared scientific runner behind the existing commands. Do this one case at a time. Restore playback from sealed products after E06, before V05. A compact historical reader can be useful even when a native trajectory is unavailable.

The evidence does not justify a rewrite, a hardware purchase or tuning away the scientific deficit. The protected variable is the anomaly of potential temperature at 0 dbar averaged through the local fixed winter depth, in kelvin. The supported inference concerns sampled extratropical waters. A14 reports B0 local variance of 0.042920 K² against 0.181189 K² on the matched Argo support. The stored numbers give 23.69% variance retention and 48.67% on the SD scale. A faster code path must preserve the deficit if it is faithfully reproducing that experiment. This is a retrospective test with shared inputs, with no established global prediction skill.

### Reading this audit

Use **E01c-findings.json** for the 23 open records, exact paths, functions, line ranges, confidence, consequences, alternatives, migration risks and proposed tests. **E01c-evidence.md** gives the implementation trace, audit limits, independently checked examples and supporting inventory. **E01c-diagnostics.zip** contains the small reproducible probes, their observed output, and a per-file index with the static dependency graph. The returned E01b-01 evidence is reconciled in section 7 of the appendix. Line references use E00b unless a historical revision or local evidence line is specified. Short module paths below start under `src/ssta_model/`.

| Evidence class | What was established |
|---|---|
| Direct GitHub inspection | Default branch, commit and history, CI jobs and logs, targeted source and tests, project documents, configs, archived snapshots and compressed M02 registries. |
| Structural examination | The 1,367 listed paths include all 814 initially retrieved. I retrieved 37 more from GitHub. All 720 disclosed paths outside docs and 131 within docs have byte records. Syntax trees cover 253 package, 209 experiment and 121 test files. The owner-side total was 1,419, including 52 omitted names. Review depth varies by file. |
| Independent execution | Small isolated operator calculations, extracted production functions with synthetic inputs, deliberately malformed temporary evidence, document and ledger checks. Audit Python 3.12.16, NumPy 2.3.5 and SciPy 1.17.0. NumPy is outside the declared 1.x range. Repeat numerical checks inside the supported environment before qualification. |
| Owner-local evidence | E01b-01 reports matching main and no tracked modifications. It provides machine and package metadata, a bounded file inventory, timings and selected receipts. I compared the returned information with GitHub source and recorded results. The owner-side checks did not authenticate installed binaries, retained array contents or external media. |
| Historical reports | Timing, published trajectories and storage observations below are attributed to their records. Reported values were not remeasured. No integration, profiling campaign, C build, dependency installation, production change or application launch occurred in this audit. |

## 2. What the repository actually runs

### Current organisation

The checkout combines a Python package, many reproducibility scripts and a separate application. Hatchling builds `src/ssta_model`. Python ≥3.11, NumPy ≥1.26 and <2, SciPy ≥1.14 and <2, xarray ≥2024.10 and netCDF4 ≥1.6.5 and <2 form the base. FastAPI and Uvicorn, Matplotlib, and GSW 3.6.19 have separate extras. The TypeScript application uses Node ≥22, Vite and Cesium. The frontend has its own build and test workflow. A wheel alone does not provide repository-relative configurations, ignored input history or the scientific CLI tree. POSIX locking and the current C loader further constrain the research route.

| Area | Present responsibility and review judgement |
|---|---|
| `configs/`, root state, `docs/` | Experiment definitions, source maps, current authority and preserved evidence. Keep historical configurations and reports immutable. The effective settings of a run need their own record. |
| `data/raw`, `data/processed`, `runs/` | Original and derived science, pinned products, analysis stages, caches, audit evidence and disposable experiments. Most bytes live outside Git. Only the guidance files were available for the data and run roots. |
| `physics/`, `forcing/`, `core/` | Array operations, thermal graph, masked MUSCL and C RHS, forcing, split composition and solver. Physics has a clean dependency direction in the sampled graph. Some older core drivers also read data. |
| `data/`, top-level Python modules, `analysis/` | Input processing, experimental setup, runtime, provenance, analysis, publication and plotting overlap. The name “preview” also covers geometry used by research. |
| `experiments/`, `tests/` | Thin B and L CLI dispatchers coexist with substantial audit/reproduction scripts. Preserve reproducible independent diagnostics. Most test coverage observed was below the full orchestration boundary. |
| `api.py`, interactive and pinned adapters, `frontend/` | A local job service, protected/disposable file policies and playback. The app does not directly import or implement the Python numerical model. |

### Current dependencies and scientific time

Arrows show data or control reaching the consumer. Research and preview reuse several operators but have separate schedules.

```mermaid
flowchart TD
    Raw["Raw sources and M04 registry"] --> Inputs["H, masks, circulation and forcing maps"]
    Inputs --> Base["Preview cache and projected thermal graph"]
    Static["Static assets"] --> Base
    Base --> Context["Historical context"]
    Old["Pinned baseline, S01 and B archive"] --> Context
    Context --> Grid["V01-G selects CNES and E3"]
    Grid --> R["B, D and L research drivers"]
    Maps["Annual24 or realised sources"] --> R
    R --> Control["Monthly thermal control"]
    Control --> Full["Full monthly CN and ABA runner"]
    R --> Full
    Full --> K["Advection, exchange and diffusion"]
    Full --> W["States, process ledgers and receipts"]
    W --> O["Verified mapping and offline statistics"]
    Base --> P["Legacy preview runner"]
    API["Local API and child worker"] --> P
    P --> K
    P --> F["Display files"]
    Pins["Protected replay packages"] --> F
    F --> UI["Cesium viewer"]
    Static --> UI
```

**Research chain.** `experiments/run_v04b_prescribed_subsurface.py:9–46` selects preparation, production or offline work. `prescribed_subsurface_experiment.production:377–516` calls `expanded_annual_forcing.setup:434–440`. This reaches `historical_transport.load_context:82–156`, `expanded_cnes_transport.runtime:52–56` and `data/circulation_selection.select_circulation:59–158`. The latter authenticates selected files, checks native and parent support, rebuilds signed exchanges and compares the stored arrays. A zero-start thermal control advances first. Its two completed endpoints supply both B0 and B1 at RK stage times. D uses the same dates with realised atmospheric targets and the corresponding donor choices. L has its own journal and a 479-interval clock.

**Where physics meets configuration.** `fixed_layer_baseline.MonthlyRunner:220–280` obtains parameters through `baseline_sst.configuration:35–72`, creates a numerical-convergence stepper and monitor, then wraps the masked grid with a cell probe. The runner explicitly selects CN, 1e−14 and c2. B passes half-day and quarter-day settings explicitly. A bare runner defaults to one day. The old baseline's own three-day parameter does not override the B call. Recording the B TOML is insufficient to prove what was executed. Likewise, current E3 construction uses wet connectivity. The historical branch is available through explicit legacy construction. A02c demonstrates separate old and corrected grids in `analysis/connectivity_pair.py:102–149`. The existence of a legacy constructor does not make a modern B command a historical replay.

**What deserves preservation.** `core/higher_order_coupling.py:16–118,139–290` computes an actual month, splits it into equal pieces and keeps both operators on the original physical clock. The matched boundary is an arithmetic face average followed by time interpolation. The A step applies the shared-face flux with divergence correction, the B step includes dilution by net upward inflow. In one state, with outward divergence D = B↑ − B↓, the two non-flux terms combine as

$$
DT + B_{\uparrow}(T_b-T) = B_{\uparrow}T_b-B_{\downarrow}T.
$$

This is why a second downward sink would double-count heat loss. Actual split states differ, so the signed mismatch stays in the ledger. The model retains the full upward sink even where incoming donor coverage is missing. Control has no advection or paired exchange. Unsupported active fringe water continues to receive thermal evolution. Diffusion couples active thermal neighbours independently of the transport core.

**Source review of structure.** The 253 package Python files have 99,165 lines. Static imports give 1,231 distinct direct module edges in module bodies and no multi-module cycle there. Including nested imports gives 1,409 edges and ten multi-module strongly connected groups, the largest containing 15 modules. These are potential dependencies, not proof of an import-time failure. The L driver reaches 100 other modules by top-level edges alone. The high-order coupling core reaches five. `artifact_retirement.verify_v04l_inputs:120–163` imports the annual setup, while preparation reaches retirement helpers through `data/original_sources.py:6–26`. Keep low-level path and digest primitives free of experiment imports.

The 386-line `MonthlyRunner.month:282–667` combines calculation, observation, failure handling and output. `interactive_preview.run_preview:354–813` and `atmospheric_forcing_characterization.process:114–716` are other high-cost places to understand a change. The latter is offline. Of the 209 experiment scripts scanned, 38 exceed 200 lines. This qualifies the “scripts are thin” guidance in `experiments/README.md:3–4`. Exact syntax-tree matching of package function bodies of at least 15 lines found a duplicate 22-line plotting helper in `analysis/diffusion_comparison.py:157–178` and `analysis/era5_comparison.py:282–303`. Leave it until touched. The consequential repetition is semantic, especially the different B, L and annual provider checks, phase loops, controls and receipt rules. No deletion follows from lack of an import. CLI, dynamically selected and historical code may have no static caller.

## 3. Finding register and priorities

All 23 records are open. Two have high severity, 17 medium and four low. The numbering reserves separate ranges for numerical, viewer and data findings. Severity measures the consequence within the evidenced scope. High means a validation prerequisite fails or can be disabled. Medium indicates material exposure under identifiable conditions. Low describes a constrained route or guidance problem. No current evidence establishes corruption of sealed science.

| ID | Priority | Finding and handling |
|---|---|---|
| ENG-001 | High | Restore clean Python collection for both versions before trusting a test baseline. |
| ENG-002 | High | Refuse optimised verification or enforce unconditional validation. A synthetic bad CFL escaped the reader. |
| ENG-003 | Medium | Derive restart membership independently and verify the last committed marker. |
| ENG-004 | Low | Reject a donor index of zero. It currently selects the last sample. The observed loops start at one. |
| ENG-005 | Medium | Compare requested, frozen and executed B settings and operator before writing. |
| ENG-006 | Medium | Untangle headless setup from preserved earlier experiments and display preparation while keeping compatibility readers. |
| ENG-007 | Medium | Separate current data-root handling from archived sibling-dependent commands. Preflight inputs before writes. |
| ENG-008 | Medium | Measure repeated package hashing and schedule creation outside the integration timer. |
| ENG-009 | Low | Correct the current catalogue, coupling and exchange descriptions. |
| ENG-010 | Medium | Add a portable case-to-restart test through the actual monthly runner. Direct construction was absent from all 121 tracked Python test modules. |
| ENG-011 | Medium | Validate state shape and float64 before packed advection. Returned-array heat can disagree with the diagnostic. |
| ENG-012 | Medium | Bind full-case exchange to the identical face graph. Generic coupling accepts a displaced rate. |
| ENG-013 | Medium | Bound the stage with actual inflow only. An unused outflow value masked a deliberately injected overshoot. |
| ENG-014 | Medium | Separate nested timing scopes and measure repeated NumPy face reconstruction. |
| ENG-015 | Medium | Validate required Ekman coverage before applying zero outside support. |
| ENG-021 | Medium | Include initial conditions, parser and cell-area helper in the prospective preview cache key. |
| ENG-022 | Medium | Verify expected result inventory independently of the supplied file list. |
| ENG-023 | Low | Keep genuine float64 controls for reuse. A legacy branch promotes rounded values. |
| ENG-024 | Medium | Present a frame and its timestamp together. Verify the asynchronous race in a browser. |
| ENG-031 | Medium | Reject incomplete Ekman heating manifests and wrong identities before loading any array. |
| ENG-032 | Medium | Bind the signed and ordered Annual24 predictor/map pair. An isolated label permutation changed 17 to 13. |
| ENG-033 | Low | Require complete parent groups in preprocessing. Width 240 is aligned. An odd synthetic partition changed 5 to 8. |
| ENG-034 | Medium | Give Argo records their own sample time and bounds alongside the model endpoint. |

Do not treat every row as an immediate software project. For E02, disqualify an untrustworthy input or unsupported route. For example, sealed inputs can isolate a headless test from preview cache concerns. A later viewer fix need not delay controlled kernel measurements. An accepted historical result must never be silently regenerated to work around an absent product.

## 4. A smaller boundary around the existing model

### Choice and trade-offs

There are three plausible designs. Keeping each experiment self-contained minimises migration and is reasonable for frozen historical cases, but each new route then owns another implementation of case selection, time, provenance and recovery. Building a new general modelling framework would require replacing mechanisms already tested in this repository and qualifying the framework itself. A **single, small runner using the existing operators and ordinary Python records** gives the best fit. Use it first for one prospective paired case. Keep old entry points as adapters where the numerical contract really is identical. No new service, task framework, database or array abstraction is needed.

| Proposed home under `src/ssta_model/` | Owns | Dependency rule |
|---|---|---|
| `data/` and existing path helpers | Versioned raw and processed identities, approved M04 resolver, pure geometry formation, verified prepared field readers. Separate write commands for preparation. | No import of a production experiment, web server, viewer or plot to load a verified field. |
| A small `cases.py` | A frozen case resolved once from requested config, approved overrides and the execution record. Explicit registry for historic v1, corrected v2 and each forcing or donor pair. | Resolve paths separately from scientific identity. Reject omitted consequential choices in a benchmark. Emit a requested-to-effective diff. |
| `forcing/` and `physics/` | Labelled month slices and pure mathematical transforms, shared-face graph, limiter, exchange, conductance and kernels. | Receive arrays and physical parameters. No receipt, filesystem, UI or plotting policy. Retain the scalar and NumPy routes. |
| `core/` | Prepared graph, mutable stepper owned by one worker, split clock, thermal control and full advance, typed state and signed process records. | A step cannot silently repair an invalid input. No output file decisions. Scientific checks run even when detailed capture is off. |
| One `runner.py` and the existing journal module | Coordinate members, month boundaries, control brackets, observers, checkpoints, recovery and completion. | Depend on case and core. Single writer per run. Supply accepted immutable snapshots or bounded copies to consumers. |
| `analysis/` and `experiments/` | Independent budget, convergence, observation and statistics implementations. Stable command names, research-specific comparisons, immutable historical readers. | Analysis reads validated products. The engine does not need a preceding scientific report to run a fresh case. |
| Existing API and `frontend/` | Job submission, playback, display reduction, labels and interaction. | Read a versioned snapshot or sealed product. The browser does no physical integration. |

For a new paired case, the sequence is **resolve → verify source and support → prepare once → advance the control → freeze its two boundary values → advance each associated full run → validate → commit → notify readers**. Existing schedules that complete the whole control first remain valid and must be preserved where historical ordering is part of the record. A paired checkpoint is committed only when every required dependency is durable. A worker can consume a read-only precomputed control keyed by the exact atmospheric path. Independent atmospheric members cannot share a mismatched control.

**What to do with old code.** Keep original sources, configs, ledgers and their hashes accessible at their historical revisions. Isolate the older pilot, legacy preview coupling, rejected V02, Paint Drops, sensitivities and archived analysis under explicit reproduction commands or catalogue entries. Preserve an expected rejection as a regression fixture. Retain the independent QR versus projection, dry-face count, signed-work and analytical routes. Consolidate only infrastructure with matching semantics, starting with case resolution, file membership, month dispatch and provenance. Defer duplicated plot helpers and renaming long research modules. Retire a wrapper only after checking CLI use, documents, seals and retained test equivalence. There is no evidenced safe deletion list.

**Migration.** First record existing behaviour and refusals under the pinned tree. Add the new path next to it behind an explicit command. Compare one sealed case and one synthetic case at every boundary. Extend only after comparing both hemispheres, a control, both donors and both connectivity versions. Keep old readers read-only. Decide whether to retire active dispatch only after E06. A git move alone can invalidate code lists and archived paths even when function bodies are identical. Record new-to-old source mappings in new receipts, never rewrite the old ones.

## 5. Computation and the minimum E02 programme

### What has actually been measured

These are earlier project observations with independent arithmetic checks. No E01 run established current throughput.

| Evidence | What it supports | What it cannot establish |
|---|---|---|
| `docs/v04l_long_historical_reference.md:425–436,487–491` | 11,984.812 s command, 11,969.818 s core loop, 10,620.063 s summed integration timers and 188.149 s bounded checks. Sampled maximum RSS 901,169,152 bytes. | Integration timers account for about 88.61% of command wall in this record. They include observer work. This gives no isolated solver fraction or lifetime peak. |
| `docs/v04b_prescribed_subsurface.md:385–404` | Both hemispheres, 230.588 s control, 773.300 s B0, 783.219 s B1, 65.765 s quarter-day checks, 94.436 s reported monthly/checkpoint writes, 2,029.849 s full invocation. | Do not add potentially nested timings or compare a three-trajectory command directly to L. |
| `docs/a02b_muscl_connectivity_correction.md:125–156` | Eleven warm repeats on the first retained endpoint. Corrected NumPy and C RHS medians were 3.05 and 1.36 ms north, 4.04 and 1.71 ms south. | A narrow C advantage under those conditions. No current whole-simulation speed claim or evidence for a new backend. |

**Denominator check.** The L case covers 479 monthly forcing intervals with both hemispheres and a matched control. At its observed average, 11,984.812 × 12,000 / (479 × 3,600) = **83.4 serial hours per 1,000 model calendar years with accompanying controls**. Counting each control as a separate simulated trajectory-year would halve the rate in hours per thousand trajectory-years. Specify the denominator in every performance claim. Four 250-year members would contain 12,000 analysis months in total. Spin-up, new forcing, diagnostics, contention, setup, failures, restart and analysis change that cost. Neither the old serial rate nor one quarter of it is a current wall-time forecast.

### What the returned timings change

The historical B1 north February 2008 record makes the advection step the first place to measure. It accounts for 3.0905 s, about **57.54%** of 5.3711 s integration. Implicit stepping accounts for 1.0657 s (19.84%) and the subsequent cell accumulation 0.2966 s (5.52%). The remaining 0.9183 s covers other work inside the integration timer. These three scopes occur in sequence. The advection scope includes the cell probe and the implicit scope includes solver diagnostics. Do not add those nested costs twice. The single observation cannot isolate the C kernel, establish a general percentage or predict a speedup.

All five full-model output samples in E01b-01 were verification months with extra completed states. The two B control samples follow the ordinary schedule. Comparing their write times directly would conflate the simulation and its output policy. Add an ordinary month to the same-case baseline and record file counts and bytes. The local L receipt's 11,969.817740 s rounds to the published loop scope. The 11,984.812 s figure used above is the wider command scope.

The returned shell had no OpenBLAS or OMP limit set. The historical B1 record reports both limits at one. Current B asserts the policy and L explicitly refuses other settings. A new measurement needs its own recorded thread limits and actual numerical runtime information. Start with one worker, then check whether two fit without swapping, excessive I/O or loss of parity. The eight reported cores do not establish eight-way throughput. The evidence gives no basis to prioritise an accelerator.

### Cost model and opportunities

Let N be active thermal degrees of freedom, F packed advective faces, L thermal links, P atmospheric modes, S coupling pieces, u substeps per half A, and I CG iterations per B. These counts change by case. Record their distributions.

| Work and scaling | Evidence and priority |
|---|---|
| Each A half has two RHS evaluations per SSPRK2 substep. About 4Su passes over packed indices and faces per full month, plus state packing, extrema and reductions. | Strong candidate. In the example schedule in `docs/a04b_historical_numerical_attenuation.md:191–201`, six one-hour substeps per half A imply 24 evaluations per half-day and 1,392 over 29 days. Recompute from recorded schedules. Repeated advanced indexing creates gathers and temporaries. NumPy reconstructs faces repeatedly while C returns reusable traces. Check actual contiguous layout, strides, dtype and memory traffic before changing either. |
| B costs about S × I sparse products, line solves and global reductions with work proportional to N + L per iteration for a fixed sparse pattern. Assembly and factorisation are separate. | `core/diffusion.py:85–135` already caches scaled systems and longitude preconditioning per stepper. Count distinct durations and cache hits. Verify the cap, matrix symmetry, residual, iteration tails and any rejected solves. No evidence yet that CG dominates. |
| Monthly forcing scales as PN plus native preparation and aggregation. Static overlaps and sparse remapping cost roughly one traversal per nonzero weight per field. | Retain area versus volume order. Compare on-demand month slices against re-reading NetCDF and repeated contractions. A long-lived cache of every field for every month could cost more than it saves. |
| Monitoring and file operations scale with cells × accepted steps, fields × output dates, file count and hashed bytes. | `fixed_layer_baseline.py:345–379,401–461,646–666` includes nested probe and observer timers. Measure exclusive time with matched counters. Do not remove signed budgets for an apparent speedup. |
| L builds repeated code records and schedules. | `fixed_layer_baseline.py:404`, `boundary_consistency.py:51–55` and `long_historical_reference.py:422,503–521`. With 1,916 units and this snapshot's 253 Python files, a full scan for each unit implies 484,748 file visits and 7,618,291,904 logical bytes hashed. Rebuilding the entire order once per unit implies 3,671,056 key positions. These are counts under a full fresh traversal, not physical disk reads or elapsed costs. Cache an immutable launch manifest with a mutation check, never weaken change detection. |
| Offline local statistics scale as cells × time. Per-cell spectra cost about cells × time × log(time). Dense training-time Gram formation scales quadratically in training months per spatial sample. | Stream tiles over space, retain full time where needed and separate one-off training from integration. Check tile alignment, exact normalisation and FFT endpoint handling. Do not include an unnecessary refit in every member. |

**Refresh rules.** Freeze grid topology, active and E3 support, volume, overlap and cap for the input identity. Freeze faces, eligibility, exchange rate, gradient maps and sparse coefficients per compatible case. Rebuild on changes in H, mask, mean flow, γ, κ, step scheme, precision or any relevant dependency. Cache factors by actual duration inside that case. Resolve month seconds, signed scores, prescribed source and control brackets once per interval. A varying transport option also changes that month's faces, exchange and possibly factors. Recalculate stage-time inflow, traces, slopes, RHS, CFL, solution, residuals and accepted work on their own stage clock. Detailed snapshots, plotting, viewer packets and nonessential profiles belong to separately timed observers.

**Implementation order if the evidence supports it.** First measure Python dispatch, duplicated gathers, allocations, code hashing and setup. Prefer process-local preallocated arrays and returning all required face reductions from one reconstruction. Guard aliasing, masks and observer lifetimes. Preserve the existing C path with conservative arithmetic, a verified build and a NumPy fallback for qualified cases. Separate read-only geometry from mutable scratch. Try independent member processes with one native thread each before threaded reductions. Compare one and then two workers only when memory and disk permit. Avoid concurrent cold builds. Limit workers by measured aggregate RSS, bandwidth, available cores and storage headroom. New sparse formats, matrix-free solves, reordered reductions, GPU transfer and new compiled languages need measured end-to-end benefit that repays verification and maintenance. They can change solver behaviour or smoothing. Defer them unless the simpler route misses a declared research deadline.

### Bounded measurement design for later authorisation

1. **Freeze first.** Record revision, dirtiness, input and operator digests, executed manifest, C source, compiler, flags, binary, BLAS vendor, thread counts, OS, CPU, memory, storage, power conditions, and effective precision. Pin an unchanged reference environment. Keep cold build, cold application cache, first filesystem read and repeated warm use distinct. Do not flush system caches globally.
2. **Choose representative paths.** Both hemispheres, control and B0, selected B1, cold February 2008 and developed February 2009, a 31-day contrast and one refinement case. Use accepted start states only. Include a separate v2 case and an unavailable label for any missing v1 reference. Calibrate operators on small analytical grids first. Avoid repeating a 40-year history.
3. **Measure nested costs once.** Instrument setup, geometry, pack, boundary sampling, traces, RHS, CN assembly, preconditioner, iterations, observers, signed checks, durable writes, hashing, reopen and restart. Reconcile exclusive totals with command wall, user and system CPU, state and step counts. Report process-tree peak memory, read/write traffic, logical and allocated bytes, file count and failures. Compare full output to a predeclared minimal scientific schedule. An observer-free microbenchmark is diagnostic only.
4. **Repeat and decide.** Use paired alternating order on the same inputs, a warm-up and at least three measured pairs as a pilot. Keep individual timings, distributions and failed samples. Increase replication if noise obscures the decision. Set the minimum useful improvement, total dissertation time and memory/storage budgets with the owner before comparing candidates. Compare total throughput and per-member contention. An improvement must pass E1–E8 and the additional gates below. Stop optimisation if the chosen workload already fits or the gain is indistinguishable from noise.


## 6. Storage, provenance and trustworthy restart

### What is retained

The repository already distinguishes `data/raw` originals, `data/processed` preparations, pinned experiments, disposable interactive jobs, application and kernel caches, and the scientific analysis trees. Some ignored outputs have become **required inputs**. A file's directory does not decide whether it can be regenerated. Preserve source, selections, coordinates, calendars, provisional flags, masks, support denominators, signs, old configs, exact code, receipts, failures and the data needed by the next approved comparison.

| Record | Independent assessment |
|---|---|
| M01, `docs/m01_storage_cleanup_completion.md:21–46` | The reported immediate free-space change was +10.024952 GB. This documents the importance of measuring the volume after action. It cannot establish current headroom. |
| M02, `docs/m02_artifact_retirement.md:54–55,104–132` | Reported 18.210412 GB logical retirement and +17.919050 GB free. The two compressed registries validate against their tracked binding. I checked 2,494 retired entries against 45,366 required keys and found no exact repository/path overlap. This is a registry check, with no claim about physical files today. |
| M03, `docs/m03_external_scientific_archival.md:44–50,117–125,162 onward` | The owner-confirmed archive records 3,990 files and 17,145,164,026 bytes. The 3,832 native L state/tendency files account for 7,604,528,066 bytes. Compact common-grid products, refinement evidence, ledgers and receipts were designated for local retention. Native L replay or restart cannot be inferred from those products. No external files were accessed. |
| M04, `docs/m04_globetest_retirement.md:83–118` | The sibling was archived and retired. I read the 20-entry scientific source map. Thirteen moves account for 7,020,177,986 bytes and seven use matching local copies. Original and archive identities agree where recorded. Local contents and media remain unverified. Keep strict original-path verification distinct from approved relocation-aware verification. |

M01–M04 address real pressure. They do not establish that arbitrary historical preparation commands remain portable. `SSTA_DATA_ROOT` coverage varies. Require a preflight that resolves the set of actual input dependencies, reports each as present and verified, mapped and verified, compact-only, archived and unverified, authorised retirement, or unexplained absence. Fail the affected action before creating work if it needs unavailable bytes. Report unexpected extras, stale hits and conflicts separately. An archived alternative can still be scientifically necessary.

### What is locally plausible

The bounded return reports M04 size agreement for all 20 mapped files, both Annual24 coefficient products, B0 compact data and the B definition, seal, publication record, donor and index. These observations identify candidates for qualification. Verify actual hashes, signatures, coordinates and support before use. The original B control is indexed under `control`. Never substitute B1 or L_control.

Both `states.nc` and `tendencies.nc` were absent for L0 and L_control north February 1979. M03 accounts for precisely 479 × 2 phases × 2 hemispheres × 2 files = 3,832 native products. A01 reports a prior comparison of all 3,832 paths and hashes to 1,916 acceptance receipts. These are strong reasons to expect the absence. The return did not compare those four rows with the current inventory or test recoverability. Native L replay, restart and full aggregation remain unavailable from the checked local material. An eligible sealed-parent analysis must separately authenticate the six compact products, three aggregate markers, parent seal and stage-specific inputs. Never bypass a failed check.

The reported absence of `runs/scientific_analysis_v2` is consistent with the earlier A01b report. That directory concerns transactions for derived analysis. It says nothing about whether a particular advection step used wet-pairs-v2 or whether a compiled binary is verified.

### Planning in decimal GB

Two 141 × 720 parent arrays contain 203,040 slots. A dense float64 field costs 1,624,320 bytes including inactive positions. With m intervals and k members, a single endpoint history needs k(m+1) fields. Each full B/L-like interval additionally stores six process fields, a separate prescribed incoming term even in the zero-donor case, net, residual and cap projection. A control lacks the prescribed field. See `fixed_layer_baseline.py:31–38,316–323,526–606` and `long_historical_reference.py:342–354`. Thus a full run with tendencies costs k(11m+1) fields and a pair k(21m+2), counting separate initial states. These are **alternative uncompressed array payloads**. Output choice is a scientific decision.

| Workload | Full endpoints | Pair endpoints | Full with tendencies | Pair with tendencies | One 22,052-footprint series per member |
|---|---:|---:|---:|---:|---:|
| 5 y, 60 months | 0.099 | 0.198 | 1.074 | 2.050 | 0.011 |
| L, 479 months | 0.780 | 1.559 | 8.560 | 16.342 | 0.085 |
| 40 y, 480 months | 0.781 | 1.563 | 8.578 | 16.376 | 0.085 |
| 100 y, 1,200 months | 1.951 | 3.902 | 21.443 | 40.936 | 0.212 |
| 4 × 250 y, 3,000 months each | 19.498 | 38.997 | 214.417 | 409.342 | 2.118 |

The mapped column counts k(m+1) × 22,052 × 8 bytes on today's O support. A comparable mask in a future experiment requires justification. It cannot reconstruct native fronts, budgets or controls. The 5-year B programme actually had **two** full runs plus a control, roughly 3.124 GB by the same dense convention before additional diagnostics. The report's approximately 2.27 GB apparent final directory includes compression and other products. The current writer uses NetCDF zlib level 4 for states and tendencies. A real time series may compress differently.

As a second estimate, historical native L files scale to about 190.5 GB per 12,000 intervals. Its entire then-retained directory of 10,063,642,937 logical bytes scales to 252.1 GB, including material unlikely to grow linearly. **These alternatives overlap.** The historical allocation was 10,168,614,912 bytes over 31,655 distinct regular-file inodes. Neither estimate includes a trustworthy provision for future spin-up, peak concurrent scratch, new forcing, temporary retries, archive copies or filesystem behaviour. Free capacity and actual allocation must be measured independently.

For interaction, the documented tile count implies 47.15 MiB for two ordinary 24-state display series and 479.40 MiB for 61 eight-layer float64 V02-R frames. A representative preview with retained time-varying fields and both display series is about 349 MiB before compression or static assets. Five such jobs approach 1.71 GiB. See the appendix for assumptions. Five visible jobs impose no bound on failed jobs, caches, duplicates or protected cases.

### Capacity decision for this machine

The single free-space observation was 205,970,026,496 bytes, or 205.970 GB. It is a point-in-time limit, not a reservation. The full paired estimate exceeds it by **203.372 GB**. Even the full model without saved control fields exceeds it by **8.447 GB** on the dense convention. Historical native L compression extrapolates to 190.510 GB and leaves just 15.460 GB. As a sensitivity calculation, applying only the old L factor of 1.25 and 10 GB system reserve would require 248.138 GB. Those old settings are evidence of risk, not mandatory future settings.

The 38.997 GB paired endpoint option leaves roughly 166.973 GB before mandatory ledgers, additional process fields, diagnostic windows, forcing, spin-up, scratch, backups and normal use. It is the most credible starting point for an output pilot. A scientific question needing all process fields may require external capacity or staged preservation with explicit approval. Serialising the four members reduces concurrent scratch pressure but does not reduce their combined retained bytes.

### A minimum viable output and recovery design

- **Always** preserve the scientific case, input, executable and build identities, actual clocks, failures, field metadata, signed and gross heat and half-square work, stage extrema, CFL, convergence, per-interval and cumulative closure, support counts and a record of what was saved. Preserve mandatory historical full-precision outputs. For new long work budget lossless monthly endpoints by default and decide on process fields before running.
- **Plan by question.** Online stable sums, variances, regional series, paired covariances and selected lag accumulations can avoid storing many duplicate cubes. Keep the denominators, means, lag pairs, boundary samples and algorithm version on restart. A regional average loses opposite local fluctuations. Keep local time series for spectra, re-centring and observations, plus agreed dense windows for fronts, refinement, signed process work and failure diagnosis. A summary cannot support arbitrary future remapping or attribution.
- **Measure file layout.** Compare current files with modest immutable multi-month shards plus a small monthly commit record. Use lossless float64, explicit fill semantics, coordinate references and chunks chosen by actual single-month reads and space-tile time-series reads. Benchmark compression, flush, recovery and re-read. Avoid two complete permanent layouts unless measured access patterns justify them. Do not spool whole ensemble cubes in RAM. Keep display assets regenerable and separately identified.
- **Gate capacity.** Measure a representative cold and developed output, logical and allocated bytes, high-water scratch, inode count, peak memory and free space. Before launching and at each commit, reserve remaining protected output plus active writers' peak temporary space, previous recoverable checkpoint, analysis and system headroom. Stop safely if the reserve fails. Use de-duplicated hard-link counts and actual volume counters. Never equate apparent bytes with recoverable APFS capacity. External archival requires explicit authority, a dependency and recovery review, checksummed manifest, verified independent read-back and retained audit records. No movement or deletion is recommended by this audit.

**Restart.** Keep `accepted_history.py:15–55,105–205` for its single writer, no-clobber publication, flushed files, contiguous order, predecessor digest and distinction between incomplete output and a scientific failure. Add independent inventory and audit checks at the open tail (ENG-003). Persist the accepted state and a previous recoverable generation. Two generations of one full/control endpoint pair cost only 6,497,280 bytes in dense arrays. Control brackets, solver and diagnostic state, hashes and scratch are additional. A rolling checkpoint does not replace the required scientific record.

Start with complete months. Store run and member, hemisphere, case and version, control references and hashes, temperature with exact masks, physical time, next forcing index, actual step schedule, configuration, graph, coefficient and build identities, cumulative and pending ledgers and output cursor. Include generator identity and exact random state only if stochastic work is later authorised. Reconstruct factors deterministically or bind their initialisation and warm-start state. Support intra-month resume only at a completed coupling cut with bracket, elapsed seconds, subcycle schedule and partial integrals persisted. Until qualified, reject partial states and rerun from the last committed cut into a separate work area. Never use a failure observer's elapsed time as permission to advance.

Write privately, verify against the expected schema, flush files and directories, publish an immutable receipt last and bind the latest committed digest independently. On restart check the prefix, dependencies and final marker, reject extra, missing or contradictory entries, and adopt uncommitted products only through full revalidation. Inject stops before and after each publication boundary, including disk-full, interrupted control, missing endpoint, changed helper and two writers. Compare the resumed record to uninterrupted output including the **next** step and cumulative heat. Preserve conflicts and reject genuine scientific failures.

## 7. Interactive restoration after E06

The present app already submits a job, polls and plays finished results. The interface is useful. Its default preview uses January 1979 ERA5 initialisation, 24 stored states and 23 integrations, preview coupling and different precision choices. The UI requests a three-day ceiling. API omissions select older defaults. The half-day CN/ABA research path with zero initial anomaly, matched controls and a different operator history cannot be reproduced by altering only the viewer's date range. The appendix traces the request through the child process, output, playback and clearing policy.

| Mode | Scientific authority | Interaction rule |
|---|---|---|
| Historical replay | Verified existing frames or separately verified exact reproduction with executed γ, operator, masks, forcing, dates, scale and flags. | Seek, step, pause, replay and restart the presentation. Disable missing layers or cases with a reason. No live substitution. |
| Corrected prospective | New case ID and wet-pairs-v2 with explicit settings. | Run the accepted engine and identify every difference from history. |
| Exploratory | Intervention creates a recorded branch with physical time, initial state and inputs. | Cancel or pause at a safe cut. A disconnected browser does not prove the worker stopped. Preserve the parent. |
| Headless and batch | Same scientific clock, state, checks and writer per member. | No renderer dependency. Queue independent members within measured capacity. An optional observer cannot change the step sequence. |

Restore verified V02-R playback first. Its 61 boundaries end on 1 February 1984. Provide T in K and seven K/day layers for atmosphere, anomalous Ekman heating, damping, advection, exchange, diffusion and net. The initial tendencies are unavailable. Later layers represent the preceding actual interval. Preserve active-area overlap, support flags, float64 picking and the original fixed symmetric area-weighted 99.5th-percentile absolute scales. Mark colour saturation and missing support. Never clip values. Show both state boundary and forcing label, layer, H, units, origin and operator. Retain Static, original pinned cases, protected clear semantics and the four separately labelled synthetic Paint Drops. Do not re-register archived cases automatically.

Then add optional live observation. A small bounded queue of immutable accepted snapshots is sufficient. Include run, generation, step, bounds, layer, support ID and precision. A stale response from a prior seek or job must be discarded. Commit values, pick data and visible timestamp together. In exact step mode wait for presentation. In exploratory mode coalesce display updates and report drops. Decimate or aggregate only the displayed spatial layer. Provide the original values for scientific picks. Seek via indexed frame reads, with a small cache. Measure binary channel selection, transfer, decode, colour mapping, upload and render before adding compression. Avoid repeated geometry and redundant ERA5 channels where not requested.

Compare displayed frames per wall second, time to first presented image, high-percentile seek latency, queue size, transferred bytes, stale responses, drops, memory and simulated months per wall second. Requested 3/6/12 fps are scheduling targets only. Check deliberate response reordering, pause, hidden tabs, restart and slow drawing against headless step IDs, endpoint arrays and cumulative work. Playback speed changes presentation time only. Visual interpolation must be labelled and excluded from science.


## 8. Scientific preservation, testing and acceptance

### Existing test evidence and limits

Keep the independent manufactured diffusion and true-residual checks (`tests/test_solver_diagnostics.py:15–112`), harmonic depth, seam and polar volume tests (`tests/test_horizontal_diffusion.py:36–133`), scalar and noncommuting split-order checks (`tests/test_higher_order_coupling.py:19–56,250 onward`), cell and RK accounting (`tests/test_fixed_layer_baseline.py:13–54`) and partial-month continuation tests (`tests/test_targeted_convergence.py:52–144`). The journal tests check order, mutations and incomplete recovery. The dry-face tests separate a geometrical question from C-order replay. Keep both. A manufactured right-hand side built solely from the candidate's own matrix cannot show that the matrix represents the right coastline.

The 121 tracked test modules contain 670 Python `test_` function definitions. Expansion by parametrisation, discovery, import failures and conditional tests change that number. The syntax scan found 20 explicit skip-related calls in 17 files, including optional GSW, partner, compiler and retained-history paths. These counts do not measure executed skips. No direct `MonthlyRunner(...)` call appeared in any of those test trees. Indirect calls may exist. The observed CI stopped at collection. Older reports and a passing frontend job cannot establish present Python, C or browser integration coverage.

For a new developer, provide one clean full-test installation profile using the already declared `dev,api,visualization,observations` extras, one supported Python reference lock or resolved-version record, compiler and BLAS details, and the existing Node lock workflow. Verify the supported matrix on clean runners. Keep a separate small install check for genuinely optional functionality. CI should exercise a tiny deterministic end-to-end case without local science data. Separate clearly labelled local retained-history checks should publish a pass, skip or unavailable reason for each required case. Missing required verification blocks that claim.

The five newly identified test modules add 16 test definitions. In particular, `tests/test_long_historical_reference.py:11–34` checks order and repeated acceptance-file retention. This is useful protection. It does not exercise a complete restore through the production runner. The existing `experiments/a01/reconcile.py:16–21` demonstrates an explicit refusal when assertions are disabled. Reuse that small pattern at the affected entry points, followed by unconditional validation of reusable library boundaries.

### Reference cases and identity

Preserve γ = **16.072239642825945 W m⁻² K⁻¹** in all historical references, A audits, engineering benchmarks and historical replay. Future V05 intends **16 W m⁻² K⁻¹** only. Explicit sensitivity cases keep their original executed values. Preserve κ = 1000 m²/s, ρ = 1025 kg/m³, cₚ = 3990 J/(kg K) where specified, the existing pressure basis and pairings, sign conventions, native and parent maps, original masks, no extra ice screen, 6,371,229 m area and 6,371,000 m face radii. Keep original annual12 separate from Annual24, mean transport distinct from anomalous wind heating and historical `core-only-v1` distinct from prospective `wet-pairs-v2`. A01b's fail-closed selection and cache protections apply to both. A missing original is a gap. Do not select by recency or silently fall back to another case.

| Frozen comparison | Required evidence |
|---|---|
| V02 rejection and fresh V02-R | February 1979 zero start, 60 real months, original 12 modes, continuous matched control. Preserve the one-day rejection separately from half-day recovery. No splicing. |
| B0, B1 and their control | February 2008–January 2013, 60 intervals, zero start, Annual24, separate cold and developed Februaries, zero versus mapped incoming anomaly. Preserve all upward dilution and matched boundary values. |
| D0 and D1 | Realised atmospheric fields with matched control and the corresponding donor. Retain the D1/B1 donor link. Test routing as well as arrays. |
| L0 and control | 479 intervals, 480 boundaries from 1 February 1979 to 1 January 2019. January 1979 is a placeholder for indexing. Compare compact chronology, continuity and sealed evidence within available scope. No requirement to recover external native arrays for E01. |
| A02b and A02c | Historical exposure and its corrected comparator as separate cases. Never spend the v1-to-v2 change as a backend tolerance. |
| O02, Q, A03, A10 and A12 | Preserve observation mapping, supports, timing, phase, spatial aggregation, covariance and spectral conventions. Compare stored scalars and independent small cases. |

**Comparison classes.** Require exact equality for IDs, source hashes, ordered axes, discrete choices, masks, support, missingness, clocks, ownership of fluxes and pass/fail outcomes. Require bitwise scientific state when promised by a deterministic same-build replay. Exclude incidental timestamps from a separately defined semantic comparison. For roundoff use double-precision epsilon, absolute term sums, conditioning, reduction order and operation counts. Record absolute differences near cancellation. For deterministic backend comparisons preregister state, increment, work and trajectory scales and per-scope limits in E02 using the untouched baseline, independent discretisation checks and analytical bounds. Distinguish those limits from physical refinement error. A new scheme or scientific approximation needs separate scientific review. For later stochastic claims use independent members, uncertainty and predetermined equivalence margins. A nonsignificant difference is inconclusive. Time and capacity have their own acceptance criteria.

### E1–E9 with independent additions

A14 is a strong starting specification. It leaves executable fixture construction, new tolerance selection and qualification of the production boundary unfinished. Thresholds below keep their original definitions and scopes. They do not license a general change of that magnitude.

| Family | Required comparisons and rejection conditions |
|---|---|
| **E1 · Selection, signs and forcing** | Validate the full case and byte inventory before computing. Check Pa/hPa, axis reversals, seam, 00 UTC pressure versus 06 UTC surface, leap months, signed east/north stress and hemispheric Coriolis. Preserve 574-month standardisation, slope-only reconstruction and paired turbulent and stress scores. A simultaneous EOF, score and map sign reversal in a declared test leaves fields invariant. Reject an unpaired flip, permutation, shifted month, missing supported heating or wrong control. Keep identity change visible even in the metamorphic test. |
| **E2 · Units and exchange** | Independently calculate ±100 W/m² for 29 days at H = 100 and 200 m, pure CN decay, uniform tracer with matched inflow and base, zero base and signed export. Verify one factor of H, absolute face units, net upward rate from exactly the same graph, independent water balance and source energy ΣA Q Δt exactly once. Swap rates, omit coverage and test a partial donor without renormalisation. |
| **E3 · Coastal connectivity** | Enumerate native pair eligibility with a small scalar loop independent of packing. Test both directions, signs, seam, closed wall, zero flow, cancellation, partial face, fringe, unknown metadata and actual incoming controls. Preserve the failing v1 wall response and v2 isolation. For original A02b cases compare exact traces and C-order replay, NumPy rate differences within 8ε × absolute rate × (max absolute trace + absolute T), step bound 8ε × max(1, max absolute T), and original relative step residual limit 10⁻¹². Check the returned array, shape and precision independently. |
| **E4 · Space and time** | Repeat ring, smooth, wet and sharp-gradient cases. Refine time at fixed grid and space at fixed physical footprint with independent time control. Compare phase, amplitude, limiter use, extrema, regional errors and signed work. For F18 use a smooth polar quadratic, integrated cap flux versus refinement, first-two-row exclusion and both metric conventions as labelled sensitivities. The local 25/12 example is not an integrated error bound. Predeclare new envelopes in E02. |
| **E5 · Conservation and stability** | Retain half-day CN/ABA and CG relative tolerance 10⁻¹⁴ for these cases. Absolute-face CFL ≤0.25, original arithmetic guard as recorded. For V02-R keep physical maximum ≤10⁻⁶ W/m², physical relative, stage and advection relative ≤10⁻¹⁰ and integrated month relative ≤10⁻⁸ under original normalisations. Require accepted solves, active finite, inactive NaN, shared cap, cell closure tolerance ratio ≤1, no clipping. Compare absolute and gross-scaled residuals separately. |
| **E6 · Accuracy and work** | V02-R half versus quarter day at **every original scope and common date** must retain RMS ≤0.005 K, area p99 ≤0.01 K and maximum ≤0.05 K. Preserve the one-day Gulf Stream p99 failure of 0.01131908 K on 12 February 1980. Audit actual change in ΣVT²/2 separately from heat. Retain CN midpoint loss, face transport, divergence, MC correction, RK remainder, cap, inflow, downward export, donor, regional cuts and signed split mismatch. Reject extra smoothing even on a closed heat budget. |
| **E7 · Restart and replay** | Interrupt at a leap transition, control boundary, committed month and every supported partial cut. Compare subsequent scientific states, actual clocks, brackets, output count and ledgers. Delayed or paused observers must not change acceptance. Reject altered native build, tail, state, solver schedule and wrong epoch. Test both same-build identity and qualified cross-build equivalence. |
| **E8 · Observations and statistics** | Check constant and integrated overlap, 0 dbar conversion before averaging, physical volume then regional area weighting, phase, proxy versus endpoint and denominator. Require local variance = regional + departure, grouped covariance, Parseval and paired +10 K ECCO invariance. Preserve A03 absolute 10⁻¹⁰ K² identities, original L Parseval 2 × 10⁻¹² absolute and relative, and A10 scaled 10⁻¹⁰ only for their defined guards. Check even and odd lengths, missing bands and co-located equal and opposite waves. |
| **E9 · Resource claims** | Use the paired measurement programme in section 5. Freeze output and observer cost, report distributions and failures, restart and peak working space, CPU, peak RSS and wall per model month. Require a predeclared useful improvement within measured hardware and storage budgets for any performance claim. |

**Two additional gates are sufficient.** E10 covers reproducibility and failure containment. Qualify both an empty-cache and a hit path on a fresh checkout with no sibling. Mutate each upstream dependency and helper, signs, axes, clock, region, precision, build, input bytes and required file set. Reject unexpected missing or extra members, incomplete receipts and optimised-away checks. Prove a tiny public example and its table can be reproduced without conversation history. This completes the engineering part of F19 only after independent verification.

E11 covers end-to-end delivery. Drive the actual selector, provider, control, full runner, writer, receipt and reader with a portable asymmetric grid and known forcing. Include a crash, concurrent writers, an isolated second member and delayed presentation. Compare the published fields, timestamps, display selection and branch identity against the same headless run. Add a real worker-to-browser smoke check when V04-R becomes authorised. Do not require a live viewer to qualify earlier headless work.

**Independent check against over-smoothing.** A reviewer should own a small explicit face-loop oracle, a directly assembled tiny dense thermal solve and held-back asymmetric cases. Rebuild face pairs and weights from the fixture, independent of production packing. For each oriented interior face compare F(Tⱼ−Tᵢ)[q−(Tᵢ+Tⱼ)/2] after matching divergence work. Midpoint gives zero and upwind gives −|F|(ΔT)²/2. MC can contribute either sign. Compare the sum including external terms and RK remainder against the actual quadratic change. A deliberately more diffusive conservative test operator should fail amplitude or signed work despite closing total heat. Freeze the comparator, case IDs and bounds before the candidate is seen. If a scope has no justified limit yet, report it as unqualified.

**Interpretive regression.** In A14's Q comparison the stored B0 proxy retains 80.46% of regional variance and only 5.42% of departure variance. Collapsing to a regional average would conceal that result. Q uses 120 footprints, product-specific five-year calendars and two dense months plus 58 two-endpoint proxies. The M endpoint comparison is different. In T the 180-month January 2004–December 2018 comparison has just two positive bins longer than seven years. The recorded L0 and Argo slow powers are about 0.013244 and 0.040709 K². Neither a variance ratio nor a longer synthetic record by itself identifies a mechanism. Retain the sampling limits with the table.

## 9. Documentation and a finite implementation roadmap

E00 and E00b materially improved navigation. Keep `PROJECT_STATE.md` as short current authority, `PROVENANCE.md` by topic, the experiment index as a route to decisions, and the original reports and snapshots as evidence. The checked state, depth, effective heating, transport and sampling distinctions agree with the inspected code subject to the case-specific exceptions in the appendix. The archive comparison and the index trace passed. The older structure and architecture guides still describe part of the pre-A research tree. The README labels its workflow as legacy, yet the catalogue list is stale and its install example omits the observation extra required by the full suite. The architecture guide's early seven-day claim conflicts with current UI defaults and its claim about the unused research diagonal conflicts with paired research runs.

A new researcher can locate the science and understand the major results. A fresh clone alone cannot establish a full scientific run. The lowest-cost improvement is a short current route table with command, required extras, input state, effective case, output location, write behaviour, expected validation and last verified revision. Include a headless synthetic smoke example and distinguish replay, analysis, regeneration and archived-only evidence. Link it from the README and development guidance. Correct current inconsistencies in place, record authorised hash transitions and leave historical texts untouched. Avoid a second narrative history. For AI-assisted work, start with the state, one relevant provenance section, the case row and its tests. Expand into old reports only for a specific dependency or discrepancy.

No milestone below is automatically authorised. The practical stopping point is a reproducible engine meeting the agreed scientific and resource needs.

| Stage | Priority and limited work | Independent exit evidence |
|---|---|---|
| **E01b → E01c** | Complete at audit scope. Reconciled the redacted inventory, historical source bytes, retained metadata and capacity. | Outcome C. A future case must qualify its actual data and build. No general engineering or scientific approval. |
| **E02a · qualify** | Essential. Under separate approval repair the test environment and active verifier gates. Preflight executed identity, mismatched rates, shape, dtype, supported missing values, donor range and restart membership. Isolate unsafe routes. Preserve the untouched reference. | Green clean matrix with explicit exclusions, a portable case and negative controls that fail for the intended reason. Bound each claimed comparison to independently identified inputs. |
| **E02b · baseline** | Essential when qualified. Register tolerances, cases, holdbacks, useful cost targets, output contract and restart cuts. Collect a small paired cold/warm baseline and investigate F18 before making polar claims. | Reviewable measurements with spread, verified reference and precision, costs by scope, capacity plan and a decision whether E04 is worthwhile. |
| **E03 · consolidate selectively** | Essential boundary work only. Extract case resolution, geometry and one shared runner behind stable commands. Keep comparison routes separate. | Old and new effective manifests, trajectories, failures, ledgers and reader outputs agree on accepted cases. Roll back by selecting the reference command. |
| **E04 · optimise conditionally** | Optional. Change one demonstrated hotspot at a time. Try buffer or schedule reuse before a backend change. Stop if workload fits. | Paired end-to-end gain above the preregistered useful level. No loss of equivalence or storage feasibility. Drop unproductive candidates. |
| **E05 · recovery and outputs** | Essential. Define checkpoint and output contracts already in E02. Implement the minimum verified writer, restart, headless batch and snapshot interface here. Move the minimum checkpoint path earlier if baseline capacity requires it. | Verified uninterrupted versus resumed runs, failure injection, independent member isolation, measured peak space and faithful snapshot reader. |
| **E06 · independent acceptance** | Essential. A reviewer other than the implementer inspects the diff, exact environment, failed cases, resource record and held cases. | Record pass, blocked or rejected by family and case. A missing native replay narrows the claim. Any material unexplained deviation stops acceptance of the affected path. |
| **V04-R then V05** | Only after acceptance. Restore faithful saved playback first, then optional observation of accepted steps and labelled exploration. Keep V05 as a separate scientific design decision. | Demonstrate timing and presentation independence before stochastic work. A later four-member plan still requires justified design, separate spin-up, precision, capacity and uncertainty analysis. |

## 10. Decision boundary and unresolved evidence

**Why C.** The broken collection gate and removable scientific checks prevent immediate reliance on the published regression baseline. The unqualified state, rate, cache and restart boundaries could let a changed driver pass the wrong test. These are specific, reproducible reasons to withhold A or unrestricted progression under B. I found no material contradiction in the reviewed historical receipts, source versions or archival disposition that would justify D. Nothing in that judgement certifies the retained arrays.

### Minimum E02a exit conditions

1. **Trust the test process.** Obtain clean collection and full results on both declared CI versions with named exclusions and the native test route identified. Demonstrate that required checks run or reject before writing under ordinary Python, `-O` and `-OO`. The local environment alone cannot clear ENG-001 or ENG-002.
2. **Trust the case.** Freeze an unmodified comparison tree and an effective manifest for one available B case and its actual control. Verify source-to-product identity, data masks, ordered forcing and donor dates, build and clock. Qualify historical and corrected operators independently. Use the private synthetic route if historical material is unavailable and restrict the resulting claim to that scope.
3. **Trust the output.** Demonstrate real monthly integration on a tiny asymmetric fixture, actual returned-array heat and signed work, persistence, rejection of malformed final membership and uninterrupted versus resumed equivalence. Exercise missing supported heating, wrong mapping, wrong rate, shape and precision. Unsafe paths may be excluded explicitly until corrected.
4. **Trust the measurement plan.** Declare the target analysis, holdback, performance denominator, supported build, thread configuration, output schedule and resource limits before timing a candidate. Only then authorise E02b comparisons. Defer viewer-only work and any nonessential archive task.

| Remaining uncertainty | What can resolve it and when |
|---|---|
| Omitted names, untracked source and checkout contents | The 52 omitted entries are outside this review. Their count reconciles within docs. No individual sensitive paths are needed. Check for local source shadowing before building an E02 reference. |
| Local seals, executed settings and available inputs | At case selection, verify actual bytes against expected identities. Record original execution keys, the control bracket, solver settings, masks, support and actual backend. A size match is preliminary evidence. |
| Historical native build, current C cache and real threading | The historical Python route and unchanged C source are supported. The binary used remains unproved. Use a separate verified build under future approval and qualify it against an independent reference. |
| L native recovery and sealed compact inputs | Exact external bytes and local compact membership remain unverified. Keep native work blocked. No external inspection, restoration, fresh long run or broad disk census is needed for this audit decision. |
| Current rates, resource peaks, feasible storage and parallelism | The metadata walk stopped at 49,000 entries. Recheck actual capacity, sustained memory pressure, throughput and peak scratch on the selected workload in E02. |
| Direct production, compiled and visual equivalence | Qualify the supported numerical stack and real pilot in E02. Reserve independent held cases for E06 and the browser race, picks and presentation timing for V04-R. |

**Disposition.** E01b-01 supplied enough evidence for the audit decision. Further read-only collection would not close the demonstrated software weaknesses. No second E01b request is necessary now. If a later check shows a wrong accepted case, invalid historical seal or material unexplained scientific deviation, stop the affected work and reassess integrity before continuing. Implementation requires a new authorisation.
