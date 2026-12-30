# Fixed winter layer · current project state

**31 December 2026 · [E04g-6b](docs/engineering/e04g6b_lightweight.md) complete.**
Keep D50 for scientific and full-fidelity interactive work. Over five years
the seeded thermal predictor SX1-12 reduced paired wall time from 255.00
to 198.50 s with 0.0000537% relative B0 area RMS discrepancy. SX1-24
took 152.64 s but failed the same winter frontal checks as daily LU.
Both miss scientific solver limits. Test, do not adopt, these two
approximations alongside D50 under sharp inputs; no visual qualification.

**31 December 2026 · [E04g-6a](docs/engineering/e04g6a_services.md) complete.**
Opt-in verification, scientific and interactive reporting share D50's
mathematical operators. Scientific retained exact monthly budgets and
both compact services reproduced all tested states over five years.
Scientific is the preferred routine candidate, not an accepted production
journal. Interactive latency excludes rendering and painting. No adoption.

**31 December 2026 · [E04g-5d](docs/engineering/e04g5d_decade.md) concludes timestep qualification.**
Production and historical reproduction remain native CG64, 12 h/.25.
Recommend strict Stream + Direct LU64, 12 h/.50 (D50) for future
scientific policy, not automatic adoption. In ten continuous years Q6
matched saved daily states but omitted noon observations. Genuine daily
D24 missed the Gulf Stream p99 gate in both winter windows; exploration
only. Keep 6 h/.125 as a finite comparison, not truth.
Retire all 18 h policies (sparse coincidences, more factors, unnecessary
calendar complexity); retain prior evidence and do not reopen 36–72 h.

**30 December 2026 · [E04g-4d](docs/engineering/e04g4d_full_precision.md)
concludes E04g-4.** Carry strict Stream + reusable Direct LU64 (D) into
further qualification. [Matched measurements](docs/engineering/e04g4d_results.json)
show 1.452× annual integration versus freshly reconstructed E04f; D is
near-equivalent, not bitwise CG. Keep native CG64 as the scientific
default and reproduction route. Native + Direct (C) needs no NEON.

**Decision:** computational mixed-precision exploration is closed. Keep
states, stages, transport, geometry, matrices, solutions, budgets, residuals,
reference and restart data float64, with compact integer indices. On this
host and service the reduced-precision gains did not justify complexity
and numerical effects. Historical trials are evidence, not active arms.

**30 December 2026 · [E04g-4c](docs/engineering/e04g4c_simd.md) complete.**
The strongest exact candidate pairs neighbouring faces with two-lane
float64 NEON. Its kernel advantage shrank to a small full-year gain.
[Measurements](docs/engineering/e04g4c_results.json) do not justify
global fast math or switching defaults. Experimental state products
now explicitly deny production acceptance.

**30 December 2026 · [E04g-4b](docs/engineering/e04g4b_precision.md) complete.**
The full-service precision [frontier](docs/engineering/e04g4b_results.json)
favours float64 reusable LU for near-equivalent research execution. Float32
LU with one wide refinement met the original measured guards but cost more
time than LU64. Solving only for the increment sharply reduced the raw
single-precision error, not enough to pass. Retain the original CG default.
These are isolated evaluations, not scientific histories.

**30 December 2026 · [E04g-4a](docs/engineering/e04g4a_memory.md) complete.**
Native transport now uses checked compact indices, independent conservative
bins in the face loop, sparse openings and reusable scratch. Full CG reporting
retains every observation. Four matched years reproduced E04f fields exactly;
see [measurements](docs/engineering/e04g4a_results.json) for memory trade-offs.
No change to the precision, compiler arithmetic, solver or integration policy.

**30 December 2026 · [E04g-3](docs/engineering/e04g3_implicit_solver.md) complete.**
The qualified solver remains float64 line-preconditioned CG at 1e−14.
Reused global LU and fixed line corrections are research candidates,
not accepted scientific policies. See the [frontier](docs/engineering/e04g3_results.json)
for matched times and original guard failures. No mixed precision,
timestep change or reduced bookkeeping was introduced.

**30 December 2026 · [E04g-2](docs/engineering/e04g2_diagnostic_overhead.md) complete.**
Matched native year 188.20 → 175.68 s with full evidence (default);
162.27 s with experimental daily detail. Both reproduced the original
E04f decoded states and tendencies exactly. Daily monitoring misses
transient features and is not full-service evidence. No approximate mode
qualified. [E04g-1](docs/engineering/e04g1_numerical_fidelity.md) remains
the comparison contract.

**[E04f](docs/engineering/e04f_integrated_qualification.md) · Outcome A.**
Direct E03d → E04e native speedup 1.52× end to end. Both backends
completed February 2008–January 2009, with exact native July restart.
The native full-precision reference took 298.67 s including prefix comparison;
it starts from zero and establishes no climate skill.
The [headless pair](docs/engineering/command_catalogue.md) now authenticates
execution assets at admission, fresh restart and completion. Static arrays
are protected in memory; check active bindings, new reads and accepted
state/control commitments before use. Inactive file damage can survive
interim commits. Require successful completion and independent v3 inspection
before analysis. No cross-identity resume. Both backends reproduce their
own February–March 2008 references; no five-year execution.
Preserve [E02b](docs/engineering/e02b_equivalence.json) and historical seals.
Nineteen verified within scope, four open.
The scientific reference remains [A14, Outcome B](docs/a14_scientific_synthesis.md).
No historical trajectory was demonstrated invalid. No new integration, parameter
change, restructuring or optimization is authorized by this record.

## Research question

*Hybrid Statistical-Dynamical Modelling of Global Sea Surface Temperature
Anomalies* asks how weather and ocean transport shape persistent temperature
anomalies. The implemented test is narrower. Given historical monthly weather
and prescribed circulation, how much of the amplitude, spatial structure
and memory of **extratropical fixed-layer potential-temperature anomalies**
can we reproduce? Which controlled changes alter the result?

The word SST persists in project names and legacy interfaces. Do not equate
a surface observation with the temperature of the whole winter layer, a map
with a direct profile measurement, or an observed-forcing replay with a
forecast. “Global” scores here combine sampled extratropical areas. The
dissertation can defend a structural diagnosis and a hierarchy of controlled
tests, not a validated global SST predictor or a unique physical explanation
for the missing variability.

## What runs and what it means

The [model contract](docs/a14_model_specification.md) defines T in K as
the anomaly of potential temperature referenced to 0 dbar, averaged from
the surface to a local depth H. The deepest valid monthly climatological
mixed layer is selected **before** masked interpolation. H varies in space
and is fixed in time. Heat capacity per area is ρcₚH. The same heating
changes a deep column less than a shallow one. No moving mixed layer,
seasonal entrainment, prognostic salinity or vertical temperature profile
is being integrated.

The native 0.25° grid selects supported ocean centres at or beyond 20°
in each hemisphere. Nominal 0.5° parents aggregate active area and volume.
The E3 transport core covers 92.630156% of active thermal area. Missing
circulation is not land. Thermal evolution continues outside the core;
a separately evolved control supplies incoming anomalies at open faces.
Outflow takes the interior value. The core is not a closed ocean.

The [B reference](configs/v04b_prescribed_subsurface.toml) combines
annual hemispheric 24-mode pressure regressions of turbulent heating and
wind stress, anomalous Ekman transport across a prescribed mean SST gradient,
uniform linear damping and horizontal diffusion (κ = 1000 m²/s). Mean
transport combines CNES-CLS22 surface geostrophy extended through H with
direct mean ERA5 Ekman transport. Net horizontal export draws replacement
water from below; net convergence exports local water downward. The latter
removes heat even though its direct concentration effect cancels. See
[process definitions](PROVENANCE.md#exchange) before interpreting a budget.

## Which comparison to use

| Identity | Role and limits |
|---|---|
| [Legacy baseline](docs/baseline_sst.md) and [V02-R](docs/experiment_index.md#circulation-and-recovery) | Separate historical records. The baseline uses observed surface initialization. V02-R is a fresh zero-start Annual12 recovery, February 1979–January 1984, not coeval with modern Argo. |
| [B0 and B1](docs/v04b_prescribed_subsurface.md) | Matched February 2008–January 2013 experiment from zero. B0 is the structural reference with zero incoming base anomaly. B1 substitutes mapped anomalies on covered import, zero elsewhere, retaining the full sink. Not independent validation. |
| [D0 and D1](docs/v04d_unreconstructed_atmospheric_forcing.md) | Same respective donor choices with realized unreconstructed atmospheric targets. These test a forcing substitution, not an available forecast. |
| [L0](docs/v04l_long_historical_reference.md) | Long Annual24 historical reference, zero February 1979 through January 2019 boundary, 479 intervals, 480 states. Use its matched window for prehistory and its observation overlap for spectra. |
| B_control and L_control | Separate matched thermal runs without advection or paired exchange. They supply their respective boundaries. The contrast changes a package of processes, not geostrophy alone. |

Preserve **γ = 16.072239642825945 W m⁻² K⁻¹** for historical reference
experiments, audit references, engineering equivalence benchmarks and
historical V04-R replay. Reproduce deliberate sensitivity overrides as
executed. **γ = 16 W m⁻² K⁻¹** is the intended future V05 convention only.
It is not a reinterpretation of old scores or a change to defaults.

## Findings worth carrying forward

1. **Too little local variability, too much persistence.** On
   [M](docs/a14_scientific_synthesis.md#m--matched-extratropics), compare
   60 completed monthly states with mapped Argo A on 22,052 common 1°
   footprints. The area mean of locally centred temporal population variances
   is 0.042920 versus 0.181189 K². B0 retains **23.69% of variance**, or
   **48.67% on the SD scale**. Mean local lag-one correlation is 0.7935
   versus 0.5759. The transport-free B_control is already weak (0.060342
   K²). L0 reaches 0.044352 K²; additional history changes both the ocean
   and its boundary but closes under 1% of the original deep gap.
2. **Regional averaging hides missing structure.** On
   [Q120](docs/a03_spatial_temporal_variability.md), a clipped North Atlantic
   sample with separate five-year calendar removals and a model monthly
   proxy, B0 retains 80.46% of box-mean variance but only 5.42% of local
   departure variance. Departure correlation pooled across space and time
   is 0.069. Simply amplifying anomalies will not put them in the right
   place. These are not the M endpoints or an eddy-only decomposition.
3. **Memory does not imply enough slow variability.** In
   [2004–18](docs/a12_low_frequency.md), power beyond seven years is
   0.013244 for L0 versus 0.040709 K² for Argo. Its share of total power
   is nevertheless larger in L0. Two slow Fourier bins cannot demonstrate
   decadal skill. Earlier simulated months provide no new observations.
4. **No tested repair wins across measures.** [V04-K](docs/v04k_model_adequacy.md)
   compares the alternatives. Raw weather and prescribed donors raise
   variance but D1 still retains only 40.42% on M. Weaker damping increases
   persistence. Complete realized flux without explicit damping overshoots;
   this joint change cannot isolate radiation. Changing depth interpolation
   did not close the deep deficit. Retain the comparisons, not a tuned winner.

### Reading a result without changing its meaning

First identify what was held fixed. Follow the [support table](docs/a14_model_specification.md#4-support-and-sampling-index--f15)
to distinguish native eligibility, transport coverage, common footprints
and complete-only subsets. Map with physical volume before combining
footprint statistics by area. Check whether each product removed its own
monthly climate, which years supplied it and whether a trend was removed.
Changing that choice changes the question. A variance ratio is not a
fraction of observed variability explained at the right time and place.

Next check the clock. A field labelled by a February forcing month is
normally the completed state on 1 March, not a monthly average. A tendency
layer is the preceding integrated increment divided by actual days; no
such interval exists at initialization. Check [future replay requirements](docs/a14_future_research_design.md)
before interpreting a historical display. Rendering cadence is never the
scientific integration clock.

## Decisions and unresolved limits

Use the [audit register](docs/a13_audit_register_closure.md) for all twenty
findings. Closing the investigation did not resolve every uncertainty.
Pressure variance retained is not heating variance retained. SST feedback
is not identified as a causal layer response; observed turbulent anomalies
may already contain a cooling signal. Weather stationarity, submonthly
covariance, vertical shear, crossing-water temperature and gross exchange
are not established. Observation mapping, incomplete coverage, reused
windows and sampling clocks restrict attribution. ECCO is a model-assisted
comparator: pair heat with volume before assigning temperature work.
Do not reuse unqualified raw horizontal rankings.

Keep physical mixing separate from limiter and time-stepping losses.
The [engineering handoff](docs/a14_engineering_handoff.md) specifies tests,
not permission to rewrite the solver. Preserve historical **core-only-v1**
for exact comparison; **wet-pairs-v2** requires connected faces for slopes
prospectively. Do not relabel old outputs as corrected. Preserve
[A01b](docs/a01b_case_selection_cache_correction.md) fail-closed case
selection and cache identity checks. Historical results were verified
unaffected by that routing defect; this is not a blanket claim about
numerical equivalence. Repository revision and executed operator are
separate identifiers.

## Evidence and reproduction

Start with [instructions](AGENTS.md), this page, then the relevant
[scientific topics](PROVENANCE.md) and [experiment rows](docs/experiment_index.md).
Follow the report to configuration, implementation and sealed inputs.
[README](README.md) covers setup and legacy usage, not case selection for
a scientific comparison. The [migration record](docs/e00_documentation_migration.md)
explains the [immutable originals](docs/archive/pre_e00/README.md).
Use them for historical questions, not for standing instructions.

A clone is not a complete execution environment. Check the
[source registry](configs/m04_scientific_sources.json), local retained
receipts and [retention rules](docs/scientific_data_retention_policy.md)
before assuming availability. Some bulk products were retired, others
archived externally. Do not access the retired sibling, restore data,
reinterpret absence as verification, or substitute a new document for a
sealed predecessor. Reproduction requires the correct historical layout,
input identities and explicit version transitions.

## Roadmap

The [engineering register](docs/engineering/engineering_findings.json) controls
finding dispositions. E00 and E00b consolidated and corrected documentation;
[A14's handoff](docs/a14_engineering_handoff.md) remains frozen. E10
(reproducibility and failure containment) and E11 (end-to-end scientific
delivery) extend E1–E9 as acceptance families, not milestones.

- **E01** — Independent audit closed with 23 findings open at closure.
- **E02a-1** — Registration, CI recovery and scientific verification guards.
- **E02a-2** — Case identity, configuration ownership, forcing coordinates,
  input validation and cache qualification. Bounded qualification complete.
- **E02a-3** (complete, B) — Numerical interfaces: precision, shapes, geometry, exchange pairing and diagnostic guards.
- **E02a-4** (complete, B) — Portable end-to-end execution, output integrity and restart.
- **E02b** (complete, B) — Profiling, resource measurements and numerical equivalence benchmarks.
- **E03a** (complete, B) — Scientific cases, input resolution and execution identities.
- **E03b** (complete, B) — Shared headless scientific runner and orchestration.
- **E03c** (complete, B) — Selective restructuring, consolidation and historical isolation.
- **E03d** (complete, B) — Numerical equivalence, portability and representative-scale qualification.
- **E04a** (complete, B) — Incremental acceptance and compact history.
- **E04b** (complete, B) — Execution identity, source and input verification.
- **E04c** (complete, A) — Monitoring, diagnostics and redundant numerical evaluations.
- **E04d** (complete, A) — Advection kernels, allocation and data movement.
- **E04e** (complete, B) — Thermal graph and projection efficiency, solver screening.
- **E04f** (complete, A) — Integrated qualification and full-precision annual reference.
- **E04g-1** (complete) — Numerical fidelity calibration and Pareto selection.
- **E04g-2** (complete) — Diagnostic overhead, reporting cadence and weighted statistics.
- **E04g-3** (complete) — Solver algorithms, preconditioning and convergence tolerances.
- **E04g-4a** (complete, A) — Memory traffic, layout, allocation and native kernels.
- **E04g-4b** (complete, experimental) — Mixed floating-point precision and reduced-precision arithmetic.
- **E04g-4c** (complete, experimental) — Compiler settings, SIMD requiring flag changes, reassociation, fused and controlled approximate arithmetic, fast math.
- **E04g-4d** (complete) — Full-precision factorial qualification; Stream + Direct LU64 recommended, no default change.
- **E04g-5a** (complete) — Timestep architecture, stability, costs and bounded sensitivity.
- **E04g-5b** (complete) — Coupled calendar and uniform CFL screens, developed holdbacks and annual comparisons.
- **E04g-5c** (complete) — Daily splitting, local loss and transport placement.
- **E04g-5d** (complete) — [Paired decade and direct costs](docs/engineering/e04g5d_decade.md); retain Q6 for daily reporting and D24 for exploration only.
- **E04g-6a** (complete) — [Reporting separation and measured costs](docs/engineering/e04g6a_services.md).
- **E04g-6b** (complete) — [Lightweight execution and error attribution](docs/engineering/e04g6b_lightweight.md).
- **E04g-6c** (recommended next, not started) — Sharp painted anomalies, predictor invalidation, polar alternating memory and visual responsiveness before V04-R.
- **E04g-6d/e** (deferred) — Backend selection, final integrated qualification and adoption decisions.
  Future automatic selection: D (strict Stream + Direct LU64) on qualified
  Apple Silicon only, C (portable native + Direct LU64) on other qualified
  hosts. Check CPU/ISA, OS, compiler, library and numerical admission before
  choosing. ARM alone is insufficient. Offer reproducible explicit overrides,
  R (native CG64) for reference/reproduction and A (Stream CG64) for qualified
  bitwise execution. Record backend, compiler, solver, arithmetic and binary/source
  identity. Reject incompatible caches or resumes. Only capability absence
  permits documented pre-run D→C fallback; otherwise report incompatibility.
  Never switch mid-run or conceal scientific failure by retrying another solver.
  Historical comparison arms: original line-preconditioned CG (1e−14, reference
  and reproduction); reusable global sparse direct LU (preferred near-equivalent
  scientific candidate); three fixed preconditioned corrections (aggressive
  scientific candidate); two (interactive candidate). These are float64 incomplete solves, not reduced precision. Both fixed policies fail
  reference acceptance and remain experimental. Reject one for science.
  Consider sharing factors across forcing or ensemble members only for identical
  operators including timestep. No ensemble execution is authorized here.
- **E05** — [Storage proposal](docs/engineering/e04g1_numerical_fidelity.md#storage-proposal) — float32 archival fields, scale-offset integer packing, controlled quantisation, lossless compression, selective retention, output frequency and downstream fidelity. Distinct from float64 restart and computation; no policy change.
- **E06** — Independent engineering verification and acceptance; reserve independent holdbacks.
- **V04-R** — Interactive restoration and historical replay.
- **U01–U12** — Personal scientific understanding and consolidation in a separate interactive ChatGPT conversation.
- **V05** — Stochastic atmospheric forcing development. Later long integrations,
  ensembles, analysis and dissertation work remain conditional. The
  [future design](docs/a14_future_research_design.md) is precision planning,
  not a production requirement or evidence of predictive skill.


### Owner-approved consolidation before V05

After V04-R, use a separate interactive ChatGPT conversation with the
repository, reports, original theoretical notes and restored visual model
as appropriate. The aim is to derive, explain and independently defend the
model, assumptions, experimental decisions and conclusions. Roadmap only.

| Unit | Proposed focus | Unit | Proposed focus |
|---|---|---|---|
| U01 | Physical foundations and fixed winter layer | U07 | Argo preparation and observational evaluation |
| U02 | Governing equations and conservation | U08 | Variance, covariance, persistence and spectral analysis |
| U03 | Atmospheric forcing, pressure EOFs and regression | U09 | Experimental history and scientific decisions |
| U04 | Air–sea feedback and thermal relaxation | U10 | Model inadequacy and unresolved mechanisms |
| U05 | Ocean circulation, subduction and obduction | U11 | Stochastic modelling foundations |
| U06 | Numerical methods, finite volumes and stability | U12 | Independent explanation and mock viva |
