# Fixed winter layer · current project state

**31 December 2026 · [E06 complete; E series closed within scope](docs/engineering/e06_closure.md).**
[Model](docs/engineering/command_catalogue.md#historical-execution) accepts continuous
inclusive 1979-01…2026-10 windows on the authenticated pair. Zero start or
exact same-request continuation; Annual remains the one-year convenience
wrapper. Five years checked against retained endpoints, not an observational
validation. **Next: M06 evidence and dependency audit**, not migration.

**[E05 complete](docs/engineering/e05_storage.md).**
[Output collections](docs/engineering/command_catalogue.md#observation-collections)
keep exact summaries and shared geometry. Reference is lossless, routine
0.1 mK steps for bulk monthly statistics, visual 10 mK for display only.
Use reference for differences, events and budgets; use only pinned float64
checkpoints for restart. No retrospective conversion or retirement.
Twenty-two engineering findings verified within scope; ENG-024 remains V04-R.


**E04 complete.** [Final integration and decisions](docs/engineering/e04g6c_closure.md)
adopt [Annual](src/ssta_model/execution.py) for new supported paired research:
float64, 12 h ABA, CFL .50, reusable Direct LU64 and scientific reporting.
Automatic D (strict Stream on compatible Apple Silicon), otherwise C (native).
Verification retains detailed diagnostics. Interactive runs the same maths,
not a scientific record. The original Annual benchmark is February 2008–January 2009
on the admitted grids; the [decade](docs/engineering/e04g5d_decade.md)
establishes near-equivalence, not identity to CG or observational skill.
Reproduce historical work with its own settings, including native CG64,
12 h/.25 for the reference. Never reinterpret existing experiment IDs.
Keep numerical and restart precision at float64. No mixed precision,
relaxed arithmetic, daily or 18 h adoption.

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
At E04 closure, nineteen were verified within scope and four open.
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
executed. **γ = 16 W m⁻² K⁻¹** is a rounded candidate for V05 only.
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
- **E04g-6c** (complete) — [Final execution integration and E04 closure](docs/engineering/e04g6c_closure.md), including backend selection and final qualification.
- **E05** (complete) — [Storage optimisation, output architecture and archival qualification](docs/engineering/e05_storage.md).
- **E06** (complete) — [Generalised execution, independent qualification and closure](docs/engineering/e06_closure.md).
- **M06** — After E06 qualification, audit completed engineering evidence
  for external archival before U01–U06. Identify exact paths, dependencies,
  recovery steps and reclaimable space. Keep required inputs, compact evidence,
  original seals and replay dependencies available. Verify external copies
  and test restoration before proposing local retirement. This roadmap entry
  authorises no transfer or deletion. Follow the [retention policy](docs/scientific_data_retention_policy.md).
- **U01–U06** — Study the physical model, governing equations, forcing,
  circulation and numerical methods. Use these foundations to choose
  demonstrations and controls for V04-R.
- **V04-R** — Restore the visual simulator first on full-fidelity
  LU64-12, retaining historical replay. Then integrate and evaluate
  [SX1-12 and SX1-24](docs/engineering/e04g6b_lightweight.md) for fast interaction
  and rapid exploration respectively. Invalidate and reseed predictor history
  after external edits; handle discontinuous donors and missing or incompatible
  restart history. Stress sharp positive/negative paint, Gaussian and single-cell
  anomalies, repeated strokes and frequent reseeding, polar checkerboards,
  stiff thermal modes, Gulf Stream and rapid obduction, coasts and artificial
  boundaries. Correct ENG-024 and test playback alignment, pause, restart and mode switching. Assess actual visual
  fidelity, latency, rendering, sustained responsiveness and throughput with
  and without frequent perturbations. Neither approximation passes scientific residuals.
- **U07–U12** — Use the restored model to examine observations, statistics,
  experimental decisions and limitations. Cover stochastic modelling and
  finish with an independent mock viva before V05.
- **V05** — Further scientific development and validation, including stochastic atmospheric forcing and the damping-policy decision (16 versus the established 16.072239642825945 W m⁻² K⁻¹). Later long integrations,
  ensembles, analysis and dissertation work remain conditional. The
  [future design](docs/a14_future_research_design.md) is precision planning,
  not a production requirement or evidence of predictive skill.


- **Final dissertation/publication preparation** — Preserve the complete repository
  on a permanent `research-archive` branch at a tagged commit, then streamline
  main for lightweight reproduction with consolidated documentation and a prominent archive link. No history rewrite or parallel development.
  Do not perform this consolidation during engineering.

### Owner-approved consolidation before V05

Use a separate interactive ChatGPT conversation for both study blocks.
After M06, work through U01–U06 using the original notes and repository.
After V04-R, continue with U07–U12 using the reports and restored visual
model. Practise derivations and active recall throughout so the researcher
can independently explain and defend the model, assumptions and conclusions.

| Unit | Proposed focus | Unit | Proposed focus |
|---|---|---|---|
| U01 | Physical foundations and fixed winter layer | U07 | Argo preparation and observational evaluation |
| U02 | Governing equations and conservation | U08 | Variance, covariance, persistence and spectral analysis |
| U03 | Atmospheric forcing, pressure EOFs and regression | U09 | Experimental history and scientific decisions |
| U04 | Air–sea feedback and thermal relaxation | U10 | Model inadequacy and unresolved mechanisms |
| U05 | Ocean circulation, subduction and obduction | U11 | Stochastic modelling foundations |
| U06 | Numerical methods, finite volumes and stability | U12 | Independent explanation and mock viva |
