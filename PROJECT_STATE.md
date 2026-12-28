# Fixed winter layer · current project state

**29 December 2026 · [E00b](docs/e00b_documentation_corrections.md) complete, Outcome A (documentation).** The scientific
reference remains [A14, Outcome B](docs/a14_scientific_synthesis.md).
The next task is **E01, independent repository architecture and engineering
audit**. It has not started. No engineering redesign, new integration, parameter
change or stochastic experiment is authorized by this record.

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

The user inserted E00 and E00b after A14, superseding only its immediate sequence.
[A14's published handoff](docs/a14_engineering_handoff.md) remains intact.

- **E00** — Documentation consolidation and migration, completed. Historical
  links require their original context; no scientific implementation changed.
- **E00b** — Scientific documentation corrections and editorial verification, completed.
- **E01** — Independent repository architecture and engineering audit, next.
  The second independent fixer should inspect the actual repository directly
  or cooperate with local Codex through a documented review and implementation
  workflow. Independently compare these new documents with code, configurations
  and evidence. This page is not proof of agreement.
- **E02–E06**, conditional on E01: E02 performance profiling and numerical
  equivalence benchmarks; E03 repository restructuring and consolidation;
  E04 computational kernel and simulation optimisation; E05 storage,
  checkpointing, restart and visualisation interfaces; E06 independent
  engineering verification and acceptance.
- **V04-R** — Interactive visual model restoration and historical replay.
  **V05** — Stochastic atmospheric forcing development. Neither is active.
  Later stages concern long integrations, ensembles, scientific analysis
  and dissertation preparation. [Future design](docs/a14_future_research_design.md)
  treats four independent 250-year members with separate spin-up as
  conditional precision planning, not a production requirement or evidence
  of real-world skill.
