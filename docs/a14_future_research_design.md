# A14 · Future research design, not an execution plan

[Scientific synthesis](a14_scientific_synthesis.md) · [State and masks](a14_model_specification.md) · [Acceptance contract](a14_engineering_handoff.md)

The approved sequence is A14 → E01 independent architecture and engineering
audit → E02 profiling, benchmarks and equivalence → E03 restructuring and
consolidation → E04 kernel and simulation optimization → E05 storage,
checkpoint, restart, headless and visualization interfaces → E06 independent
acceptance → V04-R → V05 → long integrations, ensembles, analysis and
dissertation. E02–06 depend on E01. Nothing downstream is initiated.

## V04-R · Four modes that must not be confused

| Mode | Scientific contract |
|---|---|
| Historical replay | Read sealed outputs or identify a verified reproduction. Display the original case, clock, parameters, operator and provenance, including core-only-v1 where executed. Never silently regenerate missing layers or substitute corrected results. |
| Corrected prospective | Separate run ID, wet-pairs-v2, protected selection/cache and explicit deviations. Not the historical movie. |
| Interactive exploration | Mark exploratory from the first intervention. Record user changes and their physical times, seed or initial field and resulting branch. No promotion via appearance. |
| Headless integration | Same scientific schedule without the renderer; authoritative states, diagnostics and restart checkpoints independent of wall time. Compare at identical accepted boundaries. |

Preserve the [V02-R viewer contract](v02r_fixed_layer_baseline.md): 61
boundaries through 1 February 1984, T in K and seven K/day layers (atmosphere,
anomalous Ekman heating, damping, advection, exchange, diffusion and net).
Tendencies are preceding real-month averages of actual increments, unavailable
at initialization. Keep original active-area overlap, support flags, unrounded
float64 picking, missing cells and fixed symmetric scales based on area-weighted
99.5th percentiles of absolute completed values. Show saturation, never clip
scientific values. Preserve date switching, layer selection, pause, clear and
restart, static and original pinned cases, and separation of the four synthetic
Paint Drops from physical validation. Do not revive archived registrations as
current experiments.

Display mode, forcing month, state timestamp, H, units, scale, support and
case/operator identity. Record all [manifest fields](a14_engineering_handoff.md),
including forcing basis and actual scores, control, transport, donors, γ, κ,
initialization, masks, budgets, numerical settings and any gaps. Historical
experiments, audit references, E benchmarks and historical replay retain
γ = 16.072239642825945 W m⁻² K⁻¹. A replay speed multiplier changes wall
seconds per simulated day. Frames per wall second affect drawing only; model
seconds advance solely by accepted numerical steps. Label visual interpolation,
never score it. Dropped frames, pauses and seeking must leave headless states
and accumulated heat unchanged.

## V05 · Identify the target before choosing a generator

A useful first question is whether the ocean can produce long memory under
a specified **distribution** of atmospheric variability. A stochastic path
should not be expected to trace the observed dates. Historical emulation,
atmospheric realism and improved ocean statistics are separate tests.

| Objective | What would answer it | What it cannot establish |
|---|---|---|
| Conditional Annual24 emulation | Reproduce joint score and applied heating distributions relative to chronological Annual24 | Unrepresented weather, autonomous innovations or ocean truth |
| Observed weather statistics | Evaluate raw turbulent and wind channels on unused contiguous observations, including regimes | Removal of SST feedback merely by matching statistics |
| Repair missing structure | Demonstrate held residual structure outside the chosen response maps, then improve physical tendencies and contrast | Improvement by multiplying pressure variance alone |
| Memory and forcing timescales | Change serial dependence at controlled marginal variance and separately controlled integrated power | A unique natural ocean damping coefficient |
| Slow model behaviour | Converged ensembles under explicit stationary or scenario assumptions | Validated decadal prediction without new observations |

### Three conditional investigations, in order

1. **Establish targets and information limits (F04/F05/F14/F16).** Freeze
   definitions, calendar masks and primary metrics before selection. Use
   Annual24 emulation as a feasible null, not an assertion that it is adequate.
   Repeat the [A07](a07_air_sea_feedback.md) feedback logic inside training:
   lag estimates depend on weather memory, sampling, epoch and denominator.
   Do not add a separately estimated feedback to already coupled flux without
   identifying which response was removed. Conditional emulation can proceed
   without claiming independent atmospheric noise; an autonomous branch needs
   a credible identifying design and held flux and layer-response checks.
   Test the September 2007 SST source transition, early/late and common
   open-water masks, provisional months, monthly timestamp offsets, seasonal
   covariance and raw versus detrended spectra. Do not infer a breakpoint
   from coincidence. If nonstationarity persists, restrict the target epoch
   or specify an explicit scenario rather than pooling by default.

   For a repair claim, the [A13](a13_audit_register_closure.md) H2 gap remains.
   With fold-trained fixed response maps B and positive weight W, project
   held raw fields y using Π = B(BᵀWB)⁺BᵀW. Compare squared W error of Bp
   with the sum of squared (I−Π)y and Πy−Bp terms. Verify the audit's relative
   1e−9 identity for nondegenerate cases. Keep cross terms under other weights,
   separate channel norm from heating of the sum, and inspect complex coefficients
   within uninterrupted fixed-mask blocks. More than half out-of-span in four
   of five folds rules out a memory-only repair claim for that target under
   the proposed screen. This is **unscored**. B Sₚ B* bounds instantaneous
   forcing spectra, not state covariance rank. Neither [P72 nor realized F72](a05_atmospheric_basis_and_truncation.md)
   is this oracle.

2. **Compare the simplest adequate temporal laws on forcing first.** N0:
   chronological scores and exact held-month scalar response as a transfer
   control. N1: calendar-conditioned independent draws of whole joint score
   vectors, not independent channel or hemisphere shuffles. N2: seasonally
   aligned intact 3/6/12-month blocks to test memory; no estimated correlation
   across artificial joins. N3 only if needed: stable regularized common-factor
   autoregression or continuous-time process observed as monthly averages.
   Test both equal monthly variance and equal integrated covariance; they
   drive different slow responses. Consider a joint residual branch only with
   held evidence, signed dependence and physical support, never independent
   white filling. No statistical method is selected here.

   Reserve a chronological last block, buffer lags and fitting windows, use
   nested contiguous training/validation, fit climates, trends, bases, signs,
   scales, feedback and shrinkage inside training. Never concatenate separated
   blocks for spectra. Historical reuse means internal generalization only.
   Score pressure, flux W/m² and applied K/day separately, covariance of
   turbulence and Ekman including twice their cross term, hemispheric phase,
   spatial contrasts, H groups, seasons, tails, lags 1/2/3/6/12 and absolute
   band power. Prespecify failure criteria and selection multiplicity. Reject
   a gain in amplitude alone if structure, drift or held performance fails.

3. **Only then test ocean response.** Pair variants with shared innovations
   for contrasts but use independently generated member streams for precision.
   Record seeds, generator version, initialization, transient removal and
   checkpoint state. Separate the intended V05 γ = 16 W m⁻² K⁻¹ convention
   from historical identity by a labelled chronological bridge, not an
   undocumented change during optimization. Keep prospective wet-pairs-v2,
   fixed H, matched reservoirs and zero donor as explicit controls. Apply
   identical observation operators; evaluate distributions of local, regional
   and departure variance, spatial coherence, persistence, spectra, drift and
   work rather than path correlation with unrelated weather. Compare against
   both historical forcing and qualified mapped observations. A successful
   emulator may preserve a poor ocean fit; report both results.

### Long records and stop rules

Justify spin-up separately using sustained convergence of multiple initial
conditions and deep/regional statistics relative to ensemble spread. Diagnose
instability and drift before pooling. Separate sampling, calibration and
structural uncertainty; shared weather is not independent replication.
[A12](a12_low_frequency.md) suggests four independent 250-year **analysis**
members only for its synthetic examples, excluding spin-up. Reassess bias,
precision, effective independent cycles, slowest features, storage and restart
cost under the chosen law. Longer continuous members may be essential;
more short members do not improve their frequency resolution. Never infer
decadal or interdecadal observational skill from this design. Neither this
limitation nor inadequate historical amplitude invalidates the original
long-timescale scientific question.
