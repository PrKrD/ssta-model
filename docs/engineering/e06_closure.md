# E06 · Continuous historical execution and engineering acceptance

31 December 2026 · [Run instructions](command_catalogue.md#historical-execution) ·
[Architecture](../architecture.md) · [Machine results](e06_results.json) ·
[Audit register](engineering_findings.json)

**Close E01–E06 for the authenticated historical pair.** The original annual
limit was a driver restriction, not a physical limit. A researcher can now
run either one month or a continuous range, retain observations, resume and
analyse both hemispheres without importing an experiment driver. This is
qualification of a deterministic research model, not new evidence of skill,
new parameter authority, or approval of the visual simulator.

## Decision and reading path

1. [Equations](../a14_model_specification.md): temperature anomaly in K,
   geographic fixed winter depth in m. Heating positive into the layer,
   signed anomalies can reverse heat transport. Upward exchange dilutes
   toward zero subsurface anomaly; descending water exports local tracer.
   Retain γ = 16.072239642825945 W m⁻² K⁻¹ and κ = 1000 m² s⁻¹.
2. [Extraction](../../src/ssta_model/data/scientific.py) verifies originals,
   builds wet pairs and projected diffusion; [Annual24](../../src/ssta_model/data/annual24.py)
   checks labelled scores, maps and calibration before contraction.
3. [Masked transport](../../src/ssta_model/physics/masked_advection.py),
   [paired exchange](../../src/ssta_model/physics/paired_exchange.py),
   [diffusion](../../src/ssta_model/core/diffusion.py) and
   [solver](../../src/ssta_model/core/accelerated.py): reusable factors
   belong to one fixed matrix, never to an observation or another grid.
4. [Coupling](../../src/ssta_model/core/higher_order_coupling.py) and
   [month](../../src/ssta_model/monthly.py): MC MUSCL SSP-RK2 half transport,
   Crank–Nicolson thermal solve, half transport; physical 12 h ABA, not 24 h.
5. [Admission](../../src/ssta_model/prospective.py) resolves dated cases.
   [Execution](../../src/ssta_model/execution.py) owns control first, then
   B0 with its own face donors interpolated at RK times. [Services](../../src/ssta_model/services.py)
   separate work, not the physical policy. Verification retains detailed
   audit files; scientific retains signed scalar budgets and observations;
   interactive advances B0 persistently with control precomputed to month end.
6. [Collection](../../src/ssta_model/archive.py) needs position, identity,
   owned geometry, observations and a clean boundary, not mutable runner,
   manifest or busy/remaining internals. Exact checkpoints are separate.
7. [Independent reader](../../experiments/e06_verify.py) demonstrates labelled
   reconstruction, area averages, variability, paired contrasts and heat.
   Use [A14](../a14_scientific_synthesis.md) for what they mean physically.

The [architecture diagram](../architecture.md#maintained-execution-after-e04)
shows dispatch and return paths. Annual is a dates-only wrapper. Shared
construction replaces dependency on the command module and avoids creating
unused refinement runners for general science. The bounded commands keep
their independent calendars, refinement and journal contracts. No duplicate
numerical engine, new dependencies, ensemble abstraction or replacement CLI.
The portable test adapter is not a selectable surrogate for missing inputs.

## Admission and recovery

Both original 24-mode score calendars are contiguous January 1979 through
October 2026 (574 labels). Four fixed geometry products and two time-invariant
map sets impose no shorter period. The preceding marker preserves one-based
indexing, not a December 1978 PC. Index one reads the first requested score;
the final control bracket is computed, not fetched from the next month.
No cycling, future weather or artificial spin-up. A new December 1999 start
is zero even if a different integration reached that month. Observations
are instantaneous at completed intervals; the October 2026 endpoint is
1 November 00:00. The API does not append future forcing to a closed request.

Use scientific month boundaries strictly inside the original request for
checkpointing. Store the exact NPZ digest and the latest collection tip
outside the collection; retain the native build and full execution identity.
A valid prefix is not a complete request. Verify the final chain with
`require_complete=True`; a correctly hashed partial or late-start chain
does not qualify. Only a clean, matching position may append. A failed
advance is not rolled back in memory: discard the runner and resume from
trusted state. Atomic publication does not turn a lost external pin into
proof. A moved matching build is supported, not cross-version restart,
arbitrary binaries, mid-step continuation or ingestion of rounded fields.

[Calendar and interruption tests](../../tests/test_e06.py) cover illegal
labels, anchor access, 91-day leap crossing, partial clocks, owned geometry,
means, lost batch, failed write and observation-as-checkpoint. [Storage tests](../../tests/test_e05.py)
cover packing, identity and relocation. [Execution tests](../../tests/test_e04g6c.py)
cover failed builds, unavailable native, operator drift, solver mismatch and
selection. Missing original files, changed support, invalid donor clocks,
CFL and failed solves are errors, never triggers for an easier method.
See also [admission](../../tests/test_e03a.py) and [coupling tests](../../tests/test_higher_order_coupling.py).
An interrupted stage, numerical completion, independently verified collection
and published commit are four different states. A local completion receipt
alone does not establish a successful push.

## Qualification design

Starting main 42c3e25 (roadmap only) follows E05 5e6a559. Checked both state
preimages against the owner's Git and SHA-256 declarations and all 431 E05
products. Local runs/e06 holds brief, plan, declaration, original documents,
progress events, source freeze, stages, logs, receipts and recovery notes.
The [campaign](../../experiments/e06.py) froze the plan, cases and staged
tree 483e7e391800221c8d197a7c5db29de655c9996d before results. Final packaging
adds the independent reader and documentation; package, configuration,
driver and tests must still match that tree. Replay on a clean identical
checkout with the eight files, one numerical thread and unoptimised Python:
copy the [original plan](e06_plan.md) to runs/e06/plan.md and restore predecessor references, run the driver with freeze
in a fresh ignored evidence root, then five, D, C, verify, interactive,
routine, reference, visual, resume, R, first, last separately. Run the
reader with the visualization extra. New revisions have new identities;
do not overwrite originals or reuse the original pins for new campaigns.

February 2008 development and the retained five-year trajectory are **not**
unseen. December 1999–February 2000 was reserved for E06 before new results;
it is an independent calendar and fresh initial condition, not a claim
that these dates never appeared in earlier work. No retuning. January 1979
and October 2026 are single-month edge executions; admission of every label
does not imply a continuous 574-month benchmark.

## Results and physical acceptance

![January map, regional time series, residual gates and matched timings](e06_qualification.png)

- **Continuous D, February 2008–January 2013.** Six reference batches
  (11, 1, 12, 12, 12, 12 months), five checkpoint writes. Against
  [6a](e04g6a_services.md) lS originals checked by size and SHA: all 240
  field endpoints identical on active float64 bytes and inactive NaN support,
  all 120 own contrasts identical, 240 equal budget dictionaries, including
  the first benchmark year. Restarting separately after December 2008
  recovered all four January fields and budgets exactly (4.22 s admission).
- **Independent calculation.** Select PC rows by date, multiply each of
  24 maps by its own score and sum, then integrate positive-into-layer
  W m⁻² over active area and Gregorian seconds. Peak absolute discrepancy
  divided by summed absolute cell work: 2.93e−16 atmospheric and 1.10e−15
  Ekman. Recompute Δheat from 1025 × 3990 × area × H × ΔT in J:
  1.74e−16 on that scale. Peak absolute net internal diffusion 950 J
  (roundoff on basin work, not zero local redistribution). Signed north
  B0 Δheat in January 2013: −1.395e20 J. These checks are independent
  reductions of the same authenticated data, not independent observations.
- **Physical gates.** Five-year peak solver relative 1.86e−15, stage
  5.11e−15, advection 2.91e−15 (limits 1e−10); physical 1.73e−10 W m⁻²
  (1e−6), monthly 3.43e−15 (1e−8), predicted donor import error 5.69e−16
  (1e−12), actual peak absolute-face CFL .48234 (.50). The detailed
  holdback audit checks the executed graph, cell work, signed exchange,
  damping and import against the control bracket; peak cell error
  8.89e−16 K. Do not equate transport and thermal quadratures: keep
  split mismatch separate. The legacy audit flag *passed* is deliberately
  false for an evaluation solver, including Direct, even after physical
  checks return; it certifies original-policy eligibility only, not a
  Direct journal. Never promote these audits to historical v3 receipts.
- **Leap holdback.** Twelve fields per arm matched exactly across default
  D, explicit C, detailed D, persistent D, monthly reference and relocated
  scientific restart after December (one + two months). Scientific budgets
  also matched including daily routine. Verified 91 daily stamps per stream;
  maximum errors at common monthly endpoints 0.04999999 mK routine and
  4.99999 mK visual (B0 only), within half-step. Visual is display only;
  [E05](e05_storage.md) still governs statistical eligibility. This does
  not qualify a daily coupling scheme or all daily statistics.
- **Historical R.** Native CG64 at 1e−14, .25, peak CFL .24117. All four
  February 2008 endpoints match the original [5d](e04g5d_decade.md) aR
  fields. Do not require R = D. Retain the [fidelity framework](e04g1_numerical_fidelity.md)
  and decade's equal-month D50 regional RMS (µK): Gulf Stream 48.72,
  Kuroshio 5.01, Agulhas 6.70, southern limiting ten 87.41. That study
  also separates rapid obduction, current deciles, shallow/deep, boundary,
  coast and high latitude. Exact whole-field parity leaves no new regional
  discrepancy against 6a. No new temporal limit from this comparison.
- **Analysis example.** Active area means in an illustrative 30–45°N,
  280–315°E box (not a replacement for the published Gulf Stream mask);
  population SD over 60 month ends, without deseasonalising: B0 0.31679,
  control 0.47840, paired difference 0.21044 K. The difference is taken
  before the statistic. Colour scale saturates outside ±2 K.

## Cost and portability

Apple M1, macOS 13.7.8 arm64, Apple clang 14.0.3, Python 3.11.6, NumPy
1.26.4, SciPy 1.17.1, xarray 2026.9.0, netCDF4 1.6.5. One thread each
for OpenBLAS, OMP, MKL, vecLib and NumExpr. Fresh process per case on a
shared host, not a precision ranking. Admission includes compilation.
Advance includes requested outputs or bare endpoint saves and inline checks.
Total sums measured admission, setup, advance, checkpoint and final checks,
excluding interpreter launch, experiment bookkeeping and offline comparison.
Archive decimal MB excludes native build, checkpoints and audit files.
Years/h uses 12 calendar months. Middle rows are the same three months.

| Workload | Admit s | Advance s | Total s | Peak MiB | Years/h | Archive MB |
|---|---:|---:|---:|---:|---:|---:|
| R verification, February only |4.42|19.54|24.49|1013|12.25|—|
| D verification |5.07|38.63|44.07|1339|20.42|—|
| D scientific |6.90|16.34|23.62|844|38.11|—|
| C scientific |5.16|18.70|24.24|809|37.13|—|
| D interactive |5.18|14.53|20.09|828|44.79|—|
| D routine daily |5.34|18.90|25.12|884|35.83|35.28|
| D reference monthly |5.16|17.48|23.50|811|38.30|6.58|
| D visual monthly |5.13|14.59|20.58|811|43.74|1.35|
| D reference + relocation |5.19|19.90|31.09|1364|28.95|6.64|
| D five years reference |5.18|320.15|329.02|849|54.71|109.41|

Detailed integration / write / audit seconds: R 13.49 / 3.30 / 2.25,
D 28.47 / 5.83 / 3.79 (different durations). R 232 coupling solves,
1,392 transport substeps; short Direct arms 728 and 2,184; five years
14,616 and 43,848. Four LU factors per uninterrupted Direct run, none
for CG; restart rebuilds four (reported count is the final runner).
Relocation setup 5.06 s includes collection creation, copy and readmission;
the prior runner coexists briefly. Five writes 2.62 s, final checks 0.54 s.
Last four 12-month batches 61.61–68.90 s including collection work versus
[E04 annual](e04g6c_closure.md) bare science 59.44–68.07 s. No material
sustained regression apparent. Single short runs are noisy; daily versus
monthly is not a packing-only comparison. No chained speedup estimates.

A fresh virtual environment installed the editable base with the four
numerical dependencies pinned as above, not API, observations, dev tools
or plotting. Ordinary release admission and the full local and remote
checks are recorded separately in the completion receipt. CI is Ubuntu
Python 3.11/3.12 and Node 22, not the signed ocean data campaign. Same-Mac
C/D comparison and mocked capability tests are not independent production
hardware. Auto may select C when strict Stream is unavailable; explicit
D needs Darwin arm64 NEON. No native build means no maintained production
run. No Windows, other CPU production, standalone wheel or cross-platform
checkpoint guarantee. Use a matching Git checkout and original inputs.

## Audit reconciliation and engineering synthesis

The [unchanged audit](e01_independent_audit.md), [original risks](e01_original_findings.json)
and [live register](engineering_findings.json) retain each finding's exposure,
correction, reopening conditions and test/report links. E06 adds a surface
index without rewriting history. Review against current routes:

| ENG | Risk → correction and scope checked |
|---|---|
|001|CI collection → complete extras in both Python jobs; require same-SHA push evidence.|
|002|Optimised-away gates → reject optimised science; use normal Python for evidence scripts too.|
|003|Self-declared last inventory → derived journal membership and audit; collections instead bind independent tips and duration.|
|004|Placeholder indexing → real donor interval and bracket checks; new score anchor rejected explicitly.|
|005|Declared versus executed B → resolved case plus actual solver, clock and policy identity; never read base settings alone as Direct.|
|006|Historical/viewer dependencies → prepared inputs and shared runner; no display cache or old trajectory for Model.|
|007|Rival data roots → one validated original root; score/map paths remain checkout-relative.|
|008|Repeated package and order work → admission, guards and direct indexing; final recheck still required.|
|009|Stale route guidance → separate maintained, bounded and viewer instructions.|
|010|No research fixture → portable real loop and current calendar/storage tests; retained runs exercise real arrays.|
|011|Lossy scatter → verified shape and float64 state; archive rounding downstream only.|
|012|Displaced exchange → graph and rate binding before stepping; local audit, not global balance alone.|
|013|Outflow contaminating bounds → actual inflows only in stage bounds. Interactive is not a full monitor.|
|014|Repeated face accounting and overlapping timers → shared work and exclusive timers; compare like services only.|
|015|Silent required Ekman omission → finite active forcing contract; independent dated integral.|
|021|Incomplete preview key → dependency-aware preparation, not used in science.|
|022|Incomplete preview inventory → expected files and frame identities, separate from collections.|
|023|Rounded control promotion → exact lineage or recomputation; B0 never consumes packed exports.|
|024|Displayed date ahead of field → unresolved, explicitly deferred to V04-R. Physical observation times are not UI tests.|
|031|Unverified Ekman cache → four named products and dependencies upstream; no cache substitution at runtime.|
|032|Dropped predictor labels → signed pairs, calendar, modes and coordinates before extraction.|
|033|Split parent chunks → aligned preparation only; no refit during execution.|
|034|Argo versus model clock → midpoint, bounds and endpoint separated in analysis; no Argo dependency here.|

No recurrence found in the stated scopes; 22 verified, one deferred.
E00 preserved originals; E01 identified risks, E02 established verification
and input checks, E03 separated research execution, E04 measured and selected
math and services, E05 separated storage, E06 removes the year lock.
No retrospective upgrade of legacy caches, experiments or scientific claims.

[A14 acceptance](../a14_engineering_handoff.md): E1 labels and signs via
authenticated inputs and independent heating; E2 column, exchange and
constant tracer via [CN](../../tests/test_higher_order_coupling.py) and
[paired tests](../../tests/test_paired_exchange.py); E3 wet coast and seam
via [masked tests](../../tests/test_masked_advection.py); E4 polar and
refinement via [diffusion](../../tests/test_horizontal_diffusion.py) and
[attenuation](../a04a_numerical_attenuation.md); E5 physical gates above;
E6 retain scoped [V02-R](../v02r_fixed_layer_baseline.md) refinements,
quadratic checks and the rejected daily Gulf Stream result; E7 exact
boundary restart; E8 preserve [variance](../a03_spatial_temporal_variability.md)
and [pairing](../a10_ecco_pairing.md) identities; E9 measured resources.
E10 provenance and failure containment through admission, pins and recovery;
E11 authenticated data through reopened fields and figure. Inherited
evidence is not a claim to have repeated every sensitivity study.

**Maintenance debt.** Pre-report staged snapshot, physical lines including
comments and blanks, tracked Python/C/headers: core 2,676, physics 1,600,
forcing 196 (directory envelopes, including alternative paths). Seven
support modules execution, archive, representative, prospective, services,
monthly and b_case total 3,174; monthly alone 911. Data 7,772; analysis
50,859; experiments 38,284; tests 22,820; docs Markdown 54,436 including
archives; configs TOML 1,856. Not an executable dependency count. Shared
monthly reporting, old preview-named numerical helpers, the legacy audit
flag, Git-bound provenance, separate historical drivers and repeated
collection hashing for many small batches remain costs. Prefer multi-month
batches. Reproduce historical drivers at their own revisions rather than
retrofitting them. No publication restructuring here.

## M06 handoff

**Next: inventory and dependency audit only.** [E05](e05_storage.md)
estimated 99.37 GB of E04 evidence then, not freeable bytes. Follow the
[retention policy](../scientific_data_retention_policy.md).

- Keep the eight [runtime inputs](../../src/ssta_model/data/scientific.py),
  [configuration](../../configs/v04b_prescribed_subsurface.toml), package,
  compiler and dependency identities online. Exact continuation adds
  checkpoint, original binary/cache, original revision and pins. Collection
  recovery adds geometry, metadata, every batch, summaries and external tip.
- Keep original seals, receipts, source snapshots, document transitions,
  failures and compact evidence. E06 depends for verification on E05's
  completion and integrity chain, E04g-6a lS fields and summaries, 5d aR
  state files and their manifests. Preserve E06 staged tree and source
  identities, progress, all qualification stages, branches, audits, release
  and CI evidence. The final local completion manifest is the path inventory.
- V04-R needs LU64-12, 6a/6c reference and service evidence, 6b SX1
  comparisons, E05 preview lineage, real viewer assets and protected
  application inputs. Correct ENG-024 before claiming alignment. Keep
  future predictor and perturbation tests separate from science.
- Large repeated E04 trial fields, dense journals and build copies are
  **inventory candidates only**. Trace every reader first: completion
  manifests, v3 history, offline fidelity comparisons and E06 reader use
  exact paths. Missing/offline is not verified. Audit restoration and
  obtain separate authorisation before transfer or retirement. Nothing
  moved, converted or deleted. [Roadmap](../../PROJECT_STATE.md#roadmap)
  retains V04-R, separate U-series, V05 and the eventual tagged archive.

## Release gates

Local frozen suite: **1,622 passed, 12 skipped** (retained historical
inputs), one Starlette client deprecation warning. Ruff lint and format
passed on 730 files; frontend build and 77 tests passed with a bundle-size
warning. In the clean base environment a supplemental independent reduction
checked both calendar edges and all three leap-window months (largest
scaled heating or heat discrepancy 6.66e−16); all 62 December B0 daily
fields matched detailed timestamp and support within 0.05 mK. This is
supplementary regression evidence, not another holdback.

E1–E3 and E5 are qualified on the signed pair, E4/E6/E8 within the inherited
study scopes only. E7 covers exact month boundaries, E9 this host and
workload, E10 same-identity recovery, E11 the demonstrated research path.
Other production hardware is untested here. SX1 stays experimental. Visual
playback remains unresolved under V04-R. The ignored runs/e06/completion.json
is issued only after checking the committed clean-install run, upstream SHA
and successful push jobs; this report cannot itself certify publication.
