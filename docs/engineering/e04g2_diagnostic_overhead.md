# E04g-2 · Diagnostic cost and reporting cadence

**30 December 2026 · Outcome A within scope.** Keep exact reuse and full
reporting by default. The native year was 1.071× faster at unchanged
service. Optional daily detail gave 1.160× against the original but lost
short-lived features. No state discrepancy or change to physical acceptance.

[Measurements](e04g2_results.json) · [benchmark](../../experiments/e04g2_bench.py) ·
[comparison](../../experiments/e04g2_compare.py) · [analysis](../../experiments/e04g2.py) ·
[tests](../../tests/test_e04g2.py)

## Scope and clocks

The [E04g-1](e04g1_numerical_fidelity.md) publication d0810e0f51183eb6484c1af62e0d3dc3724e741c
was clean and synchronized. Verified both seals, 214 completion products,
the prior six transitions and [push](https://github.com/PrKrD/ssta-model/actions/runs/52593158346).
Completion SHA-256 ef8c40d23fd02b35d5d9c66800d740968d5724a508aaa73a1827cbaa780b4c2f.
Rechecked all three E04f pinned histories. Numerical authority is the
[uninterrupted native year](e04f_integrated_qualification.md), not a new
trajectory. Original qualification tree a350a9bec89f35a3ca53570aefd3fe013c9f38ab;
new baseline is an isolated local checkout at E04g-1. Candidate qualification
tree d9e0dd540b059fab7298f46c12ccef005196b1bb on that parent, not the
subsequent publication commit. Retain the original checkout and seals for
historical reproduction; never attach a new code identity to an old history.

Physical inputs and configuration, zero start, matched controls, full B0,
both 141 × 720 extratropical grids, fixed winter H, Annual24 and Ekman,
wet-pairs-v2, γ=16.072239642825945 W m⁻² K⁻¹, κ=1000 m²/s, float64
CN/ABA, MC MUSCL, CFL 0.25 and CG 1e−14/0 unchanged. February 2008
through January 2009, 732 half days, separate February quarter-day B0
using the same control endpoints. Same pinned native library across fresh
runs (Clang 14.0.3, -O2, no fast math or contraction); fresh dylib bytes
differ from E04f, same build key, sources, wrapper and flags. No fallback.

The historical 97.46 s advancement and 79.54 s diagnostics cover **eleven
ordinary months**, not February. Advancement is A minus observer and B
minus solver record, including mandatory convergence, stability and
synchronous boundary work. Diagnostic time sums the extracted A observer,
B record, cell increment bookkeeping and monitor; remaining coupling is
separate. Output (12.42 s) includes field preparation, NetCDF, regional
calculations and JSON, not the final performance write. Independent audit
(6.63 s) and exclusive acceptance (0.61 s) were separate historical probes.
The fresh benchmark uses built-in exclusive integration clocks, not sums
of parent and child timers. Validation→validated includes bracket checks,
auditing, proof and file hashes; only ordinary months count here because
February nests refinement. Validated→computed measures acceptance including
its children. Residual time includes import/admission, initialization,
reads, February audits/refinement comparisons, verification and loop overhead.
Use profile call times separately, not as additive wall components.

## Dependency and service decisions

| Work | Purpose and consumer | Decision |
|---|---|---|
| Fluxes, boundary controls, paired sources, implicit solves and polar reduction | Dynamics; completed endpoints feed the next transaction | Unchanged |
| True and physical residuals, CFL, stage and monthly balances, limiter checks | Safeguards; solver rejection, case audit, independent verification | Every required evaluation retained |
| RK face and cell quadrature, transport ledgers, projection, tendencies | Physical exchange, closure, regional and independent audit; not disposable telemetry | Preserve exact ordered reductions and every ledger |
| Split extrema and reduced-volume square norm | Development plus February decoded-state audit; stage extrema catch excursions | Every stage, including daily mode |
| High-mode projection, gradient RMS and two roughness statistics | Development evidence; historical stability readers expect complete rows | All stages by default; daily only at completed day boundary |
| Solver residual p95/p99 | Development distribution, not CG or rejection decisions | All solves by default; daily on last B solve per day, **not** an endpoint observation |
| Regional state quantiles, heat, process allocations, local sites | Science and reporting; full-active transport checked during verification | All regional monthly products and all local stages retained |
| Fine-step differences and their p95/p99 | Qualification gates at every positive common time | One shared sort, no skipped comparisons |

[Monthly execution](../../src/ssta_model/monthly.py) wraps actual A/B
steps. [Case audit](../../src/ssta_model/monthly_audit.py) and the
[bounded verifier](../../src/ssta_model/representative.py) check products
before acceptance. The [interactive path](../../src/ssta_model/interactive_preview.py)
has its own preview loop and reusable control identity, not this monthly
observer stack. No preview speedup claimed. Historical analyses such as
[baseline](../../src/ssta_model/analysis/fixed_layer_baseline.py) and
[convergence](../../src/ssta_model/analysis/targeted_convergence.py)
must consume full evidence. Daily records keep stage indices and use JSON
null for unsampled fields, not fabricated zeros. Coverage is checked against
the bound schedule. No new history format, weaker reader, new numerical
engine or change to retention.

### Exact changes

- [Refinement](../../src/ssta_model/analysis/refinement.py) now requests
  both tails together. The original implementation sorted identical
  absolute differences twice per nonempty mask/time. Different overlapping
  masks have different weighted CDFs; no global ordering substitution.
- [Stage monitoring](../../src/ssta_model/monthly_diagnostics.py) obtains
  strict spherical-gradient support once per runner from the authoritative
  stencil. Gather wet neighbours in native order, preserving cyclic longitude,
  latitude sign, polar exclusion, division order, hypot and weighted RMS.
  Cache index arrays, not evolving values. The trade-off is resident memory.
- Reuse fixed atmospheric, supported Ekman and prescribed diagnostic increments
  within a month keyed by actual dt. Still add at each stage in order. Never
  cache state-dependent damping, diffusion, projection or vertical exchange.
  Reuse one absolute residual vector for solver location, magnitude and tails.
- Monthly regional quantiles interpolate at cumulative weight / total;
  solver and refinement use cumulative midpoint. E04g-1 independently uses
  stable ordering and midpoint. Keep the existing sort and tie behaviour;
  selection or reordering can change the adjacent weighted interpolation
  points and floating sums. Regional masks already live on the runner.
  No broad buffer pooling, new native ABI or asynchronous writer.

### Experimental daily service

Explicit opt-in only for real bounded headless executions. Retain the default
full service for scientific reference and historical analysis. In daily mode
each control day ends on B; B0 ends after the second A of the final ABA
step. Keep expensive detail once per 2 primary or 4 fine steps. Intermediate
stages are not physical-time observations. All records of extrema and norms
remain available; no additional online averages. Physical failures still
stop at the original checks. A short-lived feature visible only in an
omitted metric can disappear entirely, not merely be detected a day late.
A controlled row permutation doubles neighbour RMS at constant extrema and
norm. An extrema-triggered fallback would miss it. Do not infer missing
stages or claim event-triggered equivalence.

## Measurements

Apple M1, 16 GiB RAM, 161 GiB free before launch. The E04f reference
suggested ~362 MB/year and ~3 GB peak; integrations ran sequentially.
One thread (including BLAS, OpenMP, vecLib, NumExpr). Host on battery;
short-run one-minute load averages 2.40–3.59; no recorded thermal warning.
New native binary warmed before timing. Each service first ran a profiled
February–March block. Unprofiled blocks alternated original/full/daily,
daily/full/original, full/original/daily. Timing starts before package
import and includes cached native admission through final verification;
excludes interpreter launch, compilation, post-run size scan, offline
comparisons and E04f's optional prefix probe. Do **not** attribute the
difference from the old 298.67 s year to these changes.

### Ranked short profile

Inclusive seconds from cProfile, both hemispheres and phases including
February refinement. Rows overlap; use the exclusive annual table below
for shares. Profiled total walls 62.91 / 56.68 / 52.59 s, about 7–8%
above unprofiled medians. Diagnostic timing is not necessarily a removable cost.

| Operation | Original calls | Original s | Full s | Daily s | Interpretation |
|---|---:|---:|---:|---:|---|
| Refinement percentiles | 3,946 | 6.42 | 3.16 | 3.18 | Shared sort; 1,974 calls left |
| NetCDF writes | 22 | 5.55 | 5.49 | 5.56 | Not changed |
| RK transport observer | 8,544 | 4.43 | 4.45 | 4.43 | 3.61 s native accumulation; needed for ledgers |
| Solver record | 712 | 4.03 | 4.00 | 2.02 | Includes distribution below |
| Stage monitor | 1,656 | 3.71 | 2.24 | 0.89 | 298 detailed samples in daily |
| Physical verification | 10 | 3.53 | 3.56 | 3.35 | Includes endpoint reads, independent audit retained |
| Solver percentiles | 712 | 3.38 | 3.38 | 1.40 | 298 daily observations |
| Gradient magnitude → cached RMS | 1,656 | 1.92 | 0.85 | 0.16 | Original excludes final weighted RMS |
| Implicit cell increments | 712 | 1.75 | 1.02 | 1.05 | Ten forcing evaluations instead of 712 |
| Thermal reduction / expansion | 8,906 / 6,178 | 1.09 / 0.72 | 0.86 / 0.49 | 0.87 / 0.51 | Includes physical use |
| Neighbour roughness | 1,656 | 0.80 | 0.75 | 0.13 | Existing centre support reused |
| JSON writer | 120 | 0.48 | 0.51 | 0.49 | No deferred writer justified |
| Regional weighted stats | 120 | 0.22 | 0.23 | 0.24 | Of which quantiles ~0.20 s |

Sorting across all callers 8.80 → 5.96 → 4.22 s; cumulative sums
0.52 → 0.35 → 0.25 s. Mask construction ~0.02 s each for domains
and static contrast support in aggregate; six high-mode setups 0.18 s
original. Solver sink dictionary/site work ~0.007 s. Projection, norms,
extrema, indexing and scalar assembly share the monitor remainder; no
isolated per-expression timing claimed. Each 101,520-cell float64 temporary
costs 812,160 bytes. Cached wet indices replace rolled fields, full-grid
derivative buffers and repeated masks. Retaining fixed forcing increments
costs two or three grids per distinct monthly step. Sharing sorted orders
across unrelated residuals or regions, native rewrites of small reductions
and streaming changes to accepted statistics were not justified.

![Repeated blocks and weighted statistics](e04g2_timing.png)

| Short block | Wall median ± MAD s | Paired speed range | Integration median s | March integration s |
|---|---:|---:|---:|---:|
| Original | 58.56 ± 0.43 | 1 | 33.72 | 11.48 |
| Full | 53.44 ± 0.37 | 1.081–1.104 | 31.57 | 10.69 |
| Daily | 49.05 ± 0.08 | 1.123–1.205 | 27.18 | 9.61 |

Horizontal marks are paired medians; March core means all March integration,
not advancement alone. Three repeats bound variability poorly. Daily's first
block was slower than the other two. Output ratios straddled one for both
policies. No serialization gain inferred.

### Annual qualification

![Annual exclusive clocks](e04g2_cost.png)

¹ Ordinary validation interval only. ² Other includes the nested February
work outside integration/output described above. All 50 product groups
including refinement are counted once. One fresh year per service; these
ratios are observations, not confidence bounds.

| Seconds unless noted | Original | Full | Daily |
|---|---:|---:|---:|
| Wall | 188.20 | 175.68 | 162.27 |
| Integration (subtotal) | 148.29 | 137.90 | 124.97 |
| Advancement | 75.68 | 74.62 | 74.56 |
| Diagnostics | 63.15 | 54.45 | 41.58 |
| Other coupling | 9.45 | 8.83 | 8.84 |
| Output | 13.43 | 13.45 | 13.24 |
| Ordinary validation | 6.05 | 5.95 | 6.17 |
| Acceptance | 0.97 | 1.02 | 1.01 |
| Other | 19.47 | 17.35 | 16.88 |
| Peak RSS GB | 2.133 | 1.453 | 1.987 |
| Output MB | 361.698 | 361.698 | 361.319 |
| Equivalent years/wall day | 459.1 | 491.8 | 532.5 |

Full wall ratio **1.071×** at unchanged service; daily **1.083×** over
full from reduced observation, **1.160×** directly against original.
Full still spends 42.5% advancing, 31.0% on diagnostics, 5.0% on coupling
overhead, 7.7% writing, 3.4% on ordinary validation, 0.6% acceptance and
9.9% elsewhere. Daily respectively 46.0%, 25.6%, 5.4%, 8.2%, 3.8%, 0.6%
and 10.4%. Transport probes alone still cost 20.02 s daily. Short peak RSS
varied 1.46–2.13 GB; do not conclude that caching saves memory. Only
~0.38 MB/year saved by daily nulls. No storage format change.

## Statistics and information loss

Exact weighted comparisons used 60,172/69,193 wet cells north/south.
Seven alternating batches of five calls on month-end arrays, excluding I/O:
February absolute refinement p95/p99 10.46/11.90 ms separately versus
5.01/6.18 ms shared. March B0 regional-style p01/50/99 on whole wet
supports 4.61/4.85 ms. These are isolated scale checks, not additive
model savings. A 256-bin equal-width histogram with within-bin uniform
interpolation cost 0.77/1.20 ms on refinement and 0.59/0.57 ms on March.
Worst March error 0.000551 K (0.273% of area SD); refinement p95 off by
0.235/0.096 µK (1.35/1.77% of SD). Synthetic isolated-tail p99 error
0.387 K; a two-cell 1:3 weight median moved by 6.64 K. Constants and
single valid support were exact, ties were not. Nonfinite values, invalid
weights, small regions and unequal weights are covered by controls.
**Reject the approximation** for accepted statistics. It changes evidence
without addressing a large ordinary regional cost. No state was advanced
using approximate percentiles.

![Loss versus sampling](e04g2_coverage.png)

Replay of E04f primary records, per phase/hemisphere/month, resetting
cadence each month and including the last endpoint. Compare to all stages,
not to a physical time average. Step = completed coupling; weekly = every
seventh day plus month end. Fine February analysed separately.

| Sampling | Primary detail rows | Largest missed gradient RMS peak K/100 km | Largest missed contrast peak K |
|---|---:|---:|---:|
| Stage | 5,856 | 0 | 0 |
| Step | 2,928 | 0.000748 | 0.0202 |
| Daily | 1,464 | 0.001325 | 0.0342 |
| Weekly | 240 | 0.00721 | 0.1945 |
| Monthly | 48 | 0.01329 | 0.2962 |

Daily missed some neighbour contrast peak in 25/48 primary cases,
absolute high-mode peak in 41/48 (largest miss 1.212e−5 K), and solver
p99 peak in 43/48 (largest miss 7.98e−13 W/m²). Mean sampled gradient
0.04715 versus 0.04613 K/100 km; stage means also weight ABA more than
control. Daily fine high-mode miss up to 5.27e−7 K. Sampling temperature
maxima only daily would miss up to 0.0797 K; **the implemented policy
therefore keeps extrema every stage**. The JSON loss section is hypothetical
subsampling even for fields actually retained. No missing value is a zero
error. Daily cannot retrospectively reconstruct split-stage behaviour.

## Fidelity and selection

Independent v3 inspection and direct decoded comparison covered all 17 new
histories: three profiled, nine timed short, three annual and two restarted
short. Each annual comparison covered 88,815,376 decoded values, each
short comparison 46,108,016, including both hemispheres, all primary
endpoints, February completed and fine states, masks, coordinates and
physical tendencies. Require finite bits including signed zero and matching
missing support. Compare deterministic JSON, excluding timing and restart
matrix reuse, binding code inventories and the separately pinned binary.
For daily check the exact null pattern first, then compare every retained
value. Both restarts stopped after February, rejected the other service
and completed March in a fresh process. Original E04g-1 verification remains
unchanged; its original-source replay requires that checkout.

E04g-1 area and volume RMS, maximum, bias and all regional B0 errors
were zero. Control, B0 and their contrast were exact, including detailed
February B0. No intra-month control signal is inferred. Identical physical
budgets, residuals, refinement rows and independent audits. Primary maximum
CFL 0.241167, physical residual 9.597e−10 W/m², true algebraic relative
9.988e−15. No change in the bounded scientific findings or evidence of
long-run equivalence beyond this test.

The [Pareto implementation](../../src/ssta_model/analysis/pareto.py)
places optimised full ahead of original for time versus state error,
observational loss and observed peak memory. Timing ordering is consistent
across short blocks; memory dominance is provisional. Daily retains 1,522
of 6,552 detailed observations and 1,522 of 3,160 tail pairs including
refinement. All heat, tendency and regional products survive. Its faster
rate trades retrospective coverage, not temperature accuracy. It is the only
point in its service class, explicitly incomparable on the full frontier.
Use full for qualification and science; daily only for explicitly labelled
exploration when the missing diagnostics are unnecessary.

## Reproduction and verification

Follow the [catalogue](command_catalogue.md) for admission, native build
pins and independent inspection. Use fresh destinations and inputs as in
E04f; never overwrite a history. Retained runs/e04g2 contains the frozen
brief and declaration, exact pre-edit checkout, host samples, timed driver,
profiles, runs, comparisons, checks and seals. The committed benchmark is
a cleaned-up single-run entry point. For example, from the checkout with
the installed environment, choose a fresh directory under runs and a
fresh native cache, then repeat with different output names:

```sh
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 MKL_NUM_THREADS=1
export VECLIB_MAXIMUM_THREADS=1 NUMEXPR_NUM_THREADS=1 MPLBACKEND=Agg
root="$PWD"; d="$root/runs/g2-replay"
mkdir "$d"
python -B -c 'from pathlib import Path; import json,sys; from ssta_model.prospective import native; d=Path(sys.argv[1]); k,_=native(d/"cache",None); (d/"pin.json").write_text(json.dumps(k.implementation))' "$d"
PYTHONPATH="$root/src" python -B experiments/e04g2_bench.py "$root" "$d/full1" full short
python -B experiments/e04g2_compare.py "$d/full1" "$manifest_sha256" full
python -m pytest -ra tests/test_e04g2.py
```

Supply the externally recorded candidate manifest SHA-256. Use base with
the E04g-1 checkout and its src on PYTHONPATH, full or daily with this
checkout; use profile, short, annual or stop then resume with the same
destination. For the retained layout, `python -B experiments/e04g2.py replay`
rechecks histories, recomputes policy tables and regenerates figures into a
new run identifier; isolated timings vary. The original profiles use
Python 3.11 pstats. The numerical comparator itself does not use a
histogram. All three figures visually inspected. No old products were
retired or converted. ENG-014 evidence extended, unchanged 19 verified
within scope and four open.

Local checks passed: 18 focused, 766 targeted, 1,468 full-suite tests,
12 unchanged skips and one existing Starlette warning. Ruff lint/format
passed on 639 files. Frontend build and 77 tests passed. Local working
footprint ~4.2 GiB including the baseline, UI test environment and retained
measurements, not all unique physical blocks. The only tracked products
are the compact summary and figures.

**One immediate recommendation: E04g-3 — solver algorithms,
preconditioning and convergence tolerances.** Investigate the remaining
implicit advancement cost without confusing it with solver reporting.
Not started.
