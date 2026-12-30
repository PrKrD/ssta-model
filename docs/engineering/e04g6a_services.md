# E04g-6a · What does reporting cost?

31 December 2026 · [Measurements](e04g6a_results.json) · [Services](../../src/ssta_model/services.py) · [Trials](../../experiments/e04g6a.py) · [Profiles](../../experiments/e04g6a_profile.py) · [Comparison](../../experiments/e04g6a_results.py) · [Tests](../../tests/test_e04g6a.py)

**Prefer scientific for routine D50 research where monthly scalar budgets
and fields suffice.** It needed 59.06 instead of 112.55 integration seconds
per paired year. Its five-year monthly budgets were identical to the full
reference. Removing the remaining scientific ledgers saved another 9.74 s
per year for interactive use. No automatic selection, production adoption,
visual frontend or change to the historical CG64 12 h/.25 default.

## Evidence and controls

Started on clean main at `c768f9f1cc4b39491d7c70937f8576c96bccc322`,
matching remote main. Verified [5d](e04g5d_decade.md), [its CI](https://github.com/PrKrD/ssta-model/actions/runs/52808304855),
tree, 43,395 completion records, live preimages and predecessor seals
(completion SHA-256 `c08ecf350c3c07047f22b6bac33542675e5fa0818197b7df3b47d4eb00e1b266`).
Retained original v2/v3 evidence, old document and implementation bytes
and exact live hash transitions. The new qualification tree binds the
staged package and driver, not a claim that the parent contained them.

All D50 trials use the same [4d D](e04g4d_full_precision.md) strict Stream
SIMD, reusable Direct LU64, full float64 state, SSP-RK2 MC MUSCL, absolute
face CFL ceiling .50, 12 h ABA with two 6 h transports around one CN solve.
Each uses both 141 × 720 hemispheres, the signed Annual24 series, exact
zero start on 1 February 2008, wet-pairs-v2, fixed late-winter H, original
mean circulation and Ekman heating, κ=1000 m²/s, γ=16.072239642825945
W m⁻² K⁻¹, ρ=1025 kg/m³, cp=3990 J kg⁻¹ K⁻¹, paired exchange and zero
incoming subsurface anomaly. Each runs **its own control** before B0;
the entire monthly bracket is interpolated at the original RK times.
No predicted, omitted or externally replayed control in the timings.

## Contract and use

Choose [Service](../../src/ssta_model/services.py) once with `configure`
on a fresh admitted runner **before** binding its transport implementation,
CFL schedule and solver. Reporting does not choose those. Use a separate
runner for each phase and hemisphere. The compact API currently targets
fixed-H historical CN/ABA control and B0 with a checked evaluation solver,
not arbitrary production cases. The [driver](../../experiments/e04g6a.py)
shows the complete binding and output adapter.

| Capability | Verification | Scientific | Interactive |
|---|---|---|---|
| Advance | Existing month and independent verification | `scientific_month` | `Interactive.begin`, then one `advance` per interval |
| Solver | Full records, physical and algebraic residuals, percentiles | Every physical residual, maxima and solve count | Every physical residual, no solver history |
| Transport | Actual RK fluxes and cell quadrature | Same RK stages, scalar directional fluxes and exchange | Envelope, CFL and net transport guard only |
| Accounting | Stage and monthly ledgers, tendency maps and cell closure | Stage and month closure, scalar heat terms, independent source-duration and import checks, stage extrema | No coupled heat or exchange report |
| Observation | Existing fields, sites, monitors and selectable detail | Owned completed-field callback, monthly endpoint and summary | Owned current `snapshot()`; no scientific files |
| Evidence | Detailed development and scientific verification | Routine research with recorded input, service, implementation and restart identity | Exploration only; not scientific evidence |

Verification retains the full audit, not a reduced cadence labelled full.
Scientific returns a fresh endpoint and record. The optional callback
receives the one-based completed interval and a copy. Request verification
instead when local tendencies, RK cell closure, gradients, mode traces,
individual solver diagnostics or independent file-level audits are needed;
monthly endpoints cannot regenerate those without replay. The research
adapter writes uncompressed float64 endpoint arrays and JSON with trial
identity and state digests. Persist both phase endpoints, current calendar
position and manifest. Restart rechecks identity and both endpoint digests
and rebuilds factors. This is not a crash-safe production journal.
No compact output is marked independently verified or accepted.

Interactive owns its field and solver, copies the supplied initial state
and donor face means, and commits a field only after a complete advance.
At a month boundary supply the next actual matched bracket. No extrapolation,
out-of-order month, failed solve or invalid state is allowed. Treat errors
as a failed run, not permission to change backend. A snapshot is an owned
copy, not a borrowed scratch buffer. Use the same prepared geometry and
factors across calls; no UI or painted-field contract is implied.

## Dependency and cost audit

The original [coupler](../../src/ssta_model/core/higher_order_coupling.py)
controls physical clocks and monthly budgets. The [monthly observer](../../src/ssta_model/monthly.py)
also reconstructs diagnostic fields. Neither weighted solver percentiles nor
stage roughness determines the step. The solver result, residual guards,
control bracket, prescribed sources, CFL substep count and every RK stage
do. Retain them. Costs below are exclusive annual baseline seconds except
where noted. Short profiles are instrumented; do not add nested times.

| Work | Seconds | Finding and change |
|---|---:|---|
| Solver records |19.55|A second sparse matvec, norms, weighted residual sort and metadata describe a completed solve. Percentiles consumed 3.06 of 3.55 s across 480 profiled records. Omit the record path entirely in compact runs, not the physical residual.|
| Stage monitor |11.06|960 short-run samples took 2.22 s; neighbour rolls, gradients, projection and norms do not feed evolution. Scientific reduces extrema and worst closure online. Interactive keeps operational guards.|
| Cell diagnostics |10.74|Full per-cell process increments, projection, diffusion and transport maps support independent local closure. Scientific uses the actual stage scalar ledger, not endpoint-derived tendencies.|
| Face probes |8.15|No second limiter pass was needed: the native kernel already exposes borrowed reconstructed values. Scientific precomputes signed weights and opening indices and reduces each live RHS before buffer reuse. 2,880 observations fell from 1.39 to 0.31 profiled seconds. Interactive uses plain masked transport.|
| Coupling remainder |13.19|Includes valid-cell gathers, repeated source powers, stage scales, projection, dispatch and admission work. Reuse fixed monthly powers and stage vectors. Verification also consumes the exact diagnostic CN midpoint once, avoiding 960 reduced gathers in the short profile. Verification remainder 7.94 s.|
| Advection and thermal excluding observers |21.16 + 28.70|Face reconstruction, clocks, boundary interpolation, linear solve, independent face residual and guards remain. Do not equate this sum to pure arithmetic.|
| Writing and offline-style in-run audit |16.02 + 9.97|Full NetCDF maps, ledgers, decoding, independent source/damping and local checks retained for verification. Compact runs avoid constructing them, not just writing them.|

The [stepper](../../src/ssta_model/core/diffusion.py) computes the physical
residual from face differences even with its diagnostic sink absent.
Compact calls enforce both original thresholds explicitly, not just the
experimental runaway guard. A finite wrong third solve with a success
status failed in **both** compact services before the next observation.
Tests also make a disabled solver record or stage monitor fatal if called.
No residual subsampling, thinning of verification percentiles, approximated
boundary values or state aliasing. Avoided a second native physics loop:
the existing RHS still needs two packed bins; disabling the ledger does
not make those scratch arrays optional. Scalar dot products change the
order of diagnostic sums, never an update. Rejected further removal of
guard work for this milestone. Optional reporting is not a new solver.

![Annual measurements and original cost decomposition](e04g6a_cost.png)

## Direct annual comparison

Apple M1, 16 GiB, arm64, Python 3.11.6, NumPy 1.26.4, SciPy 1.17.1.
One numerical thread; AC at all measured launches, no reported thermal
warning. Short warm-ups and profiles, then H–B–V–S–I and I–S–V–B–H
in fresh processes. February 2008–January 2009, 366 days. Two observations
per arm: median ± median absolute deviation, not a confidence interval.
No CPU reservation. B uses the [5d driver](../../experiments/e04g5d.py)
with reuse disabled and its original reporting on the current package;
the shared source-sum helper is refactored, not a frozen old binary.
H uses the [isolated E04f checkout](../../experiments/e04g6a_history.py),
original implementation and admission pin, not a product of past ratios.

| Service | Integration s | Wall s | Integration vs B / H | Wall vs B / H | Median peak MiB | Files MiB |
|---|---:|---:|---:|---:|---:|---:|
| H historical |206.65 ±0.07|286.27 ±0.41|—|—|1686|344.94|
| B existing D50 |112.55 ±2.07|145.48 ±2.16|1 / 1.84×|1 / 1.97×|1753|235.75|
| V verification |107.69 ±1.62|140.77 ±1.99|1.05 / 1.92×|1.03 / 2.03×|1866|235.75|
| S scientific |59.06 ±0.19|64.69 ±0.19|1.91 / 3.50×|2.25 / 4.43×|1081|37.44|
| I interactive |49.32 ±0.21|54.88 ±0.22|2.28 / 4.19×|2.65 / 5.22×|1080|0.30|

**Only B→V preserves full reporting.** H→B includes previous engineering,
backend and subcycling changes; [5d](e04g5d_decade.md) separately measured
1.30× reference→D25 and 1.19× D25→D50. V→S and V→I are 1.82× and 2.18×
integration with intentionally smaller contracts. H includes historical
publication and refinement in wall time. These wall ratios are not
like-for-like production gains.

Each D50 year has 2,928 solves, 8,784 RK2 steps (H 17,568) and identical
requested observations: monthly endpoints plus dense February B0.
Full services write observations; compact services hash dense observations
in memory. Integration includes service-specific observation work;
compact timers also include monthly input preparation. Wall includes
admission, preparation, output and final rechecks, not process imports,
offline cross-comparison or benchmark summary serialization. S setup
5.10 s, endpoint/record writes 0.061 s; I setup 5.10 s, no scientific
writing. I files are benchmark evidence only. No hidden full audit in
either compact wall. Four LU factors cost ~1.5 s inside integration;
B matrix setup including LU 1.64 s. Compact runs time LU separately,
not matrix assembly alone. No cold compile. Independent comparisons run
after timing.

S saves 84% of annual bytes and 38% of median process peak versus B.
RSS includes interpreter and prepared inputs and varies materially
(B 1,396–2,111 MiB); V does not establish a memory saving. Short traced
warm thermal-call peaks 6.67 MB B versus 4.77 MB compact. First masked
transport step 3.37 MB B, 4.21 MB S including new cached weights,
3.34 MB I; the surrounding cell ledger allocation is outside that probe.
Traced allocations are not total native memory.

## Five years and physical checks

No annual resets: February 2008–January 2013, 1,827 days, 240 phase/domain
months per service. Compare with authenticated continuous 5d D50, not a
second redundant decade. Each compact trajectory matched **354 unique
completed fields** by float64 byte digest (240 endpoints plus 114 additional
February fields). Checked initial and donor digests, exact observation clocks,
actual CFL and substep totals, 14,616 solves and 43,848 RK2 steps. Full
annual B and V also reproduced the original deterministic stage, monitor,
solver and transport records excluding timings, decoded tendencies and
164 fields including two window starts. H matched the corresponding R
fields. A fresh scientific process resumed from January 2009 and reproduced
all four February 2009 endpoints exactly. This is evidence at saved times,
not a hash of every unsaved intermediate array.

All 240 scientific monthly budget dictionaries matched exactly, including
the heat components and residual maxima. Stage extrema and worst closure
also matched. Largest physical residual 1.731e−10 W m⁻² (limit 1e−6),
relative 1.860e−15 (limit 1e−10); peak stage, transport and monthly
relative errors 5.11e−15, 2.91e−15 and 3.43e−15. Maximum actual CFL
0.48234 or less. Analytic bracket import error ≤5.69e−16 relative.
Directional RK accounting versus summed full cell maps differed by at
most 360,448 J and 2.59e−14 scaled; split mismatch scaled to the larger
gross upward term, not its near-cancelling difference. Comparison used
1e5 J + 1e−11 times scale; no change to physical acceptance. This
supports integrated heat and exchange interpretation, not recovery of
unrecorded spatial maps.

![Sustained cost and warm latency distributions](e04g6a_latency.png)

S: 305.42 s integration, 311.98 s wall, **57.70 years/hour** or 5.86
simulated days/s, 186.71 MiB. I: 258.61 s integration, 264.87 s wall,
**67.96 years/hour** or 6.90 days/s. Peak RSS plateaued near 1,096 and
1,098 MiB respectively; bounded observation here, not a leak proof.
Benchmark logs grow with samples; the interactive session itself keeps
only the active state, clocks, inputs, workspaces and factors.

After month one, alternate odd advances and even advances plus an owned
snapshot. 1,798 calls per row per condition. Milliseconds, p50 / p95 / p99:

| Half day | Advance | Advance + snapshot |
|---|---:|---:|
| Control N |8.44 / 11.81 / 16.64|8.44 / 11.68 / 15.92|
| Control S |9.55 / 12.83 / 20.07|9.54 / 12.95 / 21.26|
| B0 N |20.64 / 28.72 / 46.77|20.64 / 30.08 / 47.24|
| B0 S |25.52 / 34.60 / 67.63|25.53 / 34.75 / 63.72|

Snapshot alone 0.022 / 0.037 / 0.226 ms; 400 repeated same-state copies
median 0.018 ms. Warm paired equivalent rates 7.29 and 7.30 days/s,
indistinguishable in noise. These exclude monthly preparation, rendering,
serialization and user input. B0 latency assumes both matched donor endpoints
already available; a monthly control must first be evolved, not skipped.
Outliers reached 194 ms. No promise of a particular frame rate.

I spent 28.23 s in thermal work (17.25 linear) and 19.77 in advection
per year. Their ~48 s sum is a practical lower estimate with unchanged
checks, not a bare mathematical kernel benchmark. S adds scalar accounting
and coupled validation. Further gains now depend more on the solve and
transport than on disabling more Python reports.

## Reproduce

Use the [5d local dependencies](e04g5d_decade.md#reproduction), signed
inputs, original 4d reconstruction, build caches and the Git-matched package.
Use a fresh ignored runs/e04g6a destination; never overwrite existing
evidence. The local declaration supplies the recorded parent SHA for
reduction. Record date, uptime, power, thermal state and memory pressure
per measured tag. Early profiles precede final service selector wiring;
their source snapshots are retained locally. Instrumented times are not
used for speedups.

```sh
set -e
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 MKL_NUM_THREADS=1
export VECLIB_MAXIMUM_THREADS=1 NUMEXPR_NUM_THREADS=1 MPLBACKEND=Agg
python -B -I experiments/e04g6a_history.py sH
for t in wS wI wV wB; do python -B experiments/e04g6a.py "$t"; done
for t in pB pV pS pI; do python -B experiments/e04g6a_profile.py "$t"; done
for t in yH aB aV aS aI bI bS bV bB zH lS rS lI; do
  (date; uptime; pmset -g batt; pmset -g therm; memory_pressure -Q) > "runs/e04g6a/$t.host"
  case "$t" in
    *H) python -B -I experiments/e04g6a_history.py "$t" ;;
    *) python -B experiments/e04g6a.py "$t" ;;
  esac
done
python -B experiments/e04g6a_results.py
python -B experiments/e04g6a_figures.py
python -m pytest -ra
```

[JSON](e04g6a_results.json) summary pairs are median/MAD; raw trial times
seconds, storage and RSS bytes, latitude/longitude grid temperatures K,
energies J. Latency lists are count, p50, p95, p99, max in ms. An absent
audit cost means not performed, never passed. No large histories tracked.

**Next investigation: E04g-6b**, evaluate lightweight numerical combinations
against these fixed service contracts. Keep sharp inputs and visual stress
in 6c, selection and adoption in 6d/e, archival formats in E05.
