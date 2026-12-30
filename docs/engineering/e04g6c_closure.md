# E04g-6c · Maintained execution and E04 closure

31 December 2026 · [Run the pair](command_catalogue.md#maintained-paired-year) ·
[Architecture](../architecture.md#maintained-execution-after-e04) ·
[Measurements](e04g6c_results.json) · [Benchmark](../../experiments/e04g6c.py) ·
[Tests](../../tests/test_e04g6c.py)

**E04 is complete for the admitted annual pair.** Use scientific reporting
with strict Stream SIMD and reusable Direct LU64 (D), or native scalar
transport with the same solver (C), at 12 h/.50. Historical reproduction
remains native line-preconditioned CG64 (R), relative tolerance 1e−14,
absolute zero, 12 h/.25. Use the original journal command for original
reporting and refinement. No existing configuration or experiment ID changed.

## What E04 established

The aim was to make paired integrations practical without confusing speed,
physical fidelity and reporting coverage. The [baseline](e02b_performance_baseline.md)
identified repeated verification, face work, solver diagnostics and writes,
including nested clocks. E04a–b replaced repeated prefix and input work with
incremental receipts, protected resident inputs and full end checks. E04c–e
shared reconstructed faces, compiled ordered accounting, thermal fluxes and
projection, and reused fixed systems. [E04f](e04f_integrated_qualification.md)
measured 1.52× native end-to-end versus E03d in its own matched comparison.
Do not multiply that ratio into later results.

[E04g-1](e04g1_numerical_fidelity.md) distinguished arithmetic differences,
step sensitivity and scientific signal. Full monitoring catches events daily
sampling misses. [Solver trials](e04g3_implicit_solver.md) favoured one sparse
factor per fixed operator over repeated CG iterations. The [float64 factorial](e04g4d_full_precision.md)
selected strict consecutive-face SIMD, not reassociation, cached reciprocals,
mixed precision or fast math. C and D agreed; neither is bitwise CG.
[Clock trials](e04g5d_decade.md) retained both 6 h transports around one
12 h CN solve while halving transport work. Ten continuous years gave
2.513 µK area-weighted B0 RMS discrepancy against R, without progressive
drift in that test. Daily coupling failed winter frontal gates, Q6 omitted
noon samples, 18 h complicated alignment. No new timestep is proposed.

[Service separation](e04g6a_services.md) recovered the cost of weighted
residual sorts, stage gradients and cell maps when those products were not
requested. Over five years both compact services matched all 354 compared
fields; scientific matched 240 monthly budgets. These are reporting results,
not a reason to loosen the solver. Direct **integration** comparisons to
reconstructed E04f in that campaign were 1.92× verification, 3.50× scientific,
4.19× interactive. The [separate SX1 campaign](e04g6b_lightweight.md)
measured 5.22× for SX1-12 and 6.93× for SX1-24, with five-year relative B0
area RMS differences from LU64-12 of 0.00005368% and 0.04276%. Both exceed
scientific residual limits. Neither is selectable here.

```text
Annual integration speed / reconstructed E04f  (higher is faster)
6a  historical               ████                         1.00×
    verification             ████████                     1.92×
    scientific               ██████████████               3.50×
    interactive              █████████████████            4.19×
6b  SX1-12 experimental      █████████████████████        5.22×
    SX1-24 experimental      ████████████████████████████ 6.93×
```

Each block uses its own measured historical denominator; the bars do not
measure the incremental effect of replacing LU by SX1.

## What was integrated

[Annual](../../src/ssta_model/execution.py) requires a source-matched Git
checkout, native compiler, package dependencies and signed scientific inputs.
It has no experimental imports or dependency on old results. Existing
admission checks the case, grids and strict native build; the supported
NumPy/SciPy installation supplies float64 arrays and SuperLU. Auto tries D
on Darwin arm64 with a positive NEON capability probe and a loadable strict
build. Missing capability or build/load failure permits C **before stepping**.
Invalid FP mode, failed physical checks or changed inputs stop the run.
No automatic R or NumPy fallback. Explicit D fails if unavailable.
Run identities include compiler, flags, sources, binaries, resolved policy,
base cases and input fingerprints. The [solver](../../src/ssta_model/core/accelerated.py)
uses MMD_AT_PLUS_A ordering and zero pivot threshold on the original scaled
matrix. Each phase/grid builds one global factor on first use; the shared
stepper also prepares its original line factors once, unused by Direct.
No ensemble sharing. Rebuild on restart; reject a second system or an
incompatible saved identity. The [service contract](e04g6a_services.md#contract-and-use)
still distinguishes operational checks from independent physical audits.
Detailed Direct files retain the evaluation marker and are not accepted
production journals. Use verification for local closure, stage investigations
and individual residuals, not an inferred reconstruction of omitted fields.

## Integrated year

Started at verified main `5227ebc4b3ccfcfeb25653dde73b66254838eaba`.
Checked the predecessor tree, successful push run 52850183876 and 5,656
completion records (receipt SHA-256
`8bdff29748b045852e05ccb8492720d4ea04fbc9475fa328a849a24dca3218b4`).
Preserved old bytes, source trees, transition hashes, measurements and
completion evidence under ignored `runs/e04g6c/`. No retirement.

Apple M1, one numerical thread, serial fresh processes, no exclusive access.
February 2008–January 2009, 366 days, both 141 × 720 grids, zero start.
Same Annual24 forcing, fixed winter depth, wet-pairs-v2, original mean
circulation, Ekman heating, κ=1000 m²/s and γ=16.072239642825945 W m⁻² K⁻¹.
Each arm evolves its own thermal control. B0 uses both control endpoints
at the physical RK times, paired exchange and zero incoming subsurface
anomaly. No observational validation or new geometry qualification.

| Backend / service | Setup s | Integration s | Write s | Audit s | Wall s | Peak MiB | Years/h | Days/s |
|---|---:|---:|---:|---:|---:|---:|---:|---:|
| R verification | 5.17 | 179.21 | 15.73 | 10.83 | 212.64 | 1515 | 16.93 | 1.72 |
| D verification | 5.99 | 105.72 | 15.73 | 10.80 | 139.92 | 1772 | 25.73 | 2.62 |
| D scientific, first | 6.24 | 68.07 | 0.035 | — | 75.03 | 874 | 47.98 | 4.88 |
| D scientific, repeat | 6.40 | 59.44 | 0.038 | — | 66.27 | 863 | 54.32 | 5.52 |
| C scientific | 5.25 | 64.48 | 0.043 | — | 70.17 | 847 | 51.30 | 5.22 |
| D interactive | 5.31 | 51.69 | — | — | 57.50 | 869 | 62.61 | 6.37 |

Setup includes admission and new builds; first factorisation is inside
integration. Detailed clocks use the monthly timers plus separately timed
audit and endpoint reload. Compact integration includes monthly preparation;
scientific hashes February B0 callbacks and writes monthly float64 arrays
and JSON separately. Interactive has no scientific writer; snapshots sampled
at month end. Wall includes final checks, not imports or offline comparisons.
Rows need not sum. R is current reference execution, **not** reconstructed
E04f with refinement and publication. Same-workload speedups below do not
imply equivalent reporting. These are individual runs, not confidence bounds.

**Equivalence.** All 48 endpoints per run matched their retained 5d
counterpart byte for byte (R against R, all others against D50). Each
scientific run also matched all 48 budget dictionaries against both 6a
and integrated verification, and all 116 February completed B0 field
digests against 6a. Checked the 96 historical state files and the 6a
comparison record against their completion seals. After an explicit D
February checkpoint, auto resumed on D and matched four March fields
and budgets exactly. Real C and D ran on the same Mac; selection tests
and synthetic CI do not establish numerical equivalence on another host.

Every run made 2,928 thermal solves. R used 17,556 CG iterations and
17,568 RK2 steps. Accelerated runs used four global factors and 8,784
RK2 steps. Full records show four matrix builds and no rejected solves.
Verification saved 34% wall time versus R but used more peak memory.
Scientific repeat and interactive delivered 3.21× and 3.70× R wall
throughput with reduced reporting. In a separate February probe the first
interactive step (both hemispheres, donor preparation and cold systems)
took 2.79 s. The remaining 57 paired steps took 45.15/46.34 ms median/p95;
north snapshot 26.10/34.68 µs. Month-entry stalls matter for V04-R.
No rendering, paint or latency guarantee.

**Timing check.** Relative to 6a's 107.69/59.06/49.32 integration seconds,
verification was 1.8% faster, the first scientific run 15.3% slower and
interactive 4.8% slower. The first run overlapped short local checks.
Thermal and transport timers both increased (31.45/25.56 s vs 27.93/21.62
in 6a block a). Removed a duplicate monthly operator check already done
by shared coupling, stripped unused C compiler probes and strengthened
library, identity and factor checks. The scientific repeat and
restart/latency probes use this final tree. February rechecks on that tree
also matched all four fields and budgets per arm for D verification, C
scientific and R. No equation or schedule changed.
The repeat recovered 28.11/21.86 s and total integration within 1% of 6a.
The spread includes host variation; do not attribute it to the removed
check or infer a precise D/C ranking. Machine results distinguish source
trees, binary identities and original/repeated runs; zeros for unrequested
audit or output are not evidence of those checks.

## Reproduction and handoff

From the checkout after installation, with the [thread settings and inputs](command_catalogue.md#bounded-real-qualification),
use fresh destination names. The benchmark alone requires retained 5d
and 6a comparison evidence. It binds the staged source tree for qualification.

```sh
for tag in S I V C R; do
  python experiments/e04g6c.py "$tag" "repeat-$tag"
done
python -m pytest -q tests/test_e04g6c.py tests/test_e04g6a.py
```

[Register](engineering_findings.json): 19 verified within scope. ENG-014
retains full-service verification; reduced services explicitly omit work.
E05 owns open ENG-021–023 (preview preparation dependencies, incomplete
result inventories and rounded control reuse). Start with monthly fields,
summary serialization and detailed NetCDF write/read cost, keeping restart
and reference bytes separate. No compression, chunking or precision change
here. E06 retains consolidation and independent qualification. V04-R owns
ENG-024 playback alignment, LU64-12 restoration, then SX1 stress and visual
testing under edits, restarts and donor changes. See the [roadmap](../../PROJECT_STATE.md#roadmap).

**Local checks.** All 11 new tests passed; repository suite 1,602 passed,
12 skipped, one warning. Ruff lint and formatting passed (715 files).
Frontend 77 passed. These checks do not replace E06.
