# E03b · Shared headless scientific runner

**29 December 2026 · Outcome B.** The package runs and restarts the portable
pair without an experiment driver. Both retained hemispheres passed real
construction on NumPy and native, **not integration**. The qualification
preserves the [E1–E11 contract](e02b_equivalence.json) and
[A14 interpretation](../a14_scientific_synthesis.md). It establishes neither
historical replay nor representative throughput.

## Reference and scope

Before editing, verified clean main and remote at
abf19846694eba4194220da504009c3b078771a4, [E03a](e03a_case_and_input_architecture.md)
completion SHA-256 4d54dfbb036476708f0f1c833a2f2431d0bf4771567cab4bf54b8b5191027130,
3,048 products, source and authorized transitions, and
[push 52423877527](https://github.com/PrKrD/ssta-model/actions/runs/52423877527)
(1,291 passed, 15 skipped per Python job; frontend 77). The local
runs/e03b declaration records the original imports, ownership, comparison,
negative controls and rollback. Compared Git archive bytes with the clean
checkout, checked coverage and bound imported files to Git blobs. About
205 GB available; budget below 1 GB, no datasets or long histories copied.

The old [adapter](../../experiments/e03a.py) depended on
[test orchestration](../../tests/portable_history.py), the fixed-layer driver,
long-reference audit and their observation, display and preparation imports.
Those paths remain for compatibility, not as the candidate executor.

| Owner now | Responsibility |
|---|---|
| [Admission](../../src/ssta_model/prospective.py) | Resolve pinned cases, ordered plan, prepared arrays, source set, configuration and loaded native implementation. The external adapter keeps its additional three source commitments. |
| [Headless](../../src/ssta_model/headless.py) | Construct and compare four effective runners, initialize, resolve same-member brackets, advance in schedule order, verify candidates, publish and re-enter under one writer lock. |
| [Month](../../src/ssta_model/monthly.py) and [diagnostics](../../src/ssta_model/monthly_diagnostics.py) | One existing monthly algorithm, observers, solve and flux ledgers and writer. Historical callers import the moved definitions. Only omitted legacy arguments select historical defaults, locations or forcing. |
| [Physical checks](../../src/ssta_model/monthly_audit.py) and [portable checks](../../src/ssta_model/portable_audit.py) | Shared independent audit, exact monthly contract and additional analytical qualification gates. [Array construction](../../src/ssta_model/qualification.py) is separate. |
| [Accepted history](../../src/ssta_model/accepted_history.py) | V2 draft, marker, committed head, predecessor and file hashes. An optional final guard runs after marker durability and before publishing the head. No schema change. |

The full package remains part of source verification even where modules are
not imported. The names core.preview and data.preview identify reused
array-only factories and projection helpers, not a requirement for an
application, export or cache. The portable interior probe at zero-based
(row 2, column 5) is the active prescribed test source and independent
first-step CN check, not an observation site. The runner checks its location;
real preflight takes no sites. No production sampling policy is inferred.

## Supported commands

Use unoptimized Python in an [editable Git checkout](../../README.md#start-locally)
with the [frozen TOML](../../configs/v04b_prescribed_subsurface.toml). From its
physical root, use separate absolute, non-symlink destinations:

```sh
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 MKL_NUM_THREADS=1
export VECLIB_MAXIMUM_THREADS=1 NUMEXPR_NUM_THREADS=1
python -m ssta_model.headless portable --backend numpy --output "$PWD/runs/pair-np"
python -m ssta_model.headless portable --backend native --output "$PWD/runs/pair-c" --cache "$PWD/runs/pair-build"
python -m ssta_model.headless preflight --backend numpy --output "$PWD/runs/check-np"
```

For native, use a compiler and a **nonexistent private cache** initially.
Retain the first printed implementation JSON line independently as a trusted
pin. On subsequent native commands supply the same cache and
`--pin /absolute/path/to/implementation.json`, including for native preflight
with its own output. A cache sidecar alone is insufficient. Neither backend
falls back. Normal commands verify HEAD; staged qualification trees are
restricted to the Python qualification workflow, not an exposed CLI option.

Repeat portable with identical arguments and identity (plus the native pin)
to resume or verify completion. Under output/ expect inputs.json, two zero
initial NetCDFs, eight monthly directories with states, tendencies, ledgers
and independent proofs, and accepted/committed records. Only a verified
full prefix reports success. Incomplete unaccepted writes are accounted
for separately; complete candidates are re-audited. Identity, membership,
dependency, physical or lock errors stop execution; never remove a marker
to force restart. Preflight writes only preflight.json and a lock in a
fresh destination. There is no ocean launch, arbitrary configuration,
B1, replay, quarter-day or legacy core-only-v1 option.

In Python pass the result of `prospective.admit` to `headless.runners`
for construction; `headless.run(absolute_root, admission)` accepts portable
plans only. The CLI supplies `qualification.inputs` only in portable mode.
[Scientific paths and pins](../../src/ssta_model/data/scientific.py) require
supplied native and E3 coarse files under data/processed/cnes_cls22_candidate
(or the canonical M04 data root) and the original hemisphere EOF and runtime
pairs under runs/scientific_analysis/v03b_expanded_seasonal_forcing and
v03b2_expanded_annual_forcing. No aliases, retired sibling or observation inputs.

## Invariants and evidence

| Quantity | Unchanged contract |
|---|---|
| State | Float64 potential-temperature anomaly (K), zero initially, NaN off active support; geographically varying late-winter H (m) fixed in time. |
| Heat | γ 16.072239642825945 W m⁻² K⁻¹, κ 1000 m² s⁻¹, ρ 1025 kg m⁻³, cp 3990 J kg⁻¹ K⁻¹. Original Annual24 normalization and paired heating, positive into layer. |
| Dynamics | Same wet-pairs-v2 signed east/south transports, Ekman and geostrophic contributions, divergence-paired obduction sink with zero incoming anomaly, subduction export and control-interpolated inflow. Control omits transport and exchange. |
| Clock and solver | Calendar months, 43,200 s CN thermal step; full ABA with two 21,600 s transport halves, CFL 0.25, CG rtol 1e-14, atol 0, maximum 500, relative/budget limits 1e-10/1e-6. Unchanged projected diffusion, cap, conductance, splitting and guards. |

Separate fresh interpreters loaded archive and checkout respectively; module
paths and source fingerprints were checked against distinct trees. Both used
one pinned native build (binary SHA-256
391852b4ae9da4cc3368d9a7966fd3e471663bd67f699ac27f2c4cd6144ec2bb).
For each backend: three uninterrupted 6×12 histories, three fresh completed
re-entries, and fresh resumes after north February control alone and after
all four February transactions. Every prior marker remained identical.
Order was month, north then south, control then B0. L_control/L0 are storage
labels only. February and March 2008 had 58 and 62 half-day steps.

All ten [matched comparisons](../../experiments/e03a_compare.py) passed:
140 files each, eight ordered transactions, exact float64 finite bits including
signed zero, missing masks, coordinates, clocks, initial and all completed
states, differences and tendencies. Checked dependency and verification
membership, stable JSON including signed exchanges, solver/advection,
monitor and physical records. Independently recomputed quadratic allocations,
changes and errors matched bitwise for all 80 transactions. Maximum cell
closure 3.331e-16 K, relative heat change error zero and relative boundary
import error 3.078e-16. Five [cross-backend comparisons](../../tests/test_portable_history.py)
passed existing criteria. First March north control matrix reuse was true
uninterrupted and false after February restart on both backends; retained in
matched comparisons. No relaxed thresholds.

Excluded elapsed counters, receipt times and revision-specific source and
adapter identity from scientific equality, not from verification. Compared
admitted inputs, cases, native build and request directly and checked each
source inventory, receipt chain and container hashes against its own run.
Initial reference timing harness miscounted the re-entry sentinel as a
negative history length; corrected the harness and repeated re-entry without
replacing products. No scientific difference.

[Shared controls](../../tests/test_e03b.py) cover settings, phase, hemisphere,
member, sites, donor activation, schedule, backend, edited forcing, incorrect
clock, missing or mismatched brackets, source/configuration drift, changed
loaded implementation, conflicting writers, altered manifest, bad prefixes,
missing/extra/changed products and stale identities. A change to H after
durable marker eight prevented head eight; seven heads survived and re-entry
re-audited the complete candidate. The isolated CLI ran twice from another
cwd with only package, config and Git metadata; forbidden imports and both
optimized modes were checked. [E03a](../../tests/test_e03a.py) retains actual
source and binary substitution controls. Existing journal tests cover partial
writes, proof damage and crash points.

Real preflight: north and south 141×720, both phases on both backends.
All 240 scheduled keys, controls, effective cases, geometry, masks, forcing,
initial, operator and exchange fingerprints matched E03a. Verified the new
binary separately from the prior build's binary, with identical source,
wrapper, build key, flags and compiler. Month entry was trapped; zero steps.
Admission, construction and verification took respectively 2.060/0.708/0.253 s
NumPy and 1.876/0.705/0.266 s native (single observations).

## Cost and remaining risk

[Exclusive clock and sample](../../experiments/e02b/common.py), serial fresh
processes, fixed threads above, warm pinned native library. Medians in ms
over three full trials per backend; reference → shared. Admission, run and
re-entry are separate inclusive samples. Component rows cover admission plus
run with child spans subtracted; do not sum them with totals. Split includes
in-step accounting other than separately timed stage monitoring.

| Region | NumPy | Native |
|---|---:|---:|
| Admission | 112 → 129 | 151 → 167 |
| Run excluding admission | 2156 → 2471 | 2031 → 2525 |
| Run MAD | 142 → 32 | 97 → 91 |
| Construction exclusive | 7 → 7 | 7 → 7 |
| Split / monitoring | 425 / 210 → 408 / 202 | 370 / 204 → 381 / 205 |
| NetCDF / monthly JSON | 90 / 71 → 84 / 68 | 87 / 72 → 89 / 69 |
| Inventory / month source scan | 348 / 162 → 724 / 130 | 340 / 166 → 735 / 127 |
| Prepared input records | 34 → 67 | 29 → 68 |
| Prefix traversal / receipt validation | 51 / 165 → 45 / 143 | 48 / 146 → 47 / 150 |
| Publication exclusive | 105 → 129 | 106 → 136 |
| Re-entry excluding admission | 149 → 147 | 141 → 145 |

A separate full candidate prefix verification took 70–76 ms across ten
histories. The runner is slower here. In addition to eight unchanged Python
scans, measured admission-through-completion inventories rose from 13 to 29
(262 files/4,075,863 bytes versus 265/4,080,893 per inventory); prepared
hemisphere records rose from 26 to 58. Added pre-compute and last pre-head
checks explain 16 inventories. Real admission plus construction and final
verification made six hemisphere product-set checks plus two extraction sets:
eight files totaling 257,811,994 bytes per paired pass, four logical passes,
excluding decoder reads. These are logical bytes, not measured disk traffic.

For n uninterrupted transactions the pre-accept prefix lengths are 0…n−1.
Add n new validations and n final checks: n(n+3)/2 receipt validations,
44 measured at n=8, ten prefix calls including startup and final. Weighting
the actual receipt sizes by reuse gives 730 file/dependency hash reads
(~20.08–20.10 MB), excluding journal metadata. A single completed restart
is linear in history; cumulative validation is quadratic even at fixed
transaction size. Source passes are linear in transactions for fixed package
size. E04 must distinguish repeated prefix reads from observer cost and
demonstrate equivalent corruption detection before changing either. No
global extrapolation or optimization.

## Verification, disposition and rollback

Local Python 3.11: 491 targeted passes including 27 shared controls;
1,333 collected, 1,321 passed and 12 skipped in the full suite. Exact skip
reasons (retained evidence) and the Starlette TestClient deprecation matched
E03a. Ruff passed lint and format (615 files). A first collection exposed a
missing historical StageMonitor re-export; restoring it kept the old profiling
import intact. Syntax-tree checks also matched the original advancement and
stage monitoring bodies apart from imports and the baseline calendar flag.

Reproduce with the commands above, `python -m pytest -ra tests/test_e03b.py`,
the complete `python -m pytest -ra`, `ruff check .` and `ruff format --check .`.
For cross-revision work use separate clean checkouts and output roots,
the same trusted build and thread settings, and interrupt via the run hook
after computed positions 0 and 3. Compare output directories, not receipts
from different identities. Local runs/e03b contains the declaration, trial
scripts, raw clocks, comparisons, preflight manifests, transition hashes,
integrity seal and post-publication receipt. The latter binds exact CI and
commit identities without embedding a self-reference here.

[Register](engineering_findings.json): 13 verified, five partial, five open.
ENG-005 retains representative qualification at E03d; ENG-006/007/009 retain
historical separation and documentation at E03c, deployment at E03d.
ENG-008 remains partial and ENG-014 open at E04. No original audit rewrite,
historical correction claim, E06 holdback use or change of scientific lineage.
For rollback use the pinned E03a checkout separately with its original
dependencies and fresh destinations. Keep both sets of receipts and all
historical outputs; never cross-resume or rewrite a manifest.

**Recommended immediate next action: E03c — selective restructuring and historical isolation.**
