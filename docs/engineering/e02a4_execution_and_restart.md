# E02a-4 · Portable execution, output integrity and restart

**29 December 2026 · Outcome B.** The two-month synthetic pair can support
bounded E02b comparisons. It cannot establish representative ocean-model
throughput. No historical integration, optimization, viewer change or E02b
work was undertaken.

## Reproduction and baseline

From an ordinary, unoptimized Python 3.11 or 3.12 checkout with the
[documented environment](../../README.md#start-locally), run:

```sh
python -m pytest -ra tests/test_portable_history.py tests/test_accepted_history.py
python -m pytest -ra
ruff check .
ruff format --check .
```

The [fixture](../../tests/portable_history.py) needs no observational
files, credentials, frontend, personal paths or network. A C compiler
enables native comparison. The [tests](../../tests/test_portable_history.py)
use disposable temporary roots. For separate inspection run
`python -m tests.portable_history runs/e02a4-inspect` with a fresh destination.
The same command resumes that member. Do not point it at historical data.

Preflight: clean main, tracking and remote all at
`2677b73d05c247c09134d8e489ac985fded84661`, 200,284,540 KiB free.
Verified [E02a-3](e02a3_numerical_interface_safety.md) completion SHA-256
`b7a583281a342270cb4f0141b60c6cb8d361f27afeb64c4f2ec86edf1859d12e`,
tree, source and product hashes, original document transitions and
[push 52402526112](https://github.com/PrKrD/ssta-model/actions/runs/52402526112)
(1,190 passed, 15 skipped per Python, frontend 77, build and style passed).
The original 23 findings stood at 11 verified, 3 partial and 9 open.
Local `runs/e02a4/` holds the prior copies, declaration, original probe,
test logs, final/summary.json with per-case numeric records and receipt
hashes, transitions, integrity, Actions and publication receipt. The final
receipt is outside Git to bind the actual commit without self-reference.

## ENG-003 · Reproduction and correction

Reviewed E01a_guard_checks.py in the retained E01 package. Its historical
source pins are not the live checkout; the independent probe used the
unaltered E02a-3 implementation. In **both** one- and two-record chains:

| Final condition | Original prefix | V2 |
|---|---|---|
| Complete | 1 / 2 | 1 / 2 |
| Changed listed bytes, deleted listed file, wrong identity, truncated JSON | rejected | rejected |
| Empty file map with changed state (E01 defect) | 1 / 2 | rejected |
| Omitted state, diagnostic, dependency or verification; extra hashed member | 1 / 2 | rejected |
| Failed audit or modified timestamp without successor | 1 / 2 | rejected |
| Absent last receipt | 0 / 1 | rejected when commit exists |

These are synthetic corruptions. A predecessor digest protected earlier
markers but not the last. Independent historical seals and the
[analysis reader](../../src/ssta_model/analysis/long_reference.py) provide
stronger protection where they independently bind receipt bytes and the
specific products consumed. They do not prove every historical tail valid.
No historical discrepancy was found or historical receipt rewritten. Use
the original revision for v1 journals; no silent upgrade or fallback.

### Required transaction

The [L contract](../../src/ssta_model/long_historical_reference.py) and
[N caller](../../src/ssta_model/fixed_depth_sensitivity.py) derive exact
sets from phase, hemisphere, consecutive calendar index and refinement
schedule. The fixture uses L-style internal labels only. The mandatory
14 products are states and tendencies NetCDF, plus JSON for execution,
performance, budget, physical exchange, solves, stages, monitor, advection,
regional results, heat content, quadrature roundoff and local histories.
L and the fixture add the independent physical audit; N carries the audit
in the receipt. The general writer's optional detailed stage file is not
part of these transactions.

Dependencies are the previous same-phase endpoint plus, for coupled
months, both control endpoints. L-style initialization uses one shared
zero file per hemisphere (duplicate paths collapse); N constructs zero
without a file. Scheduled verification adds the corresponding quarter-day
set plus the half/quarter result and physical comparison. L uses month
names and N uses indices for comparison files. Unscheduled verification
sets must be empty. Only the transaction directories and specified proof
and dependency paths are members, not arbitrary neighboring files.
Finder metadata and atomic publisher scratch names are not products.

The [journal](../../src/ssta_model/accepted_history.py) requires a contract.
Admission checks exact names, regular nonempty files, containment without
symlinks, size, SHA-256, audit pass, version, case identity, key and prior
digest. The physical auditor checks calendar, source set, phase, geometry,
forcing, donor, stage schedule, coordinates, units, precision, coverage,
state and tendency semantics and signed ledgers **before** publication.
Restart checks committed bytes against the accepted hashes, not a rerun of
the science. A candidate's NetCDF accepted attribute alone confers no
journal status.

Under an exclusive local writer lock, flush products and parent directories;
atomically publish a prepared receipt; hard-link the no-clobber marker;
then publish and flush a separate immutable commit per position binding
its key and receipt SHA-256. Remove the preparation link after commit.
The contiguous committed prefix is authoritative. The next prepared link
without a commit must match any linked marker, be revalidated and explicitly
finished. A surviving preparation link after commit is harmless. Reject
gaps, unknown markers, stale commitments, changed dependencies and missing
committed receipts. These are local POSIX filesystem guarantees, not a
distributed lock, fault-tolerant storage or an external anti-rollback
anchor. Coordinated deletion/replacement of all evidence of a suffix
cannot in general be detected locally.

## ENG-010 and ENG-005 · What actually ran

The adapter substitutes sampling sites, synthetic input admission and a
distinct two-month identity. It reuses the [frozen resolver](../../src/ssta_model/b_case.py)
for physical and numerical settings, not the historical input identity.
The standard 60-month B path and its authenticated forcing checks remain
unchanged. The fixture fingerprints prepared arrays, operator, forcing,
code, member and effective cases; execution and reload compare separately
against those identities. The [monthly runner](../../src/ssta_model/fixed_layer_baseline.py)
itself performs the actual steps, cell observer, solver diagnostics,
NetCDF and JSON writes. No solver or writer is replaced for a positive run.

* Two manufactured 6 × 12 hemispheres, latitude 90 to 85 or −85 to −90
  degrees, cyclic 30° longitude, zero-based row y and column x. Area
  10⁸(1+(x+y)/100) m²; fixed H = 50+x+2y m. One dry corner away from
  each reduced pole. Thermal-only fringe around the 2 × 6 core. Wet-pairs-v2,
  zero meridional transport, 100 m³/s east across core and open faces,
  200 at (2,5); D = +100 there and −100 next door. Incoming λ = 100/(AH)
  only at the former. Outgoing local water causes no extra concentration sink.
* Synthetic Annual24 first-mode turbulent and Ekman maps (10+x+y, 1+y)
  W/m² with scores 1,2 north and 3,4 south. January is a placeholder,
  not a donor or forcing interval. Zero incoming anomaly, no prescribed
  reservoir heat. The nonzero matching donor is a separate
  [bounded control](../../tests/test_numerical_interfaces.py), not B1 replay.
* Shared zero on 1 February 2008. Month → north/south → control/coupled.
  February: 2,505,600 s, 58 pieces to 1 March. March: 2,678,400 s,
  62 pieces to 1 April. Each control takes B = 43,200 s. Coupled ABA
  uses 21,600 s advection halves around the full CN step, offsets
  0/0/21,600 s relative to each piece. No concatenation of operator clocks.
  The matched control supplies full-month interpolation brackets.
* Float64 K, ρcₚ = 1025 × 3990, γ = 16.072239642825945 W m⁻² K⁻¹,
  κ = 1000 m²/s, CG relative tolerance 10⁻¹⁴, CFL cap 0.25. No change
  to thresholds, algorithms or historical γ through V04-R. Future V05
  γ = 16 is not implemented. Separate local Apple clang 14.0.3 build,
  unchanged C source, compiler flags and hashes in the declaration.

### Results and independent checks

| Forcing month | Hemisphere | Control volume mean K | Coupled volume mean K | Largest absolute difference K |
|---|---|---:|---:|---:|
| February | North | 0.202060478 | 0.201998781 | 0.000203201 |
| February | South | 0.608601182 | 0.608421717 | 0.000647902 |
| March | North | 0.599542701 | 0.599250392 | 0.000718261 |
| March | South | 1.374636614 | 1.373911788 | 0.001821512 |

These are regression values, not observations. Direct checks use QΔt/(ρcₚH)
with volume-weighted cap projection, the CN cell balance at (2,5) including
diffusion and midpoint damping, integrated source energy Σ AQΔt, and
ρcₚΣ AHΔT. The first inflow integral is the triangle under linear control
interpolation starting at zero; monthly imports use the two endpoint mean.
The two signs of D, zero donor, cooling work, conservative diffusion and
endpoint quadratic allocation including numerical residual are checked.
Companion tests exercise constant tracer, matching donor and pure damping.
E02a3-OBS-01 remains: a differently rounded manufactured donor can trip
the net budget floor. No threshold changed. An initial independent CN
check incorrectly assumed March also began at zero; using the actual
previous endpoint fixed that check, not the solver.

Maximum whole-month relative residual **3.553e−15**, cell closure
**3.331e−16 K**, boundary import relative error **3.078e−16**, physical
residual **5.521e−11 W/m²**, stage relative **2.460e−11**, CFL **0.001027**.
Each run had 8 transactions, 480 thermal steps and 480 advection halves.
The independent reload checks returned endpoints, all 59/63 samples,
elapsed seconds, time/latitude/longitude order, inactive NaNs, cap, fringe,
K/day increments and actual bounds. The additional February north control
ran 116 quarter-day pieces and compared 58 common endpoints. This is not
spatial convergence. NumPy, native and resumed decoded scientific arrays
and stable records were exactly equal here. Container bytes, setup reuse,
environment and timing fields are not scientific equivalence criteria.

## Interruption matrix

| Observed cut | Durable count | Candidate and verified recovery |
|---|---:|---|
| Before first advance | 0 | absent; start once |
| Execution record only, truncated state, state before diagnostics | 0 | each archived separately with accounting; recompute unaccepted work |
| Complete output, validation entry, validated before receipt | 0 | re-audit same candidate; state hash unchanged |
| Prepared before link; linked before commit | 0 | revalidate and finish; no accepted work repeated |
| Commit before cleanup; immediately after control | 1 | retain commit, continue coupled |
| Between hemispheres | 2 | continue south control |
| Between months; hard process exit | 4 | new interpreter restores March from February, first four hashes unchanged |
| During restart hash verification | 4 | no new acceptance; verify again |
| Complete | 8 | same ordered history, no duplicate, skipped or reset interval |

[Journal tests](../../tests/test_accepted_history.py) also cover false
audits, recomputed heads over wrong inventories, traversal and links.
Wrong dates, configuration, rates, donor, solver status, CFL, closure,
nonfinite states, copied control state and wrong bracket fail; failed
science is not missing work. The separate lock contender was refused.
A different member cannot adopt the first member's directory. The clean
child ran with a temporary home and unrelated working directory. Existing
[partial-month tests](../../tests/test_targeted_convergence.py) cover
aligned start/stop with the original month clock, not a durable submonth
checkpoint. E05 owns that extension and large-scale failure testing.

## Decision and E02b boundary

[Register](engineering_findings.json): 13 corrected and verified, 3 partial
and 7 open. ENG-003 is corrected for v2; ENG-010 for the portable runner.
ENG-005 gains writer and control evidence but remains partial for complete
native command/configuration ownership at E03. ENG-006/007 are unchanged.

| Route | Eligibility and limits |
|---|---|
| Frozen synthetic pair, control and wet-pairs-v2 NumPy/native | Eligible for bounded comparisons using the recorded input, source and build identities; no global scaling claim |
| Complete synthetic output and completed-month restart | Eligible as separate end-to-end fixture measurements including audit and reload; distinguish cold setup, computation, I/O and verification |
| Other prepared scientific inputs | Only individually authenticated, equivalent kernels after matching masks, case, forcing and operator; first qualify representative scales and full command before claiming throughput |
| Historical B/L, legacy core-only-v1, mixed-layout commands | No end-to-end eligibility. Require original sources, exact inputs, historical operator and separate replay authority |
| Viewer, browser, full-scale storage | Not qualified; separate E05/V04-R work |

E1–E3, E5–E8 and E10–E11 are demonstrated on the manufactured route,
partial beyond it (notably historical identity, native commands and scale).
E4 and E9 are deferred. E06 retains independent held cases. No later
milestone is started by this decision.
