# E02a-1 · CI recovery and scientific verification

29 December 2026 · [Register and E01 decision](README.md) · [Roadmap](../../PROJECT_STATE.md#roadmap)

## Evidence boundary

The owner closed E01 with Outcome C at E00b
`801b2a583727659a90fa37abe21498c1a0449222` (clean main, same remote).
Engineering acceptance remains withheld. The independent Astra Pro review
used a bounded GitHub sample and E01b-01, not a complete local dependency
audit. All 23 findings were open (2 High, 17 Medium, 4 Low). The four absent
native L files were consistent with M03 according to the reviewer; no restore,
fresh archive verification or historical replay was performed. Size agreement
for 20 M04 mappings was not a hash check. Neither the review nor this work
demonstrates an invalid historical B or L result.

Original SHA-256 identities (unchanged, no redactions):

| Original | SHA-256 |
|---|---|
| [E01c-audit.md](e01_independent_audit.md) | `2028d12e02bc4ebe64e6cb3f43ce7df8403566df0e82964bacd842f90ba88cbe` |
| [E01c-evidence.md](e01_evidence.md) | `eea724d903ceacdf976f36c622ebc4387418107c6b614aaca7a336a6d3efcc25` |
| [E01c-findings.json](e01_original_findings.json) | `790c4dcc817e5b4293893ba92aff41f60d2f735141e6e3096893fec7b96b68be` |
| E01c-diagnostics.zip (local only) | `a2eecf902faa3515c4d1f0fde506a4c6c0d84a084393ff3ebc8aa43b80c4325a` |

Local `runs/e01/original/` retains all four. The 13 ZIP members were checked
for path traversal, duplicates and links; none extracted or executed. The
new tests independently reproduce the relevant checks. The public texts
were screened for private paths, credentials, personal identifiers, embedded
content and links; hardware and package observations are part of the audit.
E00b completion SHA-256 `25463f86a111bb305ccd7f4c4a606442ac5d3a8b6bf8818716b3a1be0e78faba`
and integrity `4248df8d1043108190b78166d9e3aa46a283d65fa64b7534e897f29fd053a03a`
were checked against source, tree, predecessor copies and recorded products.

## ENG-001 · A clean install, not an import workaround

[Run 52370040505](https://github.com/PrKrD/ssta-model/actions/runs/52370040505)
logged 923 items and three collection errors on **both** interpreters:
3.11 failed, 3.12 was cancelled, frontend built and passed 77 tests.
The isolated 3.11.6 environment with just `.[dev,api]` reproduced exactly
those errors. Fixed-depth response and Oleander import Matplotlib; vertical
exchange imports GSW. These were missing extras, not unavailable data,
compilers or failed numerical assertions.

Use `python -m pip install -e ".[dev,api,visualization,observations]"`
in a fresh environment. The [workflow](../../.github/workflows/ci.yml)
uses the existing constraints, prints versions and compiler, runs Ruff,
collects and runs pytest with `-ra`. Optional production dependencies stay
optional. A minimal install plus `python -c "import ssta_model"` is only
an import check. CI requires cc; the existing native equivalence tests compile
the kernel, including open and closed cases. No tests were removed or newly
skipped. A local macOS netCDF4 source build lacked headers; using pip's
`--only-binary=:all:` selected compatible wheels (netCDF4 1.6.5,
NumPy 1.26.4, GSW 3.6.19, Matplotlib 3.11.2); pip check passed.

Collection exposed **CI-FIXTURE-01**: the [spool fixture](../../tests/test_regional_paint_drop.py)
omitted mandatory connectivity. It now supplies WetFaces on its existing
all-wet grid without changing the operator or comparison. The first run
(917 passed, 34 failed, 12 skipped, one warning) also correctly rejected
33 in-process source mismatches after a production guard edit during testing.
No digest check was bypassed; the repeat used a fresh interpreter and fixed source.

## ENG-002 · Supported execution boundary

The local pre-change AST inventory counted 1,057 package assertions, 468
experiment assertions, 1,602 test assertions and 14 non-test uses of
`__debug__`. The latter include removable self-checks in A04c/A05.
`runs/e02a1/inventory.json` lists paths, functions, expressions, calls,
potential prior writes and import edges. Lexical order is not a call trace.
Calls inside assertions (including reads, checksums and status checks) can
vanish entirely. Do not rely on them for side effects in optimized code.

| Boundary at E00b | Failure if omitted | Treatment and check |
|---|---|---|
| A · [case_summary](../../src/ssta_model/analysis/recovered_baseline.py), called by B, L and postprocessing | Failed solve, rejected step, residual, CFL or wrong B quadrature accepted | Explicit exceptions; test limits, missing keys and later nonfinite samples before max |
| B · [L config, audit_case, production](../../src/ssta_model/long_historical_reference.py) | Wrong configuration, phase, step, index, geometry, forcing, digest or initial state | Explicit key gates plus package guard; mutate compact records and active state |
| A/C · [B production](../../src/ssta_model/prescribed_subsurface_experiment.py) | Archive/start before thread or source acceptance | Explicit checks before archive; failed heat mapping leaves only input |
| C · L retain_json, production, [journal](../../src/ssta_model/accepted_history.py) | Altered proof, incomplete prefix or failed convergence accepted | Reject before completion; existing atomic no-clobber, dependency and recovery tests. ENG-003 remains open |
| A–D · Other package helpers, B response audit/finalize, L aggregation and internal invariants | Loss of independent checks after candidate writes | Reject optimized package import before any submodule; retain ordinary checks and fatal validation failures |
| E/F/G · Tests, historical scripts, archived and generated code | Rewritten assertions or changed historical identity | Normal pytest only. Preserve originals; no direct execution of archives or extracted functions as supported science |

The [package boundary](../../src/ssta_model/__init__.py) rejects optimization
for **all** normal package imports, including API, viewer, writers and CLI
dependencies. This deliberately gives up optimized imports, even for pure
helpers, rather than certifying thousands of indirect calls. Static top-level
imports connect the assertion-bearing experiment scripts to that boundary
except A01 reconcile and synthetic, whose original CLI guards explicitly
reject optimization. E00 uses explicit exceptions. Historical scripts are
reproduction-only, not independent supported library APIs. Arbitrary source
extraction, custom loaders and mixed compiled code are not supported.
Ordinary execution may write unaccepted candidates before validation;
invalid physical evidence stays fatal, not an interrupted-file retry.
This does not certify every historical transaction or repair journal membership.

The frozen reader definition with synthetic JSON and an equivalent JSON
reader rejected CFL 0.5 at original line 59 normally; `-O`, `-OO` and
`PYTHONOPTIMIZE=1` returned 0.5. This demonstrates reader and downstream
acceptance exposure, **not** an unstable solver step. Historical interpreter
flags are unknown. [Regression tests](../../tests/test_verification_modes.py)
exercise valid limits, failures, preservation and real B/L CLI and library
imports. Optimized flags and environment levels 1 and 2 fail with the exact
mode error before argument processing or scientific I/O. No optimized pytest
run is used as proof. Ordinary checks retain inclusive physical 1e-6 W/m²,
relative 1e-10, CFL 0.25 + 1e-12, whole-step 1e-8 and closure ratio 1.
Empty advection remains allowed. No physical tolerance was relaxed.

## Verification and disposition

The isolated Python 3.11 run collected 964 tests: **952 passed, 12 skipped,
one warning** (Starlette TestClient deprecating httpx). The 136 focused
tests passed, including C equivalence, integrity, register, spool and all
34 mode/validation cases. Ruff lint and format passed. Local skips require
retained A02, A05b/c, A06–A12 or other offline research evidence. On
unfurnished runners the partner source and Q2b/comparison outputs can
also be absent. No CI pass certifies those inputs. See local
`runs/e02a1/` for the declaration, before copies, amendment, probe,
inventory, versions, failure and final logs, transitions and integrity.
Use a fresh interpreter after any source edit.

ENG-002 is corrected and verified within the ordinary-import boundary.
ENG-001 is corrected pending the [publication gate](engineering_findings.json):
the local `runs/e02a1/completion.json` must bind the published main SHA,
[push run](https://github.com/PrKrD/ssta-model/actions/workflows/ci.yml),
both test jobs, lint, formatting, native coverage, skips and frontend build
and tests. This prevents a self-referential receipt commit. A successful
gate yields Outcome A for this milestone only (two verified, 21 open);
missing required verification means Outcome C, not a pass. No other original
finding changes status.

Compared with E00b, changes to package code concern admission and failure
handling only. No configuration, core, physics, forcing, observation, cache
selection, retirement or archive implementation changed. Fixed late-winter H,
potential-temperature anomaly, circulation geometry, operators, integration,
precision, masks and scientific tolerances stand. Historical and corrected
advection remain distinct. Historical/replay γ stays 16.072239642825945
W m⁻² K⁻¹; future V05's 16 is not implemented. New module hashes are not
substitutes for frozen ones: use the original revision for historical source
checks. No earlier manifest or receipt was updated. E02a-2 is not started.
