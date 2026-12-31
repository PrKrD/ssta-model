# Which route should I use?

For prospective science start with the **[historical execution](#historical-execution)**, not the viewer or
a historical baseline. The [scientific reference](../a14_scientific_synthesis.md)
defines the interpretation; [the index](../experiment_index.md) records why
each earlier route exists. A retained command is not permission to rerun it.

## Install and run

From a clean Git checkout in an unoptimized Python 3.11 or 3.12 environment:

```sh
python -m pip install -e .
root="$(pwd -P)"
python -m ssta_model.headless portable --backend numpy --output "$root/runs/portable-numpy"
python -m ssta_model.headless preflight --backend numpy --output "$root/runs/preflight-numpy"
```

The first command after installation advances **synthetic states only**.
The second needs retained science inputs and never steps. Use absolute,
non-symlink destinations. Repeat portable unchanged to resume or recheck.
Use a fresh destination for each preflight. For native choose
`--backend native`, a different output and `--cache` pointing to a new
private directory. Preserve the printed implementation JSON independently;
for reuse pass that file via `--pin` and the same cache. A working C compiler
is required. See [the build and restart contract](e03b_shared_scientific_runner.md).
The module and C source ship in the wheel, but the verified command requires
the matching checkout, configuration and Git source identity, not a wheel alone.

For all tests install `python -m pip install -e ".[dev,api,visualization,observations]"`
in a clean environment. Run `python -m pytest -ra`, `ruff check .` and
`ruff format --check .`. Dev supplies pytest, Ruff and HTTP client; API adds
FastAPI/Uvicorn, visualization adds matplotlib, observations adds gsw for
thermodynamics. None is needed for base portable execution. Tests can create
temporary outputs, compile native code and skip explicitly unavailable
retained evidence. Frontend build/test needs Node 22 and `npm ci` in
[frontend](../../frontend/), then `npm run build` and `npm test`.

## Historical execution

Install as above with Git and a native C compiler available on PATH.
Real execution is **not** a data download or a standalone wheel. Obtain
the original prepared release from the project data custodian. To list
the exact relative paths and SHA-256 values even before provisioning:

```python
from ssta_model.data.scientific import products
for h in ("north", "south"):
    for path, sha in products(h).items():
        print(path, sha)
```

Restore both supplied native and E3 coarse files under data and both
score/map pairs under runs as listed. See [root rules](#ownership-and-eligibility),
[extraction](e03a_case_and_input_architecture.md), [score preparation](../v03b_expanded_seasonal_forcing.md)
and [map preparation](../v03b2_expanded_annual_forcing.md). A refit, even if
scientifically similar, is not that release. Missing, changed or mislabelled
inputs require restoration, not adjusted hashes. No legacy model outputs,
observation archives, API or viewer needed.

Use canonical YYYY-MM, inclusive, **1979-01 through 2026-10**. Scores are
monthly means used over real calendar lengths; no previous or following PC
is required. The opening state is zero on both grids for each new request.
Control runs first each month to supply both B0 inflow endpoints. A new
later start is a common-start diagnostic, not history inherited from the
earlier run. Choose the entire intended duration before checkpointing.

```python
from pathlib import Path
import json
from ssta_model.execution import Model, input_files
from ssta_model.archive import Collection

print(input_files())  # authenticate eight files; constructor also checks labels
period = dict(start="2008-02", end="2013-01")
run = Model("runs/five", **period)
print(run.backend, run.months, run.time, run.identity["policy"])
out = Collection.create("runs/five-fields", run, profile="reference")
tip = out.append(run, 11)  # through December 2008
path, pin = run.checkpoint("dec.npz")
with Path("runs/five-dec-receipt.json").open("x") as f:
    json.dump([str(path), pin, tip, run.backend], f)

# In a new process restore the imports, period and trusted receipt.
path, pin, tip, backend = json.loads(Path("runs/five-dec-receipt.json").read_text())
run = Model("runs/five-resumed", **period, backend=backend, restart=(path, pin))
out = Collection("runs/five-fields", tip)
while run.completed < len(run.months):
    tip = out.append(run, min(12, len(run.months) - run.completed))
    with Path(f"runs/five-{run.completed}.json").open("x") as f:
        checkpoint = None
        if run.completed < len(run.months):
            p, digest = run.checkpoint(f"after-{run.completed}.npz")
            checkpoint = [str(p), digest]
        json.dump([tip, checkpoint], f)
run.check()
view = Collection("runs/five-fields", tip)
view.verify(require_complete=True)
with view.open("south", batch=-1) as ds:
    print(ds.time.values, (ds.B0 - ds.control).isel(time=-1).load())
```

Keep these receipts independently trusted, outside the collection and
backed up with experiment identity. A prefix can be intact but incomplete.
Never append with a stale tip, or reconstruct a lost trusted tip by trusting
the last file. After a crash inspect committed batches; if a newer batch is
untrusted, replay from the last trusted checkpoint against a separate
verified copy of its matching prefix. Do not edit the chain.

For in-memory output instead of append, `rows, means = run.month_means()`
advances one scientific month and returns the simple mean of equally spaced
12 h **right endpoints** by phase/hemisphere, not a trapezoid or a monthly
endpoint. Alternatively use `run.month(observe=callback)`: callback receives
phase, hemisphere, 1-based interval and an owned K field (inactive NaN).
Timestamp = opening + interval × 12 h. Do not advance twice for the same
month. Use `run.geometry("north")` for active, H (m), area (m²) and axes.
The following benchmark and service examples also work with Model and
explicit dates. Use C if Stream hardware is absent; a failed native build
requires fixing the toolchain, not switching to approximate arithmetic.

## Maintained paired year

Use [Annual](../../src/ssta_model/execution.py) from a Git checkout with the
editable install above, the real preflight inputs below and `cc`. Use the
one-thread limits below for comparisons. No viewer or old run is needed.
Each constructor needs a **new** directory. Run from the repository root:

```python
from ssta_model.execution import Annual

year = Annual("runs/research")  # scientific, auto
print(year.backend, year.service.value)  # D or C; see identity.json

def sample(phase, hemisphere, interval, temperature):
    # One-based completed 12 h intervals reset each month; field is yours.
    if phase == "B0" and hemisphere == "north" and interval == 2:
        print(temperature.shape)  # end of 1 February, 00 UTC on 2 February

feb = year.month(observe=sample)
print(feb["B0/north"]["budget"])
south = year.snapshot("B0", "south")
checkpoint = year.checkpoint("feb.npz")
year.check()

# Keep both the returned path and SHA-256 independently, plus the original
# native cache at its path. Reopen on the same checkout/build and backend.
continued = Annual("runs/march", backend=year.backend, restart=checkpoint)
while continued.completed < 12:
    summaries = continued.month()
continued.check()
```

The observation callback runs for every completed interval on each phase
and hemisphere when supplied. Omit it for monthly results only. Store
returned summaries and requested snapshots in your own analysis adapter;
the service doesn't serialize them automatically. Fields are float64 K
anomalies, NaN off active support, latitude × cyclic longitude on the
admitted grids. The identity records input and coordinate fingerprints.
Positive heat enters the layer; monthly energy terms are J. Checkpoints
are paired, month-boundary, full precision, not crash recovery. Do not
reuse a checkpoint across revisions or silently change backend on restart.

```python
from ssta_model.execution import Annual

audit = Annual("runs/detail", service="verification", backend="C")
audit.month()  # detailed files, independent audit, both grids
audit.check()

live = Annual("runs/live", service="interactive")  # or backend="D" on NEON Mac
left = live.advance()  # prepare donors and take one 12 h B0 step on each grid
north = live.snapshot()  # owned current B0/north
while left:
    left = live.advance()
live.check()
```

Interactive prepares each full control month before its first B0 step,
so the first call costs more and a control snapshot shows the **following
donor**, not the current B0 time. `month()` finishes the current month.
No brush inputs or accepted scientific evidence. Treat an exception as
a failed run. Call `check()` before using results to recheck admitted
inputs, source and native implementation.

For the native reference use `Annual("runs/reference", backend="R",
service="verification")` and the same month loop. For historical **journal**
reproduction, refinement and convergence work use the unchanged E04f command
below, not Annual. The latter does not issue v3 receipts. See the
[decision and limitations](e04g6c_closure.md).

## Bounded real qualification

[The E03d route](e03d_representative_scale_qualification.md) is separate from preflight. Use an
unused absolute root for each identity, and repeat **unchanged** only for
recovery or verification. Do not select an existing historical directory.

```sh
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 MKL_NUM_THREADS=1
export VECLIB_MAXIMUM_THREADS=1 NUMEXPR_NUM_THREADS=1
python -m ssta_model.headless e03d --backend numpy --output "$root/runs/qualification-numpy"
python -m ssta_model.headless e03d --backend native --output "$root/runs/qualification-native" --cache "$root/runs/qualification-build"
```

The separate [E04f qualification](e04f_integrated_qualification.md) uses
the same thread limits and admission, but a distinct 48-transaction v3
identity. Choose one backend and a fresh destination. The initial forcing
bracket is January 2008; only February 2008 through January 2009 advance.

```sh
python -m ssta_model.headless e04f --backend native --output "$root/runs/annual-native" --cache "$root/runs/annual-build"
python -m ssta_model.headless e04f --backend numpy --output "$root/runs/annual-numpy"
python -m ssta_model.verify_history --output "$root/runs/annual-native"
```

For native restart use the trusted pin procedure above. Do not infer a pin
from an untrusted cache. Neither backend accepts a calendar override.
The Git revision is part of the identity: a new commit needs new outputs.

[E04b](e04b_execution_identity_efficiency.md) assumes one trusted local
writer. Start a fresh process for a new identity. Do not edit the checkout,
inputs, manifest or native cache during execution. Some edits are detected
only at completion. Even all scheduled heads are not a successful release: require
the writer's successful exit, then inspect the history. If a final check
fails, retain the evidence and diagnose it; do not reseal or skip the check.

[E04c](e04c_monitoring_and_diagnostics.md) changes no launch flags.
Sum only the values within `exclusive_integration_seconds` in new monthly
performance records. Older records lack this partition. Never add nested
solver, probe or stage clocks to integration. Run the independent stage
replay with `python -m pytest tests/test_e04c.py` (native needs cc).

[E04e](e04e_thermal_optimisation.md) extends the [E04d](e04d_advection_optimisation.md)
native library. Run `python -m pytest tests/test_e04e.py` for thermal checks. For a new campaign
select an unused output root **and** fresh cache path. Do not mix builds,
reuse an earlier pin, or overwrite its cache. Retain the emitted identity for
restart. No new dependency or flag. For direct comparison, buffer checks
and negative controls run:

```sh
python -m pytest tests/test_e04d.py tests/test_e04c.py tests/test_numerical_interfaces.py
```

## Full verification before reuse outside the writer

Run [the verifier](../../src/ssta_model/verify_history.py) on a **completed**
portable, E03d or E04f root (not its output subdirectory) before scientific use:

```sh
python -m ssta_model.verify_history --output "$root/runs/qualification-numpy"
```

Supply `--manifest-sha256 HEX` from independent evidence when available.
Require exit zero; keep the directory unchanged until consumed. This reads
under a shared lock, checks v2 or v3 integrity and membership, and neither
resumes nor requalifies the source or reruns physics. See [E04a](e04a_history_verification.md).
Use the original verification routes for other historical formats.

## Commands and side effects

| Route and owner | Advances? | Inputs, defaults and outputs |
|---|---|---|
| [Headless](../../src/ssta_model/headless.py) portable | Synthetic only | [B settings](../../configs/v04b_prescribed_subsurface.toml), authenticated 6×12 fixture, February–March 2008. Float64 fixed-layer potential-temperature anomaly (K), zero initial state, half-day CN/ABA, γ 16.072239642825945, κ 1000. Writes initial and completed states, tendencies, physical proofs and v3 journal under output/. |
| Headless preflight | No | North/south B0 and matched control; 60 months, February 2008–January 2013. Requires CNES/E3 and Annual24 below. Writes preflight.json and lock; native compilation can write cache. No real launch option. |
| Headless e03d | Real, bounded | Same full admission; only February and March 2008, B0 and matched controls on both grids. February half/quarter-day B0 states, otherwise endpoints, tendencies, proofs and eight v3 commits. |
| Headless e04f | Real, annual only | February 2008 B0 refinement, then ordinary endpoints through January 2009. Both hemispheres and phases; no calendar override. |
| [M04 retained sources](../../experiments/verify_retained_research.py) `m04-sources` | No | Checks 20 original mappings by size and SHA-256; prints count. Not the historical two-repository `required` action. |
| [Pinned baseline](../../experiments/run_baseline_sst.py) `--verify`; [Paint Drop](../../experiments/run_atlantic_paint_drop.py) `--verify` | No | Read existing protected packages. Baseline checks 61 float64 scientific states and display identity. Paint verifies hashes and reads diagnostics. Omit no flags: Paint without verify generates results. |
| [Historical L](../../experiments/run_v04l_long_reference.py) `status` | No | Reads progress and counts v2 heads; can create output directory and writer lock. Not proof of a historical prefix. Never use `production --resume` across revisions. |
| [Mean-stress verification](../../experiments/verify_mean_stress.py) | No | Two explicit supplied sources; **writes** verification JSON and compressed diagnostics. A verify name alone does not mean read-only. |
| [E-series fixtures](../../tests/test_e03b.py) and [benchmarks](../../experiments/e02b/) | Depends | Qualification runs synthetic trajectories, compiles and writes disposable evidence. Some benchmark tools execute real kernels. Not a general launcher. |
| [Static export](../../experiments/export_static_viewer.py) and [API](../../src/ssta_model/api.py) | Export no; simulation requests yes | Export writes display assets from retained fields. Server entry `python -m uvicorn ssta_model.api:app --reload`. Damping is the omitted mode; gamma required. Preview API: 7-day maximum, advection and atmospheric heating on, obduction and Ekman heating off, mean circulation. |
| [Viewer controls](../../frontend/src/ui/DampingControls.ts) | Run button yes | UI: 3-day maximum, four tendencies on, paired exchange, mean circulation; PC variability off. Two-year 0.5° proxy, ordinary float32 monthly storage, separate float64 matched boundaries. Requires prepared fields, caches and API for simulation. Not the half-day B pair. |

[Visible registry](../../configs/pinned_experiments.toml): `atlantic_paint`,
`north_pacific_paint`, `south_atlantic_paint`, `southern_indian_paint` (one
collection), `baseline_sst`, `n03_refined_baseline`, `v02_fixed_layer_baseline`.
The last points to **v02r_fixed_layer_baseline**, not rejected V02. Static
is separate. Seven archived S02–S04 entries remain protected, not displayed.
Registration alone does not establish local availability or a current seal.
Disposable preview slots 1–5 are not scientific storage.

## Ownership and eligibility

- **Maintained preparation and execution:** [scientific extraction](../../src/ssta_model/data/scientific.py)
  reads supplied native and E3 coarse files under data/processed/cnes_cls22_candidate.
  [M04](../m04_globetest_retirement.md) uses exact logical paths under checkout
  data or an already populated absolute SSTA_DATA_ROOT; no rival copy, symlink,
  missing-file fallback or retired sibling. The pinned V03-B EOFs and B2 runtime
  maps stay under checkout runs/scientific_analysis, not the override. No USB,
  raw acquisition, observation products, viewer or baseline is required for the pair.
  [Application path translation](../../src/ssta_model/paths.py) is not scientific admission.
- **Operators and verification:** [architecture](../architecture.md) maps the
  shared month, core, physics, diagnostics and journal. Reusable analysis includes
  [quadratic allocation](../../src/ssta_model/analysis/quadratic_temperature.py)
  and [forcing checks](../../src/ssta_model/analysis/forcing_characterization.py).
  [Independent case readers](../../src/ssta_model/analysis/reference_cases.py)
  need original evidence. Observation/comparison preparation, A-series audits
  and most analysis drivers are report-specific; check original dependencies,
  including gsw, masks, dates and seals. Analysis can write caches and figures.
- **Historical only:** [original thermal runner](../../experiments/run_historical_surface_flux.py),
  [pilot](../../experiments/run_global_muscl_pilot.py), Paint generation,
  S-series boundary studies and [V02](../v02_fixed_layer_baseline.md) retain
  distinct inputs, negative results and dispatch. [V02-R](../v02r_fixed_layer_baseline.md)
  is separate recovery. Historical B/L and sensitivity production advance
  states; their preparation, donor and display stages are not replacements
  for admission. Old B verification explicitly checks the retired sibling;
  original-layout checks must fail if those identities are unavailable.
  Do not restore aliases. Use [compact evidence](../archive/experiment_evidence/README.md)
  or the exact original revision and dependencies. Read the [legacy scripts](../../experiments/README.md)
  as reproduction notes, not as current setup.
- **Unclassified or mixed scripts:** retained pending route-specific evidence,
  not presumed unused or safe to run. Check the owning report and entry point
  for writes, authorization and [retention rules](../scientific_data_retention_policy.md).
  The [E03c report](e03c_repository_restructuring.md) records the verified boundary.

## Diagnostic cadence (E04g-2)

The default remains full. For a **new** bounded e03d or e04f directory
only, add `--reporting daily` to the corresponding command above for
experimental daily gradient, high-mode and roughness detail and daily
solver residual percentiles. Use the same option on restart; no change
within a history. Null fields mean unsampled. This is not a switch for
portable, preflight or interactive execution. Do not feed reduced evidence
to full-record historical analyses. See [policy and replay](e04g2_diagnostic_overhead.md).

## Observation collections

Use the [maintained paired year](#maintained-paired-year) prerequisites.
The following example advances February, checkpoints, then appends March
from the exact restart. Use fresh paths. Preserve the latest tip and
checkpoint digest with the experiment evidence, not just beside the data.

```python
from ssta_model.execution import Annual
from ssta_model.archive import Collection

year = Annual("runs/new-year")
out = Collection.create("runs/observations", year, profile="routine", member="A")
feb = out.append(year)
checkpoint = year.checkpoint("feb.npz")
continued = Annual("runs/new-continuation", backend=year.backend, restart=checkpoint)
tip = Collection("runs/observations", feb).append(continued, months=1)
print(tip, checkpoint)

view = Collection("runs/observations", tip)  # full verification
print(view.meta["profile"], view.summary()["2008-03"]["B0/north"]["budget"])
with view.open("north", batch=0) as ds:
    print(ds.time.values, list(ds.data_vars), ds.B0.attrs)
    field = ds.B0.isel(time=-1).load()
    region = ds.control.isel(latitude=slice(20, 40), longitude=slice(30, 60)).load()
view.verify()
```

Select `reference` (default, exact), `routine` (monthly regional analysis)
or `visual` (display). For a whole new paired year use one append of 12
months. To inspect multiple batches, iterate over `range(len(view.blocks))`
and load only needed slices inside each context. Use xarray directly on
the geometry and batch NetCDF files after verification. Coordinates are
latitude and east longitude, time is an instant. Day and half-day sampling
(`cadence="daily"` or `"half-day"`) requires scientific service; the default
is `monthly`. Extra frequencies are exports, not new statistical qualifications.
For interactive select `service="interactive"` and visual monthly B0 only.
For detailed audits select `service="verification"`; retain its own evidence
directory, optionally exporting reference monthly fields as well.
Bare `year.month()` is still available for summaries or custom observations.

Keep the exact native directory with the original checkpoint, or pass
`restart_cache=` the moved native directory. A checkpoint made after a
restart may still refer to that original build. Require the same trusted
pin, admitted inputs, build, backend, source revision and environment.
Use a fresh runner from a known checkpoint after a failed append. Never
publish staging directories. See [policy and limits](e05_storage.md).
