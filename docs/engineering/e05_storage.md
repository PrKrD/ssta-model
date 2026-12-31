# E05 · What to keep from a paired integration

31 December 2026 · One engineering decision for new observations, not a change
to the model. [Usage](command_catalogue.md#observation-collections) ·
[Measurements and policies](e05_results.json) · [Register](engineering_findings.json)

**Keep the questions separate.** For reproducible numerical comparisons, keep
lossless fields. For broad regional statistics, an explicitly requested 0.1 mK
grid reduces the first paired year from the [37.44 MiB scientific baseline](e04g6a_services.md)
to **5.88 MB (6.68× smaller)**, including shared grids and summaries. A new
year in the same collection would cost about 4.77 MB. Do not subtract such
archives to measure small effects: even the sign or presence of a difference
can disappear. A display can use 10 mK. Restart from none of these.

## Local inventory and lifecycle

Before E05 output, 457,886 regular files occupied 160.434 GB logical and
160.383 GB by 512-byte block counts. Median 6,694 B, maximum 3.770 GB.
Sorted first path owns each device/inode; 16,516 additional hard links and
214 symlinks excluded. Block counts include filesystem allocation effects,
not unique APFS extents, snapshots or a prediction of reclaimable space.
No traversal of offline archives. See the [retention policy](../scientific_data_retention_policy.md)
and [M-series records](../experiment_index.md) for previously retired bulk,
external dependencies and exact preservation obligations. MB/GB below are decimal.

| Disjoint top-level grouping | Files | GB | What must survive |
|---|---:|---:|---|
| E04 evidence excluding separately grouped caches | 283,596 | 99.37 | Exact experiments, failures, budgets, numerical witnesses and software identities |
| Other runs excluding A studies and grouped caches | 148,870 | 31.69 | Includes scientific analysis 20.82 GB, pinned experiments 5.12 GB; forcing, observations and replay dependencies are not scratch |
| Raw data | 400 | 21.84 | Original provider bytes, licences, source identities; expensive or impossible to replace |
| Processed data | 69 | 3.43 | Fixed grids, support, circulation and prepared input versions, even when derivable |
| A studies | 1,580 | 3.11 | Sealed interpretation, sensitivities and figures |
| Explicit cache grouping | 28 | 0.14 | Includes required dependencies; names alone cannot determine disposal |

Other files include the environment, frontend builds, Git, code and reports.
By extension, **31,701 NetCDF files = 134.72 GB**; 229,280 JSON files =
8.50 GB logical, 9.05 allocated; NPY 4.71 GB, binary frames and other
BIN 3.23 GB, NPZ 2.81 GB, PNG 0.36 GB. These cut across groups. The
largest individual E04 family is 5d (14.26 GB). Focus on maps, not prettier
JSON. The E04g-6c north February B0 verification folder alone has a 24.49 MB
state file (47.92 MB raw f8, 59 instants including start, shuffled deflate 4,
20 × 47 × 240 chunks), 3.35 MB of ten tendency maps and separate solver,
stage, exchange and audit logs. Deflate versus XZ on just the raw stacked
tendencies: 3.03 vs 2.83 MB, 0.218 vs 1.385 s write, 0.026 vs 0.212 s read.
Neither stream includes the original metadata. Leave detailed evidence intact.

A new two-year nonadvecting preview used 119.86 MB; one paired display frame
was 1.03 MB and loaded in 0.64 ms; verifying the product took 0.53 s.
Both display roles repeat depth, coverage and observed values. The model
contains a rounded control and a separate original boundary. Do not deduplicate
these as if equivalent. Conversely all **240** scientific 6a endpoints
matched the corresponding 5d D50 fields exactly on active support. Future
comparisons can reference an authenticated parent instead of another copy when
the parent is guaranteed to remain available. No existing product was migrated,
rewritten or retired. Any future migration needs a separate exact-path audit,
authority and recovery plan; keep original seals and dependencies.

## Decision and representation

| Product | Minimum sufficient record and default |
|---|---|
| Scientific input | Original files or explicitly resolved authenticated dependencies, calendar, coordinates, units, masks, data and preparation identities |
| Continuation | Pinned compressed NPZ, four f8 endpoints, month index, full execution identity and matching native build; preserve source and inputs |
| Reference | Monthly paired f8 by default, denser where the question requires it; exact active bits, NaN outside support |
| Routine | Explicit signed int32, 0.0001 K, paired monthly instantaneous fields, full service summaries; regional bulk use only |
| Verification | Keep detailed execution journal and independent audit. A reference export is additional, never a substitute |
| Visual | Explicit signed int16, 0.01 K. Interactive monthly export only B0; no premature control donor. Existing viewer protocol separate |
| Temporary | Factorisations, callback buffers, scratch and benchmark encodings are rebuildable; not restart inputs. Avoid creating permanent intermediates |
| Provenance | Original settings, member, service, physical case, software and input hashes once; ordered receipts, diagnostics and signed budget terms per batch |

[Collection](../../src/ssta_model/archive.py) uses a directory per member with
one execution manifest, two fixed geometry files (active, m², fixed late-winter
H in m), then four files per batch: two NetCDF4 files, summary and receipt.
Latitude and east longitude repeat per file for independent xarray access, not
per step. Per-map chunks, shuffle, deflate 1; each B0/control value is a
potential-temperature anomaly in K. Time is integer hours since 1970,
proleptic Gregorian, time: point. February ends on 1 March at 00:00.
No repeated source bundle or absolute lookup needed to read the observations.
Numerical policy and solver choice are independent of storage. Positive heat
warms the layer. The original signed J terms remain in the scientific summary.

Pack once from the original float64 observation, nearest even, offset zero;
reserve the most negative code for missing. Decode in float64 by multiplying
by scale. Bounds are half-step plus floating roundoff; zero and constant
fields require no special scale and all-missing fields stay missing. Reject
infinity, overflow, changed support and reduced input dtype. Symmetric ranges
±214748.3647 and ±327.67 K are **encoding capacity**, not physical priors.
The first year fits ±3.2767 K at 0.1 mK in int16; the northern control
reaches −3.787 K later. Never clip. Do not pass previously decoded values
through another conversion: dtype alone cannot authenticate origin.

One writer creates private batches and renames complete directories on the
same filesystem. A SHA-256 chain binds exact members, order and start/end;
retain the tip separately to detect loss of the last batch. Reopen or verify
before analysis and at handoff; lazy reads assume immutable verified files.
Receipts detect damage, not malicious replacement of the trusted tip. No
power-loss durability or distributed transactions claimed. Ignore private
incomplete stages, inspect before retrying and restore the runner separately.
Choose batch length to bound lost work. A year is efficient, monthly commits
reduce failure exposure. The format has no fixed year count; the execution
adapter still admits only February 2008–January 2009. No ensemble runner.

## Matched screen and Pareto trade-offs

![Storage, annual payload and projected cost](e05_frontier.png)

Blue exact, green fixed step (q in mK), red other transforms in the screen.
Four streams × 12 months × 141 × 720, 38,983,680 raw bytes, matched
temperature content only. First-year screen excludes common geometry and
service metadata; includes file headers, scales and masks needed for decoding.
One sequential write, median of three warm open/read/decode operations per
access. No cache eviction, fsync benchmark or cold-read claim. Times include
Python overhead. Single threads for BLAS, OpenMP, vecLib, NumExpr and
serial codecs. MacBook M1, macOS 13.7.8, Python 3.11.6, NumPy 1.26.4,
SciPy 1.17.1, netCDF4 1.6.5, xarray 2026.9.0. No new dependencies.
The linked library advertises Zstandard support but no runtime zstd,
Blosc or bzip2 filter; no h5py, Zarr or plugin stack. SZIP available but
not needed for the portable deflate policy.

| Screen | MB | Encode + write s | Full read s | Point series ms |
|---|---:|---:|---:|---:|
| Contiguous f8 | 38.99 | .065 | .026 | 3 |
| Deflate 1 without shuffle | 24.05 | 1.117 | .182 | 43 |
| Shuffle 1 | 21.61 | .706 | .181 | 47 |
| Shuffle 4 / 9 | 21.38 / 21.13 | .882 / 4.884 | .217 / .183 | 58 / 45 |
| 12 × 24 × 60 tile | 22.81 | 6.061 | .173 | 2 |
| Active-only NPZ | 23.63 | 1.190 | .174 | 174 |
| f4 / f2 bits | 10.12 / 4.61 | .338 / .174 | .098 / .065 | 25 / 14 |
| q0.1 / q10 | 4.18 / 1.67 | .182 / .114 | .069 / .052 | 14 / 10 |
| q0.1 temporal / zonal difference | 4.09 / 3.72 | .324 / .177 | .106 / .096 | 87 / 97 |

Shuffle 1 saved 44.6% exactly; level 9 buys only another 0.48 MB.
Raw is faster when space is cheap. Tiling improves point reads but updates
partial compressed chunks repeatedly; map latency rises from 6 to 48 ms.
Active-only and predictor readers here materialise the full stack, a property
of these prototypes, not a lower bound. For q0.1 a map took 3.8 ms, north
34 ms, box 14 ms, temporal SD 22 ms. The full screen includes separate
conversion and write times. A 120-month north B0 test at final widths used
51.09/11.45/4.54 MB reference/routine/visual and 455/221/151 ms full
versus 454/173/98 ms point reads: one point still inflates every map.
Keep selected point series separately for repeated random access.

The fixed ladder 0.001, .01, .1, .25, .5, 1, 2, 5, 10, 50 mK used
7.22, 5.97, 4.18, 3.75, 3.43, 3.08, 2.67, 2.10, 1.67, .73 MB.
RMS grew from 0.289 µK to 14.37 mK. Half precision peaked at 0.759 mK;
single precision RMS 4.23 nanokelvin is excellent but consumes over twice
the routine payload and is still not exact. Symmetric field-maximum scaling
(127/32767 usable positive codes) cost 1.55/4.78 MB and 2.64/.0102 mK
RMS. Attractive for display, but variable precision, nonstandard per-map
decoding and no fixed error ceiling. Fixed visual wins on a transparent bound.

Integer deltas after rounding reconstruct the same codes exactly; widened
sums avoid drift. Zonal prediction saved 11% versus q0.1 but requires a
custom reader; temporal saved 2%. In the decade recovery probe corrupting
month index 5 damaged indices 5–11, not the next independent annual key.
After losing the intermediate record, skip to index 12, not an invented
repair. Use independent maps. The machine table lists strict dominators
(minimise bytes, encode + write, full and map read, RMS and maximum).
All survive that noisy six-axis test; dropping map time and maximum makes
plain deflate dominated by shuffle, temporal by spatial and q10 by adaptive8.
On bytes/RMS alone spatial also dominates f2 and q0.1. No universal score:
a marginal speed advantage does not confer interoperability or error guarantees.

## Scientific gates and evidence

Before qualification we specified exact active values, time and support for
reference, and byte-exact restart. For reporting regional statistics to
0.001 K, reserve a tenth of the half-unit for mean and SD perturbations
(<0.00005 K), local maximum ≤0.000051 K, lag-one shift <0.0005 at
three decimals and no reversal of B0/control SD ordering. These are engineering
materiality tests, not observational uncertainty or a guarantee against a
rounding tie. Visual only: half a 0.01 K display unit. Do not qualify weak
signals by a global score. The full-precision path remains available.

![Local errors, cancellation, persistence and cadence](e05_effects.png)

[Decade](e04g5d_decade.md) D50 and R: 960 authenticated endpoints,
February 2008–January 2018, both phases on both grids; independently
check the first five years against [6a](e04g6a_services.md). Years 2–5
are the separate holdout; the decade includes the screen. Match coordinates,
month ends, active support and each run's own control. Fixed grids use
60,172 north and 69,193 south active cells. Descriptive tests include
30–45°N at 280–315°E and 130–165°E, 46–30°S at 10–40°E, |latitude| ≥60°,
partly active cells, artificial edges, H tails (deciles), weak B0 SD decile,
upper 5% face-transport magnitude proxy and upward exchange per volume.
These are stress masks, not independent samples or formal basin boundaries.

* Routine B0 north/south RMS 28.86/28.87 µK (relative 0.0119/0.0164%),
  area and volume RMS 28.86–28.88 µK, bias −0.043/−0.003 µK, MAE
  about 25 µK, p95/p99 47.5/49.5 µK. Spatial correlation ≥0.99999993;
  variance ratios 1.000000014/0.999999900. Extremum shifts below 31 µK.
  Maximum cell SD shift 11.32 µK. Control relative RMS 0.0097/0.0124%.
* Across both parents and both periods, regional time-mean and SD changes
  <0.20 µK, individual monthly mean changes ≤3.24 µK and lag-one shifts
  <0.000011. No SD ordering reversal. North area-series SD remains
  0.03365 vs 0.04113 K, south 0.02081 vs 0.02803 K (B0 vs control).
  Decade seasonal and year-mean SD changes <0.15 µK; fitted slope shifts
  <0.044 µK/year. Northern/southern B0 whole-grid relative periodogram
  changes 1.53/2.35 parts per million. No evidence here of a material bulk
  variance floor or damping. Ten years cannot establish interdecadal
  equivalence, forecast skill, significance or a long-term trend.
* Routine changed sign class including rounding to zero for 0.052/0.037%
  of B0 samples. Even the |T| ≥0.5 K example changed membership
  (16.6/5.9 per million). Zonal adjacent active differences changed by
  40.6/40.8 µK RMS; one northern strongest front moved. Absolute
  integrated heat perturbations reach 2.93 × 10¹⁶ J across parents using
  1025 × 3990 × area × H × ΔT. **Never infer closure from packed maps.**
  All 48 live monthly budget dictionaries matched the no-output run.
* Visual B0 RMS about 2.89 mK; northern holdout regional lag-one error
  reached 0.000779, failing science. A controlled 40 µK annual sine has
  SD 28.28 µK before routine packing and zero afterwards. Deterministic
  rounding can remove a signal or produce steps rather than white noise.

### Subtraction is a different product

For B0 minus own control (0.129/0.127 K RMS north/south), routine relative
RMS discrepancy was 0.0221/0.0227% packing the contrast directly versus
0.0312/0.0322% subtracting rounded parents. For D50 minus R B0
(2.62/1.62 µK RMS), those errors became **54.5/61.5% vs 170/244%**.
Subtracting the two own-control contrasts gave similarly poor results.
Control-only numerical differences near 10⁻¹³ K vanished. Even float32
parents cost 0.308/0.366% versus about 2.5 × 10⁻⁸ relative for a directly
stored float32 difference. A packed R plus an independently packed D−R
retains the direct contrast but reconstructs D with about 28.9 µK RMS
error. It does not confer full fidelity on either component. The separate
[A02](../a02_dry_face_connectivity.md) reference-minus-original one-step
dry-face sensitivity had 108 nonzero northern cell-times; only **two**
survived direct routine packing, all 108 survived direct f4 as nonzeros.
No nonzero southern steps. Keep exact parents or exact signed contrasts
and parent identities for attribution. No missing historical trajectories
were simulated to complete the comparison.

## Cadence is not compression

The [6c](e04g6c_closure.md) B0 February 2008 record supplies 58 completed
12 h observations, excluding the initial state. No RK or substep history
invented. Daily endpoints repeated over each pair cost half the maps but
give 1.750/0.998 mK reconstruction RMS; two-sample means improve this to
1.238/0.706 mK and smooth peaks. North |T| >0.5 K cell-times: 9,231
original, 9,604 daily reconstruction, 9,212 daily means. North RMS temporal
SD 41.020 → 40.898/41.001 mK; pooled day-lag correlation .999516 →
.999542/.999516. Upper-frequency power proxy drops 1.90 to 1.79/1.80
× 10⁻⁶ K². Averaging reduces, does not remove, aliasing. Filter before
decimation for a specified passband; retain dense data for event timing.

A monthly endpoint differs from the mean of completed samples by
66.72/38.71 mK RMS. Repeating either destroys within-month variance;
one endpoint cannot recover a mean, seasonal submonthly sampling effects
or extreme duration. A monthly mean here is a rectangular average, not an
exact time integral. Online Welford variance matched the dense population
calculation to the tested tolerance. A north mean and second moment use
0.963 MB versus 27.92 MB active dense; 58 scalar regional values use
464 bytes before metadata. Stream weighted sums, extrema, predefined
covariances and budget totals when sufficient. Keep detector definitions,
pre/post-event windows and unbiased periodic samples for event studies;
trigger-only samples bias prevalence. No retrospective region, lag,
spectrum or threshold can be assumed recoverable from unrelated summaries.

## Integration, access and continuation

Three fresh single-thread D paired years ran in fixed order. No writer
68.54 s, routine 63.51 s, reference 64.50 s excluding admission and setup.
Setup added .45/.47 s. These single passes include scheduling noise and
some concurrent validation work; **not a speedup**. Process high-water RSS
1.58/1.80/2.22 GB is cumulative, not incremental writer memory. Initial
screen process high-water around 0.60 GB. Replaying all 48 original f8
fields through the final adapter in three rotated orders isolates storage:

| Policy | First MB | Setup s | Write s/year | Verify s | Full xarray read s | Approx raw write/read MB/s |
|---|---:|---:|---:|---:|---:|---:|
| Reference | 22.823 | .078 | .781 | .020 | .193 | 50 / 202 |
| Routine | 5.878 | .075 | .249 | .008 | .111 | 157 / 352 |
| Visual paired | 2.897 | .075 | .147 | .005 | .070 | 265 / 558 |

Medians; replay excludes scientific re-admission and live guard cost. Around
0.36% of bare annual time for routine writing alone. Final replay decodes
all fields against originals. The timed source is preserved locally: later
changes corrected long-name wording, strengthened count, policy, reader
and preview checks and repaired standalone path listing. No changed
solver, packing or checkpoint arithmetic. Fresh live routine/reference
logical bytes 5,877,864/22,822,847, allocated 7,561,216/23,875,584;
allocation varies even with very similar logical contents.

[Annual](../../src/ssta_model/execution.py) saves only the two paired
endpoints on each grid after a complete scientific month, index, execution
identity and native locator. No partially integrated donor, forcing cursor,
LU, workspace or RNG state required: forcing is authenticated and indexed,
no stochastic source active. Preserve the exact build, settings and checkout.
Private compressed NPZ then exclusive hard-link publication; filesystem must
support links. New local native references are relative; legacy absolute
locations or an explicit moved cache still require the exact matching binary.
The relocated February checkpoint was **2,038,611 B** vs 3,634,130 B for
the predecessor (identities differ); write with checks .549 s, decode .016 s,
full restart admission 4.80 s. All four decoded and subsequent March fields
byte-identical and budgets equal. Reject altered hashes, absent builds,
missing arrays, float32, incompatible policy and support. This is same-host,
same-identity continuation, not a portable build or cross-version promise.

## Findings and preservation

* **ENG-021 corrected and verified.** [Preparation](../../src/ssta_model/data/preview_cache.py)
  now validates January ERA5 before lookup, includes TOML, resolved damping,
  area/configuration, transport and other preparation code, data, static assets
  and library versions. Rehash before private-directory publication. Require
  exact products. Changed content changes identity; mtime alone does not.
  S01 still resolves the historical recorded cache, not a new preferred key.
* **ENG-022 corrected and verified.** [Preview](../../src/ssta_model/interactive_preview.py)
  derives both hemispheres, roles, calendar, enabled layers, parameters and
  frame names independently of listed hashes. Compare actual files, digests,
  model times and frame SHA; bind summary including diagnostics. A copy
  reseals its own timings. Five retained validation products pass explicit
  legacy inspection only; no new reuse based on unbound summaries.
  Pinned baseline publication remains independently sealed.
* **ENG-023 corrected and verified.** Both control branches require new
  lineage, original f8, compatible grid, identity and exact first two checks.
  A real 24-month nonadvecting preview, cache copy, then advecting reuse
  preserved **every boundary byte on both grids** despite rounded display
  controls. Private discovery isolated the three runs, not the solver.
  [Fixtures](../../tests/test_e05.py) and [boundary tests](../../tests/test_pc_ekman.py)
  include exactly representable first two states, damaged inventories,
  shifted times and unproven provenance. No retrospective certification.
  ENG-024 remains assigned to V04-R.

## Planning, not measured long-run execution

One setup per member (~1.104 MB, including 1.007 MB geometry), then
two map files plus ~63 kB summary and receipt per annual batch. Linear
projection at first-year entropy; 3 + 4Y files per member, not including
external inputs, execution logs, build or backup. No extrapolation of skill.

| Years | Reference MB | Routine MB | Paired visual MB |
|---:|---:|---:|---:|
| 1 measured | 22.82 | 5.88 | 2.90 |
| 10 | 218.30 | 48.85 | 19.03 |
| 50 | 1,087 | 240 | 90.75 |
| 100 | 2,173 | 479 | 180 |
| 1,000 | 21,720 | 4,775 | 1,794 |

20 × 100-year routine ≈9.57 GB, ~498 s writes and ~222 s full reads at
replay rates. A thousand annual checkpoints would add ~2.04 GB, one
rolling pair ~4.08 MB ignoring builds. The [earlier detailed workload](e04g6a_services.md)
at 235.75 MiB/year would be ~247 GB per thousand years before additional
dense probes. This is different coverage. Do not multiply a selected
February verification folder by twelve as a universal rate. The actual
interactive B0-only product omits control; the paired visual estimate above
is conservative for the same cadence, not a viewer byte prediction.

Keep active batches, trusted builds and checkpoints on the local SSD;
copy sealed sets to verified redundant storage before relying on them.
For long stochastic runs and ensembles, plan explicit member IDs, generator
state and tested checkpoint intervals before execution. Use exact benchmarks
and representative dense windows alongside routine regional products.
Exploration can emit summaries alone or visual exports if losing future
analysis is acceptable. No automatic cleanup. E06 should generalise and
independently qualify execution, not expand the science claims here.

## Reproduction and table key

Base 55a13277c9acbd90c67e53fabea1510e0f37da02, remote main and successful
push CI 52865463204 confirmed; 2,020 predecessor products and source
identities checked. Use a separate checkout with authenticated retained
inputs, the [environment](command_catalogue.md#install-and-run) plus
visualization dependencies and an empty ignored runs/e05. The inventory
is a point-in-time census. Source and result hashes in the JSON distinguish
a rerun from the original. Do not overwrite existing receipts.

```sh
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 MKL_NUM_THREADS=1
export VECLIB_MAXIMUM_THREADS=1 NUMEXPR_NUM_THREADS=1 MPLBACKEND=Agg
mkdir runs/e05
python experiments/e05_inventory.py
python experiments/e05_screen.py
python experiments/e05_inputs.py
python experiments/e05_validate.py
python experiments/e05_live.py
python experiments/e05_replay.py
python experiments/e05_preview.py
python -c 'from pathlib import Path; from ssta_model.interactive_preview import parameters, run_preview; p=Path("runs/e05/preview"); p.mkdir(); run_preview(Path.cwd(),p,parameters(advection=False))'
python experiments/e05_products.py
python experiments/e05_results.py
python -m pytest -ra
ruff check .
ruff format --check .
(cd frontend && npm run build && npm test)
```

[Screen](../../experiments/e05_screen.py), [input checks](../../experiments/e05_inputs.py),
[statistics](../../experiments/e05_validate.py), [product probes](../../experiments/e05_products.py),
[live qualification](../../experiments/e05_live.py), [replay](../../experiments/e05_replay.py)
and [consolidation](../../experiments/e05_results.py) retain individual
measurements before aggregation. A first screen failed before producing
a candidate (dimension tuple); fixed, failure retained. Initial full tests
exposed path enumeration reading a missing configuration and a v2-only
mock. Kept enumeration independent of reads and updated the positive fixture.
The local progress ledger binds measurement revisions; do not silently
reuse a changed source, partial extract or mismatched digest.

JSON inventory rows: count, logical B, allocated B, median B, max B (groups
≥50 MB). Times seconds; memory bytes on this Mac. Regional original/change
vectors: mean K, population SD K, lag 1 and 12 correlations, OLS K/year,
SD of month-of-year means, SD of February–January annual means, squared
Fourier amplitudes below annual frequency excluding DC divided by N², min
and max K. Spectrum is relative L2 of demeaned raw powers. Monthly is peak
regional mean error. Front tail compares 99th-percentile membership.
Errors are decoded minus original, pooled over active cells and time unless
weighted; relative RMS divides by original RMS. Direct means convert after
subtraction, parents subtract after conversion, joint reconstructs left from
converted right and contrast. Single means float32. Cadence power averages
squared Fourier amplitudes over bins 15–29 divided by 58²; lag pools cells
and times, not an estimate of local memory. Warm latencies and high-water
RSS are workload observations, not guarantees.
