# E02b · Computational cost and numerical equivalence

**29 December 2026 · Outcome B.** Faster transport alone is not a faster
experiment. On the tiny complete paired case, scientific checks, storage
and diagnostics collectively cost more than the numerical steps. On the
two real grids, compiled transport helped substantially, but the cost
of a checked thermal solve, repeated observation and validation remains
material. These measurements justify selective E03 design under the
[equivalence matrix](e02b_equivalence.json), not implementation approval
or a global speed prediction. No production, parameter or tolerance changes.

[Plan](../../experiments/e02b/plan.json) · [Distributions](e02b_baseline.json) ·
[Priorities](e02b_opportunities.json) · [E02a-4 qualification](e02a4_execution_and_restart.md) ·
[Audit and original gates](e01_independent_audit.md)

![Exclusive accounting, warm scatter and worker high water](e02b_profile.svg)

## Basis and measurement

Reference e8bd5ef6688db41df30f0790b10ab52c16274a43, clean main, matched
origin and successful push run 52406778168. Before timing, verified prior
seals, live transitions and register; froze source/configuration SHA-256,
B selections, Annual24 pins, native build, plan and environment in the
local declaration. Exact executed array fingerprints, binary and raw data
identities are in each worker record. Historical core-only-v1 is distinct
from corrected wet-pairs-v2. No L restoration, history command, historical
operator benchmark, stochastic forcing or chained C intervals.
All engineering comparisons, historical work and future historical replay
retain γ = 16.072239642825945 W m⁻² K⁻¹; 16 is future V05 only.

Apple M1 arm64, 8 physical/logical cores, 16 GiB, macOS 13.7.8 (22H730),
APFS 4096-byte blocks, 204.9 GB initially available. AC, no recorded
thermal/performance warning, 1946.19 MiB swap already occupied and unchanged
at recheck; snapshots do not establish continuous idle conditions.
Python 3.11.6, NumPy 1.26.4, SciPy 1.17.1, xarray 2026.9.0,
netCDF4 1.6.5. OpenBLAS64 and SciPy OpenBLAS reported one thread in a
matching process; OMP, OpenBLAS, MKL, vecLib and NumExpr limits one.
Apple clang 14.0.3, -O2 -fno-fast-math -ffp-contract=off -dynamiclib -fPIC.
Native source 92f26c7d891a7881a17b601fad6ba424808d1da49f3efbd80702be5cf4ae4226;
build 265024e9e7eec506f4d2012d4b2e012bcc9e7e38f9ed889f1169fcdbd7a3e37f.
Distinct cache directories can yield different binary hashes; verify each,
never assume a shared build key alone proves file identity.

One worker at a time; monotonic elapsed and rusage deltas, no global
cache eviction. Fresh process ≠ cold filesystem. Three fresh pairs
alternating backend order and alternating traced/plain order within
worker. B/C and helper operations: warm-up then five calls in alternating
task order (fresh systems recreated, setup outside fresh-step timing).
Distributions give median, unscaled median absolute deviation, minimum
and maximum, not confidence intervals. Small n, host load and file cache
matter. No trimming. Parent child-CPU deltas include compiler work;
in-process timing excludes child CPU. Parent wall includes checks and
startup. High water is cumulative, not per-call allocation or summed
process-tree RSS. Resource gates and limits in plan; no parallel trial.

## A · What one accepted pair costs

Unmodified [portable runner](../../tests/portable_history.py), 6×12,
both hemispheres, matched thermal control then coupled B0-like model,
February and March 2008 (29 and 31 days), fixed H, float64, 12-hour
ABA coupling, 6-hour advection halves. Actual MonthlyRunner, physical
audit, NetCDF, JSON, journal, control brackets and reload. Eight accepted
hemisphere-phase months = **two**, not eight, paired calendar months.
Independent histories in fresh roots; separate directories per backend,
trial, profile and interruption. Completed half-day states retained.

| Median seconds unless indicated | NumPy | Native C |
|---|---:|---:|
| Spawn through imports | 1.955 | 1.792 |
| Empty native cache build/load; verified hit | — | 1.029; 0.044 |
| Plain pair [min, max]; MAD | 2.701 [2.557, 2.816]; .115 | 3.220 [3.023, 3.683]; .197 |
| Plain user / system | 1.906 / .357 | 2.360 / .466 |
| Paired calendar month wall / CPU | 1.351 / 1.131 | 1.610 / 1.413 |
| Wall per accepted transaction | .338 | .402 |
| Startup + build if needed + plain (constructed) | 4.657 | 6.407 |
| Control / coupled integration, both months | .289 / .785 | .413 / .830 |
| February / March integration, both phases | .531 / .533 | .593 / .699 |
| Verified prefix only / completed re-entry | .054 / .163 | .052 / .205 |
| Through fourth commit and cut / resume to end | 2.215 / 1.740 | 1.234 / 1.458 |
| All worker tasks wall; child user / system | 12.718; 8.950 / 1.738 | 13.456; 8.879 / 2.019 |

Plain includes verified native loading, not compilation. Constructed cold
cost counts actual prebuild then normal cache admission, not a measured
one-shot command. Re-entry and injected interruption use new runners in
the same process; no arbitrary checkpoint claim. Control and coupled
integration are inclusive application timers, not total independent run
times. A rate-only 12-month equivalent is 16.21/19.32 s and about 23.2/23.3
MB written if repeating this complete two-month layout six times; neither
is a global prediction.

### ENG-014 · Exclusive attribution

[Adapter](../../experiments/e02b/portable.py) subtracts nested spans from
their immediate caller. Shares below divide summed exclusive seconds by
summed profiled wall within backend. Residual includes split orchestration,
month logic, boundary driver, other Python and wrapper overhead; each
trace reconciled to within 0.1 ms. The two backends do not put identical
work in identical buckets: C reconstructs inside RHS.

| % | NumPy | C |
|---|---:|---:|
| Numerical steps, CG and factorization excluding separate traces | 14.06 | 15.51 |
| Monitor, solver records and cell/transport observers | 25.16 | 21.17 |
| Mixed numerical and diagnostic face reconstruction | 5.51 | 0 |
| Package source scans | 10.65 | 12.38 |
| NetCDF, JSON and metadata publication | 12.41 | 12.59 |
| Read/open and endpoint reload | 10.83 | 11.85 |
| Audit, journal verification, flush and acceptance | 13.19 | 16.02 |
| Setup, packing, admission and loading | 1.60 | 4.43 |
| Remainder | 6.60 | 6.07 |

Traced medians 2.883 / 2.810 s; paired changes +12.8% (−8.2 to
+144.9%) / −7.0% (−20.9 to +33.3%). Retain the 6.617 s NumPy and
4.911 s C profiles. Negative overhead estimates indicate noise, not
acceleration. Do not subtract these percentages from plain elapsed.
Median exclusive NumPy/C ms: resolve 17/22, inputs 1/4, admission
29/35, packing 2/5, geometry 1/3, CG 272/245, solver records 45/41,
monitor 395/376, NetCDF 164/157, monthly JSON 127/116, publication
49/62, open 348/314, audit 195/181, journal hashes 73/68. Medians
need not sum. The [summary](e02b_baseline.json) includes component ranges.

Per history: 480 CN solves, 8,260 CG iterations, four systems built,
476 reused; 480 advection halves and 960 SSPRK2 RHS/boundary evaluations.
960 monitor samples (including 960 roughness and gradient pairs, extrema,
projection and norm), 480 weighted percentile sorts yielding 960 p95/p99
values, not NumPy percentile calls. 18 NetCDF writes, 58 dataset opens,
96 monthly JSON writes, 25 atomic JSON publications, eight audits,
411 journal checksum calls, 32 durability calls and two prefix checks.
These are call counts, not unique disk operations. The advection timer
already contains ProbeGrid and CellProbe RHS work; solver diagnostics
are nested in thermal time. Never add those inclusive timers.

NumPy computes the traces once for fluxes and again for each probe:
960 numerical + 1,920 diagnostic. C produces 960 shared trace arrays;
both observers still perform their Python reductions. No assumption
that two thirds of trace **time** is removable. Exact decoded state,
increments, tendencies, stable scientific records, audit and receipt sets
matched plain/profile, plain/resumed and the three cross-backend pairs
using the [original comparator](../../tests/test_portable_history.py).
It excludes timing, reuse and designated identity metadata, not science.
Endpoint and stage writer tests below vary storage, not solver acceptance.

## B · Scale and topology

[Manufactured inputs](../../experiments/e02b/inputs.py): descending
90°–20°, cyclic longitude, positive varying area (m²) and fixed depth
(m), east transport (m³/s), zero south, wet fringe with a prescribed
linear 0.1 K/day boundary ramp, smooth temperature anomaly (K), positive
heat (W/m²). Manufactured constants are stress controls, not ocean
parameters. Hold 21,600 s duration, max absolute-face CFL .1 except fast
(.7 before subcycling, three steps); per-step limit .25. Thin changes
H and rescales flow to keep CFL; fragment removes core columns, sparse
also changes wet support. No claim these are isolated physical effects.

| Shape or 36×180 variant | Active/core | Faces/open | Reduced DOF/nnz | RHS N/C ms | Step N/C ms | Cell-probed step N/C ms | Cached CN ms (iterations) |
|---|---:|---:|---:|---:|---:|---:|---:|
| 6×12 | 72/40 | 44/8 | 61/301 | .057/.060 | .181/.193 | .541/.366 | .267 (7) |
| 36×180 | 6480/6052 | 6086/68 | 6301/31501 | .641/.731 | 2.58/2.33 | 7.54/4.96 | 6.46 (6) |
| 72×360 | 25920/25060 | 25130/140 | 25561/127801 | 1.19/.503 | 3.00/1.49 | 8.19/3.95 | 10.61 (6) |
| 141×720 | 101520/99802 | 99941/278 | 100801/504001 | 11.13/3.55 | 28.27/12.59 | 73.98/27.67 | 78.14 (6) |
| fragment | 6480/4556 | 6086/3060 | 6301/31501 | .655/.413 | 1.83/1.89 | 8.33/4.06 | 4.13 (6) |
| sparse | 4905/4556 | 3060/34 | 4726/20476 | .204/.101 | .546/.340 | 1.53/.710 | 2.91 (7) |
| thin | 6480/6052 | 6086/68 | 6301/31501 | .331/.181 | .928/.556 | 2.58/1.35 | 2.33 (7) |
| fast | 6480/6052 | 6086/68 | 6301/31501 | .693/.528 | 5.65/4.07 | 16.86/5.93 | 4.93 (6) |

N/C = NumPy/compiled. Internal = faces less open. Two RHS calls per
substep. At largest scale, 111/36 ns per face per RHS including wrapper,
283/126 ns per core cell per step. C RHS ratio 3.13× becomes 2.25×
for a step; at the two smallest grids C RHS was slower. Variability
even between similar shapes rules out a fitted linear cost model.
Allocation pressure, memory bandwidth and locality are hypotheses;
there were no hardware-counter measurements.

## C · Authenticated states, not trajectory replay

The [selector](../../experiments/e02b/inputs.py) follows B seal
b6f95b538974ee6d57a421afb55fbb91d5944d03b8775af90353ada85ec935f7,
signed CNES-CLS22 selection and v03b2 Annual24 pairs. Sixteen pinned
files per hemisphere (176,868,593 / 190,751,572 logical bytes including
shared files), rehashed after measurement. Independent native-child
aggregation, scalar wet-face oracle, signed transports, fixed H, exchange,
geometry identity and projected diffusion arrays checked against retained
records. The preview file is only an externally signed array comparison,
not viewer admission. Verify monthly labels, support, previous B0 states
and actual control endpoints. Use initial zero, February endpoint and
January 2009 endpoint for February 2008, March 2008 and February 2009.
These historical inputs do not make a corrected-operator step a historical
result. No reconstructed missing L fields. First admission, including
independent qualification, 26.04 / 26.58 s (one each, not typical startup).

Initial separate multiply/add reference differed by up to 4.26×10⁻¹⁴
W/m². Preserved that check and tested ordered scalar libc fma independently:
exactly matched all twelve reconstructed components. No relaxed comparison.
Only the sum of atmospheric and Ekman fields enters this isolated CN test;
it is not a complete prescribed subsurface-source experiment.

| 141×720 | Active/core | Faces/open | DOF/nnz | Connectivity / grid / projection / exchange ms |
|---|---:|---:|---:|---:|
| North | 60172/44177 | 91277/6460 | 59453/290518 | 17.3 / 46.0 / 1140 / 5.38 |
| South | 69193/66380 | 133979/2617 | 69193/343328 | 16.2 / 57.2 / 1518 / 6.55 |

| State | RHS N/C ms | Step N/C ms | Probed N/C ms | Heat ms | CN cached / diagnosed / new / changed dt ms |
|---|---:|---:|---:|---:|---:|
| N Feb 08 | 3.78/1.80 | 9.78/4.87 | 24.60/10.55 | 4.79 | 64.62/80.22/136.53/120.86 |
| N Mar 08 | 5.40/2.67 | 12.97/7.34 | 32.47/14.83 | 4.76 | 24.52/32.85/136.21/128.38 |
| N Feb 09 | 7.56/3.46 | 15.54/9.55 | 46.60/19.75 | 4.32 | 46.98/50.58/118.35/107.28 |
| S Feb 08 | 11.44/3.89 | 29.04/12.85 | 98.36/28.07 | 4.74 | 67.95/95.89/197.05/264.12 |
| S Mar 08 | 18.26/6.94 | 80.12/23.85 | 118.70/67.92 | 16.55 | 48.48/93.28/229.75/181.47 |
| S Feb 09 | 10.60/4.38 | 27.45/14.99 | 74.36/26.23 | 7.12 | 53.95/68.34/128.26/129.39 |

### Interpreting the kernels

One isolated SSPRK2 substep (4140.702 / 3731.860 s north/south,
max absolute-face CFL .25), linear interpolation of packed incoming
values at both ends using actual month seconds. The 31-day case changes
the bracket and state, not the number of simulated days. Exact face
traces and independent ordered scatter replay; original A02b scaled
RHS test. Max C versus NumPy differences 2.12×10⁻²² K/s and
5.56×10⁻¹⁷ K (rounded up); largest relative step residual 1.63×10⁻¹⁵
on C inputs, 1.56×10⁻¹⁴ on B. Same-backend probed and plain results
and returned ledgers identical, volume change recomputed. Not every
intermediate stage was saved; the independent RHS oracle checks the
starting state. No scientific certification of an observer-free mode.

South developed example: gather .213, interpolation .047, maximum
absolute rate .079, NumPy MC slopes/upwind/open traces 12.09, scatter
including copy .733 ms. Independent trace trial range 4.29–51.43 ms;
do not subtract its median from the faster RHS median. C fuses slopes,
upwind and ordered signed divergence; Python still validates, allocates,
reduces exterior transport and divergence correction, interpolates,
subcycles, checks both Euler envelopes and the RK state, accounts for
heat and returns a full copy. Same typed ABI with zero entries, 1,000
calls/batch, median 97 μs/call (84–399), including Python loop and
ctypes conversion; proxy, not a subtractable constant. One tiny RHS
was faster than this independently sampled floor. Python/C step outliers
remain (e.g. south developed C 11.89–209.34 ms). No inferred dispatch
savings or precise subkernel subtraction.

Thermal: κ = 1000 m²/s, CN 43,200 s, changed key 21,600 s, CG
rtol 10⁻¹⁴, atol 0. First solve on a new stepper vs repeated compatible
system vs new key after a warm solve. Fresh and changed include diagnostics,
not operator construction. Time change probes reuse, **not** a refinement
trajectory. Projected graph includes harmonic face depth and shared cap
reduction. Paired exchange uses the same face graph; source and midpoint
damping/obduction, true residual, work and heat stay in their parent
paths. Independent signed midpoint face scatter checks the baseline
against 10⁻⁶ W/m² (max C 6.84×10⁻¹¹; B 2.40×10⁻¹⁰ or less).
Diagnosed and plain baseline arrays identical. Original convergence
and physical checks remain active.

Seven iterations at cold February, six for each later case. South
developed: .767 ms sparse multiply, 14.66 monitor, 79.51 paired
validation, 102.12 construction including validation. Internal medians
over all compatible recorded solves (including qualification): 52.55 ms
to residual, 18.27 ms diagnostic record. Fresh 12 h setup 66.33 ms
(area scaling, sparse assembly, line-block LU, preconditioner and
signature together). Cached 53.95/6 = 8.99 ms per iteration **including**
fixed work; portable exclusive CG about 33/30 μs per iteration.
Neither implies a benefit from a new solver. First preserve reuse across
identical keys; investigate sparse buffers and conditioning separately
before proposing compiled or matrix-free work. Setup, readback, CG,
observer and stage probes overlap in meaning across experiments, not
additive shares of an unmeasured full run.

## ENG-008 · Integrity cost

[code_records](../../src/ssta_model/boundary_consistency.py) traverses
all Python files under the package, not C or configuration. The
[checksum helper](../../src/ssta_model/data/prepare.py) streams 1 MiB
blocks. Each scan: 255 opens, 4,034,379 bytes. First invocation in a
fresh worker 113.81 ms; warm median 24.49 ms (21.17–28.39).
Standalone discovery 2.73, stat 1.22, open/close 10.47, whole-file
read including opens 13.10, in-memory SHA and map 3.30 ms. These
overlap. First/warm schedule 0.994/0.947 ms for 1,916 unique keys.
No OS cold-cache or physical read claim. A scans once for identity and
once per transaction: 2,295 opens, 36,309,411 logical bytes; prefix
verification separately checks receipt chain and membership.

[Long driver](../../src/ssta_model/long_historical_reference.py):
verify frozen files, basis and coefficients, then a full scan inside
the comprehension for **each** frozen entry, plus one comparison unless
already complete. Startup verifies the prefix; a completed path can
return there. On continuation, validate accepted cases, read dependencies
and brackets, hash code in every newly computed MonthlyRunner month,
publish checks and reverify the final prefix. The validated order, prefix
slice and enumeration cost three builds plus one per remaining case.
An interrupted restart repeats startup and prefix checks, not necessarily
every computation. Using 212 keys counted in the retained production
manifest for illustration, 479×4 main months and 6×4 fresh verification
months imply 2,153 scans, 549,015 opens and 8.686 GB at **today's**
package size, about 52.7 s at the warm median. 1,919 order builds imply
1.82 s. These are counts × isolated cost, not original measurements,
a qualified command or a promise to recover those seconds. Neither
replaces final audits or includes the cost of checking every dependency.

Same-size source substitution changed the isolated manifest; appending
one byte to a copied native cache was rejected before load. E03 should
bind one immutable execution snapshot, complete path set, native source,
compiler/options, wrapper and binary, and schedule to a run. Revalidate
against mutation before acceptance and on resume; fail closed on changed,
added or missing files, wrong schedule, corrupted prefix or stale build.
Incremental validation needs an authenticated chain and full final check,
not timestamp trust. Reusing the schedule alone is low priority.

## Memory and output

Peak sampled worker high water: A NumPy/C 185/182 MiB over repeated
histories; increasing B rectangles 149, 198, 279, 539 MiB; C north/south
520/587 MiB (487/498 after qualification, rounded). B/C include both
backends, native input arrays and diagnostics. Sparse base and line
storage 10.48 MB largest B, 6.07/7.16 MB C excluding factors. A dense
hemisphere costs 812,160 bytes, packed south core 531,040. South initial
traced peaks in MB: RHS 4.28/1.07, step 6.98/4.84, cell probe 11.21/10.15,
CN 8.28/8.86 without/with records. Separate tracemalloc passes include
visible Python and some array allocations, miss native libraries and
preallocated buffers, and do not measure memory traffic. Repeated copies
and gathered arrays are visible; monitor histories accumulate records,
not evidence of an unbounded leak. Retaining 63 half-day snapshots alone
would require 51.2 MB per dense hemisphere before stacking, compression
and staging. Writer and restart high water cannot be isolated by cumulative
RSS. Four times the largest C worker is 2.46 GB before shared-page
correction or full-run additions. Historical sampled peak 901 MB implies
3.60 GB at four identical private copies, not a bound. Do not infer
four-worker safety or speed from either. Measure private/shared memory,
swap, bandwidth and concurrent I/O first.

A NumPy first history: 140 files, 3,872,125 logical bytes, about
4.25 MB allocated. Control/full states 150,788/150,863 bytes, tendencies
166,537/185,934, initial pair 17,824, inputs 39,684, independent audits
11,747, accepted receipts 363,879, commit markers 1,252, remaining
execution and diagnostic JSON 2,783,617. Restart uses accepted endpoints,
brackets and provenance, not another trajectory. Temporary staging peak
was not separately sampled; reserve space for active writes, recovery,
copies, receipts and verification before any capacity decision.

Controlled February north control, same 58 steps, three rotated trials
per policy, runner construction excluded, not journal acceptance:

| Schedule | Saved temperature | Files | Logical/allocated B (trial 1) | Wall ms median [range] |
|---|---|---:|---:|---:|
| Endpoint | 1 | 14 | 268476/307200 | 272 [231,400] |
| Completed | 59 | 14 | 292591/331776 | 290 [247,483] |
| Detailed | 59 plus split archive | 15 | 329408/368640 | 379 [191,510] |

Matched final arrays, tendencies, stable solve and transport records.
One completed-state dataset reserialized and read back exactly: raw
44,457 bytes / 26.86 ms, zlib-4 37,054 / 27.62 ms. Timings include
reload and compare, ranges overlap. Do not apply this compression ratio
to ocean data. All A run roots are disposable scientific fixtures, not
new historical products; small raw evidence retained locally within budget.

### Alternative dense payloads · decimal GB

V = 1,624,320 bytes for two hemispheres. For m months per member,
multiply by k members. Endpoints (m+1)V; pair twice that. Rich historical
field counts (11m+1)V full, (21m+2)V paired; selected paired windows
[2(m+1)+19w]V, w=m/12 illustrative months. Mapped is one 22,052-value
float64 series at m+1 dates. Online (4+w)V illustrates two raw moments,
latest pair and w full snapshots. All exclude mandatory ledgers, time
coordinates, metadata, counters, restart dependencies, intermediate
verification fields and temporary storage. These alternatives overlap.

| Years | End full/pair | Rich full/pair | Windows | Mapped | Online |
|---|---:|---:|---:|---:|---:|
| 5 | .099/.198 | 1.074/2.050 | .352 | .011 | .015 |
| 40 | .781/1.563 | 8.578/16.376 | 2.797 | .085 | .071 |
| 100 | 1.951/3.902 | 21.443/40.936 | 6.988 | .212 | .169 |
| 250 | 4.875/9.749 | 53.604/102.335 | 17.465 | .529 | .413 |
| 4 × 250 | 19.498/38.997 | 214.417/409.342 | 69.859 | 2.118 | 1.650 |

Confirms E01. Even full-only rich exceeds current free space. Endpoints
lose detailed attribution, windows lose out-of-window events, mapped
products lose native gradients and remapping flexibility, online moments
cannot recover lag structure, arbitrary spectra or events. Display frames
are not restart states. No product reduction authorized. Historical L
10,063,642,937 bytes scales conditionally to 252.1 GB overall or 190.5
GB native alone at 12,000 months; neither provides sufficient headroom
with 20 GB reserved. Peak scratch and actual future retention unknown.

## Equivalence, E4 and F18

Apply [all eleven gates](e02b_equivalence.json), including negative
controls. Same-build bitwise tests are stricter than decoded equality;
different reduction orders require the original scaled bounds and
independent ordered replay. No statistical substitution for a changed
deterministic trajectory. Original V02-R, A02b, observation, signed work
and restart limits remain case-specific. Preserve [E02a3-OBS-01](e02a3_numerical_interface_safety.md):
408.97499999999997 rather than 408.975 W/m² gave 0.00390625 J residual
against a 1 J normalization floor with opposing terms about 1.77×10¹³ J.
Report absolute error, original normalized error and error divided by
gross absolute work together. The tiny gross ratio does not waive the
original rejection. No new tolerance or E06 holdback exposed.

[A04 mode](../../src/ssta_model/analysis/attenuation.py), 2 days, 320 km
wave in a 2560 km periodic domain, eight phases, 0.1 m/s, no diffusion,
cell averages. Each pair below is outer 6/3 h (actual 3/1.5 h advances).

| km | Variance retained | Fundamental amplitude | Phase error rad | Limited fraction |
|---|---:|---:|---:|---:|
| 40 | .952909/.952927 | .950487/.950496 | −.003539/−.003524 | .25 |
| 20 | .993508/.993514 | .990290/.990293 | −.003029/−.003015 | .25 |
| 10 | .999253/.999254 | .998011/.998011 | −.000905/−.000887 | .125 |

Time halving has much less effect on attenuation here than spatial
refinement. Signed quadratic change at 6 h −.01118, −.001602, −.000186
in fixture normalization. Not a sharp-front or universal error envelope.

[F18 probe](../../experiments/e02b/helpers.py): full wet north cap,
unit H and κ, centre samples T=1−cos θ (quadratic near colatitude zero),
through 20° colatitude. Exact inward integrated flux 2π sin²(Δθ/2)
K m³/s. For 2°, 1°, .5°, .25° spacing the measured/exact ratios are
.99994923, .99998731, .99999683, .99999921. Compare tendencies with
the area mean of 2 cos θ/R², excluding the artificial last boundary.
Maximum relative errors with and without the first two rows agree to
shown precision: 5.08×10⁻⁵, 1.27×10⁻⁵, 3.17×10⁻⁶, 7.93×10⁻⁷.
The face-length/distance ratio cancels R. Keep area radius 6371229 m
and transport metric 6371000 m. Merely rescaling area to the latter
would take finest cap tendency from 4.92700 to 4.92736×10⁻¹⁴ K/s.
This is a labelled sensitivity, not a geometry change. Centre data
do not resolve the historical local 25/12 cell-mean example. Require
both caps, cell means, non-axisymmetric fields, actual clipped projection,
heterogeneous depth and integrated norms under independent refinement
before polar accuracy or metric-change claims.

## Decisions and feasibility

[Ranked evidence, risk, burden and tests](e02b_opportunities.json):
first observation/trace duplication, then thermal system lifetime, source
identity lifecycle, output/readback and finally schedule reuse. Defer
new native or matrix-free designs. At p=.2516, halving only the NumPy
diagnostic bucket gives 1/[(1−p)+p/2] = 1.14× hypothetically on the
profiled fixture; halving source alone gives 1.06×. Do not combine
overlapping probes or transfer these shares to ocean grids.

- **E03:** ENG-008 stays open. Separate immutable case, schedule, build
  and source admission from execution, acceptance and restart, keeping
  every mutation guard. Preserve a direct NumPy reference and explicit
  operator identities. Qualify an ordinary and a verification month at
  scale, both hemispheres and matched controls, with independent budgets,
  real forcing, writer, failure/restart and repeated cold/warm trials
  before estimating global throughput.
- **E04:** ENG-014 stays open. Investigate sharing immutable stage traces
  and reductions without changing observer timing semantics, order, work
  or ledgers. Recheck assembly reuse and solve cost on matched histories;
  hold solver, preconditioner and convergence fixed for comparison.
- **E05:** cost the restart contract, selected scientific products and
  lossless layouts independently. For V04-R, expose timestamped immutable
  snapshots with mask, units, branch, sequence and provenance. One full
  temperature frame is 1.624 MB before framing, a pair 3.249 MB. Bound
  asynchronous queues and discard only superseded display frames, never
  science. Measure snapshot copy, encoded payload, transfer, decode, seek,
  queue delay, browser memory and render latency against headless outputs.
  No browser throughput or frame rate measured.

[Historical V04-L](../v04l_long_historical_reference.md) alone gives a
paired serial scenario: 11,984.812 s / 479 calendar intervals = 25.02 s
per month, 300.25 s/year, 8.34 h/100 years, 20.85 h/250 years and
83.4 h/four such members, assuming unchanged average throughput and
no extra interruptions. Four perfectly independent workers would at best
approach one member's wall under ideal scaling, not demonstrated.
Historical bounded checks 188.149 s are already included. Current global
full-only, control-only and paired rates, long-prefix restart, future V05
forcing cost, worker scaling and whether continuous controls are necessary
are unknown. Do not halve the paired estimate or add isolated kernels.
Neither display, new storage policy nor downstream implementation begun.

## Reproduction and verification

Use the repository development environment from the project root, an
available C compiler, assertions enabled, no parallel campaigns and a
**new** directory. Keep the existing local evidence untouched. Level C
additionally requires the exact retained data; if unavailable, report it
unqualified and do not fabricate the combined summary. Inspect exit records
and logs before interpreting any output. The immutable reference is the
base production tree plus these external benchmark utilities.

```sh
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 MKL_NUM_THREADS=1
export VECLIB_MAXIMUM_THREADS=1 NUMEXPR_NUM_THREADS=1
d=$(mktemp -d runs/e02b-repeat.XXXXXX)
python -B -m experiments.e02b.launch "$d/a" a
python -B -m experiments.e02b.launch "$d/b" b
python -B -m experiments.e02b.launch "$d/c" c
python -B -m experiments.e02b.launch "$d/helpers" helpers
python -B -m experiments.e02b.audit "$d"
python -B -m experiments.e02b.summarize "$d" > "$d/summary.json"
python -B -m experiments.e02b.figure "$d/summary.json" "$d/profile.svg"
python -m pytest -ra
ruff check .
ruff format --check .
```

Local evidence under runs/e02b: declaration, environment, exact inputs,
worker records, raw observations, failed exploratory arithmetic check,
tests, staged review, live transitions, integrity, Actions and final
completion receipt. Main worker campaigns A/B/C/helpers took 87.9/55.5/
133.4/13.3 s including qualification and repeated work. Local focused
298 passed. Initial suite encountered two navigation checks while this
report was absent; after adding it 1,270 passed, 12 retained-data skips,
one Starlette deprecation warning. CI smoke tests check accounting,
manufactured controls, storage and cap identity, never shared-runner
speed. Register remains 13 verified, 3 partial (005–007), 7 open.
The publication receipt binds the final tree, local evidence and actual
push run separately to avoid self-reference.
