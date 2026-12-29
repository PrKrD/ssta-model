# E04f · Integrated full-precision qualification

**30 December 2026 · Outcome A within the bounded qualification.** The
direct native comparison was 1.52× faster end to end. Both backends
completed 366 days. The native restart after July reproduced the
uninterrupted history. No additional exact-arithmetic correction was
indicated. This is the engineering reference, not a new scientific selection.

[Machine results](e04f_results.json) · [commands](command_catalogue.md) ·
[scope tests](../../tests/test_e04f.py) · [plot source](../../experiments/e04f_figures.py)

## What was frozen

[Original E03d](https://github.com/PrKrD/ssta-model/commit/9e4555fd821c6af76914e6b43191496319969d26)
and [optimised E04e](https://github.com/PrKrD/ssta-model/commit/2ccb4fc8c6d9ecd6de91f28583adfd7867995043)
were checked against Git, completed evidence, live-document transitions
and successful pushes [52488057622](https://github.com/PrKrD/ssta-model/actions/runs/52488057622)
and [52568714783](https://github.com/PrKrD/ssta-model/actions/runs/52568714783).
All 4,862 E04e sealed entries verified. Local evidence under
`runs/e04f/` includes the declaration, plan, two independent Git roots,
required input clones, admission records, isolated builds, raw logs,
profiles, independent checks, failed harness probes and publication seals.
No historical product was updated. Apple M1 arm64, 16 GiB, 167 GiB free,
AC, Apple Clang 14, one thread including BLAS and vecLib. Budget 15 GiB
incremental, 3.5 GiB process RSS, four hours. No E06 holdback was selected;
these cases are now seen. No scientific acquisition or retirement.

The [shared runner](../../src/ssta_model/headless.py) preserves preflight
and E03d. A separate explicit e04f mode uses the identical 61-month
admission (initial bracket plus 240 scheduled phase/hemisphere entries),
not a claim to have integrated all admitted forcing. The [bounded policy](../../src/ssta_model/representative.py)
selects exactly 12 integrated months, records the actual 48-entry order
and bounds in a distinct v3 identity and rejects extra steps. The
[inspector](../../src/ssta_model/verify_history.py) derives the schedule
independently of the stored order. No v2 annual format, calendar override,
cross-identity resume or change to the original two-month route.
Annual qualification tree a350a9bec89f35a3ca53570aefd3fe013c9f38ab;
the published package must have that exact source inventory.

January 2008 bracket; zero anomaly at 1 February 2008 00:00 UTC; terminal
1 February 2009 00:00 UTC exclusive. Each control/full trajectory:
732 half-day steps, including leap day and the December–January transition.
Both 141 × 720 hemispheres, fixed late-winter H, Annual24 normalisation,
original atmospheric and Ekman heating, κ=1000 m²/s, γ=16.072239642825945
W m⁻² K⁻¹, ρ=1025 kg/m³, cp=3990 J kg⁻¹ K⁻¹. Unchanged wet-pairs-v2,
mean flow, open-boundary controls, subduction, paired obduction, zero B0
incoming anomaly, projected CN, ABA, MC MUSCL, SSP-RK2 and CFL 0.25.
CG rtol 1e−14, atol 0, cap 500. Full geographical monitoring. February
B0 quarter-day verification uses the matched half-day controls; no fine
state feeds the primary trajectory. Subsequent output is endpoint-only.

## Direct comparison, not compounded speedups

![Paired direct comparisons](e04f_direct.svg)

**1.** Each point is one matched pair; lines mark medians. February includes
the fine solve; March is ordinary. “Both” means both months' integration,
not the complete transaction loop.

| Paired median E03d/E04e | Native AB/BA/AB | Native BA/AB/BA | NumPy AB/BA/AB |
|---|---:|---:|---:|
| Complete | 1.517 | 1.515 | 1.509 |
| Integration | 1.467 | 1.457 | 1.482 |
| February integration / loop | 1.474 / 1.441 | 1.448 / 1.436 | 1.477 / 1.449 |
| March integration / loop | 1.453 / 1.884 | 1.483 / 1.908 | 1.406 / 1.695 |

A is the archive, B the optimised revision. First native wall medians
133.73 → 88.15 s; reverse 133.12 → 87.52 s. NumPy 181.25 → 120.44 s.
Native advantage about 1.36× before and 1.37× after (first block).
Native paired ranges 1.490–1.553 and 1.494–1.526, MAD 0.027 and 0.011.
Native peak RSS roughly 3% higher by paired ratio. Native journal
1,040,998 → 59,452 bytes, total only ~0.5% smaller. No multiplication
of predecessor headlines.

Fresh verified imports in separate interpreters outside the checkout.
Native builds took 3.73/0.87 s including first load, excluded from warm
cache trials. Complete wall includes package import, admission through
final checks, but excludes interpreter bootstrap, numerical imports for
calibration, external comparison and plotting. Host load, power, memory
and warnings retained. Pre/post integer and tridiagonal vector/CSR probes
were identical throughout (native first block 0.248–0.489 and 0.077–0.142 s;
reverse 0.247–0.261 and 0.078–0.085 s). No sample discarded or normalised.
Old timers include observer work; do not add records to inclusive clocks.

[Engineering equivalence](e02b_equivalence.json): same inputs, configurations,
forcing clocks, active support and transport geometry after verifying
revision-specific source/binary pins. Each backend matched directly:
46,108,016 decoded values per history across ten cases. Compared masks,
coordinates, signed finite float64 bits, common increments, tendencies,
boundary and signed process budgets, quadratic work, stage records, solver
diagnostics, physical audits, refinement and receipt membership. Timing
fields, code and implementation identities, and v2/v3 ownership checked
separately. Cold matrix reuse is excluded only on split comparisons.
Independent native profiles hashed every monitored stage, cell quadrature
and solver vector set plus sampled RK inputs, boundaries and rates.
An initial trace missed E03d's function-local solver import (58 missing
captures in north February B0); intercepting that import restored 712
records and identical digests. Both runs retained. No scientific mismatch.

## Annual measurement

Native elapsed **298.668 s**, 292.593 CPU s, including 5.217 s of explicit
prefix comparison. The first eight transactions matched the fresh E04e
reference before April on all runs. Native integration 231.367 s, output
21.629 s. Sampled execution window 17:44:15.582–17:49:13.766 UTC,
29 December 2026 (first RSS sample follows import). At this workload:
289.28 such years/day, 1.225 simulated days/s, about 105,880× real time,
0.816 s/day or 0.408 s per shared half-day across four trajectories.
Complete NumPy year 432.132 s. These are single annual observations.

![Exclusive ordinary costs](e04f_breakdown.svg)

**2.** Eleven ordinary transaction loops, 215.26 s. Integration 189.17 s.
Thermal and transport advancement together 45.3%, including convergence
and mandatory stability work. Advection accounting, solver records,
monitoring and cell bookkeeping 37.0%; other coupling 5.7%. Output
and physical audit 8.9%; endpoint reads and residual infrastructure
about 3.3%. Other includes between-hook differences; end-of-month CPU
samples include setup in February and the prefix probe in April. Do not
add nested costs. In the separate E04e profile line application took
7.17 s, CG excluding timed children 1.55 s and percentiles 5.28 s.
These are not additive annual measurements. Even halving both advancement
categories yields only ~1.29× ordinary loop speedup at fixed other costs.

![Monthly execution and resources](e04f_sustained.svg)

**3.** February's loop took 71.01 s including refinement; the ordinary
mean, median and range were 19.57, 19.01 and 18.45–21.69 s. Integration
median 16.82 s. Ordinary cost 0.610–0.700 s/day, not monotonic in history
length. Primary totals 17,556 CG iterations and 17,568 advection subdivisions.
Usually 48 iterations per simulated day over four trajectories; December
and January were slightly lower despite higher late-year cost. No evidence
that rising solver effort drove this drift.

Peak 2,933,997,568 bytes, end RSS 2.72 GB. RSS rose from 2.12 GB after
February to 2.69 GB after April and fluctuated thereafter. The large step
followed prefix decoding; later growth is not explained by new LU systems
(all primary systems warm after February). Per-month diagnostic lists
reset; committed state digests grow linearly. Allocator retention is
plausible, not proven. Neither a leak nor long-run bounded RSS follows.
Actual history 361,677,723 bytes including 323,306 receipt/head bytes;
February products 180.69 MB, ordinary products median 16.27 MB. Temporary
comparison arrays are reflected in RSS, not separately metered disk peaks.

## Physical closure and independent evidence

![Seasonal means, energy and residuals](e04f_science.svg)

**4.** Endpoint volume means and signed monthly contributions. In the south,
full dynamics finish cooler than control after a larger positive control
excursion; this is prescribed-forcing evolution from artificial zero, not
evidence of skill. Residuals are MJ, not the 10²¹ J scale above.

All monthly and February refinement gates passed. Primary maxima: CFL
0.241167, true relative algebraic residual 9.988e−15, physical residual
9.597e−10 W/m², stage relative 5.151e−14, decoded cell closure 8.882e−16 K
(rounded up). Endpoint extrema −2.080 to +2.376 K. No changed threshold.

For each trajectory independently sum C·aH·ΔT (C=ρcp) over wet cells
with accurate summation. Compare endpoint change with monthly changes,
signed process energies plus signed budget residuals, and decoded K/day
increments times actual days including numerical residual. Cap projection
is already inside diffusion; it is recorded, not added twice. Internal
face pairs cancel analytically, not necessarily bitwise. Horizontal flux
plus divergence and obduction is checked against import minus export
minus down-A plus the up-A/up-B quadrature mismatch. Preserve signs even
for negative anomalies. The predeclared accumulated bound uses the sum
of absolute decoded monthly cell reconstruction errors weighted by C·aH
plus γₙ times gross absolute endpoint, process and decoded terms,
γₙ=n·2⁻⁵³/(1−n·2⁻⁵³), n=wet count+128 (one full spatial reduction plus
product, process and calendar operations). Conservative, not a new
monthly gate or a fraction of a nearly cancelling net.

| Trajectory | Endpoint J | Sum budget residual J | Ledger gap after residual J | Bound J |
|---|---:|---:|---:|---:|
| North control | 6.800e20 | −1.444e7 | −104448 | 1.211e12 |
| North B0 | 7.059e20 | −1.500e7 | −204800 | 1.217e12 |
| South control | 3.110e19 | −2.376e7 | 466944 | 2.366e12 |
| South B0 | −6.055e20 | −1.180e6 | −131072 | 2.390e12 |

Largest monthly telescope discrepancy 204,800 J; independent cell
telescope 57,344 J; decoded tendency gap ≤149,719 J. Full monthly
ledgers, masks, variance, extrema and quadratic work are in the results.

![May and November endpoint anomalies](e04f_fields.png)

**5.** Preselected May and November 2008 endpoints. Latitude in degrees
north increases upward, longitude east; grey is excluded support. Same
symmetric scale in all panels, original grid, no spatial interpolation.

Whole-grid February, May, August, November and January checks covered
both phases, coasts, open faces, polar caps and high-current, depth-gradient
and obduction cells without choosing on errors. Direct paired exchange
and matched-input thermal solves were bit-identical. Direct face
reconstruction and ordered scatter passed their existing arithmetic bounds;
maximum matched single-substep difference 2.78e−17 K. Complete annual
NumPy controls were exact. Maximum monthly B0 separation 1.89e−15 K,
maximum volume RMS 1.23e−16 K. Observed differences, not tolerances
for arbitrary trajectories.

## Restart and verification scaling

Stop immediately after 24 accepted July transactions; 171.28 s first
process, 123.68 s fresh August–January, 7.31 s completed re-entry.
Original receipt digests unchanged; no duplicated advancement. Cold factors
rebuilt only at the first resumed step of each trajectory. Exact comparison
of 50 cases and 88,815,376 decoded values. Independent scans took
1.14/0.96/0.83 s (native, split, NumPy). Disposable failures rejected
wrong terminal, missing receipt, changed active control, altered request,
manifest bytes, damaged inactive tendency, wrong position and foreign
native pin. Inactive damage can still wait for final or restart validation.

Observed direct receipt validations 44 → 16, source inventories 31 → 5.
Annual 48 new validations plus 48 final, not v2's 1,224. Two prefix
checks, four lightweight manifest checks, five inventories, two extracts,
ten input records. Inventory and input-record counts were flat from
February through January before final verification. Annual exclusive
file verification 1.02 s, receipt validation overhead 0.50 s, active
dependency lookup 0.22 s, inventory 0.48 s, extraction 1.98 s, fingerprints
0.69 s and manifest checks 0.0024 s. No per-transaction full reauthentication.

## Conditional planning

![Projected elapsed time and storage](e04f_feasibility.svg)

**6.** Log scale. One cold start per member. Ordinary integrations and
loops scale by 365.2425/337 from the eleven ordinary months. Storage
uses twelve mean ordinary outputs/year. Scale one final scan with logical
product/dependency bytes at measured inspection throughput. Charge
February's excess over 29 ordinary days and extra bytes per verification
window (first year then every ten years, or annually). Not twelve per year.

| Paired years | Integration h | Ordinary total h | Annual check h | Ordinary GB | Annual check GB |
|---|---:|---:|---:|---:|---:|
| 1 | 0.057 | 0.067 | 0.081 | 0.20 | 0.36 |
| 10 | 0.570 | 0.652 | 0.799 | 1.96 | 3.60 |
| 50 | 2.85 | 3.25 | 3.99 | 9.77 | 18.00 |
| 100 | 5.70 | 6.50 | 7.98 | 19.55 | 35.99 |
| 250 | 14.24 | 16.25 | 19.94 | 48.87 | 89.98 |
| 4 × 250 serial | 56.95 | 65.02 | 79.77 | 195.47 | 359.91 |

Decadal checks give 66.49 h / 211.91 GB for four members. Ordinary
loop-only envelope 61.9–71.0 h from observed daily rates. One near-terminal
250-year restart adds roughly 184 s scanning plus admission, conditional
on similar I/O. Four independent histories: 96,000 v3 validations and
~591 GB logical validation reads versus 288,072,000 v2 validations.
Not a single thousand-year chain. Memory beyond one year is unknown;
storage already exceeds current free space for four members. No long run
or stochastic cost is implied.

[E02b](e02b_performance_baseline.md) used historical L throughput (83.4 h);
[E03d](e03d_representative_scale_qualification.md) extrapolated native March
integration to 152 h. [E04e](e04e_thermal_optimisation.md) gave 61–76 h
across variable March blocks. The 50–80 h aspiration remains plausible
for **integration**, not a guarantee of total runtime.

## Reproduction, ownership and next decision

Run the [catalogued commands](command_catalogue.md) in separate clean
roots with their own compiler pins. Inspect each history before consumption.
For rollback use the original Git revision and its own build in a fresh
destination. Never migrate receipts, alter seals or extend an annual
directory. Local scripts freeze, setup, build, one, direct, extra, year,
annual, compare, science, faults, results and compact retain the measurement
procedure. Preserve exact field archive and identities. With plotting
extras, run `python experiments/e04f_figures.py` from the repository root;
set E04F_FIGURES to an unused directory for fresh PNGs and statistical SVGs.
The report uses a 1,500-pixel spatial preview. All six panels inspected.
ENG-008 and ENG-014 reverified; 19 corrected and verified, four open.
Original audit and [A14](../a14_scientific_synthesis.md) unchanged.

**One immediate recommendation: E04g, a bounded accuracy–performance
investigation.** First isolate reporting cadence and weighted percentiles;
then compare solver/preconditioner and compiled substitution options,
memory traffic, compact indices and compiler choices. Only subsequently
screen mixed precision, convergence targets and larger steps or alternative
integrators. Rank by measured runtime and memory against this baseline.
Use area/volume RMS and RMS divided by nonzero reference RMS (absolute
errors at zero), maxima, regional and spatial pattern errors, means,
variance, heat, conservation, stability and temporal growth. No arbitrary
fidelity percentage or speed target. Decadal spectra, persistence,
stochastic behaviour and observational skill need other evidence.
No E04g work has begun.
