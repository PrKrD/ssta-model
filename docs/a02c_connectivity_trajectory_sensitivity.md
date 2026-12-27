# A02c — Accumulated historical MUSCL connectivity sensitivity

28 December 2026 · V04-B B0 · February 2008–January 2013

**F10 produced a measurable coastal response but did not change the
evaluated B0 conclusions.** The largest saved difference was 0.00849249 K
at the Netherlands donor. Four O02 footprints exceeded 1e−8 K, none
exceeded 1e−6 K, and the Q3 comparison changed only at roundoff. The
correction does not explain the historical variance deficit. This is
direct evidence for five-year B0, not for other integrations.

## Question and frozen design

[A01](a01_historical_result_identity.md) and [A01b](a01b_case_selection_cache_correction.md)
distinguish B0 from its no-transport control. [A02](a02_dry_face_connectivity.md)
identified three fluxes whose MC traces could depend on disconnected water.
[A02b](a02b_muscl_connectivity_correction.md) corrected the directional
eligibility masks prospectively. This experiment measures the accumulated
response, not just differences at an identical input state. It does not
replace the historical simulation.

Started on clean main `70ad1c7b7280743aa4c05ffabbc45c313ec3be0e`. This is
the A02b code base, **not** the historical execution revision. The archived
production sources and per-month records, rather than a publication date,
identify the old run. Before integration the [plan](../configs/a02c.toml)
and [execution declaration](../runs/a02c/pair/declaration.json) were frozen;
declaration SHA-256 `f384e22b5a2af20b007da3a1d509e481614cd9a371bbb17591b01dd9433c51ef`.
It records 4,485 input/source paths, the B definition, local build and both
packed identities. The [B integrity manifest](../runs/scientific_analysis/v04b_prescribed_subsurface/integrity.json)
is pinned by the A01b resolver. Native B0 and control chains, B0 compact
footprints, initial fields, selected geometry and control endpoints were
verified before use. The A02b receipt and A02 seals were checked and the
E3 geometry comparison repeated. The tests also repeat the A02b fixed-state
comparison. No inference about the original compiled binary follows from
using a fresh isolated build.

Two and only two continuous northern runs start at zero on 1 February 2008.
Each advances its **own** full previous state. No intermediate archive
restart. Legacy uses `masked-muscl-mc/core-only-v1`; corrected uses
`masked-muscl-mc/wet-pairs-v2`. Same Python process, compiled C kernel,
one BLAS and OpenMP thread, forcing and zero incoming source providers.
The physical E3 grid, active fringe, winter H, paired exchange and open
faces are unchanged. The [B configuration](../configs/v04b_prescribed_subsurface.toml)
and archived definition agree. Annual24 turbulent and Ekman fields retain
their actual PC dates without recentering; mean Ekman is not added again.
Density 1025 kg/m³, heat capacity 3990 J/(kg K), damping 16.072239642825945
W/(m² K), diffusivity 1000 m²/s. The accepted full polar cap remains a
single thermal degree of freedom. Real-calendar half-day ABA, implicit
Crank–Nicolson (CG relative target 1e−14), MUSCL SSP-RK2 CFL ≤0.25.
No B1 subsurface heating.

The original production loop indexes runners and states by phase and
hemisphere. The [monthly solver](../src/ssta_model/fixed_layer_baseline.py)
selects substeps and solves only on that hemisphere's operators. No global
state, norm, CFL or dynamic equatorial exchange enters a step. Both branches
use the same authenticated northern no-transport control endpoint pair,
interpolated over the whole interval in physical time. No new control or
southern integration. Southern eligibility, packed operators and prescribed
inputs are identical under both rules. Induction from the same initial state
therefore permits reuse of retained southern states in the combined evaluation;
this is not a new independent southern replay.

### Screens fixed before seeing differences

* Require exact state and applied-tendency replay, including dense samples,
  coordinates, dates and physical budgets, before interpreting a pair.
* Treat 1e−8 K as a conservative descriptive detection screen, not proof
  that every smaller difference is roundoff. Report strict exceedances
  through 0.1 K. Review core and six-cell area RMS, weighted p99 and peak
  against 0.005, 0.01 and 0.05 K from [B's step checks](v04b_prescribed_subsurface.md).
  Also flag cell RMS ≥10% of its legacy temporal SD. These are comparison
  scales, not a local solver-error estimate.
* Review 1% of the historical local or deep variance gap, 1% of B0 SD in
  support RMS, or absolute shifts ≥0.01 in correlation or coherence. Check
  printed precision, signs and ordering separately. A screen is neither
  statistical significance nor a physical uncertainty bound.

### Diagnostics

All differences are corrected minus fresh legacy unless specified. Monthly
native summaries use completed endpoints; pooled statistics give months
equal weight. Signed and absolute means include both cell and area versions.
Quantiles are inverse cumulative area fractions of absolute differences.
Volume is active area times H. The A02 donor and receiver indices, not
coordinate boxes, define the six seeds. Distance is minimum great-circle
separation (radius 6371 km), or shortest path on the undirected active
cardinal graph with at least one actual wet child pair, using edge lengths
or edge counts separately. These describe reach, not flow direction, a
tracer trajectory or proof of a specific route. Neither the coarse graph
nor the numerical grid resolves disconnected sub-block waters. Native
coastal/interior distance and rapid-obduction masks come from A02. Native
O02/Q masks identify contributing grid cells, not footprint averages.

For endpoint legacy state L, corrected state C and the same reservoir,
the total advection difference splits exactly into
[A₂(L) − A₁(L)] + [A₂(C) − A₂(L)]. The first is direct; the second is
state-dependent. The [monthly records](../runs/a02c/pair/) retain both
rates and all three face changes, plus actual applied K/day differences.
Direct changes in d(ΣVT²/2)/dt are F Δq (T_right − T_left) using signed
volume transport in m³/s. Internal signed heat still cancels. Endpoint
half-square changes include forcing, damping, diffusion, boundary exchange,
paired vertical exchange, finite steps and splitting. Rates sampled at
endpoints are not integrated work. In particular the advection quadrature
and implicit obduction quadrature need not match; the measured difference
enters the physical exchange identity. No claim of a closed dissipation
budget, generic resolution result or multidecadal extrapolation.

For O02, use the original sparse H-volume footprint map, successful Argo A
potential-temperature cells and active overlap area. Pair completed B
endpoints with forcing-labelled observations, **not** monthly-mean model
values. [Q3](v04q3_ecco_comparative_diagnosis.md) uses its own clipped
527-node map and matched wet area. Rebuild elapsed-time trapezoids including
the prior endpoint: February 2008 and February 2009 use all retained
half-days, the other 58 months only their two endpoints. Fit each series'
own forcing-month climatology on the five common years, independently for
each arm and Argo. Partial footprints inherit the original Argo estimate.
Repeat on the 90 complete cells. Neither sampling scheme is a uniform
dense monthly integration.

Population moments use identical fixed area weights for cell and regional
statistics. Mean local variance equals variance of the regional series plus
area-mean temporal variance of departures from that series. Local SD and
centred RMSE are roots of weighted mean squares; correlations average
cellwise Pearson coefficients. Lags use intact segments; seasons follow
forcing labels. The fraction of deficit removed is (corrected variance −
legacy variance)/(Argo variance − legacy variance), not evidence of skill.

## Replay and accumulated response

[Legacy ledger](../runs/a02c/results/legacy.json) · [replay and monthly
RMS figure](../runs/a02c/results/figures/replay.png) · [saved times](../runs/a02c/results/saved_times.json)

Legacy reproduction error was **zero** (maximum absolute, RMS and signed
mean) for 60/60 endpoints, all 174 stored samples including shared starts
in the two dense months (59 and 57 samples), and all monthly tendency
variables including numerical residual and cap projection. All model
coordinates, elapsed seconds and times matched exactly. Execution records
matched apart from separately recorded source/operator versions. Physical
exchange, heat content and budget dictionaries matched exactly. Rebuilt
legacy O02 endpoints equal the compact B0 record; Q3 node endpoints,
trapezoids and mapped means equal the retained arrays. Original O02 local
and regional variance and ACF metrics and Q3 statistics were reproduced
before interpreting changes. No historical replay allowance was needed.

The first detectable response was already present at 12:00 on 1 February
2008: 2.077e−7 K at cell 13065, two cells above 1e−8 K. This is the first
saved half-day, not a substep onset estimate. The maximum over all saved
times was at 00:00 on 1 November 2009, following October forcing. Only
two months support intramonth claims; unsaved peaks cannot be bounded.

[Native ledger](../runs/a02c/results/spatial.json) · [differences and
distances](../runs/a02c/results/propagation.npz) · [pathway series](../runs/a02c/results/figures/paths.png)

| Support | Cells | Area m² | Volume m³ | Area RMS K | Volume RMS K | Peak K |
|---|---:|---:|---:|---:|---:|---:|
| North active | 60,172 | 8.868e13 | 9.076e15 | 6.944e−6 | 3.833e−6 | .008492 |
| North core | 44,177 | 7.635e13 | 8.355e15 | 6.964e−6 | 3.424e−6 | .008492 |
| Donors | 3 | 1.206e9 | 6.041e10 | .001386 | .000997 | .008492 |
| Receivers | 3 | 1.395e9 | 7.235e10 | .000957 | .000657 | .006395 |
| Union | 6 | 2.601e9 | 1.328e11 | .001175 | .000829 | .008492 |
| One wet edge | 11 | 6.064e9 | 3.302e11 | .000230 | .000235 | .001186 |
| Two | 18 | 1.037e10 | 5.378e11 | .000135 | .000149 | .001106 |
| Three–five | 92 | 6.952e10 | 3.383e12 | 4.664e−5 | 5.537e−5 | .001064 |
| Six–ten | 283 | 2.270e11 | 1.244e13 | 8.637e−6 | 9.901e−6 | .000186 |
| More than ten, reachable | 58,886 | 8.652e13 | 8.976e15 | 2.457e−7 | 2.019e−7 | 7.185e−5 |
| Rapid obduction | 806 | 1.202e12 | 1.379e14 | 4.268e−5 | 1.930e−5 | .008492 |
| Coastal <100 km | 11,952 | 1.482e13 | 9.161e14 | 1.697e−5 | 1.204e−5 | .008492 |
| H <50 m | 22,665 | 1.623e13 | 5.771e14 | 1.479e−5 | 1.201e−5 | .008492 |
| H 50–<150 m | 30,124 | 6.039e13 | 5.347e15 | 3.464e−6 | 3.061e−6 | .001333 |
| H ≥150 m | 7,383 | 1.206e13 | 3.151e15 | 2.976e−9 | 2.354e−9 | 1.759e−7 |

Core signed mean / MAE were −2.803e−8 / 1.469e−7 K by cell and
−6.860e−9 / 4.184e−8 K by area. Core area p50/90/95/99/99.9 were
9.71e−17, 1.75e−15, 5.32e−12, 5.47e−8 and 4.79e−6 K. At the final
1 February 2013 endpoint core signed area mean, area MAE, area RMS,
volume RMS and maximum were +6.54e−9, 1.90e−8, 9.84e−7, 5.41e−7 and
3.153e−4 K. Core legacy SD was .2623 K, six-cell SD .1554 K. The
largest single-cell RMS/SD was 0.995%. Worst monthly six-cell area RMS
.004518 K and p99 .008492 K stayed below the predeclared comparators;
so did the core. The localized signal is real despite the small global RMS.

| A02 face, donor → receiver | Maximum-magnitude signed donor / receiver ΔT (K) | Forcing month | Direct nonzero endpoints / 60 |
|---|---:|---|---:|
| 22109 Netherlands 54010 → 54011 | −.008492 / +.006395 | Oct 2009 | 21 |
| 50000 Arctic 55.625°E 13071 → 12351 | −.000926 / +.000485 | Mar 2012 | 42 |
| 50517 Arctic 52.625°E 13785 → 13065 | +.001333 / −.000754 | Mar 2011 | 52 |

[Spatial and reach figure](../runs/a02c/results/figures/extent.png).
Ever above each threshold at the 60 monthly endpoints (union of cells,
not a simultaneous area). Distance maxima need not occur at the same cell.

| Strictly above K | Active cells | Area km² | Direct km | Wet km | Max hops |
|---:|---:|---:|---:|---:|---:|
| 1e−8 | 5,800 | 2,163,369 | 1,070 | 1,209 | 141 |
| 1e−6 | 1,092 | 563,086 | 473 | 628 | 53 |
| 1e−4 | 63 | 32,552 | 111 | 144 | 9 |
| 1e−3 | 8 | 3,450 | 27 | 27 | 3 |
| 1e−2 | 0 | 0 | — | — | — |
| 1e−1 | 0 | 0 | — | — | — |

None of the 876 wet-graph-unreachable active cells exceeded the lowest
screen. The northern Atlantic and Pacific box peaks were 3.57e−8 and
5.00e−15 K; the largest effects fall outside the basin boxes. There is
propagation, including beyond the six cells at 0.001 K. The February–January
annual core RMS sequence was 5.79, 8.68, 2.28, 10.77 and 3.54 microkelvin.
Northern active DJF/MAM/JJA/SON RMS was 7.01/8.29/3.82/7.77 microkelvin.
Pulses grow and decay; summer was weaker in this record. Neither monotonic
growth nor equilibration nor a general seasonal law follows.

## Historical scientific comparisons

[O02 results](../runs/a02c/results/O02.json) · [Q3 results](../runs/a02c/results/Q3.json)
· [variance and support figure](../runs/a02c/results/figures/support.png).
Both model arms round to the same values shown below. Local, regional and
departure columns are K²; the last column is the signed fraction of the
historical **local** deficit removed.

| Support | Model local / Argo | Model regional / Argo | Model departures | ΔT area RMS K | Gap fraction |
|---|---:|---:|---:|---:|---:|
| O02 22,052 | .042920 / .181189 | .00059819 / .00102579 | .042322 | 4.368e−11 | −2.50e−14 |
| Deep 6,491 | .021705 / .159940 | .00030534 / .00141093 | .021400 | 2.440e−11 | −1.16e−13 |
| Q3 120 | .094083 / .432469 | .075730 / .094125 | .018353 | 1.460e−16 | +8.20e−17 |
| Q3 complete 90 | .104137 / .444712 | .087086 / .109100 | .017051 | 1.516e−16 | +8.15e−17 |

Area/volume denominators in m²/m³ respectively: 1.916e14/2.563e16,
4.964e13/1.179e16, 8.901e11/1.785e14, 6.848e11/1.281e14. The O02
native contributing set included 29 cells over 1e−8 K; after aggregation
only four footprints (52014–52017, 16 footprint-months) exceeded it,
maximum 1.182e−8 K. Deep peak 4.03e−9 K. Matched calendar-centred Q3
peak 1.33e−15 K is consistent with floating-point noise; do not interpret
its sign. The tiny negative O02 fraction is not evidence of degradation.

| Model support | Local SD K | Local r / centred RMSE K vs Argo | Lag 1 / 3 / 6 / 12 | Regional/local |
|---|---:|---:|---:|---:|
| O02 | .2072 | .3504 / .4136 | .794 / .453 / .114 / −.145 | .01394 |
| Deep | .1473 | .3098 / .3904 | .795 / .435 / .048 / −.184 | .01407 |
| Q120 | .3067 | .3734 / .6467 | .884 / .429 / .146 / −.307 | .80493 |
| Q90 | .3227 | .3714 / .6538 | .885 / .425 / .135 / −.315 | .83626 |

Decomposition residual ≤8.89e−16 K². Largest seasonal variance shift
5.34e−14 K² or less; absolute correlation/lag and coherence shifts
≤1.66e−11 and ≤3.75e−13 across reported supports. The ledgers include
both scales, every season, area and volume, depth, basins, interior and
support edges. O02 variance-pattern r remained .242935. Q120's model
regional/local ratio .805 versus Argo .218 remains distinct from the
model/Argo ratio for the regional variance, also about .805. The local
deficit remains large even when regional averaging conceals it.

## Physical and numerical checks

[Budget ledger](../runs/a02c/results/budgets.json) · [conservation and
mixing figure](../runs/a02c/results/figures/budget.png)

| Maximum | Legacy | Corrected | Limit |
|---|---:|---:|---:|
| Absolute face CFL | .21736 or less | .21736 or less | .25 |
| Physical W/m² | 3.884e−10 | 3.899e−10 | 1e−6 |
| Solver relative | 9.153e−15 | 9.144e−15 | 1e−10 |
| Stage relative | 9.757e−15 | 9.430e−15 | 1e−10 |
| Advective relative | 4.679e−15 | 4.775e−15 | 1e−10 |
| Monthly relative | 1.002e−14 | 1.002e−14 | 1e−8 |
| Cell closure / tolerance | .000340 or less | .000340 or less | 1 |

All solves accepted. Both forced runs ranged from −2.628 to +2.625 K
at monitored stages. A zero-start forced model is not bounded by zero;
the original SSP-RK2 stage envelopes and finite-state tests passed.
Substeps and physical CFL matched. Applied atmospheric and Ekman heating,
zero incoming anomaly and boundary imports matched exactly. Different
exported temperatures changed cumulative export by +1.423e15 J; **volume
transports did not change**. Five-year signed heat-content change differed
by +1.223e14 J. Contributions include advection flux −1.423e15 J,
divergence correction +7.029e14 J, damping +8.159e14 J, obduction
+2.617e13 J and net diffusion +2.44e3 J (cancellation scale). The
A-minus-B upward exchange quadrature mismatch changed by −1.051e12 J,
already included in the exchange reconciliation, not an extra source.
Monthly cell increments show diffusion redistribution up to .002388 K/day
and advection changes up to .003244 K/day; changed physical tendencies
are responses to the changed states, not parameter changes.

Maximum direct, state-response and total endpoint advection differences
were 4.296e−8, 1.455e−8 and 4.071e−8 K/s respectively (not simultaneous
maxima). All twelve overlapping A02b common-state trace and work records
matched exactly. Direct half-square work was negative on 115 of 180
pathway samples, zero otherwise; face means in table order were −1.341,
−.539 and −3.413 K² m³/s. Actual ΔE ranged from −4.806e7 to +1.255e7
K² m³ and ended at −1.307e6. Its changing sign illustrates why the local
first-order fallback cannot be identified with accumulated dissipation.

## Historical impact and decision

| Claim | Classification | Evidence and consequence |
|---|---|---|
| B0 vs control on O02 | VERIFIED INSENSITIVE | B0 .042920 vs control .060342 K²; the gap persists. No repetition. |
| No-transport control dynamics | NOT DEPENDENT | No MUSCL step; retained reservoirs apply to both. |
| B0 coastal and rapid-obduction values | MEASURABLE BUT INTERPRETATION UNCHANGED | Document the local peaks and stencil limitation; use v2 for future cell-level work. |
| B0 deep deficiency and variance pattern | VERIFIED INSENSITIVE | Negligible gap fraction and pattern-r change on fixed support. |
| Q3 local, regional and spatial coherence contrast | VERIFIED INSENSITIVE | Both matched sets at roundoff; no change in relative ordering or the uncertainty of the regional claim. |
| [L initialization and long memory](v04l_long_historical_reference.md) | INDIRECTLY CONSTRAINED | B0 comparator perturbation is small; L0's developed initial state and its own legacy history were not rerun. |
| B1 and other shared E3 physics or different forcing | INDIRECTLY CONSTRAINED | Same paths only if geometry is shared; altered anomalies can activate different slopes. Not paired here. |
| Alternative grids, untested longer trajectories and other coherence diagnostics | UNVERIFIED | No quantitative transfer from this five-year experiment. |
| Observations and independent ECCO estimates | NOT DEPENDENT | Unchanged external references, not generated by this stencil. |

No historical repetition is indicated for these tested B0 claims. Preserve
original labels and seals. Do not silently substitute v2 states into legacy
comparisons. A new claim requiring exact coastal values or a corrected
long-history result would require its own matched execution. F08 and the
broader F20 question remain for A04. No A03, A04 or V05 work initiated.

## Reproduction, resources and integrity

The experiment used Python 3.11.6 in the project environment. Free space
was 210.58 GB before and about 195 GiB after. Ordinary paired serialization
was estimated at 576 MiB; only one new monthly serialization was needed
at once. Successful transient files were reduced to lossless active endpoints,
trapezoids, two dense month pairs and ledgers. Original data, caches and
results were not removed. Local A02c storage about 217 MiB; estimated peak
well below 1 GB including temporary verification. Pair wall time 1333.72 s
including checks (1294.07 s monthly loop), maximum RSS 1,642,741,760 bytes.
Analysis 35.86 s, RSS 1,515,094,016 bytes. All five multipanel figures
were inspected. The 241-test suite including exact offline analysis replay
passed with one unrelated deprecation warning; Ruff lint and format passed.

The [pair receipt](../runs/a02c/pair/receipt.json) SHA-256 is
`4b10f1ec107e560b1d6c847fa5a5ff7d21c36fd8790a2e28020b185bf1937507`.
The [completion receipt](../runs/a02c/completion.json) binds output hashes,
test command, authorized document deltas and published source identity.
Generated products stay local under runs. For offline replay use a fresh
identifier, with OPENBLAS_NUM_THREADS and OMP_NUM_THREADS set to 1:

```sh
.venv/bin/python -B experiments/analyse_a02c.py repeat
MPLBACKEND=Agg .venv/bin/python -B experiments/plot_a02c.py repeat
SSTA_A02C_HISTORY=1 .venv/bin/python -B -m pytest tests/test_connectivity_response.py
```

[Integration entry](../experiments/a02c.py) and [paired utility](../src/ssta_model/analysis/connectivity_pair.py)
record the original invocation: single-thread environment as above,
`.venv/bin/python -B experiments/a02c.py`, on the declared predecessor
with the A02c additions and original retained tree. It requires the
predecessor HEAD and document bytes and refuses an existing pair directory.
Do not advance another trajectory as part of analysis replay.

**A. F10 corrected and historical impact sufficiently constrained.
Preserve legacy historical results with documented limitations and proceed
to A03 using corrected future production physics.**
