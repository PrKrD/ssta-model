# V01-G — Expanded CNES transport implementation and verification

## Decision: V02 is blocked by local numerical accuracy

**CNES supplied circulation and E3 support are operational as explicit opt-in
configuration. The declared numerical accuracy gate is not satisfied. Do not
begin V02 or silently adopt three-day, one-day or half-day coupling.**

All accepted integrations pass the original physical solver and integrated heat
guards. The block is a local time-convergence failure, not missing circulation
implementation or unexplained heat drift:

- Three versus one day fails regional p99 criteria in forced Canadian Arctic,
  Gulf Stream and Antarctic risk scopes at common completed physical dates.
- The single authorized half-day check, G3 North, shows one versus half day
  failing the Canadian scope on day 1: **RMS 0.005385 K, p99 0.027923 K**.
  Day 2 p99 is **0.010568 K**, also above 0.01 K.
- Pooled-time one/half-day statistics pass, but averaging over 28 daily outputs
  hides the short initial failure. The authoritative final decision is
  `acceptance_gate.json`; earlier pooled summaries are retained unchanged.

The limit of one finer case is exhausted. No quarter-day run, extra month,
historical baseline, V02 or V03 was performed. Resolution of the early Canadian
transient requires separately approved bounded numerical work. Half a day is a
finite reference here, **not an independently certified production policy**.

## Explicit runtime configuration

[v01g_expanded_cnes_transport.toml](../configs/v01g_expanded_cnes_transport.toml)
contains separate circulation source/support selection and numerical verification
settings. The [selection adapter](../src/ssta_model/data/circulation_selection.py)
uses the existing array-based runtime and TOML experiment architecture without
rewiring the legacy historical parser or changing default/API/frontend behaviour.

```python
selected = select_circulation(root, original_item, hemisphere, {
    "source": "cnes_cls22_supplied",
    "support": "e3_complete_known_faces",
    "variable_ekman": False,
})
```

Omitted selection, or explicit `source="maximenko", support="existing"`, returns
the original item unchanged. Existing original circulation and variable-Ekman
workflows retain their existing paths. The new fixed-mean selector rejects variable
Ekman for CNES. CNES existing support is also selectable for E1 graph verification.
There is no new Cesium or API selector and no default circulation replacement.

The adapter verifies the exact raw CNES SHA-256, sealed coarse/native candidate
hashes, coordinates, H, areas, unchanged active masks and complete native-child
support. It copies the exact float64 saved east/south faces and selected mask,
constructs `MaskedMUSCL`, and independently reproduces saved D, B_up, B_down,
S_u and λ **exactly**. No candidate preparation is repeated. Source/support and
candidate fingerprints enter each execution's explicit selection identity; the
old thermal cache identity is not presented as the selected circulation identity.

Original H, mean Ekman transport, atmospheric PC/regression forcing, anomalous
Ekman mean-gradient heating, gamma=16.072239642825945 W/(m² K), kappa=1000 m²/s,
rho=1025 kg/m³, cp=3990 J/(kg K), thermal geometry, coastline, active domain,
tropics and polar treatment are unchanged. Saved faces already contain
H v_geo,CNES + V_Ek,mean: no second Ekman transport is added. Diagnostic coarse
speed is an area-weighted native vector aggregate used only to define the
strong-current comparison scope, never to smooth or reconstruct physical faces.

### Actual runtime graph

| Metric | North | South | Global |
|---|---:|---:|---:|
| Eligible active area % | 86.098894 | 96.781170 | **92.630156** |
| Eligible wet area, million km² | 76.351405 | 135.037157 | 211.388561 |
| Upward volume Sv | 338.991358 | 587.446356 | **926.437715** |
| Downward volume Sv | 348.263592 | 603.411539 | **951.675131** |
| Nonzero artificial open faces | 6460 | 2617 | **9077** |
| Minimum positive obduction τ, days | 1.007223 | 2.291500 | 1.007223 |

Compared using actual runtime face identifiers, **7696** former E1 open faces
are internal, **10797** known but unapplied faces become internal, and **9077**
known but unapplied faces become new opens. Former E1 opens do not receive
prescribed traces: one shared prognostic reconstruction updates both cells.

The original directional zero-slope fallback is used: E3 has 2120/4285 North
cells without x/y reconstruction slopes and 830/1821 South. No new advection
scheme is implemented. Unknown physical faces remain NaN and cannot touch an
advected cell. Represented land faces remain known zero. Conservative diffusion
uses the unchanged original active thermal geometry, including supported
core/fringe exchange; it does not transfer heat through represented land.

Remaining known opens exchange with an explicitly external reservoir. They do
not deposit advected heat into unsupported active fringe cells. Outside E3,
original surface processes and diffusion remain active, while unsupported
advection and paired exchange are absent. Periodic longitude and independent
polar treatment are retained.

## Deterministic February experiment

All trajectories cover **1 February–1 March 1979**, 28 actual calendar days.
No initial temperature is taken from ERA5. Each hemisphere has one saved signed
field, reused bitwise by both principal policies, both physical cases and its
matched controls. A compact cosine taper of radius three computational cells
avoids relying solely on single-cell impulses; inactive cells stay NaN.

| Hemisphere / patch | Exact coarse row,column | Centre | Peak K |
|---|---|---|---:|
| North Canadian obduction | 24,539 | 78.125°N, 90.375°W | +1 |
| North Gulf Stream | 108,572 | 36.125°N, 73.875°W | −1 |
| North ordinary interior | 100,640 | 40.125°N, 39.875°W | +1 |
| North newly internalized E1 edge | 69,605 | 55.625°N, 57.375°W | −0.8 |
| South Antarctic parent | 112,615 | 76.125°S, 52.375°W | −1 |
| South ordinary interior | 50,120 | 45.125°S, 60.125°E | +1 |
| South newly internalized E1 edge | 70,592 | 55.125°S, 63.875°W | +0.8 |

The Antarctic parent is obtained from the saved native mapping of native
row 225,column 1230; it and its supported surrounding cells are exercised, rather
than treating that native extreme as a coarse prognostic point. Newly internalized
patches are chosen deterministically from actual graph transitions, separated
from the other patches. Saved locations/masks permit exact reproduction.

- **G1:** actual runtime zero RHS, shared internal cancellation, water continuity,
  instantaneous conservative equivalence, matching constant reservoirs and
  expected zero-subsurface relaxation pass. Existing diffusion tests and unchanged
  homogeneous linear diffusion/damping/exchange preserve zero; no unnecessary
  monthly nullspace trajectory or weakened near-zero-work guard is introduced.
- **G2:** signed initialization, advection, paired exchange, damping and diffusion;
  both prescribed heat sources OFF. The external anomaly reservoir is explicitly
  zero at both policies, independent of adjacent active fringe temperatures.
- **G3:** identical initialization with original February atmospheric PC forcing
  and anomalous Ekman heating ON. Fresh no-advection/no-obduction controls have
  the same forcing, H, initial field, gamma, diffusion and tested CN policy.
  Float64 control monthly endpoints supply original physical-time linear inflow
  and adjacent-cell face averaging. N03 historical control temperatures are not used.

Principal maximum coupling intervals are 3 and 1 days, both CN/ABA, CFL=0.25,
CG rtol=1e-14 and unchanged physical guards. February gives 10 B stages of
2.8 days or 28 of one day. Each A stage covers half its coupling interval, with
the original physical clock, not a concatenated A+B elapsed month. The single
conditional finer case is G3 North at 0.5 days with its own fresh control.
In total there are **9 main hemispheric trajectories and 5 controls**, all for
the same February. Every actual coupling stage and completed coupling state is
retained in float64, with CG, CFL, budgets, roughness, gradients and local histories.

## Water, heat and source accounting

The actual graph uses D=ΣF, B_up=max(D,0), B_down=max(−D,0), S_u=−D/A and
λ=B_up/(AH). D=B_up−B_down is exact. Source/native gross exchange, independently
differentiated pumping, rate caps and smoothing are not substituted.

Instantaneously, gradient-form MUSCL plus paired obduction equals

\[
AH\dot\Theta'=-\sum_fF_f\Theta'_f+B_{up}\Theta'_b-B_{down}\Theta',
\quad\Theta'_b=0.
\]

At finite split stages, actual SSP-RK2 traces and CN reduced old/new temperatures
differ. The saved quadratures retain U_A, L_A, U_B and signed external import/
export, with mismatch δ=U_A−U_B. Actual combined transport energy is
−export+import−L_A+δ, agreeing with the original flux/correction/obduction ledger.
Cold anomalies can give negative signed export/removal; those are not absolute
heat magnitudes. No cancellation is manufactured from unrelated saved states.

For G3 North, δ is −5.89179e17 J at three days, −5.21343e16 J at one day and
−1.29196e16 J at half a day. This is retained finite split-quadrature accounting,
not an unexplained source. Atmospheric/Ekman energies independently equal their
prescribed area-integrated rate times the real month duration, as checked by
the unchanged coupler. Diffusion's global net is roundoff; open and downward
departures are not required to conserve layer anomaly content.

| Maximum across accepted trajectories | Measured | Original limit |
|---|---:|---:|
| Implicit physical residual W/m² | 2.354e-10 | 1e-6 |
| Implicit physical relative residual | 1.023e-14 | 1e-10 |
| Split-stage heat relative residual | 7.137e-14 | 1e-10 |
| Coupled monthly heat relative residual | 2.915e-14 | 1e-8 |
| Advective relative budget residual | 1.724e-15 | 1e-10 |
| Actual absolute-face CFL | 0.245552 | 0.25 |

Maximum absolute monthly heat residual is 7.668e6 J on the corresponding much
larger physical heat/work scale. Signed, positive, negative and absolute heat
contents use rho cp ΣAHΘ. Actual cellwise heat changes and scale-aware residuals
are retained; no global recentering or rescaling occurs. All integrated active
states are finite and all physical guards pass. Thermal compatibility and the
old configuration's unchanged geometry are verified independently of numerical
temperature agreement.

## Numerical accuracy and the failed acceptance gate

The original area-weighted N02/N04 estimators are reused: RMS, signed and mean
absolute difference, p99 and maximum, with exact date/cell, plus regional heat,
process budgets, gradients and neighbour contrasts. Masks include full active,
E3, reconstruction-safe interior, open-boundary reconstruction neighbourhood,
top-decile actual diagnostic current speed, established regions and five-cell
risk neighbourhoods. These operator-local masks do not prove absence of
accumulated boundary influence.

Three/one-day completed solutions coincide at days **14 and 28**; initialization
is excluded. Split-stage states are inspected separately, not interpolated and
called simultaneous numerical references. One/half-day comparison has 28 common
daily completed endpoints. Both pooled-time and per-date statistics are saved.
The same limits—RMS≤0.005 K, p99≤0.01 K, max≤0.05 K—apply at every reported
scope/date for final acceptance. No threshold is relaxed when a short transient
is diluted by pooling over a longer window.

| Pooled three−one day, full active | RMS K | p99 K | Maximum K |
|---|---:|---:|---:|
| G2 North | 0.00008615 | 0.00004139 | 0.00729264 |
| G2 South | 0.00003460 | 0.000000292 | 0.00645590 |
| G3 North | 0.00045237 | 0.00152044 | 0.03213147 |
| G3 South | 0.00011614 | 0.00026586 | 0.01194140 |

Small full-domain errors do not satisfy all regional criteria:

| Pair / failed scope / elapsed day | RMS K | p99 K | Max K |
|---|---:|---:|---:|
| 3−1 d G3 North Canadian, day 14 | 0.004505 | **0.030304** | 0.032131 |
| 3−1 d G3 North Gulf Stream, day 14 | 0.003285 | **0.014951** | 0.016550 |
| 3−1 d G3 North Gulf Stream, day 28 | 0.004305 | **0.019831** | 0.021536 |
| 3−1 d G3 South Antarctic parent, day 14 | 0.003278 | **0.011941** | 0.011941 |
| 1−0.5 d G3 North Canadian, day 1 | **0.005385** | **0.027923** | 0.028527 |
| 1−0.5 d G3 North Canadian, day 2 | 0.002408 | **0.010568** | 0.010691 |

The principal maximum is at **78.125°N, 90.375°W**, North row24,column539,
on **15 February 1979**. The finer maximum is at the same cell on **2 February**,
signed one−half day −0.028527 K. Other failed maxima are Gulf Stream
35.625°N,74.375°W (row109,column571) and Antarctic 76.125°S,52.875°W
(row112,column614). Complete regional signed/absolute means, heat differences
and integrated process differences accompany the comparison JSONs.

Pooled one/half-day Canadian statistics are RMS 0.001246 K, p99 0.004629 K and
max 0.028527 K; this earlier pooled result motivated a provisional one-day
recommendation in `decision.json`. The subsequent time-resolved review exposed
day 1–2 failures. **`acceptance_gate.json` supersedes that provisional pooled
decision.** Both records are preserved without changing their values. A controlled
regression test explicitly checks that pooled percentiles can hide a short risk
transient. The one-day and half-day solutions remain finite references, not truth.

### Stiffness and local behaviour

The unforced Arctic target falls from 1 K to 0.003661 K at the first 2.8-day
completed endpoint, then rebounds to 0.041475 K at day 5.6. One-day values decay
more smoothly (0.230880 at day1, 0.136852 day2, 0.082015 day3). This localized
three-day response is consistent with unresolved stiff/split dynamics. It is
not diagnosed merely from a sign change. Forced B stages can change sign while
advection and prescribed inflow subsequently change the completed state again;
their values must not be compared as equal-time full solutions.

Existing high-mode power diagnostics, stage extrema, neighbour contrasts,
gradients and local histories were retained. The fastest *global* sparse mode
can be dominated by unchanged polar diffusion, not the targeted Arctic exchange;
its weak excitation does not certify local accuracy. Maximum recorded projection
across all cases is about 1.88e-6 K. Full-stage extrema span −2.37143…0.99726 K
(the initial maxima include 1 K); no fields are clipped. No material unexplained
domainwide persistent checkerboard pattern was identified, but the demonstrated
local convergence failures are sufficient to block V02 regardless of that finding.

## Measured cost, no optimization

`OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1` was enforced. Times below are actual
loop seconds including monitoring, excluding source loading and output export.

| Case | Three-day North / South s | One-day North / South s |
|---|---|---|
| G2 main | unavailable / 3.367 | 3.507 / 4.172 |
| G3 main | 2.899 / 3.842 | 3.940 / 4.851 |
| G3 matched control | 0.482 / 0.526 | 1.180 / 1.317 |

The single G3 North half-day main/control cost 5.568/2.273 s. Forced G3 main
totals are 6.741 s at three days and 8.791 s at one day, a measured ~30.4%
increase in this matched workload. Control totals are 1.008/2.497 s. One timing
sample is not a general performance guarantee.

Actual A substeps are **600 North / 660 South** at February's three-day maximum,
and **616/672** at one day; G3 North half day uses 672. N03's saved February
counts are 280/280 at the same three-day policy: the new graph's actual CFL work
count is **2.14×/2.36×** greater. That is a substep-count comparison, not an exact
wall-clock slowdown. Coverage, initial states and instrumentation also differ.
N03's 95.074 s main /35.344 s control timings span a full five years and are not
matched wall-time benchmarks for these February cases.

G3 main implicit-operator times North/South are 0.383/0.429 s at three days and
0.859/0.963 s at one day; advection with actual quadrature costs
2.227/3.161 s and 2.335/3.206 s. CG means are 9.5/9.6 and 7.11/7.14,
maximum 10/8 respectively; half-day North mean/max is 6.05/7. Full per-case
operator, solver, CFL, coupling and monitor timing records are saved. Implicit
step timings include residual/guard work, not just bare CG. Quadrature overhead
is included in advection time and not separately isolated. No optimization ran.

### Reporting recovery and timing limitation

The four principal controls and G2 North three-day integration completed before
a reporting KeyError: raw advection diagnostics call their field `substeps`, not
`advection_substeps`. Existing states, stage ledgers and guard evidence established
completion; they were **not rerun**. Only missing reports were recovered, and
remaining authorized cases continued. The lost G2 North three-day outer-loop
time is explicitly unavailable. Measured solver/callback timings survive, but
are not substituted for that missing wall time. Future cases persist loop timing
before postprocessing. The original driver source hash/snapshot and recovery
record remain intact. An earlier initialization metadata integer serialization
issue was fixed before temperature integration; saved North initialization was
verified equal and reused, not overwritten.

## Outputs, verification and next decision

Independent products are under
`runs/scientific_analysis/v01g_expanded_cnes_transport/`: runtime graph verification,
exact initial fields and locations, per-case resolved configuration, full-precision
controls/coupling/stage states, actual budgets/quadratures/solves, comparisons,
failed-scope evidence, timing, four figure families and integrity/provenance.
The directory is outside disposable preview UUID retention/clearing. It adds no
pinned catalogue entry and remains Git ignored.

The [thin driver](../experiments/verify_v01g_expanded_cnes_transport.py) exposes
prepare, integrate, analyse, report and read-only verify. The conditional finer
command is restricted to the single recorded failed case. Existing accepted
integrations can only have missing reporting recovered; failed or incomplete
scientific integrations are not automatically rerun. For this completed evidence:

```sh
OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 .venv/bin/python experiments/verify_v01g_expanded_cnes_transport.py verify
```

Software verification: **389 full Python tests pass**, with one existing non-failing
Starlette/httpx deprecation. The initial focused gate passed 49 tests; the final focused gate passes 50,
including the transient-percentile regression. Ruff lint/format pass (239 Python
files). Read-only preservation verifies **5,465 original files unchanged**,
including all prior baselines, Paint Drops, S01–S05, N01–N04, V01/V01-E/V01-F,
CNES/Maximenko sources/candidates, caches, configuration and provenance. Existing
production/default source files are not edited. No frontend changes require
browser/frontend checks.

The implementation and water/heat accounting are verified, but **V02 is not
ready under the declared numerical gate**. A separately approved early-time
Canadian convergence investigation, potentially half versus quarter day in the
affected first days, is the smallest next numerical question; it is not performed
or automatically scheduled here. Do not approve half day merely because it was
the finest available result. Keep all accepted depth, coastal, geostrophic,
gross/net exchange, external-reservoir and zero-subsurface-anomaly limitations
explicit. Budget closure and software tests do not physically validate the ocean
or remove the failed numerical acceptance criteria.
