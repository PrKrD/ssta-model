# N02 — Higher-order numerical coupling and computational efficiency

N02 is complete as a bounded numerical investigation. **Crank–Nicolson with
A–B–A Strang splitting at three-day maximum coupling is the best demonstrated
accuracy/cost policy for the tested baseline windows and interpretation targets.**
Relative to the finite quarter-day CN/ABA reference, its worst RMS/p99/local
differences are **0.001375/0.006601/0.016550 K**, versus
0.003403/0.016381/0.039928 K for half-day BE/Lie. Paired production-style tests
use **47.3%** of half-day BE/Lie's runtime. This is a recommendation for explicit
future experiments, not a default change or frozen-baseline replacement.

CN is not L-stable; stiff-mode persistence remains a real limitation. Observed
real-data RMS order is 1.57–1.89, not uniformly two. All references are finite.
No five-year/multidecadal simulation, S05 resumption, physical change, frontend/API
development, catalogue change, clipping or smoothing occurred.

## Physical inputs and design

The original prognostic equation remains `Theta_t=B(Theta,t)+A(Theta,t)`, with
the full surface forcing/damping, conservative diffusion and prognostic paired
obduction in B, and unchanged gradient-form MUSCL–MC/SSP-RK2 advection in A.
Retain the original 0.5° grid, active/core/support masks, fixed geographically
varying late-winter H, mean geostrophic/Ekman face transports, original historical
atmospheric PCs and anomalous Ekman-gradient heating, gamma=16.072239642825945
W/(m² K), kappa=1000 m²/s, rho=1025 kg/m³, cp=3990 J/(kg K), paired exchange,
zero incoming subsurface anomaly and CFL 0.25. Variable Ekman flow is off.
No historical temperature tendency or blending enters N02.

The exact N01 windows are February–March 1979, April–May 1979 and April–May 1983.
Each starts from the original preceding saved baseline state, including both
monthly endpoints. Principal comparisons hold the original float64 matched-control
trajectory fixed and interpolate it in physical time. Later warm starts are not
continuous refined historical trajectories. All 24 N01 main references at 3, 1,
0.5 and 0.25 days were verified and reused, not regenerated.

[Configuration](../configs/n02_higher_order_coupling.toml) predeclares RMS <=0.005 K,
area-weighted p99 <=0.01 K and local maximum <=0.05 K. Use identical full-active,
supported, reconstruction-safe interior, boundary-influenced, strongest-current,
frontal and established regional masks. Every maximum is retained even when
global RMS passes. Numerical interpretation tolerances are not physical constants.

Initially screen all four new methods at three and one days: 48 trajectories.
Before looking at refinements, select at most two one-day candidates on the
accuracy/cost Pareto frontier, ranked by maximum-error times runtime. A routing
limit of 0.25 K (five times the target, not an accuracy acceptance threshold)
prevents automatic expansion of plainly unpromising candidates. This selected
CN/ABA and BE/BAB; only those received half/quarter-day runs. CN/BAB remains
compared at both screening intervals but is not assigned an observed real-data
refinement order.

## Formulation, order and affine forcing

| Method | B integrator | Chronological stages over one coupling interval delta |
|---|---|---|
| Reference | Backward Euler | B(delta), A(delta) |
| A | Backward Euler | B(delta/2), A(delta), B(delta/2) |
| B | Crank–Nicolson | B(delta), A(delta) |
| C1 | Crank–Nicolson | B(delta/2), A(delta), B(delta/2) |
| C2 | Crank–Nicolson | A(delta/2), B(delta), A(delta/2) |

Each operator covers delta physical time, not a total elapsed 2*delta. B-A-B's
advection spans the entire original physical interval. A-B-A's advection stages
cover its first and second halves, using offsets t and t+delta/2. B's source is
constant within the original forcing month. The boundary clock does not advance
by adding all split-stage durations, and no coupling interval crosses a monthly
forcing discontinuity. Actual `delta=T/ceil(T/(maximum_days*86400))` is used;
three-day maxima are not exact uniform ratios across calendar months.

For a locally smooth/linearised affine problem, augment theta by a constant 1:

```text
A(theta)=L_A*theta+a, B(theta)=L_B*theta+b
tilde_A = [[L_A,a],[0,0]], tilde_B = [[L_B,b],[0,0]].
```

With `[X,Y]=XY-YX`, the chronological B-then-A Lie map has logarithm
`h*(tilde_A+tilde_B) + h²/2*[tilde_A,tilde_B] + O(h³)`.
The affine commutator contains both
`(L_A*L_B-L_B*L_A)*theta` **and** `L_A*b-L_B*a`.
Constant prescribed heating cannot be omitted from this analysis.

For exact subflows, B-A-B's leading logarithmic defect is

```text
h³*( [tilde_A,[tilde_A,tilde_B]]/12
     - [tilde_B,[tilde_B,tilde_A]]/24 ) + O(h⁵).
```

A-B-A exchanges A and B. Symmetric splitting cancels the h² commutator, but
requires sufficiently accurate subflows. BE's affine subflow defect is
`h²/2*L_B*B(theta)+O(h³)`; two half BE stages retain an h² defect, approximately
half the full BE coefficient. Thus BE/BAB remains generally first order.
CN has local affine defect `h³/12*L_B²*B(theta)+O(h⁴)` and second-order global
accuracy for the linear B subproblem. CN/Lie remains first order because of
splitting. CN/Strang is formally second order for smooth consistent subflows.
MUSCL branch changes, nonsmooth fields, CFL quantisation, boundary time dependence
and projection can reduce observed order. The manufactured affine commutator
coefficients are checked against independent matrix exponentials.

For the actual time-dependent boundary term a(t), augment the smooth vector-field
analysis by a clock. A advances that clock; B's within-month source is autonomous.
Correct full/half advection times are therefore essential. The autonomous matrix
coefficients above illustrate the affine commutators rather than assuming that
the actual boundary term is constant or the nonlinear limiter never changes.

## Crank–Nicolson system and true stage ledgers

Using N01's original reduced volumes V and areas A, set C=rho*cp,
`M=diag(V)` and `K=L+diag(A*gamma/C+W_lambda)`. The actual monthly source is
`q=sum_native(A_i*(F_turb_i+Q_Ek_i))/C`, in K m³/s. The original reduction is
volume weighted; fully active polar rows remain one cap DOF with summed V/A/
conductances, not separate zero-distance wedges. Geometry is unchanged.

The implemented stage of duration d solves

```text
(M/d + K/2)*theta_new = (M/d - K/2)*theta_old + q.
```

For S=diag(1/A), solve the same area congruence system
`S*(M/d+K/2)*S*x=S*rhs`, with `x=A*theta_new`. The left matrix is SPD because
K is symmetric positive semidefinite and M/d strictly positive. The original
sparse longitude-line preconditioner uses half-weighted diffusion/relaxation
and the full storage diagonal. CG rtol=1e-14, atol=0, maximum 500 iterations.
No dense global matrix is constructed. Each stepper has fixed physical
coefficients; caches distinguish method and actual stage duration. BE retains
its original cache keys and default arithmetic. CN full and half stages cannot
reuse an incompatible factorisation. Three-day calendar durations can require
two factorizations per window; uniform one-day stages reuse one duration.

For CN use **reduced** `theta_avg=(theta_old+theta_new)/2`, expanded back to
native active cells for work. Each B stage records its actual duration and:

- atmospheric and Ekman energies, `d*sum(A*F)`;
- surface damping, `-d*sum(A*gamma*theta_avg)`;
- obduction, `-C*d*sum(V*lambda*theta_avg)`;
- diffusion, `-C*d*sum(L*theta_avg)` from independent face differences;
- actual heat-content change and residual.

BE uses endpoint temperature. A uses actual SSP-RK2 external tracer-flux and
divergence-correction ledgers, adding both half-advection stages for A-B-A.
Forcing is not applied twice when B is split into halves. The independent
physical residual is `C/A*(M*(new-old)/d+K*avg-q)`, W/m². Fresh algebraic
residual and physical face-difference evaluation remain independently recorded.
No cancellation of exchange and divergence work at different stage temperatures
is imposed.

Original guards are retained: maximum physical residual 1e-6 W/m², physical
relative residual 1e-10, monthly coupled heat-budget tolerance 1e-8 and original
advective conservation checks. An additional relative stage check is conservative
at near-zero work: a controlled unforced constant-diffusion case produced a
roundoff-level temperature change but a large relative-work ratio and was rejected.
No guard was loosened to accept it. Constant transport preservation and the
diffusion nullspace are independently verified to float64 accuracy. This near-null
relative-work limitation is retained explicitly rather than claiming a universal
production solver. Accepted forced-baseline cases do not encounter it.

## Controlled gate and stiffness

The pre-data gate passed 40 tests; the final expanded gate passes 47. Tests
cover analytical damping/constant forcing, independent sparse CN systems,
conservative diffusion, variable H and relaxation, coasts/incomplete support,
polar reduction, noncommuting affine operators, source energies, stage clocks,
actual A-B-A boundary calls, method/duration cache safety, rejected CG diagnostics
and unchanged omitted options. Manufactured orders are 0.9992 (BE/BAB),
1.0040 (CN/Lie), 2.0061 (CN/BAB) and 1.9987 (CN/ABA).

For scalar `theta_t=-r*theta+P`, deviations from equilibrium have amplification
`R_BE(z)=1/(1+z)` and `R_CN(z)=(1-z/2)/(1+z/2)`, z=r*d. CN changes sign for
z>2 and tends to -1, whereas BE tends to zero. CN is A-stable but not L-stable.
An anomaly crossing zero in a forced main run alone is not an instability test.

The actual reduced implicit operator is similar to the symmetric
`M^-1/2*K*M^-1/2`. A deterministic 40-iteration sparse power/Rayleigh calculation
and conservative Gershgorin bound bracket its largest rate:

| Hemisphere | Rayleigh lower estimate (s⁻¹) | Conservative upper bound (s⁻¹) | Maximum local diagonal rate (s⁻¹) |
|---|---:|---:|---:|
| North | 0.0300393 | 0.0302671 | 0.0151336 |
| South | 3.07342e-5 | 3.17079e-5 | 1.58607e-5 |

Relative eigenvector residuals are 0.00777/0.01247; these are not exact eigenvalues.
Maximum local surface-plus-obduction rates are only 1.20888e-6/1.24726e-6 s⁻¹.
Diffusion, especially narrow high-latitude cells, creates the extreme stiff rates.
A diagonal timescale is not a coupled eigenvalue. At three days, local diagonal
z>2 covers 10.54%/1.20% of area; at one day 3.64%/0%. A zero southern diagonal
fraction does not exclude an oscillatory coupled mode: its spectral rate still
permits z>2. No physical face or cap was modified to improve these bounds.

Isolated unforced tests use both the saved baseline initial field and a
unit-normalized approximate high mode, with original physical coefficients.
There is **no increase in mass-weighted anomaly energy**. Nevertheless, after
eight three-day intervals, northern high-mode energy remaining is 99.18% for
full CN and 96.77% for two CN halves. Southern values are 0.0273% and approximately
4.94e-14%. Full CN alternates high-mode phase; two half stages give different
damping. Thus conservation/stability do not imply adequate stiff-mode accuracy.

Two instrumentation-only repeats of the selected early-window CN/ABA three-day
case record every split stage (64 samples per hemisphere). All monthly endpoints
are bitwise identical to the existing screen; all 42 additional implicit solves
pass the original guards. Maximum absolute projection onto the same approximate
stiff mode is 2.61e-8 K north and 8.34e-4 K south. The southern maximum occurs
at initialization. The northern coefficient alternates with little damping at
that tiny amplitude; the southern coefficient alternates and decays. This one-mode diagnostic does not bound all stiff modes or
prove their absence. Neither hemisphere has an active polar-cap transport core
cell, so these cases do not establish coupled cap-core behaviour. The scalar
records and additional PNG/PDF are in `stage_monitor/`; original execution
records and the primary 11,672-solve summary remain unchanged.

In the real-data screen, selected three-day CN/ABA neighbour-contrast RMS is at
most 1.00404 times the finite BE quarter-day reference; CN/Lie reaches 1.05337.
This is a descriptive grid-scale contrast, not a replacement diffusion operator
or a universal stability threshold. All selected candidate discrepancies remain
small against finer references, with no material artificial pattern established
in these baseline windows. That does not remove CN's stiff-mode risk under new
initial states or forcing. Retain BE/Lie fallback if unacceptable ringing occurs.
An L-stable second-order method may be studied separately; no SDIRK or other
additional solver is implemented here.

## Screening, reference uncertainty and real-data convergence

All 48 screened runs passed. Screening against finite N01 BE quarter-day selected
CN/ABA and BE/BAB for 24 further runs. The BE reference's remaining first-order
bias initially favoured BE/BAB by partial error cancellation. With the refined
CN reference, CN/BAB is more accurate than BE/BAB at the shared one-day setting;
CN/ABA still dominates CN/BAB in accuracy and runtime. The original screen and
selection are retained rather than rewritten after this information.

An independent eighth-day BE/Lie reference was constructed only for the demanding
early window, both hemispheres. Worst quarter-minus-eighth BE RMS/p99/max are
0.000854/0.003408/0.010059 K. Eighth-day BE is still not exact. The diagnostic
`2*BE_quarter-BE_half` is explicitly not a conservation-verified trajectory.
Quarter-day CN differs from that diagnostic by at most 0.001267 K locally and
0.000209 K at p99 in the early window.

To address CN's observed sub-second-order behaviour and CFL quantisation, only
two additional eighth-day CN/ABA early-window runs were justified and recorded
before execution. Quarter-minus-eighth CN worst RMS/p99/max are
**0.00001646/0.00005635/0.00053842 K**. The selected three-day candidate versus
eighth-day CN is 0.001285/0.005640/0.016647 K; one-day CN is
0.000212/0.000912/0.004272 K. These margins support the finite-reference decision,
but do not prove exact accuracy. Eighth-day CN is the finest actually tested CN
reference only in this early window; other windows use quarter-day CN.

Worst across all windows and common masks against finite quarter-day CN/ABA:

| Scheme | Max days | RMS K | p99 K | Local max K | All criteria | Core seconds, six global months |
|---|---:|---:|---:|---:|---|---:|
| Original BE/Lie | 3 | 0.018588 | 0.090138 | 0.202639 | Fail | 14.90 |
| BE/Lie, N01 fallback | 0.5 | 0.003403 | 0.016381 | 0.039928 | Fail* | 36.33 |
| A: BE/BAB | 3 | 0.005347 | 0.021668 | 0.047348 | Fail | 19.61 |
| A: BE/BAB | 1 | 0.001796 | 0.006955 | 0.015258 | Pass | 35.21 |
| B: CN/Lie | 3 | 0.014265 | 0.067974 | 0.187317 | Fail | 14.60 |
| B: CN/Lie | 1 | 0.005062 | 0.022558 | 0.066958 | Fail | 23.24 |
| C1: CN/BAB | 3 | 0.002212 | 0.010206 | 0.027957 | Fail | 19.36 |
| C1: CN/BAB | 1 | 0.000320 | 0.001487 | 0.004691 | Pass | 35.98 |
| C2: CN/ABA | 3 | 0.001375 | 0.006601 | 0.016550 | Pass | 15.05 |
| C2: CN/ABA | 1 | 0.000215 | 0.000902 | 0.004202 | Pass | 23.83 |
| C2: CN/ABA | 0.5 | 0.0000556 | 0.000199 | 0.001263 | Pass | 38.88 |

*N01 half-day passed against BE quarter-day. Its failure here is against a
different, less biased finite reference and is consistent with N01's explicit
reference-error warning; it does not rewrite N01 evidence. Different columns
may attain maxima at different places/times. Full signed means, MAE, p95/p99,
regional monthly means, gradient/heat-content differences and maps are retained.

Uniform 1/0.5/0.25 day same-method differences give:

| Scheme/scope | RMS observed-order range | Maximum-norm observed-order range |
|---|---|---|
| BE/BAB full active | 1.001–1.034 | 0.917–1.188 |
| CN/ABA full active | 1.573–1.891 | 1.098–1.945 |
| CN/ABA interior | 1.530–1.884 | 1.098–2.022 |
| CN/ABA boundary-influenced | 1.851–2.006 | 1.528–2.024 |
| CN/ABA frontal decile | 1.549–1.835 | 1.098–2.002 |

The methods have their expected manufactured orders; actual order is reduced
or variable. Advection CFL subdivision can retain nearly the same actual RK
substep while outer coupling is halved. Limiter/reconstruction branch changes
and non-smooth fronts also matter. The three-day maximum is not treated as an
exact uniform refinement ratio. Projection is unchanged and idempotent after
reduction; no claim is made that any one of these mechanisms uniquely explains
the observed order. Exact second order is not imposed on the data.

## Error mechanisms, controls and ledgers

CN/Lie alone improves the original three-day maximum only from 0.202639 to
0.187317 K. BE/BAB reduces it to 0.047348 K, while CN/BAB reaches 0.027957 K
and CN/ABA 0.016550 K. Implicit accuracy and splitting both matter. A useful
matched-work comparison is BE/BAB at one day versus BE/Lie at half day: both
use **724 half-day BE solves and 3,620 advection CFL steps** across the study,
yet their maxima are 0.015258 versus 0.039928 K. Symmetric interleaving therefore
offers substantial improvement at comparable implicit work.

These differences are not an additive causal decomposition. BE/BAB changes
both ordering and B stage size; source-affine commutators, nonlinear limiting,
boundary timing and evolving tracer interact. Formal order alone cannot select
the best scheme. At three days, CN/ABA is 22.3% faster than CN/BAB and has
smaller error; at one day it is 33.8% faster and also more accurate here.

The selected three-day northern maxima occur at 41.625°N,49.375°W (February 1979,
0.016550 K), 41.125°N,45.875°W (April 1979,0.009691 K), and
40.625°N,59.875°W (April 1983,0.014796 K), all reconstruction-safe interior.
Southern maxima include interior and boundary-adjacent cells. Fronts, rapid
relaxation and stiff/high-latitude diagnostics are investigated separately;
no single geographical association is declared the unique cause.

The same-policy CN/ABA three-day no-advection/no-obduction control is tested only
in the early window. Its worst local difference from N01 BE quarter-day control
is 0.006560 K, and from the control Richardson diagnostic 0.001369 K. Replacing
the frozen original control in the selected main run changes temperatures by
up to **0.015564 K**. End-to-end selected-policy versus N01 BE quarter-day
end-to-end maximum is 0.020710 K. Principal scheme error, control error and
end-to-end differences are not silently combined. No new five-year control exists.

There are **80 stored bounded trajectories**, plus eight paired production-style
timing repetitions with reused identical state evidence, two stage-monitor
repetitions, and isolated stiff-mode
tests. All **11,672 instrumented implicit solves** passed, including 256 isolated
stiff-test solves; no failed real solve or trajectory was accepted. Maximum
physical residual is 1.43e-8 W/m², monthly relative heat residual 2.14e-13,
stage relative heat residual 4.93e-13, actual CFL 0.249648. Independent atmospheric/
Ekman source energy error is <=1.33e-15 relative to absolute source work.
Both split operators cover exactly each calendar month; forcing is not doubled.
Global conservative diffusion remains roundoff and is not normalised by its
near-zero net budget in the comparison figure. No local integrated process
budgets are invented from monthly endpoints.

## Efficiency and numerical policy

Comparable single-thread OpenBLAS/OMP timings use the unchanged C advection kernel:

| CN composition | Max days | Implicit solves | Advection steps | Implicit s | Setup s* | Advection s | Scalar diagnostics s | Total s |
|---|---:|---:|---:|---:|---:|---:|---:|---:|
| BAB | 3 | 252 | 3,482 | 7.18 | 0.52 | 8.38 | 2.28 | 19.36 |
| ABA | 3 | 126 | 3,608 | 4.08 | 0.40 | 8.94 | 1.14 | 15.05 |
| BAB | 1 | 724 | 3,620 | 16.13 | 0.29 | 9.06 | 6.58 | 35.98 |
| ABA | 1 | 362 | 3,620 | 8.87 | 0.19 | 9.29 | 3.21 | 23.83 |

*Setup is included in implicit time, not added again. A-B-A halves the number
of implicit solves; extra half-advection calls and CFL rounding partly offset
the saving. Three-day/one-day maximum CG counts are 9/7 for ABA and 8/6 for BAB.
Every case retains mean/max iterations, cache-reuse flags, failures/retries,
actual counts and process RSS. Maximum execution-process high-water RSS is
about 0.95 GB, including loaded shared references; it is not isolated case memory.

Two paired production-style repeats in the early window disable scalar/stage
diagnostics. Global two-month means are **9.207 s BE/Lie half-day** and
**4.355 s CN/ABA three-day**, a 52.7% reduction. Every repeated result matches
its saved instrumented trajectory bit for bit. This also demonstrates unchanged
default BE arithmetic against existing N01 states. Timings exclude input loading,
preparation and NetCDF writing.

The unconstrained maximum-error/runtime Pareto frontier contains fast but
inaccurate CN/Lie three-day and CN/ABA at 3, 1 and 0.5 days. Among configurations
meeting the interpretation targets, CN/ABA three-day is the cheapest demonstrated
point. One-day CN/ABA offers a substantial accuracy margin at higher cost and
still beats half-day BE/Lie accuracy and instrumented runtime. Quarter-day CN
is excluded as a zero-error Pareto candidate because it supplies a finite reference.

Instrumented extrapolations for selected three-day CN/ABA, including a newly
computed same-policy control: **3.47 minutes for five years, 20.80 minutes for
thirty years and 51.99 minutes for seventy-five years**. Main-only one-day CN/ABA
estimates are 3.97/23.83/59.57 minutes; its full control cost was not measured.
Assume comparable hardware, one thread, state/iteration behaviour and mean-flow
geometry. Short-window setup/diagnostics are included; I/O/preparation, possible
long-run memory pressure and changed forcing/mode content are not. These are
extrapolations, not measured long integrations.

Recommend **explicit CN/ABA, maximum three days, CFL 0.25, CG rtol=1e-14 and all
unchanged physical guards** for a future same-policy baseline experiment under
these targets. Use one-day/quarter-day checks for more demanding fronts or
tighter claims; retain half-day BE/Lie as the verified fallback with an L-stable
implicit block when
stiff-mode ringing or conservative near-zero-work guards make CN unsuitable.
That half-day fallback retains N01's pairwise qualification, not a new absolute
accuracy guarantee: against N02's CN reference its p99 fails the stricter target.
The existing quarter-day BE results meet the N02 pairwise targets at higher cost
and provide a conservative option when stiff damping is essential.
Do not automatically adopt this as a default or replace the frozen baseline.
Future forcing/initial states, long trajectories and control behaviour beyond
the early window remain untested. A future full-length numerical reference
requires separate approval; N02 runs no such experiment.

## Products, provenance and reproduction

Outputs: `runs/scientific_analysis/n02_higher_order_coupling/`, outside interactive
clearing/retention. They include float64 accepted states and calendars, true solver
diagnostics, stage/process ledgers, manufactured data, stiffness bounds/curves,
screen and selective refinement tables, full-precision spatial/gradient fields,
independent reference checks, diagnostic Richardson fields, matched-control and
end-to-end results, production timings, explicit failure lists and integrity seals.

Ten PNG/PDF figure categories cover scheme diagrams; scalar amplification/error;
manufactured convergence; real-data norms; spatial errors; fronts/relaxation;
stiff modes; integrated work; accuracy/runtime; and observed order. Scientific
fields are full-precision computational data, not viewer aggregates. No Cesium
frames, precision buffers or registrations are generated.

```sh
# Exact original verified inputs; no existing N02 outputs. Each stage refuses overwrites.
OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 .venv/bin/python experiments/run_n02_higher_order_coupling.py prepare
OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 .venv/bin/python experiments/run_n02_higher_order_coupling.py gate
OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 .venv/bin/python experiments/run_n02_higher_order_coupling.py controlled
OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 .venv/bin/python experiments/run_n02_higher_order_coupling.py screen
OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 .venv/bin/python experiments/analyse_n02_higher_order_coupling.py screen
OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 .venv/bin/python experiments/run_n02_higher_order_coupling.py reference
OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 .venv/bin/python experiments/run_n02_higher_order_coupling.py refine
OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 .venv/bin/python experiments/run_n02_higher_order_coupling.py stiffness
OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 .venv/bin/python experiments/analyse_n02_higher_order_coupling.py refined
OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 .venv/bin/python experiments/run_n02_higher_order_coupling.py control
OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 .venv/bin/python experiments/run_n02_higher_order_coupling.py benchmark
# Two justified finer CN checks only; inspect prior reference uncertainty first.
OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 .venv/bin/python experiments/run_n02_higher_order_coupling.py higher-reference
OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 .venv/bin/python experiments/analyse_n02_higher_order_coupling.py finish
OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 .venv/bin/python experiments/run_n02_higher_order_coupling.py monitor
.venv/bin/python experiments/run_n02_higher_order_coupling.py verify
.venv/bin/python experiments/run_n01_numerical_convergence.py verify
.venv/bin/python -m pytest -q
.venv/bin/ruff check .
.venv/bin/ruff format --check .
```

All **3,404** recorded original scientific/input/cache files, N01's exact inventory,
stopped S05 evidence and catalogue bytes remain unchanged. Original execution and
publication hashes are retained rather than rewritten to match current source.
Later workflow/report additions have separate fingerprints. A final validation-only
addition restores original rejection of infinite/wrong-shaped Ekman inputs in
the new entry point. All executed inputs satisfy that predicate; removing just
those validation lines reproduces the executed coupling source hash. The original
and final gates coexist; no trajectory was rerun to disguise source differences.
The legacy endpoint-ledger coupling route also explicitly rejects a CN stepper;
CN must use the stage-average path. Removing that validation-only guard recovers
the executed legacy source hash. Default BE arithmetic is unchanged.

The baseline factory's compatibility/display metadata is not storage precision:
all accepted scientific arrays are verified float64 K with exact calendars,
initial states and masks. The constructor's omitted method remains backward Euler;
the original default Lie/preview/API behaviour is unchanged. CN and symmetric coupling are
available only through explicit offline options. Frontend/API/catalogue files
are untouched, so browser/frontend work is unnecessary. S01–S05 remain closed.

Final checks pass **355 Python tests**, Ruff lint and formatting (**199 Python
files**), read-only N01 verification and the N02 state/stage/input integrity audit.
The existing Starlette/httpx deprecation is non-failing. No original physical
budget guard or default numerical setting was weakened.

The results justify a promising numerical policy for the tested physical baseline,
not observational validation, a universally exact reference, unique causal error
partitioning, or guaranteed stiff/long-run performance. No physical recalibration,
new closure, adaptive stepping, extra solver family or subsequent science task began.
