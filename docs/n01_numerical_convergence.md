# N01 — Baseline numerical convergence and solver robustness

N01 is complete as a **bounded assessment of the original prognostic baseline**.
Three-day coupling has material local error. Half-day coupling passes the
predeclared pairwise criteria against the finest tested quarter-day policy in
all investigated windows and masks. This does not make quarter-day an exact
reference or establish long-run convergence. The implicit solver is robust on
the investigated baseline states; the S05 failures do not generalise to them.

Recommend an explicit **0.5-day maximum coupling, CFL 0.25, CG rtol=1e-14**
policy for subsequent routine comparisons, retaining both original physical
budget guards. Use quarter-day verification for fronts and small temperature
signals. This is a tested pairwise policy, not a guarantee of absolute 0.01 K
accuracy. The remaining-reference-error assessment below is essential.
No defaults or frozen reference were changed. A separately approved refined
five-year baseline and matched control are recommended before new quantitative
physical comparisons; N01 did not run them. S01–S05 remain closed and unchanged.

## Original formulation and calendar

Using [canonical notation](notation.md), the model remains

```text
dTheta/dt = (F_turb + Q_Ek - gamma*Theta)/(rho*cp*H)
            + A(Theta) - lambda_obd*Theta + D(Theta).
```

The original 0.5° computational geometry, geographically varying fixed late-winter
H, active/core masks, mean geostrophic plus mean Ekman faces, original historical
atmospheric-PC and anomalous Ekman-gradient heating, gamma=16.072239642825945
W/(m² K), kappa=1000 m²/s, rho=1025 kg/m³, cp=3990 J/(kg K), paired prognostic
obduction and zero incoming subsurface anomaly are retained. Variable Ekman flow
is off. No historical temperature tendency, blend or boundary correction enters
the N01 equation. S01 is used only for frozen diagnostics, masks and selection.

January 1979 initialization is represented at 1 February. Forcing-month label i
selects the original `history[h+'_pcs'][i]` and saved Ekman-heating field i.
Both forcings remain constant over that real Gregorian month. For duration T
and requested maximum d days, `n=ceil(T/(86400*d))`; the actual equal coupling
interval is `delta=T/n`. Three-day February 1979 intervals are **2.8 days**;
March intervals are **31/11 days**. The 1, 0.5 and 0.25 day policies divide
these integer-day months exactly.

```mermaid
flowchart TD
    A[Original monthly PCs and Ekman heating held fixed] --> B[Construct n calendar coupling intervals]
    B --> C[Implicit backward Euler: surface forcing, damping, diffusion, obduction]
    C --> D[Explicit MUSCL MC and SSP RK2 advection]
    E[Original saved float64 control, interpolated in physical time] --> D
    D --> F[Actual CFL subcycles at or below 0.25]
    F --> G[Implicit and stage-weighted tracer heat ledgers and independent guards]
    G --> H{Month complete?}
    H -->|No| C
    H -->|Yes| I[Save float64 interval-end state]
```

The implicit process block precedes advection, using first-order Lie splitting.
The block is backward Euler, first order in time. MUSCL–MC with SSP-RK2 is
second order for an adequately smooth advective subproblem, but the limiter can
reduce local accuracy. The combined scheme is **first order**, not second order.
An advection substep is not a coupling interval: its count is
`ceil(delta*max(absolute_face_rate)/0.25)` and it completes delta exactly. Original
matched-control face averages are linearly interpolated at each actual RK stage
time; changing coupling leaves the principal control trajectory fixed.

Actual implicit removal and forcing energies and SSP-RK2 external tracer fluxes
and divergence corrections enter the original integrated heat ledger. They are
not falsely cancelled at mismatched split-stage temperatures. Physical volume
geometry and paired lambda are unchanged. No adaptive coupling, revised splitting,
solver replacement or new physical closure is introduced.

## Exact implemented implicit system

Let C=rho*cp, reduced cell volume V, reduced cell area A, L the symmetric
conservative diffusion graph Laplacian including kappa, and
`W_lambda=sum_native(V_i*lambda_i)` in a reduced DOF. Set

```text
theta_old = sum_native(V_i*theta_i) / V
q = sum_native(A_i*(F_turb_i + Q_Ek_i)) / C
K = L + diag(V/delta + A*gamma/C + W_lambda)
c = V*theta_old/delta + q
S = diag(1/A)
B = S*K*S
x = A*theta_new
b = S*c
B*x = b.
```

V is volume, not mass in kilograms; its internal name is `mass`. A fully active
polar row exactly at ±90° becomes one cap DOF: V, A, sources and meridional
conductances sum; temperature is volume weighted. H is not changed. No zero-length
zonal cap faces or land links are invented. The guard checks the bulk cap,
not fictitious separate co-located wedge budgets.

L is symmetric positive semidefinite, with equal/opposite shared-face fluxes.
The positive `V/delta` diagonal makes K SPD even on disconnected components.
Positive area congruence preserves SPD for B. The preconditioner is the original
longitude-line block Jacobi sparse LU: full diagonal plus same-row neighbours,
natural ordering and no diagonal pivot threshold. No dense global matrix is built.
CG starts from `x0=A*theta_old`, with maximum 500 iterations and `atol=0`.
The installed SciPy CG tests a recursively updated residual against
`rtol*norm(b)`; N01 independently recomputes `r=b-B*x` with a fresh sparse matvec.

The independently reconstructed physical residual, W/m², is

```text
E = C/A * [V*(theta_new-theta_old)/delta + L*theta_new - q]
    + gamma*theta_new + C/A*W_lambda*theta_new.
```

Diffusion uses face differences for this check, avoiding Laplacian row-sum
cancellation for uniform fields. Algebraically **E=-C*r**. There is no extra
`1/delta` multiplier in that residual conversion. For a fixed temperature error,
however, the storage term is `C*H*error/delta`. Also b is approximately
`H*theta_old/delta` when storage dominates. Thus a relative CG criterion can
permit larger absolute heat-flux residual as delta decreases or anomaly/depth
scales increase. A small L2-relative residual does not bound a maximum cell to
1e-6 W/m². Recurrence residual drift and independent floating-point evaluation
are additional distinctions; none is assumed to explain every failed solve.

The original physical relative check is `norm(E)/norm(C*b) <= 1e-10`, and the
original independent maximum guard is `max(abs(E)) <= 1e-6 W/m²`. Neither is
loosened. Physical area-weighted RMS/p95/p99 are new diagnostics, not replacements
for either guard.

## Optional instrumentation and solver audit

[Diffusion diagnostics](../src/ssta_model/core/solver_diagnostics.py) record actual
delta, iterations/status, RHS norm, fresh absolute/relative algebraic residual,
physical max/area-RMS/p95/p99, conversion roundoff, maximum DOF/native representative,
latitude/longitude, cap membership, local effective H, area/volume, old/new anomaly,
forcing, relaxation, scaled diagonal and area ranges, preconditioner, timings and
accept/reject status. The sink adds month and coupling-step index, including for
rejected solves. Optional advection timing retains actual CFL substep counts.
No full-grid implicit substep fields are saved. Callback omission retains the
original solution and return diagnostics; no default extra sparse matvec or
percentile calculation occurs. Controlled tests verify bitwise equality.

Before temporal runs, 24 representative baseline-state/delta combinations were
solved at each CG tolerance. Same physical state, forcing and delta distinguish
solver error from temporal error. Manufactured/small-grid tests independently
solve sparse systems and cover uniform/sharp/smooth fields, variable H, incomplete
coastal support, polar reduction, units, calendar and explicit rejected diagnostics.

| CG rtol | Accepted solves | Mean/max iterations | Maximum physical residual (W/m²) | Maximum temperature difference from 1e-14 (K) |
|---|---:|---:|---:|---:|
| 1e-12, original | 24/24 | 7.00 / 10 | 9.03e-8 | 2.76e-12 |
| 1e-13 | 24/24 | 7.25 / 11 | 3.37e-8 | 1.47e-12 |
| 1e-14, N01 opt-in | 24/24 | 8.04 / 12 | 6.99e-10 | 0 |

For the same early northern state, scaled RHS norm increases from 0.09302 at
2.8 days to 1.03790 at 0.25 day, consistent with inverse-duration storage scaling.
Default physical residual is 7.67e-9 versus 9.03e-8 W/m² respectively, although
residuals need not vary monotonically with iterations. Maximum conversion-evaluation
roundoff in this audit is 1.02e-10 W/m², much smaller than the 1e-6 guard.
Default CG is already adequate on these states. Tighter rtol increases mean
iterations about 15% and the summed single-solve timings about 12%; it provides
guard margin at negligible temperature change. No retry/refinement remedy is
needed by this baseline evidence, so none is introduced.

## Predeclared temporal design

[Tracked criteria and matrix](../configs/n01_numerical_convergence.toml) were
saved before examining timestep results: RMS <=0.005 K, area-weighted p99 <=0.01 K,
local maximum <=0.05 K; same-delta solver differences must be <=1e-6 K. These
interpretation tolerances address small future scientific differences and
frontal anomalies; they are not physical constants or universal accuracy bounds.

The two-month windows are February–March 1979, April–May 1983 and April–May 1979.
The third follows the largest saved, global area-weighted RMS **baseline prognostic
advection tendency**, excluding overlap with required windows. All eligible
scores and selection were saved before convergence runs. This transparently
selects strong baseline transport rather than a convenient low-error interval.

Each hemisphere/policy starts from the exact preceding original baseline state.
Use 3, 1, 0.5 and 0.25 day coupling with rtol=1e-14, original CFL and original
saved float64 control. Instrumented three-day repeats support comparable timing
and solver diagnostics; their largest difference from the original saved states
over all six windows is **4.79e-11 K**. Separate original-tolerance early repeats
recover the frozen reference **bit for bit** in both hemispheres. The original
reference is never replaced or regenerated. Later warm starts are bounded
perturbations, not refined historical trajectories from 1979.

Both integrated monthly states are analysed. Masks are full active, supported
transport, original reconstruction-safe interior, boundary-influenced, per-hemisphere
area-weighted strongest-current decile, initial-temperature-gradient decile, and
the established four basin boxes. Strong-current selection uses fixed S01 speed;
fronts use the original strict gradient stencil, with reduced polar caps excluded.
Masks are identical across numerical policies. North, south and pooled global
norms are retained. Maximum records include location, forcing month and timestamp.

There are **36 trajectories**: 24 main, eight control-only, two end-to-end and
two default-solver reference reproductions. All **4,042** implicit solves passed;
no trajectory was silently accepted after failure. The maximum recorded physical
residual is 4.53e-8 W/m², maximum coupled monthly relative heat residual 1.27e-12,
maximum advective-stage relative residual 2.86e-15 and actual maximum face CFL
0.249648. These conservation checks are separate from accuracy.

## Temporal results and remaining reference error

Worst across every investigated hemisphere/window/mask, relative to quarter-day:

| Maximum coupling (days) | RMS (K) | p99 (K) | Local maximum (K) | All pairwise criteria |
|---|---:|---:|---:|---|
| 3 | 0.016930 | 0.081606 | 0.182486 | Fail |
| 1 | 0.005041 | 0.024423 | 0.058002 | Fail |
| 0.5 | 0.001696 | 0.008146 | 0.019775 | Pass |

Columns can attain their maxima at different points or masks. Full active global
early-window three-day RMS is only **0.004684 K**, while p99 is 0.017745 K and
local maximum 0.182486 K. A global RMS-only assessment would miss this failure.
North early three-day RMS is 0.005764 K; south is 0.003842 K.

Worst three-day local discrepancies by region: North Atlantic 0.182486 K,
North Pacific 0.112760 K, South Atlantic 0.114829 K and Southern Indian Ocean
0.076825 K. Supported interior reaches 0.182486 K, boundary-influenced cells
0.114829 K, strongest-current decile 0.182486 K and frontal decile 0.167895 K.
The error is neither exclusively an artificial-boundary effect nor a polar-cap
effect. Signed means, mean absolute error, p95/p99, gradient-magnitude differences,
regional monthly means, heat-content differences and full-precision spatial
fields are saved, including their dates.

Using only the actual uniform 1 -> 0.5 -> 0.25 day refinements, observed full-active
RMS order is **0.9793–0.9862**, and maximum-norm order 0.8785–0.9898. This is
consistent with the first-order coupled method. The 3-day maximum is not an
exact uniform refinement ratio across calendar months and is not used in this
order estimate. CFL subcycling, nonlinear limiting, changed reconstruction
patterns and monthly discontinuities limit local/asymptotic interpretation.

Quarter-day is the **finest tested policy**, not an independently converged or
exact solution. Diagnostic Richardson extrapolation, not a bound, estimates
worst remaining quarter-day RMS/p99/max of 0.001741/0.008340/0.021193 K;
half-day estimates are 0.003437/0.016486/0.040968 K. Consequently passing a
half-versus-quarter test does not certify absolute p99 <=0.01 K. The half-day
recommendation is for the declared pairwise comparison policy. Claims needing
strict absolute accuracy or smaller signals require quarter-day and independent
finer bounded validation, rather than treating these extrapolations as proof.
Thresholds were not retrospectively relaxed.

## Mechanisms and matched controls

The largest discrepancy is at **41.625°N, 48.375°W**, a reconstruction-safe
interior cell, in February 1979: -2.23800 K at three days versus -2.05551 K at
quarter-day. H=82.51 m, mean speed=0.1486 m/s, initial gradient=0.413 K/100 km,
surface damping timescale=243 days, paired obduction timescale=13.88 days and
diffusion diagonal timescale=6.28 days. The latter is V/sum(face conductances),
not a global diffusion eigenmode. April 1983 peaks at the same cell with
0.167895 K difference and initial gradient 0.558 K/100 km. Other window maxima
occur near Japan, the South Atlantic and Southern Ocean, with supported interiors
and open-boundary-adjacent examples. None of the six full-active maxima is polar.

These are descriptive associations with fronts, transport and relatively rapid
diffusion/exchange, not unique causal attribution. Advective CFL subcycling remains
stable, while implicit/split intervals can be a substantial fraction of local
relaxation times. The same-delta two-month solver-policy difference is at most
**4.79e-11 K**, ruling out iterative error as the material source of the observed
0.18 K discrepancy in these tests. First-order behaviour and the independent
control comparison demonstrate temporal discretisation contributions; they do
not uniquely partition Lie splitting, backward Euler and limiter contributions.

Main convergence holds the original control fixed. Separate no-advection/no-obduction
control runs preserve gamma, diffusion and total heating. Early control three-day
versus quarter-day maxima are **0.052460 K north / 0.033042 K south**; half versus
quarter are 0.005302/0.003310 K. Thus implicit/control temporal error exists even
without horizontal advection or obduction. At fixed quarter-day main integration,
replacing only the control with its refined bounded trajectory changes the main
state by at most **0.013813/0.009801 K**. End-to-end three-day versus refined
quarter-day maxima are 0.182486/0.122377 K. These three comparisons remain distinct.

Actual process ledgers vary with the numerical trajectory: summed absolute
three-day versus quarter-day differences relative to each nonzero fine process
budget are about 2.00% external advective tracer heat, 1.31% obduction, 0.89%
divergence correction and 0.69% surface damping. Prescribed atmospheric/Ekman
energy differs only by about 2e-15 relatively, confirming identical forcing
and elapsed calendar time. No local integrated process budgets are invented.
Global conservative diffusion sums to roundoff; a relative change divided by
that nearly zero net is meaningless. The first exported budget figure retained
that ill-conditioned normalization. The corrected report figure in `presentation/`
uses a common absolute process-work scale; both exports, original budgets and
their hashes are preserved, with a separate correction provenance record.

## Cost and production recommendation

Single-thread OpenBLAS/OMP, unchanged C advection kernel; measured core timing
excludes input loading, preparation and NetCDF writing. Across six hemisphere
windows (six global-equivalent months):

| Max days | Total seconds | Implicit seconds | Advection seconds | Coupling steps | Advection substeps |
|---|---:|---:|---:|---:|---:|
| 3 | 14.90 | 4.69 | 8.44 | 126 | 3,482 |
| 1 | 24.46 | 9.79 | 9.39 | 362 | 3,620 |
| 0.5 | 36.33 | 16.81 | 9.33 | 724 | 3,620 |
| 0.25 | 61.25 | 29.44 | 11.34 | 1,448 | 4,344 |

Scalar diagnostics account for 1.16/3.49/6.73/13.58 seconds respectively; implicit
times exclude that calculation, total times include it. Whole-process high-water
RSS is about **0.93 GB**, including shared loaded references and arrays; it is
not an isolated per-case memory peak. No real solve failed or retried. Individual
case mean/max CG counts, status and wall time are in performance records.

Extrapolated core time including a newly computed same-policy matched control:

| Max days | Five years | Thirty years | Seventy-five years |
|---|---:|---:|---:|
| 3 | 3.64 min | 21.82 min | 54.55 min |
| 1 | 6.60 min | 39.59 min | 98.98 min |
| 0.5 | 10.25 min | 61.48 min | 153.70 min |
| 0.25 | 17.52 min | 105.14 min | 262.84 min |

These are extrapolations, not measured long runs: assume comparable hardware,
states/iterations, fixed mean transport, one thread and similar calendar mix.
Short-window factorization/setup is repeatedly counted and scalar diagnostics
are included; long-run amortisation may reduce cost, while I/O, preparation,
memory pressure and changing states can increase it. Control costs use only the
early two-month sample. No multidecadal or refined five-year run was undertaken.

Half-day costs about **2.44 times** the three-day main core, or **2.82 times**
including newly computed controls, while quarter-day adds about 69% main time
over half-day. Recommend half-day/CFL 0.25/explicit rtol 1e-14 for subsequent
routine matched-policy experiments, keeping max physical residual <=1e-6 W/m²
and physical relative residual <=1e-10. Keep failed solves rejected and diagnosed.
For tight absolute error or fronts, use quarter-day and finer bounded verification.
This balances the demonstrated pairwise accuracy and cost without silently
changing the default baseline, preview or API.

The frozen baseline remains a reproducible, matched reference for its original
three-day studies. It is inadequate as a precision reference for local changes
of order 0.05 K or basin signals comparable to the demonstrated numerical error.
A separately authorised **five-year half-day baseline plus same-policy control**
is justified before subsequent quantitative experiments, with selected quarter-day
checks. Estimated core/control cost is about 10.25 minutes plus I/O/preparation.
It would assess accumulated trajectory differences that bounded warm starts
cannot establish. N01 recommends this work; it does not perform or replace it.

## Products, verification and reproduction

Independent protected outputs: `runs/scientific_analysis/n01_numerical_convergence/`:
definition, full window-selection scores, original input/cache and scientific
preservation hashes; solver-audit scalar records and comparisons; 36 float64
bounded trajectories with resolved calendars/numerical settings, actual integrated
budgets, solver and timing records; full-precision spatial temperature/gradient
differences, convergence/location/regional tables, orders and performance;
separate assessment/reference-error records, empty real failed-solve list;
nine scientific figure categories in PNG/PDF; corrected budget presentation;
execution, diagnostic and final integrity manifests. These are outside preview
clearing and retention. No viewer assets or registrations are generated.

The original preparation definition retains the baseline factory's legacy
preview metadata fields; they are not integration bounds. Every trajectory's
resolved metadata explicitly records its actual three saved states, forcing
months, coupling policy and control/prognostic flags. Real timestamps and PC
indices are checked independently. All numerical changes were opt-in; source
code snapshots taken before later reporting additions coexist unchanged.

```sh
# Original verified inputs; no existing N01 outputs. Never overwrite old stages.
OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 .venv/bin/python experiments/run_n01_numerical_convergence.py prepare
OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 .venv/bin/python experiments/run_n01_numerical_convergence.py solver
# Inspect the solver-accuracy gate before running temporal comparisons.
OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 .venv/bin/python experiments/run_n01_numerical_convergence.py run
OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 .venv/bin/python experiments/analyse_n01_numerical_convergence.py
.venv/bin/python experiments/run_n01_numerical_convergence.py verify
.venv/bin/python -m pytest -q
.venv/bin/ruff check .
.venv/bin/ruff format --check .
```

The explicit `--assessment-only` flag appends an assessment without rerunning
models or existing diagnostics. The stable budget helper now also supplies
fresh reproduction's main budget figure; the separate presentation export
records the correction to this first execution without replacing its evidence.

Verification covers **3,212** original scientific/input/cache files, the exact
stopped S05 inventory and the original catalogue bytes against verified initial
main `63ab36d`. Original execution/publication fingerprints are retained, including
previously documented S04 discrepancies. Current optional instrumentation naturally
has new hashes; product integrity and source-history identity are reported
separately. No original source dataset, cache, baseline, Paint Drops or S01–S05
scientific product was overwritten or regenerated. Cesium remains Static,
Paint Drops and Baseline SST; frontend/API/catalogue files were not modified.
Frontend/browser testing is unnecessary for this offline numerical change.

Final checks pass: **324 Python tests**, Ruff lint and formatting (**190 Python
files**) and read-only scientific/input/cache verification. The existing
Starlette/httpx test-client deprecation is non-failing. Controlled rejection
tests explicitly exercise CG failure recording; no real baseline solve failed.

Remaining uncertainty is finite-reference and long-trajectory error, geographically
restricted/warm-start sampling, nonlinear limiting and mechanism attribution,
control convergence beyond the early window, and approximate runtime scaling.
Numerical convergence is separate from the physical fixed-H/surface-SST mismatch,
forcing deficiencies and observational validation. No historical-advection branch,
parameter recalibration, new physics or subsequent scientific investigation began.
