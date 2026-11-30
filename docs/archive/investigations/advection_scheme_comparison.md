# Regional advection scheme comparison

> History reset (2026-11-29): this report preserves the original experiment and
> measurements. Old default-viewer, retained-output and protection statements
> describe that earlier milestone. Generated runs are now retired; important
> evidence is [archived](../experiment_evidence/README.md). See the
> [Static viewer and reproduction prerequisites](../../experiment_reset_and_static_viewer.md).

## Finding and recommendation

All three requested schemes were implemented and completed the same small
January 1979–December 1980 Southern Ocean pilot: explicit donor-cell forward
Euler (A1), donor-cell backward Euler with monthly (B1) and daily (B2) steps,
and MUSCL with the monotonized-central (MC) limiter and SSP-RK2 (C1).
No obduction, subduction exchange or saved divergence coefficient was applied.
The production solver, its configurations and existing scientific inputs and
historical outputs were not changed.

**Prefer C1 for further numerical development**, retaining A1 as a simple
reference and daily implicit upwind as a robust comparison. In the analytic
0.25° Gaussian translation test, RMS errors were 0.01278 for C1, 0.05248 for A1,
0.16019 for daily B2 and 0.26256 for monthly B1. C1 retained 95.4% of the
Gaussian peak and 98.4% of its spatial variance. Monthly implicit upwind retained
only 19.4% and 1.88%, respectively. Stability at a large timestep does not imply
useful transport accuracy.

**The implementation is not yet ready for an unqualified longer production
experiment.** Reversing the monthly split changed assessed SST by 0.03176 K RMS,
larger than the 0.01130 K difference between C1 and A1. The small open patch is
also strongly conditioned by prescribed baseline inflow. Its nominal volume
divided by incoming boundary transport is only 91.1 days. Refine coupled
timestepping and examine a larger supported domain/boundary sensitivity before
interpreting a full-length historical experiment. This comparison establishes
numerical choices, not validation of the added circulation physics.

## Equation, geometry and budget

The fixed prepared circulation is

\[
\mathbf v=\mathbf v_{geo}+\mathbf M_{Ek}/H,\qquad
\partial_t\Theta'\big|_{adv}=-\mathbf v\cdot\nabla_h\Theta'.
\]

H remains geographically varying, temporally fixed de Boyer Montégut bilinear H.
For cell i, volume is \(V_i=H_i A_i\), and \(F_{if}\) is the outward volume
transport across face f in m³ s⁻¹. All schemes apply

\[
V_i\dot\Theta_i=-\sum_fF_{if}(q_f-\Theta_i)
 =-\sum_fF_{if}q_f+\Theta_iD_i,
\quad D_i=\sum_fF_{if}.
\]

Here q is the donor value or a reconstructed face temperature. The local
\(\Theta_iD_i\) term converts conservative transport divergence into temperature
advection. It is calculated from these same faces; saved total subduction and
lambda_obd are not used. A constant anomaly has zero tendency even when D is
nonzero. For the whole region,

\[
\Delta\sum_i V_i\Theta_i
 =-\int\sum_{external}F_f q_f\,dt
  +\int\sum_i\Theta_iD_i\,dt.
\]

This is a volume-weighted temperature-content budget (K m³). Multiplication by
the unchanged \(\rho_0c_p\) gives its heat-content equivalent. It is not a claim
that HΘ is conserved for arbitrary divergent flow. Closed, nondivergent cases
do conserve it. Shared interior face fluxes cancel exactly in the global sum.

[Transport construction](../../../src/ssta_model/physics/advection.py#L274) uses
\(\tfrac12[(Hu)_L+(Hu)_R]R\Delta\phi\) for eastward face transport and
\(-\tfrac12[(Hv)_N+(Hv)_S]R\cos\phi_f\Delta\lambda\) for southward transport.
Latitude is descending, so northward v requires that minus sign. This amounts
to interpolating depth-integrated velocity, rather than separately multiplying
two interpolated factors. Every scheme uses the identical resulting faces.
Cell volumes use the saved model areas (model radius 6,371,229 m); transport
lengths use the prepared-circulation radius 6,371,000 m. This small inherited
metric distinction is explicit and shared, not tuned by scheme.

The 0–360° longitude axis is continuous through 180°. There is no duplicated
±180° endpoint in this pilot. The local west/east boundaries are open, not
periodic. Periodic transport is implemented and independently tested in the
synthetic box; it does not connect the regional edges to each other.

## Numerical methods and stability

[TransportGrid](../../../src/ssta_model/physics/advection.py#L17) accepts positive finite
volumes and finite face transports. Unsupported geometry is rejected. No missing
velocity is replaced by zero. The kernels have no file or model-runner dependency.

### A1: explicit donor cell

At each face q is the upstream cell value, except that external inflow uses its
prescribed anomaly. With the divergence correction, the tendency reduces to a
sum over inward faces:

\[
\dot\Theta_i=\sum_{in}\frac{|F_{if}|}{V_i}
 (\Theta_{up,f}-\Theta_i).
\]

Thus forward Euler is a convex combination for
\(C_{in,i}=\Delta t\sum_{in}|F_{if}|/V_i\le1\). A1 targets 0.8.
For each calendar interval the code chooses n=ceil(duration/allowed_step), then
uses duration/n, completing the interval exactly without extrapolating inflow.

### B1 and B2: implicit donor cell

The [sparse matrix](../../../src/ssta_model/physics/advection.py#L61) is exactly A1's
first-order spatial operator: inward-neighbour off-diagonals are nonnegative,
and its diagonal is minus total inward rate. Boundary inflow is a separate
source. Backward Euler solves

\[
(I-\Delta t L)\Theta^{n+1}
 =\Theta^n+\Delta t\,b(t^{n+1}).
\]

The matrix is generally nonsymmetric. SciPy sparse LU is used, with cached
factorizations for repeated durations, not the production SPD-only CG solver.
Its M-matrix structure supports a maximum principle for consistent finite
boundary data without an explicit CFL restriction. A normalized solve residual
must be at most 10⁻¹¹. B1 takes one step per month; B2 takes daily steps, with
half-day steps as an additional convergence check. Both use identical geometry
and spatial differencing to A1. Large implicit steps add temporal smoothing.

### C1: MUSCL–MC and SSP-RK2

For neighbouring differences a and b, the [MC slope](../../../src/ssta_model/physics/advection.py#L88)
is zero for opposite signs, otherwise
\(\operatorname{sign}(a)\min(2|a|,2|b|,|a+b|/2)\).
The upwind state is reconstructed with half a limited slope at each internal
face. Slopes are zero in cells adjacent to artificial open boundaries so all
methods have the same first-order boundary face prescription. No exterior
reconstruction invents unsupported data. The face divergence correction above
is retained at both stages.

The two stages are
\(T^*=T^n+\Delta t L(T^n,g_n)\) and
\(T^{n+1}=\tfrac12T^n+\tfrac12[T^*+\Delta t L(T^*,g_{n+1})]\).
SSP-RK2 expresses the update as convex combinations of forward-Euler stages;
it preserves an appropriate forward-Euler stability property only under that
property's step restriction. See [Gottlieb, Shu and Tadmor (2001)](https://www.math.umd.edu/~tadmor/pub/linear-stability/Gottlieb-Shu-Tadmor.SIREV-01.pdf).
One-dimensional TVD arguments alone do not prove multidimensional boundedness.

C1 deliberately uses the stricter
\(C_{abs}=\Delta t\max_i\sum_{all\ faces}|F_{if}|/V_i\le0.25\).
Both Euler stages and the accepted state are checked against the current
state/inflow envelope, with a 2×10⁻¹¹ K numerical tolerance. A violation raises
an error; values are never clipped. Two-dimensional variable-volume,
divergent-flow sharp-front tests and every actual pilot step passed. This is
evidence on the tested grids and flows, not a universal multidimensional proof.

## Frozen domain and boundary prescription

The [selector](../../../src/ssta_model/analysis/advection_comparison.py#L41) first
examined the proposed centre rectangle 50–55°S, 170–190°E. Its 25×85 array
including a two-cell exterior halo had **34 unsupported cells**. Nearby
same-size candidates were searched at native 0.25° spacing: north edge
54.5–45.5°S, west edge 160–180°E. Each required complete active-model, positive H
and finite combined two-component velocity support throughout its halo.
There were 717 eligible candidates. The criterion minimized
\((north+50)^2+[\cos(52.5°)(west-170)]^2\), with deterministic north/west tie
breaking. SST skill was not used in selection. Atmospheric maps, PCs, initial
SST and prescribed baseline states were then separately checked on the selected
support; a failure aborts, rather than selecting a skill-favoured alternative.

| Property | Frozen value |
|---|---|
| Centre coordinates | 51–56°S, 170.5–190.5°E |
| Interior | 21×81 = **1,701 cells**, all supported |
| Exterior circulation/H halo | Two cells on every side; 25×85 including interior |
| Physical boundary faces | 50.875–56.125°S, 170.375–190.625°E |
| Area | 781,665.87 km² |
| Predeclared assessment mask | At least three cell centres from each edge; **1,125 cells** |

Inflow anomalies come from the **already saved full-domain no-advection
bilinear-H baseline**, not from subsequent ERA5 observations. Its selected H,
physics switches, physical parameters, month labels and timestamps are checked
against the current baseline configuration. Saved float32 monthly states are
promoted to float64; the initial January field uses its original float64
observations. Adjacent interior/exterior baseline centres are linearly
interpolated to each boundary face, then linearly interpolated between known
monthly endpoint states. Integration never asks for future extrapolation.
Outward transport uses the interior donor value in all methods.

This is a one-way, baseline-conditioned regional experiment: exterior water
does not respond to the new regional advection. It is not a freely evolving
global circulation calculation. A sensitivity holds the preceding baseline
boundary state during each month, retaining the same spatial interpolation.

Diffusion uses the unchanged production operator with **zero normal diffusive
flux at the artificial regional boundary in every case**. This is a common
regional approximation, not a claim that these open-ocean edges are coasts.
The diffusion builder receives the full 1,440-column longitude coordinate with
only the patch active, preventing its global periodic logic from falsely
connecting the regional west/east edges. No polar cells occur in this patch;
the production polar-cap treatment is unchanged.

## Two-year experiment and reproducibility

All five principal cases start from identical ERA5 January 1979 SSTA and use
the same saved historical 12-PC forcing sequence, raw year-round turbulent
regression coefficients, H, ocean domain, damping and diffusion. Parameters are
γ=16.072239642825945 W m⁻² K⁻¹, κ=1,000 m² s⁻¹, ρ₀=1,025 kg m⁻³,
cₚ=3,990 J kg⁻¹ K⁻¹. No parameters were recalibrated.

There are **24 monthly states**, January 1979 through December 1980. January is
initialization, with its endpoint timestamp 1 February 1979. February is the
first integrated forcing month. The 23 intervals span **700 actual Gregorian
days**, ending 1 January 1981 for the December 1980 state, including leap
February 1980. This preserves the existing month-label/end-state convention;
it is not 24 integrated months. Output includes labels, endpoint times,
interval bounds, actual durations and an initial-state flag.

The principal Lie split is full-month existing implicit surface forcing,
damping and diffusion (D), followed by advection over that same interval (A).
Advection subcycling alone does not refine this physical operator split.
Additional cases reverse A/D, refine both D/A to pieces no longer than seven
days with monthly forcing held fixed, and refine the corresponding no-advection
control. Other sensitivities refine C's absolute CFL to 0.1, B to half-day and
A to inward CFL 0.05. All remain within the same two years.

The [tracked definition](../../../configs/advection_scheme_pilot.toml) and
[thin command](../../../experiments/compare_advection_schemes.py) invoke the separate
[analysis driver](../../../src/ssta_model/analysis/advection_comparison.py). The
production runner does not import or enable advection. From the repository root,
with the existing local processed inputs and baseline trajectory available:

```sh
.venv/bin/python experiments/compare_advection_schemes.py \
  --config configs/advection_scheme_pilot.toml \
  --output runs/advection_scheme_comparison/new_replica
```

Choose a new output directory: existing directories are rejected, never silently
overwritten. The authoritative results for this report are under
[runs/advection_scheme_comparison/validated/](../experiment_evidence/runs/advection_scheme_comparison/validated).
Earlier development products are separate and preserved. Generated NetCDF,
NPZ, JSON, logs and PNG files remain Git-ignored.

The prepared circulation file was used unchanged, SHA-256
`75491b510183ea102b00a9e60b0a2473c32eaae6f344f34ef63f2bba90c21bfd`.
The local `metadata.json` records input file sizes/hashes, resolved baseline
configuration, selection, physical parameters, implementation fingerprints and
base revision `e709da0bf705cf183aec45dd25e7f82ae99f322d`.
All protected inputs were rehashed after the calculation and unchanged.
All twelve cases record the same shared geometry hash. The calculation used
Python 3.11.6, NumPy 1.26.4 and SciPy 1.17.1 on macOS arm64. The experiment's
source fingerprints identify the new implementation even though the run
preceded its commit.

## Synthetic validation and numerical diffusion

[Benchmarks](../../../src/ssta_model/analysis/advection_benchmarks.py) use a controlled
32° periodic zonal box at 52.5°S, constant H=100 m, and angular transport that
completes one circuit in 360 days. These are prescribed synthetic values, not
new scientific input estimates. Gaussian and sharp-patch **cell averages** have
an analytic translated reference. At 128 cells the longitude resolution is
0.25° and the speed approximately 0.07 m s⁻¹. All profiles cross the periodic
seam. Native reference amplitudes are dimensionless synthetic tracer units.

| Gaussian, one circuit | A1 FE | B1 BE 30 days | B2 BE daily | C1 MC/RK2 |
|---|---:|---:|---:|---:|
| RMS error | 0.05248 | 0.26256 | 0.16019 | **0.01278** |
| Maximum absolute error | 0.18375 | 0.81310 | 0.52131 | **0.04978** |
| Phase displacement, km | +0.104 | −192.956 | −2.016 | −0.388 |
| Peak / exact peak | 0.81624 | 0.19388 | 0.47771 | **0.95370** |
| Variance / exact variance | 0.77039 | 0.01876 | 0.34785 | **0.98448** |
| Equivalent fundamental-mode diffusion, m² s⁻¹ | 117.85 | 6,011.55 | 798.15 | **1.53** |

Positive phase displacement means advance along positive zonal transport.
The equivalent diffusion is \(-\log(|\hat T_1|/|\hat T_{1,exact}|)/(k_1^2t)\)
using physical zonal wavenumber of this 32° box. It quantifies damping of one
mode, not a universal diffusivity for a nonlinear limiter. It must not be
added to, or confused with, the prescribed physical κ. Peak/variance and the
sharp-front result are additional independent smoothing indicators.

| Sharp patch, one circuit | A1 | B1 | B2 | C1 |
|---|---:|---:|---:|---:|
| RMS error | 0.12793 | 0.34318 | 0.23500 | **0.08787** |
| Maximum absolute error | 0.44991 | 0.80960 | 0.55979 | **0.44194** |
| Peak / exact peak | 0.95556 | 0.22153 | 0.56112 | **0.999998** |
| Variance / exact variance | 0.67861 | 0.01525 | 0.28883 | **0.84966** |
| Equivalent mode diffusion, m² s⁻¹ | 117.85 | 6,011.55 | 798.15 | **28.87** |

All methods stayed within the initial tracer range to numerical precision, with
no clipping or oscillatory undershoots. C1 retains the sharp peak but still
broadens the front; its maximum pointwise error remains substantial. Its larger
sharp-patch mode damping illustrates that limiter diffusion depends on shape.
Closed-box relative content-budget residuals were at most 6.0×10⁻¹⁴.

### Separate temporal and spatial convergence

An independent **exact-in-time semidiscrete upwind** reference is computed in
Fourier space using eigenvalue \(r(e^{-ik\Delta x}-1)\). This tests convergence
to the same first-order spatial operator without reusing the sparse solve.
Gaussian RMS errors against that reference are:

| Temporal configuration | RMS error |
|---|---:|
| BE 30 days | 0.156371 |
| BE daily | 0.021865 |
| BE half-day | 0.011716 |
| FE inward CFL 0.8 | 0.092402 |
| FE inward CFL 0.2 | 0.015635 |
| FE inward CFL 0.05 | 0.003636 |

Both integrators converge toward the independently known spatially discrete
solution. FE's temporal antidiffusion partly cancels donor-cell spatial
diffusion at large stable CFL. Therefore a temporal refinement can increase
its error against the continuous PDE while reducing its time-discretization
error; the two references must not be conflated.

For MC/RK2 the continuous Gaussian RMS errors at 0.5°, 0.25° and 0.125° are
0.038219, 0.012784 and 0.0040985, giving observed orders **1.58 and 1.64**.
The method is nominally second-order in smooth unlimited regions, but the
limiter reduces this measured global order near extrema. The experiment does
not demonstrate uniform second-order convergence at sharp fronts.

[Tests](../../../tests/test_advection.py) also cover zero flow, uniform anomalies in
divergent variable-volume flow, two-dimensional sharp data with open boundaries,
both velocity signs, spherical metrics, invalid halo rejection, time-varying
inflow, exact interval completion, matrix/RHS agreement and nonsymmetry, and
bitwise recovery of the existing regional control when advection is zero.
The variable-volume test exercises variable H through V=HA and prescribed face
transports; the spherical test separately checks depth-integrated interpolation.
For the actual frozen pilot geometry, maximum constant-1-K residuals are
0 (A1), 7.8×10⁻¹⁶ K (B1), 1.12×10⁻¹⁴ K (B2), and 0 (C1).

## Pilot stability, solver costs and budgets

| Case | Total advection steps / 23 months | Steps per month | Max inward CFL | Max absolute-face CFL | Integration, s | Worker peak RSS, MB |
|---|---:|---|---:|---:|---:|---:|
| A0 control | 0 | 0 | — | — | 0.093 | 109.1 |
| A1 explicit | 1,286 | 52–57 | 0.7990 | 1.5756 | 0.290 | 109.0 |
| B1 monthly implicit | 23 | 1 | 45.2677 | 89.2631 | 0.118 | 111.2 |
| B2 daily implicit | 700 | 28–31 | 1.4602 | 2.8795 | 0.366 | 108.2 |
| C1 MC/RK2 | 8,080 | 323–358; two stages each | 0.1266 | 0.2497 | 3.394 | 108.7 |

The two different CFL definitions matter: A1's absolute-face number above one
does not violate its inward donor-cell stability bound. B2's inward number above
one is permitted by implicit integration. No scheme failed its solve,
boundedness or budget checks. C1 was about 11.7 times A1's integration cost in
this small run, still seconds rather than a long historical calculation.

Each implicit matrix is 1,701×1,701 with 5,001 nonzeros; its LU factors have
13,801 combined nonzeros. B1 caches four factorizations for the 28/29/30/31-day
durations, total setup 0.00880 s; B2 caches one daily factor, setup 0.00223 s.
Maximum normalized solve residuals were 9.25×10⁻¹⁶ and 1.95×10⁻¹⁶.
Shared geometry setup was approximately 0.0026 s per worker. Actual child-process
elapsed times including startup/export were 0.953, 1.198, 0.975, 1.208 and
4.290 s for A0/A1/B1/B2/C1. The main integration timer excludes input preparation,
startup, export and plots, and the separately timed shared geometry/operator
setup, but includes implicit factorization during stepping.
RSS is the isolated integration worker's high-water mark through computation,
including Python/shared inputs and excluding the later export/parent plotting
process. These single-machine timings are not a global scaling forecast.

The largest advection-only relative budget residual was 2.85×10⁻¹⁵ across the
principal cases. The largest coupled D/A residual was 5.90×10⁻¹², dominated by
the existing iterative diffusion solve. The maximum diffusion physical-budget
residual was 1.29×10⁻⁹ W m⁻². Logs save every month's integrated external
temperature transport and divergence correction separately; their cancellation
is not assumed. The coupled budget also includes atmospheric input and implicit
surface damping. Bounds apply to transport stages, not to forced SST being
artificially restricted to its January range.

## Historical SST comparisons

All statistics below use identical support, area weights and the **23 integrated
states**, excluding the shared observed January initialization. RMSE combines
space and time with equal month weights; correlation is the mean of monthly
area-weighted spatial correlations. It is not a time-series correlation.
Spatial variance is computed about each month's regional mean and then averaged.

| Case | Assessment ERA5 RMSE, K | Mean spatial r | RMS vs control, K | Mean spatial variance, K² |
|---|---:|---:|---:|---:|
| A0 | 0.41387 | **0.22468** | 0 | 0.017149 |
| A1 | 0.37583 | 0.15151 | 0.10751 | 0.008944 |
| B1 | **0.37335** | 0.15915 | 0.10040 | 0.008791 |
| B2 | 0.37563 | 0.15186 | 0.10692 | 0.008912 |
| C1 | 0.37784 | 0.13073 | 0.11024 | 0.009641 |
| ERA5 reference | — | — | — | **0.051993** |

B1 has the smallest ERA5 RMSE while performing worst in analytic transport.
All advection cases reduce variance below an already under-variable control,
and lower mean spatial correlation. Numerical smoothing, physical transport,
forcing response and prescribed inflow all affect these metrics. Variance loss
in the historical run cannot be assigned wholly to numerical diffusion.
The higher variance retained by C1 relative to B1/B2 is consistent with the
controlled benchmarks, but there is no known exact historical solution here.
This two-year retrospective comparison does not validate a physical
parameterization or justify retuning γ/κ.

| Assessment pair | RMS difference, K |
|---|---:|
| A1 − B1 | 0.018489 |
| A1 − B2 | 0.002037 |
| A1 − C1 | 0.011299 |
| B1 − B2 | 0.016878 |
| B2 − C1 | 0.012131 |
| C1 − C refined CFL 0.1 | **0.00000160** |
| B2 daily − half-day BE | 0.000588 |
| B1 − FE refined CFL 0.05 | 0.017920 |
| B2 − FE refined CFL 0.05 | 0.001282 |
| Half-day BE − FE refined CFL 0.05 | 0.000696 |

The BE refinement approaches the independently refined explicit solution to
the same spatial operator, consistent with the Fourier temporal benchmark.
C1's own timestep sensitivity is tiny relative to its difference from upwind.
Monthly implicit temporal diffusion is consequently a measurable scheme
artifact, not evidence that it models the ocean better.

### Splitting and artificial boundary influence

| Sensitivity on assessment cells | RMS change, K |
|---|---:|
| C1 versus reversed monthly A/D split | **0.031763** |
| C1 versus D/A split refined to ≤7 days | **0.018141** |
| A0 versus its matched ≤7-day control | 0.005844 |
| Change in advection response: (C1−A0) versus (C weekly−A0 weekly) | **0.017203** |
| C1 versus preceding-month-held inflow | **0.013897** |

The matched-control difference isolates more of the coupling effect than simply
comparing refined and unrefined SST. Splitting sensitivity is larger than
several spatial-method differences; this pilot has not established coupled
timestep convergence. The held-inflow sensitivity is also comparable to C1–A1.

| Case | All-cell ERA5 RMSE, K | Boundary three-cell strip RMSE, K |
|---|---:|---:|
| A0 | 0.41554 | 0.41878 |
| A1 | 0.38439 | 0.40058 |
| B1 | 0.38075 | 0.39480 |
| B2 | 0.38413 | 0.40020 |
| C1 | 0.38687 | 0.40393 |

Distance-to-edge rings give RMS changes from control, rather than uniquely
identifying boundary error. At ring distances 0/3/5 cells, these changes are
0.09677/0.09737/0.10750 K for A1, 0.08808/0.09091/0.10053 K for B1,
0.09603/0.09679/0.10690 K for B2, and 0.09796/0.10014/0.11174 K for C1.
Advection's effect is not confined to the outer strip. The nominal flushing
proxy \(\sum V/\sum F_{in}\) is 91.079 days, versus 700 integrated days. With
divergent flow this is not a measured residence time, but it warns that removing
three cell rows cannot make the assessment independent of boundary forcing.

## Saved diagnostics and figures

The authoritative ignored [output directory](../experiment_evidence/runs/advection_scheme_comparison/validated)
contains per-case monthly float64 NetCDF states and JSON budgets/costs,
`shared_geometry.npz`, frozen `inputs.npz`, `metadata.json`, `completion.json`,
`real_geometry_constant_checks.json`, `synthetic.json`, synthetic profiles,
`comparison.json`, and verification/test logs. Monthly regional mean, spatial
variance, ERA5 error/correlation and boundary-ring series are retained there,
not only final-state maps.

| Figure | Purpose |
|---|---|
| [Synthetic translation](../experiment_evidence/runs/advection_scheme_comparison/final/synthetic_translation.png) | Gaussian and sharp tracer, same analytic reference |
| [Convergence and cost](../experiment_evidence/runs/advection_scheme_comparison/validated/convergence_runtime.png) | Spatial/temporal convergence and measured runtimes |
| [Regional SST](../experiment_evidence/runs/advection_scheme_comparison/validated/regional_SST.png) | Common-scale model/control and ERA5 endpoint maps |
| [Scheme differences](../experiment_evidence/runs/advection_scheme_comparison/validated/scheme_differences.png) | Scheme-minus-control and inter-scheme patterns |
| [Skill, variance and boundaries](../experiment_evidence/runs/advection_scheme_comparison/validated/skill_variance_boundaries.png) | Monthly metrics, regional means and distance-to-edge diagnostics |

## Limitations and next milestone

1. Keep MC/RK2 as the accuracy-oriented candidate and A1 as the reference. Keep
   daily BE only where an implicit fallback is useful; reject one-month BE as
   the default transport accuracy choice despite its lower ERA5 RMSE.
2. Establish coupled temporal convergence with smaller shared D/A intervals
   and, if justified, a reviewed higher-order split. Preserve monthly forcing
   semantics and compare matched controls. The current ≤7-day check is a
   sensitivity, not evidence that this outer timestep is converged.
3. Test a larger supported regional domain and improved external diffusive
   boundary prescription, without extrapolating unavailable circulation.
   Baseline-conditioned inflow and no-normal diffusion are explicit limitations
   of this small comparison, not a production open-boundary solution.
4. Carry the already documented global support gaps from the
   [physical sensitivity audit](../../circulation_physical_sensitivity_audit.md)
   forward. A completely supported 1,701-cell patch does not establish global
   coverage, polar validity or safe missing-velocity treatment. Unknown faces
   must remain unsupported rather than becoming invented zero velocities.
5. Extend boundedness/accuracy tests to any future irregular masks, global
   seams and polar geometry before enabling this in the production runner.
   The current code is an experimental regional comparison, with no new
   production switch or change to the existing SST solver.

Validation: the complete Python suite passed **138 tests**, including 18 new
advection tests/parameterized cases, and Ruff passed. One existing FastAPI
TestClient/httpx deprecation warning remains unrelated to this experiment.
The five principal runs and seven declared sensitivities completed; inputs,
common geometry, initial-state equality, calendar duration and saved budgets
were checked. No full-record/global simulation or input regeneration was run.
