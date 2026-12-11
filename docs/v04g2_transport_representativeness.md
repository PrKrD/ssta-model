# V04-G2 — Mean transport and observation-operator representativeness

**6 December 2026. Bounded offline investigation completed using existing products.**
No trajectory was rerun, circulation scaled/replaced, parameter fitted, prognostic
state added or stochastic generation begun. V04-H remains conditional. The saved
observed discrepancy strongly involves evaluated mean advection, but neither
algebraic omission nor a perfect-model benchmark identifies a unique missing process.

## Purpose, sources and distinctions

The [definition](../configs/v04g2_transport_representativeness.toml) retains the
single geographically varying/time-independent late-winter H architecture,
original density/heat capacity, gamma/kappa, CNES/E3 faces, paired exchange and
observation weights. Context: [AGENTS](../AGENTS.md), [state](../PROJECT_STATE.md),
[cumulative provenance](model_data_and_process_provenance.md), updated Czaja notes/
[notation](notation.md), [S01](s01_transport_tendencies.md),
[V01-E](v01e_modern_circulation.md), [V01-F](v01f_circulation_consistency.md),
[O01-T](o01t_argo_potential_temperature.md), [O02](o02_statistical_evaluation.md),
[V04-F](v04f_f72_historical_forcing.md) and [V04-G](v04g_observed_heat_budget.md).
Older candidate/preflight recommendations remain dated historical statements,
not new authorization to reopen rejected prescribed-transport experiments.

Reuse G's exact aligned components/residuals on179 actual midpoint intervals,
and existing B0/F0/D0 full-precision monthly endpoint states plus actual process
increments. Here **native state** means the unobserved nominal0.5-degree simulation
grid (141×720 per hemisphere), not the0.25-degree source-preparation grid used in
the separate circulation audit. Full trajectories remain at their existing paths;
only compact error maps/statistics and original references are retained.

## 1. Saved residual covariance: algebraic role, not a model ablation

For the same G dates/support, R_without_A=R+A. Separately,
R_without_paired=R+A+E, where E is the evaluated paired exchange sink. No velocity,
source, exchange coefficient or trajectory is recomputed for these omissions.
They are **not physically consistent circulation alternatives**: changing mean
transport would also change divergence/exchange, boundaries and evolving states.

All original A/B/C/D/radiation primary diagnostic budgets receive the same
accounting. Remaining terms are observed tendency−R−A−E. Full signed covariance
matrices of observed tendency, A, E, remaining terms and R are retained.
Variance identities include negative covariance explicitly, not independent fractions.

| B / RMS K/day | Global | H_lt50 | H_50_150 | H_ge150 |
|---|---|---|---|---|
| Original R | 0.0289327 | 0.0164017 | 0.0287451 | 0.0298268 |
| R + evaluated A | 0.0159598 | 0.0148346 | 0.015987 | 0.0159382 |
| R + evaluated A + E | 0.0152288 | 0.0146681 | 0.0152686 | 0.0151514 |

| B covariance term (K/day)² | Global | H_lt50 | H_50_150 | H_ge150 |
|---|---|---|---|---|
| Var(R) | 0.000836542 | 0.000266588 | 0.000825595 | 0.000889491 |
| Var(A) | 0.000551118 | 3.15972e-05 | 0.000528988 | 0.000630319 |
| 2Cov(R,A) | -0.00113346 | -8.05567e-05 | -0.00109964 | -0.00126589 |
| 2Cov(R,E) | -4.17421e-05 | -6.48651e-06 | -4.22089e-05 | -4.21045e-05 |
| 2Cov(A,E) | 8.93988e-06 | 1.03115e-06 | 1.02978e-05 | 5.83023e-06 |

The strongest reduction is intermediate/deep H: deep RMS0.0298268→0.0159382
without evaluated A and0.0151514 without its paired contribution. This quantifies
the term's role *in the definition of this mismatch*, not how much physical
variance mean circulation causes or a recommendation to omit it. Covariance
identity residuals are1.52e-18 and1.63e-18 (K/day)² for the individual/paired
omissions. Signed means, local/regional variance, maps and all budget alternatives
remain in the retained products; no circulation amplitude was tuned.

The original22,052 O02 footprints remain unchanged, with the same additional
18,513-footprint G diagnostic restriction (86.49% common area). Original effective-H
bins and basins are reused. Deep coverage92.99% is much stronger than shallow
36.60% or boundary-adjacent3.13%; the latter results remain nonrepresentative.

## 2. Perfect-model spatial experiment at identical timestamps

Read61 actual native endpoints from1 February2008 through1 February2013 for each
B0/F0/D0, including its verified original zero initial file. Report snapshot moments
on60 completed endpoints, excluding initialization. Let R be the unchanged O02
physical-volume operator. Synthetic observations are R T_native. Primary P is
G's represented-volume-transpose lift with full-cell coverage; the alternative
assigns the largest original overlap-volume footprint per cell. Both preserve
constants; only the primary has the stated represented-volume conservation.
No interpolation adds observational resolution.

At *exactly the same timestamps*, evaluate original E3 MUSCL advection, paired
exchange and original geographically varying-H diffusion on the full known native
field and both lifted fields. Add the unchanged gamma diagnostic when assembling
finite-interval budgets. Aggregate each tendency back with R **before** comparing
it. Use the same unknown-incoming-boundary restriction/stencil masks for native
and lifted evaluations. Real model control histories are not substituted as
observed tracers; finite-time boundary influence already present in the known
states is not claimed absent. All contrasts retain18,513 identical footprints.
Gradient diagnostics use the existing strict centred spherical kernel, not a
replacement for the MUSCL reconstruction; their additional finite-neighbour
counts are explicit in each summary.

Two distinct temperature errors must not be conflated:

1. Footprint round-trip error R P R T−R T can cancel subfootprint errors.
2. Native reconstruction loss projects **squared** (P R T−T) with original overlap
   volumes before time/area moments. It is not the square of a projected mean.

A controlled cancellation test and the actual Jensen inequality check validate
this distinction. No complete native trajectory is copied into these outputs.

| Model / group | Footprint round-trip RMS K | Native reconstruction RMS K | East gradient error RMS K/m | North gradient error RMS K/m | Snapshot A error RMS K/day | Signed Cov(A error,A true) (K/day)² |
|---|---|---|---|---|---|---|
| B0 / Global | 0.00366263 | 0.0091842 | 4.93496e-08 | 6.80806e-08 | 0.00057849 | -2.0755e-07 |
| B0 / North Atlantic | 0.00556441 | 0.0141824 | 7.85799e-08 | 1.10308e-07 | 0.00116489 | -7.09104e-07 |
| B0 / North Pacific | 0.00388021 | 0.0104003 | 5.34866e-08 | 6.90071e-08 | 0.000419827 | -1.54522e-07 |
| B0 / South Atlantic | 0.00358226 | 0.00837038 | 4.42687e-08 | 6.84611e-08 | 0.000481898 | -2.00186e-07 |
| B0 / Southern Indian Ocean | 0.00380116 | 0.00880199 | 4.77177e-08 | 6.89187e-08 | 0.000649381 | -2.21393e-07 |
| B0 / H_lt50 | 0.00622593 | 0.0148152 | 8.89118e-08 | 1.05877e-07 | 0.000563751 | -2.81431e-07 |
| B0 / H_50_150 | 0.00383732 | 0.00972193 | 5.19991e-08 | 7.1098e-08 | 0.000620756 | -2.16465e-07 |
| B0 / H_ge150 | 0.00299395 | 0.00724694 | 3.8872e-08 | 5.72398e-08 | 0.000454237 | -1.81601e-07 |
| F0 / Global | 0.00552781 | 0.0129978 | 7.15859e-08 | 9.9746e-08 | 0.0008313 | -3.69035e-07 |
| F0 / North Atlantic | 0.00753207 | 0.018223 | 9.80338e-08 | 1.50305e-07 | 0.00166385 | -1.14363e-06 |
| F0 / North Pacific | 0.0059989 | 0.0144199 | 8.05549e-08 | 1.03447e-07 | 0.000795515 | -3.29797e-07 |
| F0 / South Atlantic | 0.0052727 | 0.0119685 | 6.29011e-08 | 9.87505e-08 | 0.00063447 | -3.67684e-07 |
| F0 / Southern Indian Ocean | 0.00604978 | 0.0135924 | 7.5765e-08 | 1.04596e-07 | 0.000850127 | -3.8958e-07 |
| F0 / H_lt50 | 0.0111273 | 0.024068 | 1.50003e-07 | 1.7399e-07 | 0.0011234 | -7.17594e-07 |
| F0 / H_50_150 | 0.00599025 | 0.014119 | 7.7425e-08 | 1.07654e-07 | 0.000915733 | -4.12275e-07 |
| F0 / H_ge150 | 0.0035905 | 0.00857208 | 4.63104e-08 | 6.98526e-08 | 0.000538853 | -2.43605e-07 |
| D0 / Global | 0.00907146 | 0.019825 | 1.16148e-07 | 1.61098e-07 | 0.00100081 | -7.65526e-07 |
| D0 / North Atlantic | 0.00980416 | 0.0225073 | 1.24728e-07 | 1.90718e-07 | 0.00182516 | -1.72388e-06 |
| D0 / North Pacific | 0.0104843 | 0.0231019 | 1.36414e-07 | 1.79218e-07 | 0.00101553 | -7.34708e-07 |
| D0 / South Atlantic | 0.0081658 | 0.0176939 | 9.72832e-08 | 1.5078e-07 | 0.000812729 | -7.61851e-07 |
| D0 / Southern Indian Ocean | 0.0103283 | 0.0219546 | 1.3029e-07 | 1.80804e-07 | 0.00106114 | -9.52474e-07 |
| D0 / H_lt50 | 0.0195311 | 0.0408381 | 2.68637e-07 | 3.17494e-07 | 0.00145584 | -2.50193e-06 |
| D0 / H_50_150 | 0.00997859 | 0.0217817 | 1.27203e-07 | 1.76664e-07 | 0.00110317 | -8.74086e-07 |
| D0 / H_ge150 | 0.00501289 | 0.0113867 | 6.37092e-08 | 9.62943e-08 | 0.00063565 | -4.12716e-07 |

| Model / group | Primary A error | Alternative A error | Primary exchange error | Primary diffusion error (all K/day RMS) |
|---|---|---|---|---|
| B0 / Global | 0.00057849 | 0.00101944 | 4.80881e-05 | 9.25631e-05 |
| B0 / H_lt50 | 0.000563751 | 0.000916063 | 2.14238e-05 | 0.00013885 |
| B0 / H_50_150 | 0.000620756 | 0.00110064 | 5.06076e-05 | 9.65342e-05 |
| B0 / H_ge150 | 0.000454237 | 0.000780826 | 4.19626e-05 | 7.86427e-05 |
| F0 / Global | 0.0008313 | 0.00147383 | 6.62957e-05 | 0.000130819 |
| F0 / H_lt50 | 0.0011234 | 0.00170606 | 4.50028e-05 | 0.000241571 |
| F0 / H_50_150 | 0.000915733 | 0.00163747 | 7.16005e-05 | 0.000140693 |
| F0 / H_ge150 | 0.000538853 | 0.000918325 | 5.13498e-05 | 9.20513e-05 |
| D0 / Global | 0.00100081 | 0.00173903 | 7.93673e-05 | 0.000189901 |
| D0 / H_lt50 | 0.00145584 | 0.00227159 | 5.89235e-05 | 0.000392018 |
| D0 / H_50_150 | 0.00110317 | 0.00192504 | 8.68731e-05 | 0.000206451 |
| D0 / H_ge150 | 0.00063565 | 0.00109308 | 5.69783e-05 | 0.000119105 |

Deep primary advection errors are0.000454/0.000539/0.000636 K/day for B0/F0/D0,
about33–35% of native snapshot RMS; exchange errors are0.000042–0.000057 and
diffusion errors0.000079–0.000119. Temperature round-trip accuracy therefore does
not establish accurate transport. Negative error–truth covariance is retained:
smoothing preferentially removes real simulated gradients/tendency variability.

## 3. Actual calendar increments versus snapshot quadrature

Model states are **instantaneous month-end endpoints**, never relabelled monthly
means. The60 intervals are the actual February2008–January2013 calendar months.
Atmospheric/Ekman and zero-incoming source integrals are reused from actual saved
process contributions. Their source dates or amplitudes are not reconstructed
from endpoint means. The sum of all actual increments plus original numerical
residual independently closes each native state change at the original3e-13 K
cellwise gate.

State-dependent endpoint diagnostics use the same trapezoid for A, E, diffusion
and gamma. For each component define errors in K/day:

- Spatial interval error = trapezoid(lifted snapshots)−trapezoid(native snapshots).
- Native temporal/operator error = native endpoint trapezoid−actual applied mean increment.
- Total diagnosed error = lifted endpoint trapezoid−actual applied mean increment.

The last is exactly the sum of the first two. This explicitly separates spatial
mapping from the combined within-month temporal sampling/nonlinear operator/
split-allocation effect. The actual source integrals are retained identically
in every diagnosed budget. Artificial budget residual is known synthetic
state change minus these diagnosed terms; true applied-process closure/numerical
residual remains separate evidence. It is not unexplained physics in the model.

| Model / group | Native-endpoint artificial R | Primary-lift artificial R | Alternative-lift artificial R | Native A endpoint−actual error (RMS K/day) |
|---|---|---|---|---|
| B0 / Global | 0.000358392 | 0.000619083 | 0.000992343 | 0.000342426 |
| B0 / H_lt50 | 0.000282546 | 0.000582187 | 0.00092206 | 0.000214092 |
| B0 / H_50_150 | 0.000369426 | 0.000653933 | 0.00105905 | 0.000349762 |
| B0 / H_ge150 | 0.000331865 | 0.000521777 | 0.00080139 | 0.000327823 |
| F0 / Global | 0.000496646 | 0.000878456 | 0.00143212 | 0.000476979 |
| F0 / H_lt50 | 0.000442764 | 0.0011638 | 0.00174345 | 0.000344499 |
| F0 / H_50_150 | 0.000532894 | 0.000956829 | 0.00157809 | 0.00050887 |
| F0 / H_ge150 | 0.000392255 | 0.000616288 | 0.000942697 | 0.00039019 |
| D0 / Global | 0.000728216 | 0.00112935 | 0.00175253 | 0.000695967 |
| D0 / H_lt50 | 0.000827674 | 0.00155299 | 0.00233291 | 0.000656144 |
| D0 / H_50_150 | 0.000779957 | 0.00122877 | 0.0019258 | 0.00074277 |
| D0 / H_ge150 | 0.000569913 | 0.000792808 | 0.00115943 | 0.000561504 |

Global primary artificial residual RMS is0.000619/0.000878/0.001129 K/day, versus
G's approximately0.029 K/day observed discrepancy. This scale comparison does
**not** license subtracting model errors from G or claiming a complete uncertainty
bound. G has179 midpoint gaps; its matched2008–2013 subset has59, whereas these
model benchmarks have60 actual calendar intervals. Both actual definitions and
counts are retained; no invented intermediate monthly observations harmonize them.

### Bounded use of genuinely retained half-day states

Only February2008 and February2009 have full production completed half-day histories
in all three cases:59/57 states (58/56 half-day intervals). They are used directly;
no quarter-day reference trajectory is spliced in. Dense trapezoidal native RHS
integrals use actual half-day timestamps. Endpoint-minus-dense error measures
sampling loss; dense-minus-actual applied increments leaves sub-coupling,
nonlinear and split-stage allocation effects. These cannot be uniquely separated
further without the original internal stage histories, so no pure-nonlinearity
or solver-error claim is made.

| Model / deep A RMS K/day | Endpoint minus actual half-day-node quadrature | Half-day-node quadrature minus actual applied mean |
|---|---|---|
| B0 | 0.000284869 | 1.12483e-06 |
| F0 | 0.000353368 | 2.17294e-06 |
| D0 | 0.000504027 | 2.38157e-06 |

The much smaller1–2×10^-6 K/day dense remainder, versus roughly3–5×10^-4 endpoint
sampling error at those checkpoints, implicates monthly diagnostic sampling there,
not failure of the accepted half-day integrator. This is a two-checkpoint result,
not a universal error bound over60 months or the observed ocean.

## 4. Diagnostic fidelity, smoother models and remaining G discrepancy

Native-error/regime statistics retain dependence on true model local temperature
variance, true native gradient RMS and unchanged mean-current speed, by original
basin/H/interior/boundary groups. Such associations are descriptive; current speed
also multiplies the evaluated term. They are not independent evidence of missing
anomalous transport. Full signed covariances and compact geographical RMS error
maps are retained, not just favourable aggregate scores.

On the **same18,513 footprints and1-degree gradient support**, the matched nominal
2008–2013 Argo mapped-gradient RMS is3.0664e-6 K/m overall and3.2609e-6 deep,
versus model values4.489–8.042e-7 overall and3.551–5.102e-7 deep. Argo deep gradients
are roughly6–9 times stronger. Its same-support temperature round-trip RMS is
0.047842 K overall/0.046952 deep, versus models0.003663–0.009071/0.002994–0.005013.
Argo mapped monthly estimates and model endpoints remain different measurements;
this structural comparison is not pointwise forecast skill or a fitted correction.

Consequently the small synthetic artificial residuals do not explain away G,
but **also cannot bound G's error**. Smoother simulated fields underrepresent
mapping/gradient sensitivity relevant to sharper observed structures. Native-H
integration and coarse/footprint averaging do not generally commute; observational
profile errors, averaging and reference/velocity representativeness remain absent
from the perfect-model construction. No synthetic error is subtracted from the
observational residual, and no circulation scaling is optimized.

One controlled unit-amplitude sin(longitude) gradient test at45° gives relative
centred-derivative errors5.077e-5 at1° and1.269e-5 at0.5°. This is derivative
truncation for one smooth tracer only, not a bound on lifted fronts or nonlinear
MUSCL errors. It does not justify changing production resolution or transport.
S01's much earlier SST/model-gradient mismatch is relevant context, not a reason
to reopen its rejected prescribed-transport continuation.

## 5. Mean circulation audit: what the model assumes

The native source arrays satisfy **exactly** M_geo=H*u_geo and
M_total=H*u_geo+mean(V_Ek), in both components. These identities were checked on
193,170 northern and272,539 southern known native vectors, with zero numerical
difference. They validate the implemented product, not its physical depth meaning.

- Supplied CNES u/v are mean **surface geostrophic velocity**, m/s, on a single
  representative2003 time label for1993–2012, with no vertical coordinate.
- True layer-average velocity is H^-1 integral(v(z) dz), m/s; equality to the
  surface value is unverified. Source error-variable units err_u/err_v remain
  m, not m/s, and are not used as valid velocity-error bars.
- Geostrophic volume transport is integral(v(z) dz), m²/s per face width. The
  model approximates it by H*v_surface, then sums original physical native outer
  faces into the computational graph. Point remapping and subsequent face sums
  are distinct; exact coarse continuity does not prove physical representativeness.
- Mean Ekman transport is already depth integrated, m²/s, from the original
  1979–2025 mean wind product. Division by H gives an effective layer velocity;
  it must not be confused with geostrophic surface velocity or counted twice.
- Actual heat transport involves integral(v(z)*theta'(z) dz), and advective
  products involve integral(v(z)·grad(theta'(z)) dz). Even knowing a layer-average
  velocity does not determine these products without vertical covariance/profile
  information. Variable-H base/geometry terms must be handled consistently;
  they are not removed by incorrectly commuting vertical averaging and gradients.

A conservative comparison is true depth-integrated heat flux versus the model's
H*v_surface*Theta_H' approximation, with the original paired vertical accounting.
The one-state model has no resolved vertical velocity-temperature covariance.
Nothing in this audit certifies surface currents as full-layer currents or
implements a replacement field. Earlier V01-E/F coverage, coastline/face,
geostrophic-consistency and net-versus-gross exchange qualifications remain.

## 6. Existing hydrography: conditional shear capability, not absolute velocity

Original RG T/SP products provide58 pressure levels2.5–1975 dbar, latitude/
longitude and mapped static means plus180 monthly anomalies. Exact paired source
coordinates/units and the existing half-integer month convention are checked.
Pressure is converted to depth at actual latitudes before comparing with the
maximum original native H contributing to each footprint; dbar is not treated
as metres. Check contiguous joint T/SP validity without bridging gaps.

Static means and first/last reconstructed months all have contiguous joint support
through every original native H in the selected basins:2,479 North Atlantic,
3,793 North Pacific,2,923 South Atlantic and4,411 Southern Indian footprints.
Both eastward and northward adjacent profile pairs retain that layer support.
Deepest common pressure ranges are950–1975 dbar North Atlantic,650–1975 North
Pacific and1975 dbar in the selected southern basins. These are **coverage descriptors**,
not a chosen uniform pressure reference or an assumed zero velocity at depth.
Only these three samples were inspected for extra deep-reference support;
there is no new full-time shear-quality certification.

Under hydrostatic/geostrophic and conditional EOS/source assumptions, neighbouring
T/SP profiles can supply density gradients and hence **relative geostrophic
vertical shear** on common pressure surfaces. The original in-situ ITS-90/PSS78
interpretation remains qualified, and density of mean T/SP is not certified mean
density. Temperature/salinity alone do **not** determine absolute velocity: an
unknown spatial reference/barotropic component remains. No shear/current field
or circulation closure is constructed here.

Existing CNES surface geostrophy could serve as a *conditional* upper reference,
but its1993–2012 epoch differs from Argo2004–2018, and the top hydrographic level
is2.5 dbar rather than the exact surface. Datum, pressure/vertical reference,
horizontal resolution, uncertainty and epoch assumptions must be explicit. An
independent compatible reference or depth-resolved velocity is needed for a
defensible validation; setting velocity to zero at1975 dbar is not authorized.

## 7. Decision and one bounded next investigation

Distinguish four outcomes:

1. **Demonstrated methodological errors:** nonzero spatial lifting errors, native
   information lost despite small round-trip means, monthly endpoint quadrature
   error, and a much smaller dense-checkpoint stage/nonlinear remainder.
2. **Remaining observed discrepancy:** large G residuals after these definitions;
   their true physical magnitude cannot be corrected by this synthetic benchmark.
3. **Potential mean-flow error:** surface-through-H and vertical heat-covariance
   approximations are unverified; this investigation does not measure their bias
   magnitude or direction.
4. **Hypothesized anomalous heat transport:** still plausible, not identified by
   residual/current correlations, which are partly mechanical because A enters R.

G remains useful for prioritizing current/front regions and explaining why the
deep-H problem is not merely an atmospheric-amplitude issue. It is **not sufficient
to select a unique missing anomalous-geostrophic mechanism or prescribe a residual
forcing**. No new model/reference promotion or circulation tuning follows.

Recommend **one separately authorized reference-anchored relative-shear/layer-mean
current representativeness assessment**, before any anomalous-transport forcing
integration. Prioritize North Atlantic western-boundary/extension, analogous
North Pacific and Southern Ocean fronts, retaining supported H/pressure regimes.
Minimum requirements are compatible absolute reference velocity/datum/epoch and
uncertainty; QC/error covariance for hydrography on common pressure surfaces;
layer-depth/bottom and vertical velocity-temperature-gradient covariance information;
proper Ekman separation and boundary support; and, for later anomalous transport,
coeval velocity/sea-level anomalies with a consistent mean/reference. Existing
CNES/Argo may support a clearly conditional construction, not independent proof.
No large archive is acquired, V04-H is not started and V05 stays deferred.

## Evidence, numerical checks, retention and completion

The saved-state benchmark took101.402 s with peak RSS2,090,582,016 bytes, below
the2.5-GB memory estimate. The pre-execution processing estimate was180–600 s
and300 MB; benchmark timing excludes other phases and review. Outputs remain compact: error maps, signed moments/covariances,
monthly regional diagnostics and original state/increment references; no complete
trajectory copy. Native applied-increment closure retains the original3e-13 K
criterion and paired instantaneous identity the original1e-12 threshold.

An initial benchmark invocation stopped before loading models because incremental
lint had removed imports before later functions used them; recovery restored the
imports without changing formulas/masks/tolerances. The first hydrography audit
used a temperature-specific normalizer for salinity; recovery follows the existing
V04-A separate salinity sorting after exact paired-coordinate validation. Raw
'months since' labels use the established decoder, not a new package installation.
All failed logs and original phase sources remain. A monthly RMS metadata label
was corrected in separate canonical files: values were equal-footprint RMS, not
area-weighted RMS. Original files/values are preserved; formal weighted benchmark
statistics and correctly area-weighted signed regional means are unaffected.

Two inspected figure families: [omission/covariance/maps](../runs/scientific_analysis/v04g2_transport_representativeness/figures/figure_1.png)
and [spatial/temporal benchmark fidelity](../runs/scientific_analysis/v04g2_transport_representativeness/figures/figure_2.png).
Full basin/H/interior/boundary diagnostics are retained in
[the output directory](../runs/scientific_analysis/v04g2_transport_representativeness/),
including separate native-loss and round-trip maps, gradient/tendency errors,
error–truth covariances, regime dependence, actual checkpoint definitions,
reference-velocity qualifications and metadata-correction receipts.

[Implementation](../src/ssta_model/transport_representativeness.py),
[array tests/kernels](../src/ssta_model/analysis/transport_representativeness.py),
[focused tests](../tests/test_transport_representativeness.py),
[thin command](../experiments/diagnose_v04g2_transport.py).
Inspected base is published G commit5808f42; actual phase sources and final maintained
documents are archived by exact bytes/hashes. Historical manifests/execution
records stay unchanged. Exact d306445/857309c/5808f42 predecessor versions are
accounted for only the authorized maintained documents, never scientific paths.
Globetest remains read-only. Nineteen focused and565 full Python tests pass; the existing Starlette/httpx
warning is retained. Ruff lint and formatting pass for352 files. Final
preservation/storage outcomes are in completion receipts. This request creates the investigation/products in the current
checkout; it does not request a new Git commit/push. No such publication is performed.

```sh
# Completed products: read-only verification, not recomputation.
OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 PYTHONDONTWRITEBYTECODE=1 \
  .venv/bin/python experiments/diagnose_v04g2_transport.py verify
```
